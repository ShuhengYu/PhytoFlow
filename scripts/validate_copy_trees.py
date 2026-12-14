"""Independent DendroPy audit for the five-taxon Brassicales preview ZIP.

This is case-specific. It checks terminal neighbor pairs by graph degree,
not by the application's split enumeration. It never imports a ZIP runtime.
Run with Python 3.10+ and DendroPy 5.1.3, without -O.
"""

import argparse
import csv
import io
import json
import re
import zipfile
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

TARGET = ("Bol", "Bra")
TAXA = (*TARGET, "Ath", "Cle", "Cpa")
PROFILE = (3, 3, 1, 1, 1)
BRANCH = "|".join(TARGET)
ML = "IQ-TREE 2 LG+G4 (SH-aLRT/UFBoot)"


def parse(raw):
    return csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t")


def neighbor_pairs(newick, members, qualified):
    """Convert the supplied drawing to a graph and contract the arbitrary drawing root."""
    import dendropy

    tree = dendropy.Tree.get(data=newick, schema="newick", rooting="force-rooted", preserve_underscores=True)
    neighbors = defaultdict(dict)
    tips = {}
    aliases = {f"{t}|{g}" if qualified else g: g for g, (t, _) in members.items()}
    for node in tree.preorder_node_iter():
        if node.parent_node:
            neighbors[node][node.parent_node] = neighbors[node.parent_node][node] = node.edge_length
        if node.is_leaf():
            tips[node] = aliases[node.taxon.label]
    assert set(tips.values()) == members.keys() and len(tips) == len(members)
    root = tree.seed_node
    if qualified:
        assert len(neighbors[root]) == 3
    if len(neighbors[root]) == 2:
        a, b = neighbors.pop(root)
        lengths = [neighbors[v].pop(root) for v in (a, b)]
        length = None if None in lengths else sum(lengths)
        neighbors[a][b] = neighbors[b][a] = length
    result = defaultdict(set)
    confidence = {}
    zero = Counter()
    for point, edges in neighbors.items():
        if len(edges) != 3:
            continue
        ends = [n for n in edges if n in tips]
        if len(ends) != 2:
            continue
        x, y = sorted((members[tips[n]][0], tips[n]) for n in ends)
        fid = members[x[1]][1]
        if (x[0], y[0]) != TARGET or members[y[1]][1] != fid:
            continue
        other = next(n for n in edges if n not in tips)
        if edges[other] == 0:
            zero[fid] += 1
        else:
            result[fid].add((x, y))
            if qualified:
                child = point if point.parent_node is other else other
                assert child.parent_node in (point, other)
                label = child.label
                if label:
                    left, right = map(float, label.split("/"))
                    assert 0 <= left <= 100 and 0 <= right <= 100
                confidence[fid, (x, y)] = label
    return result, zero, len(tips), confidence


def check_scores(rows, q, checks, families, expected):
    """Check direct IQ-TREE annotations independently of the application parser."""
    combined = defaultdict(Counter)
    observed = Counter()
    minimum = q["minimum"]
    assert q["support_method"] == ML and q["use_copies"] and q["self_ks"] == "all"
    assert not q["query"] and q["subset"] == "all"
    for r in rows("copy_tree_support"):
        fid = r["family"]
        label, eligible = checks.pop((fid, r["group"]))
        assert r["method"] == ML and r["side"] == "B" and r["branch"] == BRANCH
        assert int(r["eligible"]) == eligible
        assert int(r["group_minimum"]) == minimum
        assert float(r["min_SH_aLRT"]) == q["alrt"] and float(r["min_UFBoot"]) == q["ufboot"]
        if label:
            lrt, boot = map(float, label.split("/"))
            assert float(r["SH_aLRT"]) == lrt and float(r["UFBoot"]) == boot
            state = "below" if lrt < q["alrt"] or boot < q["ufboot"] else "pass"
        else:
            assert not r["SH_aLRT"] and not r["UFBoot"]
            state = "unknown"
        assert r["label_status"] == state
        if eligible:
            combined[fid][state] += 1
            if fid in expected:
                observed[state] += 1
    assert not checks
    accepted = {}
    for r in rows("copy_tree_cohort"):
        fid = r["family"]
        assert fid not in accepted and fid in families
        assert int(r["copy_match"]) == int(r["cohort"]) == int(r["retained"]) == (fid in expected)
        c = combined[fid]
        passed = c["pass"]
        n = sum(c.values())
        assert n == (families[fid] or {}).get("fully_linked", 0)
        if n < minimum:
            verdict = "ineligible"
        elif passed >= minimum:
            verdict = "pass"
        elif n - c["below"] < minimum:
            verdict = "below"
        else:
            verdict = "unknown"
        assert r["support_status"] == verdict
        assert int(r["support_eligible"]) == n
        for state in ("pass", "below", "unknown"):
            assert int(r["support_" + state]) == c[state]
        accepted[fid] = dict(state=verdict, groups=passed)
    assert accepted.keys() == families.keys()
    return accepted, dict(
        method=ML, min_SH_aLRT=q["alrt"], min_UFBoot=q["ufboot"], minimum=minimum, eligible_by_copy_number=observed
    )


def raw_links(pair, raw, view):
    links = defaultdict(list)
    context = set()
    pos = {}
    keep = None
    n = 0
    for line in raw.decode("utf-8-sig").splitlines():
        if not line.strip():
            continue
        if line.startswith("#"):
            m = re.fullmatch(r"# Alignment (\S+): score=\S+ pvalue=(\S+) N=(\d+) (\S+)&(\S+) (?:plus|minus)", line)
            assert m and not n
            bid, p, n_str, c1, c2 = m.groups()
            n = int(n_str)
            keep = n >= view["min_length"] and float(p) <= view["max_p"]
        else:
            assert n > 0 and keep is not None
            n -= 1
            if not keep:
                continue
            x, i, y, j, _ = line.split()
            a, b = (pair["left"], x), (pair["right"], y)
            for gene, coord in [(a, (c1, i)), (b, (c2, j))]:
                assert pos.setdefault(gene, coord) == coord
            key = tuple(sorted([a, b]))
            if not links[key] or links[key][-1][1] != bid:
                links[key].append((int(n_str), bid))
            context.update((a, b))
    assert n == 0 and links
    return links, context


def verify(path):
    import dendropy

    with zipfile.ZipFile(path) as z:
        assert (
            len(z.namelist()) == len(set(z.namelist())) and sum(a.file_size for a in z.infolist()) < 700 * 1024**2
        )
        meta = z.read("project.json")
        manifest = json.loads(meta)
        p = manifest["project"]
        v = manifest["view"]
        assert v["copytree"]["branch"] == BRANCH
        assert set(v["outgroups"]) == {"Cle", "Cpa"}
        assert not manifest["simulated"]

        def source(k):
            raw = z.read("inputs/" + k)
            assert sha256(raw).hexdigest() == manifest["sources"][k]["sha256"]
            return raw

        def rows(key):
            return parse(z.read(f"results/{key}.tsv"))

        raw = source(p["copy_trees"])
        records = list(parse(raw))
        groups = {r["OG"] for r in records}
        parents = {}
        counts = {}
        members = defaultdict(dict)
        expected = set()
        for row in parse(source(p["orthogroups"])):
            og, fid = row["OG"], row["HOG"]
            genes = {t: [g.strip() for g in row[t].split(",") if g.strip()] for t in TAXA}
            size = tuple(len(genes[t]) for t in TAXA)
            if size == PROFILE:
                expected.add(fid)
            if og not in groups:
                continue
            parents[fid] = og
            counts[fid] = size
            for t, values in genes.items():
                for g in values:
                    assert g not in members[og]
                    members[og][g] = (t, fid)
        assert expected <= parents.keys() and len(expected) > 0
        a, b = list(dict.fromkeys(r["method"] for r in records))
        confidence = {}
        checks = {}
        joint = {}
        if v["copytree"].get("support_method"):
            assert b == ML
        found = defaultdict(dict)
        listed = {}
        leaves = 0
        for row in records:
            k, og = row["method"], row["OG"]
            assert k not in found[og]
            pairs, zero, total, signs = neighbor_pairs(row["newick"], members[og], k == ML)
            confidence.update(signs)
            leaves += total
            found[og][k] = pairs, zero
            for gene, info in members[og].items():
                listed[og, k, f"{info[0]}|{gene}" if k == ML else gene] = (*info, gene)
        for r in rows("copy_tree_members"):
            t, family, gene = listed.pop((r["OG"], r["method"], r["input_tip"]))
            assert (t, family, gene) == (r["taxon"], r["family"], r["gene"])
            assert int(r["project_outgroup"]) == (t in v["outgroups"])
            assert int(r["target_taxon"]) == (t in TARGET)
        assert not listed
        (pair,) = [x for x in p["pairs"] if {x["left"], x["right"]} == set(TARGET)]
        links, context = raw_links(pair, source(pair["blocks"]), v)
        status = Counter()
        tally = {}
        want = {}
        changed = set()
        for r in rows("copy_tree_families"):
            fid, og = r["family"], r["OG"]
            assert fid not in tally and parents[fid] == og and r["branch"] == BRANCH
            size = counts[fid]
            assert int(r["observed_HOG"]) == int(r["expected_HOG"]) == sum(size)
            assert int(r["tree_tips"]) == len(members[og])
            assert int(r["outside_HOG_tips"]) == sum(size[2:]) and int(r["outside_HOG_outgroup_tips"]) == sum(
                size[3:]
            )
            if min(size[:2]) == 0:
                why = "missing_target"
            elif sum(size[2:]) == 0:
                why = "no_outside"
            elif len(members[og]) < 4:
                why = "too_few"
            else:
                why = "tested"
            status[why] += 1
            assert r["status"] == why
            if why != "tested":
                assert not any(r[s] for s in ("groups_A", "groups_B", "shared", "fully_linked", "zero_A", "zero_B"))
                tally[fid] = None
                continue
            ga, za = found[og][a]
            gb, zb = found[og][b]
            x, y = ga[fid], gb[fid]
            if x != y:
                changed.add(fid)
            metrics = dict(
                groups_A=len(x),
                groups_B=len(y),
                shared=len(x & y),
                fully_linked=sum(k in links for k in x & y),
                zero_A=za[fid],
                zero_B=zb[fid],
            )
            for key, value in metrics.items():
                assert int(r[key]) == value, (fid, key, value, r[key])
            tally[fid] = metrics
            for k in x | y:
                want[fid, k] = (k in x, k in y)
        assert tally.keys() == parents.keys()
        n_groups = len(want)
        selected = v["copytree"]["family"]
        group_lookup = {}
        states = Counter()
        for r in rows("copy_tree_groups"):
            fid = r["family"]
            k = tuple(tuple(i) for i in json.loads(r["members_json"]))
            membership = want.pop((fid, k))
            assert membership == (bool(int(r["present_A"])), bool(int(r["present_B"])))
            if b == ML:
                assert membership[1] == ((fid, k) in confidence)
                label = confidence.get((fid, k))
                if label:
                    assert json.loads(r["labels_B_json"]) == [label]
                checks[fid, r["group"]] = label, all(membership) and k in links
            assert int(r["possible"]) == 1 and int(r["fully_linked"]) == (k in links)
            key = "linked" if k in links else "apart" if set(k) <= context else "no_context"
            states[key] += 1
            fields = ("linked", "apart", "no_context", "no_comparison", "conflict")
            assert sum(int(r[s]) for s in fields) == 1 == int(r[key])
            if fid == selected:
                group_lookup[r["group"]] = (k, key)
        assert not want
        for r in rows("copy_tree_links"):
            k, key = group_lookup.pop(r["group"])
            assert r["family"] == selected and r["state"] == key
            assert k == ((r["species1"], r["gene1"]), (r["species2"], r["gene2"]))
            if key == "linked":
                n, bid = min(links[k], key=lambda z: (-z[0], z[1]))
                assert r["representative_block"] == bid and int(r["block_anchors"]) == n
                assert int(r["supporting_blocks"]) == len(links[k])
        assert not group_lookup
        support_summary = {}
        if v["copytree"].get("support_method"):
            joint, params = check_scores(rows, v["copytree"], checks, tally, expected)
            support_summary = dict(support=params)
        else:
            assert "results/copy_tree_support.tsv" not in z.namelist()
        # Join a separate within-species screen only after scoring all selected trees.
        scope = {r["family"]: r for r in rows("within_family_counts") if r["family"] in expected}
        assert scope.keys() == expected
        six = {k for k, r in scope.items() if int(r["hits"]) == 6}

        def subset(ids):
            return dict(
                **(
                    dict(
                        support=Counter(joint[k]["state"] for k in ids),
                        passing_groups=Counter(str(joint[k]["groups"]) for k in ids),
                    )
                    if joint
                    else {}
                ),
                n=len(ids),
                different=sum(k in changed for k in ids),
                same_og_other_hog=sum(sum(counts[k]) < len(members[parents[k]]) for k in ids),
                change=Counter(scope[k]["CAFE_change"] or "missing" for k in ids),
                counts={
                    name: Counter(str(tally[k][name]) for k in ids) for name in next(v for v in tally.values() if v)
                },
            )

        return dict(
            **support_summary,
            verified=True,
            method="terminal-degree adjacency after suppressing a binary drawing root",
            parser=f"DendroPy {dendropy.__version__}",
            project_sha256=sha256(meta).hexdigest(),
            n0_sha256=manifest["sources"][p["orthogroups"]]["sha256"],
            tree_sha256=sha256(raw).hexdigest(),
            branch=BRANCH,
            methods=[a, b],
            ogs=len(found),
            trees=len(records),
            tips=leaves,
            hogs=len(tally),
            group_count=n_groups,
            states=states,
            status=status,
            changed=len(changed),
            profile=dict(zip(TAXA, PROFILE)),
            all_by_copy_number=subset(expected),
            six_self_hits=subset(six),
            others=subset(expected - six),
            note="Selected by copy number. Trees and synteny share data. Results describe this panel only.",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please run without -O.")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("project", type=Path)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    result = verify(args.project)
    txt = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(txt, encoding="utf-8")
    print(txt)
