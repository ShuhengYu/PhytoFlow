"""Audit real, trusted PhytoFlow family-anchor exports using only Python's standard library.

Reads underlying WGDI alignment text, Ks, N0.tsv, and the CAFE5 count tree
independently. This check expects one named native self run per measured taxon,
a standard CAFE5 Base report, short ASCII identifiers and unfiltered blocks.
No executable files from the project are loaded.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from collections import Counter, defaultdict
from hashlib import sha256
from io import StringIO
from pathlib import Path
from zipfile import ZipFile


def check(ok, message):
    if not ok:
        raise ValueError(message)


def tsv(text):
    return csv.DictReader(StringIO(text), delimiter="\t")


def edge(report, branch):
    """Resolve the two columns by walking the CAFE5 ID tree, never by ordinal."""
    src = next(v.split(":", 1)[1] for v in report.splitlines() if v.startswith("# IDs of nodes:"))
    stack = []
    clades = {}
    parents = {}
    for token in re.findall(r"\(|\)|[a-zA-Z0-9_.-]*<\d+>", src):
        if token == "(":
            stack.append([])
        elif token == ")":
            children = stack.pop()
        else:
            if token.startswith("<"):
                tips = frozenset().union(*(clades[c] for c in children))
                parents.update((child, token) for child in children)
            else:
                tips = frozenset([token.split("<")[0]])
            clades[token] = tips
            if stack:
                stack[-1].append(token)
    (child,) = [k for k, v in clades.items() if v == branch]
    return parents[child], child, clades[parents[child]] - branch


def read_blocks(text):
    """Deduplicate by full unordered gene lists, independently of the viewer's rank keys."""
    signatures = {}
    coords = {}
    blocks = {}
    for line in text.splitlines():
        if line.startswith("# Alignment"):
            num = line.split()[2].rstrip(":")
            a, b = re.search(r" (\S+)&(\S+) ", line).groups()
            p = float(re.search(r"pvalue=(\S+)", line)[1])
            blocks[num] = (p, [])
        elif line and not line.startswith("#"):
            g, x, h, y, *_ = line.split()
            for gene, pos in [(g, (a, x)), (h, (b, y))]:
                check(coords.setdefault(gene, pos) == pos, "Inconsistent self ranks.")
            blocks[num][1].append(tuple(sorted((g, h))))
    links = defaultdict(list)
    probs = {}
    diagonal = anchors = 0
    for bid, (p, rows) in blocks.items():
        group = tuple(sorted(rows))
        if group in signatures:
            primary = signatures[group]
            probs[primary] = max(probs[primary], p)
            continue
        signatures[group] = bid
        probs[bid] = p
        for key in rows:
            anchors += 1
            if key[0] == key[1]:
                diagonal += 1
            else:
                links[key].append(bid)
    return (
        links,
        probs,
        coords,
        dict(
            blocks=len(probs),
            anchors=anchors,
            diagonal=diagonal,
            unique=len(links),
            duplicates=anchors - len(links) - diagonal,
        ),
    )


def control_audit(sources, members, paired, scored, found, changes, summary, branch, sisters, view, table):
    """Recreate counts from taxon sets, including taxa for which no self result exists."""
    query = view["paralogs"]
    species = set(sources) - branch
    out = set(view["outgroups"]) - branch
    custom = set(query["selected_controls"])
    choice = {"outside": species, "outgroups": out, "sisters": sisters, "custom": custom}
    controls = choice[query["controls"]]
    check(controls <= species, "A requested control is not outside the focal clade.")
    check({t for t, r in sources.items() if int(r["selected_control"])} == controls, "Control IDs differ.")
    check({t for t, r in sources.items() if int(r["sister"])} == sisters, "Sister IDs differ.")
    copies = {t: Counter(genes.values()) for t, genes in members.items()}
    every, search, retained = Counter(), Counter(), Counter()
    observed = {}
    for name, r in summary.items():
        linked = {t for t in controls if (name, t) in paired}
        measured = scored[name] & controls
        complete = {t for t in measured if paired[name, t][0] == paired[name, t][1]}
        positive = found[name] & controls
        possible = {t for t in controls if copies[t][name] > 1}
        check(positive <= measured <= linked <= possible, "Contradictory control data.")
        if not controls:
            code = "unavailable"
        elif positive:
            code = "hit"
        elif not possible:
            code = "few"
        elif not measured:
            code = "none"
        elif measured < controls:
            code = "some"
        elif complete < controls:
            code = "incomplete"
        else:
            code = "complete"
        for k, v in zip(
            ("n", "multicopy", "anchored", "scored", "complete", "hits"),
            (controls, possible, linked, measured, complete, positive),
            strict=True,
        ):
            check(int(r["control_" + k]) == len(v), "Invalid control count for " + name + " / " + k)
        check(r["control_class"] == code, "Wrong control class for " + name)
        inside = len(found[name] & branch)
        if inside == len(branch):
            every[code] += 1
        ok = {
            "descendant": inside > 0,
            "shared": inside >= 2,
            "all_descendants": inside == len(branch),
            "controls": len(found[name] - branch) > 0,
            "paired": int(r["pairs"]) > 0,
            "all": True,
        }[query["subset"]]
        delta = changes.get(name)
        change = "unlinked" if delta is None else "gain" if delta > 0 else "loss" if delta < 0 else "flat"
        ok = ok and query["change"] in ("all", change) and query["query"].casefold() in name.casefold()
        if ok:
            search[code] += 1
        kept = ok and query["control_state"] in ("all", code)
        check(int(r["retained"]) == int(kept), "Family filter mismatch for " + name)
        if kept:
            retained[code] += 1
    for row in table:
        k = row["control_class"]
        check(k not in observed and int(row["control_n"]) == len(controls), "Unexpected control row.")
        observed[k] = int(row["all_descendants_hit"])
        check(
            observed[k] == every[k]
            and int(row["after_scope_change_search"]) == search[k]
            and int(row["retained"]) == retained[k],
            "Wrong control summary.",
        )
    check(
        set(observed) == {"hit", "complete", "incomplete", "some", "none", "few", "unavailable"}, "Missing class."
    )
    return dict(controls=sorted(controls), all_descendants=observed, before=dict(search), retained=dict(retained))


def verify(path):
    with ZipFile(path) as z:
        check(z.testzip() is None, "Damaged project.")
        m = json.loads(z.read("project.json"))
        p, v = m["project"], m["view"]

        def raw(k):
            data = z.read("inputs/" + k)
            check(sha256(data).hexdigest() == m["sources"][k]["sha256"], "Source digest mismatch.")
            return data.decode("utf-8-sig")

        def result(k):
            return tsv(z.read("results/within_family_" + k + ".tsv").decode("utf-8-sig"))

        check(v["min_length"] == 1 and v["max_p"] == 1 and not m["simulated"], "Use unfiltered real data.")
        event = next(e for e in v["events"] if e["name"] == v["hypothesis"])
        branch = frozenset(event["branch"].split("|"))
        lo, hi = event["interval"]
        parent, child, sisters = edge(raw(p["report"]), branch)
        changes = {r["FamilyID"]: int(r[child]) - int(r[parent]) for r in tsv(raw(p["counts"]))}
        rows = tsv(raw(p["orthogroups"]))
        species = rows.fieldnames[3:]
        genes = {t: {} for t in species}
        ids = []
        for r in rows:
            group = r["HOG"]
            ids.append(group)
            for t in species:
                for token in r[t].split(","):
                    gene = token.strip()
                    if gene:
                        check(gene not in genes[t], "Duplicate N0 membership.")
                        genes[t][gene] = group
        check(len(ids) == len(set(ids)), "Duplicate family.")
        observed = {}
        for row in result("pairs"):
            k = (row["taxon"], *sorted([row["gene1"], row["gene2"]]))
            check(k not in observed, "Pair counted twice.")
            observed[k] = row
        coverage = {r["taxon"]: r for r in result("coverage")}
        check(set(coverage) == set(species), "Unreported taxon.")
        per_group = defaultdict(Counter)
        found = defaultdict(set)
        scored = defaultdict(set)
        paired = defaultdict(lambda: [0, 0])
        per_species = {}
        total_rows = len(observed)
        for run in p["pairs"]:
            t = run["left"]
            if t != run["right"]:
                continue
            check(t not in per_species, "Use only one self run per taxon.")
            accepted = set(json.loads(raw(run["ks_sample"]))["selected"]) if run["ks_sample"] else None
            values = {}
            if run["ks"]:
                for r in tsv(raw(run["ks"])):
                    key = tuple(sorted([r["id1"], r["id2"]]))
                    try:
                        ks = float(r[run["method"]])
                    except (TypeError, ValueError):
                        continue
                    if math.isfinite(ks) and ks >= 0:
                        values[key] = ks
            linked, probs, coords, counts = read_blocks(raw(run["blocks"]))
            stats = Counter(counts)
            stats["members"] = len(coords)
            stats["matched"] = len(genes[t].keys() & coords.keys())
            truth = set()
            positives = set()
            for (u, w), blocks in linked.items():
                g = genes[t].get(u)
                if not g or w not in genes[t]:
                    stats["unmatched"] += 1
                    continue
                if g != genes[t][w]:
                    stats["different"] += 1
                    continue
                truth.add(g)
                choices = blocks if accepted is None else [b for b in blocks if b in accepted]
                ks = values.get((u, w)) if choices else None
                state = (
                    "unsampled"
                    if not choices
                    else "unestimated"
                    if ks is None
                    else "hit"
                    if lo <= ks <= hi
                    else "outside"
                )
                row = observed.pop((t, u, w))
                bid = row["representative_block"]
                check(
                    bid in (choices or blocks)
                    and int(row["supporting_blocks"]) == len(blocks)
                    and float(row["block_filter_p"]) == probs[bid],
                    "Block linkage mismatch.",
                )
                for suffix in ("1", "2"):
                    check(
                        coords[row["gene" + suffix]] == (row["chr" + suffix], row["rank" + suffix]), "Wrong locus."
                    )
                check(
                    row["family"] == g
                    and row["comparison"] == run["name"]
                    and row["state"] == state
                    and (float(row["ks"]) if row["ks"] else None) == ks
                    and row["CAFE_change"] == str(changes.get(g, "")),
                    "Mismatch for " + str((t, g, u, w)),
                )
                stats["within"] += 1
                per_group[g]["pairs"] += 1
                paired[g, t][0] += 1
                if ks is not None:
                    paired[g, t][1] += 1
                    stats["scored"] += 1
                    scored[g].add(t)
                    per_group[g]["scored"] += 1
                if state == "hit":
                    positives.add(g)
                    found[g].add(t)
                    per_group[g]["hits"] += 1
                    stats["hits"] += 1
                elif state != "outside":
                    stats[state] += 1
                    per_group[g][state] += 1
            stats["families"] = len(truth)
            stats["hit_families"] = len(positives)
            for key in ("within", "unmatched", "different", "hits", "scored", "unestimated", "unsampled"):
                stats.setdefault(key, 0)
            for key, n in stats.items():
                check(int(coverage[t][key]) == n, t + " " + key + " count mismatch.")
            per_species[t] = dict(stats)
        check(not observed, "Output contains unsupported pairs.")
        check(
            all(r["reason"] == "missing" for t, r in coverage.items() if t not in per_species),
            "Missing self run not marked.",
        )
        summary = {r["family"]: r for r in result("counts")}
        check(set(summary) == set(ids), "Incorrect HOG universe.")
        cross = Counter()
        outside = Counter()
        all_scored = 0
        for g in ids:
            c = per_group[g]
            desc = len(found[g] & branch)
            controls = len(found[g] - branch)
            if branch <= scored[g]:
                all_scored += 1
            delta = changes.get(g)
            label = "unlinked" if delta is None else "gain" if delta > 0 else "loss" if delta < 0 else "flat"
            cross[desc, label] += 1
            if desc == len(branch):
                outside[len(found[g] - branch)] += 1
            c["hit_descendants"] = desc
            c["hit_controls"] = controls
            for key in ("hit_descendants", "hit_controls", "pairs", "hits", "scored", "unsampled", "unestimated"):
                check(int(summary[g][key]) == c[key], "Mismatch for " + g + " / " + key)
            check(summary[g]["CAFE_change"] == str(changes.get(g, "")), "CAFE mismatch for " + g)
        audit = None
        if "results/within_family_controls.tsv" in z.namelist():
            audit = control_audit(
                coverage, genes, paired, scored, found, changes, summary, branch, sisters, v, result("controls")
            )
        return dict(
            archive=sha256(path.read_bytes()).hexdigest(),
            control_audit=audit,
            interval=[lo, hi],
            method=coverage[next(t for t in per_species)]["ks_method"],
            branch=sorted(branch),
            families=len(ids),
            paired_rows=total_rows,
            reported=per_species,
            CAFE_node_columns={"child": child, "parent": parent},
            CAFE_matched=len(set(ids) & changes.keys()),
            scored_all_descendants=all_scored,
            hit_all_descendants=sum(outside.values()),
            control_hits_in_all_descendants=dict(sorted(outside.items())),
            CAFE_by_descendant_hits={
                n: {i: cross[n, i] for i in ("gain", "loss", "flat", "unlinked")} for n in range(len(branch) + 1)
            },
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    data = verify(args.project)
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf8")
    print(data["families"], "N0 HOGs,", data["paired_rows"], "same-family unordered pairs.")
    print(data["CAFE_by_descendant_hits"])
    print("Hit in every descendant", data["hit_all_descendants"])
