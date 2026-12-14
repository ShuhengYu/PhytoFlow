"""Enumerate the six assignments in each 3:3 family of the five-plant ML example.

Run unoptimized Python 3.10+ against Examples/02_Protein_ML.zip. Only reads
data. No application or project code is imported. Structural constraints
are rebuilt from WGDI text. Pair membership uses copy_tree_groups.tsv, which
can be checked from Newick files with validate_copy_trees.py.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import io
import itertools
import json
import re
import zipfile
from pathlib import Path

TARGET = ("Bol", "Bra")
REFS = ("Ath", "Cle", "Cpa")
LIMITS = (1.0, 0.1, 0.05, 0.02, 0.01)
SIZES = (1, 10, 25, 50, 100)


def rows(data):
    return csv.DictReader(io.StringIO(data.decode("utf-8-sig")), delimiter="\t")


def parse_members(data):
    cases = {}
    lookup = {}
    for r in rows(data):
        members = {t: sorted(x.strip() for x in r[t].split(",") if x.strip()) for t in TARGET + REFS}
        if [len(v) for v in members.values()] != [3, 3, 1, 1, 1]:
            continue
        fid = r["HOG"]
        assert fid not in cases
        cases[fid] = members
        for t, ids in members.items():
            for g in ids:
                assert (t, g) not in lookup
                lookup[t, g] = fid
    assert len(cases) == 242
    return cases, lookup


def blocks(data, pair, lookup, positions, edges):
    count = 0
    seen = set()
    for line in data.decode("utf-8-sig").splitlines():
        if not line.strip():
            continue
        if line.startswith("#"):
            m = re.fullmatch(
                r"# Alignment (\S+): score=\S+ pvalue=(\S+) N=(\d+) (\S+)&(\S+) (?:plus|minus)",
                line,
            )
            assert not count and m
            bid, p, n, c1, c2 = m.groups()
            assert bid not in seen and 0 <= float(p) <= 1 and int(n) > 0
            seen.add(bid)
            count = int(n)
            continue
        assert count > 0
        count -= 1
        u, i, v, j, _ = line.split()
        x = (pair["left"], u)
        y = (pair["right"], v)
        for z, pos in ((x, (c1, int(i))), (y, (c2, int(j)))):
            if z in lookup:
                assert positions.setdefault(z, pos) == pos
        if x in lookup and lookup.get(y) == lookup[x]:
            edges[frozenset((x, y))].append((int(n), float(p)))
    assert not count and seen


def data_from(path):
    with zipfile.ZipFile(path) as z:
        assert len(set(z.namelist())) == len(z.namelist()) and sum(f.file_size for f in z.infolist()) <= 384 * 2**20
        b = z.read("project.json")
        assert sha256(b).hexdigest() == z.read("project.sha256").decode().strip()
        manifest = json.loads(b)
        p = manifest["project"]
        assert not manifest["simulated"] and set(manifest["view"]["outgroups"]) == {
            "Cle",
            "Cpa",
        }

        def source(k):
            data = z.read("inputs/" + k)
            assert sha256(data).hexdigest() == manifest["sources"][k]["sha256"]
            return data

        cases, lookup = parse_members(source(p["orthogroups"]))
        pairs = set()
        positions = {}
        edges = defaultdict(list)
        for pair in p["pairs"]:
            t, u = pair["left"], pair["right"]
            if t == u or not ({t, u} & set(TARGET)):
                continue
            key = tuple(sorted((t, u)))
            assert key not in pairs
            pairs.add(key)
            blocks(source(pair["blocks"]), pair, lookup, positions, edges)
        assert len(pairs) == 7
        shared = defaultdict(set)
        group_file = "copy_tree_groups.tsv"
        details = z.read("results/" + group_file)
        assert sha256(details).hexdigest() == json.loads(z.read("results.sha256.json"))[group_file]
        for row in rows(details):
            fid = row["family"]
            if fid not in cases:
                continue
            assert row["branch"] == "Bol|Bra" and row["method_A"] == "Gene_Trees" and "IQ-TREE" in row["method_B"]
            if row["present_A"] != row["present_B"] or row["present_A"] != "1":
                continue
            members = json.loads(row["members_json"])
            ids = dict(members)
            assert len(members) == 2 and all(lookup[t, ids[t]] == fid for t in TARGET)
            pair = tuple(ids[t] for t in TARGET)
            assert int(row["linked"]) == int(frozenset(zip(TARGET, pair)) in edges)
            shared[fid].add(pair)
        for value in shared.values():
            assert all(len({pair[j] for pair in value}) == len(value) for j in (0, 1))
    return cases, edges, shared


def enumerate_family(fid, members, raw, shared, size, gate):
    def hits(x, y):
        return any(n >= size and p <= gate for n, p in raw.get(frozenset((x, y)), ()))

    left, right = [members[t] for t in TARGET]
    edges = {(x, y) for x in left for y in right if hits(("Bol", x), ("Bra", y))}
    options = [set(zip(left, perm)) for perm in itertools.permutations(right)]
    good = [k for k, choice in enumerate(options) if choice <= edges]
    fixed = set.intersection(*(options[k] for k in good)) if good else set()
    paired = options.index(shared) if len(shared) == 3 else None
    counts = {t: sum(hits((sp, id_), (t, members[t][0])) for sp in TARGET for id_ in members[sp]) for t in REFS}
    return dict(
        family=fid,
        min_anchors=size,
        max_p=gate,
        direct=len(edges),
        feasible=len(good),
        obligate=len(fixed),
        shared_on_trees=len(shared),
        tree_compatible=int(paired in good) if paired is not None else None,
        unique_agreement=int(paired == good[0]) if len(good) == 1 and paired is not None else None,
        tree_code=paired,
        feasible_codes="|".join(map(str, good)),
        **counts,
    )


def tabulate(cases, edges, shared):
    summary = []
    for size, gate in itertools.product(SIZES, LIMITS):
        table = [
            enumerate_family(fid, member, edges, shared[fid], size, gate) for fid, member in sorted(cases.items())
        ]
        agree = [r for r in table if r["shared_on_trees"] == 3]

        def dist(records):
            return dict(sorted(Counter(r["feasible"] for r in records).items()))

        full_refs = {t: sum(r[t] == 6 for r in table) for t in REFS}
        all_three = sum(all(r[t] == 6 for t in REFS) for r in table)
        summary.append(
            dict(
                min_anchors=size,
                max_p=gate,
                all=dist(table),
                paired_trees=dist(agree),
                paired=len(agree),
                among_paired_compatible=sum(r["tree_compatible"] for r in agree),
                among_paired_unique=sum(r["feasible"] == 1 for r in agree),
                unique_agreement=sum(r["unique_agreement"] or 0 for r in agree),
                six_links=full_refs,
                all_three=all_three,
            )
        )
        yield from table
    yield summary


def run(project, output, table_file):
    if not __debug__:
        raise RuntimeError("Run Python without -O.")
    cases, edges, shared = data_from(project)
    records = list(tabulate(cases, edges, shared))
    summary = records.pop()
    assert len(records) == 6050 and len(summary) == 25
    with table_file.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=records[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    result = dict(
        sha256=sha256(project.read_bytes()).hexdigest(),
        cases=len(cases),
        settings=len(summary),
        members_per_family=dict(Bol=3, Bra=3, Ath=1, Cle=1, Cpa=1),
        observations=len(records),
        coding="Sorted Bol IDs. Codes 0 through 5 enumerate permutations of sorted Bra IDs in lexical order.",
        limits="All directly anchored bijections, without tree rooting or Ks. Equal membership is an input restriction. "
        "No biological truth labels. The graph edges, thresholds and trees are dependent.",
        summary=summary,
        table_sha256=sha256(table_file.read_bytes()).hexdigest(),
    )
    with output.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
    print(f"{len(cases)} families, {len(summary)} settings, {len(records)} rows")
    for row in (summary[0], summary[2]):
        print(row)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("project", type=Path)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--table", type=Path, required=True)
    args = ap.parse_args()
    run(args.project, args.output, args.table)
