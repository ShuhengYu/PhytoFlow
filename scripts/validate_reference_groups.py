"""Audit a trusted native WGDI case with one reference gene-order track.

This script uses only the Python standard library. It expands the input label
track and target coverage rank by rank, constructs connected components on the
ordered anchor path, and checks the exported tables including empty intervals.
Designed for the validation genomes. Coordinates must fit in memory.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import re
from collections import Counter
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows(z, name):
    return list(csv.DictReader(io.StringIO(z.read("results/" + name + ".tsv").decode("utf-8-sig")), delimiter="\t"))


def read(z, token):
    return z.read("inputs/" + token).decode("utf-8-sig").splitlines()


def raw_blocks(z, pair, ref, v):
    ref_index = 0 if pair["left"] == ref else 1
    stream = iter(read(z, pair["blocks"]))
    for line in stream:
        if not line:
            continue
        m = re.match(r"# Alignment (\S+): .*pvalue=(\S+) N=(\d+) ([^&]+)&(\S+) (?:plus|minus)", line)
        require(m, "Need original WGDI Alignment records")
        label, p, n, *chrom = m.groups()
        points = []
        for _ in range(int(n)):
            r = next(stream).split()
            xy = [int(r[1]), int(r[3])]
            points.append((xy[1 - ref_index], xy[ref_index]))
        if float(p) <= v["max_p"] and len(points) >= v["min_length"]:
            sign = 1 if (points[-1][0] - points[0][0]) * (points[-1][1] - points[0][1]) >= 0 else -1
            yield label, float(p), chrom[1 - ref_index], chrom[ref_index], sorted(points), sign


def compute(z, project, view, minimum, gap):
    ref = view["reference"]
    (track,) = [x for x in project["tracks"] if x["species"] == ref and x["unit"] == "order"]
    features = {}
    groups = {}
    junction = {}
    for line in read(z, track["file"]):
        if line.startswith(("chr\tstart", "#")) or not line.strip():
            continue
        c, x, y, label = line.split()[:4]
        groups.setdefault(c, []).append((int(x), int(y), label))
        for r in range(int(x), int(y) + 1):
            require((c, r) not in features, "Reference overlap")
            features[c, r] = (int(x), int(y), label)
    for c, intervals in groups.items():
        intervals.sort()
        for a, b in zip(intervals, intervals[1:]):
            if a[-1] != b[-1]:
                junction[c, a, b] = len(junction) + 1
    evidence = []
    overview = {}
    chain_table = []
    crossings = []
    gaps = []
    for pair in project["pairs"]:
        if ref not in (pair["left"], pair["right"]) or pair["left"] == pair["right"]:
            continue
        target = pair["right"] if pair["left"] == ref else pair["left"]
        name = pair["name"]
        lens = read(z, pair["lens2" if pair["left"] == ref else "lens1"])
        coverage = {(name, line.split()[0], i): set() for line in lens for i in range(1, int(line.split()[2]) + 1)}
        raw = Counter()
        for block, p, t, c, points, sign in raw_blocks(z, pair, ref, view):
            raw["filtered_blocks"] += 1
            raw["observed"] += len(points)
            multi = [Counter(axis) for axis in zip(*points)]
            # Classify vertices first, then remove invalid edges of the path.
            labels = []
            for x, y in points:
                value = features.get((c, y))
                if multi[0][x] > 1 or multi[1][y] > 1:
                    raw["collisions"] += 1
                    value = None
                elif value is None:
                    raw["unmapped"] += 1
                labels.append(value)
            valid_edges = set()
            for i, ((a, b), (x, y)) in enumerate(zip(points, points[1:]), 1):
                if 1 <= x - a <= gap and 1 <= sign * (y - b) <= gap and labels[i] and labels[i - 1]:
                    valid_edges.add(i)
            cuts = [i for i in range(len(points)) if i not in valid_edges or labels[i - 1] != labels[i]]
            cuts.append(len(points))
            pieces = {}
            orientation = "forward" if sign == 1 else "reverse"
            for i, j in zip(cuts, cuts[1:]):
                if labels[i] is None:
                    continue
                if j - i < minimum:
                    raw["short"] += j - i
                    continue
                raw["retained"] += j - i
                raw["runs"] += 1
                f, g, label = labels[i]
                (a, b), (x, y) = points[i], points[j - 1]
                chain_table.append((name, target, block, label, t, a, x, c, b, y, f, g, orientation, j - i))
                for k in range(a, x + 1):
                    coverage[name, t, k].add(label)
                pieces[i] = j
            kept = sorted(pieces)
            for i, j in zip(kept, kept[1:]):
                end = pieces[i]
                if end == j and j not in valid_edges:
                    continue
                left, right = (labels[i], labels[j]) if sign == 1 else (labels[j], labels[i])
                if (c, left, right) not in junction:
                    continue
                k = junction[c, left, right]
                a, b = points[end - 1]
                x, y = points[j]
                entry = (
                    k,
                    target,
                    name,
                    t,
                    block,
                    orientation,
                    labels[i][2],
                    labels[j][2],
                    a,
                    x,
                    b,
                    y,
                    end - i,
                    pieces[j] - j,
                    p,
                )
                if end == j:
                    crossings.append(entry)
                else:
                    mid = points[end:j]
                    if (
                        x - a > gap
                        or abs(y - b) > gap
                        or any(multi[0][u] > 1 or multi[1][w] > 1 or not left[1] < w < right[0] for u, w in mid)
                    ):
                        continue
                    if all((points[n][1] - points[n - 1][1]) * sign > 0 for n in range(end, j + 1)):
                        gaps.append(entry + (tuple(mid),))
        evidence.append(coverage)
        sizes = Counter(len(v) for v in coverage.values())
        overview[name] = dict(
            **raw,
            total=len(coverage),
            single=sizes[1],
            uncovered=sizes[0],
            multiple=len(coverage) - sizes[1] - sizes[0],
            no_anchors=0,
        )
    table = {k: s for result in evidence for k, s in result.items()}
    return overview, table, chain_table, crossings, junction, gaps


def audit(path, sweep=False):
    with ZipFile(path) as z:
        m = json.loads(z.read("project.json"))
        p, v = m["project"], m["view"]
        require(v["paint_mode"] == "groups", "Expected group projection")
        minimum, gap = v["paint_min"], v["paint_gap"]
        overview, table, chains, crossings, junction, gaps = compute(z, p, v, minimum, gap)
        checked = len(table)
        for r in rows(z, "projection"):
            name, c = r["comparison"], r["target_chr"]
            expected = set(json.loads(r["reference_groups_json"]))
            a, b = int(r["first_rank"]), int(r["last_rank"])
            require(
                len(expected) == int(r["distinct_reference_groups"]) and int(r["length"]) == b - a + 1,
                "Interval length or multiplicity differs",
            )
            for k in range(a, b + 1):
                require(table.pop((name, c, k), None) == expected, f"Rank mismatch or duplicate {name}/{c}/{k}")
        require(not table, "Missing target ranks")
        found = rows(z, "projection_qc")
        require(len(found) == len(overview), "Missing QC rows")
        for r in found:
            for field in "filtered_blocks observed collisions unmapped short retained runs no_anchors".split():
                require(
                    overview[r["comparison"]].get(field, 0) == int(r[field]),
                    f"Incorrect QC: {r['comparison']} {field}",
                )
        actual = []
        for r in rows(z, "projection_runs"):
            actual.append(
                (
                    r["comparison"],
                    r["target"],
                    r["block"],
                    r["group"],
                    r["target_chr"],
                    int(r["first_rank"]),
                    int(r["last_rank"]),
                    r["ref_chr"],
                    int(r["ref_at_first"]),
                    int(r["ref_at_last"]),
                    int(r["ref_segment_start"]),
                    int(r["ref_segment_end"]),
                    r["relative_orientation"],
                    int(r["anchors"]),
                )
            )
        require(Counter(actual) == Counter(chains), "Run identities or boundaries differ")
        hits, seen = [], set()
        expected = Counter(x[0] for x in crossings)
        for r in rows(z, "projection_boundaries"):
            k = int(r["boundary"])
            seen.add(k)
            require(int(r["spanning_blocks"]) == expected[k], "Wrong boundary total")
            require(
                int(r["within_step_limit"]) == int(int(r["right_start"]) - int(r["left_end"]) <= gap),
                "Gap eligibility differs",
            )
            if r["block"]:
                hits.append(
                    (
                        k,
                        r["target"],
                        r["comparison"],
                        r["target_chr"],
                        r["block"],
                        r["relative_orientation"],
                        r["group_before"],
                        r["group_after"],
                        int(r["target_before"]),
                        int(r["target_after"]),
                        int(r["ref_before"]),
                        int(r["ref_after"]),
                        int(r["n_before"]),
                        int(r["n_after"]),
                        float(r["parent_p_max"]),
                    )
                )
        require(Counter(hits) == Counter(crossings) and seen == set(junction.values()), "Boundary support differs")
        additional = []
        for r in rows(z, "projection_boundary_gaps"):
            x = list(map(int, r["gap_target_ranks"].split(",")))
            y = list(map(int, r["gap_ref_ranks"].split(",")))
            require(len(x) == len(y) == int(r["gap_count"]), "Missing gap ranks")
            additional.append(
                (
                    int(r["boundary"]),
                    r["target"],
                    r["comparison"],
                    r["target_chr"],
                    r["block"],
                    r["relative_orientation"],
                    r["group_before"],
                    r["group_after"],
                    int(r["target_before"]),
                    int(r["target_after"]),
                    int(r["ref_before"]),
                    int(r["ref_after"]),
                    int(r["n_before"]),
                    int(r["n_after"]),
                    float(r["parent_p_max"]),
                    tuple(zip(x, y)),
                )
            )
        require(Counter(gaps) == Counter(additional), "Gap candidates differ")

        def summary(records):
            return {
                f"{c}:{a[2]}/{b[2]}": sorted(
                    [f"{t}:{k}:{direction}" for num, t, _, k, _, direction, *_ in records if num == i]
                )
                for (c, a, b), i in junction.items()
            }

        result = dict(
            archive_sha256=sha256(path.read_bytes()).hexdigest(),
            rank_checks=checked,
            overview=overview,
            runs=len(chains),
            boundaries=len(seen),
            crossings=len(crossings),
            minimum=minimum,
            gap=gap,
            support=summary(crossings),
            gap_cases=len(gaps),
            gap_support=summary(gaps),
        )
        if sweep:
            result["sensitivity"] = []
            for n, g in ((5, 25), (10, 25), (20, 10), (20, 25), (30, 25), (40, 25), (20, 50)):
                counts, _, _, spans, _map, others = compute(z, p, v, n, g)
                result["sensitivity"].append(
                    dict(minimum=n, gap=g, overview=counts, support=summary(spans), gap_support=summary(others))
                )
        return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("project", type=Path)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--sweep", action="store_true")
    args = ap.parse_args()
    result = audit(args.project, args.sweep)
    args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print({k: v for k, v in result.items() if k not in ("sensitivity", "support", "gap_support", "overview")})
