"""Reconcile complete local CAFE5 jobs, with a separate parser of report.cafe.

Takes trusted PhytoFlow job archives. Uses no external executables. The test
requires the input count matrix, the source tree and the detailed Base or Gamma
reconstruction. It intentionally fails for incomplete or summary-only exports.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import re
import sys
from pathlib import Path

import numpy as np
from scipy.stats import false_discovery_control

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from phytoflow.core.archive_data import DataArchive, digest, json_object
from phytoflow.evolution import jobs
from phytoflow.evolution.models import Project, View
from phytoflow.evolution.study import Study


def check(test, message):
    if not test:
        raise ValueError(str(message))


def independent_topology(raw):
    """Reduce a postfixed, node-labelled CAFE tree to its root."""
    node_tree = next(
        x.split(":", 1)[1].strip().rstrip(";") for x in raw.splitlines() if x.startswith("# IDs of nodes:")
    )
    tips = re.findall(r"([^(),<>]+)(<[0-9]+>)", node_tree)
    names = {k: [s] for s, k in tips}
    leaf = {s: k for s, k in tips}
    full = {k: s + k for s, k in tips}
    tree = re.sub(r"[^(),<>]+(?=<[0-9]+>)", "", node_tree)
    parent = {}
    while "(" in tree:
        m = re.search(r"\((<[0-9]+>),(<[0-9]+>)\)(<[0-9]+>)", tree)
        check(m is not None, "Expected a binary report.cafe tree")
        left, right, num = m.groups()
        check(left != right and left in names and right in names and num not in names, "Duplicate nodes")
        names[num] = sorted(names[left] + names[right])
        full[num] = num
        parent[left] = num
        parent[right] = num
        tree = tree[: m.start()] + num + tree[m.end() :]
    check(tree in names and len(names[tree]) == len(tips) == len(leaf), "Incomplete tree")
    return {k: "|".join(v) for k, v in names.items()}, parent, full, leaf


def rows(source, name):
    return csv.reader(io.StringIO(source[name].data.decode("utf-8-sig")), delimiter="\t")


def audit_routes(raw, st, meta, supplied, inferred, species):
    """Recompute route counts using the actual time tree, not the worker parser."""
    with DataArchive(raw, 1024 * 1024**2, 80) as z:
        info = json_object(z.read("result.json", 256 * 1024))
        expected = info["outputs"].get("family_audit.tsv")
        if not expected:
            check("original_families" not in meta["stats"], "Missing family audit")
            return {}
        data = z.read("outputs/family_audit.tsv", 96 * 1024**2, expected)
    side = [set(k.tips) for k in st.tree.root.children]
    limit = meta["parameters"]["max_spread"]
    assigned = set()
    routes = {}
    both = 0
    for row in csv.DictReader(io.StringIO(data.decode("utf8")), delimiter="\t", quoting=csv.QUOTE_NONE):
        family = row["family"]
        check(family not in assigned, "Duplicate route")
        assigned.add(family)
        sent = family in supplied
        kept = family in inferred
        check(int(row["submitted"]) == sent and int(row["reconstructed"]) == kept, "Route mismatch")
        lo, hi, span = [int(row[k]) for k in ("min", "max", "spread")]
        check(hi - lo == span and 0 <= lo <= hi, "Incorrect range")
        if sent:
            counts = list(map(int, supplied[family]))
            check(min(counts) == lo and max(counts) == hi and hi and (not limit or span <= limit), "Input range")
            positive = {name for name, n in zip(species, counts) if n}
            left, right = [len(positive & x) for x in side]
            check([left, right] == [int(row[k]) for k in ("left_present", "right_present")], "Root side membership")
            both += int(bool(left and right))
            check(row["status"] == ("reconstructed" if kept else "no_reconstruction"), "Reconstruction flag")
        else:
            check(
                (row["status"] == "spread" and 0 < limit < span)
                or (row["status"] in ("all_zero", "ingroup_zero") and hi == 0),
                "Exclusion criterion",
            )
        routes[row["status"]] = routes.get(row["status"], 0) + 1
    stats = meta["stats"]
    check(
        len(assigned) == stats["original_families"]
        and set(supplied) <= assigned
        and both == stats["both_root_sides"]
        and routes.get("spread", 0) == stats["spread_removed"]
        and routes.get("all_zero", 0) == stats["all_zero_removed"]
        and routes.get("ingroup_zero", 0) == stats.get("zero_rows_removed", 0),
        "Family accounting",
    )
    return dict(original_families=len(assigned), both_root_sides=both, routes=routes)


def verify(path):
    raw = path.read_bytes()
    meta, data = jobs.extract_result(raw)
    check(
        meta["engine"] == "cafe"
        and set(data) == {"tree", "report", "cafe", "changes", "counts", "tests", "orthogroups"},
        "Use a full CAFE5 job with families.tsv and per-family statistics.",
    )
    receipt = dict(**meta, outputs={k: digest(v.data) for k, v in data.items()}, job_sha256=digest(raw))
    st = Study(Project(**{k: k for k in data}, scale=1, receipts=[receipt]), data)
    tags, parents, full, tips = independent_topology(data["report"].data.decode("utf8"))
    check(set(tags.values()) == set(st.tree.bykey) and len(st.receipts) == 1, "Topology differs")
    counts = rows(data, "counts")
    changes = rows(data, "changes")
    original = rows(data, "orthogroups")
    column = [None, *next(counts)[1:]]
    mapping = {k: column.index(n) for k, n in full.items()}
    delta = [None, *next(changes)[1:]]
    dcol = {k: delta.index(full[k]) for k in parents}
    head = next(original)
    supplied = {r[1]: r[2:] for r in original}
    orig = [(mapping[k], head[2:].index(name)) for name, k in tips.items()]
    inferred = {r[0]: list(map(int, r[1:])) for r in counts}
    check(
        len(supplied) == len(st.observed.ids) and set(inferred) == set(st.matrix.ids) == st.observed.linked,
        "Mismatch in fitted family IDs or missing input family",
    )
    check(
        len(inferred) == meta["stats"]["reconstructed_families"]
        and len(supplied) == meta["stats"]["input_families"],
        "Inconsistent job totals",
    )
    tally = {k: [0, 0] for k in parents}
    seen = set()
    for row in changes:
        fid = row[0]
        check(fid not in seen and fid in inferred, fid)
        seen.add(fid)
        row_counts = [0, *inferred[fid]]
        check(
            all(row_counts[here] == int(supplied[fid][there]) for here, there in orig),
            f"{fid}: inconsistent original counts",
        )
        for node, parent in parents.items():
            diff = row_counts[mapping[node]] - row_counts[mapping[parent]]
            key = tags[node]
            i = st.matrix.lookup[fid]
            check(
                diff == int(row[dcol[node]]) == st.matrix.columns[key][i]
                and st.matrix.counts[key][i] == row_counts[mapping[node]],
                f"{fid}: inconsistent {key}",
            )
            tally[node][0] += diff > 0
            tally[node][1] += diff < 0
    check(seen == inferred.keys(), "Missing reconstructed families")
    for node, counts in tally.items():
        check(tuple(counts) == st.cafe[tags[node]], f"Mismatch of changes for {node}")
    tests = rows(data, "tests")
    next(tests)
    prob = {x[0]: float(x[1]) for x in tests}
    check(prob.keys() == seen, "Incomplete tests")
    raw_p = np.array([prob[k] for k in st.matrix.ids])
    adjusted = false_discovery_control(raw_p, method="bh")
    error = float(max(np.abs(adjusted - np.asarray(st.matrix.adjusted))))
    check(error <= 1e-12, "BH discrepancy")
    totals = st.analyse(View(chart="families")).summary()
    check(int(sum(adjusted <= 0.05)) == totals["bh_families"], "BH summary differs")
    return dict(
        archive=path.name,
        sha256=digest(raw),
        taxa=len(tips),
        branches=len(parents),
        **audit_routes(raw, st, meta, supplied, inferred, head[2:]),
        input_families=len(supplied),
        reconstructed=len(inferred),
        excluded=len(supplied) - len(inferred),
        checked_tip_counts=len(tips) * len(inferred),
        checked_parent_differences=len(parents) * len(inferred),
        p_le_005=int(sum(raw_p <= 0.05)),
        bh_le_005=int(sum(adjusted <= 0.05)),
        max_BH_absdiff=error,
        notes=meta["notes"],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jobs", nargs="+", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    items = [verify(f) for f in args.jobs]
    args.output.write_text(json.dumps(items, indent=2), encoding="utf8")
    for item in items:
        print(item)
