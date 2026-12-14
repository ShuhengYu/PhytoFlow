"""Check PhytoFlow's matched CAFE5 refit against differences computed from raw node counts."""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from validate_cafe5_runs import check, independent_topology, rows, verify

from phytoflow.core.archive_data import digest
from phytoflow.evolution import jobs
from phytoflow.evolution.models import FamilyReference, Project, TimeReference, View
from phytoflow.evolution.study import Study


def direct(data):
    tags, parents, full, _ = independent_topology(data["report"].data.decode("utf8"))
    reader = rows(data, "counts")
    columns = next(reader)
    paths = {(tags[v], tags[p]): (columns.index(full[v]), columns.index(full[p])) for v, p in parents.items()}
    counts = {r[0]: list(map(int, r[1:])) for r in reader}
    return paths, counts


def run(primary, reference, separate_clock=False):
    audits = [verify(f) for f in (primary, reference)]
    sources = {}

    def load(path, prefix):
        raw = path.read_bytes()
        meta, data = jobs.extract_result(raw)
        receipt = dict(**meta, outputs={k: digest(v.data) for k, v in data.items()}, job_sha256=digest(raw))
        files = {}
        for k, v in data.items():
            if prefix and k in ("tree", "orthogroups"):
                if separate_clock and k == "tree":
                    sources["clock_b"] = v
                continue
            files[k] = prefix + k
            sources[prefix + k] = v
        return direct(data), receipt, files

    (edges_a, a), ra, fa = load(primary, "")
    (edges_b, b), rb, fb = load(reference, "refit_")
    comparison = TimeReference(tree="clock_b", scale=1) if separate_clock else None
    project = Project(
        **fa,
        scale=1,
        receipts=[ra],
        time_reference=comparison,
        family_reference=FamilyReference(**fb, receipt=rb, clock="comparison" if comparison else "primary"),
    )
    st = Study(project, sources)
    info = st.analyse(View(chart="refit")).refit
    common = a.keys() & b.keys()
    check(
        info["shared"] == len(common)
        and info["only_a"] == len(a) - len(common)
        and info["only_b"] == len(b) - len(common),
        "Incorrect paired denominator.",
    )
    check(edges_b.keys() <= edges_a.keys() and info["shared_edges"] == len(edges_b), "Unexpected edges.")
    result = []
    for edge, (right, parent) in edges_b.items():
        k = edge[0]
        left, before = edges_a[edge]
        table = Counter()
        tally = Counter()

        def sign(n):
            return 0 if n > 0 else 1 if n == 0 else 2

        matched = st.refit.rows[k]
        check(matched["parent"] == edge[1], "Mismatched parent")
        for name in common:
            x = a[name][left - 1] - a[name][before - 1]
            y = b[name][right - 1] - b[name][parent - 1]
            table[sign(x), sign(y)] += 1
            tally["equal" if x == y else "reverse" if x * y < 0 else "switch" if x * y == 0 else "magnitude"] += 1
        cells = [[table[i, j] for j in range(3)] for i in range(3)]
        check(cells == matched["cells"], "State table mismatch")
        for label in ("equal", "reverse", "switch", "magnitude"):
            check(tally[label] == matched[label], "Change classification mismatch")
        seen = set()
        ledger = st.refit.family_records(k)
        next(ledger)
        for row in ledger:
            _, fid, kind, p1, c1, x, _, _, p2, c2, y, _, _ = row
            check(fid not in seen, "Duplicate family")
            seen.add(fid)
            for records, child, ancestor, p, c, v, missing in (
                (a, left, before, p1, c1, x, "only_b"),
                (b, right, parent, p2, c2, y, "only_a"),
            ):
                if fid not in records:
                    check(p is c is v is None and kind == missing, "Missing value imputation")
                else:
                    check(
                        (p, c, v) == (records[fid][ancestor - 1], records[fid][child - 1], c - p), "Ledger mismatch"
                    )
        check(seen == a.keys() | b.keys(), "Incomplete family union")
        result.append(matched)
    return {
        "inputs": audits,
        "fit_B_clock": st.refit.clock,
        "paired": st.refit.metrics,
        "edges": result,
        "paired_observations": len(common) * len(edges_b),
        "union_ledger_checks": len(a.keys() | b.keys()) * len(edges_b),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("primary", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--separate-clock",
        action="store_true",
        help="Check a full second tree against its own CAFE5 results, using Ma for both trees.",
    )
    args = parser.parse_args()
    out = run(args.primary, args.reference, args.separate_clock)
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf8")
    print(out["paired"])
    print("Paired cells", out["paired_observations"], "ledger rows", out["union_ledger_checks"])
