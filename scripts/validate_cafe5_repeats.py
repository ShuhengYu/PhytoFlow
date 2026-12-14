"""Measure stochastic variability of repeated CAFE5 Base jobs from trusted ZIPs.

Compare matched IDs, input digests, reconstructions, raw P and BH screens
separately. Use a BH step-up cutoff independently of the app's adjusted values.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile


def check(ok, why):
    if not ok:
        raise ValueError(why)


def cutoff(p):
    ordered = sorted(p.values())
    threshold = max((x for i, x in enumerate(ordered, 1) if x <= 0.05 * i / len(p)), default=-1)
    return {k for k, x in p.items() if x <= threshold}


def compare(paths):
    check(len(paths) >= 2, "Supply at least two independently executed Base results.")
    results = []
    sets = []
    calls = Counter()
    tests = Counter()
    for i, file in enumerate(paths):
        with ZipFile(file) as z:
            info = json.loads(z.read("result.json"))
            check(info["engine"] == "cafe" and info["stats"]["model"] == "Base", "Need CAFE Base jobs.")

            def read(key):
                return z.read("outputs/" + key)

            def data(key):
                return csv.reader(io.StringIO(read("Base_" + key).decode("utf-8-sig")), delimiter="\t")

            match = {
                "families": sha256(read("families.tsv")).hexdigest(),
                "time": sha256(read("time.nwk")).hexdigest(),
                "parameters": info["parameters"],
                "inputs": info["inputs"],
            }
            ch = data("change.tab")
            header = next(ch)
            ids = {}
            for r in ch:
                check(r[0] not in ids and len(r) == len(header), "Duplicate or short change row.")
                ids[r[0]] = tuple(map(int, r[1:]))
            rows = data("family_results.txt")
            next(rows)
            p = {}
            for r in rows:
                check(r[0] not in p and 0 <= float(r[1]) <= 1, "Duplicate or invalid family test.")
                p[r[0]] = float(r[1])
            check(p.keys() == ids.keys(), "Unpaired changes and tests.")
            if not i:
                origin, columns, reference, primary = match, header, ids, p
            check(
                origin == match and columns == header and primary.keys() == p.keys(),
                "The fitted tree, table, job parameters, IDs or node labels differ.",
            )
            differences = sum(x != y for f, values in ids.items() for x, y in zip(reference[f], values))
            positive = min((x for x in p.values() if x > 0), default=None)
            selected = cutoff(p)
            sets.append(selected)
            calls.update(selected)
            tests.update(k for k, x in p.items() if x <= 0.05)
            diagnostic = len(cutoff({k: x or positive for k, x in p.items()})) if positive is not None else None
            results.append(
                dict(
                    archive_sha256=sha256(file.read_bytes()).hexdigest(),
                    estimated_lambda=info["stats"]["lambda"],
                    differences_vs_first=differences,
                    raw_differences=sum(p[k] != primary[k] for k in p),
                    raw_pass=sum(x <= 0.05 for x in p.values()),
                    zero=sum(x == 0 for x in p.values()),
                    positive_min=positive,
                    bh_pass=len(selected),
                    bh_zero=sum(p[k] == 0 for k in selected),
                    bh_switch_vs_first=len(selected ^ sets[0]),
                    bh_raise_zeros=diagnostic,
                )
            )

    def hist(counter):
        dist = Counter(counter[k] for k in primary)
        return [dist[i] for i in range(len(paths) + 1)]

    return dict(
        families=len(primary),
        input_sha256=origin["families"],
        tree_sha256=origin["time"],
        parameters=origin["parameters"],
        runs=results,
        ever_bh=len(set.union(*sets)),
        always_bh=len(set.intersection(*sets)),
        raw_pass_frequency=hist(tests),
        bh_pass_frequency=hist(calls),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jobs", nargs="+", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    out = compare(args.jobs)
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf8")
    print(out["families"], "families. BH never to always", out["bh_pass_frequency"])
    print("Different delta cells", [r["differences_vs_first"] for r in out["runs"]])
