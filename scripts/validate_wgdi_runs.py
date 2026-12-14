"""Recount PhytoFlow/WGDI 0.75 result archives without running any analysis tool.

Read only trusted outputs generated locally. The reference count uses WGDI's raw
CSV columns and GFF indices. The client under test separately reads collinearity.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from phytoflow import __version__
from phytoflow.core.archive_data import DataArchive, digest, json_object
from phytoflow.evolution.jobs import extract_result
from phytoflow.evolution.models import Pair, Project, View
from phytoflow.evolution.study import Source, Study


def verify(test, message):
    if not test:
        raise ValueError(str(message))


def check_job(path):
    verify(0 < path.stat().st_size <= 256 * 1024**2, "Large job archive. Review separately.")
    buf = path.read_bytes()
    info, data = extract_result(buf)
    verify(info["engine"] == "wgdi", "Not WGDI.")
    same = info["parameters"]["self"]
    method = info["parameters"]["method"]
    with DataArchive(buf, 1024 * 1024**2, 80) as z:
        record = json_object(z.read("result.json", 256 * 1024))

        def raw(name):
            contents = z.read("outputs/" + name, 48 * 1024**2)
            verify(digest(contents) == record["outputs"][name], name)
            return contents

        csv_data = raw("blockinfo.csv")

        def ranks(side):
            positions = {}
            for line in raw(side + ".gff").decode().splitlines():
                r = line.split()
                positions[r[1]] = (r[0], int(r[5]))
            return positions

        a = ranks("a")
        b = a if same else ranks("b")
    pair = Pair(name="comparison", left="A", right="A" if same else "B", method=method, **{k: k for k in data})

    def read(spec, files):
        return Study(Project(pairs=[spec]), files)

    complete = read(pair, data)
    spec = pair.model_copy(update={"ks": "", "method": "blockinfo"})
    compact = read(spec, dict(data, blocks=Source("blockinfo.csv", csv_data)))
    rows = list(csv.DictReader(io.StringIO(csv_data.decode("utf8"))))
    refs = defaultdict(list)
    extents = []
    for k in ("lens1", "lens2"):
        sizes = {s[0]: int(s[2]) for s in (line.split() for line in data[k].data.decode().splitlines())}
        verify(sum(sizes.values()) <= 1_000_000, "Large reference. Inspect separately.")
        extents.append(sizes)
    truth = [defaultdict(set), defaultdict(set)]
    total = 0
    for row in rows:
        coords = [[int(x) for x in row[f"block{i}"].split("_")] for i in (1, 2)]
        verify(len(coords[0]) == len(coords[1]) == int(row["length"]), row["id"])
        total += len(coords[0])
        coords1 = [(row["chr1"], x) for x in coords[0]]
        coords2 = [(row["chr2"], x) for x in coords[1]]
        key = tuple(sorted(tuple(sorted(p)) for p in zip(coords1, coords2))) if same else row["id"]
        refs[key].append((row["id"], float(row["pvalue"])))
        if not same:
            for side, track in enumerate((coords1, coords2)):
                start = track[0][1]
                end = track[-1][1]
                for rank in range(min(start, end), max(start, end) + 1):
                    truth[side][(track[0][0], rank)].add(row[f"chr{2 - side}"])
    expected = {vals[0][0]: max(p for _, p in vals) for vals in refs.values()}
    raw_p_count = sum(vals[0][1] <= 0.05 for vals in refs.values())
    threshold_count = sum(p <= 0.05 for p in expected.values())
    differing = sum(len({p for _, p in vals}) > 1 for vals in refs.values())
    crossing = sum(min(p for _, p in vals) <= 0.05 < max(p for _, p in vals) for vals in refs.values())
    result = dict(
        archive=path.name,
        sha256=digest(buf),
        wgdi=info["stats"]["wgdi"],
        self_pair=same,
        genes=[len(a), len(b)],
        raw_blocks=len(rows),
        raw_anchors=total,
        retained=len(expected),
        duplicate_blocks=len(rows) - len(expected),
        different_p=differing,
        straddling_005=crossing,
        first_p_le_005=raw_p_count,
        all_directions_le_005=threshold_count,
    )
    verify(total == info["stats"]["anchor_rows"] and len(rows) == info["stats"]["blocks"], "Worker totals.")
    samples = []
    for study in (complete, compact):
        analysis = study.analyse(View())
        sm = analysis.current
        verify({k: v.filter_p for k, v in sm.blocks.items()} == expected, "Distinct blocks or P-values.")
        verify(len(study.analyse(View(max_p=0.05)).current.blocks) == threshold_count, "P gate.")
        samples.append(sm)
    if same:
        rows_rev = csv_data.decode().splitlines()
        rev = (rows_rev[0] + "\n" + "\n".join(reversed(rows_rev[1:])) + "\n").encode()
        reverse = read(spec, dict(data, blocks=Source("reverse.csv", rev)))
        check = reverse.analyse(View(max_p=0.05))
        verify(len(check.current.blocks) == threshold_count, "Order-dependent self comparison.")
        result["reverse_csv_le_005"] = len(check.current.blocks)
    else:
        result["coverage"] = []
        for i, side in enumerate(("A", "B")):
            wanted = truth[i]
            exp = Counter(len(x) for x in wanted.values())
            n = sum(extents[i].values())
            exp[0] = n - len(wanted)
            analysis = complete.analyse(View(reference=side))
            row = analysis.depth.rows[0]
            verify(analysis.depth.total == n and Counter(row["counts"]) == exp, "Depth histogram.")
            tested = 0
            for c, lo, hi, level in row["intervals"]:
                for k in range(lo, hi + 1):
                    verify(level == len(wanted.get((c, k), ())), "Depth rank.")
                    tested += 1
            verify(tested == n, "Rank count.")
            painting = complete.analyse(View(reference=("B" if side == "A" else "A"))).projection.rows[0]
            painted = 0
            for c, bands in painting["bands"].items():
                for lo, hi, col in bands:
                    for k in range(lo, hi + 1):
                        verify(set(col) == set(wanted.get((c, k), ())), "Chromosome painting.")
                        painted += 1
            verify(painted == n, "Painting denominator.")
            result["coverage"].append(
                dict(
                    side=side,
                    total=n,
                    covered=n - exp[0],
                    at_least_two=n - exp[0] - exp[1],
                    at_least_three=n - exp[0] - exp[1] - exp[2],
                )
            )
    n_anchors = 0
    ref, small = samples
    deltas = []
    for key, block in ref.blocks.items():
        other = small.blocks[key]
        verify(len(block.anchors) == len(other.anchors), ("anchor count", key))
        for u, v in zip(block.anchors, other.anchors):
            verify(a[u.g1] == (block.c1, u.x) and b[u.g2] == (block.c2, u.y), ("GFF position", key))
            verify((u.x, u.y) == (v.x, v.y) and (block.c1, block.c2) == (other.c1, other.c2), ("CSV position", key))
            verify((u.ks is None) == (v.ks is None), ("Missing Ks", key))
            if u.ks is not None:
                deltas.append(abs(u.ks - v.ks))
            n_anchors += 1
        if block.ks is not None:
            verify(other.ks is not None and abs(other.ks - block.ks) < 1e-12, ("Median Ks", key))
    verify(max(deltas, default=0) < 1e-12, "Ks values differ.")
    result.update(
        checked_anchors=n_anchors,
        checked_Ks=len(deltas),
        max_abs_Ks_error=max(deltas, default=None),
        valid_block_medians=len(ref.values),
        median_of_block_medians=median(ref.values) if len(ref.values) else None,
    )
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs="+", type=Path, help="Trusted WGDI job ZIP(s) or a directory of those ZIPs")
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    records = []
    for path in args.files:
        for f in sorted(path.glob("*.zip")) if path.is_dir() else [path]:
            item = check_job(f)
            print(f.name, item["raw_blocks"], item["retained"], item["checked_anchors"], flush=True)
            records.append(item)
    verify(records, "No input archives.")
    args.output.write_text(
        json.dumps(dict(phytoflow=__version__, records=records), indent=2, allow_nan=False), encoding="utf8"
    )
