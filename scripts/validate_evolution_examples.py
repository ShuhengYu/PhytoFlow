"""Offline checks against named WGDI and PGDD example files (bring your own copy).

Run from the source root. This never contacts a server or exports the underlying records.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from phytoflow import __version__
from phytoflow.evolution.study import local_project

WGDI_EXAMPLE = "07fd7553d708e68befae466f0c023446f8ac0489"


def require(condition, note):
    if not condition:
        raise ValueError(str(note))


def fingerprints(root, files):
    return {p.relative_to(root).as_posix(): sha256(p.read_bytes()).hexdigest() for p in files}


def csv_truth(file):
    """Calculate medians and reciprocal coordinate-set equivalence directly from CSV."""
    kept, seen, anchors, raw = {}, set(), {}, 0
    with file.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            raw += 1
            xs, ys, values = [row[k].split("_") for k in ("block1", "block2", "ks")]
            require(len(xs) == len(ys) == len(values) == int(row["length"]), row["id"])
            records = {}
            for x, y, k in zip(xs, ys, values):
                u, v = (row["chr1"], int(x)), (row["chr2"], int(y))
                key = frozenset((u, v))
                score = float(k)
                score = score if score >= 0 and math.isfinite(score) else None
                require(key not in records or records[key] == score, (row["id"], x, y))
                records[key] = score
                if u != v:
                    require(key not in anchors or anchors[key] == score, (row["id"], x, y))
                    anchors[key] = score
            usable = [float(k) for k in values if float(k) >= 0]
            score = median(usable) if usable else None
            reported = float(row["ks_median"])
            require(
                score is None and reported < 0 or score is not None and abs(reported - score) < 0.00005, row["id"]
            )
            identity = frozenset(records)
            if identity not in seen:
                kept[row["id"]] = score
                seen.add(identity)
    return raw, kept, anchors


def validate_wgdi(root):
    output = {}
    for species, directory, lens, paint in (
        ("vvi", "dotplot/vvi161s_vvi161s", "vvi161s.lens", "dotplot/vvi161s.ancestor.txt"),
        (
            "tsi",
            "Karyotype_Evolution_Example/dotplot/tsi13s_tsi13s",
            "tsi13s.sort.lens",
            "Karyotype_Evolution_Example/dotplot/tsi13s_tsi13s/tsi13s.chr.col.txt",
        ),
    ):
        d = root / directory
        csv_file = d / (d.name + ".blockinfo.csv")
        kfile = d / (d.name + ".collinearity.ks")
        files = [csv_file, kfile, d / lens, root / paint]
        raw, expected, pairs = csv_truth(csv_file)

        def run(*, d=d, species=species, **kw):
            pair = dict(name=d.name, left=species, right=species, **kw)
            return local_project(d, dict(pairs=[pair]))

        a = run(blocks=csv_file.name, lens1=lens)
        anchor = a.study.analyse(a.view.model_copy(update={"mode": "anchors"}))
        got = {bid: b.ks for bid, b in a.current.blocks.items()}
        require(expected == got, "Retained block medians differ from the independent CSV reference")
        usable = [k for k in pairs.values() if k is not None]
        require(sorted(usable) == sorted(anchor.current.values.tolist()), "Distinct anchor values differ")
        k = run(ks=kfile.name)
        paintdata = local_project(
            (root / paint).parent, dict(tracks=[dict(species=species, file=Path(paint).name)])
        )
        tracks = paintdata.study.tracks[species]
        record = dict(
            raw_blocks=raw,
            kept_blocks=len(got),
            mirrors=a.current.pair.duplicates,
            anchor_rows=a.current.anchors,
            valid_medians=a.current.fit["n"],
            median=a.current.fit["median"],
            valid_nonself_anchor_pairs=len(usable),
            valid_pairs_in_ks_file=k.current.fit["n"],
            chromosomes=len(tracks),
            segments=sum(map(len, tracks.values())),
        )
        if species == "tsi":
            col = d / (d.name + ".collinearity")
            files.append(col)
            joined = run(blocks=col.name, ks=kfile.name, lens1=lens)
            require(joined.current.blocks.keys() == expected.keys(), "Join differs from CSV")

            def error(x, y):
                require((x is None) == (y is None), "Missing Ks does not match")
                return 0 if x is None else abs(x - y)

            checked = 0
            max_pair_error = max_median_error = 0
            for bid, b in joined.current.blocks.items():
                left = a.current.blocks[bid]
                require((left.c1, left.c2) == (b.c1, b.c2), bid)
                max_median_error = max(max_median_error, error(expected[bid], b.ks))
                for x, y in zip(left.anchors, b.anchors, strict=True):
                    require((x.x, x.y) == (y.x, y.y), bid)
                    max_pair_error = max(max_pair_error, error(x.ks, y.ks))
                checked += b.n
            require(max(max_pair_error, max_median_error) <= 1e-12, "Cross-source Ks disagreement")
            record["max_abs_Ks_difference"] = max_pair_error
            record["max_abs_median_difference"] = max_median_error
            record["anchor_coordinates_and_Ks_cross_checked"] = checked
        record["sha256"] = fingerprints(root, files)
        output[d.name] = record
    return output


def validate_pgdd(root):
    data = {}
    index = {}
    for taxon in ("Bra", "Bol"):
        positions = defaultdict(list)
        with (root / (taxon + ".bed")).open(encoding="utf8") as f:
            for line in f:
                c, g, start, _ = line.split()
                positions[c].append((int(start), g))
        index[taxon] = {
            g: (c, i)
            for c, genes in positions.items()
            for i, (_, g) in enumerate(sorted(genes, key=lambda pair: pair[0]), 1)
        }
    for name, left, right in (("Bra_self", "Bra", "Bra"), ("Bra_Bol", "Bol", "Bra")):
        col = name + ".collinearity"
        spec = dict(name=name, left=left, right=right, blocks=col, gff1=left + ".bed")
        if left != right:
            spec["gff2"] = right + ".bed"
        analysis = local_project(root, dict(pairs=[spec]))
        expected = defaultdict(list)
        with (root / col).open(encoding="utf8") as f:
            for line in f:
                if not line.strip() or line.startswith("#"):
                    continue
                bid, _, g, h, _ = re.match(r"\s*(\d+)-\s*(\d+):\s+(\S+)\s+(\S+)\s+(\S+)", line).groups()
                x, i = index[left][g]
                y, j = index[right][h]
                expected[bid].append((x, i, g, y, j, h))
        require(set(expected) == set(analysis.current.blocks), name)
        for bid, b in analysis.current.blocks.items():
            require(expected[bid] == [(b.c1, r.x, r.g1, b.c2, r.y, r.g2) for r in b.anchors], bid)
        require("ks" not in analysis.available, "Unmeasured Ks must be absent")
        data[name] = dict(
            left=left,
            right=right,
            blocks=len(expected),
            validated_anchors=sum(map(len, expected.values())),
            sha256=fingerprints(root, dict.fromkeys([root / col, root / (left + ".bed"), root / (right + ".bed")])),
        )
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wgdi-example", type=Path, help="WGDI examples checkout at " + WGDI_EXAMPLE)
    parser.add_argument("--pgdd", type=Path, help="Directory with Bra_self/Bra_Bol.collinearity and Bra/Bol.bed")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if not (args.wgdi_example or args.pgdd):
        parser.error("At least one input directory is required.")
    result = {"version": __version__}
    if args.wgdi_example:
        result["example_reference"] = WGDI_EXAMPLE
        result["wgdi"] = validate_wgdi(args.wgdi_example)
    if args.pgdd:
        result["pgdd"] = validate_pgdd(args.pgdd)
    value = json.dumps(result, indent=2, allow_nan=False)
    if args.output:
        args.output.write_text(value + "\n", encoding="utf8")
    print(value)
