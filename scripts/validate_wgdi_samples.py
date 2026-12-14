"""Independently audit local WGDI Ks samples against matching complete job ZIPs.

Use on trusted, locally generated samples. Never executes any workflow. When
--normalized is provided it writes new input folders with all directions of
each sampled block, including reciprocal P-values from older single-direction
samples. All counts, pairs and medians must match the original jobs.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


def check(x, msg):
    if not x:
        raise ValueError(str(msg))


def content_hash(data):
    return hashlib.sha256(data).hexdigest()


def pair_key(a, b):
    return (a, b) if a < b else (b, a)


def population(raw, a, b):
    """Independent parser of WGDI native output in its original order."""
    groups = defaultdict(list)
    ids = set()
    for hit in re.finditer(rb"^# Alignment [^\n]+\n(?:[^\n#][^\n]*\n?)+", raw, re.M):
        data = hit[0].decode().replace("\r\n", "\n").rstrip() + "\n"
        title, *rows = data.splitlines()
        ident = title.split()[2].strip(":")
        check(ident.isdigit() and ident not in ids, title)
        ids.add(ident)
        check(len(rows) == int(re.search(r"N=(\d+)", title)[1]), ident)
        p = float(re.search(r"pvalue=([^ ]+)", title)[1])
        anchors = []
        for row in rows:
            g, i, h, j = row.split()[:4]
            anchors.append((g, int(i), h, int(j)))
        keys = sorted(pair_key(g, h) if a == b else (g, h) for g, _, h, _ in anchors)
        rank = content_hash(
            json.dumps(["PhytoFlow.WGDI.sample.v1", a, b, keys], separators=(",", ":")).encode("ascii")
        )
        groups[rank].append((ident, p, anchors, data))
    check(len(ids) == raw.count(b"# Alignment ") > 0, "Incomplete structural record")
    return groups


def read_ks(folder, expected):
    from phytoflow.core.archive_data import json_object

    found = {}
    partial, negative, missing, zeros = 0, 0, 0, 0
    with (folder / "pairs.ks").open(encoding="utf8", newline="") as f:
        table = csv.reader(f, delimiter="\t")
        header = next(table)
        k = header.index("ks_NG86")
        for line in table:
            if not line:
                continue
            check(len(line) in (2, len(header)), "Ragged Ks row")
            key = pair_key(*line[:2])
            check(key not in found and key in expected, key)
            if len(line) == 2:
                partial += 1
                val = None
            elif line[k].strip().lower() in ("", ".", "-", "na", "nan", "n/a", "null", "none"):
                missing += 1
                val = None
            else:
                val = float(line[k])
                if not math.isfinite(val) or val < 0:
                    negative += 1
                    val = None
                elif val == 0:
                    zeros += 1
            found[key] = val
    meta = json_object((folder / "verified.json").read_bytes())
    valid = [x for x in found.values() if x is not None]
    absent = expected - found.keys()
    misses = {key for key in expected if found.get(key) is None}
    check(
        meta["collinear_pairs"] == len(expected)
        and meta["partial_Ks_rows"] == partial
        and meta["valid_Ks_rows"] == meta["estimated_pairs"] == len(valid)
        and meta["unestimated_pairs"] == len(misses),
        "Inconsistent counts",
    )
    check(content_hash((folder / "pairs.ks").read_bytes()) == meta["sha256"], "Ks digest mismatch")
    if misses:
        with (folder / "missing_ks.tsv").open(encoding="utf8", newline="") as f:
            audit = {
                (g, h): status
                for g, h, method, status in list(csv.reader(f, delimiter="\t"))[1:]
                if method == "ks_NG86"
            }
        check(
            audit == {key: "not_in_table" if key in absent else "no_estimate" for key in misses},
            "Unmatched Ks audit",
        )
    return found, dict(
        pairs=len(expected),
        valid=len(valid),
        partial_rows=partial,
        blank=missing,
        negative_or_nonfinite=negative,
        absent=len(absent),
        zeros=zeros,
        pair_median=median(valid),
        ks_sha256=meta["sha256"],
    )


def check_sample(folder, archive, normalized=None):
    from phytoflow.core.archive_data import DataArchive, digest, json_object
    from phytoflow.evolution.models import Pair, Project, View
    from phytoflow.evolution.study import Source, Study

    meta = json_object((folder / "sample.json").read_bytes())
    a, b = meta["left"], meta["right"]
    for taxon in a, b:
        check(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,27}", taxon), "Invalid species")
    with DataArchive(archive.read_bytes(), 1024 * 1024**2, 80) as z:
        result = json_object(z.read("result.json", 256 * 1024))
        original = z.read("outputs/blocks.collinearity", 48 * 1024**2)
        check(
            digest(original) == result["outputs"]["blocks.collinearity"] == meta["source"],
            "Stale or unrelated archive",
        )
        for name in ("a.lens", "b.lens"):
            check(content_hash((folder / name).read_bytes()) == result["outputs"][name], name)
    groups = population(original, a, b)
    selected = {groups[k][0][0]: k for k in sorted(groups)[: meta["sampled"]]}
    check(len(groups) == meta["population"] and selected == meta["selected"], "Biased selection")
    primary = [groups[k][0] for k in selected.values()]
    all_hits = [x for k in selected.values() for x in groups[k]]
    blocks = "".join(x[-1] for x in all_hits)
    first = "".join(x[-1] for x in primary)
    check((folder / "blocks.collinearity").read_text(encoding="utf8") in (first, blocks), "Edited blocks")
    expected = {pair_key(g, h) for _, _, an, _ in primary for g, i, h, j in an}
    with (folder / "targets.tsv").open(encoding="utf8") as f:
        targets = [pair_key(*row.split()) for row in f]
    check(len(targets) == len(expected) == meta["pairs"] and expected == set(targets), "Targets mismatch")
    found, counts = read_ks(folder, expected)
    raw = {name: (folder / name).read_bytes() for name in ("pairs.ks", "a.lens", "b.lens")}
    raw["blocks.collinearity"] = blocks.encode()
    spec = Pair(
        name="pair", left=a, right=b, ks="pairs.ks", blocks="blocks.collinearity", lens1="a.lens", lens2="b.lens"
    )
    st = Study(Project(pairs=[spec]), {k: Source(k, v) for k, v in raw.items()})
    data = st.analyse(View(chart="ks")).current
    by_anchor = st.analyse(View(chart="ks", mode="anchors")).current
    medians, passes = [], set()
    for ident, _, an, _ in primary:
        block = data.blocks[ident]
        check([(p.g1, p.x, p.g2, p.y) for p in block.anchors] == an, ident)
        values = [found.get(pair_key(g, h)) for g, i, h, j in an]
        check([p.ks for p in block.anchors] == values, (ident, "wrong pair assignments"))
        vals = [v for v in values if v is not None]
        block_median = median(vals) if vals else None
        check(block.ks == block_median, (ident, "median"))
        if vals:
            medians.append(block_median)
        largest = max(r[1] for r in groups[selected[ident]])
        check(block.filter_p == largest, "Incomplete reciprocal filter")
        if largest <= 0.05:
            passes.add(ident)
    check(data.fit["n"] == len(medians) and data.fit["median"] == median(medians), "Block statistics")
    check(
        by_anchor.fit["n"] == counts["valid"] and by_anchor.fit["median"] == counts["pair_median"],
        "Anchor statistics",
    )
    check(set(st.analyse(View(max_p=0.05)).current.blocks) == passes, "P filter mismatch")
    overlay = dict(meta, raw_alignments=len(all_hits), ks_sha256=digest(raw["pairs.ks"]))
    sample_data = json.dumps(overlay, sort_keys=True, indent=2).encode()
    files = dict(raw, **{"blocks.collinearity": original, "sample.json": sample_data})
    whole = Study(
        Project(pairs=[spec.model_copy(update={"ks_sample": "sample.json"})]),
        {k: Source(k, v) for k, v in files.items()},
    )
    merged = whole.analyse(View(chart="ks")).current
    check(
        merged.in_sample == len(selected)
        and len(merged.blocks) == len(groups)
        and merged.pair.sampled == set(selected),
        "Sampling scope lost",
    )
    check(
        merged.fit == data.fit and merged.missing == data.missing, "Whole-block overlay changed the Ks distribution"
    )
    check(whole.analyse(View(chart="ks", mode="anchors")).current.fit == by_anchor.fit, "Anchor overlay changed Ks")
    check(whole.analyse(View(max_p=0.05)).current.in_sample == len(passes), "Filtered sample mismatch")
    check(
        all(not any(g.ks is not None for g in x.anchors) for x in merged.blocks.values() if x.id not in selected),
        "Leaked Ks to unselected blocks",
    )
    summary = dict(
        left=a,
        right=b,
        population=len(groups),
        sampled=len(selected),
        verified_full_overlay=True,
        raw_alignments=len(all_hits),
        all_directions_le_005=len(passes),
        block_medians=len(medians),
        median_of_medians=median(medians),
        source_sha256=digest(original),
        restored_reciprocals=len(all_hits) - len(primary),
        **counts,
    )
    if normalized is not None:
        dest = normalized / (a + "_" + b)
        dest.mkdir(exist_ok=False, parents=True)
        for name, value in raw.items():
            (dest / name).write_bytes(value)
        (dest / "sample.json").write_bytes(sample_data)
        (dest / "verified.json").write_text(json.dumps(summary, indent=2), encoding="utf8")
    return summary


def main():
    from phytoflow.core.archive_data import json_object

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("samples", type=Path)
    ap.add_argument("runs", type=Path)
    ap.add_argument("--normalized", type=Path)
    ap.add_argument("--output", required=True, type=Path)
    args = ap.parse_args()
    paths = sorted(args.samples.glob("*/sample.json"))
    check(paths, "No complete samples")
    records = []
    for path in paths:
        meta = json_object(path.read_bytes())
        a, b = meta["left"], meta["right"]
        jobs = [p for p in args.runs.glob("*.zip") if p.stem.split("_")[1:3] == [a, b]]
        check(len(jobs) == 1, f"Need one complete WGDI job for {a} x {b}")
        entry = check_sample(path.parent, jobs[0], args.normalized)
        print(a, b, entry["sampled"], entry["valid"], entry["pairs"], flush=True)
        records.append(entry)
    args.output.write_text(json.dumps({"records": records}, indent=2), encoding="utf8")


if __name__ == "__main__":
    main()
