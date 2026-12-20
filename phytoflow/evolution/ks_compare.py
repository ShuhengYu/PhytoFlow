"""Auditable NG86–YN00 block comparisons from the same selected WGDI anchors.

This is an explicit offline export. Alternate estimates never enter the active
sample, dated tree or event table. The selected comparison's hash sample remains
authoritative even for an anchor reused by a block outside the sample.
"""

from __future__ import annotations

import base64
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path
from statistics import median

from .text import check
from .wgdi import Comparison

MODES = ("raw", "matched", "guard", "unique")


def scored(points):
    """Native columns, complete cases, no YN00 cap, then one value per gene pair."""
    valid = [(a, b) for _, a, b in points if a is not None and b is not None]
    guard = [(a, b) for a, b in valid if b != 99]
    dedup = {k: (a, b) for k, a, b in points if a is not None and b is not None and b != 99}
    result = []
    for pairs in ([(a, b) for _, a, b in points], valid, guard, list(dedup.values())):
        x = [a for a, b in pairs if a is not None]
        y = [b for a, b in pairs if b is not None]
        result.append([len(x), len(y), median(x) if x else None, median(y) if y else None])
    return result


def paired_series(study, spec, role):
    """Read the alternate column with the same parser and verify point registration."""
    selected = study.pairs[spec.name]
    check(
        selected.dual_ks,
        "需要双列 Ks 和共线性表 / Use both Ks columns with named alignments.",
    )

    def get(name):
        return study.sources[name].data if name else None

    alternate = "ks_NG86" if spec.method == "ks_YN00" else "ks_YN00"
    # The verified sample metadata may bind the original column. Never forge
    # metadata for another estimator, or let the alternate column select blocks.
    other = Comparison(spec.model_copy(update={"method": alternate, "ks_sample": ""}), get)
    ng, yn = (selected, other) if spec.method == "ks_NG86" else (other, selected)
    check(len(ng.blocks) == len(yn.blocks), "Ks block mismatch")
    index, pairs, rows = {}, [], []
    stats = Counter(both=0, ng_only=0, yn_only=0, neither=0)
    raw, directions = 0, 0
    for left, right in zip(ng.blocks, yn.blocks, strict=True):
        check(
            (left.id, left.n, left.reciprocals) == (right.id, right.n, right.reciprocals),
            "Ks alignment mismatch",
        )
        directions += 1 + len(left.reciprocals)
        raw += left.n * (1 + len(left.reciprocals))
        if selected.sampled is not None and left.id not in selected.sampled:
            continue
        refs, points = [], []
        for u, v in zip(left.anchors, right.anchors, strict=True):
            check((u.x, u.y, u.g1, u.g2) == (v.x, v.y, v.g1, v.g2), "Ks anchor mismatch")
            a, b, x, y = u.g1, u.g2, u.ks, v.ks
            key = (b, a) if selected.self_pair and a > b else (a, b)
            if key not in index:
                pairs.append([a, b, x, y])
                index[key] = len(pairs)
                state = (
                    "both"
                    if x is not None and y is not None
                    else "ng_only"
                    if x is not None
                    else "yn_only"
                    if y is not None
                    else "neither"
                )
                stats[state] += 1
                stats["zero_ng"] += int(x == 0)
                stats["zero_yn"] += int(y == 0)
                stats["yn99"] += int(y == 99)
                stats["both99"] += int(y == 99 and x is not None)
            idx = index[key]
            rec = pairs[idx - 1]
            check(rec[2:] == [x, y], "Conflicting anchor values")
            refs.append([idx if a == rec[0] else -idx, u.x, u.y])
            points.append((idx, x, y))
        scores = scored(points)
        check(scores[0][2:] == [left.ks, right.ks], "Reported median differs")
        duplicates = len(refs) - len({r[0] for r in points})
        stats["repeated_blocks"] += int(duplicates > 0)
        stats["repeated_rows"] += duplicates
        stats["evaluated_rows"] += len(refs)
        stats["capped_blocks"] += int(any(y == 99 for _, _, y in points))
        rows.append(
            [
                left.id,
                left.c1,
                left.c2,
                left.filter_p,
                len(left.reciprocals),
                refs,
                scores,
            ]
        )
    check(rows, "没有测定区块 / Empty sample")
    return dict(
        left=selected.left,
        right=selected.right,
        role=role,
        name=selected.name,
        population=len(selected.blocks),
        sampled=len(rows),
        raw_alignments=directions,
        raw_anchors=raw,
        targets=len(pairs),
        absent=None,
        sample_verified=selected.sampled is not None,
        sequences=list(selected.lens[0]),
        structure=hashlib.sha256(get(spec.blocks)).hexdigest(),
        estimates=hashlib.sha256(get(spec.ks)).hexdigest(),
        stats=dict(stats),
        pairs=pairs,
        blocks=rows,
    )


def render(data):
    root = Path(sys._MEIPASS) if getattr(sys, "frozen", False) else Path(__file__).resolve().parents[2]
    folder = root / "frontend" / "kslab"
    page = (folder / "template.html").read_text(encoding="utf-8")
    js = (folder / "ks.js").read_text(encoding="utf-8")
    css = (folder / "ks.css").read_text(encoding="utf-8")
    raw = json.dumps(data, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    # Only the trusted script has execution rights. JSON is inert even if a
    # gene name or a hand-edited chromosome label includes HTML delimiters.
    raw = raw.replace("&", r"\u0026").replace("<", r"\u003c").replace(">", r"\u003e")
    token = base64.b64encode(hashlib.sha256(js.encode()).digest()).decode("ascii")
    for key, body in (("HASH", token), ("CSS", css), ("SCRIPT", js), ("DATA", raw)):
        check(page.count("@@" + key + "@@") == 1, "Broken Ks template")
        page = page.replace("@@" + key + "@@", body)
    return page.encode("utf-8")


def save(analysis, directory, *, all_pairs=False):
    from .peak_sensitivity import profile

    study = analysis.study
    series = []
    for spec in study.project.pairs:
        if not study.pairs[spec.name].dual_ks or (
            not all_pairs and (not analysis.current or analysis.current.pair.name != spec.name)
        ):
            continue
        row = paired_series(study, spec, analysis.samples[spec.name].role)
        if row["left"] == row["right"] and row["sampled"] == row["population"]:
            row["profiles"] = profile(row)
        series.append(row)
    check(
        series,
        "需要含两列 Ks 的共线性比较 / Supply both ks_NG86 and ks_YN00 with named alignments.",
    )
    data = dict(
        schema="phytoflow.ks-methods/1",
        window=analysis.view.window or (0.24, 0.45),
        modes=MODES,
        series=series,
        preview=False,
        active=analysis.view.comparison,
        example_window=not analysis.view.window,
    )
    out = directory / ("PhytoFlow_KsLab_all.html" if all_pairs else "PhytoFlow_KsLab.html")
    out.write_bytes(render(data))
    return out
