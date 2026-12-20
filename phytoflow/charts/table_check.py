"""Explain a narrow class of cross-platform differences without weakening either SHA-256 check."""

from __future__ import annotations

import csv
import hashlib
import io
import math
import re
from pathlib import Path

LIMIT = 24 * 1024 * 1024
ATOL = 1e-12
RTOL = 1e-10
DERIVED = {"volcano_plot": 3, "radial_heatmap": 4}
_NUMBER = re.compile(r"-?[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?", re.ASCII)


def _header(chart, row):
    if chart == "volcano_plot":
        return (
            len(row) == 7
            and row[2] in ("padj", "pvalue")
            and row
            == [
                "gene_id",
                "log2FoldChange",
                row[2],
                "neg_log10_display",
                "clipped",
                "call",
                "pinned",
            ]
        )
    return chart == "radial_heatmap" and row == [
        "gene",
        "group",
        "measurement",
        "transform",
        "value",
    ]


def derived_difference(chart: str, original: bytes, current: str) -> dict | None:
    """Require matching row order and every field except one derived display column.

    Both absolute and relative bounds must hold. No tolerance is ever applied to
    literal IDs, effects, P values, calls, missing values, zero or sign changes.
    A result describes the observed differences, not their cause or provenance.
    """
    index = DERIVED.get(chart)
    if index is None or max(len(original), len(current)) > LIMIT:
        return None
    count = rows = 0
    maximum = relative = 0.0
    try:
        with io.TextIOWrapper(
            io.BytesIO(original), encoding="utf-8-sig", newline=""
        ) as left:
            before = csv.reader(left, delimiter="\t", strict=True)
            after = csv.reader(
                io.StringIO(current, newline=""), delimiter="\t", strict=True
            )
            header = next(before, [])
            if not _header(chart, header) or header != next(after, []):
                return None
            for a, b in zip(before, after, strict=True):
                rows += 1
                if len(a) != len(header) or len(b) != len(header):
                    return None
                if a == b:
                    continue
                if a[:index] != b[:index] or a[index + 1 :] != b[index + 1 :]:
                    return None
                if chart == "radial_heatmap" and a[3] not in ("z", "log"):
                    return None
                if any(
                    len(v) > 40 or not _NUMBER.fullmatch(v)
                    for v in (a[index], b[index])
                ):
                    return None
                x, y = float(a[index]), float(b[index])
                if not (math.isfinite(x) and math.isfinite(y)) or not (
                    x > 0 and y > 0 or x < 0 and y < 0
                ):
                    return None
                diff = abs(x - y)
                if not 0 < diff <= ATOL or diff > RTOL * min(abs(x), abs(y)):
                    return None
                count += 1
                maximum = max(maximum, diff)
                relative = max(relative, diff / min(abs(x), abs(y)))
    except (csv.Error, ValueError):
        return None
    if not count:
        return None
    return {
        "column": header[index],
        "rows": rows,
        "cells": count,
        "max_abs": maximum,
        "max_rel": relative,
        "atol": ATOL,
        "rtol": RTOL,
    }


def replay_recipe(
    folder: Path, chart: str, recipe: dict, current: str | None, allow: bool
) -> dict:
    """Strict by default. The optional numerical replay always records both table hashes."""
    expected = recipe.get("plot_data_sha256")
    if expected is None:
        if current is not None:
            raise ValueError(
                "Missing plot data checksum. Restore recipe.json from the original ZIP."
            )
        return dict(recipe)
    path = folder / f"{chart}_plot_data.tsv"
    if current is None or not path.is_file():
        raise ValueError("Missing plotted data. Extract the entire original ZIP.")
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    if digest.hexdigest() != expected:
        raise ValueError("Saved plot table SHA-256 mismatch. Restore the original ZIP.")
    actual = hashlib.sha256(current.encode("utf-8-sig")).hexdigest()
    if actual == expected:
        return dict(recipe)
    if (
        not recipe.get("input_sha256")
        or chart not in DERIVED
        or path.stat().st_size > LIMIT
    ):
        raise ValueError(
            "Plot data SHA-256 mismatch. Check the saved environment and dependencies."
        )
    original = path.read_bytes()
    if hashlib.sha256(original).hexdigest() != expected:
        raise ValueError("Saved plot table changed during comparison.")
    delta = derived_difference(chart, original, current)
    if not delta:
        raise ValueError(
            "Plot data SHA-256 mismatch outside the allowed derived cells. Check the original run."
        )
    if not allow:
        raise ValueError(
            f"Plot data SHA-256 mismatch. Only {delta['column']} differs in {delta['cells']} cells "
            f"(max absolute difference {delta['max_abs']:.3g}). Strict replay stopped. "
            "See README.txt for the separate --allow-derived-roundoff option."
        )
    return dict(
        recipe,
        plot_data_sha256=actual,
        derived_comparison={
            **delta,
            "saved_sha256": expected,
            "replayed_sha256": actual,
        },
    )
