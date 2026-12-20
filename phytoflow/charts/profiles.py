"""Plots of measured values and supplied associations. No inferred or imputed results."""

import json
import re
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.offsetbox import AnnotationBbox, DrawingArea
from matplotlib.patches import PathPatch, Rectangle, Wedge
from matplotlib.path import Path as MplPath

from .circos import limits, polar
from .style import chart_colorbar, contrast_ink, correlation_label, get_cmap
from .studio_common import (
    INK,
    axis_labels,
    canvas,
    compact_legend,
    label,
    note,
    numeric,
    register,
    target_ids,
    unique_colors,
)


@register("radial_heatmap", 200000)
def radial_heatmap(c, o):
    values = c["values"]
    original = len(values)
    targets = target_ids(o["genes"])
    if not targets and original > 180:
        raise ValueError("请在统计与样式中指定 1–180 个基因 ID / Enter 1–180 gene IDs under options.")
    if targets:
        ids = {gene: i for i, gene in enumerate(c["gene"])}
        missing = [id for id in targets if id not in ids]
        if missing:
            raise ValueError("Missing gene IDs: " + ", ".join(missing[:5]))
        if c["gene"].duplicated().any():
            raise ValueError("Row IDs must be unique.")
        keep = [ids[g] for g in targets]
        c = {k: series.iloc[keep].reset_index(drop=True) for k, series in c.items()}
        values = c["values"]
    if not 2 <= values.shape[1] <= 32:
        raise ValueError("Select 2–32 measurements.")
    if c["gene"].duplicated().any():
        raise ValueError("Row IDs must be unique.")
    groups = list(c.get("group", ["All"] * len(values)))
    colors = unique_colors(groups, o, limit=10)
    order = sorted(range(len(values)), key=lambda i: list(colors).index(groups[i]))
    arr = np.column_stack([numeric(col, key) for key, col in values.items()])[order]
    rows, cols = arr.shape
    kind = o["transform"]
    if kind == "z":
        std = np.std(arr, axis=1, keepdims=True)
        arr = (arr - arr.mean(axis=1, keepdims=True)) / np.where(std == 0, 1, std)
        arr[np.ptp(arr, axis=1) == 0] = 0
    elif kind == "log":
        if (arr < 0).any():
            raise ValueError("log2(x+1) requires non-negative values.")
        arr = np.log2(1 + arr)
    norm = limits(arr)
    diverging = norm.vmin < 0 < norm.vmax
    if diverging:
        extreme = max(abs(norm.vmin), abs(norm.vmax))
        norm = Normalize(-extreme, extreme)
    cmap = plt.get_cmap(get_cmap(o, diverging=diverging, fallback=None if diverging else "viridis"))
    transform = {"z": "Row z score", "raw": "Raw value", "log": "log₂(x+1)"}[kind]
    crowded = rows > 50 or max(map(len, c["gene"])) > 10
    if crowded:
        o["height"] = max(7.6, o["height"])
        o["width"] = max(9.5, o["width"])
    fig = canvas(o, "Expression by group", f"{rows} profiles   /   {cols} measurements   /   {transform}")
    half = o["view"] == "half"
    ax = fig.add_axes([0.02, 0.205, 0.695, 0.57] if crowded else [0.025, 0.16, 0.73, 0.63], aspect="equal")
    ax.axis("off")
    ax.set(xlim=(-1.35, 1.35), ylim=(-0.19 if half else -1.28, 1.28))
    gap = 2.2
    step = ((180 if half else 350) - len(colors) * gap) / rows
    theta = 180 if half else 265
    spacing = 0.61 / cols
    tags = []
    hits = []
    for i, idx in enumerate(order):
        name = groups[idx]
        if not i or name != groups[order[i - 1]]:
            theta -= gap
        a = theta - step
        for j, v in enumerate(arr[i]):
            hits.append(
                (
                    ax,
                    polar((a + theta) / 2, 0.32 + (j + 0.5) * spacing),
                    f"{c['gene'].iloc[idx]} · {values.columns[j]} · {transform} {v:.5g}",
                )
            )
            ax.add_patch(
                Wedge(
                    (0, 0),
                    0.32 + (j + 1) * spacing,
                    a,
                    theta,
                    width=spacing,
                    fc=cmap(norm(v)),
                    ec="white",
                    lw=0.38 if rows < 70 else 0.1,
                )
            )
        ax.add_patch(Wedge((0, 0), 0.991, a, theta, width=0.038, fc=colors[name]))
        if o["labels"] and i % max(1, int(np.ceil(rows / (28 if half else 48)))) == 0:
            angular = (theta + a) / 2
            x, y = polar(angular, 1.026)
            ax.text(
                x,
                y,
                label(c["gene"].iloc[idx], 13),
                rotation=angular + (180 if x < 0 else 0),
                rotation_mode="anchor",
                ha="right" if x < 0 else "left",
                va="center",
                color=INK,
                fontsize=6.8 if crowded else "x-small",
            )
            tags.append(idx)
        theta = a
    fig.text(0.77, 0.765, "Inner → outer", fontsize="small", weight="bold", color=INK)
    ncol = 2 if cols > 12 else 1
    for i, col in enumerate(values):
        fig.text(
            0.77 + (i // 16) * 0.135,
            0.71 - (i % 16) * min(0.048, 0.42 / min(cols, 16)),
            f"{i + 1:02}  {label(col, 10 if ncol == 2 else 18)}",
            fontsize=7.5,
            color=INK,
        )
    if o["legend_pos"] == "auto" and not o["legend_ncol"]:
        for i, (name, color) in enumerate(colors.items()):
            fig.text(0.77 + (i // 5) * 0.12, 0.25 - (i % 5) * 0.036, "●  " + label(name, 11),
                     color=color, weight="bold", fontsize=8)
    else:
        compact_legend(fig, colors, o)
    cb = chart_colorbar(
        fig, o,
        ScalarMappable(norm=norm, cmap=cmap),
        cax=fig.add_axes([0.17, 0.09 if crowded else 0.106, 0.41, 0.023]),
        orientation="horizontal",
    )
    cb.ax.tick_params(labelsize="x-small", length=2)
    cb.set_label(transform, fontsize="small", weight="normal")
    return fig, {
        "_data": (
            ("gene", "group", "measurement", "transform", "value"),
            (
                (c["gene"].iloc[idx], groups[idx], key, kind, arr[i, j])
                for i, idx in enumerate(order)
                for j, key in enumerate(values)
            ),
        ),
        "profiles": rows,
        "_hits": hits,
        "_inspect": {"key": "peek", "rows": []},
        "input_rows": original,
        "measurements": cols,
        "groups": len(colors),
        "row_labels": len(tags),
        "transform": kind,
    }


@register("module_trait", 1200)
def module_trait(c, o):
    mods = list(dict.fromkeys(c["module"]))
    traits = list(dict.fromkeys(c["trait"]))
    if len(mods) > 40 or len(traits) > 30:
        raise ValueError("Choose at most 40 modules and 30 traits.")
    r = numeric(c["r"], "r", -1, 1)
    p_label = re.sub(r"[^a-z]", "", str(c["padj"].name).lower()) if "padj" in c else ""
    if p_label in {"p", "pval", "pvalue", "pvalueraw", "praw"} or p_label.startswith(
        ("rawp", "unadj", "notpadj", "nominalp", "log", "neglog")
    ):
        raise ValueError(
            "The selected column appears to contain raw P or transformed values. Map adjusted P or leave it blank."
        )
    q = numeric(c["padj"], "padj", 0, 1, optional=True) if "padj" in c else np.full(len(r), np.nan)
    arr = np.full((len(mods), len(traits)), np.nan)
    sig = np.full_like(arr, np.nan)
    for mod, trait, v, p in zip(c["module"], c["trait"], r, q):
        i, j = mods.index(mod), traits.index(trait)
        if not np.isnan(arr[i, j]):
            raise ValueError(f"Repeated module and trait: {mod}, {trait}.")
        arr[i, j], sig[i, j] = v, p
    tested = np.isfinite(sig)
    significant = sig <= o["alpha"]
    bubble = o["view"] == "bubbles"
    cmap = plt.get_cmap(get_cmap(o, diverging=True))
    caption = "Provided correlations" + (
        f"   /   * adjusted P ≤ {o['alpha']}" if tested.any() else "   /   No adjusted P supplied"
    )
    o["height"] = min(14, max(o["height"], len(mods) * 0.30 + 1.3))
    o["width"] = min(16, max(o["width"], len(traits) * 0.6 + 2.7))
    fig = canvas(o, "Module–trait associations", caption)
    hits = []
    ax = fig.add_axes([0.19, 0.22, 0.63, 0.58])
    ax.set_facecolor("#E9EFF1")
    ax.set(xlim=(-0.5, len(traits) - 0.5), ylim=(len(mods) - 0.5, -0.5))
    ax.spines[:].set_visible(False)
    ax.set_xticks(
        range(len(traits)), [label(t, 18) for t in traits], fontsize="small"
    )
    ax.set_yticks(
        range(len(mods)), [label(m, 23) for m in mods], fontsize=min(9, o["height"] * 31 / len(mods))
    )
    ax.tick_params(length=0)
    axis_labels(ax, o)
    for i, j in zip(*np.isfinite(arr).nonzero()):
        v = arr[i, j]
        fill = cmap((1 + v) * 0.5)
        if bubble:
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fc="white", lw=0))
            ax.scatter(
                [j],
                [i],
                s=abs(v)
                * min(1200, (o["width"] * 38 / len(traits)) ** 2, (o["height"] * 37 / len(mods)) ** 2),
                c=[fill],
                lw=0.6,
                edgecolors=INK,
                zorder=2,
            )
        else:
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fc=fill, ec="white", lw=1))
        marker = "*" if significant[i, j] else ("?" if tested.any() and not tested[i, j] else "")
        tip = f"{mods[i]} · {traits[j]} · r = {v:.6g}"
        if tested[i, j]:
            tip += f" · adjusted P = {float(sig[i, j])!r}"
        hits.append((ax, (j, i), tip))
        text = correlation_label(v) if o["labels"] else ""
        if bubble and len(mods) > 14 and o["labels"]:
            # Separate the numeric label from the bubble, preserving area as the only size encoding.
            ax.collections[-1].set_offsets([[j - 0.28, i]])
        text += marker
        if text:
            ax.text(
                j + 0.13 if bubble and len(mods) > 14 and o["labels"] else j,
                i,
                text,
                ha="center",
                va="center",
                color=contrast_ink(fill) if not bubble else INK,
                fontsize=max(
                    5,
                    min(8 if bubble else 9, 40 * o["width"] / len(traits) / 4, 34 * o["height"] / len(mods)),
                ),
                zorder=3,
                bbox={"fc": "white", "alpha": 0.55, "lw": 0, "pad": 0.2}
                if bubble and len(mods) <= 14
                else None,
            )
    cb = chart_colorbar(
        fig, o,
        ScalarMappable(norm=Normalize(-1, 1), cmap=cmap), cax=fig.add_axes([0.86, 0.25, 0.026, 0.52])
    )
    cb.set_label("Correlation (r)", fontsize="small")
    note(
        fig,
        "Gray = missing pair"
        + ("   /   ? = missing adjusted P" if tested.any() else "")
        + ("   /   Area ∝ |r|" if bubble else ""),
    )
    return fig, {
        "_data": (
            ("module", "trait", "r", "padj", "significant", "missing_pair"),
            (
                (
                    mod,
                    trait,
                    arr[i, j],
                    sig[i, j],
                    int(significant[i, j]) if tested[i, j] else "",
                    int(np.isnan(arr[i, j])),
                )
                for i, mod in enumerate(mods)
                for j, trait in enumerate(traits)
            ),
        ),
        "pairs": len(r),
        "_hits": hits,
        "_inspect": {"key": "peek", "rows": []},
        "missing": int(arr.size - len(r)),
        "with_padj": int(tested.sum()),
        "significant": int(significant.sum()) if tested.any() else None,
    }


@lru_cache(maxsize=1)
def land():
    path = Path(__file__).with_name("land_110m.json")
    if getattr(sys, "frozen", False):
        path = Path(sys._MEIPASS) / "chart_sources/phytoflow/charts/land_110m.json"
    return json.loads(path.read_text(encoding="utf8"))


@register("sample_map", 10000)
def sample_map(c, o):
    x = numeric(c["lon"], "longitude", -180, 180)
    y = numeric(c["lat"], "latitude", -90, 90)
    if "sample" in c and ((c["sample"] == "").any() or c["sample"].duplicated().any()):
        raise ValueError("Use one unique, non-empty sample ID per row.")
    groups = c.get("group", ["Samples"] * len(x))
    colors = unique_colors(groups, o, limit=6)
    all_groups = list(colors)
    if o["focus"]:
        if o["focus"] not in colors:
            raise ValueError("Choose an existing sampling group.")
        keep = np.asarray(groups) == o["focus"]
        x, y = x[keep], y[keep]
        groups = np.asarray(groups)[keep]
        colors = {o["focus"]: colors[o["focus"]]}
    sites = defaultdict(Counter)
    for u, v, name in zip(x, y, groups):
        sites[u, v][name] += 1
    if len(sites) > 1500:
        raise ValueError("Select at most 1,500 distinct sampling sites.")
    crowded = len(sites) > 60
    if crowded:
        o["width"] = max(10.8, o["width"])
        o["height"] = max(6.9, o["height"])
    fig = canvas(
        o, "Sampling locations", f"{len(x):,} samples   /   {len(sites):,} sites   /   Area ∝ sample count"
    )
    ax = fig.add_axes([0.085, 0.24, 0.855, 0.57] if crowded else [0.12, 0.25, 0.815, 0.54])
    ax.set_facecolor("#F4F9FC")
    for poly in land()["polygons"]:
        path = MplPath.make_compound_path(*(MplPath(ring, closed=True) for ring in poly))
        ax.add_patch(PathPatch(path, fc="#DFE9E1", ec="#99B1A8", lw=0.49))

    def bounds(a, limit):
        pad = max(2, np.ptp(a) * 0.16)
        return (
            (max(-limit, a.min() - pad), min(limit, a.max() + pad)) if o["view"] == "fit" else (-limit, limit)
        )

    ax.set(xlim=bounds(x, 180), ylim=bounds(y, 90))
    ax.set_aspect("equal", adjustable="box")
    axis_labels(ax, o, "Longitude (°)", "Latitude (°)")
    ax.grid(lw=0.49, color="#B5C8D0", ls=":", alpha=0.8)
    for edge in ax.spines.values():
        edge.set_color("#AFC4C6")
    ax.tick_params(length=2, labelsize="x-small")
    size = min(o["size"], 24 / np.sqrt(max(sum(k.values()) for k in sites.values())))
    if o["view"] == "world" or crowded:
        size *= 0.35
    compact_legend(fig, colors, o, y=0.051)
    # Measure after the equal-aspect map has settled. All pies, including
    # singletons drawn later, reserve space in display coordinates.
    ax.apply_aspect()
    scale = fig.dpi / 72
    centers = ax.transData.transform(list(sites))
    radii = np.array([size * np.sqrt(sum(v.values())) for v in sites.values()]) * scale
    used = []
    for p, values in sorted(sites.items(), key=lambda kv: -sum(kv[1].values())):
        count = sum(values.values())
        rad = size * np.sqrt(count)
        box = DrawingArea(2 * rad, 2 * rad)
        angle = 90
        for group, col in colors.items():
            if not values[group]:
                continue
            next_angle = angle + 360 * values[group] / count
            box.add_artist(Wedge((rad, rad), rad, angle, next_angle, ec="white", lw=0.55, fc=col))
            angle = next_angle
        ax.add_artist(AnnotationBbox(box, p, frameon=False, pad=0, zorder=4, annotation_clip=False))
        if o["labels"] and count > 1 and o["view"] != "world":
            base = ax.transData.transform(p)
            text = ax.annotate(
                str(count),
                p,
                xytext=(0, 0),
                textcoords="offset points",
                ha="center", va="center",
                color=INK,
                fontsize="x-small",
                bbox={"fc": "white", "lw": 0, "pad": 0.4, "alpha": 0.8},
                zorder=5,
            )
            bounds_px = text.get_window_extent(fig.canvas.get_renderer()).padded(1.2 * scale)
            half = np.array([bounds_px.width, bounds_px.height]) / 2
            for dx, dy in ((1, .6), (-1, .6), (1, -.6), (-1, -.6), (0, 1), (0, -1), (1, 0), (-1, 0)):
                offset = (rad + 2 + half / scale) * (dx, dy)
                candidate = bounds_px.translated(*(offset * scale))
                if not ax.bbox.contains(*candidate.min) or not ax.bbox.contains(*candidate.max):
                    continue
                gap = np.maximum(np.abs(centers - (base + offset * scale)) - half, 0)
                if np.any(np.hypot(*gap.T) <= radii) or candidate.count_overlaps(used):
                    continue
                text.set_position(offset)
                used.append(candidate)
                break
            else:
                text.remove()
    note(fig, "WGS84   ·   Plate carrée   ·   Natural Earth 1:110m land    /    Overview only")
    return fig, {
        "_data": (
            ("longitude", "latitude", "group", "group_count", "site_count"),
            (
                (u, v, name, n, sum(values.values()))
                for (u, v), values in sorted(sites.items())
                for name, n in sorted(values.items())
            ),
        ),
        "samples": len(x),
        "focus": o["focus"],
        "_hits": [
            (ax, p, f"{p[0]:.5f}°, {p[1]:.5f}°  ·  " + ", ".join(f"{g} × {n}" for g, n in counts.items()))
            for p, counts in sites.items()
        ],
        "_inspect": {
            "key": "peek",
            "groups": all_groups,
            "columns": ["Longitude", "Latitude", "n", "Group"],
            "rows": [
                [x, y, sum(v.values()), ", ".join(f"{g} × {n}" for g, n in v.items())]
                for (x, y), v in list(sites.items())[:100]
            ],
            "nrows": len(sites),
        },
        "locations": len(sites),
        "co_located_sites": sum(sum(v.values()) > 1 for v in sites.values()),
        "map": "Natural Earth " + land()["version"],
    }
