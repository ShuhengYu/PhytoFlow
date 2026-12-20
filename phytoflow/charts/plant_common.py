"""Shared axes, scales and explicit input checks for the plant gallery."""

from __future__ import annotations

import math
from collections import Counter

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import colors
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter

from .studio_common import INK, MUTED, label, numeric, unique_colors
from .style import (
    THEMES,
    chart_colorbar,
    chart_legend,
    get_cmap,
    get_palette,
    style_axes,
)

MISSING = "#E3E9EE"
NEUTRAL = "#93A6B5"


def ensure(condition, message):
    if not condition:
        raise ValueError(message)


def names(sequence, key, limit, minimum=1):
    ids = list(dict.fromkeys(sequence))
    ensure(
        minimum <= len(ids) <= limit and "" not in ids,
        f"{key}: use {minimum}–{limit} distinct, non-empty IDs.",
    )
    return ids


def unique(values, key):
    counts = Counter(values)
    bad = next((k for k, n in counts.items() if n > 1), None)
    ensure(bad is None, f"{key}: duplicate / 重复记录 {bad!s}.")


def consistent(mapping, key, value, what):
    ensure(
        mapping.setdefault(key, value) == value,
        f"{what}: inconsistent values for {key!s} / 同一 ID 数值不一致.",
    )


def strings(cols, key, default=""):
    return cols[key].tolist() if key in cols else [default] * len(next(iter(cols.values())))


def nums(cols, key, *args, **kw):
    if key not in cols:
        return np.full(len(next(iter(cols.values()))), np.nan)
    return numeric(cols[key], key, *args, **kw)


def bp(cols, key, *, low=1, optional=False):
    x = numeric(cols[key], key, low, 10**13, integer=True, optional=optional)
    return x if optional else x.astype(np.int64)


def result(fig, fields, rows, **stats):
    if isinstance(fields, str):
        fields = fields.split()
    return fig, {"_data": (fields, rows), **stats}


def font(factor=1):
    return max(5.5, float(plt.rcParams["font.size"]) * factor)


def sheet(o, title, subtitle):
    """Use a compact, scalable heading above manual multi-panel layouts."""
    fig = plt.figure(figsize=(o["width"], o["height"]))
    preset = THEMES[o["theme"]]
    fs = min(font(), o["height"] * 2.25)
    title = o["title"] or title
    renderer = fig.canvas.get_renderer()
    gap = min(0.079, (fs + 8) / (72 * o["height"]))
    for y, s, size, bold in (
        (0.91 + gap / 2, title, fs + preset.title_extra + 1, True),
        (0.91 - gap / 2, subtitle, fs * 0.85, False),
    ):
        text = fig.text(
            0.079,
            y,
            s,
            fontsize=size,
            color=preset.ink if bold else MUTED,
            weight="bold" if bold else "normal",
            ha="left",
            va="center",
        )
        width = text.get_window_extent(renderer).width / fig.bbox.width
        if width > 0.89:
            text.set_fontsize(max(6, size * 0.89 / width))
    fig.add_artist(
        Line2D(
            [0.049, 0.049],
            [0.91 - gap * 0.83, 0.91 + gap * 0.83],
            transform=fig.transFigure,
            color=get_palette(o, 1)[0],
            lw=3.2,
            solid_capstyle="round",
        )
    )
    return fig


def panel(fig, rect=(0.128, 0.165, 0.82, 0.64), grid="y"):
    ax = fig.add_axes(rect)
    style_axes(ax, grid)
    ax.tick_params(labelsize=font(0.84), length=3)
    for edge in ("bottom", "left"):
        ax.spines[edge].set_color(NEUTRAL)
        ax.spines[edge].set_linewidth(0.65)
    return ax


def tiles(ax, xs, ys):
    ax.set_xlim(-0.5, len(xs) - 0.5)
    ax.set_ylim(len(ys) - 0.5, -0.5)
    ax.set_xticks(range(len(xs)), xs, fontsize=font(0.8))
    ax.set_yticks(range(len(ys)), ys, fontsize=font(0.8))
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)


def log_ticks(axis):
    """Keep log axes legible without enabling math parsing on user labels."""
    lo, hi = sorted(axis.get_view_interval())
    # Prefer round 1/2/5 labels. Avoid displaying literal MathText markup
    # with the chart workspace's text.parse_math=False.
    decades = range(math.floor(math.log10(lo)), math.ceil(math.log10(hi)) + 1)
    ticks = [m * 10.0**k for k in decades for m in (1, 2, 5) if lo <= m * 10.0**k <= hi]
    if len(ticks) > 7:
        ticks = [10.0**k for k in decades if lo <= 10.0**k <= hi]
        ticks = ticks[:: math.ceil(len(ticks) / 7)]
    elif len(ticks) < 3:
        ticks = np.geomspace(lo, hi, 5)[1:-1]
        if lo < 1 < hi:
            ticks[np.argmin(np.abs(np.log(ticks)))] = 1.0
    precision = next((p for p in range(3, 16) if len({f"{t:.{p}g}" for t in ticks}) == len(ticks)), 16)
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:.{precision}g}"))
    axis.set_minor_formatter(NullFormatter())


def legend(fig, o, colors=None, *, handles=None, n=5, handle_length=1.25, handle_height=0.7):
    if not handles:
        if not colors:
            return
        handles = [Patch(facecolor=v, label=label(k, 36)) for k, v in colors.items()]
    chart_legend(
        fig,
        o,
        side="bottom",
        handles=handles,
        ncol=min(n, len(handles)),
        frameon=False,
        fontsize=font(0.81),
        labelcolor=INK,
        handlelength=handle_length,
        handleheight=handle_height,
        columnspacing=1.55,
        handletextpad=0.55,
    )


def palette(cols, o, key="group", limit=10):
    groups = strings(cols, key, "All")
    return groups, unique_colors(groups, o, limit=limit)


def scale(o, values, *, symmetric=None, bounds=None):
    data = np.asarray(values, dtype=float)
    data = data[np.isfinite(data)]
    if bounds is None:
        ensure(len(data), "Provide at least one measured value / 至少提供一个有效测量值。")
        lo, hi = float(data.min()), float(data.max())
    else:
        lo, hi = bounds
    if symmetric is None:
        symmetric = o.get("scale_mode") == "symmetric" or lo < 0 < hi
    if symmetric:
        hi = max(abs(lo), abs(hi)) or 1.0
        lo = -hi
    elif lo == hi:
        gap = abs(lo) * 0.05 or 0.5
        lo, hi = lo - gap, hi + gap
    sequential = {
        "nature": "YlGnBu",
        "science": "PuBuGn",
        "lancet": "YlOrRd",
        "plant_green": "Greens",
        "okabe_ito": "cividis",
        "viridis": "viridis",
    }
    fallback = None if symmetric else sequential.get(o.get("palette", "nature"), "YlGnBu")
    cmap = plt.get_cmap(get_cmap(o, diverging=symmetric, fallback=fallback)).with_extremes(bad=MISSING)
    return plt.cm.ScalarMappable(norm=colors.Normalize(lo, hi), cmap=cmap)


def colorbar(fig, o, sm, caption, rect=(0.885, 0.215, 0.021, 0.53)):
    cb = chart_colorbar(fig, o, sm, cax=fig.add_axes(rect))
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=2, labelsize=font(0.76))
    cb.set_label(caption, fontsize=font(0.82), weight="normal", color=INK)
    return cb


def zscores(matrix):
    z = np.full_like(matrix, np.nan, dtype=float)
    constants = 0
    for i, row in enumerate(matrix):
        seen = np.isfinite(row)
        if not seen.any():
            continue
        data = row[seen]
        if data.min() == data.max():
            constants += 1
            z[i, seen] = 0
        else:
            z[i, seen] = (data - data.mean()) / data.std(ddof=0)
    return z, constants


def layout_axes(fig, count):
    ncol = 2 if count in (2, 4) else 3
    nrow = math.ceil(count / ncol)
    w, h = 0.96 / ncol, 0.79 / nrow
    return [
        fig.add_axes([0.024 + (i % ncol) * w, 0.04 + (nrow - 1 - i // ncol) * h, w - 0.012, h - 0.06])
        for i in range(count)
    ]
