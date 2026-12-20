"""Condition-aligned graphs, triangular association displays and categorical flows."""

from __future__ import annotations

from collections import defaultdict
from math import cos, pi, sin

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch, Rectangle, Wedge
from matplotlib.path import Path

from .plant_common import (
    MISSING,
    NEUTRAL,
    colorbar,
    ensure,
    font,
    layout_axes,
    legend,
    names,
    nums,
    result,
    scale,
    sheet,
    unique,
)
from .studio_common import INK, MUTED, label, register, unique_colors
from .style import contrast_ink, get_palette


@register("corr_links", 680)
def corr_links(c, o):
    ensure(set(c["kind"]) == {"pair", "link"}, "Use both pair and link rows.")
    pairs, links, variables, outside = {}, {}, [], []
    for kind, a, b, value, prob in zip(
        c["kind"],
        c["source"],
        c["target"],
        nums(c, "coefficient", -1, 1),
        nums(c, "padj", 0, 1, optional=True),
    ):
        if kind == "pair":
            key = frozenset((a, b))
            ensure(a != b and key not in pairs, "Repeated or diagonal variable pair.")
            pairs[key] = value, prob
            variables.extend((a, b))
        else:
            ensure((a, b) not in links, "Repeated external link.")
            links[a, b] = value, prob
            outside.append(a)
    variables = names(variables, "variables", 24, 2)
    outside = names(outside, "external objects", 9)
    ensure(all(b in variables for a, b in links), "Every external link must end at a matrix variable.")
    n = len(variables)
    sm = scale(o, [], bounds=(-1, 1))
    pmax = o["cutoff_pct"] / 100
    fig = sheet(
        o,
        "Correlation matrix and external links",
        f"{n} variables   /   {len(links)} supplied links   /   "
        "Width = |coefficient|   ·   grey cells = unreported",
    )
    ax = fig.add_axes([0.085, 0.082, 0.694, 0.682])
    ax.set_aspect("equal", adjustable="box")
    ax.set(xlim=(-n * 0.76, n - 0.39), ylim=(n - 0.32, -0.71))
    ax.axis("off")
    for i, k in enumerate(variables):
        ax.text(n - 0.37, i, label(k, 20), fontsize=font(0.78), color=INK, va="center")
        for j in range(i, n):
            key = frozenset((k, variables[j]))
            v = 1.0 if i == j else pairs.get(key, (np.nan, None))[0]
            color = sm.to_rgba(v) if np.isfinite(v) else MISSING
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fc=color, ec="white", lw=0.9))
            if n <= 11 and i != j and np.isfinite(v):
                ax.text(
                    j,
                    i,
                    f"{v:.2f}",
                    ha="center",
                    va="center",
                    color=contrast_ink(color),
                    fontsize=min(font(0.7), 60 / n),
                )
        ax.scatter(i - 0.55, i, s=18, color=INK, zorder=5)
    ext_y = np.linspace(n * 0.12, n - 0.5, len(outside)) if len(outside) > 1 else [n * 0.55]
    ex = -0.54 * n
    for y, a in zip(ext_y, outside):
        ax.scatter(ex, y, s=46, color=INK, zorder=5)
        ax.text(
            ex - 0.2, y, label(a, 22), ha="right", va="center", fontsize=font(0.83), color=INK, weight="bold"
        )
    a_color, b_color = get_palette(o, 2)
    for (a, b), (value, p) in links.items():
        y = ext_y[outside.index(a)]
        j = variables.index(b)
        style = ":" if not np.isfinite(p) else "--" if p > pmax else "-"
        path = Path(
            [(ex, y), (ex + 0.18 * n, y), (j - 0.55 - 0.39 * n, j + 0.1 * n), (j - 0.55, j)],
            [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4],
        )
        ax.add_patch(
            PathPatch(
                path,
                facecolor="none",
                edgecolor=a_color if value > 0 else b_color if value < 0 else NEUTRAL,
                lw=0.65 + 3.5 * abs(value),
                ls=style,
                alpha=0.84,
            )
        )
    handles = [
        Line2D([], [], color=a_color, lw=2, label="Positive"),
        Line2D([], [], color=b_color, lw=2, label="Negative"),
    ]
    if any(np.isfinite(v[1]) for v in links.values()):
        handles.extend(
            [
                Line2D([], [], color=INK, lw=1.1, label=f"Adjusted P ≤ {pmax:g}"),
                Line2D([], [], color=INK, lw=1.1, ls="--", label=f"Adjusted P > {pmax:g}"),
            ]
        )
    if any(np.isnan(v[1]) for v in links.values()):
        handles.append(Line2D([], [], color=INK, ls=":", label="P unavailable"))
    legend(fig, o, handles=handles)
    colorbar(fig, o, sm, "Correlation", [0.902, 0.18, 0.018, 0.515])
    rows = []
    for i, a in enumerate(variables):
        for b in variables[i + 1 :]:
            v, p = pairs.get(frozenset((a, b)), (np.nan, np.nan))
            rows.append(("pair", a, b, v, p, "cell" if np.isfinite(v) else "missing"))
    for (a, b), (v, p) in links.items():
        rows.append(("link", a, b, v, p, "unknown" if np.isnan(p) else "pass" if p <= pmax else "above"))
    return result(
        fig,
        "kind source target coefficient padj status",
        rows,
        variables=n,
        pairs=len(pairs),
        missing_pairs=n * (n - 1) // 2 - len(pairs),
        external_objects=len(outside),
        links=len(links),
    )


def _point(theta, radius=1.0):
    return (cos(theta) * radius, sin(theta) * radius)


def _arcs(ax, keys, totals, start, direction, colors):
    gap = min(0.047, 0.54 / len(keys))
    factor = (pi - 0.31 - (len(keys) - 1) * gap) / sum(totals.values())
    cursors = {}
    for key in keys:
        end = start + direction * totals[key] * factor
        lo, hi = sorted((start, end))
        ax.add_patch(Wedge((0, 0), 1.05, np.rad2deg(lo), np.rad2deg(hi), width=0.077, color=colors[key]))
        mid = (start + end) / 2
        x, y = _point(mid, 1.101)
        ax.text(
            x, y, label(key, 21), fontsize=font(0.85), color=INK, va="center", ha="left" if x > 0 else "right"
        )
        cursors[key] = start
        start = end + direction * gap
    return cursors, factor * direction


@register("categorical_chord", 15000)
def categorical_chord(c, o):
    left = names(c["source"], "source", 12)
    right = names(c["target"], "target", 12)
    weights = defaultdict(float)
    for a, b, w in zip(c["source"], c["target"], nums(c, "weight", 0)):
        ensure(w > 0, "Each ribbon needs a positive weight.")
        weights[a, b] += float(w)
    total = sum(weights.values())
    totals_a = {k: sum(w for (a, b), w in weights.items() if k == a) for k in left}
    totals_b = {k: sum(w for (a, b), w in weights.items() if k == b) for k in right}
    fig = sheet(
        o,
        "Category flows",
        f"Source → destination   /   {len(weights)} flows   /   total {total:,.5g}   "
        "·   arc length ∝ weight within each side",
    )
    ax = fig.add_axes([0.115, 0.036, 0.77, 0.756], aspect="equal")
    ax.axis("off")
    ax.set(xlim=(-1.38, 1.38), ylim=(-1.16, 1.16))
    colors = get_palette(o, len(left) + len(right))
    ac = unique_colors(left, o)
    bc = dict(zip(right, colors[len(left) :]))
    ca, step_a = _arcs(ax, left, totals_a, pi / 2 + 0.155, 1, ac)
    cb, step_b = _arcs(ax, right, totals_b, pi / 2 - 0.155, -1, bc)
    rows = []
    for a in left:
        for b in right:
            if (a, b) not in weights:
                continue
            w = weights[a, b]
            a1, b1 = ca[a], cb[b]
            ca[a] += step_a * w
            cb[b] += step_b * w
            a2, b2 = ca[a], cb[b]
            # The outer end of each ribbon points into the destination arc.
            pts = [_point(t, 0.965) for t in np.linspace(a1, a2, 22)]
            codes = [Path.MOVETO] + [Path.LINETO] * 21
            pts.extend([_point(a2, 0.32), _point(b2, 0.32), _point(b2, 0.9)])
            codes.extend([Path.CURVE4] * 3)
            pts.extend(
                [
                    _point(t, 0.9 + 0.068 * (1 - abs(2 * u - 1)))
                    for u, t in zip(np.linspace(0, 1, 23), np.linspace(b2, b1, 23))
                ]
            )
            codes.extend([Path.LINETO] * 23)
            pts.extend([_point(b1, 0.32), _point(a1, 0.32), _point(a1, 0.965), _point(a1)])
            codes.extend([Path.CURVE4] * 3 + [Path.CLOSEPOLY])
            col = ac[a] if o["ribbon_color"] == "source" else bc[b]
            ax.add_patch(PathPatch(Path(pts, codes), facecolor=col, ec="white", alpha=0.61, lw=0.35))
            rows.append([a, b, w, totals_a[a], totals_b[b], w / total])
    return result(
        fig,
        "source target weight source_sum target_sum total_fraction",
        rows,
        sources=len(left),
        targets=len(right),
        flows=len(rows),
        total=total,
    )


@register("network_comparison", 5000)
def network_comparison(c, o):
    conditions = names(c["condition"], "conditions", 6, 2)
    nodes = names(list(dict.fromkeys(v for pair in zip(c["source"], c["target"]) for v in pair)), "nodes", 40)
    net = {k: {} for k in conditions}
    weights = nums(c, "weight")
    for cond, a, b, v in zip(c["condition"], c["source"], c["target"], weights):
        ensure(a != b and v != 0, "Supply signed nonzero edges between different nodes.")
        key = tuple(sorted((a, b)))
        ensure(key not in net[cond], f"{cond}: duplicate undirected edge / 无向边重复。")
        net[cond][key] = v
    bound = max(abs(weights))
    fig = sheet(
        o,
        "Aligned networks",
        f"{len(nodes)} nodes   /   {len(conditions)} conditions   /   "
        f"Common edge scale up to {bound:.3g}   ·   grey = unreported node",
    )
    xy = {k: _point(pi / 2 - i * 2 * pi / len(nodes)) for i, k in enumerate(nodes)}
    a_color, b_color = get_palette(o, 2)
    rows = []
    for ax, (cond, edges) in zip(layout_axes(fig, len(conditions)), net.items()):
        ax.set(xlim=(-1.55, 1.55), ylim=(-1.45, 1.45), aspect="equal")
        ax.axis("off")
        ax.set_title(label(cond, 28), fontsize=font(0.93), loc="center", pad=4, weight="bold")
        active = set()
        for (a, b), v in edges.items():
            active.update((a, b))
            ax.plot(
                *zip(xy[a], xy[b]),
                color=a_color if v > 0 else b_color,
                alpha=0.77,
                lw=0.55 + 2.65 * abs(v) / bound,
            )
            rows.append([cond, a, b, v, *xy[a], *xy[b]])
        for k, (x, y) in xy.items():
            ax.scatter(
                x,
                y,
                s=min(83, 1180 / len(nodes)),
                color=INK if k in active else MISSING,
                edgecolor="white",
                lw=0.92,
                zorder=3,
            )
            if o["show_labels"]:
                ax.text(
                    x * 1.145,
                    y * 1.145,
                    label(k, 12),
                    va="center",
                    ha="center" if abs(x) < 0.1 else "left" if x > 0 else "right",
                    fontsize=font(0.72 if len(conditions) <= 3 else 0.64),
                    color=INK if k in active else MUTED,
                )
    legend(fig, o, {"Positive": a_color, "Negative": b_color})
    return result(
        fig,
        "condition source target weight source_x source_y target_x target_y",
        rows,
        conditions=len(conditions),
        nodes=len(nodes),
        edges=len(rows),
        max_absolute_weight=float(bound),
    )


def _partition(weighted, x, y, width, height):
    """Split at a cumulative weight close to half, along the longer side."""
    if len(weighted) == 1:
        yield weighted[0][0], x, y, width, height
        return
    total = sum(w for _, w in weighted)
    cut, running, best = 1, 0.0, float("inf")
    for j, (_, w) in enumerate(weighted[:-1], 1):
        running += w
        if abs(running - total / 2) < best:
            best = abs(running - total / 2)
            cut = j
    a, b = weighted[:cut], weighted[cut:]
    share = sum(v for _, v in a) / total
    if width >= height:
        yield from _partition(a, x, y, width * share, height)
        yield from _partition(b, x + width * share, y, width * (1 - share), height)
    else:
        yield from _partition(a, x, y + height * (1 - share), width, height * share)
        yield from _partition(b, x, y, width, height * (1 - share))


@register("nested_treemap", 320)
def nested_treemap(c, o):
    unique(zip(c["parent"], c["item"]), "parent, item")
    groups = names(c["parent"], "parent", 12)
    colors = unique_colors(groups, o)
    blocks = defaultdict(list)
    for parent, item, amount in zip(c["parent"], c["item"], nums(c, "weight", 0)):
        ensure(amount > 0, "Areas require positive additive weights.")
        blocks[parent].append((item, float(amount)))
    sizes = sorted([(k, sum(w for _, w in blocks[k])) for k in groups], key=lambda t: -t[1])
    total = sum(v for k, v in sizes)
    fig = sheet(
        o,
        "Functional composition",
        f"{len(groups)} categories   /   {len(c['item'])} items   /   "
        f"total weight {total:,.5g}   ·   area ∝ weight",
    )
    ax = fig.add_axes([0.048, 0.062, 0.916, 0.732])
    ax.axis("off")
    width, height = o["width"] * 0.916 * 72, o["height"] * 0.732 * 72
    ax.set(xlim=(0, width), ylim=(0, height))
    rows, hidden = [], 0
    for parent, x, y, w, h in _partition(sizes, 0.0, 0.0, width, height):
        leaves = sorted(blocks[parent], key=lambda t: -t[1])
        for j, (item, a, b, rw, rh) in enumerate(_partition(leaves, x, y, w, h)):
            value = dict(leaves)[item]
            color = colors[parent]
            ax.add_patch(
                Rectangle((a, b), rw, rh, fc=color, alpha=0.98 - 0.075 * (j % 4), ec="white", lw=0.94)
            )
            text = f"{value / total:.1%}" if o["percent"] else f"{value:,.4g}"
            fs = min(font(0.87), (rw - 4) / (0.62 * max(len(item), len(text))), (rh - 3) / 2.7)
            if fs >= 5.5:
                ax.text(
                    a + rw * 0.5,
                    b + rh * 0.5,
                    f"{item}\n{text}",
                    color=contrast_ink(color),
                    fontsize=fs,
                    weight="bold",
                    ha="center",
                    va="center",
                    linespacing=1.27,
                )
            else:
                hidden += 1
            rows.append(
                [
                    parent,
                    item,
                    value,
                    value / total,
                    a / width,
                    b / height,
                    rw / width,
                    rh / height,
                    int(fs >= 5.5),
                ]
            )
        ax.add_patch(Rectangle((x, y), w, h, fc="none", ec="white", lw=3.3))
    legend(fig, o, colors)
    return result(
        fig,
        "parent item weight total_fraction x y width height labelled",
        rows,
        parents=len(groups),
        items=len(rows),
        total_weight=total,
        omitted_labels=hidden,
    )
