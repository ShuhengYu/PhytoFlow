"""Layered physical chromosome tracks. Chromosome spans never come from observed extrema."""

import math
from collections import Counter

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.patches import PathPatch, Wedge
from matplotlib.path import Path

from .style import chart_colorbar, get_cmap

from .studio_common import (
    INK,
    MUTED,
    canvas,
    label,
    note,
    numeric,
    register,
    target_ids,
    unique_colors,
)


def polar(deg, r):
    a = math.radians(deg)
    return r * math.cos(a), r * math.sin(a)


def limits(values):
    valid = values[np.isfinite(values)]
    if not len(valid):
        return None
    lo, hi = float(valid.min()), float(valid.max())
    if lo == hi:
        d = max(0.01, abs(lo) * 0.05)
        lo, hi = lo - d, hi + d
    return Normalize(lo, hi)


@register("genome_circos", 8000)
def genome_circos(c, o):
    names = c["chrom"].tolist()
    colors = unique_colors(names, o, limit=40)
    lengths = {}
    values = (
        numeric(c["length"], "length", 1, optional=True, integer=True)
        if "length" in c
        else [np.nan] * len(names)
    )
    meta = o.get("_job_chrom_lengths", {})
    for i, (ch, ln) in enumerate(zip(names, values)):
        if ch in meta:
            from_job = int(meta[ch])
            if from_job < 1 or (np.isfinite(ln) and from_job != ln):
                raise ValueError(f"{ch}: length differs from job metadata.")
            ln = from_job
        if np.isfinite(ln) and lengths.setdefault(ch, int(ln)) != ln:
            raise ValueError(f"{ch}: conflicting chromosome lengths at row {i + 2}.")
    for ch in colors:
        if ch not in lengths:
            raise ValueError(f"Supply chromosome length (bp) for {ch}, or import a family job.")
    start = numeric(c["start"], "start", 1, integer=True)
    end = numeric(c["end"], "end", 1, optional=True, integer=True) if "end" in c else start
    end = np.where(np.isnan(end), start, end)
    if ((start > end) | (end > [lengths[ch] for ch in names])).any():
        raise ValueError("Each locus must satisfy 1 ≤ start ≤ end ≤ chromosome length.")
    focus = o["focus"]
    if focus and focus not in lengths:
        raise ValueError("Highlight a chromosome from the input table.")
    targets = set(target_ids(o["genes"]))
    if targets and "label" not in c:
        raise ValueError("Map a label column to highlight a family or gene.")
    if targets:
        missing = targets.difference(c["label"])
        if missing:
            raise ValueError("Unknown locus labels: " + ", ".join(sorted(missing)[:5]))
    chosen = {i for i, name in enumerate(c.get("label", ())) if name in targets}
    active = {k: numeric(c[k], k, optional=True) for k in o["tracks"].split("_") if k in c}
    norms = {k: limits(v) for k, v in active.items()}
    active = {k: v for k, v in active.items() if norms[k]}
    if "point" in o["tracks"].split("_") and "point" not in active:
        raise ValueError("请映射散点数值列 / Supply a measured point column for the selected track.")
    if o["links"] and (("to_chr" in c) != ("to_pos" in c)):
        raise ValueError("Map both partner chromosome and position.")
    links = {}
    if o["links"] and "to_chr" in c:
        to = numeric(c["to_pos"], "to_pos", 1, optional=True, integer=True)
        for i, (ch, bp) in enumerate(zip(c["to_chr"], to)):
            if not ch and np.isnan(bp):
                continue
            if ch not in lengths or not np.isfinite(bp) or bp > lengths[ch]:
                raise ValueError(f"Invalid partner chromosome or coordinate at row {i + 2}.")
            links[i] = (ch, bp - 0.5)
    gap = min(4, 50 / len(lengths))
    unit = (360 - gap * len(lengths)) / sum(lengths.values())
    pos = 90 - gap * 0.5
    origin = {}
    for ch in colors:
        origin[ch] = pos
        pos -= gap + lengths[ch] * unit

    def angle(ch, x):
        return origin[ch] - unit * x

    total = sum(lengths.values())
    dense = len(lengths) > 14 or any(len(ch) > 10 for ch in colors)
    if dense:
        o["width"] = max(o["width"], 9.3)
        o["height"] = max(o["height"], 6.9)
    fig = canvas(
        o,
        "Chromosome landscape",
        f"{len(colors)} sequences   /   {total / 1e6:,.2f} Mb   /   {len(links):,} links"
        + (f"   /   {label(focus)}" if focus else ""),
    )
    ax = fig.add_axes([0.018, 0.09, 0.73 if active else 0.96, 0.75], aspect="equal")
    ax.set(xlim=(-1.21, 1.21), ylim=(-1.21, 1.21))
    ax.axis("off")
    radii = {k: 0.84 - 0.18 * i for i, k in enumerate(active)}
    inner = 0.845 - 0.18 * len(active)
    signed = "heat" in active and norms["heat"].vmin < 0
    cmap = plt.get_cmap(get_cmap(o, diverging=signed, fallback="RdBu_r" if signed else "viridis"))
    if "heat" in active and norms["heat"].vmin < 0 < norms["heat"].vmax:
        extreme = max(abs(norms["heat"].vmin), norms["heat"].vmax)
        norms["heat"] = Normalize(-extreme, extreme)
    if "bar" in active:
        norm = norms["bar"]
        norms["bar"] = Normalize(min(norm.vmin, 0), max(norm.vmax, 0))
    small = []
    hits = []
    for ch, col in colors.items():
        a, b = angle(ch, lengths[ch]), origin[ch]
        center = (a + b) / 2
        ax.add_patch(
            Wedge((0, 0), 1, a, b, width=0.068, facecolor=col, alpha=1 if not focus or ch == focus else 0.32)
        )
        if b - a < max(4, len(ch) * 2) or len(ch) > 10:
            small.append(ch)
        else:
            ax.text(
                *polar(center, 1.079),
                ch,
                rotation=(center % 180) - 90,
                ha="center",
                va="center",
                fontsize="small",
                color=INK,
                fontweight="bold",
            )
        hits.extend((ax, polar(t, 0.966), ch) for t in np.linspace(a, b, max(2, int((b - a) / 2.5))))
        for k, r in radii.items():
            ax.add_patch(Wedge((0, 0), r, a, b, width=0.146, fc="#F1F4F7"))
            if k == "bar":
                zero = r - 0.146 + 0.146 * norms["bar"](0)
                ax.add_patch(Wedge((0, 0), zero, a, b, width=0.004, fc=MUTED))
    marks = []
    for i, ch in enumerate(names):
        a, b = angle(ch, end[i]), angle(ch, start[i] - 1)
        mid = (a + b) / 2
        col = colors[ch]
        dim = bool((focus and focus != ch) or (targets and i not in chosen)) and i not in chosen
        if i in links:
            dst, bp = links[i]
            target = angle(dst, bp)
            path = Path(
                [
                    polar(mid, inner),
                    polar(mid, inner * 0.22),
                    polar(target, inner * 0.22),
                    polar(target, inner),
                ],
                [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4],
            )
            ax.add_patch(
                PathPatch(
                    path,
                    fill=False,
                    ec=col,
                    alpha=0.07 if dim and dst != focus else 0.52,
                    lw=1 if len(links) <= 100 else 0.35,
                )
            )
        ax.add_patch(Wedge((0, 0), 0.908, a, b, width=0.04, facecolor=col, alpha=0.3 if dim else 1))
        if a + 0.12 > b:
            ax.plot(*zip(polar(mid, 0.866), polar(mid, 0.913)), lw=0.75, color=col)
        for k, r in radii.items():
            v = active[k][i]
            if not np.isfinite(v):
                continue
            val = norms[k](v)
            if k == "point":
                ax.plot(*polar(mid, r - .13 + .114*val), marker="o", ms=3.3, mec="white", mew=.27,
                        color=col, alpha=.25 if dim else .96, zorder=4, linestyle="none")
                continue
            if k == "heat":
                lo, hi, fill = r - 0.146, r, cmap(val)
            else:
                lo, hi = sorted((r - 0.146 + 0.146 * norms[k](0), r - 0.146 + 0.146 * val))
                fill = col
            if b - a < 0.12:
                ax.plot(*zip(polar(mid, lo), polar(mid, hi)), lw=0.75, c=fill)
            else:
                ax.add_patch(Wedge((0, 0), hi, a, b, width=hi - lo, fc=fill))
        if i in chosen:
            ax.scatter(*polar(mid, 0.921), s=32, c="#FFCA60", edgecolor=INK, linewidths=0.7, zorder=6)
        if "label" in c and c["label"].iloc[i] and (not targets or i in chosen):
            marks.append((dim, mid, c["label"].iloc[i], col))
    placed = []
    for _, a, txt, col in sorted(marks, key=lambda v: v[0]):
        if len(placed) >= o["labels"]:
            break
        if any(abs((a - h + 180) % 360 - 180) < 14 for h in placed):
            continue
        placed.append(a)
        x, y = polar(a, 1.23)
        ax.annotate(
            label(txt, 15),
            polar(a, 1.01),
            xytext=(x, y),
            ha="left" if x > 0 else "right",
            va="center",
            fontsize="x-small",
            color=INK,
            arrowprops={"arrowstyle": "-", "lw": 0.7, "color": col},
        )
    for i, k in enumerate(active):
        norm = norms[k]
        y = 0.68 - i * (0.135 if len(active) == 3 else 0.18)
        heading = f"{i + 1}   {label(o['_mapping'][k], 17)}"
        if o["legend_pos"] == "auto" or k != "heat" and o["legend_pos"] != "none":
            fig.text(0.765, y + 0.075, heading, weight="bold", fontsize="small", color=INK)
        if k == "heat":
            box = fig.add_axes([0.765, y, 0.16, 0.022])
            cb = chart_colorbar(
                fig, o,
                ScalarMappable(norm=norm, cmap=cmap),
                cax=box,
                orientation="horizontal",
                ticks=[norm.vmin, norm.vmax],
            )
            cb.ax.tick_params(labelsize="x-small", length=2)
            if o["legend_pos"] != "auto":
                cb.set_label(heading, fontsize="small")
        elif o["legend_pos"] != "none":
            kind = "Points" if k == "point" else "Bars"
            fig.text(0.765, y, f"{kind}   {norm.vmin:.3g} … {norm.vmax:.3g}", fontsize="small", color=MUTED)
    if small:
        x = 0.765 if active else 0.94
        fig.text(x, 0.36, f"Short / long-name arcs ({len(small)})", color=INK, fontsize=8, weight="bold")
        for j, ch in enumerate(small[:8]):
            fig.text(x, 0.324 - j * 0.031, "●", color=colors[ch], fontsize=8)
            fig.text(
                x + 0.019,
                0.324 - j * 0.031,
                ch if len(ch) <= 24 else ch[:9] + "…" + ch[-13:],
                fontsize=7.5,
                color=INK,
                weight="bold" if ch == focus else "normal",
            )
        if len(small) > 8:
            fig.text(x, 0.075, f"+ {len(small) - 8} in plot data", color=MUTED, fontsize=7.5)
    counts = Counter(names)
    note(fig, "Clockwise from 12 o’clock   ·   Arc length ∝ bp   ·   Tracks from outside in")
    return fig, {
        "_data": (
            ("chrom", "length", "start", "end", "label", "heat", "bar", "to_chr", "to_pos", "selected_locus")
            + (("point",) if "point" in active else ()),
            (
                (
                    ch,
                    lengths[ch],
                    int(start[i]),
                    int(end[i]),
                    c["label"].iloc[i] if "label" in c else "",
                    active["heat"][i] if "heat" in active else "",
                    active["bar"][i] if "bar" in active else "",
                    links[i][0] if i in links else "",
                    int(links[i][1] + 0.5) if i in links else "",
                    int(i in chosen) if targets else "",
                ) + ((active["point"][i],) if "point" in active else ())
                for i, ch in enumerate(names)
            ),
        ),
        "chromosomes": len(lengths),
        "highlighted_loci": len(chosen),
        "links": len(links),
        "labels": len(placed),
        "tracks": ", ".join(active),
        "focus": focus,
        "_hits": hits,
        "_inspect": {
            "key": "focus",
            "values": list(colors),
            "columns": ["Sequence", "Length (bp)", "Rows"],
            "rows": [[ch, lengths[ch], counts[ch]] for ch in colors if not focus or ch == focus],
        },
    }
