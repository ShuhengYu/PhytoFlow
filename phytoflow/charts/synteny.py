"""Physical and ordinal views of a common set of explicit anchor pairs."""

from __future__ import annotations

import re
from collections import defaultdict
from dataclasses import dataclass, field

import numpy as np
from matplotlib.patches import PathPatch, Polygon, Rectangle
from matplotlib.path import Path

from .anchor_import import MAX_PAIRS
from .studio_common import INK, MUTED, PALE, canvas, label, note, numeric, register
from .style import get_palette


@dataclass(frozen=True)
class Locus:
    genome: str
    chrom: str
    # A chromosome property, not part of a locus's identity.
    length: int = field(compare=False)
    start: int
    end: int
    gene: str
    strand: str

    @property
    def mid(self):
        return (self.start - 1 + self.end) / 2


def _loci(c, side, n, rank):
    def col(k, default=""):
        return c.get(k + "_" + side, [default] * n)

    start = numeric(col("start"), "start_" + side, 1, integer=True)
    end = numeric(col("end"), "end_" + side, 1, integer=True) if "end_" + side in c else start
    if "length_" + side not in c and not rank:
        raise ValueError(
            "Provide chromosome lengths for bp, or choose Anchor rank / 缺少全长时请用锚定基因次序。"
        )
    lens = (
        numeric(col("length"), "length_" + side, 1, optional=rank, integer=True)
        if "length_" + side in c
        else np.full(n, np.nan)
    )
    bad = (end < start) | (end > lens)
    if bad.any():
        raise ValueError(
            f"{side.upper()} row {np.flatnonzero(bad)[0] + 2}: require 1 ≤ start ≤ end ≤ length."
        )
    for g, ch, ln, x, y, name, strand in zip(
        col("genome"), col("chr"), lens, start, end, col("gene"), col("strand")
    ):
        if strand not in ("+", "-", ".", ""):
            raise ValueError("Strand must be +, - or .")
        yield Locus(g, ch, int(ln) if np.isfinite(ln) else 0, int(x), int(y), name, strand or ".")


def prepare_blocks(c, o):
    blocks, lengths, seen, genes = defaultdict(list), defaultdict(dict), set(), {}
    rightmost = defaultdict(int)
    n = len(c["block"])
    rank = o["scale"] == "rank"
    for k, a, b in zip(c["block"], _loci(c, "a", n, rank), _loci(c, "b", n, rank)):
        if a.genome == b.genome:
            raise ValueError("Use distinct assembly labels for A and B, including self comparisons.")
        if blocks[k] and any(
            p.chrom != q.chrom or p.genome != q.genome for p, q in zip(blocks[k][0], (a, b))
        ):
            raise ValueError(f"{k}: each block ID must refer to just one chromosome pair.")
        if (k, a, b) in seen:
            raise ValueError(f"{k}: duplicate anchor pair.")
        seen.add((k, a, b))
        for p in (a, b):
            ln = lengths[p.genome].setdefault(p.chrom, p.length)
            if p.length and ln and ln != p.length:
                raise ValueError(f"{p.genome} / {p.chrom}: conflicting chromosome lengths.")
            if p.length and not ln:
                lengths[p.genome][p.chrom] = p.length
            key = (p.genome, p.chrom)
            rightmost[key] = max(rightmost[key], p.end)
            if lengths[p.genome][p.chrom] and rightmost[key] > lengths[p.genome][p.chrom]:
                raise ValueError(f"{p.genome} / {p.chrom}: locus exceeds chromosome length.")
            if p.gene and genes.setdefault((p.genome, p.gene), p) != p:
                raise ValueError(f"{p.gene}: inconsistent location or strand.")
        blocks[k].append((a, b))
    if not 2 <= len(lengths) <= 8 or max(map(len, lengths.values())) > 50:
        raise ValueError("Select 2–8 genomes and up to 50 chromosomes per genome.")

    def natural_key(text):
        return [int(k) if k.isdigit() else k.casefold() for k in re.split("([0-9]+)", text)]

    for g in lengths:
        lengths[g] = dict(sorted(lengths[g].items(), key=lambda item: natural_key(item[0])))
    order = [x.strip() for x in o["order"].split(",")] if o["order"] else list(lengths)
    if len(order) != len(lengths) or set(order) != set(lengths):
        raise ValueError("Include each genome exactly once in the order.")
    if o["scale"] == "rank":
        groups = defaultdict(set)
        for rows in blocks.values():
            for pair in rows:
                for p in pair:
                    groups[p.genome, p.chrom].add(p.mid)
        ranks = {}
        for (g, ch), positions in groups.items():
            lengths[g][ch] = len(positions)
            ranks[g, ch] = {pos: i + 0.5 for i, pos in enumerate(sorted(positions))}

        def coord(p):
            return ranks[p.genome, p.chrom][p.mid]
    else:

        def coord(p):
            return p.mid

    kept = {k: v for k, v in blocks.items() if len(v) >= o["min_pairs"]}
    if not kept:
        raise ValueError("No blocks pass the minimum number of anchors.")
    if o["focus"] and o["focus"] not in kept:
        raise ValueError("Unknown or filtered block. Available: " + ", ".join(list(kept)[:6]))
    return kept, {g: lengths[g] for g in order}, coord


def _ribbon(ax, a, b, top, bottom, color, opacity):
    mid = (top + bottom) * 0.5
    verts = [
        (a[0], top),
        (a[0], mid),
        (b[0], mid),
        (b[0], bottom),
        (b[1], bottom),
        (b[1], mid),
        (a[1], mid),
        (a[1], top),
        (a[0], top),
    ]
    path = Path(
        verts, [Path.MOVETO] + [Path.CURVE4] * 3 + [Path.LINETO] + [Path.CURVE4] * 3 + [Path.CLOSEPOLY]
    )
    ax.add_patch(PathPatch(path, facecolor=color, lw=0.55, edgecolor=color, alpha=opacity, zorder=1))


def _tracks(fig, blocks, lengths, coord, colors, o):
    genomes = list(lengths)
    n = len(genomes)
    offsets = {}
    largest = max(sum(ch.values()) for ch in lengths.values())
    gap = largest * 0.017
    span = max(sum(ch.values()) + (len(ch) - 1) * gap for ch in lengths.values())
    ax = fig.add_axes([0.195, 0.135, 0.77, 0.66])
    ax.axis("off")
    ax.set(xlim=(0, span), ylim=(n - 0.72, -0.32))
    for i, (g, seqs) in enumerate(lengths.items()):
        left = (span - sum(seqs.values()) - (len(seqs) - 1) * gap) / 2
        ax.text(
            -span * 0.025,
            i,
            label(g, 18),
            ha="right",
            va="center",
            color=INK,
            fontweight="bold",
            fontsize="small",
        )
        for j, (ch, ln) in enumerate(seqs.items()):
            offsets[g, ch] = left
            ax.add_patch(
                Rectangle(
                    (left, i - 0.074), ln, 0.148, facecolor="#F1F5F6", edgecolor=INK, linewidth=0.78, zorder=3
                )
            )
            if len(seqs) <= 16 or j % 2 == 0:
                ax.text(
                    left + ln * 0.5,
                    i,
                    label(ch, 10),
                    ha="center",
                    va="center",
                    color=INK,
                    fontsize=max(5, min(8, 90 / len(seqs))),
                    zorder=4,
                    rotation=60 if len(seqs) > 15 else 0,
                )
            left += ln + gap
    hits = []
    large = len(blocks) > 180
    for k, rows in sorted(blocks.items(), key=lambda item: (item[0] == o["focus"], -len(item[1]))):
        i, j = (genomes.index(p.genome) for p in rows[0])
        if abs(i - j) != 1:
            raise ValueError("For ribbons, order the genomes so each linked pair is adjacent or use Dots.")
        ordered = sorted(rows, key=lambda p: coord(p[0]))

        def pos(p):
            return offsets[p.genome, p.chrom] + coord(p)

        xs = [pos(p[0]) for p in ordered]
        ys = [pos(p[1]) for p in ordered]
        # Do not invent a continuous band through a mixed-order block.
        opacity = (
            (0.035 if large else 0.09)
            if o["focus"] and o["focus"] != k
            else (0.28 if large and k != o["focus"] else 0.68)
        )
        if len(blocks) <= 3000:
            hits.append((ax, ((np.median(xs) + np.median(ys)) / 2, (i + j) / 2), k))
        if len(ys) > 1 and (np.all(np.diff(ys) >= 0) or np.all(np.diff(ys) <= 0)):
            _ribbon(ax, (xs[0], xs[-1]), (ys[0], ys[-1]), i, j, colors[k], opacity)
        elif large or len(ys) > 2000:
            # Draw one neutral centreline, never a fabricated monotone span.
            x, y = np.median(xs), np.median(ys)
            _ribbon(ax, (x, x), (y, y), i, j, colors[k], opacity)
        else:
            for x, y in zip(xs, ys):
                _ribbon(ax, (x, x), (y, y), i, j, colors[k], opacity)
    size = 10 ** np.floor(np.log10(max(1, span / 4)))
    size *= 2 if span / size > 10 else 1
    ax.plot([0, size], [n - 0.8] * 2, lw=1.4, c=INK, clip_on=False)
    scale = (
        f"{size:g} ranks"
        if o["scale"] == "rank"
        else (f"{size / 1e6:g} Mb" if size >= 1e6 else f"{size:,.0f} bp")
    )
    ax.text(size + span * 0.016, n - 0.8, scale, va="center", color=MUTED, fontsize="x-small")
    return hits


def _dots(fig, blocks, lengths, coord, colors, o):
    hits = []
    groups = defaultdict(list)
    genomes = list(lengths)
    for k, pairs in blocks.items():
        a, b = pairs[0]
        swap = genomes.index(a.genome) > genomes.index(b.genome)
        key = (b.genome, a.genome) if swap else (a.genome, b.genome)
        for x, y in pairs:
            groups[key].append((k, y, x) if swap else (k, x, y))
    if len(groups) > 6:
        raise ValueError("Choose at most six genome comparisons for a dot panel.")
    cols = min(len(groups), 3)
    grid = fig.add_gridspec(
        (len(groups) + cols - 1) // cols,
        cols,
        left=0.1,
        right=0.97,
        bottom=0.18,
        top=0.8,
        wspace=0.43,
        hspace=0.85,
    )
    for i, ((ga, gb), rows) in enumerate(sorted(groups.items(), key=lambda kv: genomes.index(kv[0][0]))):
        ax = fig.add_subplot(grid[i])
        starts = {}
        for axis, g in zip(("x", "y"), (ga, gb)):
            sizes = lengths[g]
            edges = np.cumsum([0, *sizes.values()])
            starts[g] = dict(zip(sizes, edges))
            for t in edges[1:-1]:
                (ax.axvline if axis == "x" else ax.axhline)(t, color=PALE, lw=0.8, zorder=0)
            ticks = (edges[1:] + edges[:-1]) / 2
            limit = 14 if len(groups) == 1 else 8
            skip = max(1, (len(sizes) + limit - 1) // limit)
            getattr(ax, f"set_{axis}ticks")(
                ticks[::skip],
                [label(k, 9) for k in list(sizes)[::skip]],
                fontsize="x-small",
                rotation=45 if axis == "x" and len(sizes) > 5 else 0,
            )
            getattr(ax, f"set_{axis}lim")(0, edges[-1])
        rows.sort(key=lambda r: r[0] == o["focus"])
        # Keep the vector plot complete. Cap only the hit-test index for mouse movement.
        stride = max(1, int(np.ceil(len(rows) / 4500)))
        last = None
        for j, (k, a, b) in enumerate(rows):
            if not j % stride or (last != k and len(blocks) <= 3000):
                hits.append((ax, (starts[ga][a.chrom] + coord(a), starts[gb][b.chrom] + coord(b)), k))
            last = k
        ax.scatter(
            [starts[ga][a.chrom] + coord(a) for _, a, b in rows],
            [starts[gb][b.chrom] + coord(b) for _, a, b in rows],
            s=max(0.55, min(18, 1900 / len(rows))),
            linewidths=0,
            c=[colors[k] if not o["focus"] or k == o["focus"] else PALE for k, _, _ in rows],
        )
        ax.set_xlabel(o["xlabel"] or label(ga))
        ax.set_ylabel(o["ylabel"] or label(gb))
        ax.tick_params(length=0)
        for spine in ax.spines.values():
            spine.set_color("#92A6AE")
    return hits


def _local(fig, pairs, coord, color, o):
    rotate = len(pairs) > 8 or any(len(p.gene) > 11 for row in pairs for p in row)
    if rotate:
        fig.set_figheight(max(6.5, fig.get_figheight()))
    ax = fig.add_axes([0.08, 0.16, 0.84, 0.62])
    ax.set(xlim=(0, 1), ylim=(2.24, -1.24) if rotate else (1.34, -0.34))
    ax.axis("off")
    centers = {}
    for i, side in enumerate(zip(*pairs)):
        loci = sorted(set(side), key=lambda x: (coord(x), x.gene))
        rank = o["scale"] == "rank"
        low, high = (
            min(coord(p) - 0.5 if rank else p.start - 1 for p in loci),
            max(coord(p) + 0.5 if rank else p.end for p in loci),
        )
        span = max(1, high - low)
        ax.plot([0, 1], [i, i], lw=1, color=MUTED)
        first = loci[0]
        units = "rank" if rank else "bp"
        ax.text(
            0.5,
            i + (1 if i else -1) * (1.19 if rotate else 0.30),
            f"{label(first.genome)} · {label(first.chrom)}    {int(low) + 1:,} – {int(high):,} {units}",
            ha="center",
            va="center",
            color=INK,
            weight="bold",
            fontsize="small",
        )
        last = -1
        for p in loci:
            x = 0.04 + 0.92 * (coord(p) - low) / span
            centers[p] = x
            sign = -1 if p.strand == "-" else 1
            w = sign * min(0.034, 0.35 / len(loci))
            verts = [
                (x - w, i - 0.04),
                (x + 0.28 * w, i - 0.04),
                (x + w, i),
                (x + 0.28 * w, i + 0.04),
                (x - w, i + 0.04),
            ]
            if p.strand == ".":
                verts = [(x - w, i - 0.04), (x + w, i - 0.04), (x + w, i + 0.04), (x - w, i + 0.04)]
            ax.add_patch(Polygon(verts, fc=color, ec=INK, lw=0.45, zorder=4))
            if p.gene and x - last >= (0.033 if rotate else 0.115):
                display = p.gene
                if len(display) > 21:
                    display = display[:8] + "…" + display[-12:]
                ax.text(
                    x,
                    i + (1 if i else -1) * (0.09 if rotate else 0.13),
                    display,
                    ha=("right" if i else "left") if rotate else "center",
                    rotation=68 if rotate else 0,
                    rotation_mode="anchor",
                    va="center",
                    color=INK,
                    fontsize=6.7 if rotate else "x-small",
                )
                last = x
    for a, b in pairs:
        x, y = centers[a], centers[b]
        _ribbon(ax, (x - 0.009, x + 0.009), (y - 0.009, y + 0.009), 0, 1, color, 0.32)


@register("synteny_atlas", MAX_PAIRS)
def synteny_atlas(c, o):
    blocks, lengths, coord = prepare_blocks(c, o)
    view = o["view"]
    if view == "ribbons" and len(blocks) > 3000:
        raise ValueError("Use Dots for >3,000 blocks.")
    chosen = o["focus"] or (next(iter(blocks)) if view == "local" else "")
    colors = dict(zip(blocks, get_palette(o, len(blocks))))
    if len(blocks) > 180:
        chroms = list(dict.fromkeys((p[0][0].genome, p[0][0].chrom) for p in blocks.values()))
        by_ch = dict(zip(chroms, get_palette(o, len(chroms))))
        colors = {k: by_ch[p[0][0].genome, p[0][0].chrom] for k, p in blocks.items()}
    if chosen and not o["custom_colors"]:
        colors[chosen] = "#C35319"
    total = sum(map(len, blocks.values()))
    units = "Physical position (bp)" if o["scale"] == "bp" else "Anchor midpoint rank (per chromosome)"
    title = {"local": "Local gene order", "dots": "Anchor dot plot", "ribbons": "Chromosome synteny"}[view]
    caption = f"{len(lengths)} genomes   /   {len(blocks):,} blocks   /   {total:,} anchors"
    if chosen:
        caption += f"   /   {label(chosen)} · {len(blocks[chosen])} pairs"
    visible = blocks.get(chosen, [])
    pager = None
    if view == "local":
        pos = o["offset"]
        if pos >= len(visible):
            raise ValueError(f"Offset must be below {len(visible)}. / 起点超出区块范围。")
        visible = sorted(visible, key=lambda pair: (coord(pair[0]), pair[0].gene))[pos : pos + o["window"]]
        if len(visible) < len(blocks[chosen]):
            pager = {"offset": pos, "limit": o["window"], "count": len(visible), "total": len(blocks[chosen])}
            caption += f"   /   {pos + 1}–{pos + len(visible)}"
    fig = canvas(o, title, caption)
    hits = []
    if view == "local":
        _local(fig, visible, coord, colors[chosen], o)
        note(fig, units + "   ·   Independent windows   ·   Arrows = strand, rectangles = unknown")
    else:
        hits = (_dots if view == "dots" else _tracks)(fig, blocks, lengths, coord, colors, o)
        desc = "Color by source chromosome" if len(blocks) > 180 else "Color by block (palette cycles)"
        note(
            fig,
            units
            + "   ·   "
            + desc
            + ("   ·   Mixed order: centreline" if view == "ribbons" and len(blocks) > 180 else ""),
        )
    details = []
    if chosen:
        details = [
            [
                a.gene or "—",
                f"{a.chrom}:{a.start}-{a.end} {a.strand}",
                b.gene or "—",
                f"{b.chrom}:{b.start}-{b.end} {b.strand}",
            ]
            for a, b in visible[:100]
        ]
    return fig, {
        "_data": (
            (
                "block",
                "genome_a",
                "chr_a",
                "gene_a",
                "start_a",
                "end_a",
                "strand_a",
                "genome_b",
                "chr_b",
                "gene_b",
                "start_b",
                "end_b",
                "strand_b",
                *(("rank_a", "rank_b") if o["scale"] == "rank" else ()),
            ),
            (
                (
                    key,
                    a.genome,
                    a.chrom,
                    a.gene,
                    a.start,
                    a.end,
                    a.strand,
                    b.genome,
                    b.chrom,
                    b.gene,
                    b.start,
                    b.end,
                    b.strand,
                    *((int(coord(a) + 0.5), int(coord(b) + 0.5)) if o["scale"] == "rank" else ()),
                )
                for key, pairs in blocks.items()
                if view != "local" or key == chosen
                for a, b in (visible if view == "local" else pairs)
            ),
        ),
        "anchors": total,
        "blocks": len(blocks),
        "filtered": len(c["block"]) - total,
        "focus": chosen,
        "_hits": hits,
        "_inspect": {
            "key": "focus",
            "pager": pager,
            "values": list(blocks)[:3000],
            "total": len(blocks),
            "nrows": len(visible),
            "columns": ["Gene A", "A · bp", "Gene B", "B · bp"],
            "rows": details,
        },
    }
