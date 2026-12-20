"""Gene-family views. All positions, matches, topology and variant calls are user supplied."""

from __future__ import annotations

from collections import Counter, defaultdict
from math import pi

import numpy as np
from matplotlib.font_manager import FontProperties
from matplotlib.patches import FancyArrow, PathPatch, Rectangle
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D

from .plant_common import (
    MISSING,
    NEUTRAL,
    bp,
    colorbar,
    consistent,
    ensure,
    font,
    legend,
    names,
    nums,
    panel,
    result,
    scale,
    sheet,
    strings,
    tiles,
    unique,
    zscores,
)
from .studio_common import (
    INK,
    MUTED,
    axis_labels,
    label,
    numeric,
    register,
    unique_colors,
)


@register("cis_track", 4000)
def cis_track(c, o):
    genes = names(c["gene_id"], "gene_id", 72)
    lengths, classes, sites = {}, {}, {}
    scanned = bp(c, "scanned_bp", low=0)
    pos = nums(c, "position_bp", -(10**13), -1, optional=True, integer=True)
    matrix, columns = {}, []
    if "tracks" in c:
        tracks = c["tracks"]
        columns = names(tracks.columns, "expression", 15)
        for col in columns:
            vals = numeric(tracks[col].astype(str).str.strip(), col, optional=True)
            for gene, v in zip(c["gene_id"], vals):
                if np.isfinite(v):
                    consistent(matrix, (gene, col), float(v), "expression")
        ensure(matrix, "The selected expression columns are empty.")
    empty, matches = set(), 0
    for i, (gene, span, x, motif, cat) in enumerate(
        zip(c["gene_id"], scanned, pos, c["motif"], c["category"])
    ):
        consistent(lengths, gene, int(span), "scanned_bp")
        if np.isnan(x) and not motif and not cat:
            ensure(gene not in empty, f"{gene}: duplicate empty row.")
            empty.add(gene)
            continue
        ensure(
            motif and cat and np.isfinite(x) and -span <= x < 0,
            f"Row {i + 2}: supply motif, category and position inside the scanned upstream interval.",
        )
        consistent(classes, motif, cat, "motif category")
        matches += 1
        key = (gene, motif, int(x))
        if o["collapse"] and key in sites:
            sites[key][3] += 1
        else:
            sites[key if o["collapse"] else i] = [gene, motif, int(x), 1]
    counts = Counter(v[0] for v in sites.values())
    ensure(not empty.intersection(counts), "A gene cannot have both a hit and a no-hit row.")
    colors = unique_colors(classes.values(), o)
    span = max(lengths.values()) or 1
    unscanned = sum(not v for v in lengths.values())
    zero = len(empty) - unscanned
    fig = sheet(
        o,
        "Upstream cis-element landscape",
        f"{len(genes)} genes   /   {matches} matches   /   {len(sites)} plotted   /   "
        f"{zero} without hits   /   {unscanned} unscanned",
    )
    split = 0.625 if columns else 0.934
    ax = panel(fig, [0.167, 0.194, split - 0.167, 0.598], grid="x")
    ax.set(xlim=(-span * 1.01, span * 0.014), ylim=(len(genes) - 0.45, -0.55))
    ax.spines["left"].set_visible(False)
    ax.set_yticks(range(len(genes)), genes, fontsize=min(font(0.8), max(5, 40 * o["height"] / len(genes))))
    ax.tick_params(axis="y", length=0)
    ax.ticklabel_format(axis="x", style="plain", useOffset=False)
    ax.locator_params(axis="x", nbins=5)
    axis_labels(ax, o, "Position relative to reference (bp)")
    ax.axvline(0, color=INK, lw=0.8)
    order = {g: i for i, g in enumerate(genes)}
    for g, i in order.items():
        if i % 2 == 0:
            ax.axhspan(i - 0.47, i + 0.47, color="#F6F9FB", zorder=-2)
        if lengths[g]:
            ax.plot([-lengths[g], 0], [i, i], color=NEUTRAL, lw=1, zorder=1)
        else:
            ax.text(-span * 0.5, i, "unscanned", fontsize=font(0.67), ha="center", va="center", color=MUTED)
        ax.text(
            1.013,
            i,
            str(counts[g]) if lengths[g] else "–",
            transform=ax.get_yaxis_transform(),
            va="center",
            color=MUTED,
            fontsize=font(0.72),
        )
    ax.text(1.012, 1.018, "n", transform=ax.transAxes, fontsize=font(0.71), color=MUTED)
    # Stack co-located sites. The exact coordinates remain in the export.
    lanes = defaultdict(list)
    for g, m, x, _ in sites.values():
        lanes[(g, x)].append(m)
    used = Counter()
    for gene, motif, x, _ in sites.values():
        key = gene, x
        step = 0.78 / len(lanes[key])
        start = order[gene] - 0.39 + used[key] * step
        used[key] += 1
        ax.plot([x, x], [start, start + step], color=colors[classes[motif]], lw=2.6, solid_capstyle="butt")
    legend(fig, o, colors)
    constants = 0
    if columns:
        a = np.array([[matrix.get((g, k), np.nan) for k in columns] for g in genes])
        if o["row_z"]:
            a, constants = zscores(a)
        sm = scale(o, a, symmetric=True if o["row_z"] else None)
        heat = fig.add_axes([0.704, 0.194, 0.192, 0.598])
        heat.pcolormesh(
            np.arange(len(columns) + 1) - 0.5,
            np.arange(len(genes) + 1) - 0.5,
            a,
            cmap=sm.cmap,
            norm=sm.norm,
            edgecolors="white",
            linewidth=0.4,
        )
        tiles(heat, columns, genes)
        heat.tick_params(left=False, labelleft=False)
        colorbar(fig, o, sm, "Row z" if o["row_z"] else "Signal", [0.92, 0.265, 0.016, 0.46])

    def rows():
        entries = defaultdict(list)
        for g, m, x, raw in sites.values():
            entries[g].append([m, classes[m], x, raw])
        for i, g in enumerate(genes):
            state = "match" if counts[g] else "no_hit" if lengths[g] else "unscanned"
            for hit in entries[g] or [["", "", "", 0]]:
                yield [g, lengths[g], state, *hit, *(a[i] if columns else ())]

    fields = ["gene_id", "scanned_bp", "state", "motif", "category", "position_bp", "raw_matches"]
    return result(
        fig,
        fields + [("row_z:" if o["row_z"] else "value:") + k for k in columns],
        rows(),
        genes=len(genes),
        matches=matches,
        sites=len(sites),
        no_hits=zero,
        unscanned=unscanned,
        constant_rows=constants,
        expression_columns=len(columns),
    )


@register("locus_arrows", 420)
def locus_arrows(c, o):
    regions = names(c["region"], "region", 18)
    start, end = bp(c, "start"), bp(c, "end")
    ensure(np.all(start <= end), "start must be at most end.")
    ensure(set(c["strand"]) <= {"+", "-"}, "Expected strand + or -.")
    unique(zip(c["region"], c["gene_id"]), "region, gene_id")
    origins = {}
    if "origin" in c:
        for k, x in zip(c["region"], bp(c, "origin")):
            consistent(origins, k, x, "origin")
    else:
        for k in regions:
            origins[k] = min(start[(c["region"] == k).to_numpy()])
    colors = unique_colors(c["family"], o)
    groups = defaultdict(list)
    for r, g, x, y, s, fam in zip(c["region"], c["gene_id"], start, end, c["strand"], c["family"]):
        groups[r].append((x - origins[r], y - origins[r] + 1, g, s, fam))
    fig = sheet(
        o,
        "Gene neighbourhoods",
        f"{len(regions)} regions   /   {len(start)} genes   /   "
        "Shared physical scale   ·   arrows follow strand",
    )
    ax = panel(fig, [0.156, 0.17, 0.785, 0.61], grid="x")
    rows, centers, next_lane = [], [], 0
    for ri, r in enumerate(regions):
        lane_ends = []
        for a, b, gene, strand, fam in sorted(groups[r]):
            lane = next((i for i, last in enumerate(lane_ends) if last <= a), len(lane_ends))
            if lane == len(lane_ends):
                lane_ends.append(b)
            lane_ends[lane] = b
            rows.append((r, gene, a, b - 1, strand, fam, origins[r], next_lane + lane))
        centers.append(next_lane + (len(lane_ends) - 1) / 2)
        next_lane += len(lane_ends) + 0.36
    ensure(next_lane < 32, "Too many overlapping intervals. Select fewer regions or genes.")
    left, right = min(a[2] for a in rows), max(a[3] for a in rows) + 1
    span = right - left
    for r, center in zip(regions, centers):
        ax.hlines(center, min(v[0] for v in groups[r]), max(v[1] for v in groups[r]), color=NEUTRAL, lw=1)
    last_label = {}
    hidden = 0
    for region, gene, a, end_bp, strand, fam, _, lane in rows:
        b = end_bp + 1
        x, dx = (a, b - a) if strand == "+" else (b, a - b)
        ax.add_patch(
            FancyArrow(
                x,
                lane,
                dx,
                0,
                length_includes_head=True,
                head_length=min(abs(dx) * 0.52, span * 0.02),
                width=0.29,
                head_width=0.56,
                facecolor=colors[fam],
                edgecolor="white",
                lw=0.4,
                zorder=3,
            )
        )
        if o["show_labels"]:
            half = len(gene) * 0.5 * font(0.67) * 0.55 * span / (o["width"] * 72 * 0.74)
            mid = (a + b) * 0.5
            if mid - half > last_label.get(lane, -np.inf):
                ax.text(mid, lane - 0.33, gene, ha="center", va="bottom", fontsize=font(0.67), color=INK)
                last_label[lane] = mid + half
            else:
                hidden += 1
    ax.set(xlim=(left - span * 0.02, right + span * 0.02), ylim=(next_lane - 0.65, -0.86))
    ax.set_yticks(centers, regions, fontsize=font(0.85))
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    axis_labels(ax, o, "Offset from regional origin (bp)")
    legend(fig, o, colors)
    return result(
        fig,
        "region gene_id start_offset end_offset strand family origin lane",
        rows,
        genes=len(start),
        regions=len(regions),
        omitted_labels=hidden,
    )


@register("variant_lollipop", 320)
def variant_lollipop(c, o):
    unique(c["variant"], "variant")
    length = bp(c, "length_aa")
    ensure(len(set(length)) == 1, "Provide one common protein length.")
    pos, count = bp(c, "residue"), bp(c, "count")
    ensure(np.all(pos <= length), "Residue beyond protein length.")
    colors = unique_colors(c["consequence"], o)
    peak = max(count)
    size = float(length[0])
    fig = sheet(
        o,
        "Protein variant landscape",
        f"{int(size):,} residues   /   {len(pos)} variants   /   {len(set(pos))} distinct positions",
    )
    ax = panel(fig, [0.125, 0.176, 0.817, 0.592])
    ax.add_patch(Rectangle((0.5, -peak * 0.055), size, peak * 0.055, color=MISSING))
    offsets, seen = Counter(pos), Counter()
    rows, occupied = [], []
    for name, x, n, cat in sorted(zip(c["variant"], pos, count, c["consequence"]), key=lambda z: -z[2]):
        offset = (seen[x] - (offsets[x] - 1) / 2) * min(0.021, 0.105 / offsets[x]) * size
        seen[x] += 1
        mid = x + offset
        color = colors[cat]
        ax.plot([x, mid, mid], [0, n * 0.38, n], lw=1.25, color=color, zorder=2)
        ax.scatter(mid, n, s=66, c=[color], edgecolors="white", linewidths=0.8, zorder=3)
        show = o["show_labels"] and not any(
            abs(a - mid) < 0.14 * size and abs(b - n) < 0.13 * peak for a, b in occupied
        )
        if show:
            ax.annotate(
                label(name, 16),
                (mid, n),
                xytext=(0, 7),
                textcoords="offset points",
                ha="center",
                fontsize=font(0.76),
                color=INK,
            )
            occupied.append((mid, n))
        rows.append([name, x, n, cat, int(show)])
    ax.set(
        xlim=(min(0.5, min(ax.get_xlim())), max(size + 0.5, max(ax.get_xlim()))),
        ylim=(-0.06 * peak, 1.18 * peak),
    )
    ax.locator_params(axis="y", integer=True)
    axis_labels(ax, o, "Amino acid position", "Count")
    legend(fig, o, colors)
    return result(
        fig,
        "variant residue count consequence labelled",
        rows,
        variants=len(rows),
        positions=len(offsets),
        labels=len(occupied),
    )


@register("sequence_logo", 80)
def sequence_logo(c, o):
    pos = bp(c, "position", low=-(10**9))
    unique(pos, "position")
    dna = "ACGT"
    matrix = np.column_stack([nums(c, base, 0) for base in dna])
    total = matrix.sum(axis=1)
    ensure(np.all(total > 0), "Each position needs at least one positive count.")
    freq = matrix / total[:, None]
    bits = np.maximum(0, 2 + (freq * np.log2(np.where(freq > 0, freq, 1))).sum(axis=1))
    heights = freq * bits[:, None] if o["units"] == "bits" else freq
    colors = unique_colors(dna, o)
    fig = sheet(
        o,
        "Nucleotide composition",
        f"{len(pos)} positions   /   "
        + (
            "Information content   ·   uniform background   ·   no bias correction"
            if o["units"] == "bits"
            else "Observed frequencies at each position"
        ),
    )
    ax = panel(fig, [0.118, 0.176, 0.825, 0.605])
    paths = [
        TextPath((0, 0), b, size=1, prop=FontProperties(family="DejaVu Sans", weight="bold")) for b in dna
    ]
    rows = []
    for x, i in enumerate(np.argsort(pos)):
        y = 0.0
        for k in np.argsort(heights[i], kind="stable"):
            height = heights[i, k]
            if height > 1e-12:
                box = paths[k].get_extents()
                tr = (
                    Affine2D()
                    .translate(-box.x0, -box.y0)
                    .scale(0.92 / box.width, height / box.height)
                    .translate(x - 0.46, y)
                )
                ax.add_patch(
                    PathPatch(
                        paths[k], transform=tr + ax.transData, edgecolor="none", facecolor=colors[dna[k]]
                    )
                )
                y += height
        rows.append([pos[i], total[i], *freq[i], bits[i], *heights[i]])
    ax.set(xlim=(-0.59, len(pos) - 0.41), ylim=(0, 2 if o["units"] == "bits" else 1))
    step = max(1, int(np.ceil(len(pos) / 28)))
    ax.set_xticks(range(0, len(pos), step), sorted(pos)[::step])
    axis_labels(ax, o, "Position", "Bits" if o["units"] == "bits" else "Frequency")
    legend(fig, o, colors)
    return result(
        fig,
        "position total pA pC pG pT bits height_A height_C height_G height_T",
        rows,
        positions=len(pos),
        units=o["units"],
    )


@register("annotated_tree", 320)
def annotated_tree(c, o):
    children = defaultdict(list)
    parent = {}
    unique(c["child"], "child")
    for p, child in zip(c["parent"], c["child"]):
        ensure(p != child, "Self-referencing tree edge.")
        children[p].append(child)
        parent[child] = p
    roots = set(children).difference(parent)
    ensure(len(roots) == 1, "Tree must have exactly one root / 系统树须有一个根节点。")
    root = roots.pop()
    lengths = dict(zip(c["child"], nums(c, "length", 0))) if "length" in c else dict.fromkeys(parent, 1)
    annotations = dict(zip(c["child"], strings(c, "group")))
    signals = dict(zip(c["child"], nums(c, "signal", optional=True)))
    for node in set(parent).intersection(children):
        ensure(not annotations[node] and np.isnan(signals[node]), f"{node}: only tips can carry metadata.")
    # A unique parent and a single root still permit a disconnected cycle.
    x, y, tips = {root: 0.0}, {}, []

    def walk(node):
        if node not in children:
            y[node] = len(tips)
            tips.append(node)
            return
        for child in children[node]:
            x[child] = x[node] + lengths[child]
            walk(child)
        y[node] = (y[children[node][0]] + y[children[node][-1]]) / 2

    walk(root)
    ensure(len(x) == len(parent) + 1, "Tree has a disconnected cycle / 树中存在环。")
    circular = o["view"] == "circle"
    n = len(tips)
    ensure(2 <= n <= 120, "Select a subtree of 2–120 tips.")
    last = max(x.values())
    ensure(last > 0, "Tree contains only zero lengths. Unmap length to display topology.")
    groups = unique_colors([annotations[k] for k in tips if annotations[k]], o)
    values = [signals[k] for k in tips]
    sm = scale(o, values) if np.isfinite(values).any() else None
    fig = sheet(
        o,
        "Annotated phylogeny",
        f"{n} tips   /   {len(children)} internal nodes   /   "
        + ("Supplied branch lengths" if "length" in c else "Topology only   ·   unit edges"),
    )
    if circular:
        ax = fig.add_axes([0.075, 0.045, 0.76 if sm else 0.85, 0.76], aspect="equal")
        ax.set(xlim=(-1.36, 1.36), ylim=(-1.36, 1.36))
        ax.axis("off")

        def coords(r, h):
            a = pi / 2 - 2 * pi * h / n
            return r / last * np.cos(a), r / last * np.sin(a)
    else:
        ax = panel(fig, [0.078, 0.133, 0.716 if sm else 0.83, 0.652], None)
        ax.set(xlim=(-0.02 * last, 1.48 * last), ylim=(n - 0.5, -0.5))
        ax.spines[["left", "bottom"]].set_visible(False)
        ax.set_yticks([])
        if "length" in c:
            ticks = np.linspace(0, last, 5)
            ax.set_xticks(ticks, [f"{a:.3g}" for a in ticks])
            ax.spines["bottom"].set_bounds(0, last)
            ax.spines["bottom"].set_visible(True)
            axis_labels(ax, o, "Distance from root")
        else:
            ax.set_xticks([])

        def coords(r, h):
            return r, h

    for node, kids in children.items():
        yy = np.linspace(y[kids[0]], y[kids[-1]], 100 if circular else 2)
        ax.plot(*coords(np.full_like(yy, x[node]), yy), color=MUTED, lw=1.03)
        for k in kids:
            ax.plot(*coords(np.array([x[node], x[k]]), np.full(2, y[k], dtype=float)), color=MUTED, lw=1.03)
    for k in tips:
        color = groups.get(annotations[k], NEUTRAL)
        h = y[k]
        ax.plot(*coords(np.array([x[k], 1.055 * last]), np.full(2, h)), color=NEUTRAL, lw=0.65, ls=":")
        ax.scatter(
            *coords(1.055 * last, h),
            s=min(37, (235 / n) ** 2),
            color=color,
            edgecolors="white",
            linewidths=0.45,
            zorder=4,
        )
        if sm:
            fill = sm.to_rgba(signals[k]) if np.isfinite(signals[k]) else MISSING
            if circular:
                angles = np.linspace(h - 0.46, h + 0.46, 12)
                ax.fill(
                    *coords(last * np.repeat([1.12, 1.24], 12), np.r_[angles, angles[::-1]]),
                    color=fill,
                    linewidth=0,
                )
            else:
                ax.add_patch(
                    Rectangle(
                        (last * 1.42, h - 0.46),
                        last * 0.09,
                        0.92,
                        facecolor=fill,
                        clip_on=False,
                        edgecolor="none",
                    )
                )
        if o["show_labels"]:
            angle = ((90 - 360 * h / n + 180) % 360) - 180 if circular else 0
            flip = abs(angle) > 90
            r = 1.29 if sm and circular else 1.12 if circular else 1.098
            ax.text(
                *coords(r * last, h),
                label(k, 23),
                ha="right" if flip else "left",
                va="center",
                color=INK,
                rotation=angle + (180 if flip else 0),
                rotation_mode="anchor",
                fontsize=min(font(0.85), max(4, (94 if circular else 39) * o["height"] / n)),
            )
    legend(fig, o, groups)
    if sm:
        colorbar(fig, o, sm, o["_mapping"]["signal"])
    rows = [
        [
            parent[k],
            k,
            lengths[k] if "length" in c else "",
            x[k],
            y[k],
            int(k not in children),
            annotations[k],
            signals[k],
        ]
        for k in x
        if k != root
    ]
    return result(
        fig,
        "parent child length distance order is_tip group signal",
        rows,
        tips=n,
        root=root,
        branch_lengths="length" in c,
        groups=len(groups),
        unannotated_tips=sum(1 for k in tips if not annotations[k] and np.isnan(signals[k])),
    )
