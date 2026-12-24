"""Long-format matrix displays, explicit enrichment inputs and signed effect comparisons."""

from __future__ import annotations

from itertools import combinations

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator

from .plant_common import (
    MISSING,
    NEUTRAL,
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
from .studio_common import INK, MUTED, axis_labels, label, register, unique_colors
from .style import contrast_ink, get_palette


def _matrix_axes(c):
    unique(zip(c["row"], c["column"]), "row, column")
    return names(c["row"], "rows", 60), names(c["column"], "columns", 42)


@register("matrix_bubble", 2520)
def matrix_bubble(c, o):
    ys, xs = _matrix_axes(c)
    size = nums(c, "size", 0, optional=True)
    color = nums(c, "color", optional=True)
    probs = nums(c, "padj", 0, 1, optional=True)
    threshold = o["cutoff_pct"] / 100
    valid = np.isfinite(size) & np.isfinite(color)
    marked = (probs <= threshold) & valid
    sm = scale(o, color[valid])
    fig = sheet(
        o,
        "Bivariate matrix",
        f"Area = {label(o['_mapping']['size'])}   /   + = zero   /   grey = missing"
        + (f"   /   outline = adjusted P ≤ {threshold:g}" if "padj" in c else ""),
    )
    ax = fig.add_axes([0.199, 0.185, 0.606, 0.615])
    tiles(ax, xs, ys)
    x = np.array([xs.index(v) for v in c["column"]])
    y = np.array([ys.index(v) for v in c["row"]])
    mask = np.ones((len(ys), len(xs)), bool)
    mask[y[valid], x[valid]] = False
    for i, j in zip(*np.where(mask)):
        ax.add_patch(
            Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=MISSING, edgecolor="white", linewidth=0.65)
        )
    ax.grid(color="#DFE8EE", lw=0.5)
    ax.set_axisbelow(True)
    largest = min(37, 0.78 * min(o["width"] * 0.606 * 72 / len(xs), o["height"] * 0.615 * 72 / len(ys)))
    maximum = float(size[valid].max()) or 1.0
    area = (size / maximum) * largest**2
    nz = valid & (size > 0)
    colors = sm.to_rgba(color)
    ax.scatter(
        x[nz],
        y[nz],
        s=area[nz],
        facecolors=colors[nz],
        linewidths=np.where(marked[nz], 1.2, 0.4),
        edgecolors=np.where(marked[nz], INK, "white"),
        zorder=3,
    )
    zero = valid & (size == 0)
    if zero.any():
        symbol = max(16, largest**2 * 0.19)
        ax.scatter(x[zero], y[zero], s=symbol, color=INK, marker="+", lw=2.3)
        ax.scatter(x[zero], y[zero], s=symbol, c=colors[zero], marker="+", lw=1.45)
        idx = zero & marked
        ax.scatter(x[idx], y[idx], s=max(36, largest**2 * 0.28), facecolors="none", edgecolors=INK, lw=0.9)
    colorbar(fig, o, sm, o["_mapping"]["color"], [0.862, 0.243, 0.019, 0.515])
    if nz.any():
        handles = [
            Line2D(
                [],
                [],
                marker="o",
                linestyle="none",
                color=NEUTRAL,
                markersize=largest * np.sqrt(fraction),
                label=f"{maximum * fraction:.3g}",
            )
            for fraction in (0.1, 0.5, 1.0)
        ]
        span = max(1.4, largest / font(0.81) + 0.4)
        legend(fig, o, handles=handles, handle_length=span, handle_height=span)
    lookup = {(i, j): k for k, (i, j) in enumerate(zip(y, x))}
    rows = []
    for i, row in enumerate(ys):
        for j, col in enumerate(xs):
            k = lookup.get((i, j))
            if k is None:
                rows.append([row, col, "", "", "", "", "absent"])
                continue
            status = "incomplete" if not valid[k] else "zero" if zero[k] else "observed"
            outline = int(marked[k]) if valid[k] and np.isfinite(probs[k]) else ""
            rows.append([row, col, size[k], color[k], probs[k], outline, status])
    return result(
        fig,
        "row column size color padj outlined status",
        rows,
        cells=int(valid.sum()),
        missing=int(mask.sum()),
        zeros=int(zero.sum()),
        outlined=int(marked.sum()),
    )


def _group_strip(c, field, key):
    by_id = {}
    if field in c:
        for item, group in zip(c[key], c[field]):
            ensure(group, f"{field}: supply a group for every mapped item.")
            consistent(by_id, item, group, field)
    return by_id


@register("annotated_matrix", 2520)
def annotated_matrix(c, o):
    ys, xs = _matrix_axes(c)
    rg, cg = _group_strip(c, "row_group", "row"), _group_strip(c, "col_group", "column")
    ensure(rg or cg, "Map row_group or col_group / 至少映射一侧注释。")
    if o["group_blocks"]:
        for group, labels in ((rg, ys), (cg, xs)):
            if group:
                order = list(dict.fromkeys(group.values()))
                labels.sort(key=lambda k: order.index(group[k]))
    colors = unique_colors([*rg.values(), *cg.values()], o)
    data = np.full((len(ys), len(xs)), np.nan)
    for a, b, v in zip(c["row"], c["column"], nums(c, "value", optional=True)):
        data[ys.index(a), xs.index(b)] = v
    observed = np.isfinite(data).sum(axis=1)
    means = np.divide(np.nansum(data, axis=1), observed, out=np.full(len(ys), np.nan), where=observed > 0)
    shown, const = zscores(data) if o["row_z"] else (data, 0)
    sm = scale(o, shown, symmetric=True if o["row_z"] else None)
    fig = sheet(
        o,
        "Annotated block matrix",
        ("Row z-scores   /   " if o["row_z"] else "Original values   /   ")
        + f"{len(ys)} rows × {len(xs)} columns   /   {int(np.isnan(data).sum())} missing   /   means on original scale",
    )
    ax = fig.add_axes([0.204, 0.193, 0.452, 0.568])
    tiles(ax, xs, ys)
    ax.pcolormesh(
        np.arange(len(xs) + 1) - 0.5,
        np.arange(len(ys) + 1) - 0.5,
        shown,
        cmap=sm.cmap,
        norm=sm.norm,
        linewidth=0.45,
        edgecolors="white",
    )
    if rg:
        ax.tick_params(axis="y", pad=o["width"] * 72 * 0.452 * 0.055 + 4)
        for i, k in enumerate(ys):
            ax.add_patch(
                Rectangle(
                    (-0.5 - len(xs) * 0.055, i - 0.5),
                    len(xs) * 0.04,
                    1,
                    fc=colors[rg[k]],
                    ec="none",
                    clip_on=False,
                )
            )
            if i and rg[k] != rg[ys[i - 1]]:
                ax.axhline(i - 0.5, color="white", lw=2.1)
    if cg:
        for j, k in enumerate(xs):
            ax.add_patch(
                Rectangle(
                    (j - 0.5, -0.5 - len(ys) * 0.045),
                    1,
                    len(ys) * 0.032,
                    fc=colors[cg[k]],
                    ec="none",
                    clip_on=False,
                )
            )
            if j and cg[k] != cg[xs[j - 1]]:
                ax.axvline(j - 0.5, color="white", lw=2.1)
    side = panel(fig, [0.682, 0.193, 0.13, 0.568], None)
    side.set_ylim(ax.get_ylim())
    side.barh(range(len(ys)), np.nan_to_num(means), height=0.71, color=NEUTRAL)
    side.axvline(0, lw=0.75, color=MUTED)
    side.set_yticks([])
    side.set_title("Mean", fontsize=font(0.85))
    side.xaxis.set_major_locator(MaxNLocator(2))
    side.tick_params(labelsize=font(0.7))
    side.spines["left"].set_visible(False)
    colorbar(fig, o, sm, "Row z" if o["row_z"] else o["_mapping"]["value"], [0.864, 0.228, 0.019, 0.47])
    legend(fig, o, colors)
    rows = [
        [y, x, rg.get(y, ""), cg.get(x, ""), data[i, j], shown[i, j], means[i]]
        for i, y in enumerate(ys)
        for j, x in enumerate(xs)
    ]
    return result(
        fig,
        "row column row_group col_group value plotted row_mean",
        rows,
        row_count=len(ys),
        columns=len(xs),
        missing=int(np.isnan(data).sum()),
        constant_rows=const,
    )


def _network_xy(n, weights):
    """Reproducible force layout. Initial positions and iteration count are fixed."""
    angle = np.arange(n) * 2 * np.pi / n
    xy = np.column_stack((np.cos(angle), np.sin(angle)))
    if n < 3:
        return xy
    for step in range(160):
        delta = xy[:, None, :] - xy[None, :, :]
        d2 = (delta**2).sum(axis=2) + 0.0001
        force = (delta * (0.22 / d2 - weights * 1.8)[:, :, None]).sum(axis=1) - xy * 0.45
        xy += np.clip(force, -1, 1) * (0.055 * (1 - step / 165))
    xy -= (xy.max(axis=0) + xy.min(axis=0)) / 2
    return xy / np.maximum(np.abs(xy).max(axis=0), 0.1)


@register("enrichment_map", 60000)
def enrichment_map(c, o):
    terms = names(c["term"], "term", 30, minimum=2)
    members = {k: set() for k in terms}
    counts, ps, desc = {}, {}, {}
    for term, gene, n, p, name in zip(
        c["term"],
        c["gene_id"],
        nums(c, "count", 1, integer=True),
        nums(c, "padj", 0, 1, optional=True),
        strings(c, "description"),
    ):
        members[term].add(gene)
        consistent(counts, term, int(n), "count")
        if np.isfinite(p):
            consistent(ps, term, float(p), "padj")
        if name:
            consistent(desc, term, name, "description")
    for k in terms:
        ensure(
            len(members[k]) == counts[k],
            f"{k}: expected {counts[k]} unique genes, found {len(members[k])}. "
            "请提供完整成员，不能使用截断的基因摘要 / Supply complete gene sets.",
        )
    n, pct = len(terms), o["jaccard_pct"]
    weights = np.zeros((n, n))
    rows, edges = [], []
    for i, j in combinations(range(n), 2):
        a, b = terms[i], terms[j]
        shared = len(members[a].intersection(members[b]))
        union = counts[a] + counts[b] - shared
        overlap = shared / union
        keep = 100 * shared >= pct * union
        if keep:
            weights[i, j] = weights[j, i] = overlap
            edges.append((i, j, overlap))
        rows.append(
            [
                "pair",
                a,
                b,
                counts[a],
                counts[b],
                shared,
                union,
                overlap,
                int(keep),
                ps.get(a, ""),
                ps.get(b, ""),
                desc.get(a, ""),
            ]
        )
    xy = _network_xy(n, weights)
    degree = (weights > 0).sum(axis=1)
    orphans = int((degree == 0).sum())
    fig = sheet(
        o,
        "Gene-set overlap",
        f"{n} terms   /   {len(edges)} edges   /   {orphans} isolates   /   "
        f"Jaccard ≥ {pct / 100:g}   ·   area = unique genes",
    )
    ax = fig.add_axes([0.036, 0.083, 0.547 if o["show_labels"] else 0.872, 0.688])
    ax.set(xlim=(-1.26, 1.26), ylim=(-1.26, 1.26))
    ax.axis("off")
    for i, j, w in edges:
        ax.plot(*xy[[i, j]].T, lw=0.6 + 4 * w, alpha=0.72, color=NEUTRAL, zorder=1)
    transformed = bool(ps) and min(ps.values()) > 0
    mapped = {k: -np.log10(p) if transformed else p for k, p in ps.items()}
    sm = scale(o, list(mapped.values()), symmetric=False) if ps else None
    key = fig.add_axes([0.598, 0.064, 0.308, 0.725]) if o["show_labels"] else None
    if key is not None:
        key.axis("off")
        key.set(xlim=(0, 1), ylim=(n - 0.5, -0.5))
    # Use a single proportional area scale, also for tightly connected clusters.
    # Measure separation in physical points, independently of preview resolution.
    pt = ax.transData.transform(xy) * 72 / fig.dpi
    ratios = np.sqrt(np.asarray([counts[k] for k in terms]) / max(counts.values()))
    cap = min(
        np.linalg.norm(pt[i] - pt[j]) * 1.8 / (ratios[i] + ratios[j]) for i, j in combinations(range(n), 2)
    )
    max_area = min(1120.0, 10400 / n, cap**2)
    for i, term in enumerate(terms):
        color = sm.to_rgba(mapped[term]) if term in ps else MISSING if sm else get_palette(o, 1)[0]
        area = max_area * counts[term] / max(counts.values())
        ax.scatter(*xy[i], s=area, c=[color], edgecolors=INK, lw=0.7, zorder=3)
        if key is not None:
            fs = max(5.0, min(font(0.8), o["height"] * 44 / n))
            ax.annotate(
                str(i + 1),
                xy[i],
                xytext=(0, 0 if area > 200 else 5 + area**0.5 / 2),
                ha="center",
                va="center",
                color=contrast_ink(color) if area > 200 else INK,
                weight="bold",
                fontsize=font(0.7),
                textcoords="offset points",
            )
            key.text(0.01, i, str(i + 1), color=MUTED, va="center", fontsize=fs)
            key.text(
                0.14, i, label(desc.get(term, term), 23 if sm else 27), color=INK, va="center", fontsize=fs
            )
        rows.append(
            ["term", term, "", counts[term], "", "", "", "", 1, ps.get(term, ""), "", desc.get(term, "")]
        )
    if sm:
        colorbar(
            fig, o, sm, "−log₁₀(adjusted P)" if transformed else "Adjusted P", [0.912, 0.175, 0.016, 0.548]
        )
    return result(
        fig,
        "kind term other count other_count intersection union jaccard shown padj other_padj description",
        rows,
        terms=n,
        edges=len(edges),
        isolates=orphans,
        deduplicated=len(c["gene_id"]) - sum(counts.values()),
    )


RANK_TOLERANCE = 1e-12


def rank_walk(weights, hits, *, first_peak):
    """Share the observed score and rank with RNA GSEA, including rounding-level ties."""
    n, count = len(hits), int(hits.sum())
    ensure(0 < count < n, "The ranked list requires both hits and non-hits.")
    total = weights[hits].sum()
    ensure(total > 0, "All hit weights are zero. Select uniform weighting.")
    steps = np.where(hits, weights / total, -1 / (n - count))
    running = np.cumsum(steps)
    running[-1] = 0.0
    absolute = np.abs(running)
    # Existing figure recipes take the exact maximum of the computed doubles.
    peak = int(np.argmax(absolute >= absolute.max() - RANK_TOLERANCE) if first_peak else np.argmax(absolute))
    opposed = bool(abs(running.max() + running.min()) <= RANK_TOLERANCE)
    return steps, running, peak, opposed


@register("rank_enrichment", 50000)
def rank_enrichment(c, o):
    unique(c["gene_id"], "gene_id")
    metric = nums(c, "metric")
    order = np.argsort(-metric, kind="stable")
    values = metric[order]
    hits = nums(c, "hit", 0, 1, integer=True)[order].astype(bool)
    n, count = len(order), int(hits.sum())
    weights = np.abs(values) if o["weight"] == "abs" else np.ones(n)
    first_peak = o["peak_rule"] == "first"
    steps, running, peak, opposed = rank_walk(weights, hits, first_peak=first_peak)
    es = float(running[peak])
    rank = np.arange(1, n + 1)
    a, b = get_palette(o, 2)
    fig = sheet(
        o,
        "Ranked gene-set profile",
        f"{count:,} of {n:,} hits   /   ES = {es:.4g} at rank {peak + 1:,}   /   "
        + ("Absolute metric weights" if o["weight"] == "abs" else "Uniform weights")
        + ("   /   First of tied +/- peaks" if first_peak and opposed else ""),
    )
    curve = panel(fig, [0.144, 0.473, 0.795, 0.318])
    curve.axhline(0, color=NEUTRAL, lw=0.8)
    curve.plot(np.arange(n + 1), np.r_[0, running], lw=1.65, color=a)
    curve.plot([peak + 1] * 2, [0, es], color=MUTED, lw=0.9, ls="--")
    curve.scatter(peak + 1, es, s=34, color=a, edgecolor="white", zorder=3)
    curve.set_ylabel(o["ylabel"] or "Running ES", weight="normal")
    curve.tick_params(bottom=False, labelbottom=False)
    curve.set_xlim(0, n + 1)
    curve.spines["bottom"].set_visible(False)
    rug = fig.add_axes([0.144, 0.389, 0.795, 0.066])
    rug.vlines(rank[hits], 0, 1, lw=0.8, color=INK)
    rug.set(xlim=curve.get_xlim(), ylim=(0, 1))
    rug.axis("off")
    bottom = panel(fig, [0.144, 0.158, 0.795, 0.185], None)
    bottom.fill_between(rank, 0, values, where=values >= 0, color=a, alpha=0.74, interpolate=True)
    bottom.fill_between(rank, 0, values, where=values <= 0, color=b, alpha=0.74, interpolate=True)
    bottom.axhline(0, color=MUTED, lw=0.66)
    bottom.set_xlim(curve.get_xlim())
    bottom.set_xlabel(o["xlabel"] or "Rank in ordered list", weight="normal")
    bottom.set_ylabel(label(o["_mapping"]["metric"], 18), weight="normal")
    bottom.xaxis.set_major_locator(MaxNLocator(nbins=8, integer=True))
    bottom.yaxis.set_major_locator(MaxNLocator(3))
    genes = c["gene_id"].to_numpy()
    rows = zip(rank, genes[order], values, hits.astype(int), steps, running, (rank == peak + 1).astype(int))
    return result(
        fig,
        "rank gene_id metric hit increment running_es peak",
        rows,
        genes=n,
        hits=count,
        ES=es,
        peak_rank=peak + 1,
        tied_scores=n - len(set(values)),
    )


@register("effect_concordance", 48000)
def effect_concordance(c, o):
    unique(c["gene_id"], "gene_id")
    a, b = nums(c, "effect_a"), nums(c, "effect_b")
    ensure(("padj_a" in c) == ("padj_b" in c), "Map both adjusted P columns or neither.")
    threshold, cutoff = o["effect_cut"], o["cutoff_pct"] / 100
    pa, pb = nums(c, "padj_a", 0, 1), nums(c, "padj_b", 0, 1)
    qualified = (np.abs(a) >= threshold) & (np.abs(b) >= threshold) & (a != 0) & (b != 0)
    if "padj_a" in c:
        qualified &= (pa <= cutoff) & (pb <= cutoff)
    classes = {"Up / up": (1, 1), "Down / down": (-1, -1), "Up / down": (1, -1), "Down / up": (-1, 1)}
    colors = dict(zip(classes, get_palette(o, 4)))
    colors["Other"] = "#B8C5CD"
    groups = np.full(len(a), "Other", dtype=object)
    for key, (x, y) in classes.items():
        groups[qualified & (a * x > 0) & (b * y > 0)] = key
    fig = sheet(
        o,
        "Effect concordance",
        f"{len(a):,} features   /   |effect| ≥ {threshold:g} in both contrasts"
        + (f"   /   both adjusted P ≤ {cutoff:g}" if "padj_a" in c else "   /   no probability filter"),
    )
    ax = panel(fig, [0.113, 0.16, 0.819, 0.624], None)
    limit = max(abs(a).max(), abs(b).max(), threshold) or 1.0
    limit *= 1.22
    ax.set(xlim=(-limit, limit), ylim=(-limit, limit))
    ax.axhspan(-threshold, threshold, color="#F2F6F8")
    ax.axvspan(-threshold, threshold, color="#F2F6F8")
    for x in {-threshold, 0, threshold}:
        ax.axhline(x, color=NEUTRAL, ls=":" if x else "-", lw=0.74)
        ax.axvline(x, color=NEUTRAL, ls=":" if x else "-", lw=0.74)
    counts = {}
    for k in reversed(colors):
        sel = groups == k
        counts[k] = int(sel.sum())
        ax.scatter(a[sel], b[sel], s=17 if len(a) < 1000 else 6.5, color=colors[k], linewidths=0, alpha=0.74)
        if k in classes:
            x, y = classes[k]
            ax.text(
                0.932 * limit * x,
                0.91 * limit * y,
                f"{counts[k]:,}",
                ha="right" if x > 0 else "left",
                va="center",
                color=INK,
                fontsize=font(0.88),
                weight="bold",
                bbox={"boxstyle": "round,pad=.27", "fc": "white", "ec": colors[k], "lw": 1.1},
            )
    axis_labels(ax, o, o["_mapping"]["effect_a"], o["_mapping"]["effect_b"])
    legend(fig, o, colors)
    return result(
        fig,
        "gene_id effect_a effect_b padj_a padj_b class",
        zip(c["gene_id"], a, b, pa, pb, groups),
        counts=counts,
        joint_effect_threshold=threshold,
        adjusted_filter="padj_a" in c,
    )
