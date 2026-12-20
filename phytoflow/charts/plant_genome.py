"""Physical windows, Nx, occupancy, haplotypes and externally computed population results."""

from __future__ import annotations

from collections import Counter, defaultdict

import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon, Rectangle
from matplotlib.ticker import MaxNLocator, PercentFormatter

from .plant_common import (
    MISSING,
    NEUTRAL,
    bp,
    colorbar,
    consistent,
    ensure,
    font,
    legend,
    log_ticks,
    names,
    nums,
    panel,
    result,
    scale,
    sheet,
    strings,
    tiles,
    unique,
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
from .style import contrast_ink, get_palette


@register("genome_windows", 18000)
def genome_windows(c, o):
    chroms = names(c["chrom"], "chrom", 24)
    start, end = bp(c, "start"), bp(c, "end")
    ensure(np.all(start <= end), "start must be at most end.")
    values = nums(c, "signal", optional=True)
    sm = scale(o, values)
    lengths = {}
    if "length" in c:
        for k, length, y in zip(c["chrom"], bp(c, "length"), end):
            consistent(lengths, k, length, "length")
            ensure(y <= length, f"{k}: interval outside chromosome.")
    else:
        for k, y in zip(c["chrom"], end):
            lengths[k] = max(lengths.get(k, 0), y)
    groups = defaultdict(list)
    for ch, x, y, z in zip(c["chrom"], start, end, values):
        groups[ch].append((x, y, z))
    for ch in chroms:
        groups[ch].sort()
        ensure(
            all(a[1] < b[0] for a, b in zip(groups[ch], groups[ch][1:])),
            f"{ch}: overlapping closed intervals / 窗口重叠。",
        )
    finite = values[np.isfinite(values)]
    lo, hi = min(0.0, finite.min()), max(0.0, finite.max())
    span = hi - lo or 1.0
    n = len(chroms)
    maxlen = float(max(lengths.values()))
    unit, title = (1e6, "Mb") if maxlen >= 1e6 else (1e3, "kb") if maxlen >= 1e3 else (1.0, "bp")
    bars = o["view"] == "bars"
    fig = sheet(
        o,
        "Genomic windows",
        f"{len(values):,} intervals   /   {n} chromosomes   /   "
        + ("Supplied lengths" if "length" in c else "Ends at last window")
        + "   ·   grey = missing",
    )
    ax = panel(fig, [0.121, 0.151, 0.708, 0.645], grid="x")
    rects, fills, rows = [], [], []
    for i, ch in enumerate(chroms):
        y = n - i - 1
        baseline = y - 0.36 - 0.72 * lo / span if bars else y
        ax.add_patch(
            Rectangle((0, y - 0.36), lengths[ch] / unit, 0.72, facecolor="#FAFBFC", edgecolor=MISSING, lw=0.5)
        )
        if bars:
            ax.hlines(baseline, 0, lengths[ch] / unit, color=NEUTRAL, lw=0.65)
        for a, b, z in groups[ch]:
            left, right = (a - 1) / unit, b / unit
            measured = np.isfinite(z)
            low, high = (baseline, baseline + 0.72 * z / span) if bars and measured else (y - 0.36, y + 0.36)
            rects.append([(left, low), (left, high), (right, high), (right, low)])
            fills.append(sm.to_rgba(z) if measured else MISSING)
            if bars and z == 0:
                ax.hlines(baseline, left, right, color=sm.to_rgba(0), lw=1.6, zorder=4)
            rows.append((ch, a, b, lengths[ch] if "length" in c else "", z, int(measured)))
    ax.add_collection(PolyCollection(rects, facecolors=fills, edgecolors="none", zorder=3))
    ax.set(xlim=(0, maxlen / unit), ylim=(-0.5, n - 0.5))
    ax.set_yticks(range(n), chroms[::-1], fontsize=font(0.8))
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    axis_labels(ax, o, f"Physical position ({title})")
    colorbar(fig, o, sm, o["_mapping"]["signal"])
    return result(
        fig,
        "chrom start end length signal observed",
        rows,
        chromosomes=n,
        windows=len(rows),
        missing=int(np.isnan(values).sum()),
        full_lengths="length" in c,
    )


@register("assembly_nx", 160000)
def assembly_nx(c, o):
    groups = names(c["assembly"], "assembly", 10)
    unique(zip(c["assembly"], c["contig"]), "assembly, contig")
    by = defaultdict(list)
    for asm, contig, size in zip(c["assembly"], c["contig"], bp(c, "length_bp")):
        by[asm].append((contig, int(size)))
    colors = unique_colors(groups, o)
    target = int(o["nx"])
    fig = sheet(
        o, "Assembly continuity", f"N{target} marks the first contig crossing {target}% of the assembled span"
    )
    ax = panel(fig, [0.137, 0.16, 0.803, 0.639])
    ax.axvline(target, color=NEUTRAL, lw=1.2, ls="--")
    fields = "assembly rank contig length_bp cumulative_bp total_bp fraction nx_crossing n50_crossing"
    rows, keys, summary = [], [], {}
    for asm in groups:
        ordered = sorted(by[asm], key=lambda pair: -pair[1])
        total = sum(pair[1] for pair in ordered)
        y = [v for _, v in ordered]
        done, x = 0, [0.0]
        metrics = {}
        for k, (contig, size) in enumerate(ordered, 1):
            previous = done
            done += size
            for pct in {50, target}:
                if previous * 100 < total * pct <= done * 100:
                    metrics[f"N{pct}"], metrics[f"L{pct}"] = size, k
            x.append(100 * done / total)
            rows.append(
                (
                    asm,
                    k,
                    contig,
                    size,
                    done,
                    total,
                    done / total,
                    int(metrics.get(f"L{target}") == k),
                    int(metrics.get("L50") == k),
                )
            )
        summary[asm] = metrics
        value = metrics[f"N{target}"]
        ax.step(x, [y[0], *y], where="pre", color=colors[asm], lw=1.8)
        ax.scatter(target, value, s=46, color=colors[asm], edgecolors="white", lw=0.85, zorder=5)
        keys.append(
            Line2D(
                [],
                [],
                color=colors[asm],
                marker="o",
                label=f"{label(asm, 22)}   N{target} {value:,} bp   L{target} {metrics[f'L{target}']:,}",
            )
        )
    if o["log_y"]:
        ax.set_yscale("log")
        log_ticks(ax.yaxis)
    else:
        ax.set_ylim(bottom=0)
        ax.ticklabel_format(axis="y", style="plain", useOffset=False)
    ax.set_xlim(0, 100)
    ax.xaxis.set_major_formatter(PercentFormatter(100))
    axis_labels(ax, o, "Cumulative assembly span", "Contig length (bp)")
    legend(fig, o, handles=keys, n=2)
    return result(fig, fields, rows, assemblies=len(groups), contigs=len(rows), continuity=summary)


@register("pan_core_curve", 1000)
def pan_core_curve(c, o):
    sizes = bp(c, "genomes")
    ensure(len(set(sizes)) == 1, "Supply one total genome count N.")
    n = int(sizes[0])
    k = bp(c, "occupancy")
    freq = bp(c, "families", low=0)
    ensure(
        2 <= n <= 1000 and sorted(k) == list(range(1, n + 1)),
        "One row per occupancy 1…N required, including zero counts. 2 ≤ N ≤ 1000.",
    )
    freq = freq[np.argsort(k)].astype(float)
    ensure(freq.sum() > 0 and freq.sum() < 2**53, "Use a positive family total below 2^53.")
    # P(all k successes in a sample of m) via a recurrence, avoiding
    # factorial overflow. Exchange occupied and unoccupied for P(absent).
    present = np.arange(1, n + 1, dtype=float)
    missing = n - present
    all_in, none_in = np.ones(n), np.ones(n)
    rows = []
    for i in range(n):
        all_in *= np.maximum(present - i, 0) / (n - i)
        none_in *= np.maximum(missing - i, 0) / (n - i)
        pan = float(np.sum(freq * (1.0 - none_in)))
        core = float(np.sum(freq * all_in))
        if i == 0:
            pan = core
        rows.append((i + 1, pan, core, max(0.0, pan - core)))
    x, y, z, _ = np.array(rows).T
    a, b = get_palette(o, 2)
    fig = sheet(
        o,
        "Pan and core accumulation",
        f"{n} genomes   /   {int(freq.sum()):,} families   /   "
        "Exact expectation under uniform sampling without replacement",
    )
    ax = panel(fig, [0.126, 0.159, 0.812, 0.622])
    if o["show_gap"]:
        ax.fill_between(x, z, y, color=a, alpha=0.1)
    close_ends = abs(y[-1] - z[-1]) < y[-1] * 0.065
    for v, color, direction in ((y, a, 1), (z, b, -1)):
        ax.plot(x, v, lw=2.1, marker="o" if n <= 45 else None, color=color, ms=4.7, mec="white", mew=0.5)
        ax.annotate(
            f"{v[-1]:,.0f}",
            (n + 0.018 * (n - 1), v[-1]),
            xytext=(0, direction * font(0.6) if close_ends else 0),
            textcoords="offset points",
            va="center",
            color=color,
            fontsize=font(0.86),
        )
    ax.set_xticks(np.unique(np.linspace(1, n, min(9, n)).round().astype(int)))
    ax.set_xlim(1 - 0.025 * (n - 1), n + 0.145 * (n - 1))
    ax.set_ylim(bottom=0)
    ax.margins(y=0.1)
    axis_labels(ax, o, "Genomes sampled", "Expected family count")
    legend(fig, o, {"Pan (at least one)": a, "Core (all)": b})
    return result(
        fig,
        "sampled expected_pan expected_core expected_accessory",
        rows,
        genomes=n,
        families=int(freq.sum()),
        core=int(freq[-1]),
    )


@register("haplotype_tile", 2400)
def haplotype_tile(c, o):
    haps = names(c["haplotype"], "haplotype", 50)
    markers = names(c["marker"], "marker", 60)
    unique(zip(c["haplotype"], c["marker"]), "haplotype, marker")
    calls, positions = {}, {}
    for h, m, p, a in zip(c["haplotype"], c["marker"], bp(c, "position"), c["allele"]):
        consistent(positions, m, p, "marker position")
        calls[h, m] = "" if a in ("", ".", "NA") else a
    markers.sort(key=positions.get)
    colors = unique_colors([v for v in calls.values() if v], o)
    ensure(colors, "No observed alleles.")
    fig = sheet(
        o,
        "Haplotype mosaic",
        f"{len(haps)} haplotypes   /   {len(markers)} markers in physical order   ·   equally spaced columns",
    )
    ax = fig.add_axes([0.166, 0.176, 0.773, 0.596])
    tiles(ax, markers, haps)
    rows, missing = [], 0
    for i, h in enumerate(haps):
        for j, m in enumerate(markers):
            key = h, m
            a = calls.get(key, "")
            col = colors[a] if a else MISSING
            if not a:
                missing += 1
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=col, ec="white", lw=0.85))
            if o["letters"] and len(markers) <= 32 and len(haps) <= 30:
                ax.text(
                    j,
                    i,
                    label(a or "·", 5),
                    ha="center",
                    va="center",
                    weight="bold",
                    color=contrast_ink(col),
                    fontsize=font(0.8),
                )
            rows.append([h, m, positions[m], a, "called" if a else "missing" if key in calls else "absent"])
    items = [Patch(facecolor=v, label=k) for k, v in colors.items()]
    if missing:
        items.append(Patch(facecolor=MISSING, label="Missing"))
    legend(fig, o, handles=items)
    return result(
        fig,
        "haplotype marker position allele status",
        rows,
        haplotypes=len(haps),
        markers=len(markers),
        missing=missing,
    )


@register("ld_triangle", 1800)
def ld_triangle(c, o):
    if "chrom" in c:
        names(c["chrom"], "chrom", 1)
    positions, pairs = {}, {}
    for a, b, x, y, v in zip(
        c["marker_a"], c["marker_b"], bp(c, "pos_a"), bp(c, "pos_b"), nums(c, "r2", 0, 1)
    ):
        ensure(a != b and x != y, "An LD pair must have two distinct markers at distinct positions.")
        consistent(positions, a, int(x), "marker position")
        consistent(positions, b, int(y), "marker position")
        key = frozenset((a, b))
        ensure(key not in pairs, f"Duplicate LD pair {a}, {b}.")
        pairs[key] = v
    unique(positions.values(), "physical position")
    ordered = sorted(positions, key=positions.get)
    n = len(ordered)
    ensure(n <= 60, "Select at most 60 markers.")
    sm = scale(o, [], bounds=(0, 1))
    fig = sheet(
        o,
        "Linkage disequilibrium",
        f"{n} markers   /   {len(pairs)} reported pairs   /   "
        "Physical positions above   ·   unreported pairs in grey",
    )
    ax = fig.add_axes([0.061, 0.054, 0.756, 0.714])
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")
    ax.set(xlim=(-0.04 * n, n - 1 + 0.04 * n), ylim=(-n / 2 - 0.04, 0.26 * n))
    rows = []
    for i, a in enumerate(ordered):
        for j in range(i + 1, n):
            b = ordered[j]
            v = pairs.get(frozenset((a, b)), np.nan)
            x, y = (i + j) * 0.5, (i - j) * 0.5
            rgba = sm.to_rgba(v) if np.isfinite(v) else MISSING
            ax.add_patch(
                Polygon(
                    [(x - 0.5, y), (x, y + 0.5), (x + 0.5, y), (x, y - 0.5)], fc=rgba, ec="white", lw=0.58
                )
            )
            if o["numbers"] and n <= 17 and np.isfinite(v):
                ax.text(
                    x,
                    y,
                    f"{v:.2f}",
                    ha="center",
                    va="center",
                    color=contrast_ink(rgba),
                    fontsize=min(font(0.7), max(4.4, 10 * o["width"] / n)),
                )
            rows.append([a, b, positions[a], positions[b], v])
    lo, hi = positions[ordered[0]], positions[ordered[-1]]
    ax.plot([0, n - 1], [n * 0.11] * 2, color=INK, lw=1)
    for i, marker in enumerate(ordered):
        x = (positions[marker] - lo) / (hi - lo) * (n - 1)
        ax.plot([i, x, x], [0, n * 0.11, n * 0.126], lw=0.8, color=NEUTRAL)
        if n <= 30:
            ax.text(
                i,
                0.01 * n,
                label(marker, 14),
                fontsize=font(0.68),
                rotation=52,
                ha="left",
                va="bottom",
                bbox={"fc": "white", "ec": "none", "pad": 0.4, "alpha": 0.93},
            )
    for pos, value, align in [(0, lo, "left"), (n - 1, hi, "right")]:
        ax.text(pos, 0.238 * n, f"{value:,} bp", ha=align, color=MUTED, fontsize=font(0.8))
    colorbar(fig, o, sm, "Pairwise r²")
    return result(
        fig,
        "marker_a marker_b pos_a pos_b r2",
        rows,
        markers=n,
        pairs=len(pairs),
        missing_pairs=len(rows) - len(pairs),
    )


@register("ancestry_q", 1800)
def ancestry_q(c, o):
    unique(c["sample"], "sample")
    columns = names(c["values"].columns, "ancestry", 12, minimum=2)
    q = np.column_stack([numeric(c["values"][col], col, 0, 1) for col in columns])
    sums = q.sum(axis=1)
    ensure(
        np.all(np.abs(sums - 1) <= 0.001 + 1e-14), "Q rows must sum to one (±0.001) / 祖源比例行和不为 1。"
    )
    q = q / sums[:, None]
    groups = strings(c, "group", "All")
    pops = names(groups, "populations", 24)
    pop_order = {k: i for i, k in enumerate(pops)}
    colors = unique_colors(columns, o)
    order = sorted(
        range(len(q)),
        key=lambda j: (
            pop_order[groups[j]],
            q[j].argmax() if o["sort_q"] else 0,
            -q[j].max() if o["sort_q"] else 0,
        ),
    )
    fig = sheet(
        o, "Population ancestry", f"{len(q)} samples   /   K = {len(columns)}   /   {len(pops)} groups"
    )
    ax = panel(
        fig, [0.114, 0.19 if len(q) <= 28 else 0.124, 0.83, 0.542 if len(q) <= 28 else 0.61], grid=None
    )
    x = np.arange(len(q))
    bottom = np.zeros(len(q))
    for idx, key in enumerate(columns):
        v = q[order, idx]
        ax.bar(x, v, width=1, align="center", bottom=bottom, color=colors[key], linewidth=0)
        bottom += v
    cursor = -0.5
    for pop, count in Counter(groups[i] for i in order).items():
        if cursor > 0:
            ax.axvline(cursor, color="white", lw=2.8)
        if "group" in c:
            ax.text(
                cursor + count / 2,
                1.025,
                label(pop, 24),
                va="bottom",
                ha="center",
                fontsize=font(0.8),
                color=INK,
                weight="bold",
            )
        cursor += count
    ax.set(xlim=(-0.5, len(x) - 0.5), ylim=(0, 1))
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    if len(q) <= 28:
        ax.set_xticks(x, [c["sample"].iloc[i] for i in order])
    else:
        ax.set_xticks([])
    axis_labels(ax, o, "", "Ancestry proportion")
    legend(fig, o, colors)
    rows = [[i + 1, c["sample"].iloc[j], groups[j], sums[j], *q[j]] for i, j in enumerate(order)]
    return result(
        fig,
        ["order", "sample", "group", "input_sum", *["Q:" + k for k in columns]],
        rows,
        samples=len(q),
        populations=len(pops),
        components=len(columns),
        max_sum_error=float(np.max(np.abs(sums - 1))),
    )


@register("regional_assoc", 15000)
def regional_assoc(c, o):
    chrom = names(c["chrom"], "chrom", 1)[0]
    unique(c["marker"], "marker")
    lead = nums(c, "lead", 0, 1, integer=True)
    ensure(lead.sum() == 1, "Mark exactly one reference variant with lead=1.")
    index = int(np.argmax(lead))
    r2 = nums(c, "r2", 0, 1, optional=True)
    ensure(r2[index] == 1, "Reference LD with itself must equal 1.")
    pos = bp(c, "position")
    p = nums(c, "pval", 0, 1)
    ensure(np.all(p > 0), "Raw P must be positive; zero cannot be displayed as a finite value.")
    metric = -np.log10(p)
    recomb = nums(c, "recombination", 0, optional=True)
    has_rate = np.isfinite(recomb).any()
    ref = c["marker"].iloc[index]
    order = np.argsort(pos, kind="stable")
    sm = scale(o, [], bounds=(0, 1))
    fig = sheet(
        o,
        "Regional association",
        f"{chrom}   /   {len(p):,} markers   /   LD relative to {label(ref, 28)}   ·   grey = unreported",
    )
    ax = panel(fig, [0.116, 0.384 if has_rate else 0.162, 0.69, 0.398 if has_rate else 0.62])
    xs = pos / 1e6
    colors = np.array([sm.to_rgba(v) if np.isfinite(v) else (0.77, 0.81, 0.85, 1) for v in r2])
    idx = np.argsort(np.nan_to_num(r2, nan=-1), kind="stable")
    ax.axvline(xs[index], color=NEUTRAL, ls="--", lw=0.8)
    ax.scatter(
        xs[idx], metric[idx], s=28 if len(p) < 1000 else 11, c=colors[idx], lw=0.35, edgecolors="#728591"
    )
    ax.scatter(xs[index], metric[index], marker="D", s=67, color=sm.to_rgba(1.0), ec=INK, lw=1.1, zorder=4)
    if o["show_labels"]:
        ax.annotate(
            label(ref, 24),
            (xs[index], metric[index]),
            xytext=(0, 9),
            textcoords="offset points",
            ha="center",
            fontsize=font(0.81),
            weight="bold",
        )
    ax.set_ylim(0, max(float(metric.max()) * 1.19, 1))
    ax.ticklabel_format(style="plain", useOffset=False, axis="x")
    axis_labels(ax, o, f"{chrom} (Mb)" if not has_rate else "", "−log₁₀(P)")
    if has_rate:
        ax.tick_params(labelbottom=False)
        low = panel(fig, [0.116, 0.164, 0.69, 0.149], None)
        low.plot(
            xs[order], recomb[order], color=get_palette(o, 1)[0], marker="." if len(p) < 80 else None, lw=1.1
        )
        low.set_xlim(ax.get_xlim())
        low.set_ylim(bottom=0)
        low.set_ylabel("cM/Mb", fontsize=font(0.8), weight="normal")
        low.set_xlabel(o["xlabel"] or f"{chrom} (Mb)", fontsize=font(0.92), weight="normal")
        low.ticklabel_format(style="plain", useOffset=False, axis="x")
        low.yaxis.set_major_locator(MaxNLocator(3))
    colorbar(fig, o, sm, "LD r²")
    rows = [
        [chrom, c["marker"].iloc[i], pos[i], p[i], metric[i], int(lead[i]), r2[i], recomb[i]] for i in order
    ]
    return result(
        fig,
        "chrom marker position pval minus_log10_p lead r2 recombination",
        rows,
        markers=len(pos),
        lead=ref,
        missing_ld=int(np.isnan(r2).sum()),
        rate_track=bool(has_rate),
    )
