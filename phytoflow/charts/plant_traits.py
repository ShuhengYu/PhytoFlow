"""Phenotypes, field positions, uncertainty and empirical distributions."""

from __future__ import annotations

from collections import defaultdict

import numpy as np
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator, PercentFormatter

from .plant_common import (
    MISSING,
    NEUTRAL,
    bp,
    colorbar,
    ensure,
    font,
    legend,
    log_ticks,
    names,
    nums,
    palette,
    panel,
    result,
    scale,
    sheet,
    strings,
    tiles,
    unique,
)
from .studio_common import INK, MUTED, axis_labels, label, register, unique_colors
from .style import contrast_ink, get_palette


@register("forest_interval", 60)
def forest_interval(c, o):
    unique(c["label"], "label")
    est, low, high = (nums(c, key) for key in ("estimate", "low", "high"))
    ensure(np.all((low <= est) & (est <= high)), "Require lower ≤ estimate ≤ upper for every row.")
    ratio, logarithmic = o["measure"] != "difference", o["measure"] == "log_ratio"
    if ratio:
        ensure(np.all(low > 0), "Ratios require strictly positive estimates and bounds.")
    reference = int(ratio)
    groups, colors = palette(c, o)
    n = len(est)
    fig = sheet(
        o,
        "Effect estimates and intervals",
        f"{n} estimates   /   reference = {reference}   /   "
        + ("Log ratio axis" if logarithmic else "Linear axis")
        + "   ·   supplied bounds",
    )
    ax = panel(fig, [0.232, 0.165, 0.433 if o["numbers"] else 0.706, 0.63], grid="x")
    if logarithmic:
        ax.set_xscale("log")
    ax.axvline(reference, color=MUTED, lw=1, ls="--")
    text_size = min(font(0.84), max(5.0, 40 * o["height"] / n))
    if o["numbers"]:
        ax.text(
            1.07,
            1.022,
            "Estimate   [lower, upper]",
            transform=ax.transAxes,
            fontsize=font(0.82),
            weight="bold",
            color=INK,
        )
    rows = []
    for i, (key, v, a, b, g) in enumerate(zip(c["label"], est, low, high, groups)):
        if i % 2 == 0:
            ax.axhspan(i - 0.5, i + 0.5, fc="#F4F7F8", zorder=-3)
        ax.plot([a, b], [i, i], color=colors[g], lw=1.65, marker="|", ms=7)
        ax.scatter(v, i, s=55, marker="s", color=colors[g], edgecolor="white", lw=0.8, zorder=3)
        if o["numbers"]:
            ax.text(
                1.07,
                i,
                f"{v:.4g}   [{a:.4g}, {b:.4g}]",
                transform=ax.get_yaxis_transform(),
                va="center",
                fontsize=text_size,
                color=INK,
            )
        rows.append([key, g, v, a, b, reference, int(a <= reference <= b)])
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_yticks(range(n), c["label"].tolist(), fontsize=text_size)
    ax.tick_params(axis="y", length=0, pad=8)
    ax.spines["left"].set_visible(False)
    ax.margins(x=0.08)
    if logarithmic:
        log_ticks(ax.xaxis)
    axis_labels(ax, o, "Ratio (log axis)" if logarithmic else "Ratio" if ratio else "Difference")
    if "group" in c:
        legend(fig, o, colors)
    return result(
        fig,
        "label group estimate low high reference contains_reference",
        rows,
        estimates=n,
        reference=reference,
        intervals_including_reference=sum(r[-1] for r in rows),
    )


@register("paired_change", 1600)
def paired_change(c, o):
    conditions = names(c["condition"], "condition", 2, 2)
    if o["reverse"]:
        conditions.reverse()
    before, after = conditions
    unique(zip(c["pair_id"], c["condition"]), "pair_id, condition")
    by_id = defaultdict(dict)
    for key, g, v in zip(c["pair_id"], c["condition"], nums(c, "value", optional=True)):
        observed = by_id[key]
        if np.isfinite(v):
            observed[g] = v
    ids = [key for key, v in by_id.items() if len(v) == 2]
    n = len(ids)
    ensure(n > 0, "No complete pairs / 没有完整配对。")
    y = np.array([[by_id[k][before], by_id[k][after]] for k in ids])
    delta = y[:, 1] - y[:, 0]
    missing = len(by_id) - n
    fig = sheet(
        o,
        "Paired changes",
        f"{n} complete pairs   /   {missing} incomplete excluded   /   "
        f"median difference = {np.median(delta):.4g}",
    )
    ax = panel(fig, [0.125, 0.144, 0.442, 0.64])
    side = panel(fig, [0.724, 0.144, 0.208, 0.64])
    colors = get_palette(o, 3)
    # Horizontal offsets only. IDs keep the same offset in both conditions.
    jit = np.mod(np.arange(n) * 0.61803398875 + 0.5, 1) * 0.213 - 0.1065
    for i, (first, second) in enumerate(y):
        ax.plot([jit[i], 1 + jit[i]], [first, second], color=NEUTRAL, lw=0.9, alpha=min(0.68, 21 / n))
    for j in range(2):
        ax.scatter(j + jit, y[:, j], s=25, lw=0.5, edgecolor="white", color=colors[j], alpha=0.92, zorder=4)
    side.axhline(0, lw=0.94, color=MUTED, ls="--")
    side.scatter(jit, delta, s=26, lw=0.5, edgecolor="white", color=colors[2], alpha=0.92, zorder=4)
    if o["boxes"]:
        for axes, series, where in ((ax, y, [0, 1]), (side, delta, [0])):
            axes.boxplot(
                series,
                positions=where,
                widths=0.34,
                showfliers=False,
                patch_artist=True,
                boxprops={"facecolor": "#F7F9FBE0", "edgecolor": INK, "lw": 0.9},
                medianprops={"color": INK, "lw": 1.75},
                whiskerprops={"color": MUTED},
                capprops={"color": MUTED},
            )
    ax.set_xticks([0, 1], conditions)
    ax.set_xlim(-0.44, 1.44)
    side.set_xlim(-0.49, 0.49)
    side.set_xticks([0], [f"{label(after, 15)} − {label(before, 15)}"])
    axis_labels(ax, o, "", o["_mapping"]["value"])
    side.set_ylabel("Within-pair difference", weight="normal", fontsize=font(0.85))
    rows = [
        [
            k,
            before,
            v.get(before, ""),
            after,
            v.get(after, ""),
            v[after] - v[before] if len(v) == 2 else "",
            int(len(v) == 2),
        ]
        for k, v in by_id.items()
    ]
    return result(
        fig,
        "pair_id condition_a value_a condition_b value_b difference included",
        rows,
        complete_pairs=n,
        excluded_pairs=missing,
        median_change=float(np.median(delta)),
    )


@register("ridge_density", 30000)
def ridge_density(c, o):
    groups = names(c["group"], "group", 16, 2)
    values = nums(c, "value")
    colors = unique_colors(groups, o, limit=16)
    samples = {k: values[(c["group"] == k).to_numpy()] for k in groups}
    bandwidth = {}
    for k, v in samples.items():
        ensure(len(v) >= 3 and np.ptp(v) > 0, f"{k}: need at least 3 observations and nonzero variance.")
        bw = v.std(ddof=1) * len(v) ** (-0.2) * o["bandwidth_pct"] / 100
        ensure(np.isfinite(bw) and bw > 0, f"{k}: cannot estimate bandwidth. Check the value scale.")
        bandwidth[k] = bw
    start = min(v.min() - 3.5 * bandwidth[k] for k, v in samples.items())
    end = max(v.max() + 3.5 * bandwidth[k] for k, v in samples.items())
    x = np.linspace(start, end, 320)
    kde = {}
    for k, v in samples.items():
        # Insert a local grid for narrow groups so their peaks survive a
        # comparison to samples on a much wider scale.
        h = bandwidth[k]
        gx = np.unique(np.r_[x, np.linspace(v.min() - 3.5 * h, v.max() + 3.5 * h, 240)])
        density = np.zeros(len(gx))
        for offset in range(0, len(v), 400):
            u = (gx[:, None] - v[None, offset : offset + 400]) / h
            density += np.exp(-0.5 * u * u).sum(axis=1)
        density /= len(v) * h * np.sqrt(2 * np.pi)
        kde[k] = gx, density
    peak = max(float(d.max()) for _, d in kde.values())
    fig = sheet(
        o,
        "Ridgeline densities",
        f"Gaussian kernel   /   Scott bandwidth × {o['bandwidth_pct'] / 100:g}   /   "
        + ("Equal peak heights" if o["normalize_peak"] else "Shared density scale")
        + "   ·   ticks mark medians",
    )
    ax = panel(fig, [0.179, 0.162, 0.755, 0.649], grid="x")
    rows = []
    for i, k in enumerate(groups):
        gx, density = kde[k]
        factor = density.max() if o["normalize_peak"] else peak
        baseline = len(groups) - i - 1
        y = baseline + 1.28 * density / factor
        ax.fill_between(gx, baseline, y, color=colors[k], alpha=0.55, zorder=3 * i + 1)
        ax.plot(gx, y, lw=1.2, color=colors[k], zorder=3 * i + 2)
        ax.hlines(baseline, start, end, lw=0.58, color=NEUTRAL)
        med = np.median(samples[k])
        ax.vlines(med, baseline, np.interp(med, gx, y), color=INK, lw=1.13, zorder=3 * i + 3)
        rows.extend(
            [k, len(samples[k]), bandwidth[k], med, p, val, height - baseline]
            for p, val, height in zip(gx, density, y)
        )
    ax.set_yticks(range(len(groups)), [f"{k}  ({len(samples[k])})" for k in reversed(groups)])
    ax.set(xlim=(start, end), ylim=(-0.06, len(groups) + 0.45))
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    axis_labels(ax, o, o["_mapping"]["value"])
    return result(
        fig,
        "group n bandwidth median x density plotted_height",
        rows,
        groups=len(groups),
        observations=len(values),
        equal_peaks=o["normalize_peak"],
    )


@register("ecdf", 80000)
def ecdf(c, o):
    groups, colors = palette(c, o)
    v = nums(c, "value")
    by = defaultdict(list)
    for g, a in zip(groups, v):
        by[g].append(a)
    tail = o["view"] == "tail"
    fig = sheet(
        o,
        "Empirical distribution",
        f"{len(v):,} observations   /   right-continuous steps   /   "
        + ("Fraction strictly above x" if tail else "Fraction at or below x"),
    )
    ax = panel(fig)
    rows = []
    margin = 0.036 * (np.ptp(v) or max(1.0, abs(v[0])))
    for k, data in by.items():
        x, counts = np.unique(data, return_counts=True)
        total = counts.cumsum()
        y = (len(data) - total if tail else total) / len(data)
        ax.step(
            np.r_[min(v) - margin, x, max(v) + margin],
            np.r_[int(tail), y, int(not tail)],
            where="post",
            color=colors[k],
            lw=1.83,
        )
        rows.extend([k, a, num, b, len(data), f] for a, num, b, f in zip(x, counts, total, y))
    ax.set(xlim=(min(v) - margin, max(v) + margin), ylim=(-0.024, 1.024))
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    axis_labels(ax, o, o["_mapping"]["value"], "Fraction > x" if tail else "Fraction ≤ x")
    if "group" in c:
        legend(fig, o, {f"{k}  (n = {len(by[k])})": color for k, color in colors.items()})
    return result(fig, "group value ties at_or_below n fraction", rows, observations=len(v), groups=len(by))


@register("ternary", 4500)
def ternary(c, o):
    unique(c["sample"], "sample")
    parts = ["part_a", "part_b", "part_c"]
    labels = [o["_mapping"][key] for key in parts]
    raw = np.column_stack([nums(c, key, 0) for key in parts])
    total = raw.sum(axis=1)
    ensure(np.all(total > 0), "Each composition needs a positive total.")
    if o["require_100"]:
        ensure(np.all(np.abs(total - 100) < 1e-7), "Components must sum to 100.")
    f = raw / total[:, None]
    groups, colors = palette(c, o)
    vertices = np.array([[0.0, 0.0], [1.0, 0.0], [0.5, np.sqrt(3) / 2]])
    xy = f @ vertices
    fig = sheet(
        o,
        "Three-part composition",
        f"{len(f)} samples   /   20% grid   /   "
        + ("Percent totals verified" if o["require_100"] else "Fractions normalized per sample"),
    )
    ax = fig.add_axes([0.102, 0.082, 0.796, 0.71], aspect="equal")
    ax.axis("off")
    ax.plot(*vertices[[0, 1, 2, 0]].T, color=MUTED, lw=1.1)
    for i, (x, y) in enumerate(vertices):
        d = vertices[(i + 1) % 3]
        e = vertices[(i + 2) % 3]
        ax.text(
            x,
            y + (0.036 if i == 2 else -0.047),
            label(labels[i], 30),
            va="center",
            ha="center",
            fontsize=font(0.89),
            weight="bold",
            color=INK,
        )
        for fraction in (0.2, 0.4, 0.6, 0.8):
            p = vertices[i] * fraction
            a, b = p + (1 - fraction) * d, p + (1 - fraction) * e
            ax.plot(*zip(a, b), color="#D3DFE6", lw=0.73, zorder=0)
            offset = np.array([[0.0, -0.035], [0.04, 0.018], [-0.04, 0.018]])[i]
            ax.text(
                *(a + offset), f"{fraction:.0%}", fontsize=font(0.7), ha="center", va="center", color=MUTED
            )
    ax.scatter(*xy.T, c=[colors[k] for k in groups], s=41, ec="white", lw=0.62, alpha=0.89, zorder=4)
    if o["show_labels"]:
        ensure(len(f) <= 40, "Use at most 40 labels or turn off labels.")
        for (x, y), sample in zip(xy, c["sample"]):
            ax.annotate(
                label(sample, 17),
                (x, y),
                xytext=(0, 5),
                textcoords="offset points",
                fontsize=font(0.71),
                ha="center",
                color=INK,
            )
    if "group" in c:
        legend(fig, o, colors)
    rows = [
        [sample, g, *v, t, *parts, *pos]
        for sample, g, v, t, parts, pos in zip(c["sample"], groups, raw, total, f, xy)
    ]
    return result(
        fig,
        "sample group part_a part_b part_c total fraction_a fraction_b fraction_c x y",
        rows,
        samples=len(f),
        groups=len(colors),
        components=labels,
    )


@register("joint_marginal", 20000)
def joint_marginal(c, o):
    x, y = nums(c, "x"), nums(c, "y")
    groups, colors = palette(c, o, limit=6)
    gx = np.asarray(groups)
    bins = o["bins"]
    edges_x, edges_y = (np.histogram_bin_edges(v, bins=bins) for v in (x, y))
    fig = sheet(
        o,
        "Joint distribution",
        f"{len(x):,} paired observations   /   {bins} shared bins per axis   /   stacked marginal counts",
    )
    ax = panel(fig, [0.131, 0.163, 0.62, 0.476], None)
    top = panel(fig, [0.131, 0.664, 0.62, 0.13], None)
    right = panel(fig, [0.769, 0.163, 0.152, 0.476], None)
    cum_x, cum_y = np.zeros(bins), np.zeros(bins)
    rows = []
    for k, color in colors.items():
        mask = gx == k
        a, b = x[mask], y[mask]
        ax.scatter(a, b, s=21 if len(x) < 1000 else 7, c=[color], alpha=0.67, edgecolors="white", lw=0.25)
        hist_x = np.histogram(a, bins=edges_x)[0]
        hist_y = np.histogram(b, bins=edges_y)[0]
        top.bar(
            edges_x[:-1],
            hist_x,
            width=np.diff(edges_x),
            bottom=cum_x,
            color=color,
            align="edge",
            lw=0.38,
            ec="white",
        )
        right.barh(
            edges_y[:-1],
            hist_y,
            height=np.diff(edges_y),
            left=cum_y,
            color=color,
            align="edge",
            lw=0.38,
            ec="white",
        )
        cum_x += hist_x
        cum_y += hist_y
        for name, edges, hist in (("x", edges_x, hist_x), ("y", edges_y, hist_y)):
            rows.extend((k, name, edges[i], edges[i + 1], int(i == bins - 1), n) for i, n in enumerate(hist))
    ax.margins(x=0.025, y=0.04)
    top.set_xlim(ax.get_xlim())
    right.set_ylim(ax.get_ylim())
    top.set_xticks([])
    right.set_yticks([])
    top.yaxis.set_major_locator(MaxNLocator(2, integer=True))
    right.xaxis.set_major_locator(MaxNLocator(2, integer=True))
    top.tick_params(labelsize=font(0.68))
    right.tick_params(labelsize=font(0.68))
    axis_labels(ax, o, o["_mapping"]["x"], o["_mapping"]["y"])
    if "group" in c:
        legend(fig, o, colors)
    return result(
        fig,
        "group axis left right includes_right count",
        rows,
        observations=len(x),
        groups=len(colors),
        bins=bins,
    )


@register("reaction_norm", 12000)
def reaction_norm(c, o):
    genotypes = names(c["genotype"], "genotype", 10, 2)
    envs = names(c["environment"], "environment", 28, 2)
    unique(zip(c["genotype"], c["environment"], c["replicate"]), "genotype, environment, replicate")
    observations = defaultdict(list)
    for g, env, v in zip(c["genotype"], c["environment"], nums(c, "value")):
        observations[g, env].append(v)
    colors = unique_colors(genotypes, o)
    fig = sheet(
        o,
        "Genotype reaction norms",
        f"{len(genotypes)} genotypes   /   {len(envs)} environments   /   "
        + ("mean ± SE where n ≥ 2" if o["show_se"] else "group means")
        + "   ·   gaps = missing",
    )
    ax = panel(fig, [0.126, 0.183, 0.815, 0.596])
    xs = np.arange(len(envs))
    rows, missing, singletons = [], 0, 0
    for g, color in colors.items():
        means, errors = [], []
        for j, env in enumerate(envs):
            data = observations[g, env]
            n = len(data)
            missing += int(not n)
            singletons += int(n == 1)
            avg = float(np.mean(data)) if n else np.nan
            se = float(np.std(data, ddof=1) / np.sqrt(n)) if n > 1 else np.nan
            means.append(avg)
            errors.append(se)
            rows.append([g, env, n, avg, se])
            if o["show_raw"] and n:
                jitter = ((np.arange(n) * 0.61803398875 + 0.5) % 1 - 0.5) * 0.22
                ax.scatter(j + jitter, data, s=12, color=color, lw=0, alpha=0.41, zorder=1)
        ax.plot(xs, means, lw=1.78, marker="o", ms=6.3, color=color, mec="white", mew=0.7, zorder=3)
        show = np.isfinite(errors)
        if o["show_se"] and show.any():
            ax.errorbar(
                xs[show],
                np.array(means)[show],
                yerr=np.array(errors)[show],
                fmt="none",
                lw=1.1,
                capsize=3.2,
                color=color,
                zorder=2,
            )
    ax.set_xticks(xs, envs)
    ax.set_xlim(-0.24, len(xs) - 0.76)
    axis_labels(ax, o, "Environment", o["_mapping"]["value"])
    legend(fig, o, colors)
    return result(
        fig,
        "genotype environment n mean se",
        rows,
        genotypes=len(genotypes),
        environments=len(envs),
        missing_cells=missing,
        singletons=singletons,
    )


@register("field_layout", 1800)
def field_layout(c, o):
    x, y = bp(c, "column"), bp(c, "row")
    unique(zip(x, y), "row, column")
    unique(c["plot"], "plot")
    ensure(
        x.max() - x.min() < 60 and y.max() - y.min() < 45, "Limit each field view to 60 columns and 45 rows."
    )
    block = strings(c, "block")
    colors = unique_colors(block, o)
    v = nums(c, "value", optional=True)
    sm = scale(o, v)
    min_x, max_x, min_y, max_y = map(int, (x.min(), x.max(), y.min(), y.max()))
    planted = {(int(a), int(b)): k for a, b, k in zip(x, y, block)}
    rows, missing = [], int(np.isnan(v).sum())
    fig = sheet(
        o,
        "Field trial layout",
        f"{len(x)} plots   /   {len(colors)} blocks   /   {missing} unmeasured   "
        "·   blank = no plot   ·   grey = no score",
    )
    ax = fig.add_axes([0.111, 0.148, 0.711, 0.639])
    nx, ny = max_x - min_x + 1, max_y - min_y + 1
    tiles(ax, list(map(str, range(min_x, max_x + 1))), list(map(str, range(min_y, max_y + 1))))
    if o["flip"]:
        ax.invert_yaxis()
    axis_labels(ax, o, "Field column", "Field row")
    skipped = 0
    for a, b, plot, k, line, z in zip(x, y, c["plot"], block, strings(c, "genotype"), v):
        j, i = a - min_x, b - min_y
        fill = sm.to_rgba(z) if np.isfinite(z) else MISSING
        ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fc=fill, ec="white", lw=1))
        for dx, dy in ((1, 0), (0, 1), (-1, 0), (0, -1)):
            if planted.get((a + dx, b + dy)) != k:
                ax.plot(
                    [j + dx * 0.463 - dy * 0.48, j + dx * 0.463 + dy * 0.48],
                    [i + dy * 0.463 - dx * 0.48, i + dy * 0.463 + dx * 0.48],
                    color=colors[k],
                    lw=1.65,
                )
        text = {
            "genotype": line or plot,
            "plot": plot,
            "value": f"{z:.3g}" if np.isfinite(z) else "NA",
            "none": "",
        }[o["labels"]]
        if text:
            fs = min(font(0.82), o["height"] * 31 / ny, o["width"] * 65 / (nx * max(1, len(text))))
            if fs >= 5.3:
                ax.text(j, i, text, color=contrast_ink(fill), fontsize=fs, ha="center", va="center")
            else:
                skipped += 1
        rows.append([b, a, plot, k, line, z, "observed" if np.isfinite(z) else "missing"])
    colorbar(fig, o, sm, o["_mapping"]["value"])
    legend(fig, o, colors)
    return result(
        fig,
        "row column plot block genotype value status",
        rows,
        plots=len(x),
        blocks=len(colors),
        missing=missing,
        vacant=nx * ny - len(x),
        omitted_labels=skipped,
    )
