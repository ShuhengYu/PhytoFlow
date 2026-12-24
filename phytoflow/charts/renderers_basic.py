"""Publication-grade Matplotlib renderers for Batch 1: 10 Basic Charts + 2 Ordination Charts (PCA, PCoA)."""

from __future__ import annotations

import textwrap
from typing import Dict, List, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import CSS4_COLORS
from scipy import stats
from scipy.spatial.distance import pdist, squareform

from phytoflow.charts.io_parser import numeric_series
from phytoflow.charts.style import (
    chart_legend,
    contrast_ink,
    draw_confidence_ellipse,
    finish_figure,
    draw_sig_bracket,
    get_palette,
    place_non_overlapping_labels,
    pval_to_stars,
    style_axes,
)


def _as_list(val: object) -> List[str]:
    if isinstance(val, list):
        return [str(v) for v in val if str(v).strip()]
    if isinstance(val, str) and val.strip():
        return [v.strip() for v in val.split(",") if v.strip()]
    return []


def _levels(values, limit):
    levels = list(dict.fromkeys(values))
    if len(levels) > limit:
        raise ValueError(f"Found {len(levels)} categories. Please select at most {limit} / 请先明确选取不超过 {limit} 组。")
    return levels


def _pair_pvalue(a: np.ndarray, b: np.ndarray, test: str) -> float:
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    if len(a) < 2 or len(b) < 2 or test == "none":
        return float("nan")
    try:
        if test == "ttest":
            return float(stats.ttest_ind(a, b, equal_var=False).pvalue)
        return float(stats.mannwhitneyu(a, b, alternative="two-sided").pvalue)
    except Exception:
        return float("nan")


def render_grouped_bar(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    x_col = str(mapping["x"])
    y_col = str(mapping["y"])
    g_col = str(mapping.get("group") or "")
    err_type = str(opts.get("err_type", "sd"))
    show_points = bool(opts.get("show_points", True))
    show_sig = bool(opts.get("show_sig", True))

    work = pd.DataFrame({"x": df[x_col].astype(str), "y": numeric_series(df, y_col)})
    work["g"] = df[g_col].astype(str) if (g_col and g_col in df.columns) else "All"
    work = work.dropna(subset=["y"])
    if work.empty:
        raise ValueError("No valid numeric values found for Y column.")

    cats = _levels(work["x"], 25)
    grps = _levels(work["g"], 10)
    work = work[work["x"].isin(cats) & work["g"].isin(grps)]
    colors = get_palette(opts, len(grps) if len(grps) > 1 else len(cats))

    fig, ax = plt.subplots(figsize=(float(opts.get("width", 7.6)), float(opts.get("height", 4.8))))
    n_g = len(grps)
    width = 0.74 / max(1, n_g)
    x_base = np.arange(len(cats), dtype=float)
    rng = np.random.default_rng(42)

    bar_tops = np.zeros((len(cats), n_g))
    for gi, grp in enumerate(grps):
        offs = x_base + (gi - (n_g - 1) / 2.0) * width
        means, errs = [], []
        for ci, cat in enumerate(cats):
            vals = work[(work["x"] == cat) & (work["g"] == grp)]["y"].to_numpy(dtype=float)
            m = float(np.mean(vals)) if len(vals) else np.nan
            if err_type == "sd" and len(vals) > 1:
                e = float(np.std(vals, ddof=1))
            elif err_type == "se" and len(vals) > 1:
                e = float(np.std(vals, ddof=1) / np.sqrt(len(vals)))
            else:
                e = 0.0
            means.append(m)
            errs.append(e)
            bar_tops[ci, gi] = max(m + e, float(np.max(vals)) if (show_points and len(vals)) else m)
            if show_points and len(vals) > 1:
                jit = rng.uniform(-width * 0.22, width * 0.22, size=len(vals))
                ax.scatter(
                    np.full(len(vals), offs[ci]) + jit,
                    vals,
                    s=16,
                    color="#0F172A",
                    alpha=0.55,
                    zorder=5,
                    linewidths=0,
                )
        bar_col = colors[gi] if n_g > 1 else colors[: len(cats)]
        ax.bar(
            offs,
            means,
            width=width * 0.88,
            yerr=errs if err_type != "none" else None,
            capsize=3.2,
            color=bar_col,
            edgecolor="white",
            linewidth=0.7,
            error_kw=dict(ecolor="#334155", lw=1.0),
            label=grp if n_g > 1 else None,
            zorder=3,
        )

    # Significance brackets: compare first vs last group within each category (or consecutive categories if 1 group)
    # Leave space above the zero baseline even if every mean is negative.
    # An unobserved group is a gap and must contribute neither a bar nor a test.
    y_max = max(0.0, float(np.nanmax(bar_tops)))
    span = y_max - min(0.0, float(work["y"].min()))
    step_h = max(span * 0.045, 0.05)
    if show_sig and n_g >= 2:
        for ci, cat in enumerate(cats):
            a = work[(work["x"] == cat) & (work["g"] == grps[0])]["y"].to_numpy(dtype=float)
            b = work[(work["x"] == cat) & (work["g"] == grps[-1])]["y"].to_numpy(dtype=float)
            p = _pair_pvalue(a, b, "ttest")
            if np.isfinite(p):
                x1 = x_base[ci] + (0 - (n_g - 1) / 2.0) * width
                x2 = x_base[ci] + ((n_g - 1) - (n_g - 1) / 2.0) * width
                draw_sig_bracket(ax, x1, x2, float(np.nanmax(bar_tops[ci])) + step_h * 0.5, step_h * 0.55, pval_to_stars(p))
        ax.set_ylim(top=y_max + step_h * 3.2)
    elif show_sig and n_g == 1 and 2 <= len(cats) <= 6:
        cur_y = y_max + step_h * 0.5
        for ci in range(len(cats) - 1):
            a = work[work["x"] == cats[ci]]["y"].to_numpy(dtype=float)
            b = work[work["x"] == cats[ci + 1]]["y"].to_numpy(dtype=float)
            p = _pair_pvalue(a, b, "ttest")
            if np.isfinite(p):
                draw_sig_bracket(ax, x_base[ci], x_base[ci + 1], cur_y, step_h * 0.55, pval_to_stars(p))
                cur_y += step_h * 1.4
        ax.set_ylim(top=cur_y + step_h)

    ax.set_xticks(x_base)
    ax.set_xticklabels(cats)
    ax.set_xlabel(str(opts.get("xlabel") or x_col))
    ax.set_ylabel(str(opts.get("ylabel") or y_col))
    ax.set_title(str(opts.get("title") or f"{y_col} by {x_col}"), pad=12)
    if n_g > 1:
        chart_legend(ax, opts, title=g_col, side="right")
    style_axes(ax, "y")
    finish_figure(fig, opts)
    return fig, {"n_rows": len(work), "n_categories": len(cats), "n_groups": n_g}


def render_stacked_bar(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    x_col, s_col, y_col = str(mapping["x"]), str(mapping["stack"]), str(mapping["y"])
    normalize = bool(opts.get("normalize", False))
    horizontal = bool(opts.get("horizontal", False))
    show_labels = bool(opts.get("show_labels", True))

    work = pd.DataFrame({"x": df[x_col].astype(str), "s": df[s_col].astype(str), "y": numeric_series(df, y_col)}).dropna(subset=["y"])
    if work.empty:
        raise ValueError("No valid numeric values for stacked bar plot.")
    if normalize and bool((work["y"] < 0).any()):
        raise ValueError("100% normalized stacked bar requires non-negative values.")
    piv = work.pivot_table(index="x", columns="s", values="y", aggfunc="sum", fill_value=0.0)
    # Preserve input order of categories; collapse subgroups beyond 12 into 'Other' BEFORE 100% normalization!
    x_order = _levels((c for c in work["x"] if c in piv.index), 25)
    all_subs = [c for c in dict.fromkeys(work["s"].tolist()) if c in piv.columns]
    piv = piv.loc[x_order, all_subs]
    if len(all_subs) > 12:
        top_subs = all_subs[:12]
        rest_subs = all_subs[12:]
        other_name = "Other" if "Other" not in top_subs else "Other_grouped"
        piv_out = piv[top_subs].copy()
        piv_out[other_name] = piv[rest_subs].sum(axis=1)
        piv = piv_out
        s_order = top_subs + [other_name]
    else:
        s_order = all_subs
    if normalize:
        row_sums = piv.sum(axis=1).replace(0, np.nan)
        piv = piv.div(row_sums, axis=0).fillna(0.0) * 100.0

    colors = get_palette(opts, len(s_order))
    fig, ax = plt.subplots(figsize=(float(opts.get("width", 7.6)), float(opts.get("height", 4.8))))
    pos = np.arange(len(x_order), dtype=float)
    bottom = np.zeros(len(x_order), dtype=float)

    for si, sub in enumerate(s_order):
        vals = piv[sub].to_numpy(dtype=float)
        if horizontal:
            ax.barh(pos, vals, left=bottom, height=0.62, color=colors[si], edgecolor="white", lw=0.7, label=sub)
        else:
            ax.bar(pos, vals, bottom=bottom, width=0.62, color=colors[si], edgecolor="white", lw=0.7, label=sub)
        if show_labels:
            thresh = 6.0 if normalize else float(piv.sum(axis=1).max()) * 0.06
            for i, v in enumerate(vals):
                if v >= thresh:
                    txt = f"{v:.0f}%" if normalize else (f"{int(round(v))}" if abs(v - round(v)) < 1e-3 else f"{v:.1f}")
                    cx, cy = (bottom[i] + v / 2.0, pos[i]) if horizontal else (pos[i], bottom[i] + v / 2.0)
                    ax.text(cx, cy, txt, ha="center", va="center", fontsize=7.6, fontweight="bold", color=contrast_ink(colors[si]))
        bottom += vals

    if horizontal:
        ax.set_yticks(pos)
        ax.set_yticklabels(x_order)
        ax.invert_yaxis()
        ax.set_xlabel(str(opts.get("xlabel") or ("Percentage (%)" if normalize else y_col)))
        ax.set_ylabel(str(opts.get("ylabel") or x_col))
        style_axes(ax, "x")
    else:
        ax.set_xticks(pos)
        ax.set_xticklabels(x_order)
        ax.set_xlabel(str(opts.get("xlabel") or x_col))
        ax.set_ylabel(str(opts.get("ylabel") or ("Percentage (%)" if normalize else y_col)))
        style_axes(ax, "y")

    ax.set_title(str(opts.get("title") or f"{s_col} Composition Across {x_col}"), pad=12)
    chart_legend(ax, opts, title=s_col, side="right")
    finish_figure(fig, opts)
    return fig, {"n_categories": len(x_order), "n_subgroups": len(s_order)}


def _category_colors(opts, labels):
    """Preserve WGCNA color names when explicitly requested. Never guess missing colors."""
    if opts.get("custom_colors") or not opts.get("module_colors", False):
        return get_palette(opts, len(labels))
    colors = []
    for label in labels:
        name = str(label).strip().lower()
        if name.startswith("me") and name[2:] in CSS4_COLORS:
            name = name[2:]
        if name in ("grey60", "gray60"):
            color = "#999999"
        elif name in CSS4_COLORS:
            color = CSS4_COLORS[name]
        else:
            raise ValueError(f"Unknown module color {str(label)[:48]!r}. Turn off module colors / 无法识别色名，请关闭模块色名配色。")
        if color in colors:
            raise ValueError("Duplicate module colors / 同色模块请使用常规配色。")
        colors.append(color)
    return colors


def _part_label(v):
    return f"{int(v):,}" if float(v).is_integer() else f"{v:,.5g}"


def render_pie_donut(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    l_col, v_col = str(mapping["label"]), str(mapping["value"])
    donut = bool(opts.get("donut", True))
    show_count = bool(opts.get("show_count", True))

    work = pd.DataFrame({"l": df[l_col].astype(str), "v": numeric_series(df, v_col)}).dropna(subset=["v"])
    if (work["v"] < 0).any():
        raise ValueError("Pie charts require nonnegative parts / 饼图不能包含负数。")
    work = work[work["v"] > 0].groupby("l", as_index=False, sort=False)["v"].sum()
    if work.empty:
        raise ValueError("Pie/Donut chart requires positive numeric values.")
    if len(work) > 10:
        if opts.get("module_colors"):
            raise ValueError("Select at most 10 modules for named colors / 模块色名模式下请选择至多 10 个模块。")
        work = work.sort_values("v", ascending=False, kind="stable")
        top = work.head(9)
        other_sum = float(work.iloc[9:]["v"].sum())
        remainder = "Other"
        while remainder in set(top["l"]):
            remainder += " (pooled)"
        work = pd.concat([top, pd.DataFrame([{"l": remainder, "v": other_sum}])], ignore_index=True)

    colors = _category_colors(opts, work["l"])
    total = float(work["v"].sum())
    if not np.isfinite(total):
        raise ValueError("Pie total is not finite / 合计超出数值范围。")
    fig, ax = plt.subplots(figsize=(float(opts.get("width", 6.8)), float(opts.get("height", 5.0))))
    wedges, _, autotexts = ax.pie(
        work["v"].to_numpy(dtype=float),
        colors=colors,
        startangle=140,
        autopct=lambda p: f"{p:.1f}%" if p >= 4.0 else "",
        pctdistance=0.76 if donut else 0.65,
        wedgeprops=dict(width=0.44 if donut else 1.0, edgecolor="white", linewidth=1.8),
        textprops=dict(color="white", fontweight="bold", fontsize=8.5),
    )
    for txt, col in zip(autotexts, colors):
        txt.set_color(contrast_ink(col))
    if donut:
        tot_str = _part_label(total)
        ax.text(0, 0.04, tot_str, ha="center", va="center", fontsize=15, fontweight="bold", color="#0F172A")
        ax.text(0, -0.14, "Total", ha="center", va="center", fontsize=9, color="#64748B")

    leg_labels = []
    for lbl, val in zip(work["l"], work["v"]):
        pct = 100.0 * val / total
        vtxt = _part_label(val)
        leg_labels.append(f"{lbl} ({vtxt}, {pct:.1f}%)" if show_count else f"{lbl} ({pct:.1f}%)")
    chart_legend(ax, opts, wedges, leg_labels, title=l_col, side="right")
    ax.set_title(str(opts.get("title") or f"{l_col} Distribution"), pad=10)
    finish_figure(fig, opts)
    return fig, {"total": total, "n_slices": len(work)}


def render_radar_chart(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    axis_col = str(mapping["axis"])
    series_cols = _as_list(mapping.get("series"))
    if not series_cols:
        series_cols = [c for c in df.columns if c != axis_col and numeric_series(df, c).notna().mean() >= 0.8][:6]
    if len(series_cols) < 1:
        raise ValueError("Radar chart requires at least 1 numeric series column.")

    labels = df[axis_col].astype(str).tolist()
    if len(labels) > 14 or len(set(labels)) != len(labels):
        raise ValueError("Radar axes must be unique. Please select at most 14 rows / 请选择至多 14 个不重名的维度。")
    if len(labels) < 3:
        raise ValueError("Radar chart requires at least 3 axes/rows.")
    mat = pd.DataFrame({c: numeric_series(df, c) for c in series_cols})
    if not np.isfinite(mat.to_numpy(dtype=float)).all():
        raise ValueError("Radar chart has missing or invalid measurements / 请先处理缺失值，缺失不会按零计。")
    if bool(opts.get("normalize_max", False)):
        if (mat < 0).any().any():
            raise ValueError("Maximum scaling requires nonnegative values / 按最大值归一化时请使用非负值。")
        row_max = mat.max(axis=1).replace(0, 1.0)
        mat = mat.div(row_max, axis=0)

    n_vars = len(labels)
    angles = np.linspace(0, 2 * np.pi, n_vars, endpoint=False).tolist()
    angles += angles[:1]
    colors = get_palette(opts, len(series_cols))
    alpha = float(opts.get("fill_alpha", 0.22))

    fig, ax = plt.subplots(figsize=(float(opts.get("width", 6.6)), float(opts.get("height", 5.6))), subplot_kw=dict(polar=True))
    ax.set_theta_offset(np.pi / 2)
    ax.set_theta_direction(-1)
    ax.set_xticks(angles[:-1])
    # Polar tick labels are centred on their anchors, placing half of a
    # long lateral name inside the polygon. Anchor at the outer text edge.
    ax.set_xticklabels([])
    max_lines = 1
    for theta, name in zip(angles, labels):
        dx, dy = np.sin(theta), np.cos(theta)
        lines = textwrap.wrap(name, width=21, break_on_hyphens=False) or [name]
        max_lines = max(max_lines, len(lines))
        ax.annotate("\n".join(lines), xy=(.5 + .5 * dx, .5 + .5 * dy), xycoords="axes fraction",
                    xytext=(8 * dx, 8 * dy), textcoords="offset points",
                    ha="center" if abs(dx) < .15 else ("left" if dx > 0 else "right"),
                    va="bottom" if dy > .7 else ("top" if dy < -.7 else "center"),
                    fontsize=.88 * plt.rcParams["font.size"], weight="bold",
                    color=plt.rcParams["axes.labelcolor"], annotation_clip=False)
    ax.tick_params(axis="y", labelsize="x-small", colors="#526579")
    ax.set_rlabel_position(180 / n_vars)
    ax.spines["polar"].set_color("#CBD5E1")
    ax.grid(color="#CBD5E1", linestyle="--", linewidth=0.7)

    for si, col in enumerate(series_cols):
        vals = mat[col].to_numpy(dtype=float).tolist()
        vals += vals[:1]
        ax.plot(angles, vals, color=colors[si], lw=2.0, marker="o", ms=4.5, label=col)
        ax.fill(angles, vals, color=colors[si], alpha=alpha)

    ax.set_ylim(top=ax.get_ylim()[1] + np.ptp(ax.get_ylim()) * .05)
    chart_legend(ax, opts, side="right")
    ax.set_title(str(opts.get("title") or f"Multi-Trait Comparison ({axis_col})"),
                 pad=19 + 1.2 * max_lines * plt.rcParams["font.size"])
    finish_figure(fig, opts)
    return fig, {"n_axes": n_vars, "n_series": len(series_cols)}


def render_hist_kde(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    v_col = str(mapping["value"])
    g_col = str(mapping.get("group") or "")
    bins = max(5, min(int(opts.get("bins", 20)), 80))
    show_kde = bool(opts.get("show_kde", True))
    show_median = bool(opts.get("show_median", True))

    work = pd.DataFrame({"v": numeric_series(df, v_col)})
    work["g"] = df[g_col].astype(str) if (g_col and g_col in df.columns) else v_col
    work = work.dropna(subset=["v"])
    if work.empty:
        raise ValueError("No valid numeric observations for histogram.")

    grps = list(dict.fromkeys(work["g"].tolist()))
    colors = get_palette(opts, len(grps))
    fig, ax = plt.subplots(figsize=(float(opts.get("width", 7.2)), float(opts.get("height", 4.6))))
    lo, hi = float(work["v"].min()), float(work["v"].max())
    xs = np.linspace(lo, hi, 260) if hi > lo else np.array([lo])
    bin_edges = np.linspace(lo, hi, bins + 1) if hi > lo else np.array([lo - 0.5, lo + 0.5])

    for gi, grp in enumerate(grps):
        vals = work[work["g"] == grp]["v"].to_numpy(dtype=float)
        if len(vals) == 0:
            continue
        ax.hist(vals, bins=bin_edges, density=show_kde, alpha=0.40, color=colors[gi], edgecolor="white", lw=0.6, label=f"{grp} (n={len(vals)})")
        if show_kde and len(vals) >= 3 and np.std(vals) > 1e-9:
            kde = stats.gaussian_kde(vals)
            ax.plot(xs, kde(xs), color=colors[gi], lw=2.0)
        if show_median:
            med = float(np.median(vals))
            ax.axvline(med, color=colors[gi], ls="--", lw=1.2, alpha=0.85)

    ax.set_xlabel(str(opts.get("xlabel") or v_col))
    ax.set_ylabel(str(opts.get("ylabel") or ("Density" if show_kde else "Frequency")))
    ax.set_title(str(opts.get("title") or f"Distribution of {v_col}"), pad=12)
    if len(grps) > 1 or show_median:
        chart_legend(ax, opts, loc="upper right")
    style_axes(ax, "y")
    finish_figure(fig, opts)
    return fig, {"n_values": len(work), "n_groups": len(grps)}


def _prep_grouped_numeric(df: pd.DataFrame, x_col: str, y_col: str) -> Tuple[List[str], List[np.ndarray]]:
    work = pd.DataFrame({"x": df[x_col].astype(str), "y": numeric_series(df, y_col)}).dropna(subset=["y"])
    if work.empty:
        raise ValueError("No valid numeric observations found.")
    grps = _levels(work["x"], 14)
    arrays = [work[work["x"] == g]["y"].to_numpy(dtype=float) for g in grps]
    return grps, arrays


def render_box_jitter(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    x_col, y_col = str(mapping["x"]), str(mapping["y"])
    grps, arrays = _prep_grouped_numeric(df, x_col, y_col)
    colors = get_palette(opts, len(grps))
    stat_test = str(opts.get("stat_test", "mannwhitney"))
    show_points = bool(opts.get("show_points", True))

    fig, ax = plt.subplots(figsize=(float(opts.get("width", 7.2)), float(opts.get("height", 4.8))))
    pos = np.arange(1, len(grps) + 1, dtype=float)
    bp = ax.boxplot(
        arrays,
        positions=pos,
        widths=0.52,
        patch_artist=True,
        showfliers=not show_points,
        medianprops=dict(color="#0F172A", lw=1.8),
        whiskerprops=dict(color="#475569", lw=1.1),
        capprops=dict(color="#475569", lw=1.1),
    )
    for patch, col in zip(bp["boxes"], colors):
        patch.set_facecolor(col)
        patch.set_alpha(0.35)
        patch.set_edgecolor(col)
        patch.set_linewidth(1.4)

    rng = np.random.default_rng(7)
    if show_points:
        for i, (arr, col) in enumerate(zip(arrays, colors)):
            jit = rng.uniform(-0.16, 0.16, size=len(arr))
            ax.scatter(np.full(len(arr), pos[i]) + jit, arr, s=18, color=col, alpha=0.82, edgecolors="white", lw=0.4, zorder=4)

    y_all = np.concatenate(arrays)
    y_span = max(1e-6, float(np.max(y_all) - np.min(y_all)))
    cur_y = float(np.max(y_all)) + y_span * 0.06
    if stat_test != "none" and 2 <= len(grps) <= 6:
        for i in range(len(grps) - 1):
            p = _pair_pvalue(arrays[i], arrays[i + 1], stat_test)
            if np.isfinite(p):
                lbl = f"{pval_to_stars(p)} (p={p:.2g})" if len(grps) <= 3 else pval_to_stars(p)
                draw_sig_bracket(ax, pos[i], pos[i + 1], cur_y, y_span * 0.032, lbl)
                cur_y += y_span * 0.095
        ax.set_ylim(top=cur_y + y_span * 0.06)

    ax.set_xticks(pos)
    ax.set_xticklabels(grps)
    ax.set_xlabel(str(opts.get("xlabel") or x_col))
    ax.set_ylabel(str(opts.get("ylabel") or y_col))
    ax.set_title(str(opts.get("title") or f"{y_col} Across {x_col}"), pad=12)
    style_axes(ax, "y")
    finish_figure(fig, opts)
    return fig, {"n_groups": len(grps), "n_obs": int(len(y_all))}


def render_violin_box(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    x_col, y_col = str(mapping["x"]), str(mapping["y"])
    grps, arrays = _prep_grouped_numeric(df, x_col, y_col)
    colors = _category_colors(opts, grps)
    stat_test = str(opts.get("stat_test", "mannwhitney"))
    show_box = bool(opts.get("show_inner_box", True))

    fig, ax = plt.subplots(figsize=(float(opts.get("width", 7.2)), float(opts.get("height", 4.8))))
    pos = np.arange(1, len(grps) + 1, dtype=float)
    safe_arrays = [a if len(a) >= 2 else np.repeat(a, 2) for a in arrays]
    vp = ax.violinplot(safe_arrays, positions=pos, widths=0.72, showmeans=False, showmedians=False, showextrema=False)
    for body, col in zip(vp["bodies"], colors):
        body.set_facecolor(col)
        body.set_edgecolor(col)
        body.set_alpha(0.38)
        body.set_linewidth(1.3)

    if show_box:
        for i, arr in enumerate(arrays):
            q1, med, q3 = np.percentile(arr, [25, 50, 75])
            ax.plot([pos[i], pos[i]], [float(np.min(arr)), float(np.max(arr))], color="#334155", lw=1.0, zorder=3)
            ax.plot([pos[i], pos[i]], [q1, q3], color="#0F172A", lw=5.5, solid_capstyle="round", zorder=4)
            ax.scatter([pos[i]], [med], s=26, color="white", edgecolors="#0F172A", lw=1.2, zorder=5)

    y_all = np.concatenate(arrays)
    y_span = max(1e-6, float(np.max(y_all) - np.min(y_all)))
    cur_y = float(np.max(y_all)) + y_span * 0.06
    if stat_test != "none" and 2 <= len(grps) <= 6:
        for i in range(len(grps) - 1):
            p = _pair_pvalue(arrays[i], arrays[i + 1], stat_test)
            if np.isfinite(p):
                draw_sig_bracket(ax, pos[i], pos[i + 1], cur_y, y_span * 0.032, pval_to_stars(p))
                cur_y += y_span * 0.09
        ax.set_ylim(top=cur_y + y_span * 0.06)

    ax.set_xticks(pos)
    ax.set_xticklabels(grps)
    ax.set_xlabel(str(opts.get("xlabel") or x_col))
    ax.set_ylabel(str(opts.get("ylabel") or y_col))
    ax.set_title(str(opts.get("title") or f"{y_col} Density by {x_col}"), pad=12)
    style_axes(ax, "y")
    finish_figure(fig, opts)
    return fig, {"n_groups": len(grps), "n_obs": int(len(y_all))}


def render_raincloud(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    x_col, y_col = str(mapping["x"]), str(mapping["y"])
    grps, arrays = _prep_grouped_numeric(df, x_col, y_col)
    colors = get_palette(opts, len(grps))
    horiz = str(opts.get("orientation", "horizontal")) == "horizontal"

    fig, ax = plt.subplots(figsize=(float(opts.get("width", 7.6)), float(opts.get("height", 5.0))))
    rng = np.random.default_rng(13)
    for i, (grp, arr, col) in enumerate(zip(grps, arrays, colors)):
        base = float(i)
        # Half-violin "cloud"
        if len(arr) >= 3 and np.std(arr) > 1e-9:
            grid = np.linspace(float(np.min(arr)), float(np.max(arr)), 140)
            dens = stats.gaussian_kde(arr)(grid)
            dens = dens / max(1e-9, float(np.max(dens))) * 0.34
            if horiz:
                ax.fill_between(grid, base + 0.06, base + 0.06 + dens, color=col, alpha=0.42, lw=0)
                ax.plot(grid, base + 0.06 + dens, color=col, lw=1.3)
            else:
                ax.fill_betweenx(grid, base + 0.06, base + 0.06 + dens, color=col, alpha=0.42, lw=0)
                ax.plot(base + 0.06 + dens, grid, color=col, lw=1.3)
        # Compact IQR box in the middle
        q1, med, q3 = np.percentile(arr, [25, 50, 75])
        if horiz:
            ax.plot([float(np.min(arr)), float(np.max(arr))], [base, base], color="#334155", lw=1.0)
            ax.add_patch(plt.Rectangle((q1, base - 0.055), q3 - q1, 0.11, facecolor=col, edgecolor="#0F172A", lw=0.9, alpha=0.85, zorder=3))
            ax.plot([med, med], [base - 0.055, base + 0.055], color="white", lw=1.6, zorder=4)
            # Jittered "rain" underneath
            ry = base - 0.12 - rng.uniform(0.0, 0.18, size=len(arr))
            ax.scatter(arr, ry, s=16, color=col, alpha=0.72, edgecolors="white", lw=0.35, zorder=3)
        else:
            ax.plot([base, base], [float(np.min(arr)), float(np.max(arr))], color="#334155", lw=1.0)
            ax.add_patch(plt.Rectangle((base - 0.055, q1), 0.11, q3 - q1, facecolor=col, edgecolor="#0F172A", lw=0.9, alpha=0.85, zorder=3))
            ax.plot([base - 0.055, base + 0.055], [med, med], color="white", lw=1.6, zorder=4)
            rx = base - 0.12 - rng.uniform(0.0, 0.18, size=len(arr))
            ax.scatter(rx, arr, s=16, color=col, alpha=0.72, edgecolors="white", lw=0.35, zorder=3)

    ticks = np.arange(len(grps), dtype=float)
    if horiz:
        ax.set_yticks(ticks)
        ax.set_yticklabels(grps)
        ax.set_xlabel(str(opts.get("xlabel") or y_col))
        ax.set_ylabel(str(opts.get("ylabel") or x_col))
        style_axes(ax, "x")
    else:
        ax.set_xticks(ticks)
        ax.set_xticklabels(grps)
        ax.set_xlabel(str(opts.get("xlabel") or x_col))
        ax.set_ylabel(str(opts.get("ylabel") or y_col))
        style_axes(ax, "y")
    ax.set_title(str(opts.get("title") or f"Raincloud Distribution of {y_col}"), pad=12)
    finish_figure(fig, opts)
    return fig, {"n_groups": len(grps)}


def render_scatter_reg(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    x_col, y_col = str(mapping["x"]), str(mapping["y"])
    g_col = str(mapping.get("group") or "")
    l_col = str(mapping.get("label") or "")

    work = pd.DataFrame({"x": numeric_series(df, x_col), "y": numeric_series(df, y_col)})
    work["g"] = df[g_col].astype(str) if (g_col and g_col in df.columns) else "All"
    work["lbl"] = df[l_col].astype(str) if (l_col and l_col in df.columns) else ""
    work = work.dropna(subset=["x", "y"])
    if len(work) < 2:
        raise ValueError("Scatter plot requires at least 2 valid numeric (X, Y) pairs.")

    grps = list(dict.fromkeys(work["g"].tolist()))
    colors = get_palette(opts, len(grps))
    fig, ax = plt.subplots(figsize=(float(opts.get("width", 7.0)), float(opts.get("height", 5.0))))

    for gi, grp in enumerate(grps):
        sub = work[work["g"] == grp]
        ax.scatter(sub["x"], sub["y"], s=34, color=colors[gi], alpha=0.84, edgecolors="white", lw=0.45, label=grp if len(grps) > 1 else None, zorder=3)

    xv = work["x"].to_numpy(dtype=float)
    yv = work["y"].to_numpy(dtype=float)
    has_var = np.std(xv) > 1e-12 and np.std(yv) > 1e-12
    if has_var:
        r_val, p_pearson = stats.pearsonr(xv, yv)
        rho_val, p_spearman = stats.spearmanr(xv, yv)
    else:
        r_val, p_pearson = float("nan"), float("nan")
        rho_val, p_spearman = float("nan"), float("nan")

    if bool(opts.get("show_reg", True)) and has_var:
        res = stats.linregress(xv, yv)
        x_line = np.linspace(float(np.min(xv)), float(np.max(xv)), 160)
        y_line = res.intercept + res.slope * x_line
        ax.plot(x_line, y_line, color="#0F172A", lw=1.8, zorder=4)
        # 95% confidence band around regression mean
        n = len(xv)
        if n > 2:
            resid = yv - (res.intercept + res.slope * xv)
            s_err = np.sqrt(np.sum(resid**2) / (n - 2))
            t_val = stats.t.ppf(0.975, n - 2)
            ci = t_val * s_err * np.sqrt(1.0 / n + (x_line - np.mean(xv)) ** 2 / max(1e-9, np.sum((xv - np.mean(xv)) ** 2)))
            ax.fill_between(x_line, y_line - ci, y_line + ci, color="#64748B", alpha=0.16, zorder=2)

    if bool(opts.get("show_identity", False)):
        lo = min(float(np.min(xv)), float(np.min(yv)))
        hi = max(float(np.max(xv)), float(np.max(yv)))
        ax.plot([lo, hi], [lo, hi], ls="--", color="#64748B", lw=1.0)

    if has_var:
        stat_txt = (
            f"n = {len(work)}\n"
            f"Pearson r = {r_val:.4f} (R² = {r_val**2:.4f}, P = {p_pearson:.2e})\n"
            f"Spearman ρ = {rho_val:.4f} (P = {p_spearman:.2e})"
        )
    else:
        stat_txt = f"n = {len(work)}\nConstant variable: correlation undefined"

    ax.text(
        0.04, 0.95,
        stat_txt,
        transform=ax.transAxes, va="top", ha="left", fontsize=8.3,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#CBD5E1", alpha=0.92),
    )

    ax.set_xlabel(str(opts.get("xlabel") or x_col))
    ax.set_ylabel(str(opts.get("ylabel") or y_col))
    ax.set_title(str(opts.get("title") or f"{y_col} vs. {x_col}"), pad=12)
    if len(grps) > 1:
        chart_legend(ax, opts, title=g_col, loc="lower right")
    style_axes(ax, "both")
    finish_figure(fig, opts)
    if l_col and len(work) <= 25:
        pts = [(float(r.x), float(r.y), str(r.lbl), "#0F172A") for r in work.itertuples() if r.lbl]
        place_non_overlapping_labels(ax, pts, max_labels=14)
    return fig, {
        "n": len(work),
        "pearson_r": round(float(r_val), 5) if np.isfinite(r_val) else None,
        "pearson_p": float(p_pearson) if np.isfinite(p_pearson) else None,
        "spearman_rho": round(float(rho_val), 5) if np.isfinite(rho_val) else None,
        "spearman_p": float(p_spearman) if np.isfinite(p_spearman) else None,
        "p_value": float(p_pearson) if np.isfinite(p_pearson) else None,
    }


def render_line_area(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    x_col, y_col = str(mapping["x"]), str(mapping["y"])
    g_col = str(mapping.get("group") or "")
    area_fill = bool(opts.get("area_fill", True))
    markers = bool(opts.get("markers", True))
    step = bool(opts.get("step", False))
    n50 = bool(opts.get("n50", False))

    x_raw = df[x_col].astype("string").str.strip()
    x_raw = x_raw.mask(x_raw == "")
    x_num = pd.to_numeric(x_raw, errors="coerce")
    is_num_x = bool(x_num.notna().any() and (x_raw.isna() | x_num.notna()).all())
    work = pd.DataFrame({"x": x_num if is_num_x else x_raw, "y": numeric_series(df, y_col)})
    work["g"] = df[g_col].astype(str) if (g_col and g_col in df.columns) else y_col
    work = work.dropna(subset=["x", "y"])
    if work.empty:
        raise ValueError("No valid rows for line/area plot.")
    if is_num_x and not np.isfinite(work["x"].to_numpy(dtype=float)).all():
        raise ValueError("Non-finite time points / 横坐标必须为有限数值。")

    grps = _levels(work["g"], 10)
    x_order = sorted(work["x"].unique().tolist()) if is_num_x else _levels(work["x"], 60)
    if n50 and not (is_num_x and x_order[0] <= 50 <= x_order[-1]):
        raise ValueError("N50 requires a numeric X range covering 50 / N50 需要覆盖 50 的数值横轴。")
    if not is_num_x:
        work["x"] = work["x"].map({value: i for i, value in enumerate(x_order)})
    colors = get_palette(opts, len(grps))
    # One reduction over the observed cells. A scan per x was quadratic for dense real data.
    reduced = work.groupby(["g", "x"], sort=False)["y"].agg(["mean", "sem", "count"])
    fig, ax = plt.subplots(figsize=(float(opts.get("width", 7.6)), float(opts.get("height", 4.6))))
    for gi, grp in enumerate(grps):
        summary = reduced.loc[grp].sort_index()
        xs_arr = summary.index.to_numpy(dtype=float)
        ym_arr = summary["mean"].to_numpy(dtype=float)
        ye_arr = summary["sem"].fillna(0).to_numpy(dtype=float)
        ax.plot(xs_arr, ym_arr, color=colors[gi], lw=2.1, marker="o" if markers else None, ms=5.0, label=grp,
                drawstyle="steps-post" if step else "default")
        if area_fill:
            fill_step = "post" if step else None
            if np.any(ye_arr > 0):
                ax.fill_between(xs_arr, ym_arr - ye_arr, ym_arr + ye_arr, color=colors[gi], alpha=0.18, step=fill_step)
            else:
                ax.fill_between(xs_arr, 0, ym_arr, color=colors[gi], alpha=0.14, step=fill_step)

    if n50:
        ax.axvline(50, color="#617483", lw=1.1, ls="--", zorder=1, label="N50")
    if not is_num_x:
        ax.set_xticks(np.arange(len(x_order)))
        ax.set_xticklabels(x_order)
    ax.set_xlabel(str(opts.get("xlabel") or x_col))
    ax.set_ylabel(str(opts.get("ylabel") or y_col))
    ax.set_title(str(opts.get("title") or f"{y_col} Trend Across {x_col}"), pad=12)
    if len(grps) > 1 or n50:
        chart_legend(ax, opts, title=g_col, side="right")
    style_axes(ax, "both")
    finish_figure(fig, opts)
    return fig, {"n_series": len(grps), "n_points": len(reduced), "n_x": len(x_order),
                 "n_rows": len(work), "n_omitted": len(df)-len(work)}


def _extract_ordination_matrix(
    df: pd.DataFrame, mapping: Dict[str, object], max_rows: int = 50_000
) -> Tuple[List[str], List[str], np.ndarray, int]:
    s_col = str(mapping["sample"])
    g_col = str(mapping.get("group") or "")
    feat_cols = _as_list(mapping.get("features"))
    if not feat_cols:
        feat_cols = [c for c in df.columns if c not in (s_col, g_col) and numeric_series(df, c).notna().mean() >= 0.8]
    if len(feat_cols) < 2:
        raise ValueError("Ordination requires at least 2 numeric feature columns.")
    n_input = int(len(df))
    if n_input > max_rows:
        raise ValueError(
            f"Ordination input has {n_input:,} rows exceeding the {max_rows:,}-row memory guardrail. "
            "Pre-filter or subsample explicitly before plotting."
        )
    num_df = pd.DataFrame({c: numeric_series(df, c) for c in feat_cols})
    valid_mask = num_df.notna().all(axis=1)
    if int(valid_mask.sum()) < 3:
        raise ValueError("Ordination requires at least 3 complete numeric samples (rows without missing values).")
    sub_df = df.loc[valid_mask]
    X = num_df.loc[valid_mask].to_numpy(dtype=float)
    if not np.isfinite(X).all():
        raise ValueError("Ordination requires finite features / 特征值必须是有限数。")
    samples = sub_df[s_col].astype(str).tolist()
    if len(set(samples)) != len(samples) or any(not s.strip() for s in samples):
        raise ValueError("Each sample needs a unique ID / 请核对样本标识是否缺失或重复。")
    groups = sub_df[g_col].astype(str).tolist() if (g_col and g_col in sub_df.columns) else ["All"] * len(samples)
    return samples, groups, X, n_input


def render_pca_score(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    samples, groups, X, n_input = _extract_ordination_matrix(df, mapping)
    if opts.get("scores_only"):
        return _supplied_scores(df,mapping,opts,samples,groups,X,"PCA")
    X_c = X - np.mean(X, axis=0, keepdims=True)
    if bool(opts.get("scale", True)):
        sd = np.std(X_c, axis=0, ddof=0, keepdims=True)
        sd[sd < 1e-9] = 1.0
        X_c = X_c / sd
    U, S, _ = np.linalg.svd(X_c, full_matrices=False)
    scores = U[:, :2] * S[:2]
    var = (S**2) / max(1e-12, float(np.sum(S**2))) * 100.0
    pc1_v, pc2_v = float(var[0]), float(var[1]) if len(var) > 1 else 0.0
    return _score_plot(samples,groups,scores,n_input,opts,pc1_v,pc2_v)


def _supplied_scores(df,mapping,opts,samples,groups,scores,kind):
    from phytoflow.comparative.pan_views import validate
    if len(samples)!=len(df) or scores.shape[1]!=2:
        raise ValueError("Supply exactly two complete axes / 已算得分需两列完整坐标")
    validate("pan_scores",["sample","axis1","axis2"],[[s,*v] for s,v in zip(samples,scores)])
    return _score_plot(samples,groups,scores,len(df),opts,None,None,kind)


def _score_plot(samples,groups,scores,n_input,opts,pc1_v,pc2_v,kind="PCA"):

    # Render ALL groups so plotted point count ALWAYS equals fitted sample count
    grps = list(dict.fromkeys(groups))
    colors = get_palette(opts, len(grps))
    fig, ax = plt.subplots(figsize=(float(opts.get("width", 7.0)), float(opts.get("height", 5.2))))
    ax.axhline(0, color="#CBD5E1", ls="--", lw=0.9)
    ax.axvline(0, color="#CBD5E1", ls="--", lw=0.9)

    label_pts = []
    n_visible = 0
    ellipse_r = float(np.sqrt(stats.chi2.ppf(0.95, df=2)))
    for gi, grp in enumerate(grps):
        mask = np.array([g == grp for g in groups])
        px, py = scores[mask, 0], scores[mask, 1]
        n_visible += int(mask.sum())
        ax.scatter(px, py, s=54 if len(samples) <= 200 else 28, color=colors[gi], edgecolors="white", lw=0.7, alpha=0.90, label=f"{grp} (n={int(mask.sum())})", zorder=4)
        if bool(opts.get("ellipse", True)) and mask.sum() >= 3:
            draw_confidence_ellipse(ax, px, py, colors[gi], confidence=0.95)
        for s_name, x1, y1 in zip([samples[i] for i in np.where(mask)[0]], px, py):
            label_pts.append((float(x1), float(y1), s_name, colors[gi]))

    ax.margins(x=.15, y=.14)

    supplied=pc1_v is None
    ax.set_xlabel(str(opts.get("xlabel") or (kind+" 1" if supplied else f"PC1 ({pc1_v:.1f}%)")))
    ax.set_ylabel(str(opts.get("ylabel") or (kind+" 2" if supplied else f"PC2 ({pc2_v:.1f}%)")))
    ax.set_title(str(opts.get("title") or (kind+" · Supplied scores" if supplied else "Principal Component Analysis (PCA)")), pad=12)
    if len(grps) > 1:
        chart_legend(ax, opts, side="right", fontsize=7.8 if len(grps) > 10 else 8.5)
    style_axes(ax, "both")
    finish_figure(fig, opts)
    if bool(opts.get("show_labels", True)) and len(samples) <= 36:
        place_non_overlapping_labels(ax, label_pts, fontsize=7.6, max_labels=36)
    return fig, {
        "n_input": n_input,
        "n_samples": len(samples),
        "n_visible": n_visible,
        "n_groups": len(grps),
        **({"supplied_scores":kind} if supplied else {"pc1_pct":round(pc1_v,2),"pc2_pct":round(pc2_v,2)}),
        "ellipse_radius_95": round(ellipse_r, 4),
    }


def render_pcoa_plot(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    samples, groups, X, n_input = _extract_ordination_matrix(df, mapping, max_rows=3_000)
    if opts.get("scores_only"):
        return _supplied_scores(df,mapping,opts,samples,groups,X,"PCoA")
    metric = str(opts.get("metric", "braycurtis"))
    if metric == "braycurtis" and np.any(X < 0):
        raise ValueError(
            "Bray-Curtis distance requires non-negative values (detected negative entries). "
            "Select Euclidean or Correlation distance instead of silently shifting data."
        )
    dist_vec = pdist(X, metric=metric)
    if not np.all(np.isfinite(dist_vec)):
        raise ValueError(
            f"Undefined (NaN/Inf) pairwise '{metric}' distances detected (e.g., all-zero samples for Bray-Curtis or constant samples for Correlation). "
            "Remove empty/constant rows or select Euclidean distance."
        )
    dist_mat = squareform(dist_vec)

    # Classical Multidimensional Scaling (PCoA) via double-centering
    n = dist_mat.shape[0]
    A = -0.5 * (dist_mat**2)
    H = np.eye(n) - np.ones((n, n)) / n
    B = H @ A @ H
    eigvals, eigvecs = np.linalg.eigh(B)
    order = np.argsort(eigvals)[::-1]
    eigvals, eigvecs = eigvals[order], eigvecs[:, order]
    pos_vals = np.maximum(eigvals, 0.0)
    neg_sum = float(np.sum(np.abs(eigvals[eigvals < 0.0])))
    pos_sum = float(np.sum(pos_vals))
    neg_eig_fraction = round(neg_sum / max(1e-12, pos_sum + neg_sum), 4)
    tot = max(1e-12, pos_sum)
    if not pos_sum:
        raise ValueError("All pairwise distances are zero / 样本间距离全为零。")
    coords = eigvecs[:, :2] * np.sqrt(pos_vals[:2])
    v1, v2 = float(pos_vals[0] / tot * 100.0), float(pos_vals[1] / tot * 100.0)

    grps = list(dict.fromkeys(groups))
    colors = get_palette(opts, len(grps))
    fig, ax = plt.subplots(figsize=(float(opts.get("width", 7.0)), float(opts.get("height", 5.2))))
    ax.axhline(0, color="#CBD5E1", ls="--", lw=0.9)
    ax.axvline(0, color="#CBD5E1", ls="--", lw=0.9)

    label_pts = []
    n_visible = 0
    for gi, grp in enumerate(grps):
        mask = np.array([g == grp for g in groups])
        px, py = coords[mask, 0], coords[mask, 1]
        n_visible += int(mask.sum())
        ax.scatter(px, py, s=54 if len(samples) <= 200 else 28, color=colors[gi], edgecolors="white", lw=0.7, alpha=0.90, label=f"{grp} (n={int(mask.sum())})", zorder=4)
        if bool(opts.get("ellipse", True)) and mask.sum() >= 3:
            draw_confidence_ellipse(ax, px, py, colors[gi], confidence=0.95)
        for s_name, x1, y1 in zip([samples[i] for i in np.where(mask)[0]], px, py):
            label_pts.append((float(x1), float(y1), s_name, colors[gi]))

    ax.margins(x=.15, y=.14)

    ax.set_xlabel(str(opts.get("xlabel") or f"PCoA1 ({v1:.1f}%)"))
    ax.set_ylabel(str(opts.get("ylabel") or f"PCoA2 ({v2:.1f}%)"))
    ax.set_title(str(opts.get("title") or f"PCoA Ordination ({metric})"), pad=12)
    if len(grps) > 1:
        chart_legend(ax, opts, side="right", fontsize=7.8 if len(grps) > 10 else 8.5)
    style_axes(ax, "both")
    finish_figure(fig, opts)
    if bool(opts.get("show_labels", True)) and len(samples) <= 36:
        place_non_overlapping_labels(ax, label_pts, fontsize=7.6, max_labels=36)
    return fig, {
        "n_input": n_input,
        "n_samples": len(samples),
        "n_visible": n_visible,
        "n_groups": len(grps),
        "pcoa1_pct": round(v1, 2),
        "pcoa2_pct": round(v2, 2),
        "neg_eig_fraction": neg_eig_fraction,
    }


BASIC_RENDERERS = {
    "grouped_bar": render_grouped_bar,
    "stacked_bar": render_stacked_bar,
    "pie_donut": render_pie_donut,
    "radar_chart": render_radar_chart,
    "hist_kde": render_hist_kde,
    "box_jitter": render_box_jitter,
    "violin_box": render_violin_box,
    "raincloud": render_raincloud,
    "scatter_reg": render_scatter_reg,
    "line_area": render_line_area,
    "pca_score": render_pca_score,
    "pcoa_plot": render_pcoa_plot,
}
