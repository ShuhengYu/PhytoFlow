"""Publication-grade Matplotlib renderers for Advanced Charts (5): Corr Heatmap, Clustered Heatmap, Venn/Petal, UpSet, Sankey."""

from __future__ import annotations

from collections import defaultdict
from itertools import combinations
from typing import Dict, List, Set, Tuple

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Ellipse, PathPatch, Rectangle
from matplotlib.path import Path as MplPath
from scipy import stats
from scipy.cluster.hierarchy import dendrogram, leaves_list, linkage

from phytoflow.charts.io_parser import numeric_series
from phytoflow.charts.style import (
    chart_colorbar, contrast_ink, correlation_label, finish_figure, get_cmap, get_palette, pval_to_stars, style_axes,
)

MAX_CLUSTER_ROWS = 200
MAX_CLUSTER_COLS = 80


def _as_list(val: object) -> List[str]:
    if isinstance(val, list):
        return [str(v) for v in val if str(v).strip()]
    if isinstance(val, str) and val.strip():
        return [v.strip() for v in val.split(",") if v.strip()]
    return []


def _matrix_artist(ax, matrix, cmap, vmin, vmax, aspect, *, vector=False):
    """Editable vector cells for ordinary plates, bounded rasters for dense matrices."""
    if not vector and matrix.size > 4096:
        return ax.imshow(matrix, aspect=aspect, cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest")
    height, width = matrix.shape
    artist = ax.pcolormesh(np.arange(width+1)-.5, np.arange(height+1)-.5, matrix, shading="flat",
                           cmap=cmap, vmin=vmin, vmax=vmax, edgecolors="face", linewidth=.12, rasterized=False)
    ax.set(xlim=(-.5, width-.5), ylim=(height-.5, -.5), aspect=aspect)
    return artist


def render_corr_heatmap(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    cols = _as_list(mapping.get("features"))
    if not cols:
        cols = [c for c in df.columns if numeric_series(df, c).notna().mean() >= 0.8]
    if len(cols) > 35 or len(cols) != len(set(cols)):
        raise ValueError("Choose up to 35 distinct variables / 相关热图请选取至多 35 个不同变量")
    if len(cols) < 2:
        raise ValueError("Correlation heatmap requires at least 2 numeric columns.")

    mat_df = pd.DataFrame({c: numeric_series(df, c) for c in cols}).replace([np.inf, -np.inf], np.nan).dropna()
    if len(mat_df) < 3:
        raise ValueError("Correlation heatmap requires at least 3 complete numeric rows.")

    method = str(opts.get("method", "pearson"))
    triangle = str(opts.get("triangle", "full"))
    show_stars = bool(opts.get("show_stars", True))
    show_values = bool(opts.get("show_values", True))

    k = len(cols)
    r_mat = np.ones((k, k), dtype=float)
    p_mat = np.zeros((k, k), dtype=float)
    const_flags = [bool(np.std(mat_df.iloc[:, idx].to_numpy(dtype=float)) < 1e-12) for idx in range(k)]
    for i in range(k):
        if const_flags[i]:
            r_mat[i, i] = np.nan
            p_mat[i, i] = np.nan
        for j in range(i + 1, k):
            a = mat_df.iloc[:, i].to_numpy(dtype=float)
            b = mat_df.iloc[:, j].to_numpy(dtype=float)
            if const_flags[i] or const_flags[j]:
                rv, pv = np.nan, np.nan
            elif method == "spearman":
                rv, pv = stats.spearmanr(a, b)
            else:
                rv, pv = stats.pearsonr(a, b)
            r_mat[i, j] = r_mat[j, i] = float(rv)
            p_mat[i, j] = p_mat[j, i] = float(pv)

    # Old recipes without p_adjust used unadjusted two-sided P values.
    adjustment = opts.get("p_adjust", "raw")
    if adjustment not in ("raw", "bh"):
        raise ValueError("Choose raw or BH-adjusted P / 请选择原始或 BH 校正的 P 值")
    i0, j0 = np.where(np.triu(np.isfinite(p_mat), 1))
    if adjustment == "bh" and len(i0):
        q = stats.false_discovery_control(np.clip(p_mat[i0, j0], 0., 1.), method="bh")
        p_mat[i0, j0] = p_mat[j0, i0] = q

    plot_mat = r_mat.copy()
    mask = np.zeros((k, k), dtype=bool)
    if triangle == "lower":
        mask = np.triu(np.ones((k, k), dtype=bool), k=1)
    elif triangle == "upper":
        mask = np.tril(np.ones((k, k), dtype=bool), k=-1)
    plot_mat[mask] = np.nan

    # Undefined (constant-variance) cells show neutral light gray; masked triangle cells are painted white
    cmap = plt.get_cmap(get_cmap(opts, diverging=True)).with_extremes(bad="#E2E8F0")

    fig, ax = plt.subplots(figsize=(float(opts.get("width", 7.2)), float(opts.get("height", 6.2))))
    im = _matrix_artist(ax, plot_mat, cmap, -1.0, 1.0, "equal")
    for i in range(k):
        for j in range(k):
            if mask[i, j]:
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1.0, 1.0, facecolor="white", edgecolor="none", zorder=2))
    ax.set_xticks(np.arange(k))
    ax.set_yticks(np.arange(k))
    ax.set_xticklabels(cols, fontsize=max(7.0, 9.2 - k * 0.08))
    ax.set_yticklabels(cols, fontsize=max(7.0, 9.2 - k * 0.08))

    # Crisp white cell borders
    ax.set_xticks(np.arange(-0.5, k, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, k, 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=1.1)
    ax.tick_params(which="minor", bottom=False, left=False)

    if k <= 16 and (show_values or show_stars):
        fs = max(6.2, 8.8 - k * 0.16)
        for i in range(k):
            for j in range(k):
                if mask[i, j]:
                    continue
                rv = r_mat[i, j]
                if not np.isfinite(rv):
                    ax.text(j, i, "NA", ha="center", va="center", fontsize=fs, color="#64748B")
                    continue
                txt_col = contrast_ink(cmap((rv + 1) / 2))
                if i == j:
                    lbl = "1.00" if show_values else ""
                else:
                    st = pval_to_stars(p_mat[i, j]) if (show_stars and np.isfinite(p_mat[i, j])) else ""
                    st = "" if st == "ns" else st
                    num = correlation_label(rv)
                    lbl = f"{num}\n{st}".strip() if show_values else st
                if lbl:
                    ax.text(j, i, lbl, ha="center", va="center", fontsize=fs, color=txt_col, fontweight="bold" if "*" in lbl else "normal")

    cbar = chart_colorbar(fig, opts, im, ax=ax, fraction=0.042, pad=0.03)
    if cbar.solids is not None:
        cbar.solids.set_rasterized(False)
    cbar.set_label("Spearman ρ" if method == "spearman" else "Pearson r", fontweight="bold")
    ax.set_title(str(opts.get("title") or f"Correlation Matrix ({method.title()})"), pad=12)
    note = f"Complete rows: {len(mat_df)}/{len(df)}"
    if show_stars and k <= 16:
        note += f"  ·  {'BH-adjusted' if adjustment == 'bh' else 'Raw'} P ({len(i0)} pairs)  ·  * < .05, ** < .01, *** < .001, **** < .0001"
    ax.set_xlabel(note, fontsize=7.2, labelpad=10)
    finish_figure(fig, opts)
    return fig, {"n_vars": k, "n_obs": len(mat_df), "n_omitted": len(df)-len(mat_df),
                 "n_pairs": len(i0), "p_adjust": adjustment}


def render_cluster_heatmap(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    id_col = str(mapping["row_id"])
    val_cols = _as_list(mapping.get("values"))
    if not val_cols:
        val_cols = [c for c in df.columns if c != id_col and numeric_series(df, c).notna().mean() >= 0.8]
    ordered=opts.get("preset")=="distance"
    if ordered:
        from phytoflow.comparative.pan_views import validate
        if len(df)>200 or len(val_cols)>200 or opts.get("cluster_rows") or opts.get("cluster_cols"):
            raise ValueError("Ordered distance requires ≤200 materials and both clustering switches off / 有序距离矩阵最多 200 份材料，请关闭行列再聚类")
        validate("pan_distances",["material",*val_cols],df[[id_col,*val_cols]].values.tolist())
    elif len(val_cols) > MAX_CLUSTER_COLS:
        raise ValueError(f"Select up to {MAX_CLUSTER_COLS} columns / 聚类热图最多显示 {MAX_CLUSTER_COLS} 列，请明确选择样本")
    if len(set(val_cols)) != len(val_cols) or id_col in val_cols:
        raise ValueError("Choose distinct matrix columns apart from row ID / 样本列不能重复或包含行名称列")
    if len(val_cols) < 2:
        raise ValueError("Clustered heatmap requires at least 2 numeric matrix columns.")

    raw_mat = np.column_stack([numeric_series(df, c).to_numpy(dtype=float, na_value=np.nan) for c in val_cols])
    missing = ~np.isfinite(raw_mat)
    if missing.any():
        i, j = np.unravel_index(missing.argmax(), missing.shape)
        raise ValueError(f"Missing or invalid values: {int(missing.sum())}. Data row {i+1}, column {val_cols[j][:100]}. "
                         "Address missing values before clustering / 请先处理缺失或无效值，不会自动补零")
    if opts.get("preset") == "log2_zscore" and (raw_mat < 0).any():
        raise ValueError("log2(x+1) needs nonnegative input / 数据有负值。已变换的表达量可用行 Z 分数")
    row_labels = df[id_col].astype(str).tolist()
    if any(not s.strip() for s in row_labels) or len(set(row_labels)) != len(row_labels):
        raise ValueError("Matrix rows need distinct, non-empty labels / 矩阵行名不能为空或重复。")

    note = ""
    if raw_mat.shape[0] > MAX_CLUSTER_ROWS:
        variances = np.var(raw_mat, axis=1)
        top_idx = np.argsort(-variances, kind="stable")[:MAX_CLUSTER_ROWS]
        raw_mat = raw_mat[top_idx]
        row_labels = [row_labels[i] for i in top_idx]
        note = f"Top {MAX_CLUSTER_ROWS} high-variance rows displayed"

    preset = str(opts.get("preset", "row_zscore"))
    if preset not in {"raw_counts", "log2_zscore", "row_zscore","distance"}:
        raise ValueError("Unknown scaling preset / 未识别的标准化选项，请明确选择变换方法。")
    # Keep unclipped `cluster_mat` for dendrogram linkage so visual color-scale clipping NEVER alters clustering!
    if preset == "log2_zscore":
        base = np.log2(raw_mat + 1.0)
        sd = np.std(base, axis=1, keepdims=True)
        sd[sd < 1e-9] = 1.0
        cluster_mat = (base - np.mean(base, axis=1, keepdims=True)) / sd
        display_mat = np.clip(cluster_mat, -2.5, 2.5)
        cbar_lbl, diverging, vmin, vmax = "Row Z-score (log2)", True, -2.5, 2.5
    elif preset in {"raw_counts","distance"}:
        cluster_mat = raw_mat.copy()
        display_mat = raw_mat.copy()
        cbar_lbl, diverging = "Distance" if ordered else "Value / Count", False
        vmin, vmax = float(np.min(display_mat)), float(np.max(display_mat))
        if vmin < 0:
            vmax = max(-vmin, vmax)
            vmin, diverging, cbar_lbl = -vmax, True, "Value (unscaled)"
        elif vmax <= vmin:
            vmax = vmin + 1.0
    else:
        sd = np.std(raw_mat, axis=1, keepdims=True)
        sd[sd < 1e-9] = 1.0
        cluster_mat = (raw_mat - np.mean(raw_mat, axis=1, keepdims=True)) / sd
        display_mat = np.clip(cluster_mat, -2.5, 2.5)
        cbar_lbl, diverging, vmin, vmax = "Row Z-score", True, -2.5, 2.5

    cluster_rows = not ordered and bool(opts.get("cluster_rows", True)) and cluster_mat.shape[0] >= 3
    cluster_cols = not ordered and bool(opts.get("cluster_cols", True)) and cluster_mat.shape[1] >= 3

    row_Z = linkage(cluster_mat, method="average", metric="euclidean") if cluster_rows else None
    col_Z = linkage(cluster_mat.T, method="average", metric="euclidean") if cluster_cols else None
    row_order = leaves_list(row_Z) if row_Z is not None else np.arange(cluster_mat.shape[0])
    col_order = leaves_list(col_Z) if col_Z is not None else np.arange(cluster_mat.shape[1])

    mat_ord = display_mat[np.ix_(row_order, col_order)]
    actual = cluster_mat[np.ix_(row_order, col_order)]
    row_labels_ord = [row_labels[i] for i in row_order]
    col_labels_ord = [val_cols[i] for i in col_order]

    fig = plt.figure(figsize=(float(opts.get("width", 8.8)), float(opts.get("height", 6.6))))
    has_row_labels = ordered or len(row_labels_ord) <= 45
    gs = gridspec.GridSpec(
        2, 4,
        width_ratios=[1.15 if cluster_rows else 0.05, 5.8, 1.55 if has_row_labels else 0.12, 0.34],
        height_ratios=[1.05 if cluster_cols else 0.05, 5.8],
        wspace=0.04,
        hspace=0.04,
    )

    if cluster_cols and col_Z is not None:
        ax_col_d = fig.add_subplot(gs[0, 1])
        dendrogram(col_Z, ax=ax_col_d, orientation="top", color_threshold=0, above_threshold_color="#334155", no_labels=True)
        ax_col_d.axis("off")

    if cluster_rows and row_Z is not None:
        ax_row_d = fig.add_subplot(gs[1, 0])
        dendrogram(row_Z, ax=ax_row_d, orientation="left", color_threshold=0, above_threshold_color="#334155", no_labels=True)
        ax_row_d.invert_yaxis()
        ax_row_d.axis("off")

    ax_hm = fig.add_subplot(gs[1, 1])
    cmap = get_cmap(opts, diverging=diverging)
    im = _matrix_artist(ax_hm, mat_ord, cmap, vmin, vmax, "auto", vector=ordered)
    pitch = max(1,int(np.ceil(len(col_labels_ord)/90))) if ordered else 1
    ax_hm.set_xticks(np.arange(0,len(col_labels_ord),pitch))
    ax_hm.set_xticklabels(col_labels_ord[::pitch],
                          fontsize=max(7.0, 9.0 - len(col_labels_ord) * 0.08))
    if has_row_labels:
        ax_hm.set_yticks(np.arange(0,len(row_labels_ord),pitch))
        ax_hm.set_yticklabels(row_labels_ord[::pitch], fontsize=max(6.4, 8.6 - len(row_labels_ord) * 0.06))
        ax_hm.yaxis.tick_right()
    else:
        ax_hm.set_yticks([])

    if bool(opts.get("show_numbers", False)) and mat_ord.shape[0] <= 25 and mat_ord.shape[1] <= 18:
        color_map = plt.get_cmap(cmap)
        for i in range(mat_ord.shape[0]):
            for j in range(mat_ord.shape[1]):
                # Display limits apply only to color. Preserve extreme and near-zero values in labels.
                v = actual[i, j]
                tc = contrast_ink(color_map((mat_ord[i, j]-vmin)/(vmax-vmin)))
                txt = f"{v:.3g}" if preset in {"raw_counts","distance"} or 0 < abs(v) < .05 else f"{v:.1f}"
                ax_hm.text(j, i, txt, ha="center", va="center", fontsize=6.6, color=tc)

    ax_cb = fig.add_subplot(gs[1, 3])
    cbar = chart_colorbar(fig, opts, im, cax=ax_cb)
    if cbar.solids is not None:
        cbar.solids.set_rasterized(False)
    cbar.set_label(cbar_lbl, fontweight="bold", fontsize=8.8)

    title_str = str(opts.get("title") or "Hierarchical Clustered Heatmap")
    if pitch>1:
        note=f"Axis labels every {pitch} materials, all distances shown"
    if note:
        title_str = f"{title_str} ({note})"
    fig.suptitle(title_str, fontsize=11.5, fontweight="bold", y=0.98)
    fig.subplots_adjust(left=0.04, right=0.92, top=0.91, bottom=0.17)
    if has_row_labels:
        # Labels with long locus names must not run into the scale bar. All
        # export formats use tight bounds, so the legend can move independently.
        renderer = fig.canvas.get_renderer()
        stop = max(t.get_window_extent(renderer).x1 for t in ax_hm.get_yticklabels())
        edge = (stop + fig.dpi * .16) / fig.bbox.width
        pos = ax_cb.get_position()
        if pos.x0 < edge:
            ax_cb.set_position([edge, pos.y0, pos.width, pos.height])
    finish_figure(fig, opts, tight=False)
    return fig, {"rows": int(mat_ord.shape[0]), "cols": int(mat_ord.shape[1]), "note": note,
                 "preset": preset, "n_input": len(df), "n_omitted": len(df) - len(mat_ord),
                 "clipped_colors": int(np.count_nonzero(actual != mat_ord))}


def _extract_sets(df: pd.DataFrame, cols: List[str]) -> Dict[str, Set[str]]:
    if not cols:
        cols = list(df.columns)
    if len(cols) > 8 or len(set(cols)) != len(cols):
        raise ValueError("Select up to 8 distinct sets / 请明确选择至多 8 个不同集合。")
    sets: Dict[str, Set[str]] = {}
    for c in cols:
        if c not in df.columns:
            continue
        vals = {str(v).strip() for v in df[c].dropna().tolist() if str(v).strip() and str(v).strip().lower() != "nan"}
        if vals:
            sets[c] = vals
    if len(sets) < 2:
        raise ValueError("Set diagrams require at least 2 non-empty set columns.")
    return sets


def render_venn_petal(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    sets = _extract_sets(df, _as_list(mapping.get("sets")))
    names = list(sets.keys())
    n_sets = len(names)
    force_petal = bool(opts.get("force_petal", False))
    colors = get_palette(opts, n_sets)

    fig, ax = plt.subplots(figsize=(float(opts.get("width", 7.0)), float(opts.get("height", 5.8))))
    ax.set_aspect("equal")
    ax.axis("off")

    def exclusive_count(inc: Tuple[int, ...]) -> int:
        res = set.intersection(*(sets[names[i]] for i in inc))
        for j in range(n_sets):
            if j not in inc:
                res = res - sets[names[j]]
        return len(res)

    if n_sets == 2 and not force_petal:
        c0, c1 = (-0.62, 0.0), (0.62, 0.0)
        for center, col, nm in zip((c0, c1), colors, names):
            ax.add_patch(Circle(center, 1.05, facecolor=col, alpha=0.30, edgecolor=col, lw=2.0))
        ax.text(-1.12, 0.0, str(exclusive_count((0,))), ha="center", va="center", fontsize=14, fontweight="bold")
        ax.text(1.12, 0.0, str(exclusive_count((1,))), ha="center", va="center", fontsize=14, fontweight="bold")
        ax.text(0.0, 0.0, str(exclusive_count((0, 1))), ha="center", va="center", fontsize=15, fontweight="bold", color="#0F172A")
        ax.text(-0.9, 1.22, f"{names[0]}\n(n={len(sets[names[0]])})", ha="center", va="bottom", fontsize=10, fontweight="bold", color=colors[0])
        ax.text(0.9, 1.22, f"{names[1]}\n(n={len(sets[names[1]])})", ha="center", va="bottom", fontsize=10, fontweight="bold", color=colors[1])
        ax.set_xlim(-2.0, 2.0)
        ax.set_ylim(-1.45, 1.65)
    elif n_sets == 3 and not force_petal:
        centers = [(-0.58, 0.35), (0.58, 0.35), (0.0, -0.55)]
        for center, col in zip(centers, colors):
            ax.add_patch(Circle(center, 1.0, facecolor=col, alpha=0.28, edgecolor=col, lw=2.0))
        coords = {
            (0,): (-0.98, 0.56), (1,): (0.98, 0.56), (2,): (0.0, -1.05),
            (0, 1): (0.0, 0.62), (0, 2): (-0.54, -0.28), (1, 2): (0.54, -0.28),
            (0, 1, 2): (0.0, 0.04),
        }
        for key, (tx, ty) in coords.items():
            ax.text(tx, ty, str(exclusive_count(key)), ha="center", va="center", fontsize=12 if len(key) < 3 else 13, fontweight="bold", color="#0F172A")
        ax.text(-1.2, 1.48, f"{names[0]} (n={len(sets[names[0]])})", ha="center", fontsize=9.5, fontweight="bold", color=colors[0])
        ax.text(1.2, 1.48, f"{names[1]} (n={len(sets[names[1]])})", ha="center", fontsize=9.5, fontweight="bold", color=colors[1])
        ax.text(0.0, -1.75, f"{names[2]} (n={len(sets[names[2]])})", ha="center", fontsize=9.5, fontweight="bold", color=colors[2])
        ax.set_xlim(-2.05, 2.05)
        ax.set_ylim(-2.0, 1.8)
    elif n_sets == 4 and not force_petal:
        specs4 = [
            ((-0.55, -0.10), 2.55, 1.25, -42),
            ((-0.18, 0.25), 2.55, 1.25, -42),
            ((0.18, 0.25), 2.55, 1.25, 42),
            ((0.55, -0.10), 2.55, 1.25, 42),
        ]
        for (xy, w, h, ang), col in zip(specs4, colors):
            ax.add_patch(Ellipse(xy, w, h, angle=ang, facecolor=col, alpha=0.25, edgecolor=col, lw=1.8))
        pos4 = {
            (0,): (-1.28, 0.35), (1,): (-0.55, 1.02), (2,): (0.55, 1.02), (3,): (1.28, 0.35),
            (0, 1): (-0.82, 0.56), (1, 2): (0.0, 0.68), (2, 3): (0.82, 0.56),
            (0, 2): (-0.58, -0.42), (1, 3): (0.58, -0.42), (0, 3): (0.0, -0.92),
            (0, 1, 2): (-0.34, 0.26), (1, 2, 3): (0.34, 0.26), (0, 1, 3): (0.28, -0.48), (0, 2, 3): (-0.28, -0.48),
            (0, 1, 2, 3): (0.0, -0.14),
        }
        for key, (tx, ty) in pos4.items():
            ax.text(tx, ty, str(exclusive_count(key)), ha="center", va="center", fontsize=9.8 if len(key) < 4 else 11.5, fontweight="bold", color="#0F172A")
        lbl_pos = [(-1.55, 1.15), (-0.75, 1.55), (0.75, 1.55), (1.55, 1.15)]
        for nm, (lx, ly), col in zip(names, lbl_pos, colors):
            ax.text(lx, ly, f"{nm}\n(n={len(sets[nm])})", ha="center", va="center", fontsize=8.8, fontweight="bold", color=col)
        ax.set_xlim(-2.2, 2.2)
        ax.set_ylim(-1.5, 1.95)
    else:
        # Floral Petal Diagram for 5+ sets (or forced petal)
        core = set.intersection(*sets.values())
        angles = np.linspace(0, 2 * np.pi, n_sets, endpoint=False)
        for idx, (ang, nm, col) in enumerate(zip(angles, names, colors)):
            cx, cy = 1.05 * np.cos(ang), 1.05 * np.sin(ang)
            ax.add_patch(Ellipse((cx, cy), 1.55, 0.72, angle=float(np.degrees(ang)), facecolor=col, alpha=0.34, edgecolor=col, lw=1.6))
            uniq = len(sets[nm] - set.union(*(sets[o] for o in names if o != nm)))
            ax.text(1.22 * np.cos(ang), 1.22 * np.sin(ang), str(uniq), ha="center", va="center", fontsize=10.5, fontweight="bold", color="#0F172A")
            lx, ly = 2.02 * np.cos(ang), 2.02 * np.sin(ang)
            ax.text(lx, ly, f"{nm}\n(n={len(sets[nm])})", ha="center", va="center", fontsize=8.5, fontweight="bold", color=col)
        ax.add_patch(Circle((0, 0), 0.56, facecolor="white", edgecolor="#0F172A", lw=1.8, zorder=5))
        ax.text(0, 0.08, str(len(core)), ha="center", va="center", fontsize=14, fontweight="bold", color="#0F172A", zorder=6)
        ax.text(0, -0.18, "Core", ha="center", va="center", fontsize=8.5, color="#475569", zorder=6)
        ax.set_xlim(-2.65, 2.65)
        ax.set_ylim(-2.55, 2.55)

    ax.set_title(str(opts.get("title") or ("Petal Set Diagram" if (n_sets >= 5 or force_petal) else f"{n_sets}-Set Venn Diagram")), pad=10)
    finish_figure(fig, opts)
    return fig, {"n_sets": n_sets, "core_shared": len(set.intersection(*sets.values()))}


def render_upset_plot(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    max_inter = max(4, min(int(opts.get("max_intersections", 15)), 30))
    min_size = max(1, int(opts.get("min_size", 1)))
    cols=_as_list(mapping.get("sets"))
    mask_counts: Dict[int, int] = defaultdict(int)
    if opts.get("patterns"):
        from phytoflow.comparative.pan_views import validate
        if len(df)>200 or cols!=list(df.columns):
            raise ValueError("Use all pattern columns in order / 转入全部组合列并保留原顺序")
        weights,binary=validate("pan_intersections",cols,df.values.tolist())
        names=cols[1:]
        for count,row in zip(weights,binary):
            mask_counts[sum(1<<i for i,v in enumerate(row) if v)]=count
        set_sizes=(np.asarray(weights)@binary).tolist()
    else:
        sets = _extract_sets(df,cols)
        names = list(sets.keys())
        membership: Dict[str, int] = defaultdict(int)
        for bit, nm in enumerate(names):
            for item in sets[nm]:
                membership[item] |= 1 << bit
        for m in membership.values():
            mask_counts[m] += 1
        set_sizes = [len(sets[nm]) for nm in names]
    n_sets = len(names)

    ranked = [(m, c) for m, c in mask_counts.items() if c >= min_size]
    # For equal size and degree, preserve the first participating input
    # column, then break residual ties by mask before applying the cutoff.
    # The traversal order of set members varies between Python processes.
    if opts.get("patterns"):
        ranked.sort(key=lambda x:-x[1])
    else:
        ranked.sort(key=lambda x: (-x[1], -bin(x[0]).count("1"), x[0] & -x[0], x[0]))
    ranked = ranked[:max_inter]
    if not ranked:
        raise ValueError("No intersections meet the minimum size threshold.")

    colors = get_palette(opts, n_sets)
    primary_col = colors[0]

    fig = plt.figure(figsize=(float(opts.get("width", 9.0)), float(opts.get("height", 5.8))))
    weighted=bool(opts.get("patterns"))
    # A transferred accession panel can contain many more rows than a set-list figure.
    row_space=min(11.,max(2.2,n_sets*.126)) if weighted else 2.2
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.8, 5.2], height_ratios=[3.2, row_space], wspace=0.06, hspace=0.08)
    pitch=fig.get_figheight()*72*.77*row_space/(3.2+row_space)/n_sets
    dot=min(8.,max(1.5,pitch*.72)) if weighted else 8.
    density=max(1,int(np.ceil(8/max(pitch,.1)))) if weighted else 1

    # Top-right: Intersection size bars
    ax_top = fig.add_subplot(gs[0, 1])
    xs = np.arange(len(ranked))
    counts = [c for _, c in ranked]
    ax_top.bar(xs, counts, width=0.62, color=primary_col, edgecolor="white", lw=0.7)
    for x, c in zip(xs, counts):
        ax_top.text(x, c + max(counts) * 0.025, str(c), ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#0F172A")
    ax_top.set_xlim(-0.6, len(ranked) - 0.4)
    ax_top.set_ylim(0, max(counts) * 1.18)
    ax_top.set_xticks([])
    ax_top.set_ylabel("Intersection Size", fontweight="bold")
    style_axes(ax_top, "y")

    # Bottom-left: Set size horizontal bars
    ax_left = fig.add_subplot(gs[1, 0])
    ys = np.arange(n_sets)
    ax_left.barh(ys, set_sizes, height=0.58, color=colors[:n_sets], alpha=0.85, edgecolor="white")
    for y, sz in zip(ys[::density], set_sizes[::density]):
        ax_left.text(sz + max(set_sizes) * 0.04, y, str(sz), ha="right", va="center", fontsize=8.0, color="#334155")
    ax_left.set_xlim(max(set_sizes) * 1.34, 0)
    ax_left.set_ylim(n_sets - 0.5, -0.5)
    ax_left.set_yticks([])
    ax_left.set_xlabel("Groups in supplied patterns" if weighted else "Set Size", fontweight="bold")
    ax_left.spines["top"].set_visible(False)
    ax_left.spines["left"].set_visible(False)

    # Bottom-right: Dot matrix + connecting lines
    ax_mat = fig.add_subplot(gs[1, 1])
    for y in ys:
        if y % 2 == 0:
            ax_mat.axhspan(y - 0.45, y + 0.45, color="#F8FAFC", zorder=0)
    for xi, (mask, _) in enumerate(ranked):
        active = [bit for bit in range(n_sets) if mask & (1 << bit)]
        inactive = [bit for bit in range(n_sets) if not (mask & (1 << bit))]
        if len(active) >= 2:
            ax_mat.plot([xi, xi], [min(active), max(active)], color="#0F172A", lw=dot*.25, zorder=2)
        ax_mat.scatter(np.full(len(inactive), xi), inactive, s=dot**2*.75, color="#E2E8F0", zorder=3,linewidths=0)
        ax_mat.scatter(np.full(len(active), xi), active, s=dot**2, color="#0F172A", zorder=4,linewidths=0)

    ax_mat.set_xlim(-0.6, len(ranked) - 0.4)
    ax_mat.set_ylim(n_sets - 0.5, -0.5)
    ax_mat.set_yticks(ys[::density])
    ax_mat.set_yticklabels(names[::density], fontsize=8.8, fontweight="bold")
    ax_mat.yaxis.tick_right()
    ax_mat.set_xticks([])
    for sp in ("top", "right", "bottom", "left"):
        ax_mat.spines[sp].set_visible(False)

    title=str(opts.get("title") or f"UpSet Multi-Set Intersection ({n_sets} Sets)")
    if density>1:
        title+=f" · labels every {density} rows"
    fig.suptitle(title, fontsize=11.8, fontweight="bold", y=0.97)
    fig.subplots_adjust(left=0.06, right=0.86, top=0.90, bottom=0.10)
    finish_figure(fig, opts, tight=False)
    return fig, {"n_sets": n_sets, "n_intersections": len(ranked)}


def render_sankey_alluvial(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    s_col, t_col, v_col = str(mapping["source"]), str(mapping["target"]), str(mapping["value"])
    work = pd.DataFrame({
        "s": df[s_col].astype(str),
        "t": df[t_col].astype(str),
        "v": numeric_series(df, v_col),
    }).dropna(subset=["v"])
    work = work[work["v"] > 0].groupby(["s", "t"], as_index=False, sort=False)["v"].sum()
    if work.empty:
        raise ValueError("Sankey diagram requires positive flow weights.")

    # Assign nodes to topological columns (supports 2-stage or 3+ stage flow chains!)
    all_nodes = list(dict.fromkeys(work["s"].tolist() + work["t"].tolist()))
    parents: Dict[str, Set[str]] = defaultdict(set)
    for r in work.itertuples():
        parents[r.t].add(r.s)

    layer: Dict[str, int] = {}
    for nd in all_nodes:
        layer[nd] = 0
    for _ in range(len(all_nodes)):
        changed = False
        for r in work.itertuples():
            if layer[r.t] <= layer[r.s]:
                layer[r.t] = min(layer[r.s] + 1, 5)
                changed = True
        if not changed:
            break

    n_layers = max(layer.values()) + 1
    layer_nodes: List[List[str]] = [[] for _ in range(n_layers)]
    for nd in all_nodes:
        layer_nodes[layer[nd]].append(nd)

    node_in = work.groupby("t")["v"].sum().to_dict()
    node_out = work.groupby("s")["v"].sum().to_dict()
    node_size = {nd: max(float(node_in.get(nd, 0.0)), float(node_out.get(nd, 0.0))) for nd in all_nodes}

    max_col_tot = max(sum(node_size[nd] for nd in lnodes) for lnodes in layer_nodes if lnodes)
    gap = max_col_tot * 0.055
    node_w = 0.14
    x_positions = np.linspace(0.15, 0.85, n_layers) if n_layers > 1 else np.array([0.5])

    node_rect: Dict[str, Tuple[float, float, float]] = {}  # node -> (x, y_bottom, height)
    for li, lnodes in enumerate(layer_nodes):
        tot_h = sum(node_size[nd] for nd in lnodes) + gap * max(0, len(lnodes) - 1)
        y_top = 0.5 * (max_col_tot * 1.15 + tot_h)
        for nd in lnodes:
            h = node_size[nd]
            node_rect[nd] = (float(x_positions[li]), y_top - h, h)
            y_top -= h + gap

    colors = get_palette(opts, len(all_nodes))
    node_color = {nd: colors[i] for i, nd in enumerate(all_nodes)}
    flow_alpha = float(opts.get("flow_alpha", 0.42))

    fig, ax = plt.subplots(figsize=(float(opts.get("width", 9.0)), float(opts.get("height", 5.6))))
    out_cursor = {nd: node_rect[nd][1] + node_rect[nd][2] for nd in all_nodes}
    in_cursor = {nd: node_rect[nd][1] + node_rect[nd][2] for nd in all_nodes}

    # Draw smooth cubic Bezier ribbons
    for r in work.itertuples():
        sx, _, _ = node_rect[r.s]
        tx, _, _ = node_rect[r.t]
        x0 = sx + node_w / 2.0
        x1 = tx - node_w / 2.0
        xm = 0.5 * (x0 + x1)
        sy1 = out_cursor[r.s]
        sy0 = sy1 - float(r.v)
        out_cursor[r.s] = sy0
        ty1 = in_cursor[r.t]
        ty0 = ty1 - float(r.v)
        in_cursor[r.t] = ty0

        verts = [
            (x0, sy1), (xm, sy1), (xm, ty1), (x1, ty1),
            (x1, ty0), (xm, ty0), (xm, sy0), (x0, sy0),
            (x0, sy1),
        ]
        codes = [
            MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
            MplPath.LINETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
            MplPath.CLOSEPOLY,
        ]
        ax.add_patch(PathPatch(MplPath(verts, codes), facecolor=node_color[r.s], edgecolor="none", alpha=flow_alpha, zorder=2))

    # Draw nodes and labels
    for li, lnodes in enumerate(layer_nodes):
        for nd in lnodes:
            nx, ny, nh = node_rect[nd]
            ax.add_patch(Rectangle((nx - node_w / 2.0, ny), node_w, nh, facecolor=node_color[nd], edgecolor="white", lw=1.1, zorder=4))
            val_str = f"{int(round(node_size[nd]))}" if abs(node_size[nd] - round(node_size[nd])) < 1e-3 else f"{node_size[nd]:.1f}"
            if li == 0:
                ax.text(nx - node_w / 2.0 - 0.02, ny + nh / 2.0, f"{nd} ({val_str})", ha="right", va="center", fontsize=8.5, fontweight="bold", color="#0F172A")
            elif li == n_layers - 1:
                ax.text(nx + node_w / 2.0 + 0.02, ny + nh / 2.0, f"{nd} ({val_str})", ha="left", va="center", fontsize=8.5, fontweight="bold", color="#0F172A")
            else:
                ax.text(nx, ny + nh / 2.0, f"{nd}\n({val_str})", ha="center", va="center", fontsize=7.8, fontweight="bold", color="#0F172A", bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#CBD5E1", alpha=0.88), zorder=5)

    ax.set_xlim(-0.18, 1.18)
    y_min = min(v[1] for v in node_rect.values()) - gap
    y_max = max(v[1] + v[2] for v in node_rect.values()) + gap
    ax.set_ylim(y_min, y_max)
    ax.axis("off")
    ax.set_title(str(opts.get("title") or f"Alluvial / Sankey Flow ({s_col} → {t_col})"), pad=10)
    finish_figure(fig, opts)
    return fig, {"n_nodes": len(all_nodes), "n_flows": len(work), "n_layers": n_layers}


ADVANCED_RENDERERS = {
    "corr_heatmap": render_corr_heatmap,
    "cluster_heatmap": render_cluster_heatmap,
    "venn_petal": render_venn_petal,
    "upset_plot": render_upset_plot,
    "sankey_alluvial": render_sankey_alluvial,
}
