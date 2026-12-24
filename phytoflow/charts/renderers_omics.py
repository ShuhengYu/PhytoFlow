"""Publication-grade Matplotlib renderers for Plant & Omics Specialty Charts (7): Volcano, MA, GO/KEGG, Chrom Map, Gene Structure, Manhattan, QQ."""

from __future__ import annotations

import csv
from decimal import Context, Decimal, ROUND_HALF_EVEN
import re
from typing import Dict, List, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, Rectangle
from scipy import stats

from phytoflow.charts.io_parser import numeric_series
from phytoflow.charts.studio_common import plot_table
from phytoflow.charts.style import (
    chart_colorbar, chart_legend, finish_figure, get_cmap, get_palette, place_non_overlapping_labels, style_axes,
)


def _natural_chrom_key(name: str) -> Tuple[object, ...]:
    parts = re.split(r"(\d+)", str(name))
    return tuple((0, int(p)) if p.isdigit() else (1, p.lower()) for p in parts if p != "")


def _statistic(df: pd.DataFrame, col: str) -> pd.Series:
    """Do not round a borderline P value or log2FC onto a different side of its cutoff."""
    if col not in df.columns:
        raise ValueError(f"Column '{col}' not found in table.")
    def parse(value):
        if pd.isna(value) or str(value).strip().lower() in {"", "na", "nan", "n/a", ".", "null", "none"}:
            return np.nan
        try:
            number = float(value)
            if np.isfinite(number):
                return number
        except (ValueError, TypeError, OverflowError):
            pass
        raise ValueError(f"Invalid numeric value in '{col}'. Use NA for missing values.")
    return df[col].map(parse).astype(float)


def _looks_adjusted(col: str) -> bool:
    name = "".join(c for c in col.casefold() if c.isalnum())
    return ("fdr" in name or name.startswith(("padj", "adjp", "adjustedp", "qvalue", "qval", "bonferroni"))
            or name in {"q", "pvalueadj", "pvalueadjusted", "pbh"})


def _association_p(df: pd.DataFrame, column: str) -> pd.Series:
    if (not column or column not in df or _looks_adjusted(column)
            or re.search(r"log(?:10|2)?[._( -]*p|p[._( -]*log", column, re.I)):
        raise ValueError("Select raw, unadjusted P values / 请选择未经变换的原始 P 值。")
    p = _statistic(df, column)
    if ((p <= 0) | (p > 1)).any():
        raise ValueError("Expected raw P in (0, 1]. Check zeros, underflow and invalid values / 请核对原始 P 值。")
    return p


def _validate_sig_column(df: pd.DataFrame, p_col: str, p_scale: str) -> pd.Series:
    if not p_col or p_col not in df.columns:
        raise ValueError(
            "No significance (padj/FDR) column mapped. Select an adjusted P-value (padj/FDR) column, "
            "or explicitly switch Significance Scale to 'Raw P-value' and map your raw P column."
        )
    s = _statistic(df, p_col)
    valid = s.dropna()
    if valid.empty:
        raise ValueError(f"Significance column '{p_col}' contains no valid numeric values.")
    if bool((valid < 0.0).any()) or bool((valid > 1.0).any()):
        raise ValueError(
            f"Significance column '{p_col}' contains out-of-range values outside [0, 1] "
            f"(min={float(valid.min()):.4g}, max={float(valid.max()):.4g})."
        )
    label = "".join(c for c in p_col.lower() if c.isalnum())
    if p_scale == "raw_p" and _looks_adjusted(p_col):
        raise ValueError("Adjusted P column in raw P mode / 请改用校正 P 值模式或选择原始 P 值。")
    if "log" in label or (p_scale != "raw_p" and (
        label in {"p", "pval", "pvalue"} or label.startswith(("unadj", "raw", "notpadj", "nominal"))
    )):
        raise ValueError("Map an untransformed adjusted P column or explicitly select Raw P-value for raw P.")
    return s


# The legacy vector logarithm differed by a few ulps across operating systems.
# Keep old recipes replayable. Only the plotting ordinate is transformed.
VOLCANO_LOG10 = "decimal24-v1"
LEGACY_VOLCANO_LOG10 = "numpy-v1"


def volcano_log_method(recipe: dict) -> str:
    method = recipe.get("volcano_log10", LEGACY_VOLCANO_LOG10)
    if method not in (VOLCANO_LOG10, LEGACY_VOLCANO_LOG10):
        raise ValueError("Unknown volcano log transformation / 未知的火山图纵坐标算法。")
    return method


def _volcano_ordinates(positive, cutoff, method):
    if method == LEGACY_VOLCANO_LOG10:
        return -np.log10(positive), -np.log10(cutoff)
    if method != VOLCANO_LOG10:
        raise ValueError("Unknown volcano log transformation / 未知的火山图纵坐标算法。")
    # Compute once per distinct positive binary64 input. Decimal.from_float
    # retains the entire value even just below 1 and at the subnormal limit.
    # Context.log10 is correctly rounded and independent of the host libm.
    ctx = Context(prec=24, rounding=ROUND_HALF_EVEN, Emin=-999999, Emax=999999, traps=[])
    distinct, inverse = np.unique(positive, return_inverse=True)

    def score(x):
        return -float(ctx.log10(Decimal.from_float(float(x))))

    scores = np.fromiter(map(score, distinct), dtype=float, count=len(distinct))
    return scores[inverse], score(cutoff)


def render_volcano_plot(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    g_col, lfc_col, p_col = str(mapping.get("gene") or ""), str(mapping.get("lfc") or ""), str(mapping.get("padj") or "")
    p_scale = str(opts.get("p_scale", "padj"))
    p_label = "Raw P-value" if p_scale == "raw_p" else "Adjusted P-value"
    lfc_cut = float(opts.get("lfc_cut", 1.0))
    padj_cut = float(opts.get("padj_cut", 0.05))
    top_n = max(0, min(int(opts.get("top_n", 10)), 30))
    pin_raw = str(opts.get("pin_genes", "") or "")
    if p_scale not in ("padj","raw_p") or not (0 < padj_cut <= 1 and 0 <= lfc_cut <= 100):
        raise ValueError("Invalid volcano thresholds or significance scale.")
    try:
        pin_set = {x.strip() for x in next(csv.reader([pin_raw],skipinitialspace=True,strict=True)) if x.strip()}
    except csv.Error as exc:
        raise ValueError("Check the comma-separated gene IDs.") from exc
    if len(pin_set) > 500 or len(pin_raw)>30000:
        raise ValueError("Use at most 500 pinned IDs and 30,000 characters.")

    p_ser = _validate_sig_column(df, p_col, p_scale)
    work = pd.DataFrame({
        "gene": df[g_col].astype(str),
        "lfc": _statistic(df, lfc_col),
        "padj": p_ser,
    })
    n_na_dropped = int(work[["lfc", "padj"]].isna().any(axis=1).sum())
    work = work.dropna(subset=["lfc", "padj"]).copy()
    if work.empty:
        raise ValueError("Volcano plot requires valid numeric log2FC and significance columns.")

    p_arr = work["padj"].to_numpy(dtype=float)
    n_underflow_p0 = int(np.sum(p_arr == 0.0))
    pos_p = p_arr[p_arr > 0.0]
    floor_p = max(float(np.nextafter(0.0,1.0)), float(pos_p.min()) * 0.1) if len(pos_p) else 1e-300
    # Apply display limits after computing the full label score. Zoom changes
    # only the point positions, never the inferred state or the selected IDs.
    view = opts.get("view", "full")
    if view not in ("full","near","medium"):
        raise ValueError("Unknown volcano view.")
    score, threshold_y = _volcano_ordinates(
        np.where(p_arr == 0, floor_p, p_arr), padj_cut, opts.get("_volcano_log10", VOLCANO_LOG10)
    )
    cap = max(10 if view=="near" else 50, float(np.ceil(threshold_y))+2) if view!="full" else np.inf
    work["full_score"] = score
    work["clipped"] = score>cap
    work["neglog10p"] = np.minimum(score,cap)

    if lfc_cut == 0.0:
        up = work[(work["padj"] < padj_cut) & (work["lfc"] > 0.0)]
        down = work[(work["padj"] < padj_cut) & (work["lfc"] < 0.0)]
    else:
        up = work[(work["padj"] < padj_cut) & (work["lfc"] >= lfc_cut)]
        down = work[(work["padj"] < padj_cut) & (work["lfc"] <= -lfc_cut)]
    ns = work[~work.index.isin(up.index) & ~work.index.isin(down.index)]
    work["call"] = np.select([work.index.isin(up.index), work.index.isin(down.index)],["up","down"],"other")
    work["pinned"] = work["gene"].isin(pin_set)
    pinned = work[work["pinned"]]

    pal = get_palette(opts, 4)
    col_up, col_dn = pal[0], pal[1] if opts.get("custom_colors") else pal[3]

    fig, ax = plt.subplots(figsize=(float(opts.get("width", 7.4)), float(opts.get("height", 5.2))))
    for group,label,color,size,alpha in [(ns,"NS","#CBD5E1",14,.55),(down,"Down",col_dn,20,.8),(up,"Up",col_up,20,.8)]:
        ordinary = group[~group["clipped"]]
        ax.scatter(ordinary["lfc"],ordinary["neglog10p"],s=size,color=color,alpha=alpha,linewidths=0,
                   label=f"{label} ({len(group):,})",rasterized=True)
        high = group[group["clipped"]]
        if len(high):
            ax.scatter(high["lfc"],high["neglog10p"],s=size+3,marker="^",color=color,
                       alpha=alpha,linewidths=0,rasterized=True)

    ax.axvline(lfc_cut, color="#475569", ls="--", lw=1.0)
    if lfc_cut > 0.0:
        ax.axvline(-lfc_cut, color="#475569", ls="--", lw=1.0)
    ax.axhline(threshold_y, color="#475569", ls="--", lw=1.0)

    label_pts: List[Tuple[float, float, str, str]] = []
    seen_genes = set()
    if not pinned.empty:
        colors = pinned["call"].map({"up":col_up,"down":col_dn,"other":"#CBD5E1"})
        for clipped,marker in [(False,"o"),(True,"^")]:
            subset=pinned["clipped"]==clipped
            if subset.any():
                ax.scatter(pinned.loc[subset,"lfc"],pinned.loc[subset,"neglog10p"],s=48,c=list(colors[subset]),
                           marker=marker,edgecolors="#0F172A",lw=1.1,zorder=6)
        for r in pinned.head(24).itertuples():
            label_pts.append((float(r.lfc), float(r.neglog10p), r.gene, "#0F172A"))
            seen_genes.add(r.gene)
    if top_n > 0 and len(label_pts)<24:
        target = min(24,len(label_pts)+top_n)
        sig = pd.concat([up, down]).assign(_score=lambda d: d["full_score"] * np.abs(d["lfc"])).sort_values("_score", ascending=False)
        for r in sig.itertuples():
            if r.gene in seen_genes:
                continue
            label_pts.append((float(r.lfc), float(r.neglog10p), r.gene, col_up if r.lfc >= 0 else col_dn))
            seen_genes.add(r.gene)
            if len(label_pts) >= target:
                break

    ax.set_xlabel(str(opts.get("xlabel") or "log2(Fold Change)"))
    ax.set_ylabel(str(opts.get("ylabel") or f"-log10({p_label})"))
    ymax = max(1.0, threshold_y, float(work["neglog10p"].max()))
    ax.set_ylim(top=ymax * 1.13)
    n_clipped=int(work["clipped"].sum())
    if n_clipped:
        ax.text(0.98,0.97,f"▲  {n_clipped:,} scores above {cap:g} shown at {cap:g}",transform=ax.transAxes,
                ha="right",va="top",fontsize=7.4,color="#475569")
    elif n_underflow_p0 > 0:
        ax.text(0.98, 0.97, f"{n_underflow_p0} gene(s) with P=0 capped at floor", transform=ax.transAxes, ha="right", va="top", fontsize=7.4, color="#64748B")
    ax.set_title(str(opts.get("title") or f"Differential Expression Volcano (Up: {len(up):,} | Down: {len(down):,})"), pad=26)
    chart_legend(ax, opts, side="top", ncol=3, frameon=False, fontsize=8.4)
    style_axes(ax, "both")
    finish_figure(fig, opts)
    place_non_overlapping_labels(ax, label_pts, fontsize=7.8, max_labels=24)
    return fig, {
        "n_genes": len(work),
        "n_na_excluded": n_na_dropped,
        "n_up": len(up),
        "n_down": len(down),
        "p_scale": p_scale,
        "n_underflow_p0": n_underflow_p0,
        "n_clipped": n_clipped,
        "n_pinned": int(len(pinned)),
        "n_pin_missing": int(len(pin_set - set(pinned["gene"]))),
        "_table": plot_table(
            ["gene_id","log2FoldChange","pvalue" if p_scale=="raw_p" else "padj","neg_log10_display","clipped","call","pinned"],
            work[["gene","lfc","padj","neglog10p","clipped","call","pinned"]].itertuples(index=False,name=None),
            roundtrip=True,
        ),
    }


def render_ma_plot(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    g_col, m_col, lfc_col, p_col = str(mapping.get("gene") or ""), str(mapping.get("mean_expr") or ""), str(mapping.get("lfc") or ""), str(mapping.get("padj") or "")
    p_scale = str(opts.get("p_scale", "padj"))
    lfc_cut = float(opts.get("lfc_cut", 1.0))
    padj_cut = float(opts.get("padj_cut", 0.05))
    top_n = max(0, min(int(opts.get("top_n", 8)), 25))

    if p_scale not in ("padj", "raw_p") or not (0 < padj_cut <= 1 and 0 <= lfc_cut <= 100):
        raise ValueError("Invalid MA thresholds or significance scale.")
    p_ser = _validate_sig_column(df, p_col, p_scale)
    means = _statistic(df, m_col)
    if (means < 0).any():
        raise ValueError("MA plot requires non-negative mean expression.")
    work = pd.DataFrame({
        "gene": df[g_col].astype(str),
        "mean": means,
        "lfc": _statistic(df, lfc_col),
        "padj": p_ser,
    }).dropna(subset=["mean", "lfc", "padj"])
    if work.empty:
        raise ValueError("MA plot requires valid numeric mean expression, log2FC, and significance columns.")
    work["x"] = np.log10(np.maximum(work["mean"].to_numpy(dtype=float), 0.0) + 1.0)

    if lfc_cut == 0.0:
        up = work[(work["padj"] < padj_cut) & (work["lfc"] > 0.0)]
        down = work[(work["padj"] < padj_cut) & (work["lfc"] < 0.0)]
    else:
        up = work[(work["padj"] < padj_cut) & (work["lfc"] >= lfc_cut)]
        down = work[(work["padj"] < padj_cut) & (work["lfc"] <= -lfc_cut)]
    ns = work[~work.index.isin(up.index) & ~work.index.isin(down.index)]

    pal = get_palette(opts, 4)
    col_up, col_dn = pal[0], pal[1] if opts.get("custom_colors") else pal[3]

    fig, ax = plt.subplots(figsize=(float(opts.get("width", 7.4)), float(opts.get("height", 5.0))))
    ax.scatter(ns["x"], ns["lfc"], s=14, color="#CBD5E1", alpha=0.52, linewidths=0, label=f"NS ({len(ns):,})", rasterized=True)
    ax.scatter(down["x"], down["lfc"], s=20, color=col_dn, alpha=0.80, linewidths=0, label=f"Down ({len(down):,})", rasterized=True)
    ax.scatter(up["x"], up["lfc"], s=20, color=col_up, alpha=0.80, linewidths=0, label=f"Up ({len(up):,})", rasterized=True)

    ax.axhline(0, color="#0F172A", lw=1.0)
    if lfc_cut > 0.0:
        ax.axhline(lfc_cut, color="#64748B", ls="--", lw=0.9)
        ax.axhline(-lfc_cut, color="#64748B", ls="--", lw=0.9)

    y_lo, y_hi = float(work["lfc"].min()), float(work["lfc"].max())
    y_pad = max(0.8, (y_hi - y_lo) * 0.14)
    ax.set_ylim(y_lo - y_pad, y_hi + y_pad)
    if top_n > 0:
        sig = pd.concat([up, down]).assign(_s=lambda d: np.abs(d["lfc"]) * d["x"]).sort_values("_s", ascending=False).head(top_n)
        pts = [(float(r.x), float(r.lfc), r.gene, col_up if r.lfc >= 0 else col_dn) for r in sig.itertuples()]

    ax.set_xlabel(str(opts.get("xlabel") or f"log10({m_col} + 1)"))
    ax.set_ylabel(str(opts.get("ylabel") or "log2(Fold Change)"))
    ax.set_title(str(opts.get("title") or f"MA Plot ({'Raw P' if p_scale == 'raw_p' else 'FDR'} < {padj_cut})"), pad=26)
    chart_legend(ax, opts, side="top", ncol=3, frameon=False, fontsize=8.4)
    style_axes(ax, "both")
    finish_figure(fig, opts)
    if top_n > 0:
        place_non_overlapping_labels(ax, pts, fontsize=7.8, max_labels=top_n)
    return fig, {"n_genes": len(work), "n_na_excluded": len(df)-len(work),
                 "n_up": len(up), "n_down": len(down), "p_scale": p_scale}


def render_enrich_bubble(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    t_col, r_col, c_col, p_col = str(mapping.get("term") or ""), str(mapping.get("ratio") or ""), str(mapping.get("count") or ""), str(mapping.get("padj") or "")
    ont_col = str(mapping.get("ontology") or "")
    p_scale = str(opts.get("p_scale", "padj"))
    p_label = "Raw P-value" if p_scale == "raw_p" else "Adjusted P-value"
    p_short = "raw P" if p_scale == "raw_p" else "padj"
    style = str(opts.get("style", "bubble"))
    top_n = max(3, min(int(opts.get("top_n", 15)), 40))

    p_ser = _validate_sig_column(df, p_col, p_scale)
    work = pd.DataFrame({
        "term": df[t_col].astype(str),
        "ratio": numeric_series(df, r_col),
        "count": numeric_series(df, c_col),
        "padj": p_ser,
    })
    work["ont"] = df[ont_col].astype(str) if (ont_col and ont_col in df.columns) else ""
    work = work.dropna(subset=["ratio", "count", "padj"]).sort_values("padj", ascending=True).head(top_n).copy()
    if work.empty:
        raise ValueError("Enrichment plot requires valid numeric ratio, count, and significance columns.")

    work["neglog10p"] = -np.log10(np.clip(work["padj"].to_numpy(dtype=float), 1e-300, 1.0))
    work["short_term"] = work.apply(
        lambda r: (f"[{r['ont']}] " if r["ont"] else "") + (r["term"][:44] + "..." if len(r["term"]) > 47 else r["term"]),
        axis=1,
    )
    work = work.sort_values("ratio" if style == "bubble" else "neglog10p", ascending=True).reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(float(opts.get("width", 8.4)), max(4.6, 0.34 * len(work) + 1.4)))
    ys = np.arange(len(work))

    if style == "bar":
        pal = get_palette(opts, 6)
        onts = list(dict.fromkeys(work["ont"].tolist())) if work["ont"].any() else [""]
        col_map = {o: pal[i % len(pal)] for i, o in enumerate(onts)}
        bar_cols = [col_map[o] for o in work["ont"]]
        ax.barh(ys, work["neglog10p"], height=0.64, color=bar_cols, edgecolor="white", lw=0.7)
        for y, v, cnt in zip(ys, work["neglog10p"], work["count"]):
            ax.text(v + float(work["neglog10p"].max()) * 0.015, y, f"n={int(round(cnt))}", va="center", ha="left", fontsize=7.8, color="#334155")
        ax.set_xlim(0, float(work["neglog10p"].max()) * 1.18)
        ax.set_xlabel(str(opts.get("xlabel") or f"-log10({p_label})"))
    else:
        c_min, c_max = float(work["count"].min()), float(work["count"].max())
        sizes = 55.0 + 260.0 * (work["count"].to_numpy(dtype=float) - c_min) / max(1e-9, c_max - c_min)
        sc = ax.scatter(
            work["ratio"],
            ys,
            s=sizes,
            c=work["neglog10p"],
            cmap=get_cmap(opts, fallback="viridis_r"),
            edgecolors="#334155",
            lw=0.6,
            alpha=0.92,
            zorder=4,
        )
        cbar = chart_colorbar(fig, opts, sc, ax=ax, fraction=0.04, pad=0.03)
        # Keep the continuous significance key editable in the exported SVG.
        if cbar.solids is not None:
            cbar.solids.set_rasterized(False)
        cbar.set_label(f"-log10({p_short})", fontweight="bold")
        for sample_cnt in sorted({int(round(c_min)), int(round(0.5 * (c_min + c_max))), int(round(c_max))}):
            sz = 55.0 + 260.0 * (sample_cnt - c_min) / max(1e-9, c_max - c_min)
            ax.scatter([], [], s=sz, color="#94A3B8", edgecolors="#334155", lw=0.6, label=f"Count = {sample_cnt}")
        chart_legend(ax, opts, title="Gene Count", side="bottom", frameon=True, labelspacing=0.9)
        ax.set_xlabel(str(opts.get("xlabel") or r_col))

    ax.set_yticks(ys)
    ax.set_yticklabels(work["short_term"], fontsize=8.4)
    ax.set_title(str(opts.get("title") or "GO / KEGG Functional Enrichment"), pad=12)
    style_axes(ax, "both")
    finish_figure(fig, opts)
    return fig, {"n_terms": len(work), "p_scale": p_scale}


def render_chrom_map(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    g_col, c_col, s_col = str(mapping["gene"]), str(mapping["chrom"]), str(mapping["start"])
    len_col = str(mapping.get("chrom_len") or "")
    grp_col = str(mapping.get("group") or "")
    max_chroms = max(1, min(int(opts.get("max_chroms", 20)), 40))

    work = pd.DataFrame({
        "gene": df[g_col].astype(str),
        "chrom": df[c_col].astype(str),
        "start": numeric_series(df, s_col),
    })
    work["clen"] = numeric_series(df, len_col) if (len_col and len_col in df.columns) else np.nan
    work["grp"] = df[grp_col].astype(str) if (grp_col and grp_col in df.columns) else "Gene"
    if (not np.isfinite(work["start"]).all() or (work["start"] < 1).any()
            or (work["start"] % 1 != 0).any() or work["chrom"].str.strip().eq("").any()):
        raise ValueError("Check chromosome and 1-based integer positions / 请核对染色体和从 1 开始的碱基坐标。")
    if work.empty:
        raise ValueError("Chromosome map requires valid numeric start positions.")

    # Natural chromosome ordering (ChrA01..ChrA10, ChrC01..ChrC09, Chr1..Chr10)
    chroms = sorted(work["chrom"].unique().tolist(), key=_natural_chrom_key)[:max_chroms]
    work = work[work["chrom"].isin(chroms)]
    job_chrom_lengths = opts.get("_job_chrom_lengths") if isinstance(opts.get("_job_chrom_lengths"), dict) else {}

    chrom_lengths: Dict[str, float] = {}
    length_source = "column"
    for ch in chroms:
        sub = work[work["chrom"] == ch]
        max_start = float(sub["start"].max())
        explicit = sub["clen"].dropna()
        if len(explicit) > 0:
            ex_max = float(explicit.max())
            if ex_max < max_start:
                raise ValueError(
                    f"Mapped chrom_len column '{len_col}' has max={ex_max:g} < max gene start={max_start:g} on '{ch}'. "
                    "Verify that chrom_len contains chromosome lengths in bp (not protein length_aa)."
                )
            if explicit.nunique() != 1 or not np.isfinite(ex_max) or not ex_max.is_integer():
                raise ValueError(f"Conflicting or invalid chromosome length / 染色体长度不一致或无效 · {ch}")
            chrom_lengths[ch] = ex_max
        elif ch in job_chrom_lengths and float(job_chrom_lengths[ch]) >= max_start:
            chrom_lengths[ch] = float(job_chrom_lengths[ch])
            length_source = "structure_metadata"
        else:
            chrom_lengths[ch] = max_start
            length_source = "relative_max_start"

    max_len = max(chrom_lengths.values())
    scale_mb = max_len > 50_000
    div = 1e6 if scale_mb else 1e3
    unit = "Mb" if scale_mb else "kb"

    # Map ALL unique groups cleanly (prevents KeyError on >= 9 groups!)
    grps = list(dict.fromkeys(work["grp"].tolist()))
    pal = get_palette(opts, len(grps), default="plant_green")
    grp_col_map = {g: pal[i] for i, g in enumerate(grps)}

    # Staggered labels are useful for a short list. On compact or crowded
    # maps, preserve every position and give a count instead of overlapping IDs.
    from matplotlib.collections import LineCollection
    width = max(7.6, min(16., float(opts.get("width", 9.2))))
    height = float(opts.get("height", 6.2))
    n = len(chroms)
    peak = max_len / div
    pitch = (width - 1.1) / n
    labels = work["gene"].astype(str)
    gap = peak * 0.19 / max(height - 1.7, 1.5)
    compact = (pitch < 0.53 + 0.073 * labels.str.len().max()
               or work["chrom"].value_counts().max() * gap > peak * 0.95)
    if len(grps) > 40:
        raise ValueError("Use at most 40 groups / 请先合并或选取至多 40 组。")
    fig, ax = plt.subplots(figsize=(width, height))
    bar_w = 0.40 if compact else 0.16
    for ci, ch in enumerate(chroms):
        sub = work[work["chrom"] == ch].sort_values("start", kind="stable")
        clen_u = chrom_lengths[ch] / div
        ax.add_patch(FancyBboxPatch((ci - bar_w / 2, 0), bar_w, clen_u, boxstyle="round,pad=0,rounding_size=0.05",
                     mutation_aspect=min(0.13 * peak, 6.0 * clen_u), facecolor="#EDF2F4", edgecolor="#637887", lw=0.8))
        rot = 55 if len(ch) * 0.094 > pitch else 0
        ax.text(ci, -peak * 0.025, ch, ha="left" if rot else "center", va="bottom", rotation=rot,
                fontsize=8.4, fontweight="bold", color="#182E3C")
        ys = sub["start"].to_numpy(float) / div
        marks = [[(ci - bar_w / 2, y), (ci + bar_w / 2, y)] for y in ys]
        ax.add_collection(LineCollection(marks, colors=[grp_col_map[k] for k in sub["grp"]],
                          linewidths=1.6, zorder=3, rasterized=len(work)>5000))
        if compact:
            ax.text(ci, clen_u + peak*0.025, str(len(sub)), ha="center", va="top", fontsize=8, color="#435563")
            continue
        # Reserve room at the lower end before laying out the next label.
        last = -gap
        for i, (y, row) in enumerate(zip(ys, sub.itertuples())):
            label_y = min(max(y, last + gap), peak - (len(ys)-1-i)*gap)
            last = label_y
            ax.plot([ci + bar_w / 2, ci + 0.16, ci + 0.20], [y, label_y, label_y],
                    color="#94A3B8", lw=0.6, zorder=2)
            ax.text(ci + 0.22, label_y, row.gene, va="center", ha="left", fontsize=7.4, color=grp_col_map[row.grp])
    ax.set_xlim(-0.55 if compact else -0.22, n - 1 + (0.55 if compact else 0.96))
    ax.set_ylim(peak * 1.13, -peak * (0.26 if any(len(c)*.094>pitch for c in chroms) else 0.10))
    ax.set_xticks([])
    if length_source == "relative_max_start":
        ylab = f"Position ({unit}) · length estimated from last start"
    else:
        ylab = f"Physical position ({unit})"
    ax.set_ylabel(ylab, fontweight="bold")
    ax.set_title(str(opts.get("title") or "Chromosomal gene positions"), pad=14)
    if len(grps)>1:
        handles = [plt.Line2D([0], [0], color=grp_col_map[g], lw=3, label=g) for g in grps]
        chart_legend(ax, opts, handles=handles, side="bottom",
                  ncol=min(5, max(1,int(width*10/(4+max(map(len,grps)))))), fontsize=8.1)
    omitted = len(df) - len(work)
    if compact or omitted:
        note = f"{len(work):,} loci" + ("    /    Counts below chromosomes" if compact else "")
        if omitted:
            note += f"    /    {omitted:,} loci beyond chromosome limit"
        ax.text(.5, .0, note, ha="center", va="baseline", transform=ax.transAxes, fontsize=7.7, color="#435563")
    ax.spines[["top", "right", "bottom"]].set_visible(False)
    finish_figure(fig, opts)
    return fig, {"n_chroms": n, "n_genes": len(work), "n_groups": len(grps), "length_source": length_source,
                 "label_mode": "ticks" if compact else "names", "n_omitted": omitted}


def render_gene_structure_track(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    g_col, f_col, s_col, e_col = str(mapping["gene"]), str(mapping["feature"]), str(mapping["start"]), str(mapping["end"])
    max_genes = max(2, min(int(opts.get("max_genes", 30)), 80))
    unit = str(opts.get("unit_label", "bp / aa"))

    work = pd.DataFrame({
        "gene": df[g_col].astype(str),
        "feat": df[f_col].astype(str),
        "start": numeric_series(df, s_col),
        "end": numeric_series(df, e_col),
    }).dropna(subset=["start", "end"])
    if work.empty:
        raise ValueError("Structure track requires valid numeric start and end coordinates.")

    genes = list(dict.fromkeys(work["gene"].tolist()))[:max_genes]
    work = work[work["gene"].isin(genes)]
    feats = list(dict.fromkeys(work["feat"].tolist()))[:12]
    pal = get_palette(opts, len(feats), default="plant_green")
    feat_colors = {}
    for i, ft in enumerate(feats):
        low = ft.lower()
        if opts.get("custom_colors"):
            feat_colors[ft] = pal[i]
        elif "utr" in low:
            feat_colors[ft] = "#94A3B8"
        elif "cds" in low or "exon" in low:
            feat_colors[ft] = pal[0]
        else:
            feat_colors[ft] = pal[i % len(pal)]

    fig, ax = plt.subplots(figsize=(float(opts.get("width", 8.6)), max(4.2, 0.44 * len(genes) + 1.4)))
    max_coord = float(work["end"].max())

    for yi, g in enumerate(genes):
        sub = work[work["gene"] == g]
        g_min, g_max = float(sub["start"].min()), float(sub["end"].max())
        ax.plot([g_min, g_max], [yi, yi], color="#64748B", lw=1.4, zorder=1)
        for r in sub.itertuples():
            w = max(1.0, float(r.end) - float(r.start))
            is_utr = "utr" in r.feat.lower()
            h = 0.28 if is_utr else 0.46
            ax.add_patch(Rectangle((float(r.start), yi - h / 2.0), w, h, facecolor=feat_colors[r.feat], edgecolor="#1E293B", lw=0.6, zorder=3))

    ax.set_yticks(np.arange(len(genes)))
    ax.set_yticklabels(genes, fontsize=8.5, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-max_coord * 0.02, max_coord * 1.05)
    ax.set_xlabel(str(opts.get("xlabel") or f"Position ({unit})"))
    ax.set_title(str(opts.get("title") or "Gene Exon-Intron / Domain-Motif Architecture"), pad=12)
    handles = [Rectangle((0, 0), 1, 1, facecolor=feat_colors[ft], edgecolor="#1E293B", lw=0.6, label=ft) for ft in feats]
    chart_legend(ax, opts, handles=handles, title=f_col, side="right")
    style_axes(ax, "x")
    finish_figure(fig, opts)
    return fig, {"n_genes": len(genes), "n_features": len(work)}


def render_gwas_manhattan(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    snp_col, chr_col, pos_col, p_col = (str(mapping.get(k) or "") for k in ("snp", "chrom", "pos", "pval"))
    columns = {snp_col, chr_col, pos_col, p_col}
    if len(columns) != 4 or not columns.issubset(df.columns):
        raise ValueError("Select distinct ID, chromosome, position and P columns / 请分别选择标记、染色体、位置和 P 值。")
    sig_thresh = float(opts.get("sig_thresh", 6.0))
    sug_thresh = float(opts.get("sug_thresh", 4.5))
    top_n = max(0, min(int(opts.get("top_n", 6)), 20))

    if not (np.isfinite(sig_thresh) and 0 <= sug_thresh <= sig_thresh):
        raise ValueError("Use 0 <= suggestive <= strict threshold / 请核对提示线和显著线。")
    work = pd.DataFrame({
        "snp": df[snp_col].fillna("").astype(str).str.strip(),
        "chr": df[chr_col].fillna("").astype(str).str.strip(),
        "pos": _statistic(df, pos_col),
        "p": _association_p(df, p_col),
    }).dropna(subset=["p"])
    pos = work["pos"]
    if ((~np.isfinite(pos)) | (pos < 0) | (pos > 2**53 - 1) | (pos % 1 != 0)).any():
        raise ValueError("Expected nonnegative integer positions in bp / 请核对标记位置。")
    if work["chr"].str.lower().isin({"", "na", "n/a", "nan", "."}).any() or work["snp"].eq("").any():
        raise ValueError("Missing chromosome or marker / 标记或染色体为空。")
    if work.empty:
        raise ValueError("Manhattan plot requires valid P-values in (0, 1].")
    work["nlp"] = -np.log10(work["p"].to_numpy(dtype=float))

    chroms = list(dict.fromkeys(work["chr"].tolist()))
    pal = get_palette(opts, 4, default="plant_green")
    c_even, c_odd, c_hit = pal[:3] if opts.get("custom_colors") else (pal[0], pal[2], "#DC2626")

    fig, ax = plt.subplots(figsize=(float(opts.get("width", 9.6)), float(opts.get("height", 4.8))))
    offset = 0.0
    gap = max(1.0, float(work["pos"].max()) * 0.06)
    ticks, tick_labels = [], []
    cum_x = np.zeros(len(work), dtype=float)
    work = work.reset_index(drop=True)

    for ci, ch in enumerate(chroms):
        idx = work.index[work["chr"] == ch].to_numpy()
        pos_c = work.loc[idx, "pos"].to_numpy(dtype=float)
        xs = pos_c - float(np.min(pos_c)) + offset
        cum_x[idx] = xs
        ys = work.loc[idx, "nlp"].to_numpy(dtype=float)
        base_col = c_even if ci % 2 == 0 else c_odd
        sig_mask = ys >= sig_thresh
        ax.scatter(xs[~sig_mask], ys[~sig_mask], s=14, color=base_col, alpha=0.78, linewidths=0, rasterized=True)
        if np.any(sig_mask):
            ax.scatter(xs[sig_mask], ys[sig_mask], s=26, color=c_hit, edgecolors="white", lw=0.4, zorder=4)
        ticks.append(0.5 * (float(np.min(xs)) + float(np.max(xs))))
        tick_labels.append(ch)
        offset = float(np.max(xs)) + gap

    work["cum_x"] = cum_x
    ax.axhline(sig_thresh, color=c_hit, ls="--", lw=1.1, label=f"Genome-wide (-log10 P = {sig_thresh:g})")
    ax.axhline(sug_thresh, color="#2563EB", ls=":", lw=1.0, label=f"Suggestive (-log10 P = {sug_thresh:g})")

    if top_n > 0:
        peaks = work[work["nlp"] >= sug_thresh].sort_values("nlp", ascending=False)
        # Keep top distinct peaks (dedupe close loci on same chrom)
        chosen_pts = []
        used_chrs: Dict[str, List[float]] = {}
        for r in peaks.itertuples():
            prev = used_chrs.setdefault(r.chr, [])
            if any(abs(float(r.cum_x) - px) < gap * 0.8 for px in prev):
                continue
            prev.append(float(r.cum_x))
            chosen_pts.append((float(r.cum_x), float(r.nlp), r.snp, "#B91C1C"))
            if len(chosen_pts) >= top_n:
                break

    ax.set_xticks(ticks)
    ax.set_xticklabels(tick_labels)
    ax.set_xlabel(str(opts.get("xlabel") or "Chromosome"))
    ax.set_ylabel(str(opts.get("ylabel") or "-log10(P-value)"))
    ax.set_title(str(opts.get("title") or "GWAS Manhattan Plot"), pad=12)
    chart_legend(ax, opts, loc="upper right", fontsize=8.0)
    style_axes(ax, "y")
    finish_figure(fig, opts)
    if top_n > 0:
        place_non_overlapping_labels(ax, chosen_pts, fontsize=8.0, max_labels=top_n)
    return fig, {"n_snps": len(work), "n_missing": len(df) - len(work), "n_sig": int((work["nlp"] >= sig_thresh).sum())}


def render_gwas_qq(df: pd.DataFrame, mapping: Dict[str, object], opts: Dict[str, object]) -> Tuple[plt.Figure, Dict[str, object]]:
    p_col = str(mapping.get("pval") or "")
    pvals = _association_p(df, p_col).dropna().to_numpy(dtype=float)
    if len(pvals) < 5:
        raise ValueError("Q-Q plot requires at least 5 valid P-values in (0, 1].")

    p_sorted = np.sort(pvals)
    n = len(p_sorted)
    obs = -np.log10(p_sorted)
    exp = -np.log10((np.arange(1, n + 1) - 0.5) / n)

    # Exact genomic inflation factor lambda_GC = median(chi2_1) / qchisq(0.5, 1)
    chi2_obs = stats.chi2.isf(p_sorted, df=1)
    lam_gc = float(np.median(chi2_obs) / stats.chi2.ppf(0.5, df=1))

    pal = get_palette(opts, 3)
    fig, ax = plt.subplots(figsize=(float(opts.get("width", 6.2)), float(opts.get("height", 5.6))))

    if bool(opts.get("show_ci", True)):
        # Order-statistic Beta(k, n-k+1) 95% confidence band (subsampled smoothly if huge n)
        idx = np.unique(np.concatenate([np.arange(min(n, 200)), np.linspace(0, n - 1, min(n, 400), dtype=int)]))
        k_arr = idx + 1
        ci_lo = -np.log10(stats.beta.ppf(0.975, k_arr, n - k_arr + 1))
        ci_hi = -np.log10(stats.beta.ppf(0.025, k_arr, n - k_arr + 1))
        ax.fill_between(exp[idx], ci_lo, ci_hi, color="#94A3B8", alpha=0.24, label="95% CI")

    lim_x = float(np.max(exp)) * 1.05
    ax.plot([0, lim_x], [0, lim_x], color="#DC2626", ls="--", lw=1.3, label="Null Expectation (y = x)")
    ax.scatter(exp, obs, s=20, color=pal[0], alpha=0.85, edgecolors="white", lw=0.35, label=f"Observed SNPs (n={n:,})", zorder=4, rasterized=True)

    ax.text(
        0.05, 0.93,
        f"Genomic Inflation Factor\nλ_GC = {lam_gc:.3f}\nn = {n:,} markers",
        transform=ax.transAxes, va="top", ha="left", fontsize=8.8, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.38", facecolor="white", edgecolor="#CBD5E1", alpha=0.94),
    )
    ax.set_xlabel(str(opts.get("xlabel") or "Expected -log10(P-value)"))
    ax.set_ylabel(str(opts.get("ylabel") or "Observed -log10(P-value)"))
    ax.set_title(str(opts.get("title") or "GWAS Quantile-Quantile (Q-Q) Plot"), pad=12)
    chart_legend(ax, opts, loc="lower right")
    style_axes(ax, "both")
    finish_figure(fig, opts)
    return fig, {"n_snps": n, "n_missing": len(df) - n, "lambda_gc": round(lam_gc, 4)}


OMICS_RENDERERS = {
    "volcano_plot": render_volcano_plot,
    "ma_plot": render_ma_plot,
    "enrich_bubble": render_enrich_bubble,
    "chrom_map": render_chrom_map,
    "gene_structure_track": render_gene_structure_track,
    "gwas_manhattan": render_gwas_manhattan,
    "gwas_qq": render_gwas_qq,
}
