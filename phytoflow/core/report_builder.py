"""Publication-grade Vector Plotter (SVG + PNG) and Self-Contained Bilingual (ZH/EN) HTML Report Builder."""

from __future__ import annotations

import base64
import html
import json
from pathlib import Path
from typing import Any, Dict, List, Optional

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from phytoflow.core import enrichment_counts
from phytoflow.core.report_study import STUDY_STYLE, study_note
from phytoflow.core.de_table import read_de_table, read_gene_table, significant, tested
from phytoflow.core.mpl_lock import MPL_RENDER_LOCK

PALETTES: Dict[str, Dict[str, str]] = {
    "nature": {"up": "#E64B35", "down": "#3C5488", "ns": "#B8C2CC", "accent": "#00A087", "cmap": "RdBu_r"},
    "plant_green": {"up": "#D95F02", "down": "#1B9E77", "ns": "#CBD5E1", "accent": "#2E7D32", "cmap": "PRGn"},
    "viridis": {"up": "#FDE725", "down": "#440154", "ns": "#94A3B8", "accent": "#21918C", "cmap": "viridis"},
    "contrast": {"up": "#DC2626", "down": "#2563EB", "ns": "#CBD5E1", "accent": "#0F766E", "cmap": "coolwarm"},
}


def _save_fig(fig: plt.Figure, out_base: Path) -> Dict[str, str]:
    svg_path = out_base.with_suffix(".svg")
    png_path = out_base.with_suffix(".png")
    try:
        fig.savefig(svg_path, format="svg", bbox_inches="tight")
        fig.savefig(png_path, format="png", dpi=220, bbox_inches="tight")
    finally:
        plt.close(fig)
    return {"svg": str(svg_path), "png": str(png_path)}


def plot_pca(
    tpm_df: pd.DataFrame,
    sample_groups: Dict[str, str],
    out_base: Path,
    palette_name: str = "nature",
    expr_unit: str = "TPM",
) -> Dict[str, str]:
    pal = PALETTES.get(palette_name, PALETTES["nature"])
    sample_cols = [c for c in tpm_df.columns if c != "gene_id"]
    mat = np.log2(tpm_df[sample_cols].astype(float).to_numpy().T + 1.0)
    mat_centered = mat - mat.mean(axis=0, keepdims=True)
    u, s, _vt = np.linalg.svd(mat_centered, full_matrices=False)
    coords = u[:, :2] * s[:2] if mat.shape[0] >= 2 else np.zeros((mat.shape[0], 2))
    var = (s ** 2) / max(1e-12, (s ** 2).sum())
    pc1_pct = round(float(var[0] * 100), 1) if len(var) > 0 else 0.0
    pc2_pct = round(float(var[1] * 100), 1) if len(var) > 1 else 0.0

    groups = sorted(set(sample_groups.get(c, "Other") for c in sample_cols))
    color_cycle = [pal["down"], pal["up"], pal["accent"], "#F39B7F", "#8491B4"]

    fig, ax = plt.subplots(figsize=(6.2, 4.8))
    y_span = max(float(coords[:, 1].max() - coords[:, 1].min()) if len(coords) else 1.0, 1.0)
    x_span = max(float(coords[:, 0].max() - coords[:, 0].min()) if len(coords) else 1.0, 1.0)
    min_dy = y_span * 0.085
    placed_pts: List[tuple] = []

    for i, grp in enumerate(groups):
        idxs = [j for j, c in enumerate(sample_cols) if sample_groups.get(c, "Other") == grp]
        ax.scatter(
            coords[idxs, 0],
            coords[idxs, 1],
            s=85,
            label=grp,
            color=color_cycle[i % len(color_cycle)],
            edgecolors="white",
            linewidth=1.1,
            zorder=3,
        )
        for j in sorted(idxs, key=lambda idx: -coords[idx, 1]):
            x0, y0 = float(coords[j, 0]), float(coords[j, 1])
            yt = y0
            for px, py in placed_pts:
                if abs(x0 - px) < x_span * 0.25 and abs(yt - py) < min_dy:
                    yt = py - min_dy
            placed_pts.append((x0, yt))
            xt = x0 + x_span * 0.04
            ax.annotate(
                sample_cols[j],
                xy=(x0, y0),
                xytext=(xt, yt),
                va="center",
                fontsize=8.5,
                arrowprops={"arrowstyle": "-", "color": "#CBD5E1", "lw": 0.7} if abs(yt - y0) > min_dy * 0.3 else None,
            )

    ax.margins(x=0.18, y=0.14)

    ax.axhline(0, color="#E2E8F0", lw=0.8, ls="--")
    ax.axvline(0, color="#E2E8F0", lw=0.8, ls="--")
    ax.set_xlabel(f"PC1 ({pc1_pct}% variance)", fontsize=10, fontweight="bold")
    ax.set_ylabel(f"PC2 ({pc2_pct}% variance)", fontsize=10, fontweight="bold")
    ax.set_title(f"Sample PCA · log₂({expr_unit} + 1)", fontsize=11.5, fontweight="bold", pad=10)
    ax.legend(frameon=True, facecolor="white", edgecolor="#E2E8F0")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    return _save_fig(fig, out_base)


def plot_volcano(
    deg_df: pd.DataFrame,
    out_base: Path,
    log2fc_threshold: float = 1.0,
    padj_threshold: float = 0.05,
    palette_name: str = "nature",
    highlight_genes: Optional[List[str]] = None,
    *,
    local_effect: bool = False,
) -> Dict[str, str]:
    pal = PALETTES.get(palette_name, PALETTES["nature"])
    df = deg_df.copy()
    df["padj"] = pd.to_numeric(df["padj"], errors="coerce")
    df["log2FoldChange"] = pd.to_numeric(df["log2FoldChange"], errors="coerce")
    tested_df = df.loc[tested(df)].copy()
    if tested_df.empty:
        fig, ax = plt.subplots(figsize=(6.8, 5.2))
        ax.text(0.5, 0.5, "No valid adjusted P and effect values available\n(e.g., insufficient biological replicates).", ha="center", va="center", color="#475569")
        ax.axis("off")
        return _save_fig(fig, out_base)
    df = tested_df
    padj_num = df["padj"].astype(float)
    pos_padj = padj_num[padj_num > 0]
    floor_p = max(1e-100, float(pos_padj.min()) * 0.1) if len(pos_padj) > 0 else 1e-100
    df["neg_log10_padj"] = -np.log10(np.clip(padj_num, floor_p, 1.0))

    selected = significant(df, log2fc_threshold, padj_threshold)
    up = df[selected & (df["log2FoldChange"] > 0)]
    down = df[selected & (df["log2FoldChange"] < 0)]
    ns = df.drop(up.index).drop(down.index)

    is_large = len(df) > 2000
    s_ns = 7 if is_large else 18
    s_deg = 12 if is_large else 28
    fig, ax = plt.subplots(figsize=(6.8, 5.2))
    ax.scatter(ns["log2FoldChange"], ns["neg_log10_padj"], s=s_ns, c=pal["ns"], alpha=0.42 if is_large else 0.65, label=f"NS ({len(ns)})")
    ax.scatter(down["log2FoldChange"], down["neg_log10_padj"], s=s_deg, c=pal["down"], alpha=0.80, label=f"Down ({len(down)})")
    ax.scatter(up["log2FoldChange"], up["neg_log10_padj"], s=s_deg, c=pal["up"], alpha=0.80, label=f"Up ({len(up)})")

    ax.axvline(log2fc_threshold, color="#64748B", ls="--", lw=0.9)
    ax.axvline(-log2fc_threshold, color="#64748B", ls="--", lw=0.9)
    ax.axhline(-np.log10(padj_threshold), color="#64748B", ls="--", lw=0.9)

    # Annotate top genes + user-highlighted genes with collision-avoidant vertical staggering
    label_set = set(highlight_genes or [])
    top_up = up.nsmallest(5, "padj")
    top_down = down.nsmallest(5, "padj")
    to_label = pd.concat([top_up, top_down, df[df["gene_id"].isin(label_set)]]).drop_duplicates(subset=["gene_id"])

    y_max = max(float(df["neg_log10_padj"].max()) if len(df) else 1.0, 2.0)
    x_span = max(float(df["log2FoldChange"].max() - df["log2FoldChange"].min()) if len(df) else 4.0, 2.0)
    min_dy = y_max * 0.065

    # Place labels cleanly into the open upper-center valley (inward from outer edges) to avoid axis clipping
    for side_rows, dx_sign, ha in [
        (to_label[to_label["log2FoldChange"] >= 0].sort_values("neg_log10_padj", ascending=False), -1.0, "right"),
        (to_label[to_label["log2FoldChange"] < 0].sort_values("neg_log10_padj", ascending=False), 1.0, "left"),
    ]:
        placed_y: List[float] = []
        for _, row in side_rows.iterrows():
            x0 = float(row["log2FoldChange"])
            y0 = float(row["neg_log10_padj"])
            yt = y0
            for py in placed_y:
                if abs(yt - py) < min_dy:
                    yt = py - min_dy
            yt = max(0.3, yt)
            placed_y.append(yt)
            xt = x0 + dx_sign * x_span * 0.08
            ax.annotate(
                str(row["gene_id"]),
                xy=(x0, y0),
                xytext=(xt, yt),
                ha=ha,
                va="center",
                fontsize=7.5,
                fontweight="bold" if row["gene_id"] in label_set else "normal",
                color="#0F172A",
                arrowprops={"arrowstyle": "-", "color": "#94A3B8", "lw": 0.7, "shrinkA": 0, "shrinkB": 2},
            )

    ax.margins(x=0.12, y=0.12)

    ax.set_xlabel("Δ mean log₂(normalized count + 1)" if local_effect else "log2(Fold Change)", fontsize=10, fontweight="bold")
    ax.set_ylabel("-log10(Adjusted P-value)", fontsize=10, fontweight="bold")
    ax.set_title(
        f"Volcano Plot (|{'effect' if local_effect else 'log2FC'}| >= {log2fc_threshold}, padj < {padj_threshold})",
        fontsize=11.5,
        fontweight="bold",
        pad=26,
    )
    ax.legend(
        frameon=True,
        facecolor="white",
        edgecolor="#E2E8F0",
        loc="upper center",
        bbox_to_anchor=(0.5, 1.08),
        ncol=3,
        fontsize=8.5,
    )
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    return _save_fig(fig, out_base)


def plot_deg_heatmap(
    tpm_df: pd.DataFrame,
    deg_df: pd.DataFrame,
    sample_groups: Dict[str, str],
    out_base: Path,
    top_n: int = 30,
    palette_name: str = "nature",
) -> Dict[str, str]:
    pal = PALETTES.get(palette_name, PALETTES["nature"])
    # Balance top_n across most significant upregulated and downregulated genes when both exist
    half = max(1, top_n // 2)
    up_sub = deg_df[deg_df["log2FoldChange"] > 0].nsmallest(half, "padj")
    down_sub = deg_df[deg_df["log2FoldChange"] < 0].nsmallest(top_n - len(up_sub), "padj")
    top_df = pd.concat([up_sub, down_sub]).drop_duplicates(subset=["gene_id"]).sort_values("log2FoldChange", ascending=False)
    if len(top_df) < min(top_n, len(deg_df)):
        extra = deg_df[~deg_df["gene_id"].isin(top_df["gene_id"])].nsmallest(top_n - len(top_df), "padj")
        top_df = pd.concat([top_df, extra]).sort_values("log2FoldChange", ascending=False)
    top_genes = top_df["gene_id"].astype(str).tolist()
    sample_cols = sorted(
        [c for c in tpm_df.columns if c != "gene_id"],
        key=lambda s: (sample_groups.get(s, ""), s),
    )
    sub = tpm_df.set_index("gene_id").loc[[g for g in top_genes if g in set(tpm_df["gene_id"])], sample_cols]
    if sub.empty:
        fig, ax = plt.subplots(figsize=(6, 3))
        ax.axis("off")
        ax.text(0.5, 0.5, "No significant genes with expression data", ha="center")
        return _save_fig(fig, out_base)
    log_sub = np.log2(sub.astype(float) + 1.0)
    z = log_sub.sub(log_sub.mean(axis=1), axis=0).div(log_sub.std(axis=1).replace(0, 1.0), axis=0).clip(-2.5, 2.5)

    fig_h = max(4.5, 0.24 * len(z) + 1.8)
    fig, ax = plt.subplots(figsize=(max(6.2, 0.75 * len(sample_cols) + 2.5), fig_h))
    im = ax.imshow(z.to_numpy(), aspect="auto", cmap=pal["cmap"], vmin=-2.5, vmax=2.5)
    ax.set_xticks(range(len(sample_cols)))
    ax.set_xticklabels(
        [f"{s}\n({sample_groups.get(s, '')})" for s in sample_cols],
        fontsize=8.5,
        rotation=25,
        ha="right",
    )
    ax.set_yticks(range(len(z.index)))
    ax.set_yticklabels(z.index.tolist(), fontsize=7.5)
    ax.set_title(f"Top {len(z)} Differentially Expressed Genes (Row Z-score)", fontsize=11.5, fontweight="bold", pad=10)
    cbar = fig.colorbar(im, ax=ax, shrink=0.65)
    cbar.set_label("Row Z-score", fontsize=9)
    return _save_fig(fig, out_base)


def plot_enrichment_bubble(
    enrich_df: pd.DataFrame,
    out_base: Path,
    top_n: int = 15,
    palette_name: str = "nature",
) -> Dict[str, str]:
    pal = PALETTES.get(palette_name, PALETTES["nature"])
    fig, ax = plt.subplots(figsize=(7.6, max(4.2, 0.35 * min(top_n, max(5, len(enrich_df))) + 1.6)))
    if enrich_df.empty:
        ax.text(0.5, 0.5, "No GO / KEGG hits to display.", ha="center", va="center")
        ax.axis("off")
        return _save_fig(fig, out_base)

    sub = enrich_df.head(top_n).iloc[::-1].copy()
    sub["neg_log10_fdr"] = -np.log10(np.clip(sub["padj"].astype(float), 1e-300, 1.0))
    labels = [f"[{r.ontology}] {r.term_name[:44]}" for r in sub.itertuples()]
    sc = ax.scatter(
        sub["rich_factor"],
        range(len(sub)),
        s=np.clip(sub["count"].astype(float) * 28, 40, 420),
        c=sub["neg_log10_fdr"],
        cmap="YlOrRd" if palette_name != "plant_green" else "YlGn",
        edgecolors="#1E293B",
        linewidth=0.7,
    )
    ax.set_yticks(range(len(sub)))
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlabel("Rich Factor (DEGs in Term / Background Genes in Term)", fontsize=9.5, fontweight="bold")
    ax.set_title("GO / KEGG Functional Enrichment Bubble Plot", fontsize=11.5, fontweight="bold", pad=10)
    ax.grid(axis="x", linestyle="--", alpha=0.4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    cbar = fig.colorbar(sc, ax=ax, shrink=0.75)
    cbar.set_label("-log10(FDR)", fontsize=9)
    return _save_fig(fig, out_base)


def _img_to_data_uri(png_path: str) -> str:
    p = Path(png_path)
    if not p.exists():
        return ""
    b64 = base64.b64encode(p.read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def build_all_plots_and_report(
    results_dir: Path,
    job_name: str,
    job_id: str,
    sample_groups: Dict[str, str],
    control_group: str,
    treatment_group: str,
    log2fc_threshold: float = 1.0,
    padj_threshold: float = 0.05,
    palette: str = "nature",
    highlight_genes: Optional[List[str]] = None,
    top_n_heatmap: int = 30,
    top_n_enrich: int = 15,
    qc_summary: Optional[Dict[str, Any]] = None,
    repro_bundle: Optional[Dict[str, Any]] = None,
    expression_dir: Optional[Path] = None,
) -> Dict[str, Any]:
    """Generate all SVG+PNG plots and render a self-contained bilingual (ZH/EN) HTML report."""
    plots_dir = results_dir / "plots"
    plots_dir.mkdir(parents=True, exist_ok=True)

    expression_dir = expression_dir or results_dir
    tpm_path = expression_dir / "tpm_matrix.tsv"
    cpm_path = expression_dir / "cpm_matrix.tsv"
    if tpm_path.exists():
        tpm_df = read_gene_table(tpm_path)
        expr_unit = "TPM"
    elif cpm_path.exists():
        tpm_df = read_gene_table(cpm_path)
        expr_unit = "CPM"
    else:
        tpm_df = read_gene_table(expression_dir / "counts_matrix.tsv")
        expr_unit = "Counts"
    deg_df = read_de_table(results_dir / "deg_results.tsv")
    deg_df["padj"] = pd.to_numeric(deg_df["padj"], errors="coerce")
    deg_df["log2FoldChange"] = pd.to_numeric(deg_df["log2FoldChange"], errors="coerce")
    enrich_path = results_dir / "enrichment_results.tsv"
    enrich_df = pd.read_csv(enrich_path, sep="\t", converters={"padj": enrichment_counts.parse_adjusted}) if enrich_path.exists() else pd.DataFrame()
    enrichment = enrichment_counts.report_counts(enrich_path, enrich_df)
    fdr_count = enrichment["enriched_terms_fdr05"]

    local_effect = "log2RatioOfMeans" in deg_df and (repro_bundle or {}).get("tool_versions", {}).get(
        "local_effect_definition"
    ) == "mean_log2_norm_plus_one_v2"
    effect_label = "Δ mean log₂(norm. count + 1)" if local_effect else "log2FC"
    sig = deg_df.loc[significant(deg_df, log2fc_threshold, padj_threshold)].sort_values("padj")
    with MPL_RENDER_LOCK:
        pca_files = plot_pca(tpm_df, sample_groups, plots_dir / "pca_plot", palette, expr_unit=expr_unit)
        volcano_files = plot_volcano(deg_df, plots_dir / "volcano_plot", log2fc_threshold, padj_threshold, palette, highlight_genes, local_effect=local_effect)
        heatmap_files = plot_deg_heatmap(tpm_df, sig, sample_groups, plots_dir / "deg_heatmap", top_n_heatmap, palette)
        enrich_files = plot_enrichment_bubble(enrich_df, plots_dir / "enrichment_bubble", top_n_enrich, palette)

    up_df = sig[sig["log2FoldChange"] > 0]
    down_df = sig[sig["log2FoldChange"] < 0]
    top_deg_rows = sig.head(20).to_dict(orient="records")
    top_enrich_rows = enrich_df.head(15).to_dict(orient="records") if not enrich_df.empty else []

    def _deg_table_html() -> str:
        trs = []
        for r in top_deg_rows:
            lfc = pd.to_numeric(r.get("log2FoldChange"), errors="coerce")
            padj = pd.to_numeric(r.get("padj"), errors="coerce")
            pval = pd.to_numeric(r.get("pvalue"), errors="coerce")
            if pd.isna(padj) or pd.isna(lfc):
                badge = "<span class='tag ns'>NA</span>"
            elif padj < padj_threshold and (lfc > 0 if log2fc_threshold == 0 else lfc >= log2fc_threshold):
                badge = "<span class='tag up'>UP</span>"
            elif padj < padj_threshold and (lfc < 0 if log2fc_threshold == 0 else lfc <= -log2fc_threshold):
                badge = "<span class='tag down'>DOWN</span>"
            else:
                badge = "<span class='tag ns'>NS</span>"
            lfc_s = f"{float(lfc):.3f}" if pd.notna(lfc) else "NA"
            p_s = f"{float(pval):.2e}" if pd.notna(pval) else "NA"
            q_s = f"{float(padj):.2e}" if pd.notna(padj) else "NA"
            trs.append(
                f"<tr><td><code>{html.escape(str(r.get('gene_id')))}</code></td>"
                f"<td>{float(r.get('baseMean', 0)):.2f}</td>"
                f"<td>{lfc_s}</td>"
                f"<td>{p_s}</td>"
                f"<td>{q_s}</td><td>{badge}</td></tr>"
            )
        return "\n".join(trs)

    def _enrich_table_html() -> str:
        if not top_enrich_rows:
            return "<tr><td colspan='6'>No enrichment results available / 暂无富集结果</td></tr>"
        trs = []
        for r in top_enrich_rows:
            trs.append(
                f"<tr><td>{html.escape(str(r.get('ontology', '')))}</td>"
                f"<td><code>{html.escape(str(r.get('term_id', '')))}</code></td>"
                f"<td>{html.escape(str(r.get('term_name', '')))}</td>"
                f"<td>{int(r.get('count', 0))}/{int(r.get('bg_count', 0))}</td>"
                f"<td>{float(r.get('rich_factor', 0)):.3f}</td>"
                f"<td>{float(r.get('padj', 1)):.2e}</td></tr>"
            )
        return "\n".join(trs)

    repro_text = html.escape(json.dumps(repro_bundle or {}, indent=2, ensure_ascii=False))
    effect_note = ""
    if local_effect:
        effect_note = (
            "<p>本地探索性分析。检验和筛选均使用处理组减对照组的 log₂(归一化计数 + 1) 均值差。"
            "旧版加 0.5 的均值比取对数后另存为 log2RatioOfMeans。</p>"
            "<p>Local exploratory analysis. Both the moderated t test and the effect cutoff use "
            "the difference in mean log₂(normalized counts + 1) between treatment and control. "
            "The separate log2RatioOfMeans column retains the earlier log₂ ratio of arithmetic "
            "means with 0.5 added to each.</p>"
        )
    report_html_content = f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>PhytoFlow Report — {html.escape(job_name)}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", "PingFang SC", "Microsoft YaHei", sans-serif; margin: 0; background: #F8FAFC; color: #0F172A; line-height: 1.55; }}
  .hero {{ background: linear-gradient(135deg, #064E3B 0%, #0F766E 60%, #155E75 100%); color: white; padding: 28px 36px; }}
  .hero h1 {{ margin: 0 0 6px; font-size: 24px; }}
  .hero p {{ margin: 0; opacity: 0.9; font-size: 13.5px; }}
  .wrap {{ max-width: 1180px; margin: 24px auto; padding: 0 20px 48px; }}
  .kpis {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(180px, 1fr)); gap: 14px; margin-bottom: 24px; }}
  .kpi {{ background: white; border: 1px solid #E2E8F0; border-radius: 12px; padding: 16px 18px; box-shadow: 0 1px 3px rgba(15,23,42,0.04); }}
  .kpi .lbl {{ font-size: 12px; color: #64748B; }}
  .kpi .val {{ font-size: 26px; font-weight: 700; margin-top: 4px; color: #0F172A; }}
  .kpi .val.up {{ color: #DC2626; }}
  .kpi .val.down {{ color: #2563EB; }}
  .card {{ background: white; border: 1px solid #E2E8F0; border-radius: 14px; padding: 20px 24px; margin-bottom: 20px; }}
  .card h2 {{ margin: 0 0 14px; font-size: 17px; border-left: 4px solid #0F766E; padding-left: 10px; }}
  .grid2 {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(460px, 1fr)); gap: 18px; }}
  img.fig {{ width: 100%; border-radius: 8px; border: 1px solid #E2E8F0; background: white; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 13px; }}
  th, td {{ padding: 8px 10px; border-bottom: 1px solid #E2E8F0; text-align: left; }}
  th {{ background: #F1F5F9; font-weight: 600; }}
  .tag {{ display: inline-block; padding: 2px 8px; border-radius: 999px; font-size: 11px; font-weight: 600; }}
  .tag.up {{ background: #FEE2E2; color: #B91C1C; }}
  .tag.down {{ background: #DBEAFE; color: #1D4ED8; }}
  .tag.ns {{ background: #E2E8F0; color: #475569; }}
  pre {{ background: #0F172A; color: #E2E8F0; padding: 14px; border-radius: 10px; overflow-x: auto; font-size: 12px; }}
  {STUDY_STYLE}
</style>
</head>
<body>
  <div class="hero">
    <h1>PhytoFlow 植物转录组全自动分析报告 / Plant RNA-seq Report</h1>
    <p>Project: {html.escape(job_name)} &nbsp;|&nbsp; Job ID: {html.escape(job_id)} &nbsp;|&nbsp; Comparison: {html.escape(treatment_group)} vs {html.escape(control_group)} (|{effect_label}| &ge; {log2fc_threshold}, padj &lt; {padj_threshold})</p>
  </div>
  <div class="wrap">
    {study_note(repro_bundle,"leaves")}
    <div class="kpis">
      <div class="kpi"><div class="lbl">定量基因总数 / Quantified Genes</div><div class="val">{len(tpm_df)}</div></div>
      <div class="kpi"><div class="lbl">样本数 / Samples</div><div class="val">{len(tpm_df.columns) - 1}</div></div>
      <div class="kpi"><div class="lbl">显著上调 / Upregulated</div><div class="val up">{len(up_df)}</div></div>
      <div class="kpi"><div class="lbl">显著下调 / Downregulated</div><div class="val down">{len(down_df)}</div></div>
      <div class="kpi"><div class="lbl">富集条目 (FDR &lt; 0.05)</div><div class="val">{fdr_count if fdr_count is not None else "—"}</div></div>
    </div>

    <div class="card">
      <h2>1. 样本聚类与差异火山图 / Sample PCA &amp; Volcano Plot</h2>
      {effect_note}
      <div class="grid2">
        <div><img class="fig" src="{_img_to_data_uri(pca_files['png'])}" alt="PCA Plot" /></div>
        <div><img class="fig" src="{_img_to_data_uri(volcano_files['png'])}" alt="Volcano Plot" /></div>
      </div>
    </div>

    <div class="card">
      <h2>2. 差异表达热图与功能富集 / DEG Heatmap &amp; GO/KEGG Enrichment</h2>
      <div class="grid2">
        <div><img class="fig" src="{_img_to_data_uri(heatmap_files['png'])}" alt="DEG Heatmap" /></div>
        <div><img class="fig" src="{_img_to_data_uri(enrich_files['png'])}" alt="Enrichment Bubble" /></div>
      </div>
    </div>

    <div class="card">
      <h2>3. Top 20 显著差异表达基因 / Top Differentially Expressed Genes</h2>
      <table>
        <thead><tr><th>Gene ID</th><th>BaseMean</th><th>{effect_label}</th><th>P-value</th><th>Adjusted P (FDR)</th><th>Status</th></tr></thead>
        <tbody>{_deg_table_html()}</tbody>
      </table>
    </div>

    <div class="card">
      <h2>4. 功能富集结果 · 最多 15 条 / GO &amp; KEGG hits · up to 15</h2>
      <p>{enrichment_counts.report_note(enrichment)}</p>
      <table>
        <thead><tr><th>Ontology</th><th>Term ID</th><th>Term Name</th><th>Count/BG</th><th>Rich Factor</th><th>FDR</th></tr></thead>
        <tbody>{_enrich_table_html()}</tbody>
      </table>
    </div>

    <div class="card">
      <h2>5. 可复现性快照 / Reproducibility Bundle</h2>
      <pre>{repro_text}</pre>
    </div>
  </div>
</body>
</html>
"""
    report_path = results_dir / "report.html"
    report_path.write_text(report_html_content, encoding="utf-8")

    return {
        "report_html": str(report_path),
        "plots": {
            "pca_svg": pca_files["svg"],
            "pca_png": pca_files["png"],
            "volcano_svg": volcano_files["svg"],
            "volcano_png": volcano_files["png"],
            "heatmap_svg": heatmap_files["svg"],
            "heatmap_png": heatmap_files["png"],
            "enrichment_svg": enrich_files["svg"],
            "enrichment_png": enrich_files["png"],
        },
        "counts": {"up": len(up_df), "down": len(down_df)},
        "enrichment": enrichment,
    }
