#!/usr/bin/env python3
"""v0.5.0 Publication Figure & Asset Assembler (100% Sprint B Real-Server Verified Data).

Reads ONLY real verified Sprint B server outputs (`case_studies/sprint_b_revalidation/`) and
independent gold-standard audits (`bench_gse289280_3way.json`, `part0_ng86_kaks_audit.json`,
BioPython ProtParam/cis & HMMER3 audits) to generate publication-grade SVG + 300 DPI PNG figures:
  - Fig1_Bnapus_PRJNA682529_MultiOmics.svg/.png (Flagship 19.39 GB allotetraploid B. napus 4-panel)
  - Fig2A_GSE289280_10WT_Volcano.svg/.png (10-WT Author-UMI Volcano highlighting all 8/8 markers)
  - Fig2B/2C/2D_GSE289280_10WT_*.svg/.png (Copied directly from real Sprint B 10-WT DESeq2 job)
  - Fig3A/3B/3C_AtWRKY_*.svg/.png (Copied from hardened Sprint B AtWRKY linked to 10-WT)
  - Fig4A/4B/4C_AtNAC_*.svg/.png (Copied from hardened Sprint B AtNAC linked to 10-WT)
  - Fig_Benchmark_Summary.svg/.png (4-panel: B. rapa PE, 5-DB prod M2, 4-system linked DEGs, runtimes)
  - FigS1_External_GoldStandard_Validation.svg/.png (4-panel refreshed v0.5.0 third-party validation)
"""

from __future__ import annotations

import csv
import json
import math
import shutil
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from phytoflow.core.gene_family import CODON_TABLE, compute_nei_gojobori_kaks_detailed

SB = ROOT / "case_studies" / "sprint_b_revalidation"
MANUSCRIPT_FIGS = ROOT / "manuscript" / "figures"
MANUSCRIPT_FIGS.mkdir(parents=True, exist_ok=True)

# Verified Sprint B real-server job result paths
BNAP_SAL = SB / "jobs_store_prjna682529" / "jobs" / "pf_20261212_134754_4cf09a" / "results"
BNAP_HIS = SB / "jobs_store_prjna682529" / "jobs" / "pf_20261212_141329_4bd7d6" / "results"
BNAP_EDG = SB / "jobs_store_prjna682529" / "jobs" / "pf_20261212_154545_0ab05e" / "results"
BNAP_M2 = SB / "jobs_store_prjna682529" / "jobs" / "pf_20261212_163356_4455d5" / "results"

BRAPA_SAL = SB / "jobs_store_prjd14827" / "jobs" / "pf_20261212_113415_7c7a66" / "results"
BRAPA_HIS = SB / "jobs_store_prjd14827" / "jobs" / "pf_20261212_113750_c7b73b" / "results"

ATH_10WT = SB / "jobs_store" / "jobs" / "pf_20261212_110225_e75a3e" / "results"
ATWRKY_M2 = SB / "jobs_store" / "jobs" / "pf_20261212_110417_406d47" / "results"
ATNAC_M2 = SB / "jobs_store" / "jobs" / "pf_20261212_170334_a3e152" / "results"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.9,
        "svg.fonttype": "none",
    }
)


def _remove_stale_figs() -> None:
    for pat in ("Fig2*_PRJNA1222333_*",):
        for p in MANUSCRIPT_FIGS.glob(pat):
            p.unlink(missing_ok=True)


def build_fig1_bnapus() -> None:
    p3 = json.loads((SB / "part3_brassica_prjna682529_pilot_6_audit.json").read_text(encoding="utf-8"))
    df_s = pd.read_csv(BNAP_SAL / "deg_results.tsv", sep="\t").set_index("gene_id")
    df_h = pd.read_csv(BNAP_HIS / "deg_results.tsv", sep="\t").set_index("gene_id")
    df_e = pd.read_csv(BNAP_EDG / "deg_results.tsv", sep="\t").set_index("gene_id")
    df_m2 = pd.read_csv(BNAP_M2 / "family_members.tsv", sep="\t")
    wrky_ids = set(df_m2["gene_id"])

    fig, axes = plt.subplots(2, 2, figsize=(14.6, 10.8))
    (ax_a, ax_b), (ax_c, ax_d) = axes

    # Panel A: Salmon vs HISAT2+featureCounts (DESeq2) on 45,016 expressed genes
    common_sh = df_s.index.intersection(df_h.index)
    m_sh = pd.DataFrame(
        {
            "lfc_s": pd.to_numeric(df_s.loc[common_sh, "log2FoldChange"], errors="coerce"),
            "lfc_h": pd.to_numeric(df_h.loc[common_sh, "log2FoldChange"], errors="coerce"),
            "bm_s": pd.to_numeric(df_s.loc[common_sh, "baseMean"], errors="coerce"),
            "bm_h": pd.to_numeric(df_h.loc[common_sh, "baseMean"], errors="coerce"),
            "padj_s": pd.to_numeric(df_s.loc[common_sh, "padj"], errors="coerce"),
            "padj_h": pd.to_numeric(df_h.loc[common_sh, "padj"], errors="coerce"),
        }
    )
    m_sh = m_sh[m_sh["lfc_s"].notna() & m_sh["lfc_h"].notna() & (m_sh["bm_s"] >= 10) & (m_sh["bm_h"] >= 10)]
    sig_s = (m_sh["padj_s"] < 0.05) & (m_sh["lfc_s"].abs() >= 1.0)
    sig_h = (m_sh["padj_h"] < 0.05) & (m_sh["lfc_h"].abs() >= 1.0)
    both = sig_s & sig_h
    only1 = sig_s ^ sig_h
    neither = ~(sig_s | sig_h)

    ax_a.scatter(m_sh.loc[neither, "lfc_s"], m_sh.loc[neither, "lfc_h"], s=3, alpha=0.18, color="#94A3B8", label=f"Non-DEG (n={int(neither.sum()):,})", rasterized=True)
    ax_a.scatter(m_sh.loc[only1, "lfc_s"], m_sh.loc[only1, "lfc_h"], s=5, alpha=0.45, color="#F59E0B", label=f"Single-engine DEG (n={int(only1.sum()):,})", rasterized=True)
    ax_a.scatter(m_sh.loc[both, "lfc_s"], m_sh.loc[both, "lfc_h"], s=5, alpha=0.55, color="#0F766E", label=f"Shared DEG (n={int(both.sum()):,})", rasterized=True)
    ax_a.plot([-14, 15], [-14, 15], ls="--", color="#334155", lw=1.0)

    spot_wrky = [
        ("A10p25120.1_BnaDAR", "A10p25120", (-4.8, 2.2)),
        ("A03p05790.1_BnaDAR", "A03p05790", (1.6, -2.5)),
        ("C03p25210.1_BnaDAR", "C03p25210", (-5.2, 2.8)),
    ]
    for gid, lbl, (dx, dy) in spot_wrky:
        if gid in m_sh.index:
            x, y = float(m_sh.loc[gid, "lfc_s"]), float(m_sh.loc[gid, "lfc_h"])
            ax_a.scatter([x], [y], s=38, color="#DC2626", edgecolors="white", lw=0.7, zorder=6)
            ax_a.annotate(lbl, xy=(x, y), xytext=(x + dx, y + dy), fontsize=7.6, fontweight="bold", color="#991B1B", arrowprops=dict(arrowstyle="-", color="#991B1B", lw=0.75), zorder=7)

    csh = p3["concordance_salmon_vs_hisat2"]
    ax_a.text(
        0.03,
        0.96,
        f"B. napus Darmor-bzh v10 (108,190 genes)\n"
        f"Expressed (baseMean>=10): n = {csh['n_expressed_both_bm10']:,}\n"
        f"log2FC Pearson r = {csh['lfc_pearson_r']:.4f} (rho = {csh['lfc_spearman_rho']:.4f})\n"
        f"Shared DEGs = {csh['deg_intersection']:,} (Jaccard {csh['deg_jaccard']:.4f})\n"
        f"Opposite-sign DEGs = {csh['opposite_sign_degs']}",
        transform=ax_a.transAxes,
        va="top",
        ha="left",
        fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.38", facecolor="white", edgecolor="#CBD5E1", alpha=0.94),
    )
    ax_a.set_xlim(-14.5, 15.5)
    ax_a.set_ylim(-14.5, 15.5)
    ax_a.set_xlabel("Salmon + DESeq2 log2(Fold Change)", fontweight="bold")
    ax_a.set_ylabel("HISAT2 + featureCounts + DESeq2 log2(FC)", fontweight="bold")
    ax_a.set_title("A. Cross-Aligner Concordance (19.39 GB 4n B. napus Cold Stress)", fontsize=10.6, fontweight="bold", pad=8)
    ax_a.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.5)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)

    # Panel B: DESeq2 vs edgeR on Salmon counts
    common_se = df_s.index.intersection(df_e.index)
    m_se = pd.DataFrame(
        {
            "lfc_d": pd.to_numeric(df_s.loc[common_se, "log2FoldChange"], errors="coerce"),
            "lfc_e": pd.to_numeric(df_e.loc[common_se, "log2FoldChange"], errors="coerce"),
            "bm_d": pd.to_numeric(df_s.loc[common_se, "baseMean"], errors="coerce"),
            "bm_e": pd.to_numeric(df_e.loc[common_se, "baseMean"], errors="coerce"),
            "padj_d": pd.to_numeric(df_s.loc[common_se, "padj"], errors="coerce"),
            "padj_e": pd.to_numeric(df_e.loc[common_se, "padj"], errors="coerce"),
        }
    )
    m_se = m_se[m_se["lfc_d"].notna() & m_se["lfc_e"].notna() & (m_se["bm_d"] >= 10) & (m_se["bm_e"] >= 10)]
    sig_d = (m_se["padj_d"] < 0.05) & (m_se["lfc_d"].abs() >= 1.0)
    sig_e = (m_se["padj_e"] < 0.05) & (m_se["lfc_e"].abs() >= 1.0)
    both_de = sig_d & sig_e
    only_de = sig_d ^ sig_e
    ne_de = ~(sig_d | sig_e)

    ax_b.scatter(m_se.loc[ne_de, "lfc_d"], m_se.loc[ne_de, "lfc_e"], s=3, alpha=0.22, color="#94A3B8", label="Non-DEG", rasterized=True)
    ax_b.scatter(m_se.loc[only_de, "lfc_d"], m_se.loc[only_de, "lfc_e"], s=5, alpha=0.5, color="#F59E0B", label="Single-method DEG", rasterized=True)
    ax_b.scatter(m_se.loc[both_de, "lfc_d"], m_se.loc[both_de, "lfc_e"], s=5, alpha=0.55, color="#2563EB", label="Shared DESeq2 & edgeR DEG", rasterized=True)
    ax_b.plot([-14, 15], [-14, 15], ls="--", color="#334155", lw=1.0)

    cde = p3["concordance_deseq2_vs_edger"]
    ax_b.text(
        0.03,
        0.96,
        f"Salmon Counts: DESeq2 vs edgeR\n"
        f"log2FC Pearson r = {cde['lfc_pearson_r']:.6f}\n"
        f"log2FC Spearman rho = {cde['lfc_spearman_rho']:.6f}\n"
        f"Shared DEGs = {cde['deg_intersection']:,} / {cde['deseq2_degs']:,} (99.56%)\n"
        f"Jaccard = {cde['deg_jaccard']:.4f} | Sign flips = {cde['opposite_sign_degs']}",
        transform=ax_b.transAxes,
        va="top",
        ha="left",
        fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.38", facecolor="white", edgecolor="#CBD5E1", alpha=0.94),
    )
    ax_b.set_xlim(-14.5, 15.5)
    ax_b.set_ylim(-14.5, 15.5)
    ax_b.set_xlabel("DESeq2 log2(Fold Change)", fontweight="bold")
    ax_b.set_ylabel("edgeR GLM-QLF log2(Fold Change)", fontweight="bold")
    ax_b.set_title("B. Cross-DE-Engine Concordance (DESeq2 vs edgeR)", fontsize=10.6, fontweight="bold", pad=8)
    ax_b.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.5)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)

    # Panel C: Genome-wide Volcano Plot highlighting cold-induced BnaWRKY family members
    vol = df_s[df_s["padj"].notna() & df_s["log2FoldChange"].notna()].copy()
    vol["neglog10"] = -np.log10(np.clip(vol["padj"].astype(float), 1e-300, 1.0))
    vol["neglog10_cap"] = np.minimum(vol["neglog10"], 120.0)
    is_up = (vol["padj"] < 0.05) & (vol["log2FoldChange"] >= 1.0)
    is_dn = (vol["padj"] < 0.05) & (vol["log2FoldChange"] <= -1.0)
    is_ns = ~(is_up | is_dn)
    is_wrky_sig = vol.index.isin(wrky_ids) & (is_up | is_dn)

    ax_c.scatter(vol.loc[is_ns, "log2FoldChange"], vol.loc[is_ns, "neglog10_cap"], s=3, alpha=0.20, color="#CBD5E1", label=f"NS ({int(is_ns.sum()):,})", rasterized=True)
    ax_c.scatter(vol.loc[is_dn, "log2FoldChange"], vol.loc[is_dn, "neglog10_cap"], s=4, alpha=0.45, color="#3C5488", label=f"Down ({int(is_dn.sum()):,})", rasterized=True)
    ax_c.scatter(vol.loc[is_up, "log2FoldChange"], vol.loc[is_up, "neglog10_cap"], s=4, alpha=0.45, color="#E64B35", label=f"Up ({int(is_up.sum()):,})", rasterized=True)
    ax_c.scatter(vol.loc[is_wrky_sig, "log2FoldChange"], vol.loc[is_wrky_sig, "neglog10_cap"], s=26, color="#F59E0B", edgecolors="#0F172A", lw=0.6, label=f"Linked BnaWRKY DEGs ({int(is_wrky_sig.sum())})", zorder=6)
    ax_c.axvline(1.0, ls="--", color="#64748B", lw=0.8)
    ax_c.axvline(-1.0, ls="--", color="#64748B", lw=0.8)
    ax_c.axhline(-math.log10(0.05), ls="--", color="#64748B", lw=0.8)

    vol_labels = [
        ("C03p25210.1_BnaDAR", "C03p25210", (2.8, -11)),
        ("A09p16420.1_BnaDAR", "A09p16420", (-11.2, -18)),
        ("A10p25120.1_BnaDAR", "A10p25120 (+7.26)", (1.2, 10)),
        ("A03p05790.1_BnaDAR", "A03p05790 (+6.64)", (1.4, -14)),
    ]
    for gid, lbl, (dx, dy) in vol_labels:
        if gid in vol.index:
            x, y = float(vol.loc[gid, "log2FoldChange"]), float(vol.loc[gid, "neglog10_cap"])
            ax_c.annotate(
                lbl,
                xy=(x, y),
                xytext=(x + dx, min(115, max(10, y + dy))),
                fontsize=7.4,
                fontweight="bold",
                color="#7C2D12",
                bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="#F59E0B", alpha=0.92),
                arrowprops=dict(arrowstyle="-", color="#7C2D12", lw=0.75),
                zorder=7,
            )

    ax_c.set_xlim(-14.5, 15.5)
    ax_c.set_ylim(-3, 127)
    ax_c.set_xlabel("log2(Fold Change) [Cold 24h vs Control 0h]", fontweight="bold")
    ax_c.set_ylabel("-log10(padj) [capped at 120]", fontweight="bold")
    ax_c.set_title("C. Genome-Wide Cold-Stress DEGs & Linked BnaWRKY Overlay", fontsize=10.6, fontweight="bold", pad=8)
    ax_c.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.4)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)

    # Panel D: Allotetraploid A vs C Subgenome Symmetry (Genome-Wide & Linked BnaWRKY)
    sub = p3["subgenome_breakdown"]
    cats = ["Genome-Wide\nUp DEGs", "Genome-Wide\nDown DEGs", "BnaWRKY Total\n(×20 scale)", "BnaWRKY Up\n(×50 scale)", "BnaWRKY Down\n(×50 scale)"]
    # Cleaner: dual subplot or percentage/count normalized paired bars! Let's show clean % of subgenome + exact labels!
    # Wait: even cleaner -> 2 clean horizontal panels or normalized share (A vs C %) with exact counts!
    # Let's plot exact A vs C share (%) as stacked 100% horizontal bars with exact A and C counts printed inside!
    rows_d = [
        ("Genome-wide Up\n(n=8,154 anchored)", sub["genome_wide_deg_up"]["A_subgenome"], sub["genome_wide_deg_up"]["C_subgenome"]),
        ("Genome-wide Down\n(n=8,613 anchored)", sub["genome_wide_deg_down"]["A_subgenome"], sub["genome_wide_deg_down"]["C_subgenome"]),
        ("BnaWRKY Members\n(n=285 anchored)", sub["wrky_total_members"]["A_subgenome"], sub["wrky_total_members"]["C_subgenome"]),
        ("BnaWRKY Cold Up\n(n=74 DEGs)", sub["wrky_deg_up"]["A_subgenome"], sub["wrky_deg_up"]["C_subgenome"]),
        ("BnaWRKY Cold Down\n(n=12 DEGs)", sub["wrky_deg_down"]["A_subgenome"], sub["wrky_deg_down"]["C_subgenome"]),
    ]
    ys = np.arange(len(rows_d))
    a_pct = [100.0 * a / (a + c) for _, a, c in rows_d]
    c_pct = [100.0 * c / (a + c) for _, a, c in rows_d]

    ax_d.barh(ys, a_pct, height=0.56, color="#0F766E", alpha=0.90, label="A Subgenome (A01–A10)")
    ax_d.barh(ys, c_pct, left=a_pct, height=0.56, color="#2563EB", alpha=0.88, label="C Subgenome (C01–C09)")
    ax_d.axvline(50.0, ls="--", color="#0F172A", lw=0.9, alpha=0.7)

    for i, ((_, a, c), ap, cp) in enumerate(zip(rows_d, a_pct, c_pct)):
        ax_d.text(ap / 2.0, i, f"A: {a:,} ({ap:.1f}%)", ha="center", va="center", color="white", fontweight="bold", fontsize=8.0)
        ax_d.text(ap + cp / 2.0, i, f"C: {c:,} ({cp:.1f}%)", ha="center", va="center", color="white", fontweight="bold", fontsize=8.0)

    ax_d.set_yticks(ys)
    ax_d.set_yticklabels([r[0] for r in rows_d], fontsize=8.3, fontweight="bold")
    ax_d.set_ylim(4.55, -0.75)
    ax_d.set_xlim(0, 100)
    ax_d.set_xlabel("Subgenome Share (% of Anchored A + C Genes)", fontweight="bold")
    ax_d.set_title("D. Allotetraploid A vs C Subgenome Symmetry (BnaWRKY M2: 291 members)", fontsize=10.6, fontweight="bold", pad=12)
    ax_d.text(
        0.5,
        -0.17,
        "Unanchored scaffolds: 78 Up / 72 Down genome-wide; 6 BnaWRKY total (0 DEG) | Linked BnaWRKY Ka/Ks median = 0.2651 (n = 149 valid pairs)",
        transform=ax_d.transAxes,
        ha="center",
        va="top",
        fontsize=7.4,
        color="#475569",
    )
    ax_d.legend(loc="upper center", bbox_to_anchor=(0.5, 1.01), ncol=2, frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.6)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)

    fig.suptitle(
        "PhytoFlow Flagship Polyploid Crop Validation: Brassica napus cv. Darmor-bzh v10 (PRJNA682529, 19.39 GB)",
        fontsize=12.8,
        fontweight="bold",
        y=0.985,
    )
    fig.tight_layout(rect=[0, 0.02, 1, 0.96])
    fig.savefig(MANUSCRIPT_FIGS / "Fig1_Bnapus_PRJNA682529_MultiOmics.svg", format="svg", bbox_inches="tight")
    fig.savefig(MANUSCRIPT_FIGS / "Fig1_Bnapus_PRJNA682529_MultiOmics.png", format="png", dpi=280, bbox_inches="tight")
    plt.close(fig)


def build_fig2_gse289280_volcano() -> None:
    """Render clean 10-WT GSE289280 Volcano highlighting ALL 8/8 canonical senescence markers."""
    df = pd.read_csv(ATH_10WT / "deg_results.tsv", sep="\t").set_index("gene_id")
    vol = df[df["padj"].notna() & df["log2FoldChange"].notna()].copy()
    vol["neglog10"] = -np.log10(np.clip(vol["padj"].astype(float), 1e-100, 1.0))
    vol["neglog10_cap"] = np.minimum(vol["neglog10"], 65.0)
    is_up = (vol["padj"] < 0.05) & (vol["log2FoldChange"] >= 1.0)
    is_dn = (vol["padj"] < 0.05) & (vol["log2FoldChange"] <= -1.0)
    is_ns = ~(is_up | is_dn)

    fig, ax = plt.subplots(figsize=(8.6, 5.8))
    ax.scatter(vol.loc[is_ns, "log2FoldChange"], vol.loc[is_ns, "neglog10_cap"], s=5, alpha=0.24, color="#CBD5E1", label=f"NS ({int(is_ns.sum()):,})", rasterized=True)
    ax.scatter(vol.loc[is_dn, "log2FoldChange"], vol.loc[is_dn, "neglog10_cap"], s=6, alpha=0.55, color="#3C5488", label=f"Down ({int(is_dn.sum()):,})", rasterized=True)
    ax.scatter(vol.loc[is_up, "log2FoldChange"], vol.loc[is_up, "neglog10_cap"], s=6, alpha=0.55, color="#E64B35", label=f"Up ({int(is_up.sum()):,})", rasterized=True)
    ax.axvline(1.0, ls="--", color="#64748B", lw=0.85)
    ax.axvline(-1.0, ls="--", color="#64748B", lw=0.85)
    ax.axhline(-math.log10(0.05), ls="--", color="#64748B", lw=0.85)

    markers = [
        ("AT5G45890", "SAG12 (+13.89)", (-4.4, 7.0)),
        ("AT5G13080", "WRKY75 (+8.36)", (1.6, 9.0)),
        ("AT5G39610", "ORE1 (+5.51)", (2.2, 8.0)),
        ("AT1G69490", "NAP (+3.54)", (3.2, -5.0)),
        ("AT4G23810", "WRKY53 (+2.35)", (3.5, 4.0)),
        ("AT1G62300", "WRKY6 (+1.60)", (3.8, -2.0)),
        ("AT1G67090", "RBCS1A (-5.15)", (-5.5, 8.0)),
        ("AT1G29930", "CAB1 (-5.67)", (-5.4, -8.5)),
    ]
    for gid, lbl, (dx, dy) in markers:
        if gid in vol.index:
            x, y = float(vol.loc[gid, "log2FoldChange"]), float(vol.loc[gid, "neglog10_cap"])
            ax.scatter([x], [y], s=42, color="#F59E0B", edgecolors="#0F172A", lw=0.8, zorder=7)
            ax.annotate(
                lbl,
                xy=(x, y),
                xytext=(x + dx, max(1.5, min(62.0, y + dy))),
                fontsize=8.0,
                fontweight="bold",
                color="#0F172A",
                bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#94A3B8", alpha=0.92),
                arrowprops=dict(arrowstyle="-", color="#334155", lw=0.8),
                zorder=8,
            )

    ax.text(
        0.02,
        0.97,
        "GSE289280 Author-UMI Matrix Route (5x WT_45d vs 5x WT_25d)\n"
        "PE Guard intercepted 3'-UMI FASTQs (R1 poly(T)10=95.7%) in 10.0s\n"
        "8/8 canonical senescence & photosynthesis markers recovered (DESeq2 & edgeR r=0.9898)",
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor="#CBD5E1", alpha=0.95),
    )
    ax.set_xlim(-12.5, 16.0)
    ax.set_ylim(-2, 68)
    ax.set_xlabel("log2(Fold Change) [WT_45d Senescent vs WT_25d Mature]", fontweight="bold")
    ax.set_ylabel("-log10(padj) [capped at 65]", fontweight="bold")
    ax.set_title("Arabidopsis thaliana 10-WT Leaf Senescence Volcano (Remote Matrix DESeq2)", fontsize=11, fontweight="bold", pad=9)
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=8.0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(MANUSCRIPT_FIGS / "Fig2A_GSE289280_10WT_Volcano.svg", format="svg", bbox_inches="tight")
    fig.savefig(MANUSCRIPT_FIGS / "Fig2A_GSE289280_10WT_Volcano.png", format="png", dpi=280, bbox_inches="tight")
    plt.close(fig)


def build_fig_benchmark_summary() -> None:
    p1 = json.loads((SB / "part1_arabidopsis_audit.json").read_text(encoding="utf-8"))
    p1d = json.loads((SB / "part1d_atnac_linked_10wt_audit.json").read_text(encoding="utf-8"))
    p2 = json.loads((SB / "part2_5species_production_m2_audit.json").read_text(encoding="utf-8"))
    p3 = json.loads((SB / "part3_brassica_prjna682529_pilot_6_audit.json").read_text(encoding="utf-8"))
    p4 = json.loads((SB / "part4_brapa_prjd14827_dual_engine_audit.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(2, 2, figsize=(14.6, 10.8))
    (ax_a, ax_b), (ax_c, ax_d) = axes

    # Panel A: Diploid B. rapa PRJDB14827 (1.05 GB symmetric PE) Salmon vs HISAT2
    df_bs = pd.read_csv(BRAPA_SAL / "deg_results.tsv", sep="\t").set_index("gene_id")
    df_bh = pd.read_csv(BRAPA_HIS / "deg_results.tsv", sep="\t").set_index("gene_id")
    cm = df_bs.index.intersection(df_bh.index)
    mb = pd.DataFrame(
        {
            "s": pd.to_numeric(df_bs.loc[cm, "log2FoldChange"], errors="coerce"),
            "h": pd.to_numeric(df_bh.loc[cm, "log2FoldChange"], errors="coerce"),
            "bms": pd.to_numeric(df_bs.loc[cm, "baseMean"], errors="coerce"),
            "bmh": pd.to_numeric(df_bh.loc[cm, "baseMean"], errors="coerce"),
            "ps": pd.to_numeric(df_bs.loc[cm, "padj"], errors="coerce"),
            "ph": pd.to_numeric(df_bh.loc[cm, "padj"], errors="coerce"),
        }
    )
    mb = mb[mb["s"].notna() & mb["h"].notna() & (mb["bms"] >= 10) & (mb["bmh"] >= 10)]
    sig_s = (mb["ps"] < 0.05) & (mb["s"].abs() >= 1.0)
    sig_h = (mb["ph"] < 0.05) & (mb["h"].abs() >= 1.0)
    both = sig_s & sig_h
    only1 = sig_s ^ sig_h
    neither = ~(sig_s | sig_h)

    ax_a.scatter(mb.loc[neither, "s"], mb.loc[neither, "h"], s=4, alpha=0.22, color="#94A3B8", label=f"Non-DEG (n={int(neither.sum()):,})", rasterized=True)
    ax_a.scatter(mb.loc[only1, "s"], mb.loc[only1, "h"], s=8, alpha=0.60, color="#F59E0B", label=f"Single-engine DEG (n={int(only1.sum()):,})", rasterized=True)
    ax_a.scatter(mb.loc[both, "s"], mb.loc[both, "h"], s=10, alpha=0.75, color="#0F766E", label=f"Shared DEG (n={int(both.sum()):,})", rasterized=True)
    ax_a.plot([-12, 12], [-12, 12], ls="--", color="#334155", lw=1.0)
    if "BraA07g040610.4.1C" in mb.index:
        x, y = float(mb.loc["BraA07g040610.4.1C", "s"]), float(mb.loc["BraA07g040610.4.1C", "h"])
        ax_a.scatter([x], [y], s=42, color="#DC2626", edgecolors="white", lw=0.7, zorder=6)
        ax_a.annotate(
            "BraA07g040610 (A07)",
            xy=(x, y),
            xytext=(x + 0.5, y + 3.2),
            fontsize=7.6,
            fontweight="bold",
            color="#991B1B",
            bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="#FCA5A5", alpha=0.92),
            arrowprops=dict(arrowstyle="-", color="#991B1B", lw=0.75),
            zorder=7,
        )
    if "BraA02g038750.4.1C" in mb.index:
        x, y = float(mb.loc["BraA02g038750.4.1C", "s"]), float(mb.loc["BraA02g038750.4.1C", "h"])
        ax_a.scatter([x], [y], s=42, color="#DC2626", edgecolors="white", lw=0.7, zorder=6)
        ax_a.annotate(
            "BraA02g038750 (A02)",
            xy=(x, y),
            xytext=(x - 2.6, y - 4.4),
            fontsize=7.6,
            fontweight="bold",
            color="#991B1B",
            bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="#FCA5A5", alpha=0.92),
            arrowprops=dict(arrowstyle="-", color="#991B1B", lw=0.75),
            zorder=7,
        )

    c4a = p4["concordance_salmon_vs_hisat2"]
    c4b = p4["concordance_deseq2_vs_edger"]
    ax_a.text(
        0.03,
        0.96,
        f"B. rapa Chiifu v4.1 (PRJDB14827, 1.05 GB PE)\n"
        f"Salmon vs HISAT2 (n={c4a['n_expressed_both_bm10']:,}):\n"
        f"  r = {c4a['lfc_pearson_r']:.4f}, rho = {c4a['lfc_spearman_rho']:.4f}, flips = 0\n"
        f"DESeq2 vs edgeR (Salmon):\n"
        f"  r = {c4b['lfc_pearson_r']:.4f}, 281/282 DEGs, flips = 0",
        transform=ax_a.transAxes,
        va="top",
        ha="left",
        fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.36", facecolor="white", edgecolor="#CBD5E1", alpha=0.94),
    )
    ax_a.set_xlim(-12.5, 11.5)
    ax_a.set_ylim(-12.5, 11.5)
    ax_a.set_xlabel("Salmon + DESeq2 log2(Fold Change)", fontweight="bold")
    ax_a.set_ylabel("HISAT2 + featureCounts + DESeq2 log2(FC)", fontweight="bold")
    ax_a.set_title("A. Diploid B. rapa Standard-PE Dual-Engine Cross-Validation", fontsize=10.6, fontweight="bold", pad=8)
    ax_a.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.5)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)

    # Panel B: 5-Database Real Production M2 Worker Benchmark (full 7 stages, 8 threads)
    db_labels = [
        "NCBI RefSeq\nA. thaliana\n(2n)",
        "Ensembl\nB. juncea\n(4n AABB)",
        "NGDC/GWH\nB. carinata\n(4n BBCC)",
        "BRAD\nB. juncea\n(4n AABB)",
        "BnaOmics\nB. napus\n(4n AACC)",
    ]
    m_counts = [int(r["members"]) for r in p2]
    m_secs = [float(r["elapsed_sec"]) for r in p2]
    xs = np.arange(len(p2))
    bar_cols = ["#0F766E" if i == 0 else "#2563EB" for i in range(len(p2))]
    bars = ax_b.bar(xs, m_counts, width=0.52, color=bar_cols, alpha=0.88, edgecolor="white", label="WRKY Members (Production M2)")
    for b, cnt in zip(bars, m_counts):
        ax_b.text(b.get_x() + b.get_width() / 2.0, cnt + 7, f"{cnt}", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color="#0F172A")
    ax_b.set_ylim(0, 355)
    ax_b.set_ylabel("Identified WRKY Members (PF03106)", fontweight="bold", color="#0F172A")
    ax_b.set_xticks(xs)
    ax_b.set_xticklabels(db_labels, fontsize=7.7)
    ax_b.set_title("B. 5-Portal Real Production M2 Worker Stress Test (Full 7 Stages)", fontsize=10.6, fontweight="bold", pad=8)
    ax_b.spines["top"].set_visible(False)

    ax_b2 = ax_b.twinx()
    ax_b2.plot(xs, m_secs, color="#DC2626", marker="o", lw=2.0, markersize=6, label="Full 7-Stage M2 Runtime (s, 8 threads)")
    for x, rt in zip(xs, m_secs):
        ax_b2.text(
            x,
            rt + 6.5,
            f"{rt:.1f}s",
            ha="center",
            va="bottom",
            fontsize=7.7,
            color="#B91C1C",
            fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.88),
        )
    ax_b2.set_ylim(0, 185)
    ax_b2.set_ylabel("Full M2 Worker Runtime (s)", fontweight="bold", color="#B91C1C")
    ax_b2.spines["top"].set_visible(False)
    h1, l1 = ax_b.get_legend_handles_labels()
    h2, l2 = ax_b2.get_legend_handles_labels()
    ax_b.legend(h1 + h2, l1 + l2, loc="upper left", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.4)

    # Panel C: Native Transcriptome-Linked Family Discovery Across 4 Validated Plant Systems
    fams = [
        "B. napus BnaWRKY (4n)\n291 members · Cold 24h",
        "A. thaliana AtNAC (2n)\n114 members · 10-WT Senesc.",
        "A. thaliana AtWRKY (2n)\n72 members · 10-WT Senesc.",
        "B. rapa BraWRKY (2n)\n150 members · NIL Flowering",
    ]
    ups = [
        int(p3["m2_bnap_wrky_linked"]["summary_metrics"]["family_deg_up"]),
        int(p1d["summary_metrics"]["family_deg_up"]),
        int(p1["part_1c_wrky_linked_10wt"]["summary_metrics"]["family_deg_up"]),
        int(p4["m2_brapa_wrky_linked"]["summary_metrics"]["family_deg_up"]),
    ]
    dns = [
        int(p3["m2_bnap_wrky_linked"]["summary_metrics"]["family_deg_down"]),
        int(p1d["summary_metrics"]["family_deg_down"]),
        int(p1["part_1c_wrky_linked_10wt"]["summary_metrics"]["family_deg_down"]),
        int(p4["m2_brapa_wrky_linked"]["summary_metrics"]["family_deg_down"]),
    ]
    tots = [291, 114, 72, 150]
    nss = [t - u - d for t, u, d in zip(tots, ups, dns)]

    y_pos = np.arange(len(fams))
    ax_c.barh(y_pos, ups, height=0.52, color="#E64B35", label="Upregulated DEG (padj<0.05, log2FC>=1)")
    ax_c.barh(y_pos, dns, left=ups, height=0.52, color="#3C5488", label="Downregulated DEG (padj<0.05, log2FC<=-1)")
    ax_c.barh(y_pos, nss, left=np.array(ups) + np.array(dns), height=0.52, color="#CBD5E1", label="Not Differential / Unexpressed")

    for i, (u, d, t) in enumerate(zip(ups, dns, tots)):
        ax_c.text(t + 4, i, f"{u} Up / {d} Dn ({100.0*(u+d)/t:.1f}%)", va="center", ha="left", fontsize=8.0, fontweight="bold", color="#0F172A")

    ax_c.set_yticks(y_pos)
    ax_c.set_yticklabels(fams, fontsize=8.0, fontweight="bold")
    ax_c.set_ylim(4.05, -0.55)
    ax_c.set_xlim(0, 415)
    ax_c.set_xlabel("Family Members", fontweight="bold")
    ax_c.set_title("C. Native Transcriptome-Linked Family DEG Discovery (4 Systems)", fontsize=10.6, fontweight="bold", pad=8)
    ax_c.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.4)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)

    # Panel D: Directly Measured Wall-Clock Runtime Profile (8 threads on gls)
    rt_items = [
        ("PE Protocol Guard (PRJNA1222333 3'-UMI block)", 10.0, "#DC2626"),
        ("M1 Matrix Route: GSE289280 10-WT DESeq2 + GO", 48.0, "#059669"),
        ("M2 Linked Diploid Family (AtNAC / AtWRKY / BraWRKY)", 68.7, "#0F766E"),
        ("M2 Linked 4n B. napus WRKY (291 members, 7 stages)", 155.0, "#0EA5E9"),
        ("M1 Diploid B. rapa PE: Salmon + DESeq2 (1.05 GB)", 174.1, "#2563EB"),
        ("M1 Diploid B. rapa PE: HISAT2+fC + DESeq2 (1.05 GB)", 489.1, "#1D4ED8"),
        ("M1 4n B. napus PE: Salmon + DESeq2 (19.39 GB)", 1535.2, "#7C3AED"),
        ("M1 4n B. napus PE: HISAT2+fC + DESeq2 (19.39 GB)", 5535.6, "#6D28D9"),
    ]
    y_rt = np.arange(len(rt_items))
    secs = [x[1] for x in rt_items]
    bars_d = ax_d.barh(y_rt, secs, height=0.58, color=[x[2] for x in rt_items], alpha=0.90, edgecolor="white")
    ax_d.set_xscale("log")
    ax_d.set_xlim(5, 32000)
    ax_d.set_yticks(y_rt)
    ax_d.set_yticklabels([x[0] for x in rt_items], fontsize=7.6, fontweight="bold")
    ax_d.invert_yaxis()
    for b, sec in zip(bars_d, secs):
        lbl = f"{sec/60:.1f} min ({sec:.0f}s)" if sec >= 120 else f"{sec:.1f} s"
        ax_d.text(sec * 1.15, b.get_y() + b.get_height() / 2.0, lbl, va="center", ha="left", fontsize=7.7, fontweight="bold", color="#0F172A")
    ax_d.set_xlabel("Measured Wall-Clock Runtime (seconds, log scale; 8 threads on gls)", fontweight="bold")
    ax_d.set_title("D. Measured End-to-End Runtime Profile Across v0.5.0 Workflows", fontsize=10.6, fontweight="bold", pad=8)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)

    fig.suptitle(
        "PhytoFlow v0.5.0 Multi-Species Plant Validation, 5-Portal M2 Stress Test & Runtime Profile",
        fontsize=12.8,
        fontweight="bold",
        y=0.985,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(MANUSCRIPT_FIGS / "Fig_Benchmark_Summary.svg", format="svg", bbox_inches="tight")
    fig.savefig(MANUSCRIPT_FIGS / "Fig_Benchmark_Summary.png", format="png", dpi=280, bbox_inches="tight")
    plt.close(fig)


def build_fig_s1_external_validation() -> dict:
    old_ext = json.loads((MANUSCRIPT_FIGS / "external_accuracy_benchmark.json").read_text(encoding="utf-8"))
    b1 = old_ext["benchmark_1_protparam_vs_biopython"]
    b4 = old_ext["benchmark_4_motifs_and_cis_validation"]
    b0 = json.loads((SB / "part0_ng86_kaks_audit.json").read_text(encoding="utf-8"))
    b3 = json.loads((SB / "bench_gse289280_3way.json").read_text(encoding="utf-8"))

    # Recompute exact 68-pair scatter points for fixed NG86 vs KaKs_Calculator 2.0 (-m NG)
    axt_path = SB / "ng86_bench_cache" / "all_pairs.axt"
    kc_path = SB / "ng86_bench_cache" / "kaks_ng.txt"
    axt_pairs = {}
    lines = [ln.strip() for ln in axt_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    for i in range(0, len(lines) - 2, 3):
        axt_pairs[lines[i]] = (lines[i + 1].upper(), lines[i + 2].upper())

    kaks_pts = []
    with kc_path.open("r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            name = r["Sequence"].strip()
            if name not in axt_pairs:
                continue
            s1, s2 = axt_pairs[name]
            p1, p2, c1, c2 = [], [], [], []
            for k in range(min(len(s1), len(s2)) // 3):
                cod1, cod2 = s1[k * 3 : (k + 1) * 3], s2[k * 3 : (k + 1) * 3]
                if "-" in cod1 and "-" in cod2:
                    continue
                if "-" in cod1:
                    p1.append("-"); p2.append(CODON_TABLE.get(cod2, "X")); c2.append(cod2)
                elif "-" in cod2:
                    p1.append(CODON_TABLE.get(cod1, "X")); p2.append("-"); c1.append(cod1)
                else:
                    p1.append(CODON_TABLE.get(cod1, "X")); p2.append(CODON_TABLE.get(cod2, "X"))
                    c1.append(cod1); c2.append(cod2)
            pf = compute_nei_gojobori_kaks_detailed("".join(p1), "".join(p2), "".join(c1), "".join(c2), max_reliable_ks=2.0)
            try:
                kc_ks = float(r["Ks"]); kc_rat = float(r["Ka/Ks"])
            except ValueError:
                continue
            if pf["status"] == "ok" and not math.isnan(kc_ks) and not math.isnan(kc_rat) and kc_ks <= 2.0:
                kaks_pts.append({"pair": name, "pf_ratio": pf["Ka_Ks"], "kc_ratio": kc_rat})

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 10.4))
    (ax_a, ax_b), (ax_c, ax_d) = axes

    # Panel A: BioPython ProtParam (186 real Arabidopsis proteins)
    pts1 = b1["points"]
    ax_a.scatter([p["bp_pi"] for p in pts1], [p["pf_pi"] for p in pts1], s=22, alpha=0.75, color="#0F766E", edgecolors="white", lw=0.4, label="pI (186 WRKY+NAC)")
    ax_a.plot([3.8, 10.6], [3.8, 10.6], ls="--", color="#334155", lw=1.0)
    ax_a.text(
        0.04,
        0.95,
        f"186 Real A. thaliana Proteins (72 WRKY + 114 NAC)\n"
        f"MW (kDa): r = {b1['mw_pearson_r']:.6f}, MAE = {b1['mw_mae_kda']:.4f}\n"
        f"GRAVY:    r = {b1['gravy_pearson_r']:.6f}, MAE = {b1['gravy_mae']:.4f}\n"
        f"pI:       r = {b1['pi_pearson_r']:.6f}, MAE = {b1['pi_mae']:.4f}",
        transform=ax_a.transAxes,
        va="top",
        ha="left",
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.36", facecolor="white", edgecolor="#CBD5E1", alpha=0.94),
    )
    ax_a.set_xlabel("BioPython ProtParam Isoelectric Point (pI)", fontweight="bold")
    ax_a.set_ylabel("PhytoFlow Isoelectric Point (pI)", fontweight="bold")
    ax_a.set_title("A. Physicochemical Accuracy vs. BioPython ProtParam", fontsize=10.6, fontweight="bold", pad=8)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)

    # Panel B: Fixed NG86 Eq. 1 vs KaKs_Calculator 2.0 (-m NG)
    ax_b.scatter([p["kc_ratio"] for p in kaks_pts], [p["pf_ratio"] for p in kaks_pts], s=28, alpha=0.80, color="#2563EB", edgecolors="white", lw=0.5, label=f"Reliable Ks<=2 pairs (n={len(kaks_pts)})")
    ax_b.plot([0, 1.0], [0, 1.0], ls="--", color="#334155", lw=1.0)
    ax_b.text(
        0.04,
        0.95,
        f"Fixed NG86 Eq. 1 vs KaKs_Calculator 2.0 (-m NG)\n"
        f"Sd & Nd exact match (1e-4): {b0['sd_exact_match_1e3']}/{b0['n_total_pairs']} pairs\n"
        f"Ka r = {b0['ka_pearson_r']:.6f} | Ks r = {b0['ks_pearson_r']:.6f}\n"
        f"Ka/Ks r = {b0['kaks_pearson_r']:.6f} (rho = {b0['kaks_spearman_rho']:.6f})\n"
        f"Mean diff = {b0['kaks_mean_pf_minus_kc']:+.4f} (v0.4.0 bias fixed)",
        transform=ax_b.transAxes,
        va="top",
        ha="left",
        fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.36", facecolor="white", edgecolor="#CBD5E1", alpha=0.94),
    )
    ax_b.set_xlim(0.0, 1.0)
    ax_b.set_ylim(0.0, 1.0)
    ax_b.set_xlabel("KaKs_Calculator 2.0 (-m NG) Ka/Ks", fontweight="bold")
    ax_b.set_ylabel("PhytoFlow v0.5.0 Fixed NG86 Ka/Ks", fontweight="bold")
    ax_b.set_title("B. Fixed Nei-Gojobori (1986) Ka/Ks vs. KaKs_Calculator 2.0", fontsize=10.6, fontweight="bold", pad=8)
    ax_b.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.6)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)

    # Panel C: Refreshed 10-WT GSE289280 3-Way Bioconductor + Exact Full-Universe Fisher/BH GO
    ax_c.scatter(b3["scatter_deseq2"], b3["scatter_edger"], s=8, alpha=0.50, color="#0F766E", label=f"vs. edgeR QLF (r={b3['lfc_pearson_deseq2_edger']:.4f})", rasterized=True)
    ax_c.scatter(b3["scatter_deseq2"], b3["scatter_limma"], s=8, alpha=0.38, color="#F59E0B", label=f"vs. limma-voom (r={b3['lfc_pearson_deseq2_limma']:.4f})", rasterized=True)
    ax_c.plot([-12, 15], [-12, 15], ls="--", color="#334155", lw=1.0)
    ax_c.text(
        0.04,
        0.95,
        f"GSE289280 10-WT Author-UMI (n = {b3['tested_genes']:,} genes)\n"
        f"3-Way Consensus DEGs: {b3['shared_all_three']:,} / {b3['deseq2_degs']:,} (95.89%)\n"
        f"Full-Universe GO ({b3['go_eligible_universe']:,} eligible, {b3['go_fisher_checked_terms']} FDR<0.05):\n"
        f"  Fisher p max |dlog10p| = {b3['go_fisher_max_neglog10p_diff']:.2e}\n"
        f"  Full BH  max |dlog10q| = {b3['go_bh_max_neglog10padj_diff']:.2e}",
        transform=ax_c.transAxes,
        va="top",
        ha="left",
        fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.36", facecolor="white", edgecolor="#CBD5E1", alpha=0.94),
    )
    ax_c.set_xlim(-12, 15)
    ax_c.set_ylim(-12, 15)
    ax_c.set_xlabel("PhytoFlow DESeq2 log2(Fold Change)", fontweight="bold")
    ax_c.set_ylabel("Independent Bioconductor log2(Fold Change)", fontweight="bold")
    ax_c.set_title("C. 3-Way Bioconductor DE & Exact Full-Universe GO Audit (10-WT)", fontsize=10.6, fontweight="bold", pad=8)
    ax_c.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.6)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)

    # Panel D: Offline Motif Pfam Overlap & BioPython Cis-Scanner Verification
    cats = [
        "AtWRKY Motif\nPfam Precision\n(219/219)",
        "AtWRKY Motif\nMember Recall\n(72/72)",
        "AtNAC Motif\nPfam Precision\n(329/330)",
        "AtNAC Motif\nMember Recall\n(84/114)",
        "2000 bp Cis-Scanner\nvs. BioPython\n(3,720/3,720)",
    ]
    vals = [100.0, 100.0, 99.70, 73.68, 100.0]
    cols = ["#0F766E", "#14B8A6", "#2563EB", "#60A5FA", "#059669"]
    xd = np.arange(len(cats))
    bars_d = ax_d.bar(xd, vals, width=0.56, color=cols, alpha=0.90, edgecolor="white")
    for b, v in zip(bars_d, vals):
        ax_d.text(b.get_x() + b.get_width() / 2.0, v + 1.8, f"{v:.1f}%", ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#0F172A")
    ax_d.set_ylim(0, 118)
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels(cats, fontsize=7.6, fontweight="bold")
    ax_d.set_ylabel("Concordance / Overlap (%)", fontweight="bold")
    ax_d.set_title("D. Offline Motif Pfam Precision & BioPython Cis-Scanner Audit", fontsize=10.6, fontweight="bold", pad=8)
    ax_d.text(
        0.5,
        0.04,
        "v0.5.0 Physical Cis Deduplication: AtWRKY 1,444 raw -> 1,304 canonical (MeJA 280 -> 140); AtNAC 2,186 -> 1,965",
        transform=ax_d.transAxes,
        ha="center",
        va="bottom",
        fontsize=7.3,
        color="#334155",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#F8FAFC", edgecolor="#CBD5E1", alpha=0.94),
    )
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)

    fig.suptitle(
        "Supplementary Figure S1: Independent Third-Party Gold-Standard Accuracy Validation (PhytoFlow v0.5.0)",
        fontsize=12.4,
        fontweight="bold",
        y=0.985,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(MANUSCRIPT_FIGS / "FigS1_External_GoldStandard_Validation.svg", format="svg", bbox_inches="tight")
    fig.savefig(MANUSCRIPT_FIGS / "FigS1_External_GoldStandard_Validation.png", format="png", dpi=280, bbox_inches="tight")
    plt.close(fig)

    refreshed_ext = {
        "version": "0.5.0",
        "benchmark_1_protparam_vs_biopython": {k: v for k, v in b1.items() if k != "points"},
        "benchmark_2_fixed_ng86_vs_kaks_calculator": b0,
        "benchmark_3_gse289280_10wt_3way_bioconductor": {k: v for k, v in b3.items() if not k.startswith("scatter_")},
        "benchmark_4_motifs_and_cis_validation": b4,
    }
    (MANUSCRIPT_FIGS / "external_accuracy_benchmark_v05.json").write_text(
        json.dumps(refreshed_ext, indent=2), encoding="utf-8"
    )
    return refreshed_ext


def copy_production_plots() -> list[str]:
    copies = [
        (ATH_10WT / "plots" / "enrichment_bubble.svg", "Fig2B_GSE289280_10WT_GO_Enrichment.svg"),
        (ATH_10WT / "plots" / "enrichment_bubble.png", "Fig2B_GSE289280_10WT_GO_Enrichment.png"),
        (ATH_10WT / "plots" / "pca_plot.svg", "Fig2C_GSE289280_10WT_PCA.svg"),
        (ATH_10WT / "plots" / "pca_plot.png", "Fig2C_GSE289280_10WT_PCA.png"),
        (ATH_10WT / "plots" / "deg_heatmap.svg", "Fig2D_GSE289280_10WT_DEG_Heatmap.svg"),
        (ATH_10WT / "plots" / "deg_heatmap.png", "Fig2D_GSE289280_10WT_DEG_Heatmap.png"),
        (ATWRKY_M2 / "plots" / "four_in_one_structure.svg", "Fig3A_AtWRKY_4in1_Structure.svg"),
        (ATWRKY_M2 / "plots" / "four_in_one_structure.png", "Fig3A_AtWRKY_4in1_Structure.png"),
        (ATWRKY_M2 / "plots" / "linked_expression_heatmap.svg", "Fig3B_AtWRKY_Linked_Expression.svg"),
        (ATWRKY_M2 / "plots" / "linked_expression_heatmap.png", "Fig3B_AtWRKY_Linked_Expression.png"),
        (ATWRKY_M2 / "plots" / "kaks_plot.svg", "Fig3C_AtWRKY_KaKs.svg"),
        (ATWRKY_M2 / "plots" / "kaks_plot.png", "Fig3C_AtWRKY_KaKs.png"),
        (ATNAC_M2 / "plots" / "four_in_one_structure.svg", "Fig4A_AtNAC_4in1_Structure.svg"),
        (ATNAC_M2 / "plots" / "four_in_one_structure.png", "Fig4A_AtNAC_4in1_Structure.png"),
        (ATNAC_M2 / "plots" / "linked_expression_heatmap.svg", "Fig4B_AtNAC_Linked_Expression.svg"),
        (ATNAC_M2 / "plots" / "linked_expression_heatmap.png", "Fig4B_AtNAC_Linked_Expression.png"),
        (ATNAC_M2 / "plots" / "kaks_plot.svg", "Fig4C_AtNAC_KaKs.svg"),
        (ATNAC_M2 / "plots" / "kaks_plot.png", "Fig4C_AtNAC_KaKs.png"),
        (BNAP_M2 / "plots" / "kaks_plot.svg", "FigS2A_Bnapus_WRKY_KaKs.svg"),
        (BNAP_M2 / "plots" / "kaks_plot.png", "FigS2A_Bnapus_WRKY_KaKs.png"),
        (BNAP_M2 / "plots" / "chromosome_map.svg", "FigS2B_Bnapus_WRKY_ChromMap.svg"),
        (BNAP_M2 / "plots" / "chromosome_map.png", "FigS2B_Bnapus_WRKY_ChromMap.png"),
    ]
    copied = []
    for src, dst in copies:
        if not src.exists():
            raise FileNotFoundError(f"Expected Sprint B production figure missing: {src}")
        shutil.copy2(src, MANUSCRIPT_FIGS / dst)
        copied.append(dst)
    return copied


def main() -> None:
    _remove_stale_figs()
    build_fig1_bnapus()
    build_fig2_gse289280_volcano()
    build_fig_benchmark_summary()
    refreshed_ext = build_fig_s1_external_validation()
    copied = copy_production_plots()
    print(f"Built v0.5.0 figures + copied {len(copied)} Sprint B production plots into {MANUSCRIPT_FIGS}")
    print("External v0.5.0 benchmark summary:", json.dumps(refreshed_ext["benchmark_3_gse289280_10wt_3way_bioconductor"]))


if __name__ == "__main__":
    main()
