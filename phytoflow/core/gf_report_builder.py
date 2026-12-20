"""Plant gene family vector plots (SVG, PDF, 300 dpi PNG) and bilingual HTML report.

Generates:
  1. 4-in-1 Aligned Publication Figure: Phylogenetic Tree + Pfam Domains + Conserved Motifs + Gene Exon-Intron Structure
  2. Chromosomal Physical Map with Tandem Duplication highlights
  3. Promoter cis-regulatory element heatmap grouped by library category
  4. Duplication Mode & Nei-Gojobori Ka/Ks Selection Pressure Figure
  5. Linked RNA-seq Expression Heatmap (ordered to match phylogenetic tree, with DEG significance stars!)
  6. Self-contained offline Bilingual (ZH/EN) HTML Report + Table 1 (ExPASy Physicochemical Properties)
"""

from __future__ import annotations

import base64
import html
import json
import re
from itertools import groupby
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator

from phytoflow.charts.style import THEMES, publication_rc
from phytoflow.core.report_study import STUDY_STYLE, study_note
from phytoflow.core.de_table import read_de_table, read_gene_table
from phytoflow.core.gene_family import PLANT_CIS_LIBRARY
from phytoflow.core.mpl_lock import MPL_RENDER_LOCK

THEME = THEMES["molecular_plant"]
MOTIF_COLORS = THEME.colors
GREEN, GOLD, BLUE, RED = MOTIF_COLORS[:4]
SLATE = MOTIF_COLORS[-1]


def _save_fig(fig: plt.Figure, out_base: Path) -> Dict[str, str]:
    files = {fmt: str(out_base.with_suffix("." + fmt)) for fmt in ("svg", "png", "pdf")}
    try:
        with plt.rc_context({"svg.fonttype": "none", "pdf.fonttype": 42}):
            for fmt, path in files.items():
                fig.savefig(path, format=fmt, dpi=300, bbox_inches="tight", pad_inches=0.16)
    finally:
        plt.close(fig)
    return files


def _heatmap(ax, values, cmap, vmin, vmax):
    """Vector cells centred on integer ticks, with the first tree leaf at the top."""
    rows, cols = values.shape
    mesh = ax.pcolormesh(
        np.arange(cols + 1) - .5, np.arange(rows + 1) - .5, values,
        cmap=cmap, vmin=vmin, vmax=vmax, edgecolors="white", linewidth=.5,
    )
    ax.set(xlim=(-.5, cols - .5), ylim=(rows - .5, -.5))
    ax.tick_params(length=0, pad=5)
    ax.spines[:].set_visible(False)
    return mesh


def _vector_colorbar(fig, mesh, label, **kwargs):
    bar = fig.colorbar(mesh, **kwargs)
    # Matplotlib automatically rasterizes long gradients, even in vector exports.
    if bar.solids is not None:
        bar.solids.set_rasterized(False)
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=2, labelsize=8.5)
    bar.set_label(label, fontsize=9.5, labelpad=7)
    return bar


# ---------------------------------------------------------------------------
# Lightweight Newick parser for aligned rectangular phylogram rendering
# ---------------------------------------------------------------------------


class _Node:
    def __init__(self, name: str = "", length: float = 0.01) -> None:
        self.name = name
        self.length = max(0.002, length)
        self.children: List[_Node] = []
        self.x: float = 0.0
        self.y: float = 0.0


def parse_newick(nwk: str) -> _Node:
    """Parse standard Newick string (handles FastTree/IQ-TREE bootstrap support & branch lengths)."""
    s = nwk.strip()
    if s.endswith(";"):
        s = s[:-1]
    tokens = re.findall(r"\(|\)|,|[^(),;]+", s)
    root = _Node("root", 0.0)
    stack = [root]
    cur = root
    for tok in tokens:
        if tok == "(":
            child = _Node()
            cur.children.append(child)
            stack.append(child)
            cur = child
        elif tok == ",":
            stack.pop()
            parent = stack[-1]
            child = _Node()
            parent.children.append(child)
            stack.append(child)
            cur = child
        elif tok == ")":
            stack.pop()
            cur = stack[-1]
        else:
            parts = tok.split(":")
            label = parts[0].strip().strip("'\"")
            bl = 0.01
            if len(parts) > 1:
                try:
                    bl = abs(float(parts[1].strip()))
                except ValueError:
                    bl = 0.01
            cur.name = label
            cur.length = max(0.002, bl)
    while len(root.children) == 1 and not root.name:
        root = root.children[0]
    return root


def _layout_tree(root: _Node) -> List[_Node]:
    leaves: List[_Node] = []

    def assign_y(node: _Node) -> float:
        if not node.children:
            node.y = float(len(leaves))
            leaves.append(node)
            return node.y
        ys = [assign_y(ch) for ch in node.children]
        node.y = 0.5 * (min(ys) + max(ys))
        return node.y

    def assign_x(node: _Node, cur_x: float) -> None:
        node.x = cur_x
        for ch in node.children:
            assign_x(ch, cur_x + ch.length)

    assign_y(root)
    assign_x(root, 0.0)
    return leaves


def _draw_tree(ax: plt.Axes, node: _Node, max_x: float) -> None:
    if not node.children:
        return
    ys = [ch.y for ch in node.children]
    ax.plot([node.x, node.x], [min(ys), max(ys)], color="#334155", lw=1.0)
    for ch in node.children:
        ax.plot([node.x, ch.x], [ch.y, ch.y], color="#334155", lw=1.0)
        _draw_tree(ax, ch, max_x)


def plot_four_in_one_structure(
    newick_str: str,
    members_df: pd.DataFrame,
    structures: Dict[str, Any],
    domains: Dict[str, List[Dict[str, Any]]],
    motifs: Dict[str, List[Dict[str, Any]]],
    motifs_meta: List[Dict[str, Any]],
    out_base: Path,
) -> Tuple[Dict[str, str], List[str]]:
    """Render signature 4-in-1 aligned publication figure (Tree + Domains + Motifs + Gene Exon-Intron)."""
    if members_df.empty:
        fig, ax = plt.subplots(figsize=(8.0, 3.6))
        ax.text(0.5, 0.5, "No gene family members identified (0 hits).", ha="center", va="center", fontsize=11, color="#475569")
        ax.axis("off")
        return _save_fig(fig, out_base), []

    root = parse_newick(newick_str)
    leaves = _layout_tree(root)
    ordered_ids = [lf.name for lf in leaves if lf.name in set(members_df["gene_id"])]
    if not ordered_ids:
        ordered_ids = members_df["gene_id"].astype(str).tolist()
        leaves = []
        for idx, gid in enumerate(ordered_ids):
            nd = _Node(gid, 0.1)
            nd.x, nd.y = 0.1, float(idx)
            leaves.append(nd)

    n = len(ordered_ids)
    id_to_y = {lf.name: lf.y for lf in leaves}
    meta = members_df.set_index("gene_id").to_dict(orient="index")

    fig_h = max(6.5, min(26.0, 0.28 * n + 2.5))
    fig, axes = plt.subplots(
        1, 4, figsize=(16.5, fig_h), sharey=True,
        gridspec_kw={"width_ratios": [1.62, 1.08, 1.08, 1.30], "wspace": 0.10},
    )
    ax_tree, ax_dom, ax_mot, ax_gene = axes
    fig.subplots_adjust(left=.02, right=.98, top=1 - .85 / fig_h, bottom=1.3 / fig_h)
    # Use a physical gap below the axis titles, regardless of family size.
    legend_anchor = (.5, -.61 / (fig_h * ax_mot.get_position().height))
    for ax in axes[1:]:
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", left=False)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))

    # Panel A: Phylogenetic Tree
    max_x = max((lf.x for lf in leaves), default=1.0) or 1.0
    _draw_tree(ax_tree, root, max_x)
    for lf in leaves:
        m = meta.get(lf.name, {})
        disp = f"{m.get('family_name', lf.name)} ({lf.name})" if m.get("family_name") != lf.name else lf.name
        ax_tree.plot([lf.x, max_x * 1.03], [lf.y, lf.y], color="#CBD5E1", lw=0.5, ls=":")
        ax_tree.text(max_x * 1.05, lf.y, disp, va="center", ha="left",
                     fontsize=max(5.5, min(9.3, 560 / max(n, 20))), color="#17293B")
    ax_tree.set_xlim(-max_x * 0.04, max_x * 2.25)
    ax_tree.set_ylim(n - .35, -.65)
    ax_tree.set_title("A. Phylogeny", fontsize=11, fontweight="bold", pad=10)
    ax_tree.axis("off")

    # Panel B: Conserved Pfam Domains
    max_aa = max((int(meta.get(g, {}).get("length_aa", 300)) for g in ordered_ids), default=500) or 500
    for gid in ordered_ids:
        y = id_to_y.get(gid, 0.0)
        plen = int(meta.get(gid, {}).get("length_aa", 300))
        ax_dom.plot([0, plen], [y, y], color="#94A3B8", lw=1.2, zorder=1)
        for d in domains.get(gid, []):
            ds, de = int(d["start"]), int(d["end"])
            rect = mpatches.Rectangle(
                (ds - 1, y - 0.28), de - ds + 1, 0.56,
                facecolor=GREEN, edgecolor=THEME.ink, linewidth=0.4, zorder=2,
            )
            ax_dom.add_patch(rect)
    ax_dom.set_xlim(-max_aa * 0.03, max_aa * 1.06)
    ax_dom.set_xlabel("Protein length (aa)", fontsize=9)
    ax_dom.set_title("B. Conserved domains", fontsize=11, pad=10)
    names = sorted({d["domain"] for g in ordered_ids for d in domains.get(g, []) if d.get("domain")})
    if len(names) == 1:
        ax_dom.legend(handles=[mpatches.Patch(color=GREEN, label=names[0])],
                      loc="upper center", bbox_to_anchor=legend_anchor, frameon=False)

    # Panel C: Conserved Motifs
    for gid in ordered_ids:
        y = id_to_y.get(gid, 0.0)
        plen = int(meta.get(gid, {}).get("length_aa", 300))
        ax_mot.plot([0, plen], [y, y], color="#94A3B8", lw=1.2, zorder=1)
        for mh in motifs.get(gid, []):
            mid = int(mh["motif_id"])
            ms, me = int(mh["start"]), int(mh["end"])
            col = MOTIF_COLORS[(mid - 1) % len(MOTIF_COLORS)]
            rect = mpatches.Rectangle((ms - 1, y - 0.30), me - ms + 1, 0.60,
                                      facecolor=col, edgecolor="white", lw=0.3, zorder=2)
            ax_mot.add_patch(rect)
    ax_mot.set_xlim(-max_aa * 0.03, max_aa * 1.06)
    ax_mot.set_xlabel("Protein length (aa)", fontsize=9)
    ax_mot.set_title("C. Conserved motifs", fontsize=11, pad=10)
    if motifs_meta:
        handles = [
            mpatches.Patch(color=MOTIF_COLORS[(m["motif_id"] - 1) % len(MOTIF_COLORS)],
                           label=f"M{m['motif_id']}  {m['consensus']}")
            for m in motifs_meta[:8]
        ]
        ax_mot.legend(handles=handles, loc="upper center", bbox_to_anchor=legend_anchor,
                      ncol=1 if len(handles) <= 4 else 2, fontsize=8.2, frameon=False)

    # Panel D: Gene Exon-Intron Structure
    max_gene_bp = 1000
    norm_structs: Dict[str, Tuple[int, List[Tuple[int, int]], List[Tuple[int, int]]]] = {}
    for gid in ordered_ids:
        st = structures.get(gid)
        if not st:
            continue
        g_start, g_end, strand = int(st["start"]), int(st["end"]), st.get("strand", "+")
        glen = max(1, g_end - g_start + 1)
        max_gene_bp = max(max_gene_bp, glen)
        exons = st.get("exon_intervals", [])
        cdss = st.get("cds_intervals", [])
        if strand == "-":
            ex_rel = [(g_end - e, g_end - s) for s, e in exons]
            cds_rel = [(g_end - e, g_end - s) for s, e in cdss]
        else:
            ex_rel = [(s - g_start, e - g_start) for s, e in exons]
            cds_rel = [(s - g_start, e - g_start) for s, e in cdss]
        norm_structs[gid] = (glen, ex_rel, cds_rel)

    for gid in ordered_ids:
        y = id_to_y.get(gid, 0.0)
        if gid not in norm_structs:
            continue
        glen, ex_rel, cds_rel = norm_structs[gid]
        ax_gene.plot([0, glen], [y, y], color="#64748B", lw=0.9, zorder=1)
        for s, e in ex_rel:
            ax_gene.add_patch(mpatches.Rectangle((s, y - 0.16), e - s + 1, 0.32, facecolor="#94A3B8", edgecolor="none", zorder=2))
        for s, e in cds_rel:
            ax_gene.add_patch(mpatches.Rectangle((s, y - 0.28), e - s + 1, 0.56, facecolor=GOLD, edgecolor="none", zorder=3))

    ax_gene.set_xlim(-max_gene_bp * 0.03, max_gene_bp * 1.06)
    ax_gene.set_xlabel("Genomic length (bp, 5′ → 3′)", fontsize=9)
    ax_gene.set_title("D. Exons and introns", fontsize=11, pad=10)
    ax_gene.legend(
        handles=[
            mpatches.Patch(color=GOLD, label="CDS"),
            mpatches.Patch(color="#94A3B8", label="UTR / Exon"),
        ],
        loc="upper center", bbox_to_anchor=legend_anchor, ncol=2, fontsize=8.5, frameon=False,
    )

    fig.suptitle(f"Gene family architecture  ·  {n} members", fontsize=14, color=THEME.ink,
                 fontweight="bold", y=1 - .10 / fig_h)
    return _save_fig(fig, out_base), ordered_ids


def plot_chromosome_map(
    members_df: pd.DataFrame,
    chrom_lengths: Dict[str, int],
    kaks_df: pd.DataFrame,
    out_base: Path,
) -> Dict[str, str]:
    """Render chromosomal physical distribution ideograms with tandem duplicate brackets."""
    used_chroms = sorted(members_df["chrom"].unique().tolist())
    if not used_chroms:
        fig, ax = plt.subplots(figsize=(6, 4))
        ax.text(0.5, 0.5, "No chromosomes to plot", ha="center")
        return _save_fig(fig, out_base)

    tandem_genes = set()
    if not kaks_df.empty:
        tdf = kaks_df[kaks_df["duplication_type"] == "Tandem"]
        tandem_genes = set(tdf["gene_1"]).union(set(tdf["gene_2"]))

    max_len_mb = max((chrom_lengths.get(c, 1_000_000) / 1e6 for c in used_chroms), default=10.0) or 10.0
    fig, ax = plt.subplots(figsize=(max(8.0, 2.2 * len(used_chroms) + 1.5), 7.5))
    fig.subplots_adjust(left=.085, right=.985, top=.90, bottom=.12)

    for i, chrom in enumerate(used_chroms):
        x = i * 2.2
        c_mb = chrom_lengths.get(chrom, int(members_df[members_df["chrom"] == chrom]["end"].max())) / 1e6
        bar = mpatches.FancyBboxPatch(
            (x - 0.16, 0), 0.32, c_mb,
            boxstyle="round,pad=0.02,rounding_size=0.14",
            facecolor="#E2E8F0", edgecolor="#475569", lw=1.1, zorder=1,
        )
        ax.add_patch(bar)
        ax.text(x, -max_len_mb * 0.04, chrom, ha="center", va="bottom", fontsize=9.5, fontweight="bold", color="#0F172A")

        sub = members_df[members_df["chrom"] == chrom].sort_values("start")
        # Centred leaders fan out at densely spaced loci without changing the
        # plotted coordinates. Bound both ends so labels stay below the header.
        pos = sub["start"].to_numpy(dtype=float) / 1e6
        gap = min(.041 * max_len_mb, max_len_mb / max(1, len(pos) - 1))
        offsets = np.arange(len(pos)) * gap
        lower = np.minimum.accumulate((pos - offsets)[::-1])[::-1]
        upper = np.maximum.accumulate(pos - offsets)
        labels = offsets + np.clip((lower + upper) / 2, 0, max_len_mb - offsets[-1])
        # Thin the ticks at tightly spaced physical coordinates, without
        # shifting loci. Distances are converted from Mb to typographic points.
        delta = np.diff(pos, prepend=-np.inf, append=np.inf)
        nearest = np.minimum(delta[:-1], delta[1:])
        points_per_mb = ax.get_position().height * fig.get_figheight() * 72 / (max_len_mb * 1.16)
        widths = np.clip(.68 * nearest * points_per_mb, .45, 1.4)
        for r, label_y, tick_width in zip(sub.itertuples(), labels, widths):
            pos_mb = float(r.start) / 1e6
            is_tan = r.gene_id in tandem_genes
            col = RED if is_tan else GREEN
            ax.plot([x - 0.16, x + 0.16], [pos_mb, pos_mb], color=col, lw=tick_width, zorder=3)
            ax.plot([x + 0.16, x + 0.40], [pos_mb, label_y], color="#94A3B8", lw=0.6, zorder=2)
            ax.text(
                x + 0.44, label_y, str(r.family_name),
                va="center", ha="left", fontsize=9,
                color=col, fontweight="bold" if is_tan else "normal",
            )

    right_margin = 1.25 if members_df["family_name"].astype(str).str.len().max() <= 9 else 1.8
    ax.set_xlim(-0.8, (len(used_chroms) - 1) * 2.2 + right_margin)
    ax.set_ylim(max_len_mb * 1.08, -max_len_mb * 0.08)
    ax.set_ylabel("Physical Position (Mb)", fontsize=10, fontweight="bold")
    ax.set_xticks([])
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["bottom"].set_visible(False)
    ax.set_title("Chromosomal distribution of family members", fontsize=13, pad=16)
    handles = [mpatches.Patch(color=GREEN, label="Family member")]
    if tandem_genes:
        handles.append(mpatches.Patch(color=RED, label="Tandem duplicate"))
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, -.015),
              ncol=len(handles), frameon=False)
    return _save_fig(fig, out_base)


def plot_cis_elements_heatmap(
    cis_summary_df: pd.DataFrame,
    members_df: pd.DataFrame,
    ordered_ids: List[str],
    out_base: Path,
) -> Dict[str, str]:
    """Render raw per-element counts in library order, including single-column categories."""
    library = {name: category for name, category, _, _ in PLANT_CIS_LIBRARY}
    elem_order = [name for name in library if name in cis_summary_df.columns]
    df = cis_summary_df.set_index("gene_id")
    keep = [g for g in ordered_ids if g in df.index]
    if not keep or not elem_order:
        fig, ax = plt.subplots(figsize=(6, 4))
        ax.text(0.5, 0.5, "No cis-element hits found.", ha="center")
        return _save_fig(fig, out_base)

    mat = df.loc[keep, elem_order].to_numpy(dtype=float)
    name_map = dict(zip(members_df["gene_id"], members_df["family_name"]))
    ylabels = [name_map.get(g, g) for g in keep]

    fig_h = max(5.5, min(26., .26 * len(keep) + 2.65))
    fig, ax = plt.subplots(figsize=(11.4, fig_h))
    fig.subplots_adjust(left=.14, right=.95, bottom=1.15 / fig_h, top=1 - 1.24 / fig_h)
    peak = max(1, int(mat.max()))
    cmap = LinearSegmentedColormap.from_list("cis_counts", ["#F1F6F5", "#91CEC0", THEME.ink],
                                             N=min(peak + 1, 256))
    im = _heatmap(ax, mat, cmap, -.5, peak + .5)
    ax.set_xticks(range(len(elem_order)), elem_order, rotation=43, rotation_mode="anchor",
                  ha="right", fontsize=9)
    ax.set_yticks(range(len(keep)), ylabels, fontsize=max(5.5, min(9.4, 750 / len(keep))))
    if len(keep) <= 50:
        for row, col in zip(*np.nonzero(mat)):
            value = mat[row, col]
            ax.text(col, row, f"{value:g}", ha="center", va="center", fontsize=8.2,
                    color="white" if value / peak >= .72 else "#153E39")

    categories = [library[name] for name in elem_order]
    colors = {cat: MOTIF_COLORS[i % len(MOTIF_COLORS)]
              for i, cat in enumerate(dict.fromkeys(library.values()))}
    # The strip shares x coordinates with the matrix. Size it in physical
    # units so a single CAT-box column and large families use the same key.
    height = fig_h * ax.get_position().height
    left = -.5
    for cat, columns in groupby(categories):
        width = len(list(columns))
        ax.add_patch(mpatches.Rectangle(
            (left, 1 + .045 / height), width, .10 / height, transform=ax.get_xaxis_transform(),
            facecolor=colors[cat], edgecolor="white", linewidth=.8, clip_on=False,
        ))
        if left > -.5:
            ax.axvline(left, color="white", lw=2)
        left += width
    handles = [mpatches.Patch(color=colors[cat], label=cat) for cat in dict.fromkeys(categories)]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, 1 + .20 / height),
              ncol=len(handles), frameon=False, fontsize=9.4, handlelength=1.25, columnspacing=1.8)
    title = "Promoter cis-regulatory elements"
    if "scanned_bp" in df and df.loc[keep, "scanned_bp"].nunique() == 1:
        title += f"  ·  {int(df.at[keep[0], 'scanned_bp']):,} bp upstream"
    ax.set_title(title, fontsize=13, pad=44)
    _vector_colorbar(fig, im, "Hits per promoter", ax=ax, fraction=.04, shrink=.54, pad=.035,
                     ticks=range(peak + 1) if peak <= 10 else MaxNLocator(nbins=6, integer=True))
    return _save_fig(fig, out_base)


def plot_kaks_selection(kaks_df: pd.DataFrame, out_base: Path) -> Dict[str, str]:
    """Plot Ka vs Ks scatter and Ka/Ks distribution (dropping saturated/undetermined NaN pairs cleanly)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.7))
    fig.subplots_adjust(wspace=.25, left=.075, right=.98, top=.87, bottom=.16)
    ax2.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))
    if kaks_df.empty:
        for ax in (ax1, ax2):
            ax.text(0.5, 0.5, "No paralogous gene pairs detected above threshold.", ha="center", va="center")
            ax.axis("off")
        return _save_fig(fig, out_base)

    work = kaks_df.copy()
    for col in ("Ka", "Ks", "Ka_Ks"):
        work[col] = pd.to_numeric(work[col], errors="coerce")
    valid_df = work.dropna(subset=["Ka", "Ks", "Ka_Ks"])
    dropped_n = len(work) - len(valid_df)

    if valid_df.empty:
        for ax in (ax1, ax2):
            ax.text(
                0.5,
                0.5,
                f"All {len(work)} paralogous pairs had undetermined Ka/Ks\n(Ks=0, JC saturation, or <5 synonymous sites).",
                ha="center",
                va="center",
            )
            ax.axis("off")
        return _save_fig(fig, out_base)

    colors = {
        "Tandem": RED,
        "Proximal": GOLD,
        "Dispersed": GREEN,
        "Dispersed / WGD-candidate": GREEN,
        "WGD/Segmental": GREEN,
    }
    for dtype, grp in valid_df.groupby("duplication_type"):
        ax1.scatter(
            grp["Ks"],
            grp["Ka"],
            s=52,
            alpha=0.85,
            color=colors.get(str(dtype), BLUE),
            label=f"{dtype} (n={len(grp)})",
            edgecolors="white",
        )
    lim = max(0.5, float(max(valid_df["Ks"].max(), valid_df["Ka"].max())) * 1.1)
    ax1.plot([0, lim], [0, lim], ls="--", color=SLATE, lw=1.0, label="Ka/Ks = 1", zorder=0)
    ax1.set_xlabel("Synonymous Substitution Rate (Ks)", fontsize=9.5, fontweight="bold")
    ax1.set_ylabel("Nonsynonymous Substitution Rate (Ka)", fontsize=9.5, fontweight="bold")
    sub_note = f"  ·  {dropped_n} undetermined" if dropped_n else ""
    ax1.set_title(f"A. Paralogous pairs{sub_note}", fontsize=11.5, pad=12)
    ax1.legend(frameon=False, fontsize=9)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    valid_ratio = valid_df["Ka_Ks"].astype(float)
    ax2.hist(valid_ratio, bins=min(18, max(5, len(valid_ratio))), color=GREEN, edgecolor="white", alpha=0.88)
    ax2.axvline(1.0, color=RED, ls="--", lw=1.3, label="Ka/Ks = 1")
    ax2.set_xlabel("Ka/Ks (descriptive estimate)", fontsize=9.5, fontweight="bold")
    ax2.set_ylabel("Number of Gene Pairs", fontsize=9.5, fontweight="bold")
    ax2.set_title(f"B. Ka/Ks distribution  ·  median {valid_ratio.median():.4f}  (n = {len(valid_ratio)})",
                  fontsize=11.5, pad=12)
    ax2.legend(frameon=False, fontsize=9, loc="upper right", bbox_to_anchor=(.95, 1))
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    return _save_fig(fig, out_base)


def plot_linked_expression_heatmap(
    tpm_path: Optional[Path],
    deg_path: Optional[Path],
    sample_groups: Dict[str, str],
    members_df: pd.DataFrame,
    ordered_ids: List[str],
    out_base: Path,
) -> Tuple[Dict[str, str], Dict[str, Any]]:
    """Plot RNA-seq expression heatmap for the entire gene family aligned to phylogeny + DEG log2FC bar."""
    if not tpm_path or not tpm_path.exists():
        fig, ax = plt.subplots(figsize=(7, 3.8))
        ax.text(0.5, 0.5, "No RNA-seq expression matrix linked to this Gene Family run.", ha="center", va="center", fontsize=10.5, color="#475569")
        ax.axis("off")
        return _save_fig(fig, out_base), {"linked": False}

    tpm_df = read_gene_table(tpm_path).set_index("gene_id")
    deg_df = read_de_table(deg_path).set_index("gene_id") if (deg_path and deg_path.exists()) else pd.DataFrame()
    name_map = dict(zip(members_df["gene_id"], members_df["family_name"]))

    matched = [g for g in ordered_ids if g in tpm_df.index]
    if not matched:
        fig, ax = plt.subplots(figsize=(7, 3.8))
        ax.text(0.5, 0.5, "Zero gene ID overlap between Gene Family and linked RNA-seq matrix.", ha="center", va="center")
        ax.axis("off")
        return _save_fig(fig, out_base), {"linked": False, "matched_genes": 0, "unmatched_genes": len(ordered_ids)}

    sample_cols = sorted(tpm_df.columns.tolist(), key=lambda s: (sample_groups.get(s, ""), s))
    sub = tpm_df.loc[matched, sample_cols].astype(float)
    # Keep every matched member, including rows with no expression.
    params = {}
    local_effect = False
    if deg_path:
        record = deg_path.parent / "reproducibility_bundle.json"
        if record.exists():
            details = json.loads(record.read_text(encoding="utf-8"))
            params = details.get("parameters") or {}
            local_effect = (details.get("tool_versions") or {}).get("local_effect_definition") == "mean_log2_norm_plus_one_v2"
    cutoff = float(params.get("log2fc_threshold", 1.0))
    alpha = float(params.get("padj_threshold", 0.05))
    expressed = sub
    untested_n = len(sub)
    log_mat = np.log2(expressed + 1.0)
    z = log_mat.sub(log_mat.mean(axis=1), axis=0).div(log_mat.std(axis=1).replace(0, 1.0), axis=0).clip(-2.5, 2.5)

    has_deg = not deg_df.empty
    fig_h = max(6.0, min(26.0, 0.27 * len(z) + 2.0))
    heat_width = min(14., max(5.5, len(sample_cols) * .88))
    if has_deg:
        fig, (ax_hm, ax_fc) = plt.subplots(
            1, 2, figsize=(heat_width + 5.8, fig_h), sharey=True,
            gridspec_kw={"width_ratios": [heat_width, 3.05], "wspace": .09},
        )
    else:
        fig, ax_hm = plt.subplots(figsize=(heat_width + 2.8, fig_h))
        ax_fc = None

    fig_w = fig.get_figwidth()
    fig.subplots_adjust(left=1.8 / fig_w, right=1 - 1.05 / fig_w, bottom=1.15 / fig_h, top=1 - .55 / fig_h)
    cmap = LinearSegmentedColormap.from_list("expression", [BLUE, "#F4F7F7", RED])
    im = _heatmap(ax_hm, z.to_numpy(), cmap, -2.5, 2.5)
    labels = [s + (f"\n({sample_groups[s]})" if sample_groups.get(s) else "") for s in sample_cols]
    rotate = len(labels) > 6 or any(len(line) > 11 for label in labels for line in label.splitlines())
    ax_hm.set_xticks(range(len(labels)), labels, rotation=48 if rotate else 0,
                     ha="right" if rotate else "center", fontsize=8.6)
    for i in range(1, len(sample_cols)):
        if sample_groups.get(sample_cols[i]) != sample_groups.get(sample_cols[i - 1]):
            ax_hm.axvline(i - .5, lw=2.2, color="white")
    ax_hm.set_yticks(range(len(z)), [f"{name_map.get(g, g)} ({g})" for g in z.index],
                     fontsize=max(5.5, min(9.3, 750 / len(z))))
    # The count-matrix workflow exports CPM. A linked study may instead provide length-normalized TPM.
    unit = {"cpm_matrix.tsv": "CPM", "tpm_matrix.tsv": "TPM"}.get(tpm_path.name.lower())
    if not unit and deg_path and tpm_path.parent == deg_path.parent:
        recorded=params.get("expression_unit")
        if recorded in ("TPM","CPM"):
            unit=recorded
    heading = ("A. " if has_deg else "") + "RNA-seq expression"
    ax_hm.set_title(f"{heading}  ·  log₂({unit or 'value'} + 1)", fontsize=11.5, pad=13)
    # Allocate the scale outside both panels to preserve exact row alignment.
    scale = fig.add_axes([1 - .77 / fig_w, .35, .14 / fig_w, .40])
    _vector_colorbar(fig, im, "Row z-score", cax=scale, ticks=[-2, -1, 0, 1, 2])

    sig_up = sig_down = 0
    top_degs = []
    if ax_fc is not None:
        lfcs = []
        bar_cols = []
        stars = []
        untested_n = 0
        for g in z.index:
            if g in deg_df.index:
                raw_lfc = pd.to_numeric(deg_df.loc[g, "log2FoldChange"], errors="coerce")
                raw_padj = pd.to_numeric(deg_df.loc[g, "padj"], errors="coerce")
                has_stat = np.isfinite(raw_lfc) and np.isfinite(raw_padj) and 0 <= raw_padj <= 1
                lfc = float(raw_lfc) if np.isfinite(raw_lfc) else 0.0
                padj = float(raw_padj) if pd.notna(raw_padj) else float("nan")
            else:
                has_stat = False
                lfc, padj = 0.0, float("nan")
            lfcs.append(lfc)
            if not has_stat:
                untested_n += 1
                bar_cols.append("#E2E8F0")
                stars.append("NA")
                continue
            is_up = padj < alpha and lfc > 0 and lfc >= cutoff
            is_dn = padj < alpha and lfc < 0 and lfc <= -cutoff
            if is_up:
                sig_up += 1
                bar_cols.append(RED)
            elif is_dn:
                sig_down += 1
                bar_cols.append(BLUE)
            else:
                bar_cols.append("#CBD5E1")
            star = "***" if padj < 0.001 else ("**" if padj < 0.01 else ("*" if padj < 0.05 else ""))
            stars.append(star)
            if is_up or is_dn:
                top_degs.append({"gene_id": g, "family_name": name_map.get(g, g), "log2FoldChange": round(lfc, 3), "padj": padj})

        ys = np.arange(len(z.index))
        ax_fc.barh(ys, lfcs, color=bar_cols, height=0.72, edgecolor="none")
        ax_fc.axvline(0, color="#334155", lw=0.8)
        for pos in (-cutoff, cutoff):
            ax_fc.axvline(pos, color="#94A3B8", lw=0.7, ls="--", zorder=0)
        max_abs = max(2.5, max(abs(v) for v in lfcs) * 1.32)
        ax_fc.set_xlim(-max_abs, max_abs)
        for y, lfc, st in zip(ys, lfcs, stars):
            if st:
                ax_fc.annotate(st, (lfc, y), xytext=(3 if lfc >= 0 else -3, 0),
                               textcoords="offset points", va="center", ha="left" if lfc >= 0 else "right",
                               fontsize=8.5, fontweight="bold",
                               bbox={"facecolor": "white", "edgecolor": "none", "pad": .3})
        ax_fc.tick_params(axis="y", left=False)
        ax_fc.set_xlabel("Δ mean log₂(norm. count + 1)" if local_effect else "log₂(fold change)", fontsize=9.5)
        ax_fc.set_title(
            f"B. DEGs  ·  {sig_up} up, {sig_down} down" if untested_n < len(matched)
            else "B. DEGs  ·  no finite tests", fontsize=11.5, pad=13,
        )
        ax_fc.spines[["top", "right", "left"]].set_visible(False)
        fig.text(.5, .15 / fig_h, "Adjusted P    * < 0.05      ** < 0.01      *** < 0.001",
                 fontsize=8.5, color=SLATE, ha="center")

    top_degs.sort(key=lambda r: r["padj"])
    return _save_fig(fig, out_base), {
        "linked": True,
        "expression_unit": unit,
        "local_log_mean_effect": local_effect,
        "tested_genes": len(matched) - untested_n,
        "matched_genes": len(matched),
        "expressed_genes": int((sub.sum(axis=1) > 0).sum()),
        "all_zero_genes": int((sub.sum(axis=1) == 0).sum()),
        "unmatched_genes": len(ordered_ids) - len(matched),
        "untested_genes": untested_n,
        "log2fc_threshold": cutoff, "padj_threshold": alpha,
        "family_deg_up": sig_up if untested_n < len(matched) else None,
        "family_deg_down": sig_down if untested_n < len(matched) else None,
        "top_family_degs": top_degs[:15],
    }


def _img_uri(path_str: str) -> str:
    p = Path(path_str)
    if not p.exists():
        return ""
    return "data:image/png;base64," + base64.b64encode(p.read_bytes()).decode("ascii")


def build_gene_family_report(
    results_dir: Path,
    job_name: str,
    job_id: str,
    family_prefix: str,
    linked_tpm_path: Optional[Path] = None,
    linked_deg_path: Optional[Path] = None,
    linked_sample_groups: Optional[Dict[str, str]] = None,
    *,
    display_names: Optional[Dict[str, str]] = None,
) -> Dict[str, Any]:
    """Generate all five plots and an offline report. Optional labels are keyed by exact locus ID."""
    plots_dir = results_dir / "plots"
    plots_dir.mkdir(parents=True, exist_ok=True)

    members_df = read_gene_table(results_dir / "family_members.tsv")
    phys_df = read_gene_table(results_dir / "physicochemical_table.tsv")
    if display_names:
        # Labels are for display only. Retain project IDs and join every input by gene_id.
        labels = members_df["gene_id"].map(display_names).fillna(members_df["family_name"])
        if labels.duplicated().any() or not labels.str.strip().all():
            raise ValueError("Family display names must be unique and nonempty.")
        members_df["family_name"] = labels
    kaks_path = results_dir / "kaks_pairs.tsv"
    kaks_df = pd.read_csv(kaks_path, sep="\t") if kaks_path.exists() else pd.DataFrame()
    cis_df = read_gene_table(results_dir / "cis_elements_summary.tsv")
    nwk_str = (results_dir / "phylogeny.nwk").read_text(encoding="utf-8")
    meta_bundle = json.loads((results_dir / "structure_metadata.json").read_text(encoding="utf-8"))
    repro_path = results_dir / "reproducibility_bundle.json"
    repro_bundle = json.loads(repro_path.read_text(encoding="utf-8")) if repro_path.exists() else {}

    structures = list(meta_bundle.get("structures", {}).values())
    incomplete = sum(s.get("exon_source") in (None, "unknown", "cds_only", "utr_only") for s in structures)
    conflicts = sum(bool(s.get("metadata_conflicts")) for s in structures)
    inferred = sum(s.get("exon_source") == "cds_utr_union" for s in structures)
    with MPL_RENDER_LOCK, publication_rc(theme="molecular_plant"):
        f1, ordered_ids = plot_four_in_one_structure(
            newick_str=nwk_str,
            members_df=members_df,
            structures=meta_bundle.get("structures", {}),
            domains=meta_bundle.get("domains", {}),
            motifs=meta_bundle.get("motifs", {}),
            motifs_meta=meta_bundle.get("motifs_meta", []),
            out_base=plots_dir / "four_in_one_structure",
        )
        f2 = plot_chromosome_map(members_df, meta_bundle.get("chrom_lengths", {}), kaks_df, plots_dir / "chromosome_map")
        f3 = plot_cis_elements_heatmap(cis_df, members_df, ordered_ids, plots_dir / "cis_elements_heatmap")
        f4 = plot_kaks_selection(kaks_df, plots_dir / "kaks_plot")
        f5, expr_stats = plot_linked_expression_heatmap(
            linked_tpm_path, linked_deg_path, linked_sample_groups or {}, members_df, ordered_ids, plots_dir / "linked_expression_heatmap"
        )

    tandem_n = int((kaks_df["duplication_type"] == "Tandem").sum()) if not kaks_df.empty else 0
    proximal_n = int((kaks_df["duplication_type"] == "Proximal").sum()) if not kaks_df.empty else 0
    dispersed_n = (
        int((~kaks_df["duplication_type"].isin(["Tandem", "Proximal"])).sum()) if not kaks_df.empty else 0
    )
    valid_kaks_series = (
        pd.to_numeric(kaks_df["Ka_Ks"], errors="coerce").dropna() if not kaks_df.empty else pd.Series(dtype=float)
    )
    undetermined_kaks_n = int(len(kaks_df) - len(valid_kaks_series)) if not kaks_df.empty else 0
    med_kaks = f"{valid_kaks_series.median():.4f}" if not valid_kaks_series.empty else "N/A"

    phys_rows = []
    for r in phys_df.head(25).itertuples():
        name = html.escape(str(r.family_name))
        if display_names and r.gene_id in display_names:
            name = f"{html.escape(display_names[r.gene_id])} ({name})"
        phys_rows.append(
            f"<tr><td><strong>{name}</strong></td>"
            f"<td><code>{html.escape(str(r.gene_id))}</code></td>"
            f"<td>{html.escape(str(r.chrom))}:{int(r.start)}-{int(r.end)} ({r.strand})</td>"
            f"<td>{int(r.length_aa)}</td><td>{float(r.mw_kda):.2f}</td><td>{float(r.pi):.2f}</td>"
            f"<td>{float(r.gravy):.3f}</td><td>{float(r.aliphatic_index):.1f}</td></tr>"
        )

    deg_rows = []
    for d in expr_stats.get("top_family_degs", []):
        lfc = float(d["log2FoldChange"])
        cls = "up" if lfc > 0 else "down"
        deg_rows.append(
            f"<tr><td><strong>{html.escape(str(d['family_name']))}</strong></td>"
            f"<td><code>{html.escape(str(d['gene_id']))}</code></td>"
            f"<td><span class='tag {cls}'>{lfc:+.3f}</span></td>"
            f"<td>{float(d['padj']):.2e}</td></tr>"
        )
    deg_table_block = (
        f"""<div class="card"><h2>5. 联动转录组显著差异家族成员 / Top Linked DEGs in Family</h2>
        <table><thead><tr><th>Family Name</th><th>Gene ID</th><th>{'Δ mean log₂(norm. count + 1)' if expr_stats.get("local_log_mean_effect") else 'log2FC'}</th><th>Adjusted P (FDR)</th></tr></thead>
        <tbody>{''.join(deg_rows)}</tbody></table></div>"""
        if deg_rows
        else ""
    )

    if expr_stats.get("linked"):
        link_note = (
            f"Expression · {expr_stats.get('expression_unit') or 'unit unspecified'}. "
            f"Matched {expr_stats['matched_genes']}, unmatched {expr_stats['unmatched_genes']}, "
            f"all zero {expr_stats['all_zero_genes']}, tested {expr_stats['tested_genes']}, "
            f"without finite statistics {expr_stats['untested_genes']}. "
            f"匹配 {expr_stats['matched_genes']} 个，检验结果可用 {expr_stats['tested_genes']} 个，"
            f"未检验或统计值缺失 {expr_stats['untested_genes']} 个。"
        )
        if expr_stats.get("tested_genes"):
            if expr_stats.get("local_log_mean_effect"):
                link_note += " 本机比较使用两组 log₂(归一化计数 + 1) 的均值差。 The effect is a difference of mean log-transformed counts."
            link_note += (
                f" Cutoffs for absolute effect and adjusted P are {expr_stats['log2fc_threshold']} "
                f"and {expr_stats['padj_threshold']}."
            )
        else:
            link_note += " 缺少可用的差异检验，未统计上调和下调数。 No finite DE tests."
    elif "matched_genes" in expr_stats:
        link_note = "表达矩阵中未找到相同的基因 ID。 No matching gene IDs."
    else:
        link_note = "未关联表达矩阵。 No expression matrix linked."
    linked_counts = (
        f"{expr_stats['family_deg_up']} / {expr_stats['family_deg_down']}"
        if expr_stats.get("tested_genes") else "—"
    )
    html_content = f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>PhytoFlow Gene Family Report — {html.escape(job_name)}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", "PingFang SC", "Microsoft YaHei", sans-serif; margin: 0; background: #F8FAFC; color: #0F172A; line-height: 1.55; }}
  .hero {{ background: linear-gradient(135deg, #064E3B 0%, #047857 55%, #0F766E 100%); color: white; padding: 28px 36px; }}
  .hero h1 {{ margin: 0 0 6px; font-size: 24px; }}
  .hero p {{ margin: 0; opacity: 0.92; font-size: 13.5px; }}
  .wrap {{ max-width: 1240px; margin: 24px auto; padding: 0 20px 48px; }}
  .kpis {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); gap: 14px; margin-bottom: 24px; }}
  .kpi {{ background: white; border: 1px solid #E2E8F0; border-radius: 12px; padding: 16px 18px; }}
  .kpi .lbl {{ font-size: 12px; color: #64748B; }}
  .kpi .val {{ font-size: 25px; font-weight: 700; margin-top: 4px; }}
  .card {{ background: white; border: 1px solid #E2E8F0; border-radius: 14px; padding: 20px 24px; margin-bottom: 20px; }}
  .card h2 {{ margin: 0 0 14px; font-size: 17px; border-left: 4px solid #047857; padding-left: 10px; }}
  img.fig {{ width: 100%; border-radius: 8px; border: 1px solid #E2E8F0; background: white; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 12.5px; }}
  th, td {{ padding: 7px 10px; border-bottom: 1px solid #E2E8F0; text-align: left; }}
  th {{ background: #F1F5F9; font-weight: 600; }}
  .tag {{ display: inline-block; padding: 2px 8px; border-radius: 999px; font-size: 11px; font-weight: 600; }}
  .tag.up {{ background: #FEE2E2; color: #B91C1C; }}
  .tag.down {{ background: #DBEAFE; color: #1D4ED8; }}
  pre {{ background: #0F172A; color: #E2E8F0; padding: 14px; border-radius: 10px; overflow-x: auto; font-size: 12px; }}
  {STUDY_STYLE}
</style>
</head>
<body>
  <div class="hero">
    <h1>PhytoFlow 植物基因家族一键分析报告 / Plant Gene Family Report</h1>
    <p>Project: {html.escape(job_name)} &nbsp;|&nbsp; Prefix: {html.escape(family_prefix)} &nbsp;|&nbsp; Job ID: {html.escape(job_id)}</p>
  </div>
  <div class="wrap">
    {study_note(repro_bundle,"tcp")}
    {study_note({"parameters": repro_bundle.get("parameters",{}).get("linked_public_study")},"leaves") if expr_stats.get("linked") else ""}
    <div class="kpis">
      <div class="kpi"><div class="lbl">鉴定家族成员数 / Members</div><div class="val">{len(members_df)}</div></div>
      <div class="kpi"><div class="lbl">分布染色体数 / Chromosomes</div><div class="val">{members_df['chrom'].nunique()}</div></div>
      <div class="kpi"><div class="lbl">串联 / 近邻 / 远距候选重复对</div><div class="val">{tandem_n} / {proximal_n} / {dispersed_n}</div></div>
      <div class="kpi"><div class="lbl">中位 Ka/Ks 选择压力</div><div class="val">{med_kaks}</div></div>
      <div class="kpi"><div class="lbl">联动转录组 DEG (Up/Down)</div><div class="val">{linked_counts}</div></div>
    </div>

    <div class="card">
      <h2>1. 进化树-结构域-Motif-基因结构四合一联图 / 4-in-1 Integrated Family Figure</h2>
      <p>CDS / UTR union inferred for {inferred} models. Incomplete or unknown boundaries for {incomplete}.
      Source metadata conflicts for {conflicts}. Inspect structure_metadata.json before interpreting exon structure.</p>
      <img class="fig" src="{_img_uri(f1['png'])}" alt="4-in-1 Structure" />
    </div>

    <div class="card">
      <h2>2. 染色体物理定位与串联重复簇 / Chromosomal Localization &amp; Tandem Duplicates</h2>
      <img class="fig" src="{_img_uri(f2['png'])}" alt="Chromosome Map" />
    </div>

    <div class="card">
      <h2>3. 上游启动子离线顺式作用元件热图 / Offline Plant Cis-Element Analysis</h2>
      <img class="fig" src="{_img_uri(f3['png'])}" alt="Cis Elements" />
    </div>

    <div class="card">
      <h2>4. 距离分类复制模式与 Ka/Ks 描述统计 / Distance Classes &amp; Descriptive Ka/Ks</h2>
      <p style="font-size:12px;color:#475569;margin-top:-6px;">Note: Paralog pairs are classified conservatively by physical distance (Tandem &le;200 kb, Proximal 200 kb&ndash;1 Mb, Dispersed otherwise). Collinear synteny confirmation (e.g. MCScanX/WGDI) is recommended before asserting true WGD blocks; saturated/Ks=0 pairs are marked Undetermined.</p>
      <img class="fig" src="{_img_uri(f4['png'])}" alt="KaKs Plot" />
    </div>

    <div class="card">
      <h2>5. 原生转录组联动表达热图 / Linked RNA-seq Expression Heatmap</h2>
      <p>{html.escape(link_note)}</p>
      <img class="fig" src="{_img_uri(f5['png'])}" alt="Linked Expression" />
    </div>

    {deg_table_block}

    <div class="card">
      <h2>Table 1. 家族成员蛋白理化性质（前 25 条预览，完整表见 physicochemical_table.tsv）</h2>
      <table>
        <thead><tr><th>Name</th><th>Gene ID</th><th>Location</th><th>AA</th><th>MW (kDa)</th><th>pI</th><th>GRAVY</th><th>Aliphatic</th></tr></thead>
        <tbody>{''.join(phys_rows)}</tbody>
      </table>
    </div>

    <div class="card">
      <h2>可复现性快照 / Reproducibility Bundle</h2>
      <pre>{html.escape(json.dumps(repro_bundle, indent=2, ensure_ascii=False))}</pre>
    </div>
  </div>
</body>
</html>
"""
    report_html = results_dir / "report.html"
    report_html.write_text(html_content, encoding="utf-8")

    return {
        "report_html": str(report_html),
        "plots": {
            f"{key}_{fmt}": path
            for key, files in (("four_in_one", f1), ("chromosome", f2), ("cis", f3),
                               ("kaks", f4), ("linked_expr", f5))
            for fmt, path in files.items()
        },
        "summary_metrics": {
            "family_members": int(len(members_df)),
            "chromosomes": int(members_df["chrom"].nunique()),
            "tandem_pairs": tandem_n,
            "proximal_pairs": proximal_n,
            "dispersed_pairs": dispersed_n,
            "valid_kaks_pairs": int(len(valid_kaks_series)),
            "undetermined_kaks_pairs": undetermined_kaks_n,
            "median_kaks": round(float(valid_kaks_series.median()), 4) if not valid_kaks_series.empty else None,
            "linkage": {k:v for k,v in expr_stats.items() if k != "top_family_degs"},
            "structure_conflicts": conflicts, "structure_inferred": inferred, "structure_incomplete": incomplete,
            "family_deg_up": expr_stats.get("family_deg_up"),
            "family_deg_down": expr_stats.get("family_deg_down"),
        },
    }
