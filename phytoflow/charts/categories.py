"""One placement per chart. Renderer families and the gallery taxonomy are independent."""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Category:
    id: str
    zh: str
    en: str
    charts: tuple[str, ...]

    def to_dict(self):
        return dict(id=self.id, label_zh=self.zh, label_en=self.en, count=len(self.charts),
                    chart_ids=list(self.charts))


CATEGORIES = (
    Category("01", "数值比较、分布与组成", "Comparisons, distributions & composition", (
        "grouped_bar", "stacked_bar", "pie_donut", "radar_chart", "hist_kde", "box_jitter",
        "violin_box", "raincloud", "scatter_reg", "line_area", "nested_treemap", "paired_change",
        "ridge_density", "ecdf", "ternary", "joint_marginal",
    )),
    Category("02", "降维、相关与矩阵", "Ordination, correlations & matrices", (
        "pca_score", "pcoa_plot", "corr_heatmap", "cluster_heatmap", "radial_heatmap", "module_trait",
        "matrix_bubble", "annotated_matrix", "corr_links",
    )),
    Category("03", "集合、流向与网络", "Sets, flows & networks", (
        "venn_petal", "upset_plot", "sankey_alluvial", "network_venn", "interaction_network",
        "categorical_chord", "network_comparison",
    )),
    Category("04", "差异、效应与功能富集", "Differential analysis, effects & enrichment", (
        "volcano_plot", "ma_plot", "enrich_bubble", "enrichment_map", "rank_enrichment",
        "effect_concordance", "forest_interval",
    )),
    Category("05", "基因组、序列与系统进化", "Genomes, sequences & phylogenetics", (
        "chrom_map", "gene_structure_track", "synteny_atlas", "genome_circos", "cis_track",
        "locus_arrows", "variant_lollipop", "sequence_logo", "annotated_tree", "genome_windows",
        "assembly_nx", "pan_core_curve",
    )),
    Category("06", "群体遗传、采样与田间试验", "Population genetics, sampling & field trials", (
        "gwas_manhattan", "gwas_qq", "sample_map", "haplotype_tile", "ld_triangle", "ancestry_q",
        "regional_assoc", "reaction_norm", "field_layout",
    )),
)


def index_categories(groups):
    result = {}
    seen = set()
    for group in groups:
        if not group.charts or group.id in seen:
            raise ValueError(f"Duplicate or empty gallery category {group.id}")
        seen.add(group.id)
        for chart in group.charts:
            if chart in result:
                raise ValueError(f"Duplicate gallery placement for {chart}")
            result[chart] = group.id
    return result


CATEGORY_BY_ID = index_categories(CATEGORIES)


def check_catalog(identifiers):
    names = list(identifiers)
    if len(names) != len(set(names)) or set(names) != CATEGORY_BY_ID.keys():
        raise ValueError(f"Check chart IDs and gallery placements {sorted(set(names) ^ CATEGORY_BY_ID.keys())}")
