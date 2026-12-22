"""Short, domain-neutral descriptions for the gallery and keyboard search."""

PURPOSES = {
    "grouped_bar": (
        "对照各组在多个类别下的数值差异。",
        "Compare values across groups within each category.",
    ),
    "stacked_bar": (
        "比较各组的总量、构成或所占百分比。",
        "Compare totals and proportions across categories.",
    ),
    "pie_donut": (
        "展示各类别在整体中的比例。",
        "Show the fraction of a whole in each category.",
    ),
    "radar_chart": (
        "用同一组指标比较多个对象的特征轮廓。",
        "Compare several profiles on the same set of scales.",
    ),
    "hist_kde": (
        "查看数值的频数分布、偏态和密度形状。",
        "Inspect frequencies, skew and the shape of a distribution.",
    ),
    "box_jitter": (
        "同时检查各组的中位数、四分位数和单个观测。",
        "Compare quartiles, medians and individual observations.",
    ),
    "violin_box": (
        "对照各组分布的形状、集中趋势和离散程度。",
        "Compare the shape, center and spread of each distribution.",
    ),
    "raincloud": (
        "把分布密度、箱线和原始观测放在一张图上比较。",
        "Show density, quartiles and raw observations together.",
    ),
    "scatter_reg": (
        "检查两个连续变量的关系、趋势与离群点。",
        "Inspect a relationship, its fitted trend and potential outliers.",
    ),
    "line_area": (
        "比较多条序列随时间或有序条件的变化。",
        "Compare trends over time or other ordered conditions.",
    ),
    "nested_treemap": (
        "查看层级类别的相对大小和内部构成。",
        "Explore the size and composition of nested categories.",
    ),
    "paired_change": (
        "连接同一对象在两种条件下的观测并查看差值。",
        "Connect paired measurements and inspect their differences.",
    ),
    "ridge_density": (
        "逐组对照密度曲线的位置、宽度及峰形。",
        "Compare the locations, widths and peaks of density curves.",
    ),
    "ecdf": (
        "查看各组小于或等于指定值的累计比例。",
        "Read the proportion at or below a given threshold in each group.",
    ),
    "ternary": (
        "比较三项非负组分的相对比例，保留原始总量。",
        "Compare three nonnegative components and retain raw totals.",
    ),
    "joint_marginal": (
        "同时查看两个变量的联合关系和各自分布。",
        "Inspect paired values together with both marginal distributions.",
    ),
    "pca_score": (
        "从样本和数值特征矩阵计算主成分，查看样本聚集、分离与异常。",
        "Project samples onto principal components to inspect clusters and outliers.",
    ),
    "pcoa_plot": (
        "根据样本间距离比较主要差异方向和分组。",
        "Compare groups along the major axes of sample distances.",
    ),
    "corr_heatmap": (
        "查看多个数值变量间相关性的方向、大小和检验标记。",
        "Inspect the direction and strength of correlations among variables.",
    ),
    "cluster_heatmap": (
        "按行和列聚类，检查共同变化的模式。",
        "Cluster rows and columns to identify shared patterns.",
    ),
    "radial_heatmap": (
        "用环形布局比较多组、多指标的数据矩阵。",
        "Compare groups and measurements on a radial grid.",
    ),
    "module_trait": (
        "查看共表达模块与性状之间的关联。",
        "Inspect associations between expression modules and traits.",
    ),
    "matrix_bubble": (
        "用面积和颜色呈现同一矩阵中的两项指标。",
        "Show two measurements per cell with size and color.",
    ),
    "annotated_matrix": (
        "在矩阵旁标注分组和属性，按组对照数值。",
        "Compare values alongside row and column annotations.",
    ),
    "corr_links": (
        "对照变量间相关矩阵和外部指标的关联。",
        "Compare a correlation matrix with links to external variables.",
    ),
    "venn_petal": (
        "查看不同集合的共有与特有成员。",
        "Identify shared and unique members of sets.",
    ),
    "upset_plot": (
        "按组合比较多个集合的交集大小。",
        "Compare the sizes of intersections across several sets.",
    ),
    "sankey_alluvial": (
        "追踪不同阶段或分类之间的流量分配。",
        "Follow flows between categories or stages.",
    ),
    "network_venn": (
        "将集合交叠关系组织成网络，查看共享成员。",
        "Inspect set membership and overlap in a network.",
    ),
    "interaction_network": (
        "查看节点之间的互作、调控方向或连接强度。",
        "Explore connections, directions or strengths between nodes.",
    ),
    "categorical_chord": (
        "对照多类来源与去向之间的连接规模。",
        "Compare the magnitudes of flows between two sets of categories.",
    ),
    "network_comparison": (
        "固定节点位置，对比不同条件下的网络连接。",
        "Compare network edges across conditions with fixed node positions.",
    ),
    "volcano_plot": (
        "同时查看变化幅度、方向和统计显著性。",
        "Inspect the direction, magnitude and significance of changes.",
    ),
    "ma_plot": (
        "检查不同平均丰度下的变化幅度与系统性偏差。",
        "Check how effect sizes and bias vary with mean abundance.",
    ),
    "enrich_bubble": (
        "对照富集条目的基因数、比例和显著性。",
        "Compare enrichment ratios, counts and significance across terms.",
    ),
    "enrichment_map": (
        "用共享成员连接富集条目，检查主题重叠。",
        "Find related terms by connecting their shared members.",
    ),
    "rank_enrichment": (
        "沿排序列表查看基因集成员位置和富集趋势。",
        "Locate gene set members and enrichment along a ranked list.",
    ),
    "effect_concordance": (
        "比较两组效应方向的一致性及幅度。",
        "Compare the direction and size of effects in two contrasts.",
    ),
    "forest_interval": (
        "逐项比较效应估计及其不确定区间。",
        "Compare effect estimates and their uncertainty intervals.",
    ),
    "chrom_map": (
        "标出目标基因在各条染色体上的物理位置。",
        "Locate features along chromosomes using physical coordinates.",
    ),
    "gene_structure_track": (
        "对照外显子、内含子和保守基序的位置。",
        "Align exon, intron and motif positions across genes.",
    ),
    "synteny_atlas": (
        "比较多套基因组间共线区段的位置与方向。",
        "Compare the positions and orientations of syntenic segments.",
    ),
    "genome_circos": (
        "在环形染色体上整合多条轨道及区段连接。",
        "Combine tracks and links on a circular genome layout.",
    ),
    "cis_track": (
        "查看调控元件沿给定序列的位置分布。",
        "Locate regulatory elements along specified sequences.",
    ),
    "locus_arrows": (
        "对照相邻基因的排列、方向和相对间距。",
        "Compare gene order, direction and spacing across regions.",
    ),
    "variant_lollipop": (
        "标记变异在蛋白质序列上的位置和聚集区域。",
        "Find individual and clustered variants along a protein.",
    ),
    "sequence_logo": (
        "比较各序列位置的碱基组成和偏好。",
        "Compare nucleotide preferences at each position.",
    ),
    "annotated_tree": (
        "在系统树旁对照分组和样本属性。",
        "Align group labels and quantitative tracks with tree tips.",
    ),
    "genome_windows": (
        "沿基因组窗口查看连续统计量的局部变化。",
        "Examine local changes in signals across genomic windows.",
    ),
    "assembly_nx": (
        "用不同覆盖比例下的片段长度比较组装连续性。",
        "Compare assembly contiguity at different cumulative length fractions.",
    ),
    "pan_core_curve": (
        "查看增加样本时泛基因组与核心集合的变化。",
        "Track pan and core family counts as sample size increases.",
    ),
    "gwas_manhattan": (
        "沿染色体查找关联信号集中的区段。",
        "Locate clusters of association signals along chromosomes.",
    ),
    "gwas_qq": (
        "对照关联检验的观测和期望分布，识别整体偏离。",
        "Compare observed and expected association test distributions.",
    ),
    "sample_map": (
        "按采样坐标查看地理分布与分组。",
        "Map sampling locations and groups.",
    ),
    "haplotype_tile": (
        "对照不同材料在一组位点上的等位状态。",
        "Compare alleles across an ordered set of markers.",
    ),
    "ld_triangle": (
        "查看邻近位点之间的连锁不平衡结构。",
        "Inspect linkage disequilibrium between nearby markers.",
    ),
    "ancestry_q": (
        "对比样本的祖源组分及其相对比例。",
        "Compare ancestry proportions across samples.",
    ),
    "regional_assoc": (
        "联合查看局部关联信号与连锁不平衡。",
        "Compare local association signals with linkage disequilibrium.",
    ),
    "reaction_norm": (
        "比较不同基因型随环境变化的响应趋势。",
        "Compare how genotypes respond across environments.",
    ),
    "field_layout": (
        "按行列查看试验小区、区组边界、空间梯度和缺测位置。",
        "Check field positions, blocks, spatial trends and missing plots.",
    ),
}


def gallery_spec(spec):
    zh, en = PURPOSES[spec.id]
    item = spec.to_dict()
    item.update(purpose_zh=zh, purpose_en=en)
    if spec.id == "volcano_plot":
        item.update(name_zh="火山图", name_en="Volcano plot")
    return item
