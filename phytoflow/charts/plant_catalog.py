"""Plant research tools. A chart has one contract, regardless of how many cases use it."""

from .plant_art import thumbnail
from .studio_catalog import chart, check, mode, number, role

FAMILY = ("基因家族与调控", "Gene families & regulation")
GENOME = ("组装与泛基因组", "Assemblies & pangenomes")
GENETICS = ("群体与遗传", "Populations & genetics")
OMICS = ("功能与多组学", "Functional & multi-omics")
TRAITS = ("表型与田间", "Phenotypes & field trials")
DISTRIBUTIONS = ("分布与效应", "Distributions & effects")


def view(key, group, zh, en, desc, detail, guide, instructions, roles, options=(), tags=(), jobs=()):
    return chart(
        key,
        group,
        (zh, en),
        (desc, detail),
        (guide, instructions),
        roles,
        options,
        tags,
        thumbnail(key),
        jobs,
    )


def opt(key, zh, en, *aliases):
    return role(key, zh, en, *aliases, required=False)


GROUP = opt("group", "分组", "Group", "population", "class")
GENE = role("gene_id", "基因 ID", "Gene ID", "gene")
SAMPLE = role("sample", "样本", "Sample", "sample_id", "accession")
CHROM = role("chrom", "染色体", "Chromosome", "chr", "chromosome")
POS = role("position", "位置 (bp)", "Position (bp)", "pos", "bp", "position_bp")
VALUE = role("value", "测量值", "Value")
LABELS = check("show_labels", "显示标签", "Show labels")
MATRIX = role("values", "数值列", "Numeric columns", kind="multi_numeric")
START = role("start", "起点 (bp)", "Start (bp)", "start_bp")
END = role("end", "终点 (bp)", "End (bp)", "end_bp")
SIGNAL = opt("signal", "连续值", "Signal", "score")
ROW = role("row", "行", "Row", "feature", "gene_id", "term_id")
COL = role("column", "列", "Column", "col", "sample", "tissue")
PAIRS = (role("source", "来源", "Source", "from"), role("target", "去向", "Target", "to"))
STYLE = mode(
    "scale_mode", "色标", "Colour scale", ("auto", "自动 / Auto"), ("symmetric", "以零对称 / Centre on zero")
)


PLANT_SPECS = (
    view(
        "cis_track",
        FAMILY,
        "顺式元件位置图",
        "Cis-element tracks",
        "按扫描区间排列上游匹配，区分未扫描与零命中。",
        "Align upstream matches to each scanned span.",
        "每行一个匹配，位置相对参考点为负数。无命中时位置、元件和类别同时留空，用扫描长度 0 标记未扫描。"
        "相同基因、元件及坐标默认合并。可选数值列按基因附加热图，同基因重复行的值应相同。匹配仅为候选。",
        "Use negative offsets and positive scanned lengths. For no hits, leave position, motif and category blank. "
        "Use zero length for unscanned genes. Repeated values for each gene must agree. Matches are candidates.",
        (
            GENE,
            role("scanned_bp", "扫描长度 (bp)", "Scanned length (bp)"),
            role("position_bp", "相对位置 (bp)", "Relative offset (bp)", "position"),
            role("motif", "元件名", "Motif", "canonical_motif", "element"),
            role("category", "功能类别", "Category"),
            role(
                "tracks",
                "附加热图列（可多选）",
                "Optional heatmap columns",
                kind="multi_numeric",
                required=False,
            ),
        ),
        (
            check("collapse", "合并同一元件同一位置", "Collapse duplicate sites"),
            check("row_z", "附图按行标准化", "Row z-scores"),
        ),
        ("promoter", "cis", "启动子", "motif", "TFBS"),
        ("cis_elements_canonical_sites.tsv", "cis_elements_hits.tsv"),
    ),
    view(
        "locus_arrows",
        FAMILY,
        "基因邻域箭头图",
        "Gene neighbourhoods",
        "保留一个或多个区域内未配对基因的方向和相对距离。",
        "Compare oriented genes along unpaired local intervals.",
        "每行一个基因。坐标为 1 起始闭区间，链填 + 或 -。区域分别以首个基因起点对齐，可填每个区域的参考点。"
        "所有区域使用相同的 bp 比例，颜色表示家族，不推断同源性。",
        "Use 1-based closed coordinates and + or - strands. Regions align to their first start or a supplied origin. "
        "All regions share a bp scale. Colours denote families, not inferred orthology.",
        (
            role("region", "区域", "Region", "locus"),
            GENE,
            START,
            END,
            role("strand", "链", "Strand"),
            role("family", "家族", "Family", "orthogroup"),
            opt("origin", "参考点 (bp)", "Origin (bp)"),
        ),
        (LABELS,),
        ("gene cluster", "基因簇", "neighbourhood", "operon"),
    ),
    view(
        "variant_lollipop",
        FAMILY,
        "蛋白变异棒棒糖图",
        "Protein variant lollipops",
        "沿蛋白序列定位变异，比较携带数与后果类别。",
        "Show variant counts and classes along a protein.",
        "每行一个蛋白变异，提供统一蛋白长度、氨基酸位置、类别及计数。相同位置的不同变异错开标注。计数不等于频率。",
        "One distinct variant per row. Supply a common length in residues, a position, consequence and positive count. "
        "Shared positions are fanned out. Counts are not frequencies.",
        (
            role("variant", "变异名", "Variant"),
            role("residue", "氨基酸位置", "Residue"),
            role("length_aa", "蛋白长度", "Protein length"),
            role("consequence", "后果", "Consequence"),
            role("count", "携带数", "Count"),
        ),
        (LABELS,),
        ("protein", "mutation", "突变", "氨基酸"),
    ),
    view(
        "sequence_logo",
        FAMILY,
        "碱基频率标识图",
        "Nucleotide sequence logo",
        "从位置计数矩阵绘制字母堆叠，显示保守性。",
        "Render base stacks from a position count matrix.",
        "按位置填 A、C、G、T 的非负计数或比例，各行总和须大于零。信息量以均匀背景计算 2−H，无小样本校正。"
        "图示频率，不执行序列扫描。",
        "Enter nonnegative A, C, G, T counts or fractions. Every row must have a positive sum. Information is 2−H "
        "under a uniform background with no small-sample correction. No sequence scan is run.",
        (role("position", "位置序号", "Index", "pos"), *(role(b, b, b) for b in "ACGT")),
        (
            mode(
                "units",
                "高度",
                "Height",
                ("bits", "信息量 / Information (bits)"),
                ("frequency", "频率 / Frequency"),
            ),
        ),
        ("PFM", "PWM", "motif", "序列", "logo"),
    ),
    view(
        "annotated_tree",
        FAMILY,
        "带注释的系统树",
        "Annotated phylogeny",
        "按输入拓扑对齐叶端分组和数值轨道，支持矩形和环形。",
        "Attach groups and scores to a rectangular or circular tree.",
        "每行一条父子边，节点名唯一，根只有一个。可选分支长度须完整且非负。分组和数值仅填在叶端，留空表示未知。"
        "缺少长度时绘制拓扑，不推断分支支持率。可将 Newick 文件转成父子表导入。",
        "One parent–child edge per row. Supply one root and unique node IDs. Branch lengths must be complete and "
        "nonnegative if mapped. Only tips may have metadata. Without lengths, only topology is shown.",
        (
            role("parent", "父节点", "Parent"),
            role("child", "子节点", "Child"),
            opt("length", "枝长", "Branch length", "branch_length"),
            GROUP,
            SIGNAL,
        ),
        (
            mode("view", "布局", "Layout", ("rect", "矩形 / Rectangular"), ("circle", "环形 / Circular")),
            LABELS,
        ),
        ("Newick", "树", "phylogeny", "进化", "tree"),
    ),
    view(
        "genome_windows",
        GENOME,
        "基因组窗口轨迹",
        "Genomic window tracks",
        "多条染色体共用物理尺度，展示带缺口的窗口信号。",
        "Show window values at true genomic spans, retaining gaps.",
        "每行一个不重叠的 1 起始闭区间及连续值。缺口不插值，空值有灰色标记。缺少染色体全长时只显示到末个窗口。",
        "One non-overlapping 1-based closed interval per row. Gaps remain empty and missing values appear grey. "
        "Without a chromosome length, tracks end at the last supplied interval.",
        (
            CHROM,
            START,
            END,
            role("signal", "信号值", "Signal", "value", "density"),
            opt("length", "染色体长度", "Chromosome length", "chr_length"),
        ),
        (mode("view", "轨迹", "Track", ("bars", "直方轨迹 / Bars"), ("tiles", "热度轨迹 / Tiles")),),
        ("window", "density", "GC", "密度", "覆盖度"),
    ),
    view(
        "assembly_nx",
        GENOME,
        "组装连续性 Nx 曲线",
        "Assembly Nx curves",
        "按碱基累积比例比较组装片段长度与 N50、L50。",
        "Trace length against cumulative assembly fraction with N50 and L50.",
        "输入每个组装的全部片段及长度，每个组装内 ID 唯一。Nx 取累计长度首次达到 x% 的片段长度。过滤短片段会改变分母。",
        "Supply all contigs and unique IDs per assembly. Nx is the length crossing x% of assembly span. Filtering "
        "short contigs changes the denominator.",
        (
            role("assembly", "组装", "Assembly", "genome"),
            role("contig", "片段 ID", "Contig ID", "sequence", "scaffold"),
            role("length_bp", "长度 (bp)", "Length (bp)", "length"),
        ),
        (
            check("log_y", "纵轴取对数", "Log y-axis", False),
            number("nx", "标记 Nx (%)", "Mark Nx (%)", 50, 1, 99),
        ),
        ("N50", "L50", "contigs", "scaffolds", "组装质量"),
    ),
    view(
        "pan_core_curve",
        GENOME,
        "泛基因组与核心累积曲线",
        "Pan–core accumulation",
        "按家族占有频次计算无放回抽样时的期望家族数。",
        "Compute expected pan and core sizes under sampling without replacement.",
        "每行是出现在 k 个基因组中的家族数和总基因组数 N，需列全 k=1…N，缺失档填 0。"
        "曲线仅描述当前样本集合，不外推开放或封闭状态。",
        "For each k from 1 through N, give the number of families present in exactly k genomes, including zeros. "
        "The expectation describes these sampled genomes only.",
        (
            role("occupancy", "出现基因组数 k", "Occupancy k"),
            role("families", "家族数", "Families", "count"),
            role("genomes", "总基因组数 N", "Total genomes N"),
        ),
        (check("show_gap", "填充差异区域", "Shade accessory fraction"),),
        ("pangenome", "pan-genome", "core", "泛基因组", "稀释曲线"),
    ),
    view(
        "haplotype_tile",
        GENETICS,
        "单倍型等位矩阵",
        "Haplotype mosaic",
        "比较有序标记的等位状态，显式标记缺失。",
        "Compare allele states at ordered markers with explicit missingness.",
        "每行一个单倍型和标记。每个标记的坐标须一致。空白、点或 NA 表示缺失，未提供的组合也显示为缺失。"
        "按物理位置排序但等距排布，不推断定相。",
        "One haplotype and marker per record. Positions must agree per marker. Blank, dot, NA or absent combinations "
        "are missing. Columns are equally spaced in coordinate order. No phasing is inferred.",
        (
            role("haplotype", "单倍型", "Haplotype", "sample"),
            role("marker", "标记", "Marker", "snp"),
            POS,
            role("allele", "等位状态", "Allele"),
        ),
        (check("letters", "格内标注", "Show calls"),),
        ("haplotype", "SNP", "等位基因", "基因型"),
    ),
    view(
        "ld_triangle",
        GENETICS,
        "连锁不平衡三角图",
        "LD triangle",
        "按标记位置绘制成对 r²，保留未检测组合。",
        "Display pairwise r² below a physical marker map.",
        "同一染色体，每行一对不同的标记及各自位置，r² 限 0 到 1。缺失组合显示为灰色。只展示外部 LD 结果。",
        "Supply distinct marker pairs with consistent positions on one chromosome and r² between 0 and 1. "
        "Grey means unreported. LD is supplied externally.",
        (
            role("marker_a", "标记 A", "Marker A"),
            role("pos_a", "位置 A", "Position A"),
            role("marker_b", "标记 B", "Marker B"),
            role("pos_b", "位置 B", "Position B"),
            role("r2", "连锁 r²", "LD r²", "rsq"),
            opt("chrom", "染色体", "Chromosome", "chr"),
        ),
        (check("numbers", "标注 r²", "Print r²", False),),
        ("linkage", "LD", "SNP", "连锁"),
    ),
    view(
        "ancestry_q",
        GENETICS,
        "群体祖源成分图",
        "Ancestry proportions",
        "按群体排列样本 Q 矩阵，分隔群体并核验行和。",
        "Separate populations and validate sample ancestry vectors.",
        "每行一个唯一样本，各祖源比例在 0 到 1 之间。行和允许 0.001 的舍入误差，显示前除以行和。"
        "自动匹配 K1、Q1 等列名，其他名称请手选祖源列。图形不估计聚类数。",
        "One sample per row. Select only ancestry components. Nonnegative proportions must sum to one within 0.001. "
        "K1, Q1 and similar headers are detected automatically. Display normalizes rounding error. No clustering is performed.",
        (SAMPLE, GROUP, MATRIX),
        (check("sort_q", "组内按主成分及比例排序", "Order by dominant ancestry within group"),),
        ("admixture", "structure", "Q matrix", "祖源", "群体结构"),
    ),
    view(
        "regional_assoc",
        GENETICS,
        "局部关联与 LD 图",
        "Regional association and LD",
        "将局部关联强度、与指定标记的 r² 和重组率放在同一物理轴上。",
        "Align local association, LD to a lead marker and optional recombination.",
        "每行一个变异，限定同一条染色体，P 为原始正概率。lead 列用 1 指定唯一参考，其余为 0。"
        "请事先计算相对此参考的 r²，空白按未知处理。可选重组率使用 cM/Mb。",
        "Use one chromosome and positive raw P. Mark a single reference with lead=1, others 0. Provide external "
        "r² to that reference. Blanks are unknown. Optional recombination is in cM/Mb.",
        (
            CHROM,
            role("marker", "标记 ID", "Marker", "snp"),
            POS,
            role("pval", "原始 P", "Raw P", "p", "pvalue"),
            role("lead", "参考标记 (0/1)", "Lead (0/1)"),
            role("r2", "与参考的 r²", "LD r²", "rsq"),
            opt("recombination", "重组率", "Recombination", "cm_mb"),
        ),
        (LABELS,),
        ("locus", "GWAS", "LD", "区域", "重组率"),
    ),
    view(
        "matrix_bubble",
        OMICS,
        "双变量矩阵气泡图",
        "Bivariate bubble matrix",
        "格点面积与颜色分别编码两项指标，可叠加校正概率标记。",
        "Map area and colour to independent measures and mark adjusted probabilities.",
        "每个行列组合最多一条记录。面积值非负，零用加号、缺失用灰格。可选校正 P 只用于描边，原始 P 不会自动映射。",
        "Use one row per cell and nonnegative sizes. A plus means zero and grey means missing. Optional adjusted "
        "P controls the outline. Raw P is never assumed to be adjusted.",
        (
            ROW,
            COL,
            role("size", "面积", "Area", "count", "copies"),
            role("color", "颜色", "Colour", "colour", "score"),
            opt("padj", "校正 P", "Adjusted P", "fdr", "qvalue"),
        ),
        (STYLE, number("cutoff_pct", "描边阈值 (%)", "Outline threshold (%)", 5, 1, 100)),
        ("气泡矩阵", "dot plot", "bubble", "表达", "拷贝数"),
    ),
    view(
        "annotated_matrix",
        OMICS,
        "分组注释矩阵",
        "Annotated block matrix",
        "双侧分组条、区块分隔和行均值与热图严格对齐。",
        "Align group strips, boundaries and row means with a heatmap.",
        "按输入首次出现的顺序绘制。至少提供一侧分组，每个行名或列名只能属一组。缺口灰显。"
        "行标准化仅用已观测值，常量行显示为 0，右侧显示原始均值。",
        "First occurrence sets row and column order. Provide at least one group strip. Each ID has one group. "
        "Missing cells are grey. Row z uses observed values, constants map to zero. Means use original data.",
        (
            ROW,
            COL,
            VALUE,
            opt("row_group", "行分组", "Row class"),
            opt("col_group", "列分组", "Column class"),
        ),
        (
            check("row_z", "按行标准化", "Row z-scores"),
            check("group_blocks", "按分组重排", "Arrange in blocks", False),
        ),
        ("ComplexHeatmap", "注释热图", "模块", "block heatmap"),
    ),
    view(
        "enrichment_map",
        OMICS,
        "富集条目重叠网络",
        "Enrichment overlap map",
        "根据完整命中基因表计算 Jaccard 连接，保留无连边条目。",
        "Connect terms by Jaccard overlap and retain isolates.",
        "每行一个条目和一个命中基因。每条目去重成员数必须与填入的命中总数一致。不能直接使用截断的基因摘要。"
        "大小表示命中数，连线不代表调控或新的显著性检验。",
        "One term–gene pair per row. Unique members must match the reported total for each term. Do not use "
        "truncated summaries. Node size encodes counts. Edges denote overlap only.",
        (
            role("term", "条目 ID", "Term ID", "term_id"),
            GENE,
            role("count", "完整命中总数", "Full hit count", "hits"),
            opt("padj", "校正 P", "Adjusted P", "fdr"),
            opt("description", "简短名称", "Short name", "term_name"),
        ),
        (number("jaccard_pct", "Jaccard 下限 (%)", "Minimum Jaccard (%)", 20, 1, 100), LABELS),
        ("GO", "KEGG", "enrichment", "pathway", "共享基因", "Jaccard"),
    ),
    view(
        "rank_enrichment",
        OMICS,
        "排序基因集富集曲线",
        "Running enrichment score",
        "并列展示累积富集分数、命中位置与排序指标。",
        "Align running score, hits and ranking metric.",
        "每行一个唯一基因，输入完整排序指标及基因集成员 0/1。按指标降序，同分保持输入顺序。"
        "按绝对值加权或等权，仅展示 ES，不计算置换显著性或 NES。"
        "GSEA 传入曲线按 1e-12 容差取首峰。严格最大值沿用旧图规则。",
        "Use all ranked genes with unique IDs and binary membership. Sort by decreasing metric, preserving input "
        "order for ties. Weight by absolute metric or uniformly. No permutation P or NES. "
        "Use the first peak within 1e-12 for GSEA, or the strict maximum for older charts.",
        (
            GENE,
            role("metric", "排序指标", "Ranking metric", "stat", "score"),
            role("hit", "集合成员 (0/1)", "Hit (0/1)", "member"),
        ),
        (
            mode(
                "weight",
                "命中权重",
                "Hit weight",
                ("abs", "绝对值 / Absolute metric"),
                ("equal", "等权 / Uniform"),
            ),
            mode(
                "peak_rule",
                "绝对峰值判定",
                "Absolute peak rule",
                ("strict", "严格最大值 / Strict maximum"),
                ("first", "GSEA 首峰 / First within 1e-12"),
            ),
        ),
        ("GSEA", "通路", "running sum", "gene set"),
    ),
    view(
        "corr_links",
        OMICS,
        "相关三角矩阵与外部连线",
        "Correlation matrix with links",
        "把变量间相关和外部模型连线放在同一图内。",
        "Align a correlation triangle with external model links.",
        "kind 填 pair 或 link。pair 为两个变量的相关系数。link 从外部对象指向矩阵变量，值为有符号关联强度。"
        "仅绘制已提供的系数和可选校正 P，不自动执行 Mantel 检验。灰格表示未提供。",
        "For pair rows use two variables and their correlation. For link rows connect an external object to a "
        "matrix variable with a signed coefficient. Optional adjusted P applies to links. No Mantel test is run.",
        (
            role("kind", "记录类型", "Record kind", "type"),
            *PAIRS,
            role("coefficient", "关联值", "Coefficient", "r"),
            opt("padj", "校正 P", "Adjusted P", "fdr"),
        ),
        (number("cutoff_pct", "连线校正 P 阈值 (%)", "Link adjusted P threshold (%)", 5, 1, 100),),
        ("Mantel", "环境因子", "三角热图", "外部模型", "linkET"),
    ),
    view(
        "categorical_chord",
        OMICS,
        "分类流向弦图",
        "Directed category chords",
        "用带状弦连接两组类别，宽度对应流量。",
        "Link two sets of categories with ribbons sized by flow.",
        "每行一个来源、去向和正权重，相同组合求和。左右侧同名节点分别保留。图中宽度表示数量，不使用物理坐标。",
        "Supply a source, destination and positive weight. Repeated pairs sum. The two sides keep separate labels "
        "even when names match. Ribbon width encodes flow, with no physical coordinates.",
        (*PAIRS, role("weight", "数量", "Weight", "count", "value")),
        (
            mode(
                "ribbon_color",
                "连带颜色",
                "Ribbon colour",
                ("source", "按来源 / By source"),
                ("target", "按去向 / By target"),
            ),
        ),
        ("chord", "弦图", "环形流向", "上调", "下调"),
    ),
    view(
        "network_comparison",
        OMICS,
        "固定布局网络对照图",
        "Aligned network comparison",
        "在共享的节点位置和线宽尺度下对照多张网络。",
        "Compare networks with fixed node coordinates and edge scales.",
        "每行一个条件下的无向边。同一条件不可重复或反向重复，权重允许负数。各面板节点全集相同。"
        "缺边只表示未报告，连线不解释为调控。",
        "One undirected edge per condition. Use signed nonzero weights and no reversed duplicates. Node positions "
        "are shared. Missing edges mean unreported and carry no regulatory interpretation.",
        (
            role("condition", "条件", "Condition", "panel"),
            *PAIRS,
            role("weight", "有符号权重", "Signed weight", "r"),
        ),
        (LABELS,),
        ("coexpression", "比较网络", "WGCNA", "差异网络"),
    ),
    view(
        "nested_treemap",
        OMICS,
        "层级矩形树图",
        "Nested treemap",
        "按父类别组织子项，用矩形面积表示份额。",
        "Nest leaf areas inside their parent categories.",
        "每行一个父类别和子项的正权重。父类别内子项须唯一。面积按权重分配，须确保各行使用相同单位且没有重复计算。",
        "Supply positive, additive weights and unique items within a parent. Areas use a common denominator. "
        "Avoid double-counting overlapping categories.",
        (
            role("parent", "父类别", "Parent"),
            role("item", "子项", "Item", "child"),
            role("weight", "权重", "Weight", "count", "value"),
        ),
        (check("percent", "显示总量占比", "Show share of total"),),
        ("treemap", "面积", "hierarchy", "功能分类"),
    ),
    view(
        "effect_concordance",
        OMICS,
        "双比较效应象限图",
        "Effect concordance quadrants",
        "用双阈值分区统计两个比较中同向、反向和未过阈值的特征。",
        "Count agreeing and opposing effects above two thresholds.",
        "每个基因提供两个方向定义一致的 log₂ 变化。可同时映射两列校正 P。"
        "两轴绝对值均达到阈值且通过可选概率筛选才归入象限。零无方向，不推断两个效应有显著差异。",
        "Align contrasts before entering two log₂ effects per gene. Supply both adjusted probabilities or neither. "
        "Both effects must pass thresholds. Zero has no direction. This is not a test of interaction.",
        (
            GENE,
            role("effect_a", "效应 A", "Effect A", "log2fc_a"),
            role("effect_b", "效应 B", "Effect B", "log2fc_b"),
            opt("padj_a", "校正 P A", "Adjusted P A"),
            opt("padj_b", "校正 P B", "Adjusted P B"),
        ),
        (
            number("effect_cut", "效应绝对值阈值", "Absolute effect threshold", 1.0, 0, 100, step=0.1),
            number("cutoff_pct", "校正 P 阈值 (%)", "Adjusted P threshold (%)", 5, 1, 100),
        ),
        ("DEG", "四象限", "nine quadrant", "转录组", "一致性"),
    ),
    view(
        "forest_interval",
        DISTRIBUTIONS,
        "效应区间森林图",
        "Forest intervals",
        "用点和区间比较差值或比值，保留原始上下界。",
        "Compare estimates and supplied intervals on linear or ratio axes.",
        "每行一个独立标签，填估计值及包含该值的上下界。差值参考线为 0，比值为 1，比值须为正。"
        "仅绘制给定区间，不合并效应、不补算显著性。",
        "One distinct label per row. Supply bounds containing the estimate. Reference is zero for differences and "
        "one for positive ratios. No pooling or significance test.",
        (
            role("label", "条目", "Label", "trait", "study"),
            role("estimate", "估计值", "Estimate", "effect"),
            role("low", "下界", "Lower bound", "lower", "ci_low"),
            role("high", "上界", "Upper bound", "upper", "ci_high"),
            GROUP,
        ),
        (
            mode(
                "measure",
                "效应尺度",
                "Effect scale",
                ("difference", "差值 / Difference"),
                ("ratio", "比值 / Ratio"),
                ("log_ratio", "比值对数轴 / Ratio on log axis"),
            ),
            check("numbers", "显示数值", "Print estimates"),
        ),
        ("forest", "confidence", "效应量", "置信区间", "meta"),
    ),
    view(
        "paired_change",
        TRAITS,
        "配对变化与差值图",
        "Paired changes and differences",
        "按个体 ID 连线，并单列同一个体的差值分布。",
        "Connect measurements by ID and show within-pair differences.",
        "长表，每个 ID 在两个条件下各一条。按条件首次出现顺序计算第二个减第一个。"
        "不完整配对会标明数量并排除。可叠加箱线，不执行独立样本检验。",
        "Use one row per ID per condition, exactly two conditions. Difference is second minus first in input order. "
        "Incomplete pairs are counted and excluded. No independent-sample test.",
        (
            role("pair_id", "配对 ID", "Pair ID", "plant", "subject"),
            role("condition", "条件", "Condition", "time"),
            VALUE,
        ),
        (
            check("boxes", "叠加箱线", "Show boxes"),
            check("reverse", "反转条件顺序", "Reverse conditions", False),
        ),
        ("paired", "重复测量", "配对箱线", "slope", "dumbbell"),
    ),
    view(
        "ridge_density",
        DISTRIBUTIONS,
        "山脊密度图",
        "Ridgeline densities",
        "在同一数轴上比较多组连续观测的核密度。",
        "Compare group kernel densities along a shared numeric axis.",
        "每组至少 3 个观测，且组内存在差异。采用高斯核和 Scott 带宽，可调整倍数。"
        "等面积视图可比较峰高，等高视图仅比较形状。曲线尾部可超出观测范围。",
        "Use at least three nonconstant observations per group. Gaussian kernels use a multiple of Scott bandwidth. "
        "Equal-height mode compares shape only. Tails can extend beyond observed values.",
        (role("group", "组", "Group", "stage"), VALUE),
        (
            number("bandwidth_pct", "带宽比例 (%)", "Bandwidth (%)", 100, 25, 300),
            check("normalize_peak", "各组等高", "Equal peak height", False),
        ),
        ("ridgeline", "核密度", "分布", "KDE"),
    ),
    view(
        "ecdf",
        DISTRIBUTIONS,
        "经验累积分布图",
        "Empirical cumulative distribution",
        "保留并列观测，比较各组在给定阈值以下的比例。",
        "Compare observed fractions at or below any threshold with ties.",
        "每行一个独立观测。每组分别用样本总数作分母。阶梯右连续，不平滑，也不校正删失。"
        "不能直接替代有删失的存活分析。",
        "One observation per row. Right-continuous empirical steps use group-specific denominators. No smoothing "
        "or censoring correction. Do not use censored survival data.",
        (VALUE, GROUP),
        (
            mode(
                "view",
                "纵轴",
                "Y-axis",
                ("cdf", "小于等于 / At or below"),
                ("tail", "严格大于 / Strictly above"),
            ),
        ),
        ("ECDF", "分位数", "累计比例", "distribution"),
    ),
    view(
        "ternary",
        TRAITS,
        "三元组成图",
        "Ternary composition",
        "把三项非负组分归一化到三角坐标，保留原始总量。",
        "Project three parts to a simplex while retaining totals.",
        "每个样本三项同单位组分，和须大于零。顶点名称沿用选中的列名。默认转换为比例，可改为严格检查百分比。",
        "Each sample has three nonnegative parts in the same units with a positive total. Vertex labels follow "
        "mapped columns. Normalize by sum or verify a total of 100.",
        (
            SAMPLE,
            role("part_a", "组分 A", "Part A", "root", "oil", "lycopene", "catechins", "Bacillota"),
            role("part_b", "组分 B", "Part B", "stem", "protein", "carotene", "caffeine", "Pseudomonadota"),
            role("part_c", "组分 C", "Part C", "leaf", "other", "chlorophyll", "theanine", "Actinomycetota"),
            GROUP,
        ),
        (
            check("require_100", "强制合计 100", "Require sum of 100", False),
            check("show_labels", "显示样本名", "Label samples", False),
        ),
        ("ternary", "三角图", "biomass", "成分", "分配"),
    ),
    view(
        "joint_marginal",
        DISTRIBUTIONS,
        "边际分布联合图",
        "Joint and marginal distributions",
        "让每对观测与同一批样本的两个边际直方图对齐。",
        "Align paired observations with both marginal histograms.",
        "每行一对有效数值。所有组使用相同的分箱边界，边际计数按组堆叠。只比较观测分布，不拟合因果关系。",
        "One valid x and y per observation. All groups share bin edges. Marginal counts stack by group. "
        "No regression or causal model is fitted.",
        (role("x", "X 观测", "X"), role("y", "Y 观测", "Y"), GROUP),
        (number("bins", "分箱数", "Bins", 14, 3, 60),),
        ("marginal", "散点", "联合分布", "jointplot"),
    ),
    view(
        "reaction_norm",
        TRAITS,
        "基因型环境反应规范图",
        "Genotype reaction norms",
        "对照不同基因型的跨环境均值、重复数和标准误。",
        "Align genotype means, replicates and standard errors across environments.",
        "每行一个独立重复。环境按首次出现顺序排列，缺失组合断线，单重复不绘制标准误。"
        "线条交叉是描述性现象，未进行互作检验。",
        "Supply independent replicates. Environments follow input order. Missing combinations break lines. "
        "SE needs at least two replicates. Crossing lines are descriptive only.",
        (
            role("genotype", "基因型", "Genotype", "line"),
            role("environment", "环境", "Environment", "site"),
            role("replicate", "重复 ID", "Replicate ID", "rep"),
            VALUE,
        ),
        (
            check("show_raw", "显示原始重复", "Show replicates"),
            check("show_se", "显示标准误", "Show standard error"),
        ),
        ("GxE", "G×E", "多环境", "互作", "育种", "reaction norm"),
    ),
    view(
        "field_layout",
        TRAITS,
        "田间小区布局图",
        "Field trial layout",
        "按田间行列定位小区、区组边界、缺测和品系。",
        "Locate plots, block borders, missing scores and lines on a field grid.",
        "行列为正整数，每个位置只有一个小区。未设置的小区留白，已设置但缺测的小区填灰。"
        "第一行默认在上，坐标是试验位置，不是经纬度。",
        "Use positive integer coordinates and one plot per location. Empty positions are blank and unmeasured "
        "plots are grey. Row one starts at the top. Coordinates are local to the trial.",
        (
            role("row", "田间行", "Field row"),
            role("column", "田间列", "Field column", "col"),
            role("plot", "小区 ID", "Plot ID", "plot_id"),
            role("block", "区组", "Block"),
            opt("genotype", "品系", "Genotype", "line"),
            role("value", "表型测量", "Phenotype", "score"),
        ),
        (
            mode(
                "labels",
                "格内标签",
                "Cell label",
                ("genotype", "品系 / Genotype"),
                ("plot", "小区 / Plot"),
                ("value", "测量值 / Value"),
                ("none", "隐藏 / None"),
            ),
            check("flip", "第一行放底部", "Row one at bottom", False),
        ),
        ("field", "田间", "小区", "试验设计", "block", "空间表型"),
    ),
)
PLANT_IDS = frozenset(s.id for s in PLANT_SPECS)

# Mapping these columns is mandatory, but a blank cell encodes a defined missing state.
NULLABLE = {
    "matrix_bubble": {"size", "color"},
    "paired_change": {"value"},
    "annotated_matrix": {"value"},
    "cis_track": {"position_bp", "motif", "category"},
    "genome_windows": {"signal"},
    "haplotype_tile": {"allele"},
    "regional_assoc": {"r2"},
    "field_layout": {"value"},
}
