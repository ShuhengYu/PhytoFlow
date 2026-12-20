"""Bilingual case index and trusted, local data loaders for BioChart.

The source tables are synthetic. Each case is keyed independently of its position
in the gallery. Styles are starting choices and never count as new chart types.
"""

from __future__ import annotations

from .case_legacy import FRESH_BOTH, extra_table
from .demo_data import get_demo_tsv
from .plant_catalog import PLANT_IDS
from .plant_examples import plant_table
from .series_catalog import series_cases

CASE_EDITION = "plant-1"
GENOME = ("基因组与泛基因组", "Genomes & pangenomes")
FAMILY = ("家族与调控", "Gene families")
BREEDING = ("遗传与育种", "Genetics & breeding")
RNA = ("表达与富集", "Expression & enrichment")
TRAIT = ("表型与生理", "Phenotypes & physiology")
ECO = ("生态与环境", "Ecology & environment")
INTEGRATION = ("网络与多组学", "Networks & multi-omics")


def story(area, zh, en, tip, guide, **opts):
    return {
        "area_zh": area[0],
        "area_en": area[1],
        "title_zh": zh,
        "title_en": en,
        "tip_zh": tip,
        "tip_en": guide,
        "options": opts,
    }


# Each pair follows one input contract. Keep the original demo entry point
# separate so earlier recipes and case identifiers remain stable.
STORIES = {
    "grouped_bar": (
        story(
            RNA,
            "拟南芥叶片衰老与干旱响应",
            "Leaf ageing and drought response",
            "先对照同一基因在三个处理中的 TPM，再看四个重复的离散程度。",
            "Compare TPM within each gene, then inspect the four replicates.",
            show_sig=False,
        ),
        story(
            TRAIT,
            "四种谷物的低氮根长",
            "Root elongation under limited nitrogen",
            "同一物种内比较三档氮供应。误差棒表示独立植株的标准误。",
            "Compare three nitrogen supplies per crop. Bars show SE across plants.",
            show_sig=False,
            err_type="se",
            ylabel="Root length (cm)",
        ),
    ),
    "stacked_bar": (
        story(
            FAMILY,
            "十字花科 WRKY 亚家族规模",
            "WRKY subfamilies in Brassicaceae",
            "比较不同物种的亚家族计数。倍性和注释完整度会影响总数。",
            "Compare subfamily counts with ploidy and annotation coverage in mind.",
        ),
        story(
            TRAIT,
            "玉米生育期干物质分配",
            "Maize biomass allocation by stage",
            "按生育期查看根、叶、茎和籽粒份额。百分比不能说明总干重。",
            "Follow root, leaf, stem and grain shares. Percentages omit total dry mass.",
            normalize=True,
            ylabel="Dry mass share (%)",
        ),
    ),
    "pie_donut": (
        story(
            FAMILY,
            "家族复制类型构成",
            "Duplication classes within a family",
            "先确认复制类型互斥，再解读串联和分散复制的相对份额。",
            "Check that duplication categories are mutually exclusive before reading their shares.",
        ),
        story(
            GENOME,
            "组装保守基因完整性",
            "Assembly completeness groups",
            "四类为单拷贝完整、多拷贝完整、片段化和缺失。完整总数由前两类相加。",
            "Sum complete single-copy and duplicated groups for total completeness.",
            donut=False,
        ),
    ),
    "radar_chart": (
        story(
            TRAIT,
            "WRKY 相关株系的逆境指标",
            "Stress profiles across WRKY lines",
            "沿同一性状轴比较株系，确认各指标已经换算到共同评分尺度。",
            "Compare lines on the same axis after conversion to comparable scores.",
        ),
        story(
            BREEDING,
            "早中晚熟材料的多性状评分",
            "Traits across maturity groups",
            "比较七项标准化评分。高植株等性状的高分不一定代表育种优势。",
            "Inspect seven standardized scores. A higher score need not be a breeding advantage.",
        ),
    ),
    "hist_kde": (
        story(
            FAMILY,
            "WRKY 与 NAC 蛋白分子量",
            "Molecular mass of WRKY and NAC proteins",
            "查看两组的中位数与分布尾部，检查长度异常的候选成员。",
            "Compare medians and tails for proteins with unusual molecular mass.",
        ),
        story(
            GENOME,
            "核心与可变基因的长度分布",
            "Gene length by occupancy class",
            "统一基因长度定义后比较分布，短序列堆积也可能反映注释片段。",
            "Check the gene-length definition. Short sequences may include fragmented annotations.",
            xlabel="Gene length (bp)",
            bins=26,
        ),
    ),
    "box_jitter": (
        story(
            RNA,
            "处理间表达量与原始观测",
            "Expression across leaf treatments",
            "同时查看 log₂ TPM 的组内波动和中位数。散点是独立观测。",
            "Read within-group dispersion and medians on the log₂ TPM scale.",
            stat_test="none",
        ),
        story(
            TRAIT,
            "盐度梯度与幼苗根长",
            "Seedling roots along a salinity gradient",
            "每株只出现一次。比较三档盐度下的中位数和极端值。",
            "Each plant occurs once. Compare medians and outliers at three salinities.",
            stat_test="none",
            ylabel="Root length (cm)",
        ),
    ),
    "violin_box": (
        story(
            TRAIT,
            "水稻籽粒锌含量分布",
            "Rice grain zinc concentration",
            "对照三个施锌水平，宽度反映密度，内部箱线标记四分位数。",
            "Read density width and inner quartiles for three zinc levels.",
            stat_test="none",
            ylabel="Zn (mg/kg)",
        ),
        story(
            TRAIT,
            "缺水到复水的叶绿素读数",
            "Leaf greenness from stress to recovery",
            "这里比较各时期独立取样的 SPAD 分布，同株重复测量应使用配对图。",
            "These SPAD samples are independent by stage. Use a paired view for repeated plants.",
            stat_test="none",
        ),
    ),
    "raincloud": (
        story(
            BREEDING,
            "野生种、地方品种与育成种的千粒重",
            "Thousand-grain mass across germplasm",
            "把原始点与分布轮廓对照，检查极端籽粒重量是否由少数材料驱动。",
            "Use individual points to see how many accessions contribute to each tail.",
        ),
        story(
            ECO,
            "不同来源地材料的抽穗天数",
            "Heading time by provenance",
            "比较共同园中各来源地的抽穗分布，来源地不能单独解释差异。",
            "Compare heading dates in a common garden. Provenance alone does not establish cause.",
        ),
    ),
    "scatter_reg": (
        story(
            FAMILY,
            "重复基因对的 Ka 与 Ks",
            "Ka and Ks of duplicated pairs",
            "逐对核实两个替换率。回归斜率不能当成每一对的 Ka/Ks。",
            "Check paired substitution rates. A fitted slope does not equal each pair's Ka/Ks.",
        ),
        story(
            TRAIT,
            "阳叶与阴叶的叶面积和干重",
            "Sun and shade leaf allometry",
            "比较两组的取值区间与趋势，先核实是否有共同的叶面积范围。",
            "Check overlap in sampled leaf areas before comparing mass trends.",
            xlabel="Leaf area (cm²)",
            ylabel="Dry mass (mg)",
        ),
    ),
    "line_area": (
        story(
            RNA,
            "胁迫响应基因的时间过程",
            "Expression trajectories under stress",
            "保留不等间隔的小时坐标，对照早期和晚期响应。",
            "Keep actual sampling hours when comparing early and late responses.",
        ),
        story(
            TRAIT,
            "三品种株高生长过程",
            "Height trajectories in three cultivars",
            "按播后天数比较株高曲线，曲线连接的是各时间点观测。",
            "Compare observed height by days after sowing. No growth model is fitted.",
            xlabel="Days after sowing",
            ylabel="Height (cm)",
            area_fill=False,
        ),
    ),
    "pca_score": (
        story(
            RNA,
            "叶龄和处理下的转录样本",
            "Transcript profiles across leaf ages",
            "检查同组重复是否接近，并用解释率判断前两轴能表达多少差异。",
            "Check replicate proximity and the variance explained by the first two PCs.",
        ),
        story(
            BREEDING,
            "油菜生态型的七性状主成分",
            "Agronomic PCA of oilseed rape ecotypes",
            "七项性状量纲不同，先按列标准化。样本聚集仅用于探索。",
            "Scale the seven traits before interpreting exploratory clusters.",
            show_labels=False,
        ),
    ),
    "pcoa_plot": (
        story(
            ECO,
            "根、根际和土壤群落差异",
            "Root, rhizosphere and bulk soil communities",
            "用非负丰度计算 Bray–Curtis 距离，检查样本间组成差异。",
            "Inspect between-sample Bray–Curtis distances computed from nonnegative abundances.",
            show_labels=False,
        ),
        story(
            INTEGRATION,
            "叶片成熟过程的代谢组成",
            "Metabolite profiles across leaf ages",
            "各行合计相同。比较叶龄间组成，不能据此推算代谢物绝对含量。",
            "Equal row totals support composition comparisons only.",
            show_labels=False,
        ),
    ),
    "corr_heatmap": (
        story(
            INTEGRATION,
            "衰老标记与叶片生理相关",
            "Senescence markers and leaf physiology",
            "对照相关方向与 BH 校正结果。每一行代表同一份叶样。",
            "Each row is a matched leaf sample. Review signs and BH-adjusted tests.",
        ),
        story(
            BREEDING,
            "根系、用水量与产量性状",
            "Root traits, water use and yield",
            "查看 Spearman 秩相关，留意样本中共同生长梯度带来的关联。",
            "Inspect Spearman associations while accounting for shared growth gradients.",
            method="spearman",
        ),
    ),
    "cluster_heatmap": (
        story(
            RNA,
            "干旱与自然衰老中的表达模块",
            "Drought and age-associated expression",
            "按行标准化后比较同一基因的相对变化。颜色不能跨行比较绝对表达。",
            "Compare relative changes within a gene after row scaling.",
        ),
        story(
            FAMILY,
            "花蕾到结实的 MADS 表达谱",
            "MADS expression from bud to pod",
            "锁定列顺序，保留四个发育阶段各三个重复。聚类只作用于行。",
            "Keep three replicates per stage in order and cluster only genes.",
            cluster_cols=False,
        ),
    ),
    "venn_petal": (
        story(
            RNA,
            "多种胁迫下的共享响应基因",
            "Shared responses to stress treatments",
            "在统一背景和筛选标准下，检查四份清单的共有与特异 ID。",
            "Compare four lists with a common universe and consistent cutoffs.",
        ),
        story(
            INTEGRATION,
            "根、叶和种子的检出蛋白",
            "Detected proteins in three organs",
            "空白单元格为补齐列长，未检出可能与检测灵敏度有关。",
            "Blank cells pad unequal lists. Detection limits can explain absent proteins.",
        ),
    ),
    "upset_plot": (
        story(
            RNA,
            "五种处理的排他交集",
            "Exact intersections across five treatments",
            "竖向实点表示参与交集的处理，柱长读取精确组合的成员数。",
            "Read the count for the exact membership pattern marked by filled dots.",
        ),
        story(
            GENOME,
            "五种十字花科材料的同源群",
            "Orthogroups across five Brassicaceae taxa",
            "用同一套 OG 编号对照五份列表，留意显示的交集数上限。",
            "Use the same OG namespace for all lists and check how many intersections are shown.",
            max_intersections=20,
        ),
    ),
    "sankey_alluvial": (
        story(
            INTEGRATION,
            "转录因子家族与响应类别",
            "TF families and response categories",
            "顺着连带查看家族、表达分类与功能的计数关系，连线没有因果含义。",
            "Trace counts between family, response and function without assuming causation.",
        ),
        story(
            GENOME,
            "核心和可变家族的功能流向",
            "Occupancy, conservation and function",
            "沿中间节点核对输入和输出总数，避免把重复注释计算两遍。",
            "Verify flow conservation through intermediate nodes and avoid double counting.",
        ),
    ),
    "volcano_plot": (
        story(
            RNA,
            "叶片衰老差异表达与候选标记",
            "Differential expression in ageing leaves",
            "核对比较方向、log₂ 倍数和校正 P，检查极小概率的展示。",
            "Check the contrast direction, fold-change cutoff and adjusted probability scale.",
        ),
        story(
            RNA,
            "油菜根系胁迫响应候选基因",
            "Stress-responsive candidates in rapeseed roots",
            "把效应阈值调为 1.5，查看高倍数且通过校正阈值的基因。",
            "Review genes passing both the adjusted cutoff and an absolute log₂ effect of 1.5.",
            lfc_cut=1.5,
            top_n=6,
        ),
    ),
    "ma_plot": (
        story(
            RNA,
            "水稻叶片的丰度与效应",
            "Abundance and effects in rice leaves",
            "比较低丰度和高丰度区的变化幅度。左端离散不等于更强的生物响应。",
            "Compare effect spread at low and high abundance. Dispersion alone does not imply response.",
        ),
        story(
            RNA,
            "玉米幼根的平均表达与差异",
            "Mean abundance in maize root contrasts",
            "检查高变动候选是否仅集中在低计数区，结合原始表复核。",
            "Check whether large effects cluster at low mean counts and revisit the input rows.",
            top_n=5,
        ),
    ),
    "enrich_bubble": (
        story(
            RNA,
            "根系离子稳态与水分响应条目",
            "Ion homeostasis and water response in roots",
            "对照富集比例、命中数和校正 P，分别定位大集合和高比例条目。",
            "Separate large hit counts from high enrichment ratios and small adjusted P.",
        ),
        story(
            INTEGRATION,
            "种子油脂相关功能条目",
            "Functions associated with seed lipids",
            "各条目的背景大小可能不同。先确认富集比定义，再做组间对照。",
            "Check enrichment ratio definitions and background sizes before comparison.",
        ),
    ),
    "chrom_map": (
        story(
            FAMILY,
            "拟南芥 WRKY 的染色体位置",
            "Arabidopsis WRKY positions",
            "对照染色体长度和成员位置，检查相邻成员的复制分类。",
            "Check chromosome spans and duplication assignments for neighbouring genes.",
        ),
        story(
            FAMILY,
            "水稻 NAC 亚群位置图",
            "Rice NAC subgroups on chromosomes",
            "示例选择六条染色体，坐标使用各自全长，未列出的染色体不参与。",
            "The example covers six chromosomes with their own lengths. Other chromosomes are omitted.",
        ),
    ),
    "gene_structure_track": (
        story(
            FAMILY,
            "WRKY 成员的外显子结构",
            "WRKY coding and untranslated regions",
            "区分 CDS 与非翻译区，核对不同转录本坐标是否使用同一方向。",
            "Separate CDS and UTR segments and verify transcript orientation.",
            unit_label="bp",
        ),
        story(
            FAMILY,
            "白菜 NAC 转录本结构比较",
            "Brassica NAC transcript architectures",
            "对照各转录本区段数与间隔。每个 ID 对应一条转录本。",
            "Compare segment counts and gaps for one transcript per identifier.",
            unit_label="bp",
        ),
    ),
    "gwas_manhattan": (
        story(
            BREEDING,
            "油菜花期关联信号",
            "Flowering-time association scan",
            "定位峰所在的染色体和标记。关联峰无法直接确定因果基因。",
            "Locate peaks by chromosome and marker. Association alone does not identify a causal gene.",
        ),
        story(
            BREEDING,
            "谷物粒重关联区段",
            "Grain-weight association peaks",
            "对照两个局部信号区与预设参考线，阈值须按实际研究方案调整。",
            "Compare local peaks to the guide lines. Set thresholds for the actual study.",
            top_n=4,
        ),
    ),
    "gwas_qq": (
        story(
            BREEDING,
            "均匀模拟 P 值的分位数",
            "Uniform-null association probabilities",
            "以均匀分布为参照，观察有限样本在尾端的自然波动。",
            "Inspect finite-sample variability in the tail under a simulated uniform null.",
        ),
        story(
            BREEDING,
            "少量强信号下的 QQ 尾部",
            "Tail departures with sparse signals",
            "分开看整体偏离和少量尾部偏离。该图不能独自诊断混杂来源。",
            "Distinguish a tail departure from a global shift. The cause requires additional checks.",
        ),
    ),
    "synteny_atlas": (
        story(
            GENOME,
            "白菜、甘蓝与油菜的共线性区块",
            "Syntenic blocks across Brassica genomes",
            "在相同锚点上切换连带和点图，检查区块方向及染色体尺度。",
            "Switch between ribbons and dots for the same anchors to inspect block orientation.",
        ),
        story(
            GENOME,
            "水稻与高粱的反向锚点",
            "Opposite anchor order in rice and sorghum",
            "比较三个区块的点图方向，单凭方向不能认定发生了倒位。",
            "Compare anchor order across three blocks and seek independent evidence for inversions.",
            view="dots",
        ),
    ),
    "genome_circos": (
        story(
            GENOME,
            "表达、密度与染色体连带",
            "Expression, density and physical links",
            "从外圈依次核对染色体、区间、热图和柱形轨道。连带两端使用 bp 坐标。",
            "Read from chromosomes to intervals, heat and bars. Link endpoints are in bp.",
        ),
        story(
            INTEGRATION,
            "染色体表达、密度与性状散点",
            "Expression, density and trait tracks",
            "在同一窗口对照三条轨道，散点半径编码原始性状分数。先核实各轨道的单位。",
            "Compare three tracks per interval. Point radius represents the supplied trait score.",
            tracks="heat_bar_point",
            width=8.6,
            height=6.4,
        ),
    ),
    "network_venn": (
        story(
            RNA,
            "干旱、盐和低温的共同响应",
            "Responses to drought, salt and cold",
            "按基因 ID 查询归属，检查三组共同成员和各自独有成员。",
            "Look up individual IDs to verify shared and exclusive members.",
        ),
        story(
            RNA,
            "不同光质的响应成员归属",
            "Responses to four light treatments",
            "比较四组的交集矩阵，先合并同组重复 ID。",
            "Inspect membership in four light treatments after within-set deduplication.",
            view="matrix",
        ),
    ),
    "interaction_network": (
        story(
            FAMILY,
            "转录因子和靶基因的关系",
            "Transcription factors and target genes",
            "逐一核对来源和目标，箭头仅表示输入表中已提供的方向。",
            "Check each source and target. Arrows encode supplied directions only.",
        ),
        story(
            INTEGRATION,
            "转录因子、酶基因与代谢物分层",
            "TF, enzyme and metabolite layers",
            "按层查看输入关系，核对跨层连接。每条边都需独立证据支持。",
            "Trace the supplied inter-layer links. Each would require independent evidence.",
            view="layers",
            labels=20,
        ),
    ),
    "radial_heatmap": (
        story(
            FAMILY,
            "WRKY、NAC 和 MYB 的处理响应",
            "Treatment responses of three TF families",
            "按家族分段核对组内重复，用行 z 分数查看相对表达。",
            "Compare replicates by family using row-standardized expression.",
        ),
        story(
            RNA,
            "昼夜周期的表达峰相位",
            "Phases of diurnal expression",
            "从 T0 起依次查看八个时间点，峰所在位置提示相位差异。",
            "Inspect eight ordered time points from T0 for possible phase differences.",
            view="full",
            height=6.2,
        ),
    ),
    "sample_map": (
        story(
            ECO,
            "油菜生态型采样分布",
            "Sampling locations of rapeseed ecotypes",
            "检查经纬度次序和重复位置。真实材料共享前需核对地点隐私。",
            "Check coordinate order and overlapping sites. Review location privacy before sharing.",
        ),
        story(
            ECO,
            "跨大陆种质来源地",
            "Global provenance of germplasm",
            "按来源地检查采样覆盖。点数不代表种群丰度。",
            "Inspect geographic coverage. Point counts do not estimate population abundance.",
            view="world",
            labels=False,
        ),
    ),
    "module_trait": (
        story(
            INTEGRATION,
            "共表达模块与生长性状",
            "Co-expression modules and growth traits",
            "颜色读取相关方向，标记读取校正概率。模块颜色名称只是标识。",
            "Read correlation direction and adjusted probabilities separately. Module colours are identifiers.",
        ),
        story(
            INTEGRATION,
            "种子组分与共表达模块",
            "Seed composition and co-expression modules",
            "切换气泡视图，对照油分、蛋白和粒重等性状中的相关方向。",
            "Compare signs across oil, protein and seed-mass traits using the bubble view.",
            view="bubbles",
        ),
    ),
    "cis_track": (
        story(
            FAMILY,
            "白菜 TCP 启动子与组织表达",
            "Brassica TCP promoters and tissue expression",
            "逐行对照上游元件、命中数和根、叶、花蕾和果实表达。相同元件在同一位置只计一次。",
            "Match upstream sites to expression by gene. Duplicate motif positions collapse by default.",
            width=9.5,
            height=6.2,
        ),
        story(
            FAMILY,
            "水稻 NAC 逆境响应与扫描缺口",
            "Rice NAC response and promoter gaps",
            "区分完整扫描零命中、短启动子和未扫描记录。热图按基因对齐四个时间点。",
            "Separate zero hits, short spans and unscanned genes. Align the four time points by ID.",
            width=9.7,
            height=6.4,
        ),
    ),
    "locus_arrows": (
        story(
            GENOME,
            "油菜同源区段的邻域结构",
            "Local gene order in Brassica regions",
            "以参考位点对齐四个区段。箭头表示链方向，距离保留物理比例。",
            "Align four loci to a common origin and inspect strand and physical distances.",
        ),
        story(
            FAMILY,
            "稻属代谢基因簇候选邻域",
            "Candidate metabolic neighbourhoods in rice",
            "比较五个区域中的基因缺口和方向，缺少箭头也可能是注释缺漏。",
            "Compare five regions and consider annotation gaps before inferring gene loss.",
            width=8.5,
        ),
    ),
    "variant_lollipop": (
        story(
            BREEDING,
            "候选蛋白的氨基酸替换分布",
            "Substitutions along a candidate protein",
            "注意第 244 位的两种变异。线条根部定位残基，顶端表示携带数。",
            "Two variants share residue 244. Follow stems back to the residue and read counts at the tips.",
        ),
        story(
            FAMILY,
            "长蛋白不同区段的变异计数",
            "Variant counts across a long protein",
            "将变异标注与全长对应，比较截短候选和其他替换的计数。",
            "Compare counts for a candidate premature stop and other substitutions against full protein length.",
        ),
    ),
    "sequence_logo": (
        story(
            FAMILY,
            "启动子元件各位置的信息量",
            "Information at promoter motif positions",
            "观察中央碱基的保守性。每列高度取决于碱基频率与熵。",
            "Inspect conservation in the central bases. Stack height reflects information content.",
        ),
        story(
            FAMILY,
            "候选元件位置频率的逐列比较",
            "Base fractions across motif positions",
            "各位置总高度为 1，直接读组分频率。切换到信息量可比较保守性。",
            "Each stack sums to one. Switch to bits to compare conservation instead of fractions.",
            units="frequency",
        ),
    ),
    "annotated_tree": (
        story(
            FAMILY,
            "白菜 TCP 叶端分类与位点数",
            "TCP clades and site counts in Brassica",
            "从枝长、叶端分组和右侧计数条分别读信息。注释按节点 ID 绑定。",
            "Read supplied branch lengths, tip groups and count tiles independently. Annotations follow node IDs.",
        ),
        story(
            FAMILY,
            "水稻 NAC 环形树与响应分数",
            "Rice NAC tree and response scores",
            "外环表示每个叶端的连续分数，分支来自输入拓扑，颜色不表示支持率。",
            "Read the external score ring separately from input topology and branch support.",
            view="circle",
            height=7.4,
            width=8.4,
        ),
    ),
    "genome_windows": (
        story(
            GENOME,
            "白菜染色体窗口基因密度",
            "Gene counts in Brassica chromosome windows",
            "逐一检查固定 500 kb 窗口内的计数。灰格为缺测，窗口间空白为未覆盖区域。",
            "Read counts in 500 kb windows. Grey indicates missing scores and gaps indicate absent windows.",
        ),
        story(
            GENOME,
            "多条染色体的双向窗口信号",
            "Signed signals along chromosomes",
            "按 200 kb 窗口展示正负信号，色标在零点对称，空白区不插值。",
            "Read signed 200 kb windows on a zero-centred scale without interpolating gaps.",
            view="tiles",
        ),
    ),
    "assembly_nx": (
        story(
            GENOME,
            "植物基因组组装阶段连续性",
            "Contiguity across assembly stages",
            "在累计长度 50% 处核对 N50 和 L50。比较前确认各版本过滤标准一致。",
            "Inspect N50 and L50 at half the span and check consistent filtering across stages.",
        ),
        story(
            GENOME,
            "两个单倍型的组装长尾",
            "Assembly tails of two haplotypes",
            "用对数轴查看短片段，N90 与 L90 帮助检查后段连续性。",
            "Inspect short fragments on a log axis and compare N90 and L90.",
            log_y=True,
            nx=90,
        ),
    ),
    "pan_core_curve": (
        story(
            GENOME,
            "十二份材料的泛核心家族",
            "Pan and core families in twelve genomes",
            "查看抽取 1 至 12 个基因组时的期望值。末端对应总家族数和全体共有数。",
            "At twelve genomes, check the total family count and the number shared by every genome.",
        ),
        story(
            GENOME,
            "高频与稀有家族的累积差异",
            "Accumulation with many rare families",
            "24 个基因组的占有频谱中含较多稀有家族。对照两条曲线的间距。",
            "Inspect the widening gap for a 24-genome occupancy spectrum rich in rare families.",
            show_gap=False,
        ),
    ),
    "haplotype_tile": (
        story(
            BREEDING,
            "开花位点的单倍型 SNP 模式",
            "SNP patterns at a flowering locus",
            "逐列核对碱基和缺失。标记按位置排序，图中列距不表示 bp。",
            "Compare calls and missingness at each marker. Spacing represents order only.",
        ),
        story(
            BREEDING,
            "育种亲本的插缺等位状态",
            "Indel states in breeding parents",
            "比较 Ref、Alt 和 Del 三类状态。缺失信息用灰格表示，避免与真实缺失变异混淆。",
            "Distinguish deletion alleles from grey cells with missing calls.",
            width=8.5,
        ),
    ),
    "ld_triangle": (
        story(
            BREEDING,
            "候选区段的标记连锁结构",
            "Marker linkage in a candidate interval",
            "对照物理位置与成对 r²，观察连续高值区域。区块边界仍需独立判定。",
            "Compare physical spacing with pairwise LD. Formal blocks require separate calling.",
        ),
        story(
            BREEDING,
            "稀疏 LD 结果的逐对核对",
            "Inspecting incomplete LD results",
            "图中两组配对没有报告，灰格不按零值参与。逐格核对 r²。",
            "Two pairwise values are unreported. Read the printed r² values and retain grey holes.",
            numbers=True,
        ),
    ),
    "ancestry_q": (
        story(
            BREEDING,
            "四类来源种质的祖源比例",
            "Ancestry in four germplasm groups",
            "每根细柱对应一份材料，组内按最大祖源成分与其比例排序。",
            "Each narrow column is one accession. Inspect dominant components within each population.",
        ),
        story(
            ECO,
            "海岸到高地的群体组成",
            "Ancestry from coast to highland",
            "按采样顺序查看三种成分，先确认表中成分编号跨群体一致。",
            "Keep collection order and verify that component identities agree across populations.",
            sort_q=False,
        ),
    ),
    "regional_assoc": (
        story(
            BREEDING,
            "开花期主峰附近的 LD 与重组",
            "Flowering signal, LD and recombination",
            "菱形标记参考位点，点色为相对它的 r²。底部轨道使用相同物理坐标。",
            "The diamond marks the LD reference. Recombination uses the same genomic axis.",
        ),
        story(
            BREEDING,
            "粒长候选区域的关联强度",
            "Association around a grain-length marker",
            "检查参考位点两侧的信号和缺失 LD。灰点保留原始 P 值位置。",
            "Review both sides of the lead marker. Grey variants retain their observed P positions.",
            width=8.7,
        ),
    ),
    "matrix_bubble": (
        story(
            FAMILY,
            "八份材料的花期家族拷贝与表达",
            "Flowering-gene dosage and expression",
            "用面积读拷贝数，颜色读表达分数。加号为零拷贝，灰格为没有记录。",
            "Read dosage by area and expression score by colour. Plus means zero copies, grey means missing.",
        ),
        story(
            RNA,
            "五种器官的功能条目响应",
            "Functional responses across five organs",
            "对照命中数和有向分数，描边标记校正 P 通过阈值的组合。",
            "Compare hit counts to signed scores. Outlines flag adjusted P below the chosen threshold.",
        ),
    ),
    "annotated_matrix": (
        story(
            FAMILY,
            "三类转录因子的组织表达与均值",
            "TF families, organs and mean expression",
            "行侧标家族，上方标组织。色块按行标准化，右边小柱保留原始均值。",
            "Family and organ strips share row order with scaled cells. Bars show unscaled means.",
        ),
        story(
            RNA,
            "胁迫早期、晚期与持续响应簇",
            "Early, late and sustained response clusters",
            "按响应类别分块，保留四个时间点的重复与缺失格，查看未标准化数值。",
            "Group by response timing and retain missing cells across four time points.",
            group_blocks=True,
            row_z=False,
            width=8.8,
        ),
    ),
    "enrichment_map": (
        story(
            RNA,
            "低温和水分响应条目的成员重叠",
            "Cold and water response gene sets",
            "按完整成员生成 Jaccard 连边，检查没有任何邻居的条目是否仍然保留。",
            "Build Jaccard links from complete memberships and check that isolated terms remain visible.",
        ),
        story(
            INTEGRATION,
            "大豆种子油脂与发育条目网络",
            "Soybean seed development and lipid sets",
            "将重叠阈值调至 30%，对照仍共享较多成员的功能簇。",
            "At a 30% overlap threshold, inspect sets that still share many members.",
            jaccard_pct=30,
        ),
    ),
    "rank_enrichment": (
        story(
            RNA,
            "叶片光合基因集的排序富集",
            "Ranked profile of photosynthetic genes",
            "命中竖线与排序指标对齐，按指标绝对值加权。ES 未经归一化或显著性检验。",
            "Inspect hit positions and absolute metric weights. ES is neither normalized nor tested.",
        ),
        story(
            RNA,
            "水稻根系基因集的负向富集",
            "Negative enrichment of a rice root gene set",
            "等权计入每个命中，比较排序底端的集中程度与曲线负峰。",
            "Use equal hit weights and locate the negative peak near the enriched end.",
            weight="equal",
        ),
    ),
    "corr_links": (
        story(
            ECO,
            "微气候相关矩阵与生理性状连线",
            "Microclimate and physiological associations",
            "区分格内环境变量相关与外部性状的模型系数。线宽按绝对值，线型按给定校正 P。",
            "Separate pairwise correlations from external coefficients. Width encodes magnitude and line style encodes adjusted P.",
            width=9.1,
            height=6,
        ),
        story(
            ECO,
            "土壤指标与根系资源获取",
            "Soil measurements and root resource use",
            "按土壤变量查看根长、根重和磷吸收的外部关联。方法由上游分析决定。",
            "Trace root length, mass and phosphorus uptake to soil variables. Consult the source model for the method.",
            width=9,
        ),
    ),
    "categorical_chord": (
        story(
            RNA,
            "五个组织的上调和下调流向",
            "Up and down counts by tissue",
            "从左侧组织读向右侧方向分类，宽度按计数分配。跨组织重复基因会重复计入。",
            "Trace tissue counts to direction. A gene observed in multiple tissues can contribute several times.",
        ),
        story(
            INTEGRATION,
            "种子发育阶段与功能分配",
            "Seed stages and functional allocation",
            "颜色跟随功能类别，比较早中晚三个时期各类的权重。",
            "Colour by destination to compare functions across early, middle and late seed stages.",
            ribbon_color="target",
        ),
    ),
    "network_comparison": (
        story(
            INTEGRATION,
            "缺水前后的抗氧化网络",
            "Antioxidant networks under water deficit",
            "同一节点在两幅图中的位置保持不变，比较连线方向符号和强度。",
            "Nodes stay fixed across panels. Compare sign and weight on the shared edge scale.",
        ),
        story(
            FAMILY,
            "根叶种子三个组织的共表达邻域",
            "Co-expression in roots, leaves and seeds",
            "用同一批节点和同一线宽尺度比较三组无向边。未报告不表示关联为零。",
            "Compare three undirected graphs. A missing edge need not indicate zero association.",
            width=10.5,
        ),
    ),
    "nested_treemap": (
        story(
            FAMILY,
            "基因功能大类与家族组成",
            "Functional groups and family composition",
            "大色块表示功能类别，子块面积按成员数分配。每个成员只归入一个子类。",
            "Read family areas inside functional categories. Assign each member once.",
        ),
        story(
            INTEGRATION,
            "果实色素、糖和有机酸组成",
            "Fruit pigments, sugars and organic acids",
            "子块标注同单位的测量值。仅在单位一致且总量可加时解读占比。",
            "Read absolute values in common units. Only additive measurements support area shares.",
            percent=False,
        ),
    ),
    "effect_concordance": (
        story(
            RNA,
            "两种逆境下的同向与反向基因",
            "Agreement between two stress responses",
            "两个比较都以处理相对对照为方向，四角计数仅包括双轴均过阈值的基因。",
            "Use treatment versus control on both axes. Corner counts require both effects to pass.",
            xlabel="Drought log₂FC",
            ylabel="Salt log₂FC",
        ),
        story(
            RNA,
            "处理与恢复阶段的反向变化",
            "Opposite changes during treatment and recovery",
            "处理相对基线和恢复相对处理的方向不同。先确认比较基准，再解释反向象限。",
            "Check the changing reference before interpreting opposite quadrants.",
            xlabel="Stress vs baseline",
            ylabel="Recovery vs stress",
        ),
    ),
    "forest_interval": (
        story(
            TRAIT,
            "多地点产量差与区间",
            "Yield contrasts across environments",
            "差值参考为零，按灌溉条件对照区间宽度。未计算汇总效应。",
            "Compare interval widths by water regime against zero. There is no pooled effect.",
            xlabel="Yield difference (t/ha)",
        ),
        story(
            BREEDING,
            "发育阶段性状的比值区间",
            "Trait ratios by developmental stage",
            "比值使用对数轴并以 1 为参考。核对上下界均为正，输入为比值原尺度。",
            "Use positive ratios on their original scale. The log axis has a reference of one.",
            measure="log_ratio",
        ),
    ),
    "paired_change": (
        story(
            TRAIT,
            "同一植株处理前后的 SPAD 变化",
            "Within-plant changes in leaf greenness",
            "按植株 ID 连线，右侧读取第 5 天减第 0 天。箱线汇总完整配对。",
            "Follow each plant and inspect day 5 minus day 0. Boxes summarize complete pairs.",
            ylabel="SPAD",
        ),
        story(
            TRAIT,
            "复水后叶片伸展与缺测配对",
            "Leaf recovery with incomplete pairs",
            "有两株缺少恢复值，摘要会报告排除数，图中数据表保留对应 ID。",
            "Two plants lack a recovery value. Check exclusions in the summary and retained IDs in the table.",
            ylabel="Leaf angle (°)",
        ),
    ),
    "ridge_density": (
        story(
            TRAIT,
            "六个阶段的果实重量分布",
            "Fruit mass across six stages",
            "按相同密度尺度比较各时期的中位数与长尾，留意核平滑范围。",
            "Compare medians and tails on a common density scale. Smoothing can extend past observations.",
            xlabel="Fruit mass (g)",
        ),
        story(
            BREEDING,
            "育种群体的籽粒宽度分布",
            "Grain width across breeding groups",
            "按组将峰高归一，比较形状。等高时不能根据高度判断样本量。",
            "Normalize peak heights to compare shapes. Height does not encode sample size.",
            xlabel="Grain width (0.1 mm)",
            normalize_peak=True,
        ),
    ),
    "ecdf": (
        story(
            BREEDING,
            "品种类型的产量达标比例",
            "Yield distributions by cultivar type",
            "选定一个产量阈值，纵轴读取小于或等于该阈值的经验比例。",
            "Choose a yield threshold and read the observed fraction at or below it.",
            xlabel="Yield (t/ha)",
        ),
        story(
            ECO,
            "不同温度下的开花天数上尾",
            "Flowering time under three temperatures",
            "纵轴为开花天数严格大于给定值的比例。所有观测都已完成，未处理删失。",
            "Read the fraction flowering strictly later than a given day. All observations are uncensored.",
            view="tail",
            xlabel="Days to flowering",
        ),
    ),
    "ternary": (
        story(
            TRAIT,
            "根茎叶的干物质分配",
            "Root, stem and leaf allocation",
            "逐样本除以三器官总干重。点越靠近一个顶点，对应器官所占份额越高。",
            "Normalize each plant to total dry mass. A point near a vertex has more of that component.",
        ),
        story(
            BREEDING,
            "三个品系的种子油分与蛋白",
            "Oil, protein and residual seed fractions",
            "油分、蛋白和其余组分之和须为 100%，保留各品系的单粒观测。",
            "Check that oil, protein and the remaining fraction sum to 100% for each observation.",
            require_100=True,
        ),
    ),
    "joint_marginal": (
        story(
            TRAIT,
            "穗长与单穗粒数联合分布",
            "Panicle length and grain count",
            "散点与两侧直方图使用相同样本，比较不同材料的集中区间。",
            "Compare the joint observations with both marginal distributions for each germplasm group.",
            xlabel="Panicle length (cm)",
            ylabel="Grains per panicle",
        ),
        story(
            ECO,
            "叶温与气孔导度的联合观测",
            "Leaf temperature and conductance",
            "比较光照组之间的取值范围，查看少数边缘观测是否影响趋势。",
            "Compare sun and shade ranges and check for influential observations near the margins.",
            xlabel="Leaf temperature (°C)",
            ylabel="Conductance",
            bins=18,
        ),
    ),
    "reaction_norm": (
        story(
            BREEDING,
            "四品系的多地点产量反应",
            "Yield responses across five test sites",
            "原始点表示独立重复，折线连接地点均值。线条交叉提示进一步检验的方向。",
            "Inspect replicate points and site means. Crossing lines motivate a separate interaction test.",
            ylabel="Yield (t/ha)",
        ),
        story(
            TRAIT,
            "氮水平与叶片氮素响应",
            "Leaf nitrogen across supply levels",
            "一个组合未取样，应断线。单重复组合只绘点，不估计标准误。",
            "Check the break at an unsampled combination and the missing SE for a single replicate.",
            ylabel="Leaf N (mg/g)",
        ),
    ),
    "field_layout": (
        story(
            BREEDING,
            "田间区组、品系与产量位置",
            "Field blocks, lines and plot yields",
            "查看区组边界与空间梯度，区分空地、未测小区和已测小区。",
            "Use block borders to check spatial gradients. Separate vacant from unmeasured plots.",
        ),
        story(
            BREEDING,
            "带通道的田间小区评分",
            "Plot scores around a field alley",
            "第四列为通道，另有缺失观测。格内数值与外侧色标使用同一量纲。",
            "The fourth column is an alley. Check the other gaps against the recorded plot scores.",
            labels="value",
        ),
    ),
}

CASES = {
    f"{key}-{suffix}": dict(id=f"{key}-{suffix}", chart_id=key, synthetic=True, edition=CASE_EDITION, **spec)
    for key, pair in STORIES.items()
    for suffix, spec in zip(("a", "b"), pair, strict=True)
}
CASES.update(
    series_cases(
        {
            "RNA": RNA,
            "GENOME": GENOME,
            "FAMILY": FAMILY,
            "BREEDING": BREEDING,
            "ECO": ECO,
            "TRAIT": TRAIT,
            "INTEGRATION": INTEGRATION,
        },
        CASE_EDITION,
    )
)


def case_data(case_id):
    if not isinstance(case_id, str) or case_id not in CASES:
        raise ValueError("未找到该植物案例 / Unknown plant case.")
    case = CASES[case_id]
    chart_id = case["chart_id"]
    if case.get("study"):
        from .series_data import series_tables

        return series_tables(case["study"])[chart_id]
    variant = int(case_id.endswith("-b"))
    if chart_id in PLANT_IDS:
        data = plant_table(chart_id, variant)
    elif variant or chart_id in FRESH_BOTH:
        data = extra_table(chart_id, variant)
    else:
        return get_demo_tsv(chart_id)
    return data.to_csv(sep="\t", index=False, lineterminator="\n")


def case_options(case_id):
    case = CASES[case_id]
    # Keep the teaching data independent of style and use a single physical default for new figures.
    opts = {k: v for k, v in case["options"].items() if k not in ("width", "height")}
    return {"title": case["title_en"], "style_schema": 2, "layout_preset": "nature",
            "palette_mode": "okabe_ito", **opts}
