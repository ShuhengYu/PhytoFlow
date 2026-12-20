"""Methods and interpretation notes shown with the original simulated study sets."""

METHODS = {
    "rice": (
        "480 个模拟基因，每个器官每组 4 个独立样本。对 log₂ 表达值作 Welch t 检验，每个比较内用 BH 校正。命中要求校正 P < 0.05 且 |log₂FC| ≥ 1。8 个示意集合按基因去重，以全部 480 个基因为背景做超几何右尾检验并在 8 个集合内校正。",
        "480 synthetic genes and four independent samples per organ and group. Welch tests on log₂ expression use BH within each contrast. Calls require adjusted P < 0.05 and |log₂FC| ≥ 1. Eight artificial sets use unique members, the full universe, upper-tail hypergeometric tests and BH across sets.",
    ),
    "potato": (
        "480 个模拟基因，基线、冷藏和回温各 4 个样本。两个比较共享基线，在 log₂ 表达尺度作 Welch t 检验，分别做 BH 校正。命中要求校正 P < 0.05 且 |log₂FC| ≥ 1。富集使用冷藏命中、全部 480 个基因和 8 个示意集合，做超几何右尾检验与 BH 校正。",
        "Four samples in each of three groups, 480 synthetic genes. Contrasts share a baseline. Welch tests on log₂ expression use separate BH adjustments. Calls require adjusted P < 0.05 and |log₂FC| ≥ 1. Enrichment uses cold hits, all 480 genes, eight synthetic sets, upper-tail hypergeometric tests and BH.",
    ),
    "clock": (
        "32 个模拟基因，从 ZT0 到 ZT21 每 3 小时设 4 个独立样本。以预设相位生成波动表达。日内相关和聚类用于读图练习，单个周期不能确认内源节律。",
        "32 simulated genes and four independent samples every three hours from ZT0 through ZT21. Expression follows preset phases. One observed cycle cannot establish an endogenous rhythm.",
    ),
    "canola": (
        "8 份材料、480 个模拟同源群。前三份另有片段长度表。按非零材料数定义占有率，不按拷贝总数加权。每个群只归入一个功能类别。前五份材料的交集图不能代替全部八份的核心统计。",
        "Eight accessions and 480 groups, with contig lengths for the first three. Occupancy counts materials with nonzero calls. Each group has one function. A five-accession intersection is distinct from the eight-accession core.",
    ),
    "maize": (
        "108 份模拟自交系。局部 16 个标记由 8 个单倍型生成，按材料数加权计算等位状态的平方相关。全基因组 P 值和祖源比例为示意输入，不来自实际关联拟合。分散标记只用于 PCA。",
        "108 simulated inbred lines, eight haplotypes and 16 local markers. LD is squared allele correlation weighted by line count. Scan probabilities and ancestry fractions are illustrative inputs. Dispersed markers serve only for PCA.",
    ),
    "tomato": (
        "5 个阶段各取 18 个模拟果实。色素单位 mg/kg，硬度单位 N。三元图逐果实归一化，堆叠图先合计后归一化。只有同一果实两侧的读数构成配对。",
        "18 simulated fruits per stage across five stages, with pigments in mg/kg and firmness in N. Ternary fractions use individual fruits. Stacks normalize pooled amounts. Only opposite sides of one fruit form a pair.",
    ),
    "wheat": (
        "4 个试点，每点 8 个区组，6 个品系。首个试点留一个缺测产量，原位置和千粒重保留。差值使用同地点、同区组的完整配对。区间未做多重校正，反应曲线不含基因型与环境互作检验。",
        "Four sites, eight blocks per site and six lines. One missing yield retains its plot and grain mass. Contrasts use complete pairs matched by block within site. Intervals are unadjusted and the curves include no interaction test.",
    ),
    "soy": (
        "3 个区室各 14 个样本，每个样本有 24 个模拟类群。群落排序使用 Bray–Curtis 距离。丰富度为有读数的类群数，Shannon 指数使用自然对数。外部连线展示 Pearson 相关。",
        "Three compartments, 14 samples each and 24 simulated taxa. Ordination uses Bray–Curtis distances. Richness counts positive taxa, Shannon diversity uses natural logarithms and external links use Pearson correlations.",
    ),
    "sorghum": (
        "4 个品系每种 16 株，复水后 0、2、8 和 24 小时追踪同一批植株。温度变化和降温幅度的符号相反。单株为配对单位，截面相关只用终点值。",
        "16 plants in each of four genotypes, tracked at 0, 2, 8 and 24 hours. Temperature change and cooling have opposite signs. Match by plant and use only final readings for cross-sectional correlations.",
    ),
    "cabbage": (
        "18 个模拟家族成员，3 个亚族，4 个器官各 3 个重复。树与序列位置是示意记录。序列标识图的每列总数等于 M1 匹配数。基因结构、上游位置和蛋白变异采用不同坐标单位。",
        "18 simulated members, three clades, four organs and three replicates each. Topology and coordinates are illustrative. Logo column counts match M1 occurrences. Gene, upstream and protein views use different coordinate systems.",
    ),
    "cotton": (
        "两个阶段各 12 个样本，12 个模拟基因分为 4 个模块，模块分数为三基因均值。相关采用 Pearson，模块与性状、模块与代谢物分别做 BH 校正。阶段网络取 |r| ≥ 0.66，基因与代谢物连边取 |r| ≥ 0.58。",
        "12 samples per stage and four three-gene modules. Scores are means. Pearson tests use separate BH families for traits and metabolites. Stage networks keep |r| ≥ 0.66 and gene–metabolite edges use |r| ≥ 0.58.",
    ),
    "pine": (
        "4 个种源、4 个共同园，每园 4 个区组，各区组每种源 1 株。增量区间以园均值为重复。地图坐标、环境和表型均为模拟值，来源位置不能代替试验地位置。",
        "Four origins, four gardens and four blocks per garden. Each block contains one seedling per origin. Increment intervals use garden means. All positions and traits are simulated. Provenance and trial locations are distinct.",
    ),
    "pepper": (
        "12 个模拟家族成员。局部标签与蛋白变异按相同携带模式生成，6 个单倍型共 81 份材料。标签与残基位置分别给出，未做密码子翻译、单倍型推断或因果检验。",
        "12 simulated family members. Nine marker tags share carrier patterns with illustrative protein variants across six haplotypes and 81 lines. Positions are supplied separately. No codon translation, phasing or causality test is performed.",
    ),
    "bean": (
        "6 个物种、315 个模拟同源群。前两个参考的片段长度、四条示意染色体和锚点用于坐标练习。窗口以 500 kb 划分，末窗按实际长度截短，显示原始基因数。累积与交集使用相同的六物种成员表。",
        "Six species and 315 simulated groups. Two references have contigs, four illustrative chromosomes and anchors. Windows show raw counts in 500 kb bins with a shortened final bin. Accumulation and intersections use the same six sets.",
    ),
    "tea": (
        "144 份模拟材料，每份赋一个示意单倍型，14 个局部标记按材料数计算等位状态平方相关。关联概率与祖源比例为教学输入。儿茶素含量按 mg/g 计，三元图只比较三种成分。",
        "144 simulated samples with one illustrative haplotype per sample. Squared allele correlations cover 14 linked markers. Association probabilities and ancestry are teaching inputs. Catechins use mg/g. Only three compounds enter the ternary plot.",
    ),
}
