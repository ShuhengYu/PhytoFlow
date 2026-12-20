"""Plant research views. Use exact headers for coordinates and optional measurements."""

from .schema import ChartSpec, ColumnRole, OptionSpec, _svg_wrap


def role(key, zh, en, *aliases, required=True, kind="any"):
    return ColumnRole(key, zh, en, kind, required, (key, *aliases))


def mode(key, zh, en, *choices):
    return OptionSpec(key, zh, en, "select", choices[0][0], choices)


def number(key, zh, en, value, low, high, *, step=1):
    return OptionSpec(key, zh, en, "number", value, min_val=low, max_val=high, step=step)


def check(key, zh, en, on=True):
    return OptionSpec(key, zh, en, "checkbox", on)


def text(key, zh, en):
    return OptionSpec(key, zh, en, "text", "")


def chart(key, area, names, description, guide, roles, options, tags, icon, jobs=()):
    return ChartSpec(
        key, True, *area, *names, *description, roles, options, jobs, tags, _svg_wrap(icon), *guide
    )


GENOME = ("比较基因组", "Comparative genomics")
NETWORK = ("网络与集合", "Networks & sets")
EXPRESSION = ("表达与性状", "Expression & traits")
COLORS = ("#197D74", "#ED9266", "#5176BE", "#AB74A4", "#EDBA61")


def thumb_links():
    svg = ""
    for row in range(2):
        for i, (x, w) in enumerate(((18, 39), (63, 46), (115, 25))):
            y = 17 + row * 27
            end = ((34, 102, 78), (88, 52, 125))[row][i]
            for j in range(5):
                a, b = x + 6 + (w - 12) * j / 4, end + j * 3
                svg += f'<path d="M{a} {y}c0 13 {b - a} 14 {b - a} 27" fill="none" stroke="{COLORS[i]}" stroke-width="3" opacity=".53"/>'
    for y in (13, 40, 67):
        for i, (x, w) in enumerate(((18, 39), (63, 46), (115, 25))):
            svg += f'<rect x="{x}" y="{y}" width="{w}" height="8" rx="3" fill="{COLORS[i]}"/>'
    return svg


def thumb_ring(heat=False):
    svg = ""
    for i, r in enumerate((36, 30, 24, 18) if heat else (37, 30, 24)):
        for j, c in enumerate(COLORS):
            svg += (
                f'<circle cx="80" cy="48" r="{r}" fill="none" stroke="{c}" '
                f'stroke-dasharray="{1.16 * r:.2f} 250" transform="rotate({j * 72 + i * 7} 80 48)" '
                f'stroke-width="5" opacity="{1 - i * 0.13}"/>'
            )
    if not heat:
        for j, c in enumerate(COLORS):
            svg += f'<path d="M59 48 Q85 47 89 29" transform="rotate({j * 72} 80 48)" stroke="{c}" stroke-width="3" opacity=".7" fill="none"/>'
    return svg


def thumb_net(sets):
    svg = ""
    for i, (x, y) in enumerate(((53, 59), (80, 30), (107, 59))):
        c = COLORS[i]
        svg += f'<path d="M{x} {y}L80 49" stroke="{c}" stroke-width="2"/>'
        for j in range(12 if sets else 5):
            rot = j * (30 if sets else 72)
            svg += f'<g transform="translate({x} {y}) rotate({rot})"><path d="M0 0V-18" stroke="{c}" opacity=".5"/><circle cy="-18" r="{2.3 if sets else 3.6}" fill="{c}"/></g>'
        svg += f'<circle cx="{x}" cy="{y}" r="5.8" fill="{c}"/>'
    return svg + '<circle cx="80" cy="49" r="4" fill="#243758"/>'


PAIR_ROLES = tuple(
    role(key + "_" + suffix, zh + " " + name, en + " " + name, required=req)
    for suffix, name in (("a", "A"), ("b", "B"))
    for key, zh, en, req in (
        ("genome", "基因组", "Genome", True),
        ("chr", "染色体", "Chromosome", True),
        ("length", "染色体长度（物理坐标必填）", "Length (required for bp)", False),
        ("start", "起点 (bp)", "Start (bp)", True),
        ("end", "终点 (bp)", "End (bp)", False),
        ("gene", "基因", "Gene", False),
        ("strand", "链", "Strand", False),
    )
)

STUDIO_SPECS = (
    chart(
        "synteny_atlas",
        GENOME,
        ("多物种共线性图", "Synteny atlas"),
        (
            "同一批锚点切换染色体连带、点图和局部基因方向图。",
            "Trace the same anchors across ribbons, dot plots and local gene views.",
        ),
        (
            "每行一个锚点对，两侧分别填基因组、染色体和 1 起始闭区间。物理坐标需染色体全长，缺少全长可用锚点序位。每个区块只连接一对染色体。局部视图可翻页查看已配对基因。也可用下方专用入口合并原始结果。图形不推断复制事件。",
            "One known pair per row with genomes, chromosomes and 1-based inclusive positions. For bp supply chromosome lengths. Otherwise use anchor rank. One chromosome pair per block. Page through matched genes in local view. Paired-file import is also available. No duplication inference.",
        ),
        (role("block", "区块 ID", "Block ID", "block_id"), *PAIR_ROLES),
        (
            mode(
                "view",
                "视图",
                "View",
                ("ribbons", "核型连带 / Karyotype"),
                ("dots", "锚点矩阵 / Dots"),
                ("local", "局部基因 / Local"),
            ),
            text("focus", "突出区块 ID · 局部视图选区", "Highlight / zoom to block ID"),
            number("min_pairs", "区块至少含锚点数", "Minimum anchors per block", 1, 1, 100000),
            number("window", "局部窗口大小（基因对）", "Pairs per local window", 18, 2, 60),
            number("offset", "局部视图跳过的基因对数", "Skip pairs in local block", 0, 0, 99999),
            mode(
                "scale",
                "坐标方式",
                "Coordinates",
                ("bp", "物理坐标 / bp"),
                ("rank", "锚定基因次序 / Anchor rank"),
            ),
            text("order", "基因组顺序（逗号分隔）", "Genome order (comma-separated)"),
        ),
        ("WGDI", "MCScanX", "JCVI", "核型", "karyotype", "synteny", "共线性", "dotplot", "collinearity"),
        thumb_links(),
    ),
    chart(
        "genome_circos",
        GENOME,
        ("基因组多轨道圈图", "Genome Circos"),
        (
            "在真实染色体尺度上组合区间、数值轨道与跨区连线。",
            "Stack genomic intervals, measurements and links on a physical scale.",
        ),
        (
            "每行一个区间，起止为 1 起始闭区间。每条染色体至少提供一次全长，或从家族任务导入。可映射热图、柱形、散点和跨区连接。选用散点时，角度取区间中点，半径表示原始值。留空的轨道不着色。同轨区间应避免重叠。只画表中出现的染色体。",
            "One 1-based inclusive interval per row. Supply a length at least once per chromosome or import a family job. Combine heat, bars, points and links. Points use interval midpoints and the supplied values. Blanks are unpainted. Avoid overlapping bins. Only chromosomes in the table are drawn.",
        ),
        (
            role("chrom", "染色体", "Chromosome", "chr", "chromosome"),
            role("start", "起点 (bp)", "Start (bp)", "pos"),
            role("end", "终点 (bp)", "End (bp)", required=False),
            role("length", "全长 (bp)", "Length (bp)", "chrom_len", "chr_len", required=False),
            role("label", "标注", "Label", "family_name", "gene_id", required=False),
            role("heat", "热图数值", "Heat", "expression", "log2fc", "domain_count", required=False),
            role("bar", "柱形数值", "Bars", "density", "length_aa", required=False),
            role("point", "散点数值", "Point values", "trait_score", required=False),
            role("to_chr", "关联染色体", "Partner chromosome", "target_chr", required=False),
            role("to_pos", "关联位置 (bp)", "Partner position", "target_pos", required=False),
        ),
        (
            mode(
                "tracks",
                "轨道顺序（外 → 内）",
                "Tracks (outside in)",
                ("heat_bar", "热图 · 柱形 / Heat · Bars"),
                ("bar_heat", "柱形 · 热图 / Bars · Heat"),
                ("heat_bar_point", "热图 · 柱形 · 散点 / Heat · Bars · Points"),
                ("point", "仅散点 / Points"),
                ("heat", "仅热图 / Heat"),
                ("bar", "仅柱形 / Bars"),
                ("none", "仅区间 / Loci"),
            ),
            check("links", "显示关联弦线", "Show links"),
            text("focus", "突出染色体", "Highlight chromosome"),
            text(
                "genes",
                "突出家族或基因（与标注列精确匹配，逗号或换行分隔）",
                "Highlight exact labels (comma or newline)",
            ),
            number("labels", "最多标注数", "Label limit", 8, 0, 24),
        ),
        ("circos", "环形", "弦图", "染色体", "chromosome", "基因家族"),
        thumb_ring(),
        ("family_members.tsv", "physicochemical_table.tsv"),
    ),
    chart(
        "network_venn",
        NETWORK,
        ("网络韦恩图", "Network Venn"),
        (
            "查找每个成员属于哪些集合，核对共有与特有元素。",
            "Inspect shared and exclusive members of overlapping sets.",
        ),
        (
            "长表选择组名和元素 ID。宽表切换到“每列一组”，选择 2–8 列，空单元格忽略。重复成员只计一次。输入完整元素名可在图中突出它，或在下方查询全部交集。连线仅代表归属。",
            "Use a group and member ID in long format, or choose 2–8 group columns for wide format. Ignore blanks and deduplicate within sets. Highlight an exact ID or inspect intersections below. Edges indicate membership only.",
        ),
        (
            role("group", "组名（长表）", "Group (long)", "source", "set", required=False),
            role(
                "member",
                "元素 ID（长表）",
                "Member (long)",
                "gene",
                "gene_id",
                "target",
                "element",
                required=False,
            ),
            role("sets", "各组所在列（宽表）", "Set columns (wide)", required=False, kind="multi_any"),
        ),
        (
            mode(
                "format",
                "数据格式",
                "Table",
                ("auto", "自动 / Auto"),
                ("wide", "每列一组 / Wide"),
                ("long", "每行一对 / Long"),
            ),
            mode(
                "view",
                "视图",
                "View",
                ("petals", "花瓣网络 / Petals"),
                ("matrix", "交集矩阵 / Intersections"),
            ),
            text("focus", "突出元素 ID", "Highlight member ID"),
            check("counts", "显示各组大小", "Show set sizes"),
        ),
        ("Venn", "UpSet", "交集", "共有", "花瓣", "network"),
        thumb_net(True),
    ),
    chart(
        "interaction_network",
        NETWORK,
        ("互作与调控网络", "Interaction network"),
        (
            "以力导向、环形或分层布局探索有向与无向关系。",
            "Explore directed or undirected edges in three layouts.",
        ),
        (
            "每行一条已知边。可按权重绝对值筛选，负值为虚线。方向来自输入顺序，颜色代表已提供的边类型，不能从相关性推断因果。拒绝自环和同方向重复边。",
            "One observed edge per row. Filter by absolute weight. Negative edges are dashed. Directions follow the table, colors encode the supplied relationship. Correlation does not imply causation. No self-loops or repeated edges.",
        ),
        (
            role("source", "来源", "Source", "from", "tf", "gene_1"),
            role("target", "目标", "Target", "to", "gene_2"),
            role("weight", "权重", "Weight", "score", "correlation", required=False),
            role("relation", "边类型", "Edge type", "type", "class", required=False),
        ),
        (
            mode(
                "view",
                "布局",
                "Layout",
                ("force", "力导向 / Force"),
                ("ring", "环形 / Circle"),
                ("layers", "分层 / Layers"),
            ),
            check("directed", "来源 → 目标", "Directed edges"),
            text("focus", "突出节点及邻居", "Highlight node & neighbors"),
            OptionSpec(
                "cutoff", "最小绝对权重", "Minimum |weight|", "number", 0, min_val=0, max_val=1e9, step=0.05
            ),
            number("labels", "优先标注高度数节点", "Top labels by degree", 14, 0, 40),
        ),
        ("TF", "PPI", "Gephi", "力导向", "网络", "有向", "共表达"),
        thumb_net(False),
    ),
    chart(
        "radial_heatmap",
        EXPRESSION,
        ("分组环形热图", "Grouped radial heatmap"),
        (
            "以整圆或半圆对比基因表达，按功能分组并保留行标签。",
            "Show grouped profiles in a full or half circle with row labels.",
        ),
        (
            "首列为唯一行名，分组可选。选择 2–32 个数值列，按从内到外排列。行标准化采用总体标准差，常数行置零。缺失值请先处理。大表请先选取目标行。",
            "Use unique row IDs, optional groups, and 2–32 numeric columns from inside out. Row z scores use population SD and set constant rows to zero. Resolve missing values and subset large matrices first.",
        ),
        (
            role("gene", "行名", "Row ID", "gene_id", "name", "id"),
            role("group", "分组", "Group", "family", "cluster", required=False),
            role("values", "数值列", "Measurements", kind="multi_numeric"),
        ),
        (
            mode("view", "形状", "Shape", ("half", "半圆 / Semicircle"), ("full", "整圆 / Full circle")),
            mode(
                "transform",
                "数值变换",
                "Transform",
                ("z", "行标准化 / Row z"),
                ("raw", "原值 / Raw"),
                ("log", "log₂(x+1)"),
            ),
            check("labels", "显示行名", "Label rows"),
            text("genes", "提取行 ID（逗号或换行，最多 180 行）", "Row IDs (comma or newline, up to 180)"),
        ),
        ("极坐标", "表达", "环形", "聚类", "半圆", "heatmap"),
        thumb_ring(True),
        ("counts_matrix.tsv", "tpm_matrix.tsv", "cpm_matrix.tsv"),
    ),
    chart(
        "sample_map",
        ("地理分布", "Geography"),
        ("样品地理分布", "Sample geography"),
        (
            "用离线陆地底图按采样位置展示分组与样本量。",
            "Map sample counts and composition on an offline land basemap.",
        ),
        (
            "每行一个样品，使用 WGS84 十进制度数。精确同坐标合并为面积按数量缩放的饼图。底图仅作概览，无行政边界。复现包包含坐标，分享前请核实权限。",
            "One sample per row in decimal WGS84 degrees. Exact co-locations share a pie scaled by count. The outline is for context, without political borders. Exported tables include coordinates. Check before sharing.",
        ),
        (
            role("lon", "经度", "Longitude", "longitude", "lng", "经度"),
            role("lat", "纬度", "Latitude", "latitude", "纬度"),
            role("group", "分组", "Group", "population", "type", "分组", required=False),
            role("sample", "样品 ID", "Sample ID", "sample_id", "id", required=False),
        ),
        (
            mode("view", "范围", "Extent", ("fit", "样品区域 / Fit"), ("world", "世界 / World")),
            text("focus", "仅查看分组（可在预览区选择）", "Show group only (also available in preview)"),
            check("labels", "区域图显示同址样品数", "Label co-locations in Fit"),
            number("size", "点半径 (pt)", "Base radius (pt)", 5, 2, 12),
        ),
        ("地图", "地理", "采样", "GWAS", "map", "location"),
        '<g fill="#D6E7E2"><path d="M15 23l27 -7 16 12 -20 16 17 8 11 8 -18 22 -5 -19 -10 -16 -12 -5Z M72 30l23 -12 49 6 -17 20 -13 10 -10 -13 -9 19 -10 12 -15 -27 13 -10Z M119 64l15 -6 8 17 -20 1Z"/></g>'
        + "".join(
            f'<circle cx="{x}" cy="{y}" r="4" fill="{COLORS[i]}"/>'
            for i, (x, y) in enumerate(((28, 33), (49, 55), (92, 25), (112, 38), (125, 33)))
        ),
    ),
    chart(
        "module_trait",
        EXPRESSION,
        ("模块与性状关联热图", "Module–trait associations"),
        (
            "在同一矩阵核对相关系数和已提供的校正显著性。",
            "Inspect signed correlations with supplied adjusted probabilities.",
        ),
        (
            "导入已计算的 WGCNA 等结果。每对模块和性状一行，提供相关系数，可附明确的 padj / FDR。未提供的组合留灰，不从系数推算显著性，不在此运行建网。",
            "One precomputed module–trait pair per row with a signed correlation and optional adjusted P. Missing pairs are gray. No inference, network fitting or P-value calculation.",
        ),
        (
            role("module", "模块", "Module", "eigengene"),
            role("trait", "性状", "Trait", "phenotype"),
            role("r", "相关系数 r", "Correlation", "cor", "correlation"),
            role("padj", "校正 P 值", "Adjusted P", "fdr", "qvalue", required=False),
        ),
        (
            mode("view", "形状", "Style", ("cells", "色块 / Tiles"), ("bubbles", "气泡 / Bubbles")),
            OptionSpec(
                "alpha",
                "校正显著性阈值",
                "Adjusted P cutoff",
                "number",
                0.05,
                min_val=0,
                max_val=1,
                step=0.01,
            ),
            check("labels", "显示相关系数", "Show r"),
        ),
        ("WGCNA", "特征向量", "模块", "表型", "性状", "相关性", "trait"),
        "".join(
            f'<rect x="{31 + j * 20}" y="{13 + i * 18}" width="18" height="16" rx="2" fill="{("#C44A4F" if (i + j) % 3 else "#265C91")}" opacity="{0.2 + 0.15 * ((i * 4 + j * 3) % 6)}"/>'
            for i in range(4)
            for j in range(5)
        ),
    ),
)
STUDIO_IDS = frozenset(spec.id for spec in STUDIO_SPECS)
