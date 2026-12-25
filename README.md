# PhytoFlow · Plant genomics workbench

## PhytoFlow v1.0.0 · 开始使用 / Workflows

**本地桌面版**　完整解压 Windows x64 或 Linux x64 压缩包，先核对随包 SHA-256。Windows 需要 WebView2，Linux 原生窗口需要 GTK 3 和 WebKitGTK。单独设置 `PHYTOFLOW_DATA_DIR` 可隔离项目。首次使用请阅读[离线指南](docs/OFFLINE_GUIDE.md)。

**Desktop**  Verify the checksums and unpack the complete application folder. See the [offline guide](docs/OFFLINE_GUIDE.md) for data isolation and external tools. A local build does not establish availability on the public release page.

| 从这里开始 · Start here | 能做什么 · Scope |
|---|---|
| [组装与注释建表 · Pan-genome preparation](docs/PAN_PREP.md) | 按同种材料选代表蛋白，核对排除记录，分别交接计数与 PAV。 / Select representatives, audit exclusions and transfer counts or presence separately. |
| [双组装变异比较 · Pairwise assembly comparison](docs/SYRI_PAIR.md) | 核对染色体方向，按原坐标复查 SyRI 候选，显式选择是否纳入未评估事件。 / Check chromosome orientation, inspect SyRI calls in original coordinates and decide how to handle unassessed events. |
| [多面板矢量拼图 · Panel composer](docs/PANEL_COMPOSER.md) | 组合 2–16 张可核验来源的图，按实际尺寸检查文字和裁切，保存可重开的 ZIP。 / Arrange 2–16 sources, inspect text and clipping at print size and save a reusable ZIP. |
| [组装与注释评估 · Assembly and annotation](docs/ASSEMBLY_PIPELINE.md) | 从已有组装或小型 HiFi 数据开始，检查质量、迁移注释并回导评估。重型下游步骤只生成离线任务包。 / Run assembly QC, optional HiFi assembly and annotation transfer. The separate Bash and Slurm templates require external execution. |
| [位点与读深 · Locus projects and depth](docs/LOCUS_PROJECTS.md) | 用向导整理四种项目，比较两种缺失核查证据，从索引 BAM 和 BED 计算读深。 / Prepare four project types, compare translated and splice-aware hits, and derive depth from indexed BAM and BED files. |
| [GSEA 与实验设计 · GSEA and design](docs/RNA_ANALYSIS.md) | 用固定种子计算排序富集，选择探索性 OLS、DESeq2 或 limma-voom 校正批次，探索时间轨迹。 / Run ranked enrichment, adjust for batch with exploratory OLS or optional local R packages (DESeq2 or limma-voom), and cluster time profiles. |

首次使用外部计算请先检查软件、可用资源和数据传输权限。操作记录和导出文件可包含样本标识、序列和文件路径，分享前请核对。

Check dependencies, resources and transfer permissions before starting external jobs. Review exports for sample identifiers, sequence data and paths before sharing.

[**泛基因组与泛基因家族使用指南 · Pangenome and pan-family guide**](docs/PANGENOME.md)

[**单倍型、启动子和结构变异 · Haplotypes, promoters and structural variants**](docs/VARIANTS.md)

在「泛基因家族」进入单倍型与启动子分析，或从「泛基因组」进入结构变异分析。使用锚定位点的序列或已有变异文件。先检查覆盖范围与缺测，再查看候选变化与表型关联。

Open Pan-families for anchored alleles and promoters, or Pan-genomes for existing structural variants. Check coverage and missing observations before interpreting candidate differences and trait associations.

在「泛基因组」打开进阶分析，比较两种 Heaps 拟合、材料结构、分层特征和 GO / KEGG 富集。在「基因家族分析」切换种内多材料模式、核查缺失或查看微共线性。在「泛基因家族」分别检查亚基因组表达与剂量份额。没有足够证据的位点保留未知。

Use advanced pan-genome analyses for accumulation, distances, ordination, trees, intersections and comparisons across strata. Compare accessions within a species, review missing loci with BLAST+ or examine local gene order. Inspect subgenome expression and independently measured dosage in the locus workbench.

**PhytoFlow v1.0.0**　首页按基因组与比较进化、基因家族与泛基因家族、转录组组织工具。首次打开「比较进化」可离线操作[八物种真实示例](docs/EVOLUTION_ATLAS.md)。点树枝核对推断的家族增减，点颜色条查看标记，再切换到点图。带问号的视图可查看所缺输入。标记序位只反映样本内的相对顺序，不能代替物理坐标。

[多物种与位点工作台](docs/COMPARATIVE.md) · [组装与注释评估](docs/GENOME_ASSESSMENT_zh.md) · [数据来源与限制](docs/PLANT_STUDIES.md) · [绘图工坊的 60 种图型与 270 个植物模板](docs/BIOCHART_PLANT_CASES_zh.md) · [WGCNA 统计说明](docs/RESEARCH_v0.7.0a3_zh.md)

通过「运行工具」选择任务和执行环境，核对外部软件后再提交。泛基因组可读取进化项目的全量拷贝表与外类群。反向传表时，需确认各列分别代表不同物种，目标行没有缺测且记录的是拷贝数。家族成员联查使用所选物种的精确基因 ID。请先核对注释版本。绘图工坊默认打开图型和用途，模拟模板需手动选择。

**PhytoFlow v1.0.0** opens an editable [Brassicaceae worked project](docs/EVOLUTION_ATLAS.md) offline. Select a branch to inspect family changes, then compare gene counts and ordered markers. The three workbenches share the plot studio, reports and execution settings. Use the [comparative guide](docs/COMPARATIVE.md) for external tools and input formats.

The v1.0.0 application uses the stable data directory by default. For testing, set `PHYTOFLOW_DATA_DIR` to a new writable folder. Keep the application folder intact. Small credited drawing inputs ship with the desktop build. Larger study packs have separate terms. No example files are fetched at startup.

## 历史版本 v0.8.0 · Archived release

[下载历史版 v0.8.0](https://github.com/ShuhengYu/PhytoFlow/releases/tag/v0.8.0) · [四端校验值](https://github.com/ShuhengYu/PhytoFlow/releases/download/v0.8.0/SHA256SUMS.txt) · [更新日志](CHANGELOG.md)

从 [Releases](https://github.com/ShuhengYu/PhytoFlow/releases/tag/v0.8.0) 选择 **Windows x64、Linux x64、Apple 芯片 Mac arm64 或 Intel Mac x86_64**。核对同页 SHA256SUMS.txt 后完整解压。Windows 需 WebView2，Linux 以 Ubuntu 24.04、GTK 3 及 WebKitGTK 4.1 为验证基线。原生窗口不可用时可用 `--web`。真实分析需要各自的外部工具。

### First launch on macOS · Mac 首次打开

在「关于本机」确认芯片，使用访达解压，将 PhytoFlow.app 放到「应用程序」。当前包未使用 Apple Developer ID 签名，也未公证。若首次启动被限制，请先核实下载来源及摘要，并遵守所在机构的设备管理规定。若提示损坏、恶意软件或校验失败，请停止使用。Mac builds have no Developer ID signature or Apple notarization. Check provenance and the checksum before opening.

## Version scope

The [release record](docs/releases/v0.7.0a4.md) identifies the build commit, supported systems and validation limits.

**基因组进化**　带本地案例包时可打开五物种十字花目项目，检查物种树、共线性区块与 Ks 分布。用相同材料重绘图表并核对来源。关于原有工具和参数，参见[基因组进化与 WGDI 使用指南](docs/EVOLUTION_v0.7.0a1_zh.md)。旧版指南中的示例与本预览使用的数据不同。

The source preview adds an offline workspace for comparative plant genomics. Connect WGDI blocks, Ks, rooted species trees, MCMCTree intervals, CAFE5 changes and chromosome segments. Inspect multiple outgroups, compare topologies and single-gene trees, and follow OrthoFinder members to individual anchor neighborhoods. Attach a proposed chromosome order or a WGDI paint to an internal node and inspect individual target intervals. Additional inputs enable chain diagnostics, dating sensitivity, family refits, member locations and within-family anchor pairs. External analyses use separately installed tools on Linux, macOS, WSL or a configured SSH server.

新项目可只导入一个图层。已有结果从「导入数据」开始，准备分析从「运行工具」开始。多物种任务包可用 OrthoFinder 根层级家族表和共线性筛选候选建树位点。可以抽样或分批补算 Ks，逐条剔除染色体检查峰位，按共同参考锚点回查自比关系，对照两套定年，导出带图的单文件离线核查报告。请独立核验直系同源关系、时间校准与加倍假说。

**核对 Ks 的估计方法**　同时提供共线性区块和含 NG86、YN00 的基因对表，即可从「Ks 峰」导出一份交互网页。固定共同锚点，点开跨过所选窗口边界的区块，逐对查看缺失、极值与重复权重。完整自比对还可比较带宽、序列剔除和显示范围。

**按科开展比较**　分开指定定根物种、项目外群和投影参考。一个计划可排 48 个物种，最多 1,176 组含自比的比较。计算结果按桌面容量分卷，也可以按原编号单独汇集。导入根层家族成员表后，能从候选分支追到各物种的同家族自比锚点、单对 Ks、原始区块和具体基因。

**拷贝树**　从 HOG 的逐物种拷贝数和候选 Ks 窗口筛选家族。按 OG 对照两套多拷贝基因树，保留分支外成员，用原始基因 ID 回查物种间直接锚点。可导出任务包，在已有 OrthoFinder 结果目录批量收集树或用 MAFFT 和 IQ-TREE 2 重建蛋白树。核对日志后，可按方法名启用 SH-aLRT 与 UFBoot 敏感性检查。

**长区块偏差**　在 Ks 峰图中拖选区间，比较按锚点数优先和按固定哈希顺序取同样数量的区块。点曲线改变数量，检查两种取法的重叠、缺值与界线上的并列，再回到点图看具体区块。

**家族锚点矩阵**　读入 N0 成员表和带基因 ID 的共线区块，从「家族拷贝」逐对检查种内与种间锚点。外群始终在表中。两物种各有三份拷贝时，六种一一配法可能同时满足共线条件。改变区块过滤条件，核对有几种配法仍可行、哪些基因对在所有配法中都出现。

**祖先核型**　给内部节点登记文献模型，逐个检查现生物种和外群。符号顺序按相邻区块检查，WGDI 分段表按组核对覆盖。点矩阵中的数字可回查区间与投影证据。

**第一次使用**　打开「分析向导」，选择共线与邻域、外群与核型、加倍假说、物种树与定根、时间与校准或扩张与收缩。点绿色图名直接进入，灰色行列出所需输入。在综合树点「逐枝展开」，可把每条内部枝的家族变化、节点年代和候选事件直接放在分叉旁。

多物种任务分卷时，可在「分卷索引」按物种和内外群关系打开目标点图。读取大项目时可以查看当前步骤并取消。对 OrthoFinder 结果，使用「家族拷贝 → 内群各一份，外群有例外」定位受外群选择影响的家族。

## Run locally
Use Python 3.10 or later in an isolated environment.

    python -m pip install -r requirements.txt
    python scripts/build_plant_cases.py --previews-only --out build/gallery --thumbnails frontend/plant_cases --dpi 120
    python -m phytoflow.main

For browser mode on loopback, append --web. On Linux install the gi and cairo
bindings with GTK 3 and WebKitGTK 4.1 or 4.0. The workbench reads local results
without WGDI, IQ-TREE 2, MCMCTree, MAFFT or CAFE5. The separate job kits and
explicit run commands use installed executables. See docs/ for formats and limits.

## Desktop verification
After building the previews above, install development dependencies and check the source and frozen app.
Test setup reads a historical synthetic WGCNA archive from the local Git history.
For a shallow clone, append --download to the fixture command to retrieve the pinned file from the public source tree.
Setup verifies its SHA-256 and stores it under build/test-inputs. The desktop application excludes this fixture.

    python tests/prepare_fit_fixture.py
    python -m pytest -q
    python -m PyInstaller --clean --noconfirm phytoflow.spec
    python scripts/package_desktop.py x86_64
    python scripts/smoke_desktop.py build/release-check --ui --research

Use arm64 for an Apple Silicon build. UI checks require Node, Playwright and
Chromium. With the optional pack, add --studies to run the public data and genome-assessment checks. The included CI recipes describe supported checks.
