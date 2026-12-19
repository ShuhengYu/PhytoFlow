# PhytoFlow · Plant genomics workbench

[**下载 v0.8.0 正式版 / Download**](https://github.com/ShuhengYu/PhytoFlow/releases/tag/v0.8.0) · [四端校验值](https://github.com/ShuhengYu/PhytoFlow/releases/download/v0.8.0/SHA256SUMS.txt) · [更新日志](CHANGELOG.md)

**v0.8.0 桌面工作台**　在 v0.7.0a4 五大模块（基因组/泛基因组、比较进化、基因家族、转录组/WGCNA、BioChart 31 种图表与研究报告）基础上，新增 **BioChart 5 套出版期刊主题与图例/倾角/自定义 HEX 实时精调**、**基因家族纯矢量 SVG/PDF 报告导出**、**WGCNA 当前可见子网与 Top-N TOM 边双入口送入绘图工坊 + FitExplorer 一键绘制模块共表达网络（锁定无向语义）**，以及组装 Nx 阶梯线与 Evolution Atlas CAFE5 显式标注。支持本机、WSL 或受控 SSH 运行，全部图表可导出带输入数据、配方与重放脚本的离线可复现 ZIP。[五分钟体验与计算边界](docs/RESEARCH_v0.7.0a4_zh.md) · [WGCNA 统计说明](docs/RESEARCH_v0.7.0a3_zh.md)

PhytoFlow v0.8.0 links genome and pan-genome analysis, comparative genome evolution, gene-family characterization, transcriptomics and WGCNA co-expression networks, and offline publication visualization (31 templates with journal presets, custom HEX strips, legend/rotation controls, and byte-reproducible plot ZIPs). Gene-family reports export pure-vector SVG and PDF graphics, and WGCNA module exploration transfers either the exact visible subgraph or Top-N TOM edges directly into BioChart's undirected interaction network renderer.

## 下载与首次启动

从 [Releases](https://github.com/ShuhengYu/PhytoFlow/releases/tag/v0.8.0) 选择 **Windows x64、Linux x64、Apple 芯片 Mac arm64 或 Intel Mac x86_64**。核对同页 SHA256SUMS.txt 后完整解压。Windows 需 WebView2，Linux 以 Ubuntu 24.04、GTK 3 及 WebKitGTK 4.1 为验证基线。原生窗口不可用时可用 `--web`。真实分析需要各自的外部工具。

### First launch on macOS · Mac 首次打开

在「关于本机」确认芯片，使用访达解压，将 PhytoFlow.app 放到「应用程序」。当前包未使用 Apple Developer ID 签名，也未公证。若首次启动被限制，请先核实下载来源及摘要，并遵守所在机构的设备管理规定。若提示损坏、恶意软件或校验失败，请停止使用。Mac builds have no Developer ID signature or Apple notarization. Check provenance and the checksum before opening.

## Version scope

The [release record](docs/releases/v0.7.0a4.md) identifies the build commit, supported systems and validation limits. The files in [manuscript](manuscript/README.md) describe the historical 0.5.1 and 0.5.2 studies. They predate this release.

**v0.7.0a1 引入的进化工作区**　打开「基因组进化」，先用八物种模拟项目体验。选择 H1 的「对照」，点「树、Ks 与核型合图」。点物种旁的 Ks 小图可核查区间，点参考投影色带可沿区块编号追到点图。详见[基因组进化与 WGDI 使用指南](docs/EVOLUTION_v0.7.0a1_zh.md)。该预览默认使用独立的 0.7 工作区，旧的自定义 `PHYTOFLOW_DATA_DIR` 仍优先。

The source preview adds an offline workspace for comparative plant genomics. Connect WGDI blocks, Ks, rooted species trees, MCMCTree intervals, CAFE5 changes and chromosome segments. Inspect multiple outgroups, compare topologies and single-gene trees, and follow OrthoFinder members to individual anchor neighborhoods. The eight-taxon simulation shows 19 of 24 linked views. Attach a proposed chromosome order or a WGDI paint to an internal node and inspect individual target intervals. Additional inputs enable chain diagnostics, dating sensitivity, family refits, member locations and within-family anchor pairs. External analyses use separately installed tools on Linux, macOS, WSL or a configured SSH server.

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
    python -m phytoflow.main

For browser mode on loopback, append --web. On Linux install the gi and cairo
bindings with GTK 3 and WebKitGTK 4.1 or 4.0. The workbench reads local results
without WGDI, IQ-TREE 2, MCMCTree, MAFFT or CAFE5. The separate job kits and
explicit run commands use installed executables. See docs/ for formats and limits.

## Desktop verification
Install the development dependencies and check the source and frozen app.

    python -m pytest -q
    python -m PyInstaller --clean --noconfirm phytoflow.spec
    python scripts/package_desktop.py x86_64
    python scripts/smoke_desktop.py build/release-check --ui --research

Use arm64 for an Apple Silicon build. UI checks require Node, Playwright and
Chromium. The included CI recipes describe supported checks.
