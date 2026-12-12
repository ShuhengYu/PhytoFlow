# PhytoFlow v0.4.0 投稿前技术与科学评审

评审日期 2026-12-12　｜　代码 `main / c26eb92 / v0.4.0`　｜　评审对象为本地快照

**建议退回重做主验证。** 若按目前的稿件送审，我会建议拒稿后重投。理由有三项。主要 RNA-seq 数据的读段角色用错，真实任务可以在没有家族鉴定证据时产生候选成员，几处图表与复现包会改变数据含义。补更多截图、功能和相关系数都解决不了这三项。

论文可以围绕一个可证伪的主张展开。**在没有管理员权限的实验室环境里，PhytoFlow 能让植物研究者把一个定义清楚的差异比较，可靠地追溯到同一参考版本的家族成员、定量不确定性和可重画的证据图。** 这句话可以通过错误注入、公开多倍体数据、第三方复跑和对照用户实验检验。现在只能作为开发目标。

**快速定位**　[1 原始证据](#evidence) · [2 源码](#code) · [3 芸薹属与多倍体](#brassica) · [4 绘图与桌面](#plots) · [5 验证方案](#benchmarks) · [6 论文和期刊](#paper) · [7 版本与工时](#roadmap) · [附件](#artifacts)

## 阅读与核查范围

完整阅读 [交接文档第 1–76 行](../CODEX_HANDOFF_v0.4.0.md)，随后核对英文稿、补充材料、导出脚本、两套插件、API、前端、绘图和本地留存的作业结果。下文路径从仓库根目录起算，行号为该提交的 1-based 行号。`M1-Py`、`M1-R` 和 `M2-Py` 分别指 [run_rnaseq_remote.py](../../plugins/plant-rnaseq/scripts/run_rnaseq_remote.py)、[run_deseq2_enrich.R](../../plugins/plant-rnaseq/scripts/run_deseq2_enrich.R) 和 [run_genefamily_remote.py](../../plugins/plant-gene-family/scripts/run_genefamily_remote.py)。正文与补表指 [英文主稿](../../manuscript/PhytoFlow_Manuscript_Draft.md) 和 [Supplementary Information](../../manuscript/Supplementary_Information.md)。

- **复核**表示在本机读取真实作业输出、核对公共记录或重算指标。**复现**表示构造小例子并运行项目函数。**静态**表示由代码路径判断，具体故障在真实机器的发生率未知。后文没有把工程目标写成实测数字。
- Windows、Python 3.13.3、项目 `.venv`，原测试 50 passed、1 warning、32.49 秒。[`tests/test_charts.py:39–75`](../../tests/test_charts.py#L39) 的 24 个参数化案例主要验证示例能渲染导出。检查覆盖不到真实文库协议、远端 R 的统计语义、SSH 失联和图上数值是否放对位置。
- **边界**。这次没有连接实验室服务器，没有重跑 RNA-seq、R 或五库计算，没有测试 macOS/Linux GUI，也没有组织竞品用户实验。历史日志和产物能证明当时记录了什么，不能证明所有结果由当前标签生成。没有更改应用、论文和原始数据。下方评审附件单独保存。

<a id="evidence"></a>

## 1　先处理会推翻论文主结论的证据

### 1.1　SRA 号全错，且真正的文库不能按常规双端分析

正文第 173 行和补表 S1 第 14–19 行列出 `SRR32309727–SRR32309732`。ENA 的项目和物种、GEO 的六条建库协议均表明它们属于 **PRJNA1222354，黑腹果蝇 CUT&Tag**。可查 [果蝇样本 GSM8788463](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8788463) 和 [ENA 项目](https://www.ebi.ac.uk/ena/browser/view/PRJNA1222354)。[`scripts/fetch_case_study_prjna1222333.py:22–29`](../../scripts/fetch_case_study_prjna1222333.py#L22)、本地 `sample_sheet_remote.csv:2–7` 和两次 M1 作业 `results/reproducibility_bundle.json:35–40` 均指向另一组六个正确的拟南芥 Run。

|实际样本顺序|GEO|实际 Run|归档记录对数|R1 / R2 含连续至少 10 个 T 的比例|
|---|---|---|---:|---:|
|WT_25d_1|[GSM8788316](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8788316)|SRR32309067|5,012,184|95.60% / 2.24%|
|WT_25d_2|[GSM8788317](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8788317)|SRR32309066|5,835,926|96.32% / 1.94%|
|WT_25d_3|[GSM8788318](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8788318)|SRR32309065|4,086,940|92.95% / 2.30%|
|WT_45d_1|[GSM8788321](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8788321)|SRR32309062|2,514,894|91.21% / 2.59%|
|WT_45d_2|[GSM8788322](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8788322)|SRR32309061|2,736,075|83.60% / 2.25%|
|WT_45d_3|[GSM8788323](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8788323)|SRR32309060|2,859,672|60.81% / 2.99%|

**复核**。12 个本地压缩文件逐一按 R1/R2 比对 ENA MD5，12/12 相符。合计 23,045,691 对、2,217,570,940 字节。比例按每个文件的前 10,000 条记录计算，只作协议检查线索。现有远端结果包没有这 12 个输入的摘要，无法证明远端字节与本机逐一相同。[逐文件核对表](ena_run_check.tsv) 可追到 [ENA 的实际项目](https://www.ebi.ac.uk/ena/browser/view/PRJNA1222333)。

**关键证据在 GEO 的处理协议**。[GSE289280](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289280) 的六个样本均为 3′ RNA-seq，R1 承载条码和 UMI，R2 承载 mRNA。作者用 BRBseqTools 处理条码和 poly(A)，STAR 比对并按 UMI 去重计数。归档的 `PAIRED` 描述文件组织，不能代替建库协议。[`M1-Py:305–325、366–382、408–438`](../../plugins/plant-rnaseq/scripts/run_rnaseq_remote.py#L305) 用 fastp 双端、Salmon `-1/-2`、HISAT2 `-1/-2` 加 featureCounts 成对计数。历史命令也证实了这一点。两个引擎会共同继承同一输入错误。

**我额外下载并读取了作者公开的六张去重计数表**，每张 37,336 行。与两组历史矩阵各有 37,051 个完全同名的基因。逐样本原始计数的 Spearman ρ 分别为 0.95758–0.97887 和 0.95257–0.96062。保留这些正面证据，但它们只说明排序仍相关。两边的计量单位、参考注释、分配规则、去重方式都不同，共同零值也会影响相关。不得把计数总量差额解释成 PCR 重复率，不能据此认证 DEG、TPM 或单拷贝效应。

**需要解释为何每组仅选 3 个重复**。[原始研究论文](https://academic.oup.com/plphys/article/201/4/kiag502/8734270) 的方法再次确认 R2 和去重计数的处理流程，PhytoFlow 主稿第 187–206 行参考文献未列这篇数据来源论文。GEO 有 WT 两个时间点各 5 份。下载脚本第 22–29 行只取各组前 3 份，稿件未解释筛选标准。我核对了[全部 10 份 WT 作者计数表](geo_WT_count_metadata.tsv)，每份 37,336 个唯一 ID，均为非负整数，10 份 ID 集合完全相同。若只为工程演示，明确为预选的 3+3 子集。重做生物学分析时从 5+5 开始，核对原文排除规则并预先确定质控标准，记录所有排除和敏感性结果。原研究关注的基因型比较与此处的 WT 年龄比较也要分开写。

**最低成本的补救**。保留这个项目作为两个独立测试。第一，原 FASTQ 在常规 PE 模式必须出现协议冲突，要求选择匹配协议或停止。第二，直接导入作者的 UMI 原始计数，用标准 R 统计路径重做拟南芥家族联动。标明分析从作者提供的矩阵开始，使用标准化计数或 VST 作图，勿按全转录本长度计算 TPM。没有复现原作者的拆样和 UMI 流程前，不要把 R2 单独重跑称作原文复现。将真正的 FASTQ 到报告验证转移到第 5 节油菜案例。[tximport 对 3′ 标签文库与常规 RNA-seq 的区别](https://bioconductor.org/packages/devel/bioc/vignettes/tximport/inst/doc/tximport.html) 支持分开处理。

### 1.2　原结果里哪些数能重现，哪些不能沿用

|复核项目|从现有产物算出的结果|论文处理|
|---|---|---|
|双引擎一致性|38,295 行，平均 log₂(TPM+1) Pearson 0.94979，log₂FC Pearson 0.92630，DEG 6,730 与 6,661，交集 6,223，Jaccard 0.86816|算术成立。仅能说明旧路径间一致性。两组各有 16,185 和 16,776 个全零行，基因行数不能替代可检验数|
|方向|交集里 6,222 个同号，`AT1G10490` 的 Salmon 为 +1.2667，HISAT2 为 −1.8954，均通过旧阈值。原表分别为 `deg_results.tsv:5095、6344`|并列写交集、同向比例、翻转清单。把这个基因作为查错示例，不作生物学结论|
|GO 校正|固定原来 38,295 行背景、阈值及未校正 P。排除三个根词并按 5–1,500 个背景基因筛选后共有 2,595 个合格词。原脚本只校正非零命中词 2,347 / 2,348。加入其余 P=1 的词重新 BH 后，FDR<0.05 从 **577→556、576→571**|只改变一个条件的敏感性复算。**不能拿 556/571 直接发稿**。还要纠正文库、可检验基因和注释背景|
|耗时|两个历史 M1 bundle 的第 28、42 行分别记录 8 线程与 `-p 8`。HISAT2 同时运行 `samtools sort -@ 4`。M2 的两次正式作业配置为 4|删除“全流程均使用 4 线程”。区分请求线程、工具实得线程和机器实测使用量|
|计时起点|Salmon `job.log:1、22、370` 为入队、重连、报告完成，UTC 02:12:24 → 02:15:49 → 02:33:09。首尾 1,245 秒，重连到完成约 1,040 秒。HISAT2 首尾 809 秒|[`scripts/run_case_study_benchmark.py:45–88、204–205`](../../scripts/run_case_study_benchmark.py#L45) 从重连重启计时，另有 5 秒轮询。1,045.1 秒吻合重连口径。不要用日志跨度冒充纯计算时间，按统一起点重测|
|五库压力测试|五份记录确有 72、175、288、297、291 个 WRKY 命中，9.6–21.7 秒。[`scripts/run_m3_multispecies_stress.py:108–252`](../../scripts/run_m3_multispecies_stress.py#L108) 内嵌另一份解析与筛查程序，正常返回即 PASS|定位为五种输入的筛查冒烟测试。五份输入涉及四个物种，两个芥菜版本还混有材料、组装和注释差异。没有测完整 M2、M1 或同源拷贝正确率|

真实文件位于 `case_studies/PRJNA1222333/{phytoflow_runs,gene_family_runs}/jobs/`。两个 M1 作业后缀依次为 `101224_f81f9a` 和 `103314_201a91`，两个 M2 作业为 `113550_ac675c` 和 `113111_91806b`。完整 ID 和主要复核统计见 [audit_metrics.json](audit_metrics.json)。这些本地作业不在 Git 跟踪范围，外部审稿人无法凭 ID 重建流程。

### 1.3　M2 最容易在组会上被当场指出的问题

**先给一项可以保留且比原稿更有信息量的正面证据**。我用 [PlantTFDB 拟南芥 WRKY](https://planttfdb.gao-lab.org/family.php?fam=WRKY&sp=Ath) 和 [NAC](https://planttfdb.gao-lab.org/family.php?fam=NAC&sp=Ath) 页面，以 `AT1G13960.1 → AT1G13960` 为例，去掉转录本后缀并在位点层级去重，和真实 M2 的 `family_members.tsv` 逐 ID 对照。这里的后缀是该库转录本编号，不能把该规则推广到所有物种。结果见 [187 行位点并集与证据表](family_locus_check.tsv)。

|家族|PlantTFDB 转录本 ID → locus|PhytoFlow locus|交集 / 并集|只在 PhytoFlow|只在 PlantTFDB|
|---|---:|---:|---:|---|---|
|WRKY|90 → 72|72|72 / 72|无|无|
|NAC|138 → 113|114|112 / 115|`AT3G46565`、`AT5G04395`|`AT5G04400`|

这个对照支持 WRKY 成员集合，**不验证自动命名**。NAC 的 Jaccard 为 0.974。先核对 [AT3G46565](https://www.ncbi.nlm.nih.gov/gene/28719383) 的短模型，实测仅 86 aa、NAM envelope 覆盖 1–86、没有发现 PWM 命中。再核对 [AT5G04395](https://www.ncbi.nlm.nih.gov/gene/28720632) 的 187 aa 模型与 [AT5G04400 / NAC077](https://www.ncbi.nlm.nih.gov/gene/830319) 的各转录本、Pfam 分数、基因坐标和数据库版本。三个 ID 各有 NCBI 记录，不要因号码接近擅自合并。参照库使用 [TAIR10 注释](https://planttfdb.gao-lab.org/index.php?sp=Ath)，当前任务用 RefSeq TAIR10.1。家族规则也可能共享域信息，不能把这三个差异直接定性为假阳性或假阴性。

1. **成员编号会与正式基因名冲突**。[`M2-Py:567–609`](../../plugins/plant-gene-family/scripts/run_genefamily_remote.py#L567) 和 [`phytoflow/core/local_gf_engine.py:124–145`](../../phytoflow/core/local_gf_engine.py#L124) 按染色体和位置生成名称。WRKY 的 `family_members.tsv:59` 把 `AT5G13080` 标成 `AtWRKY58`，而它是 [WRKY75](https://www.ncbi.nlm.nih.gov/gene?cmd=retrieve&list_uids=831147)。NAC 表第 36、102 行把 NAP/ANAC029、ORE1/ANAC092 标成 AtNAC35、AtNAC101。保留稳定 locus ID，正式 symbol 用带版本来源的映射，内部序号只用 `PF_WRKY_058` 一类清楚的项目编号。在树、热图、搜索和导出里同步显示这三列。
2. **NAC 的 A–E 顺序与结果冲突**。正文第 127 行按 A–E 对应 `M1→M5→M3→M2→M4`。按 `structure_metadata.json` 每个蛋白的起始位点从小到大排列，只有 **38/114** 同时含五个 motif，38 个全是 **M1→M5→M2→M4→M3**。29 个没有任何 motif，另外 1 个有命中但未与 Pfam 区域相交。序号由发现顺序产生。删除“完整恢复 A–E”，用带坐标的已注释 NAC 参考序列和多序列比对重新指派，逐成员报告覆盖。不能直接把观察顺序重新命名为 A–E。
3. **Pfam 任何相交不等于 motif 正确**。[`scripts/run_external_accuracy_benchmarks.py:473–497`](../../scripts/run_external_accuracy_benchmarks.py#L473) 复用筛入家族的 Pfam envelope，左右各放宽 5 aa，任意相交就通过。NAC 329/330 有交集，取消边界放宽仍为 329/330，要求 12 aa 完整落入时只有 **195/330**。WRKY 为 219/219。两个定义都是几何指标，都不能单独证明功能。建议改名为 envelope overlap 和 member coverage，并加长度匹配随机窗口、保留氨基酸组成的打乱对照及独立参考位点。
4. **3,630 行不能等价为 3,630 个独立结合位点**。[`M2-Py:67–87、726–741`](../../plugins/plant-gene-family/scripts/run_genefamily_remote.py#L67) 在双链分别扫描互为反向互补的 CGTCA 与 TGACG。WRKY 有 280 条这两类标签、140 个不同基因位置，NAC 有 442 条、221 个位置。保留原始标签，另建规范化 motif 类与位点表，记录实际可扫描长度、是否被 contig 截断、与邻基因重叠、坐标和方向。`finditer` 默认不枚举重叠匹配，明确重叠策略。[`scripts/run_external_accuracy_benchmarks.py:499–521`](../../scripts/run_external_accuracy_benchmarks.py#L499) 复用了同一套正则和去重逻辑，3,720/3,720 支持计数实现的一致性，不能验证调控功能。
5. **Ka/Ks 的排除规则只核查了一侧**。[`scripts/run_external_accuracy_benchmarks.py:385–434`](../../scripts/run_external_accuracy_benchmarks.py#L385) 用 NG 的 NA 或 Ks>2 解释已排除的 54 对，未检查保留集合的反例，并把查不到记录和工具明确输出 NA 混在一起。保留的 73 对中有 **5 对外部 NG Ks>2，8 对内部 Ks>2**。这不表示它们必定饱和，表明“54/54 证明过滤器完全一致”不成立。列出 127 对逐对状态和缺失原因，按事先定义的相同规则做双向列联表。YN 的 Ks<5、比值<3 也必须披露。所有保留比值都在 1 以下时，恒报“小于 1”也有 100% 一致率。删掉分类准确率，用散点、差值分布、MAE、有效位点数、Ks 分层和排除率。
6. **相关性掩盖了单方向偏差**。复看补图 S1B 后，我按 `manuscript/figures/external_accuracy_benchmark.json` 的 73 个已保存点重算。尽管 r=0.99724，**73/73 的 PhytoFlow 比值均低于外部 NG**，PhytoFlow 减 NG 的均值为 −0.03057，中位数为 −0.0277，范围 −0.0761 至 −0.0095。最大差值为 `AT1G69810 / AT5G15130`，0.2563 对 0.3324。先比对两端实际使用的密码子序列和缺口掩码，再拆出 S、N、Sd、Nd，检查 [`M2-Py:184–229、235–262`](../../plugins/plant-gene-family/scripts/run_genefamily_remote.py#L184) 中一步可达终止密码子的位点计数、多步路径、距离校正、过早舍入。没有原始逐位点中间量，暂不指认单一成因，也不能推出所有家族偏差相同。
7. **共识序列写错**。正文第 121 行的 `YRWRKYGQ` 是 8 个字符，核心七肽为 `WRKYGQK`，实际 Motif 1 共识为 `YRWRKYGQKPIK`。

<a id="code"></a>

## 2　按影响排序的源码评审

### 2.1　优先阻断“分析成功，方法却变了”

|等级与证据|位置|问题、处置与最低验收|
|---|---|---|
|P0 复现|[`phytoflow/core/local_gf_engine.py:64–72、90–122、175–186`](../../phytoflow/core/local_gf_engine.py#L64)|缺 FASTA 或 GFF 会生成合成数据。缺 HMMER 或谱文件会转为 WRKY 正则，无命中时取排序前 30 个基因，构造域坐标和固定 E 值。用 35 个无 WRKY 信号的模拟条目，实测 **30 个进入比对入口**。另一个问题是，即便该本地路径做了真实 HMM，后续仍用简单补齐的序列构建 UPGMA 树并估算 Ka/Ks。真实模式必须缺工具即停止、零命中即返回空表与原因。Demo 数据、示意图、水印和输出目录独立，演示结果禁止自动参与真实联动。历史远程 WRKY/NAC 有 hmmsearch 命令，不因此认定其成员为模拟值|
|P0 静态|[`frontend/index.html:201–214`](../../frontend/index.html#L201)，[`phytoflow/core/local_engine.py:289–318、556–565、578–631`](../../phytoflow/core/local_engine.py#L289)|界面提供 Salmon/HISAT2/DESeq2/edgeR。本地 FASTQ 仅有符合条件的 Kallisto 分支，其他会尝试只读 R1 的小型 k-mer 演示路径，超限才报错。本地差异统一调用自写 Python 检验。真实模式只展示真实可执行项，方法、版本随结果显示。没有长度信息的矩阵实际产出 CPM，见第 336–347 行，不能写成 `tpm_matrix.tsv`|
|P0 静态|[`phytoflow/core/job_manager.py:300–357`](../../phytoflow/core/job_manager.py#L300)，[`M1-Py:277–309、342–393`](../../plugins/plant-rnaseq/scripts/run_rnaseq_remote.py#L277)，[`M1-R:55–78`](../../plugins/plant-rnaseq/scripts/run_deseq2_enrich.R#L55)|远端接受 matrix 仍走参考和 FASTQ。非 Salmon 均进入 HISAT2，选择 Kallisto 也可能如此。选 edgeR 但缺包时会走 DESeq2，反向没有稿件所说的自动回退。做独立 matrix 路由，从校验后的计数和设计直接到 R。所有不支持组合在提交前返回具体原因|
|P0 静态|[`M1-R:21–51、79–104`](../../plugins/plant-rnaseq/scripts/run_deseq2_enrich.R#L21)，[`local_engine.py:357–366`](../../phytoflow/core/local_engine.py#L357)|样本取交集，错拼组名会改用前两组，R 按出现顺序、Python 按排序取值。界面仍可能显示原比较。异常时宽泛捕获切换拟合，缺失 P 置 1，缺失 padj 用另一批 BH 值填补，缺失效应写 0。要求样本集合严格一致或显式确认排除表，固定水平和分子分母，组名缺失立即停。保留 NA、过滤及离群原因，`results(alpha=padj_cut)` 与主分析一致。只在演示数据使用演示拟合，正式分析按方法失败返回原因|
|P0 复现|[`phytoflow/core/preflight.py:164–173`](../../phytoflow/core/preflight.py#L164)，[`M1-Py:128–135、182–205`](../../plugins/plant-rnaseq/scripts/run_rnaseq_remote.py#L128)，[`M2-Py:121–128、449–483`](../../plugins/plant-gene-family/scripts/run_genefamily_remote.py#L121)|同一个 `gene:BjuA001` 得到 `BjuA001 / gene:BjuA001 / BjuA001`。远程解析还可跳过未解析 contig。把共享解析器和映射表随 worker 一起部署，保留原始 ID、基因别名、转录本、版本和碰撞报告。同一夹具必须在三处得到同一键，两个真实 locus 归一化撞名必须阻断|
|P0 静态|[`phytoflow/core/job_manager.py:179–196、473–484、620–650`](../../phytoflow/core/job_manager.py#L179)，[`gf_report_builder.py:457–475、496–525`](../../phytoflow/core/gf_report_builder.py#L457)|选择已完成作业只按路径拼接，未校验物种、组装、注释、输入单位、比较或阈值。M2 写死 1 和 0.05，缺失 DEG 画成 0/1，仅画表达成员时树与热图行数可能不同。增加链接审计表，明确匹配、全零、未检验、缺失、冲突五种状态。空交集不能显示“联动成功”，主图保留灰色缺失行，压缩视图另列分母|
|P0 静态|[`frontend/app.js:844–857、1143–1152`](../../frontend/app.js#L844)，[`phytoflow/api/app.py:217–251`](../../phytoflow/api/app.py#L217)，[`report_builder.py:190–208、298–312、384–392`](../../phytoflow/core/report_builder.py#L190)|Explorer 只传 only_sig，用默认阈值。重绘更改上、下调数和覆盖报告，但继续读旧富集，Top 热图按方向和 padj 选后按 FC 排列，可以含非显著行。原稿称“clustered DEG heatmap”缺依据。把仅调样式和更改分析阈值拆开，后者新建比较快照并重算 ORA，重用比对数据。核对作业摘要、表格、火山图、富集、M2 五处一致|
|P0 静态|[`M2-Py:529–568、627–642、760–780`](../../plugins/plant-gene-family/scripts/run_genefamily_remote.py#L529)|指定 HMM 与 seed 后，BLAST 有命中才取交集。BLAST 零命中时反而保留 HMM 全集。指定 IQ-TREE 但不可用会走 FastTree，参数仍可能写 IQ-TREE。把交集、并集、单证据作为显式决策，指定文件缺失即停。测试零、部分、全交和命令失败，存每个候选的证据和排除原因|
|P1 静态|[`frontend/app.js:579–618、687–711`](../../frontend/app.js#L579)，[`job_manager.py:553–608`](../../phytoflow/core/job_manager.py#L553)，[`M2-Py:715–742`](../../plugins/plant-gene-family/scripts/run_genefamily_remote.py#L715)|前端发送 `offline_cis_scan`，远程配置没有转发，两个执行器仍扫描。M1 清洗开关也未控制实际清洗，远程 M2 demo 缺独立准备路径。隐藏未实现开关或落实跳过与审计，避免将隐藏的旧输入再次提交|

**为什么我把“能力表”排在架构重写之前**。[`phytoflow/core/models.py:49–64、119–151`](../../phytoflow/core/models.py#L49) 中清单描述步骤，[`job_manager.py:107–134、209–243`](../../phytoflow/core/job_manager.py#L107) 仍按两类硬编码分派，自定义基因组在 [`frontend/index.html:290–292`](../../frontend/index.html#L290) 借用 `fastq`。先把输入拆成 RNA FASTQ、RNA 原始计数、家族基因组、演示四种类型。以插件、执行位置、输入和可用依赖生成唯一执行计划，前端只消费这个计划，API 再次校验。计划明确写入 requested / resolved / executed 三列及不可执行原因。没有注册的插件拒绝提交。保留现有 FastAPI 和前端框架。闭环跑通后再开放 SDK。

### 2.2　M1 的统计口径应当能从一张表重建

**复现了一个无生物重复却可以显著的例子**。[`preflight.py:474–485`](../../phytoflow/core/preflight.py#L474) 只警告，[`local_engine.py:403–419`](../../phytoflow/core/local_engine.py#L403) 将残差自由度至少设为 1，任一组不足 2 份时使用固定方差 0.25。直接调用本地统计函数，给两组各 1 份样本，100 行恒为 10，最后一行从 1 变成 10,000，得到 `padj=0.00116784`。这是演示假设产生的精度，数据本身不能估计组内变异。把这个例子加入执行层回归测试，预期只输出描述性倍数变化，P、padj 为空，禁用显著性标签及其下游富集。本例没有调用远端 DESeq2。

- **先读文库，再看文件名**。[`preflight.py:44–134、405–496、601、772–782`](../../phytoflow/core/preflight.py#L44) 的命名检测和首样本首个 R1 头检查，无法替代逐库体检。远程路径被标记为 pass 后推迟验证，[`api/app.py:166–181`](../../phytoflow/api/app.py#L166) 又允许直接提交。将预检变成执行前同一函数，远端就地检查。样本表保存 biological_sample、library、lane、layout、assay、strandedness、condition、batch、R1/R2 角色。检查双端 ID 同步、长度分布、条码或 poly(T) 异常、空文件和分组。技术 lane 在同一文库内合并，保留每 lane QC。生物学重复永不按文件名自动合并，SE/PE 混合必须分开处理。无可估计残差或无生物重复只提供描述统计。
- **全长 bulk 与 3′ 计数分流**。[`M1-Py:367–391`](../../plugins/plant-rnaseq/scripts/run_rnaseq_remote.py#L367) 直接相加并取整 NumReads，未传跨样本有效长度。常规 Salmon 保留 quant.sf、tx2gene、版本、索引和有效长度，优先使用 tximport 与 DESeqDataSetFromTximport，或预注册 lengthScaledTPM 计数路径并避免重复 offset。3′ UMI 矩阵走经确认的去重原始计数。[`M1-Py:408–466`](../../plugins/plant-rnaseq/scripts/run_rnaseq_remote.py#L408) 明确区分 featureCounts 的基因合并长度估算与 Salmon TPM，删除对短基因隐式设置 100 bp 下限的做法或独立标记。按文库指定链特异性，校验 Salmon 推断方向与 HISAT2/featureCounts，导出实际分配比例、multi-mapping、ambiguous、未分配及核/叶绿体/线粒体比例。细胞器比例用参考 contig 类型表，避免靠名称猜测。参考 [tximport 指南](https://bioconductor.org/packages/devel/bioc/vignettes/tximport/inst/doc/tximport.html)。
- **DE 与选择规则分开**。显示模型矩阵、参考水平、样本数、残差自由度、批次混杂及完整 contrast。建议逐步支持两组、`~ batch + condition`、`~ genotype * time`，time 为因子。默认展示 log₂FC、SE、区间、原始 P、padj、过滤状态和可选收缩效应。显著后再筛绝对 log₂FC 与检验超过某一效应大小是不同问题。用户更换统计假设需要重新检验。多重比较说明每个 contrast 单独控制还是联合控制。参考 [DESeq2 的 NA、离群、交互与独立过滤说明](https://www.bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)。
- **ORA 必须公布四格表和完整检验族**。[`M1-R:118–175`](../../plugins/plant-rnaseq/scripts/run_deseq2_enrich.R#L118)、[`local_engine.py:436–493`](../../phytoflow/core/local_engine.py#L436) 在命中之后才决定校正集合，两端根词与大小过滤规则还不同。预定义有机会入选的基因集合，明示是否要求有该本体注释。建议主分析用该比较可判定且已注释的背景，交集同步作用于目标集，附全可检验背景的敏感性分析。旧数据去根词后只有 21,123/38,295 行有注释。先按背景大小决定所有可检验词，k=0 保留 P=1，再 BH，最后筛图。分上调、下调和合并模式，显式说明 GO 祖先传播和校正域。输出 M、N、K、k、富集倍数、原始 P、FDR、完整 hit 表。第 167 行只截取 25 个基因，必须区分预览和可下载全集。
- **输入格式按真正支持范围写**。[`M1-R:121–133`](../../plugins/plant-rnaseq/scripts/run_deseq2_enrich.R#L121) 把前三四列改名，[`scripts/fetch_case_study_prjna1222333.py:93–137`](../../scripts/fetch_case_study_prjna1222333.py#L93) 才做 TAIR GAF 转换。标准 GAF、eggNOG 多值字段应有独立转换器、版本和映射损耗日志。赶投稿先限定规范长表与经过验证的转换器。[`M1-Py:318–321、367–372`](../../plugins/plant-rnaseq/scripts/run_rnaseq_remote.py#L318) 也未显式传正文第 86–87 行写的 Q20、`--gcBias` 和 `--seqBias`。方法段直接由实跑命令生成。

### 2.3　SSH、桌面 API、并发和性能

下列为防御性代码审查，未在真实服务器上制造故障或进行安全攻击测试。

|风险|定位|修复与验收|
|---|---|---|
|上传大数据会占满桌面内存|[`phytoflow/core/remote_ssh.py:282–328`](../../phytoflow/core/remote_ssh.py#L282)，[`job_manager.py:309–337`](../../phytoflow/core/job_manager.py#L309)|所谓单流上传先把完整压缩 tar 写入 BytesIO，再交给 SSH，默认限时 180 秒。普通用户样本表不像 demo 那样重写 fastq_1/2，本机绝对路径仍可能被送到 Linux。脚本与配置保留小 tar，测序文件优先选服务器已有路径，必要时分块限内存传输、校验后落盘。只传样本表列出的文件，生成远端样本表并核对一一映射。测试中文、空格、同名文件、暂停后恢复和磁盘不足|
|旧结果会在回传前被删除|[`remote_ssh.py:119–154、168–193`](../../phytoflow/core/remote_ssh.py#L119)|实际回传先删本地结果再 SCP，传输中断可能失去上次结果。单独的递归上传助手也先删目标再移动，不能称为原子交换。用独立版本目录加临时目录，验证清单、摘要和必需产物后切换当前版本指针。失败保留旧版本，故障测试断言旧摘要不变|
|重复启动、取消假成功、重连竞态|[`remote_ssh.py:67–89、332–356、404–409`](../../phytoflow/core/remote_ssh.py#L67)，[`job_manager.py:136–152、229–239、373–406、418–466`](../../phytoflow/core/job_manager.py#L136)|启动命令超时后会重试，远端可能已启动。取消在锁内走网络且忽略返回，检查终态偏晚，本地任务可在取消后写回 completed。重连无单实例限制。引入 job UUID 与 attempt、远端排他启动记录、身份确认、一个作业一个监控器。取消先标 cancelling，确认退出才 cancelled，终态不可被旧回调改写。模拟启动回执丢失、连续双击、已完成后取消、进程已结束|
|把失联当成失败|[`job_manager.py:60–72、373–406、426–432`](../../phytoflow/core/job_manager.py#L60)，[`frontend/app.js:776、982、1356、1417–1422`](../../frontend/app.js#L776)|重启加载 JSON，没有恢复轮询器。前端刷新本机状态，未找到调用 `/reattach` 的入口。SSH 超时后保留 detached / unknown，应用重开先对账再恢复监控。写状态采用同目录临时文件替换，坏文件隔离告警。区分“只重新连接”“只重新下载”“从已验证步骤重跑”，给关闭电脑前的可见提示|
|断点与线程承诺过强|[`job_manager.py:102–105`](../../phytoflow/core/job_manager.py#L102)，[`M1-Py:317、344、366、396、415–428`](../../plugins/plant-rnaseq/scripts/run_rnaseq_remote.py#L317)，[`phytoflow/config.py:46–77`](../../phytoflow/config.py#L46)，[`remote_ssh.py:196–201`](../../phytoflow/core/remote_ssh.py#L196)|新提交分配新目录，重连只轮询。文件存在不能证明输入和中间结果完整。缓存键加入参考、工具、参数和输入摘要，产物校验通过再落完成标记。当前负载才触发 4 线程限制。按交接要求给本实验室配置明确的总预算 4，含并行管道、BLAS 与并发作业，其他服务器按各自策略。上下游同时运行时先读完下游再读上游 stderr 有阻塞风险，改独立日志或并发排空。参考 [Python 子进程管道说明](https://docs.python.org/3/library/subprocess.html)|
|令牌和共享产物权限过宽|[`phytoflow/api/app.py:77–114、354–365、468–500`](../../phytoflow/api/app.py#L77)，[`tests/test_charts.py:191`](../../tests/test_charts.py#L191)|保留 loopback、路径校验、CSP 和 no-store。删除查询串接受主令牌的兼容分支，更新相应测试，文件票据绑定具体资源、方法和短到期时间。首页也设 no-store，日志去除票据。本机 HTTP 身份机制的信任边界应写明，不能承诺防御同账户任意本机进程。生产与测试 host 配置隔离。报告导出离开应用后仍须进行文本转义。参考 [OWASP 会话管理](https://cheatsheetseries.owasp.org/cheatsheets/Session_Management_Cheat_Sheet.html)|
|SSH 首次信任与可发布性|[`remote_ssh.py:27–66、293–312`](../../phytoflow/core/remote_ssh.py#L27)，[`config.py:55–83`](../../phytoflow/config.py#L55)，[`tests/test_remote_ssh_safety.py:14–46`](../../tests/test_remote_ssh_safety.py#L14)|首次连接展示主机指纹并提供与管理员核对的界面，保留密钥代理，工作目录默认仅本人可读。把实验室主机、用户名、绝对路径和固定作业 ID 移出发行包。配置和诊断包可脱敏导出，记录文件实际权限。共享 profile 使用占位数据，发布前检查全部历史附件|
|绘图线程与大表延迟|[`phytoflow/charts/engine.py:112–118、264–286`](../../phytoflow/charts/engine.py#L112)，[`job_manager.py:55、475、511、631`](../../phytoflow/core/job_manager.py#L55)，[`api/app.py:236–265、294–303`](../../phytoflow/api/app.py#L236)|画廊锁只覆盖一个 manager，报告与重绘可同时进入 pyplot。统一串行绘图队列或隔离进程，try/finally 关闭图，异常失败时清理临时文件。每次搜索重读整表并排序，按文件摘要缓存类型化表和索引，日志按尾部读，历史任务分页。测并发作业、连续重画 100 次、100k 行搜索的 P50/P95、峰值 RSS 和缓存空间。参考 [Matplotlib 线程说明](https://matplotlib.org/stable/users/faq.html)|

**首次使用的理想顺序**。选择“本地绘图或演示 / 服务器真实分析” → 选 SSH 配置并核验指纹 → 校验远端工作目录权限、可用空间、配额与环境 → 展示实际工具及缺包 → 小样本试跑和回传 → 保存可复用 profile。只给出可审阅的用户目录环境安装计划，默认只读探测现有 Conda。`glsbase`、`wgdi` 等共享环境不做原位更新。关机提示要区分正在上传、已收到远端启动确认、远端完成待下载三种状态。

<a id="brassica"></a>

## 3　M1 与 M2 真正需要补齐的芸薹属功能

导师提到两部分还不完整。优先做一个可以在组会上回答的具体问题。**在甘蓝型油菜的同一家族中，哪些 A/C 拷贝的变化能被现有测序区分，哪些只能报告为同源组整体变化？** 这比再列出十个独立分析模块更容易形成软件特色。建议以 WRKY 为主案例，NAC 做独立的困难家族和失败案例。保留三种层级，分别是观测事实、方法依赖的推定、待实验检验的假设。

### 3.1　先统一参考与标识，再讨论跨模块

1. **同一份参考清单**。在导入时固定物种、材料、组装 accession 与版本、注释 release、FASTA/GFF/转录本或蛋白摘要、contig 长度与别名、核基因组和细胞器标识。另存可编辑的 contig→A/B/C/未定位表，支持 AA、CC、AABB、BBCC、AACC，未知 scaffold 保留未知。禁止按开头一个字母强制归类。跨版本只允许经过审计的 ID 对照，保留 1:0、1:1、1:n、n:m 的数量和来源。
2. **M1 和 M2 共享 locus，允许各用适当的转录本集合**。[`preflight.py:318–392`](../../phytoflow/core/preflight.py#L318) 按外显子长度汇总，写出的清理文件主要修正 contig，仍保留多转录本。[`M2-Py:449–511`](../../plugins/plant-gene-family/scripts/run_genefamily_remote.py#L449) 取翻译后较长的蛋白。定量需要完整且去冗余的有效转录本与 tx2gene，家族表需要每个 locus 的代表蛋白和候补，不要把 M2 选最长的规则强加给 M1。共享版本化解析库，夹具覆盖 Parent 多值、子项先出现、缺 transcript 层、负链跨相位、重复别名、错误 contig 和同名不同材料。
3. **先做联动对账页**。顶部列 M2 成员数 → 匹配到 M1 → 有表达 → 可检验 → 达阈值 → 可区分拷贝。每次点击能下载纳入与排除两张表。主键使用 assembly、annotation、locus 和 contrast，显示正式 symbol、项目编号、代表转录本、染色体、HMM 覆盖与结构质控、同源组来源、每样本标准化表达、log₂FC 和区间、padj、缺失原因、区分度、证据链接。任一图选中一个 locus，其余图按同一主键定位，切换比较后保留选集并重新计算标签。

### 3.2　M1 的多倍体可信度分层

|研究者要回答的问题|v0.5 最小实现|什么条件下停止解释|
|---|---|---|
|材料 A 与材料 B 响应是否不同|给出两材料各自的时间变化，直接检验 `(T24−T0)−(S24−S0)`，报告 SE 和区间。先展示设计秩、残差自由度和批次列联表|两组中“一组显著，另一组不显著”不能推出交互。完全混杂的批次不能用常规模型校正|
|这个基因的读段能否与另一个拷贝区分|导入有来源的同源组或共线锚点，按真实读长估算可唯一分配的片段比例，并分别报告全局多重比对、家族内混淆及样本覆盖。HISAT2 和 Salmon 各报其可观测指标|单个样本总比对率、TPM 或 Salmon 分配到某个拷贝的期望计数都不能单独证明拷贝特异性。未校准时显示“未评估”|
|无法分辨时是否还有可用结果|给出可信 1:1 对、复杂多拷贝组和无可靠锚点三类。对组内可分配且不会跨组重复计数的片段重建组级计数，再在组级重拟合，记录掉落的组外歧义|不能把两个 log₂FC 或两个 P 值相加。组内不确定、组间也混淆时停止定量推断|
|A/C 表达份额是否变化|v0.5 先给同一生物样本的 A、C 计数与份额及不确定性。v1.0 再做有重复的成对差异使用或 beta-binomial 检验，明确总量条件和可分配计数假设|零总量留空。A/C 份额、两材料响应交互、某拷贝对照差异是三个不同问题。若缺 DNA 剂量、材料特异序列或同源交换证据，结果只描述参考下的表达|

甘蓝型油菜存在同源交换、拷贝数差异和参考偏倚等可能解释。可参照[同源交换与表达剂量研究](https://pubmed.ncbi.nlm.nih.gov/29034956/)和[对 2:2 剂量基因单独分析的案例](https://pmc.ncbi.nlm.nih.gov/articles/PMC7986222/)。优先展示同一批样本的总量和组内比例，附偏倚敏感性。单一参考下不能把偏表达直接写成亚基因组优势、功能分化或适应机制。芸薹属古三倍化后的旁系同源、异源多倍化产生的同源拷贝和同一位点的等位变异也不能合并为一个“重复基因”标签。

### 3.3　M2 从“成员数看起来对”推进到逐成员证据

|具体模块|代码依据与风险|建议及可判定的验收|
|---|---|---|
|模型完整性|[`M2-Py:131–140、449–511`](../../plugins/plant-gene-family/scripts/run_genefamily_remote.py#L131) 遇终止即停止，缺失链或相位有默认值，未知 contig 会跳过，短于 20 aa 过滤。已有负链排序和首段相位处理|保留首段相位修正，内部拆分密码子按拼接关系检查，勿在每一段重复截掉 phase。记录内部终止、非整三、X 比例、缺起止、序列越界、同转录本跨染色体和无外显子。以官方蛋白做序列摘要逐条核对，给出按原因分层损耗。比较最长与完整域优先规则对成员集合的影响|
|家族证据|[`M2-Py:529–545`](../../plugins/plant-gene-family/scripts/run_genefamily_remote.py#L529) 读的是域独立 E 值和 envelope 坐标。仅设 E 值会丢失域覆盖、模型长度、命中片段质量|保留 accession 与版本、full score、i-E、HMM 起止、alignment 和 envelope 两套坐标、覆盖度和多域数。比较预先固定的 E 值与配置有 GA 时的模型阈值。现有 PF03106.23 和 PF02365.22 文件可先核验 GA。完整、部分、待审核、排除分别统计，不用调阈值凑论文成员数|
|分类和树|[`M2-Py:627–642`](../../plugins/plant-gene-family/scripts/run_genefamily_remote.py#L627)，[`phytoflow/core/gf_report_builder.py:61–98、144–176`](../../phytoflow/core/gf_report_builder.py#L61)。自写 Newick 解析拆分冒号、取绝对值和最小枝长，树叶和表名可能缺配|优先加带来源的拟南芥 WRKY 组别，记录双域、锌指、变体和不确定。NAC 用参考蛋白、可比域和支持度，未知者不自动定类。保存原树、比对、模型、支持度、种子和命令。校验叶集合、转义标签、零枝长、重复叶名、内节点支持度。图宽修饰与真实枝长分离|
|结构与启动子|[`gf_report_builder.py:233–255`](../../phytoflow/core/gf_report_builder.py#L233) 和 [`M2-Py:506–512、715–742`](../../plugins/plant-gene-family/scripts/run_genefamily_remote.py#L506)。没有 exon 时用 CDS 替代，缺基因坐标时可能用 CDS 边界|分别画 exon、CDS、UTR、phase、负链方向、断轴比例，长度统一闭区间。元数据说明上游从哪一个转录本 TSS 开始，缺失时标注 translation-start proxy。输出实际扫描长度、N%、边界裁切和邻基因重叠。位点富集另需匹配长度及碱基组成的背景和校正|
|复制类型|[`M2-Py:654–685`](../../plugins/plant-gene-family/scripts/run_genefamily_remote.py#L654) 全体最相似邻居搜索约为 O(n²L)，有效对齐 ≥30 aa、相同率 ≥35%，按起点差 200 kb / 1 Mb 分类|改报候选序列相似对、同染色体距离、间隔基因数、全长覆盖和双向关系。200 kb 内不保证相邻，异染色体不等于 WGD。v0.5 优先导入共线锚点、区块、方向及支持数，缺证据时用远距或跨染色体标签。v1.0 再集成 WGDI/MCScanX 全基因组锚点和跨物种块。大族先做覆盖过滤与候选搜索，测漏检和耗时|
|Ka/Ks|[`M2-Py:235–262、685–694`](../../plugins/plant-gene-family/scripts/run_genefamily_remote.py#L235) 精度和分类逻辑，先舍入再运算会影响边界。点估计低于或高于 1 即下选择结论|验证蛋白与 CDS 回译，输出有效密码子数、缺口、歧义、位点数、dN、dS、未定义原因。全程保留浮点精度，显示时舍入。低 Ks、高 Ks、位点不足和工具缺失分别标明。没有统计检验和合适模型时只给描述性比值。提交前删掉自动 Positive / Purifying / Neutral 结论|

**让导师直接看到的成果**。一张 A/C 分组树与结构、表达热图，旁边列相同锚点的可分辨程度，点击灰色行能得到具体排除原因。配套一张证据表和可复算的分母。今后再引入多组织图谱、τ 指数、远端 MEME、JASPAR 和全自动共线分析。外部图谱先在各自研究内标准化，避免直接联合不同批次 TPM 做差异分析。

<a id="plots"></a>

## 4　24 款 BioChart 与桌面体验

### 4.1　先修五个用真实文件或小例子可以触发的问题

下列路径除 frontend 外均在 `phytoflow/charts/`。数值来自 [复核记录](audit_metrics.json)，小例子见 [recheck.py](recheck.py)。

|复现|根因|修复和回归条件|
|---|---|---|
|表中只有 `pvalue`，火山图自动填进 `padj`|[`engine.py:46–105、235–242`](../../phytoflow/charts/engine.py#L46) 按精确、子串和任意列依次猜测，[`specs.py:654、679、703`](../../phytoflow/charts/specs.py#L654) 混入 raw P 提示|P、校正后 P、预先取过负对数的 P 分开。推断不出则留空，不能默认进入 FDR 模式。用户选原始 P 时轴、阈值、图例和方法都明确 raw P。仅在完整检验族可用且用户选择时做校正，不能对已筛的 DEG 表重新 BH|
|真实 WRKY 和 NAC 成员表都把 `length_aa` 映射为 `chrom_len`|[`specs.py:724–727`](../../phytoflow/charts/specs.py#L724) 的 length 提示匹配蛋白长度。[`renderers_omics.py:198–221、227–254`](../../phytoflow/charts/renderers_omics.py#L198) 读取其最大值。WRKY 蛋白最长 1,895 aa，而基因起点最大 30,383,561 bp|从作业打开时复用 `structure_metadata.json.chrom_lengths`，可对照 [`core/gf_report_builder.py:587`](../../phytoflow/core/gf_report_builder.py#L587)。外部表必须给可信长度或明确只画相对范围。逐染色体长度恒定，最大 end 不得越界。禁止用最远基因乘 1.08 伪装真实长度，测试第九组颜色查找|
|50,001 行直方图，图用 50,001 个值，ZIP 只有 50,000 行|[`engine.py:264–275、315–325`](../../phytoflow/charts/engine.py#L264)，[`io_parser.py:65–67`](../../phytoflow/charts/io_parser.py#L65)。[`style.py:249–275`](../../phytoflow/charts/style.py#L249) 生成的复画脚本还依赖已安装的 phytoflow|保存实际参与计算的完整规范表、变换、输入摘要、列类型、软件与依赖版本、随机种子及字体。允许压缩或拆分，复画路径不能再被上传限制截断。给已安装程序的“打开配方”，另给可安装的锁定环境。验收比较输入哈希、统计摘要、图元及容差内渲染，不能只检查 ZIP 存在|
|四集合 Venn 的 ABD、ACD 两个互斥区域计数放反|[`renderers_advanced.py:279–296`](../../phytoflow/charts/renderers_advanced.py#L279) 手工坐标。给 15 个互斥子集各自不同的计数，将文字中心反算落入的椭圆。两处标签实际所属集合互换|先关四集合布局并默认 UpSet，改好坐标后把 15 区域归属和交集 ID 做自动测试。仅验证总数或外观会漏掉此错|
|501 个样本、11 组的 PCA，统计写 500，实际只画 455 个点|[`renderers_basic.py:613–654、671–704`](../../phytoflow/charts/renderers_basic.py#L613) 先截 500 行，缺失置零，再仅画前十组。自动多列映射在 [`engine.py:56–65`](../../phytoflow/charts/engine.py#L56) 又只选前 35 个数值列或 8 个任意列|区分全部输入、参与拟合、图上显示、仅贴标签四个数量。完整数据拟合，允许点抽样但必须标识。超过内存预算就明确拒绝并建议降维方法。样本、分组、特征、图例、导出应能逐一对账|

**再加一道共同检查**。[`io_parser.py:16–20、142–165、208–229`](../../phytoflow/charts/io_parser.py#L16) 的文件、行列、单元格与 XLSX 解压限制值得保留。限额可以截断预览，但发布图或进行统计必须使用完整输入或由用户确认的明确子集，并在图注和配方列明。导入后固定显示映射、单位、重复、缺失、未识别值和丢失的行列数。任务产物走按版本定义的明确映射，手工表才做猜测。API 也要验证，避免后续入口绕过。

### 4.2　按图型给开发者的验收表

B、A、O 分别代表 `renderers_basic.py`、`renderers_advanced.py`、`renderers_omics.py`。P0 项在发布前修复或关闭相应选项，P1 为下一个迭代的功能建议。此表包含静态风险和建议，第 4.1 节标清了实际复现项。

|序号与图型|定位|最低验收或下一步|
|---|---|---|
|01 分组柱状|[B 45–82、120–133](../../phytoflow/charts/renderers_basic.py#L45)|P0 缺失组合留空，观察到的零保留，标 n 和 SD/SE/CI。星号显示检验、配对依据与多重校正，默认叠原始点|
|02 堆叠与百分比|[B 149–165](../../phytoflow/charts/renderers_basic.py#L149)|P0 当前先取前 25 个横轴类别和 12 个堆叠类别再归一。用 13 个等量成分测试，前 12 个各应为 1/13，其余进 Other。零总量、负值单独处理|
|03 饼图与圆环|[B 207–221](../../phytoflow/charts/renderers_basic.py#L207)|P1 非正值明确计数，负值拒绝。合并小扇区后 Other 可展开，显示原始总数、比例舍入规则|
|04 雷达|[B 250–265](../../phytoflow/charts/renderers_basic.py#L250)|P1 明示 14 轴限制与缩放基准。不同物理单位先逐轴声明尺度，缺失不补零，允许固定跨图范围|
|05 直方与 KDE|[B 293–331](../../phytoflow/charts/renderers_basic.py#L293)|P0 共用全局分箱边界，计数与密度有清晰单位，所有分组均可见或显式分页。导出分箱表，检查同值、小样本和 50,001 行复画|
|06 箱线与抖动|[B 334–391](../../phytoflow/charts/renderers_basic.py#L334)|P1 给出每组 n、须的定义、随机种子和配对连接线。显著性比较让使用者指定，报告校正域|
|07 小提琴与箱线|[B 392–441](../../phytoflow/charts/renderers_basic.py#L392)|P1 小样本或常量退回原始点，显示带宽、截尾和宽度按样本量还是按密度缩放|
|08 云雨|[B 441–493](../../phytoflow/charts/renderers_basic.py#L441)|P1 固定抖动和样本键，稀疏组仍能看见所有原始点。提供按植株或区组连接的模式|
|09 散点回归|[B 496–544](../../phytoflow/charts/renderers_basic.py#L496)|P0 第 518–542 行把 Pearson 的 P 排在 Spearman ρ 后面。两套统计各标 P 与 n，分组和总体分开，常量列不拟合，区分均值置信带与预测带|
|10 折线与面积|[B 561–600](../../phytoflow/charts/renderers_basic.py#L561)|P1 分开数值时间和有序类别，缺测断线。显示重复轨迹、汇总方法和区间，避免误连两个不同个体|
|11 PCA|[B 613–668](../../phytoflow/charts/renderers_basic.py#L613)，[`style.py:136–156`](../../phytoflow/charts/style.py#L136)|P0 明确样本方向和 VST 等输入变换，导出 scores、loadings、方差和筛选。[`specs.py:501、510`](../../phytoflow/charts/specs.py#L501) 标 95%，实为 2 SD 椭圆。理想二维正态总体中覆盖约 86.5%，95% 概率半径约 2.448。概率椭圆和均值置信域须分开，小样本默认不画|
|12 PCoA|[B 671–704](../../phytoflow/charts/renderers_basic.py#L671)，[`specs.py:532`](../../phytoflow/charts/specs.py#L532)|P0 Bray–Curtis 遇负值不要平移全表，不可定义的距离不能设为 0。输出距离矩阵、负特征值占比与解释量口径，检查全零样本、常量及椭圆|
|13 相关热图|[A 33–100](../../phytoflow/charts/renderers_advanced.py#L33)|P0 常量相关是未定义，显示灰色。各对有效样本数、方法、原始与校正 P 分表。只对上三角唯一比较校正|
|14 双向聚类热图|[A 113–162、216](../../phytoflow/charts/renderers_advanced.py#L113)|P0 原始值、变换值、聚类矩阵、仅用于显示的色阶截断分离。改色阶不改变树，缺失策略显式，导出聚类顺序和树|
|15 Venn 与花瓣|[A 219–315](../../phytoflow/charts/renderers_advanced.py#L219)|P0 做 15 区域坐标断言。注明互斥/含其他交集，花瓣只呈现部分关系时标清未展示数，点击下载成员|
|16 UpSet|[A 219–230、324–405](../../phytoflow/charts/renderers_advanced.py#L219)|P1 超过 8 个集合先提示。Top N 列之外列出省略的交集数量和 ID 总数，支持包含式与精确交集，导出交集位图|
|17 桑基|[A 406–435](../../phytoflow/charts/renderers_advanced.py#L406)|P1 用阶段和名称共同作键，相邻阶段同名不合并。校验环、自环、层数和流入流出差异，超长链不能挤进第 5 层|
|18 火山|[O 17–48](../../phytoflow/charts/renderers_omics.py#L17)|P0 P 值越界拒绝，P=0 下溢用封顶符号，NA 单列，阈值为 0 时零效应不能上下双计。保留用户钉选的真 ID，标明点图层已栅格化|
|19 MA|[O 81–111](../../phytoflow/charts/renderers_omics.py#L81)|P0 x 轴明确 baseMean、CPM 或其他单位，与火山图共享同一 contrast、效应版本和分类函数，区分全零与独立过滤|
|20 GO/KEGG|[O 130–149](../../phytoflow/charts/renderers_omics.py#L130)|P0 统一 GeneRatio 分母、Count、背景大小、颜色含义和方向。长词换行，导出校正前的完整检验表和每词成员，不从前几十行再次校正|
|21 染色体|[O 198–254](../../phytoflow/charts/renderers_omics.py#L198)|P0 先校验 bp 长度和坐标，A01…A10、C01…C09 自然排序，未定位另列。高密度避让、分页和原点连线，图与 Table 1 共用正式名称|
|22 结构与 motif 轨道|[O 268–308](../../phytoflow/charts/renderers_omics.py#L268)|P0 核苷酸坐标与蛋白坐标需两个独立轴。只有经过 CDS、链和相位投影才可共轴。负链与跨外显子域用人工真值检查|
|23 曼哈顿|[O 322–392](../../phytoflow/charts/renderers_omics.py#L322)|P1 6、4.5 是预设横线。给用户原始阈值来源和有效检验数，用实际染色体顺序、标记 ID 及 bp 间距，允许全表导出显著位点|
|24 GWAS Q–Q|[O 395–424](../../phytoflow/charts/renderers_omics.py#L395)|P1 报告剔除的零值、非法及缺失数，λGC 的 1 自由度假设和参考带假设写入图注，不把 λ 接近 1 当成混杂已排除。与曼哈顿核对有效位点集合|

### 4.3　哪些交互值得投入

[OmicShare 工具页](https://www.omicshare.com/tools/)和[微生信](https://www.bioinformatics.com.cn/)可作为工具发现和试样入口的参考。[TBtools-II 论文](https://abc.gao-lab.org/caas25/tb/chen-cj_mp2023.pdf) 已把集成工具、交互和插件做成成熟卖点。这里没有同条件竞品速度或用户偏好数据。胜负应通过具体任务测量。

- **从研究问题进入**。首页优先显示“比较两组样本”“找家族中的响应成员”“用 Excel 数据重画上次的图”“重新连接服务器”。留住分类画廊，提供中文同义词、收藏、最近配方和适合当前表的图。拖入文件即展示识别结果和一行错误示例，点错误定位到原表。初学者能拿自己的数据完成一次任务比多看 24 张缩略图重要。
- **一份选集跨图跟随**。研究者在火山图框选 WRKY，点击树上一个分支，表达热图、证据表和染色体图同步高亮。显示从全部基因到当前选集的筛选过程。导出选集文件、图、参数和双语图注，切换至另一比较时可保留同一组 ID。v0.5 只做复用选择、配方和联动对账，v1.0 做刷选和拼版。
- **杜绝“上一张图混进下一张表”**。[`frontend/biocharts.js:251–288、452–518、523–596、638–653`](../../frontend/biocharts.js#L251) 中渲染序号无法独立覆盖文件解析、切 sheet 和示例加载的过期响应。对 chart、dataset、mapping、options 合成修订号，旧响应丢弃。任何修改立即标“预览过期”并禁导出，直到图与当前修订号一致。用人为延时的 A→B→A 切换、连续换 sheet、渲染失败做 UI 自动化测试。
- **把出图时间花在最终稿**。交互时用低分辨率预览和短防抖，轴、统计量和选集保持全量。点击导出时才生成选择的 300/600 DPI、SVG、PDF、ZIP。允许 mm、实际字号、单栏/双栏模板，区分可编辑文本、矢量几何和栅格点层。[`style.py:72–80`](../../phytoflow/charts/style.py#L72) 增加随包授权字体、缺字预测和字体回退报告。用中文、负号、上下标、希腊字母、长 GO 名在三系统核对。图注跟踪单位、方法、n、校正和省略项。
- **照顾真实笔记本与断网条件**。1366×768、125%/150% 缩放、深色界面白色画布、键盘操作、红绿色觉差异分别验收。任务抽屉始终展示“电脑上传中 / 远程运行可关机 / 状态未知 / 待下载 / 结果已校验”。演示、离线绘图、SSH 数据传输和联网获取资料明确区分，给一键脱敏诊断包。把首屏可操作、导入到首图、修改到预览、重启到看到远端真实状态作为四条性能曲线。

<a id="benchmarks"></a>

## 5　最值得新增的验证实验

### 5.1　主案例选甘蓝型油菜，分两次投入

建议优先试 [PRJNA682529](https://www.ebi.ac.uk/ena/browser/view/PRJNA682529)。已核对 [18 个 Run、分组、配对、字节数与归档 MD5](brassica_PRJNA682529_candidate.tsv)，本次只获取元数据，**没有下载或分析这 18 库的原始读段**。[原文第 2.1、2.4–2.7、3.8 与图 7](https://www.mdpi.com/2073-4425/13/8/1493) 描述耐受系 2205（T）、敏感系 1423（S）在 NaHCO₃ 处理后 0、12、24 h 的幼叶，双端读段经 HISAT2 比对，每组合 3 个独立混池，每池 10 株。分析单位是池，每格 n=3。组名尾号只说明重复编号，不能推定跨时间配对。

|范围|实际归档规模，十进制 GB|执行与判据|
|---|---:|---|
|试跑 `pilot_6=1`|6 库，140,724,676 对，19.39 GB|先只取 T0 和 T24。启动前复核读段布局、文库方向和实际参考。走生产端 SSH，比较双引擎的 QC、可检验集、ID 映射、方向翻转与 WRKY 联动。只支持该材料的时间变化结论|
|投稿主分析 `factorial_12=1`|12 库，269,538,275 对，37.03 GB|加入 S0 和 S24，前六库相同参考和参数时复用定量，12 库一起做标准化与拟合。预先指定材料×时间交互为主要比较，两系内比较为辅助。冻结一个主引擎，另一引擎作敏感性分析，完整报告差异|
|扩展|18 库共 389,007,810 对，53.48 GB|资源允许再加 12 h，时间作因子，整体交互 LRT 比较加性模型和交互模型，明确后续 contrast 的校正策略。时间不足时优先完成 12 库和可靠性验证|

**三个易踩的坑**。第一，0 h 基线不能控制每个时点的昼夜或培养时间效应。没有同期未处理组，文中只能说处理过程中的时间变化及材料差异。第二，原文指向 Genoscope 参考，现有五库示例有 Darmor-bzh v10。先锁版本再处理旧 ID 一对多或缺失。不要把重注释差异归因于软件。第三，图 7 六个 qRT-PCR 基因来自同一批剩余 RNA，是正交测量，不能充当独立生物重复。原文报告的 0.83 不能移用为 PhytoFlow 的指标。

**如何用这六个基因**。在查看新结果前锁定六个基因和比较方向，核对原表 S1 的基因标识、参考版本及测量对同源拷贝的可区分性。逐个列明可唯一比较、仅能以组合比较、无法比较，分母始终列出六个。按材料内同一基线对齐方向和相对变化。有独立数表才给数值误差，无原始表时只做有来源的方向性比较，图区读数要说明近似。不能假设它们都是 WRKY 或 NAC，也不能用同批六基因宣称全转录组准确率。

### 5.2　让不同证据各自回答一个问题

|证据|实验方案|主指标与失败处理|
|---|---|---|
|软件是否正确串起工具|同一锁定环境下，另一位使用者按显式命令直接调用同版工具，对照 PhytoFlow 全路径。用极小原始计数表、常规 PE 小子集和油菜正式任务各一次|样本顺序、ID、比较方向、工具实参必须一致。整数计数和离散分类逐项核对，浮点量事先定义绝对与相对容差并记录最大偏差。随机性步骤固定种子或按可重复统计量比较|
|差异检验是否有标称误差|构造有已知差异、全零、无差异、两材料共同时间响应、仅有交互、批次混杂的模拟计数，固定种子并保留真值。在不同深度、离散度、重复数下多次重复，分开考察非零效应与大于效应阈值的检验|按独立模拟数据集报告经验 FDR、检出率、方向错误率、log₂FC 偏差和区间覆盖，附 Monte Carlo 不确定性。全零明确未检验，混杂设计必须阻断。一次真实数据的 DEG 重合率不能估计 FDR|
|多倍体歧义提示有无价值|从已注释、有来源的 A/C 对和多拷贝组构造已知来源的计算机模拟数据，考虑 1:1、4:1、1:4、单侧零表达、相同序列、材料与参考有差异等场景。在全参考与干扰拷贝背景上比较。校准组与评估组按同源组隔开|按序列相似度、读长、深度、拷贝数报告错配率、份额 MAE、错误偏向率、不可判定比例和组级总量误差。展示有无警告的误判率与覆盖率曲线。两条序列完全不可分辨时必须拒绝给出可信拷贝结论。不要通过丢弃全部困难基因制造高准确率|
|家族成员是否找对|冻结带数据库版本、locus 列表和判定依据的拟南芥参考清单，可从 [PlantTFDB](https://planttfdb.gao-lab.org/) 与人工整理的 WRKY/NAC 记录交叉核对。使用独立于本次筛选的证据复核争议项，至少含相近非成员、部分模型、双域、可变异构体|匹配后的 TP、FP、FN、precision、recall、F1，列出全部不一致 ID 和判定理由。参考集也可能基于 Pfam，需要说明非独立性。单报 72 和 114 没有回答这个问题|
|五库是否真的通用|将 [`scripts/run_m3_multispecies_stress.py:27–59、108–252`](../../scripts/run_m3_multispecies_stress.py#L27) 的独立实现替换为同一生产 worker，数据由 accession 和校验清单指定。对官方蛋白与提取序列比对，抽查两份芥菜结果差异来源|逐库报告可解析基因、转录本、CDS、蛋白、完整模型、命中、失败原因、耗时和峰值 RSS。已有五输入不能估计所有植物覆盖率。对油菜至少完成一次全程 M1→M2→图→复画|
|错误是否被及时发现|准备合法对照与错误夹具，覆盖 PE 角色异常、lane 假重复、样本错配、反向比较、秩不足、ID 冲突、越界、错参考、缺工具、HMM 真零命中、上传失败、断线、迟到响应和结果损坏|盲看输入预先写出预期动作。分别统计应阻断未阻断、合法任务误拦、能否定位与恢复。小型确定性用例必须全部满足预期，零命中正常结束且成员数为零。公布负例，避免只展示完成的作业|

**最值得做的消融实验**。在同一批正确及含错误的任务上，分别关闭跨模块标识校验、关闭歧义提示、关闭图表列语义校验。记录每个模块减少多少错误结论、增加多少人工时间和误拦，展示一例错误结论如何改变。对软件论文，这比第三个量化引擎更有说服力。面向用户的正常发行版保持校验启用。

### 5.3　性能与可用性验证要给失败者留位置

- **性能**。在相同输入、线程总预算、版本、样本与磁盘上交错运行。分开冷建索引、复用索引、等待、上传、远端运算、下载和本地出图，各场景建议至少 3 次并报告所有点、中位数和范围。共享节点记录同时间段负载、峰值 RSS、临时空间、总 CPU 时间、字节数和失败重试。重连继承原起点。桌面启动以窗口能接受操作为终点，冷、热启动分开。没有同任务基线就不写“更快”。
- **易用性**。先用 8–12 位湿实验学生做探索性、顺序平衡的配对任务。记录既有 CLI/TBtools 经验，给等长培训，用难度匹配的不同数据，随机分配 AB/BA，评分人员只看匿名结果。分别做原始任务与独立绘图任务。全流程对照同算法命令行加 TBtools-II，绘图对照各平台实际支持的共同任务。不能把不支持的一项按无限时间计入。网页端只用允许公开的示例数据。
- **任务与终点**。任务一查出 lane 假重复并按指定方向导出 DEG。任务二接入同一参考的 WRKY 列表，找出一个未检验成员及原因。任务三从 Excel 画正确标注 FDR 的火山图，换阈值并在另一台电脑重画。主要终点是限定时间内独立且正确完成率。另报严重结论错误、求助、手动改表次数、主动操作时间、总耗时、失败与退出、配对差值及区间。先确定机构对参与者研究的要求，取得适用的同意，匿名记录。小样本先用于定位问题，声称普遍优越性需要根据试验效应另做样本量设计。
- **最低发布考核**。由一个没有作者服务器别名、没有原工作目录的同学按公开说明从空目录完成小样本到图表，另一个人能复画关键数字。给出未解决问题和系统版本。没有用户研究时仍能发布方法论文，但删去“更易用、节省多少时间、降低错误率”等实证口吻。

<a id="paper"></a>

## 6　英文论文如何重构

### 6.1　我会在审稿意见中要求的改动

|优先级与位置|问题|改法|
|---|---|---|
|拒稿级，正文 23–29、109–129、147–155、173，S1/S2/S6|主验证建库不匹配，编号指向另一研究，四线程口径也错误|撤下 Fig. 2 全部、Fig. 3B/4B、Fig. 5A/C 的原生物结论与 Fig. 5D 旧计时、Fig. S1C 以及对应摘要、补表和运行结果。留存版本作为失败记录。新主案例从 FASTQ 开始，拟南芥从作者计数开始，两个起点必须在图上分清|
|拒稿级，正文 29、175 和补充协议 123–150|交接文档标为私有，稿件称已开放，归档承诺又分接收后和出版后。仓库当前外部匿名可见性本次未验证|对外发布前脱敏、核查许可与第三方数据再分发范围。固定发布标签、测试数据、运行环境锁、说明和 DOI，匿名环境试读下载。不能再分发的参考仅给权威来源、版本、摘要和取数说明。未经作者授权本次没有发布仓库|
|重大，正文 23、35–53 与 Table 1|把现有工具整体描述成要求 root/Docker，或必然依赖网站，会被熟悉这些软件的人直接质疑|[nf-core/rnaseq 使用说明](https://nf-co.re/rnaseq/latest/docs/usage) 已有 Conda 运行选项。把“必须”改成具体部署的准备成本。逐列给版本、日期、测试任务、原生/插件/外部步骤/未测。加入相同输入下结果正确性和手动步骤。删除“最广泛”“多数实验室”一类没有数据的判断|
|重大，正文 72–103、164|安全范围、预检、回退、校正参数和支持的文件类型与实际命令有偏差。把可拓展设想写成现有 MEME、JASPAR 接入|分三列写本地可独立使用、依赖远端软件、尚未实现。离线图表可以独立运行，主要原始数据分析需要已配置的工具环境。列实际软件版本和运行参数。原稿的零依赖限定为某步骤省去了哪个外部程序|
|重大，正文 119–151、214–217|正式符号、motif 顺序、选择压力和“独立金标准”夸大。M2 证据中有独立于错误文库的有效部分|主体保留通过 ID 对照的家族清单、真实结构域和注释差异。结构图修名称后重出。Ka/Ks 和 ProtParam 放补充的数值一致性章节。PWM 与 cis 改成覆盖和实现检查，重算不含重复物理位点的表。NAC 作为失败分析|
|重大，正文 150 与 [`scripts/run_external_accuracy_benchmarks.py:45–100`](../../scripts/run_external_accuracy_benchmarks.py#L45)|从样本名包含 45d 推断组别。edgeR 与 voom 拟合前筛选，DESeq2 读既有结果再取交。5,983/6,153 是相对 DESeq2 子集的比例。只取 576 个已显著词比 Fisher 原始 P|从同一样本表、同一设计和事先冻结的基因集分别重拟合，给共同规则和工具默认规则两版。列全部分母、两侧交集、并集、同向与反向、低计数分层。相同计数矩阵和三个不同模型支持方法稳健性。Fisher 对照要覆盖零命中、非显著、校正和完整背景|
|重大，正文 153–165 和补表 S5|单次启动 3.78 秒和 50 个测试证明不了易用性、跨平台 GUI 或科学正确性。模型自查历史不能替代独立评估|S5 换成错误夹具、预期、实测、对应测试和版本。AI 使用按目标刊当前规则披露。列出实际运行平台、仅构建平台，报告失败与限制。第 9–14、179–181 行去掉目标期刊清单和占位符，作者贡献、通讯地址、基金及批准情况由作者确认|
|编排，正文 210–217、[`scripts/export_manuscript.py:321、400–427、497、562–576、695–696、954、1012–1023、1120–1133`](../../scripts/export_manuscript.py#L321)|在 Python 内再写几套稿件。Markdown 图 1 为概念图，现有主图文件由图 2 开始，导出却把火山和 GO 排在第一组，PCA、热图没同时进入该组。错误 SRR 和线程数会复活|统一 Markdown 或结构化稿件、指标 JSON、图索引、引用库。构建时校验每个引用、图注、文件、accession、样本数、单位、阈值与版本。自动从 DOCX、TeX、补表抽取关键数字比对。Fig. 2 图注把表达下调的光合基因称为 repressors，改为 photosynthesis-related genes with reduced expression|

### 6.2　实际看过两张汇总图后的处理

- [Fig. 5 原图](../../manuscript/figures/Fig_Benchmark_Summary.png) 的 B 面板把二倍体拟南芥和四份芸薹属组装写成“2n vs 4n Brassica”。D 写“4 crops”，实际是 3 个芸薹属物种的 4 份组装。建议用 diploid / allotetraploid 或 2x / 4x，避免混用体细胞染色体数和倍性。B 的数据库无连续顺序，删除双轴折线，拆成点图与时间分布。C 的 Dn 数写在灰色 NS 区，容易误读。D 把不同任务的耗时画在同一对数条形轴上，改成分任务的散点和范围。缩到单栏时删掉大标题和长句，把数字移至图注。
- [Fig. S1 原图](../../manuscript/figures/FigS1_External_GoldStandard_Validation.png) 的 B 面板可直接看见点整体偏在等值线一侧。加入差值对均值图、亚组和极端值。D 把位点相交、成员覆盖和数表复算放在同一准确率轴，分成带分母的独立小表。[`scripts/build_m4_benchmark_figure.py:146、174–189、201–215、237、288–306`](../../scripts/build_m4_benchmark_figure.py#L146) 固定成员数、命中、启动时间等，第 306 行仍写 20 tests，补充协议第 129 行写 23，本机为 50。让构建程序只接受运行记录，缺数值直接失败。

### 6.3　可复现性是投稿条件的一部分

1. [`M1-Py:498–535`](../../plugins/plant-rnaseq/scripts/run_rnaseq_remote.py#L498) 将版本写为 0.1.0，[`M2-Py:758–781`](../../plugins/plant-gene-family/scripts/run_genefamily_remote.py#L758) 写为 0.2.0。M1 仅给参考短摘要，M2 没有同等输入清单。改成由构建注入前端、worker、R、插件、图表各自的版本、提交和脚本 SHA-256，保留 R sessionInfo、环境锁、完整输入/数据库摘要、实际 argv、日志、随机种子、退出码、每步起止、缓存命中、每个输出哈希。内部清单和可公开脱敏清单分开，不能从硬编码版本倒推历史作业实际代码。
2. [`scripts/fetch_case_study_prjna1222333.py:140–196`](../../scripts/fetch_case_study_prjna1222333.py#L140)、[`scripts/run_wrky_case_study.py:17–18`](../../scripts/run_wrky_case_study.py#L17)、[`scripts/run_m3_multispecies_stress.py:27–59`](../../scripts/run_m3_multispecies_stress.py#L27)、[`scripts/run_external_accuracy_benchmarks.py:441–450`](../../scripts/run_external_accuracy_benchmarks.py#L441)、[`scripts/build_m4_benchmark_figure.py:27–30`](../../scripts/build_m4_benchmark_figure.py#L27) 依赖固定环境、路径或历史作业。改为输入 manifest 驱动的一次运行目录，后续步骤消费上一步输出清单。最小测试不依赖校内服务器，完整复跑能指定通用 Linux 目录和 SSH profile。先把小型可下载示例跑通，再交付完整数据取数清单。
3. [`.github/workflows/ci-build.yml:3–39、41–116`](../../.github/workflows/ci-build.yml#L3) 将 PR 测试设为只读，发布 job 单独授予需要的权限。PR 快测与标签完整打包分开，按分支取消过时 CI，发布标签保留。Python 3.11 是现有测试矩阵的版本，补本次桌面 3.13 以及最小 R 测试。四个打包目标分别执行冷启动、中文路径、导入、示例、导出、复画和退出，记录构建成功与运行成功两张表。macOS 排队慢时优先保标签验证。若未实测，收缩跨平台措辞。

### 6.4　期刊选择与写法

|建议顺序|适配判断与取舍|
|---|---|
|1　Plant Methods|从[期刊范围](https://link.springer.com/journal/13007/aims-and-scope)看，针对植物实验室的工作流及可重复方法最匹配。核心是植物特有输入错误、防错价值和多倍体实测。主文保留三组图，补充放完整工具与参数。两三个月单人窗口内优先走这条路线|
|2　Bioinformatics Application Note|前提是能讲清可推广的跨模块一致性校验和拷贝歧义处理，并提供复现实验。按 [OUP 作者指南](https://academic.oup.com/bioinformatics/pages/author-guidelines)，Application Note 最多 4 个排版页，约 2,600 词或 2,000 词加一图。投稿时软件和源码须让非商业用户无需申请即可获得，提交版本和测试数据归档，摘要可用性段放归档 URL，发表后至少维持两年。当前长稿需另行压缩，不能把开源推迟到接收后|
|3　Plant Communications|已有植物软件发表先例，如 [PlantMDCS](https://pubmed.ncbi.nlm.nih.gov/42515868/)。我的判断是，若没有第二独立数据集、对实验选择真正有影响的发现或可复用的大范围资源，当前包装工具稿竞争力较低。若能展示某些候选在控制拷贝歧义后改变、再经独立材料或正交证据验证，可重新评估。这是选刊判断，并非期刊规定|

**建议标题**　*PhytoFlow links plant RNA-seq contrasts to gene-family evidence with explicit checks for annotation and homoeolog ambiguity*。只在对应功能和验证完成后使用。若只能做到参考与 ID 对账，删去 homoeolog ambiguity。避免以 one-click、multi-omics 和工具数作标题主张。

**建议主文三张图**。图 1 从错误文库、错组名和错注释版本切入，展示哪些能自动修复、哪些必须停止。图 2 用油菜讲清设计、可判别拷贝、真实家族树与表达、一个保留和一个撤销的候选，结论由结果决定。图 3 展示已知真值和消融、手工对照、失败恢复、可用性指标。若走 Application Note，就保留一张整合图，其余放补充。图注区分独立重复数、基因数和产物行数。

<a id="roadmap"></a>

## 7　按投入产出比排版本

估算按一位熟悉仓库、全职开发并能协调生信复核的人计算，人日只算主动工作，未含共享服务器排队、样本下载、伦理流程和用户招募。下表按对投稿的阻断性、影响范围和可在现有栈内验证的成本排序。第 8 项需要新数据，第一周就应锁定参考和可用空间。验收是最低范围，前述完整改进建议不必一次做完。

### 7.1　v0.5.0 投稿前必须满足

|次序|任务与最小范围|人日|通过条件|
|---|---|---:|---|
|1|冻结错误基准，统一 accession、样本和协议清单，标识受影响的报告|1|6 个 Run 对应正确，12 个 MD5 能核对，旧文库不能进入普通 PE，稿件中的六个错误编号不再进入导出稿|
|2|真实模式禁止生成合成结果、换引擎和改比较组。关闭不支持的选项|2–3|缺输入、缺工具、无重复、零家族命中、BLAST 空集均得到规定状态。用户请求、执行计划、实际命令三方对账|
|3|M1 原始计数到 R 的独立入口，修 Salmon 导入、NA、ORA 和阈值联动，固定两组及 2×2 设计|4–6|作者去重矩阵和小型已知设计与独立 R 脚本逐项对照。交互方向正确，0 命中 GO 参与校正。表、图、富集和 M2 一致|
|4|统一解析器、参考版本、symbol/项目编号和跨模块对账。修 M2 候选规则、短模型提示，撤掉未经证实的 WGD、选择与 motif 标签|4–6|三端 ID 夹具等价，错参考拒绝联动，缺失留空。每个争议成员能追到参考与阈值，树表热图顺序一致|
|5|修绘图错误与 ZIP。暂时关掉未修选项，保留无误的功能|3–4|第 4.1 节五例和 24 类图的基础数值检查通过，复画全量一致。输入改变后不能下载旧图。若删功能，更新图型总数与论文|
|6|统一版本与产物清单，参数化复跑脚本，建立可公开的小型数据包|4–5|移除历史用户路径和作业依赖，独立环境可重建。所有核心数字有可追溯文件与参数，脚本随固定版本发布|
|7|SSH 最小可靠流程和 API 收口。优先服务器已有数据，限制大文件入口，安全回传，重连、取消、总线程实测|4–6|断线重启不重复提交，下载中断不损坏旧结果，取消确认后才写终态，实验室 4 线程预算能验证。无主令牌 URL，发布物脱敏|
|8|生产路径油菜 6→12 库、WRKY 联动、材料×时间、多倍体歧义小型真值测试、统一计时|5–7|交付真实每样本 QC、可检验与排除表、逐拷贝或组级判定、已知真值误差、至少一次端到端复跑。不能分辨的案例必须如实出现|
|9|独立复跑、负例对照、四平台构建与所声称平台的运行验证|4–5|至少一名非作者能从空目录完成小案例和关键图，报告失败、资源和版本。未能实测的平台只列构建支持，未测易用性不宣称优越性|
|10|按一个期刊重写，统一主文、补表、图和导出，准备可访问归档|3–4|每个数字能从本次清单重建，所有图和引用匹配，数据许可与可访问性核验。投稿前经作者确认后发布相应版本|

**合计约 34–47 人日**，适合规划 8–10 个全职工作周并留出 1–2 周机动。若同时做探索性用户研究，另留 3–5 个主动人日和招募时间。建议第 1–2 周封住错误输出并锁数据，第 3–5 周完成统计、对账、图表与远端最小流程，第 6–8 周跑真实案例、负例和复跑，第 9–10 周重出图文并决定投稿。这里估算的是修复、禁用或缩减主张后的最小可交付版本。

**资源紧张时的决策**。可以先放弃 18 库时间曲线、第二全量引擎、远端自动装环境、全量 Ka/Ks 解释以及用户优越性主张。若只能完成 6 库，保留单一材料时间比较，删去交互结果。无法完成可信的拷贝分辨验证就改报组级结果或仅列歧义，标题也同步收缩。对真实输入生成假结果、偷偷替换方法、错误样本或图表、作业损坏、无法第三方复现这几项，不能靠局限性段落放行。

### 7.2　v1.0 投稿后按顺序投入

|顺序|方向|先做与暂缓的边界|
|---|---|---|
|1|整合共线、亚家族和拷贝效应|先做 WGDI/MCScanX 区块导入与自动调用、参考树支持、剂量敏感性和组内份额统计，再考虑大规模泛基因组。把同源组来源一直保留到图注|
|2|服务器准备与大数据任务|先做可审阅的用户空间环境锁、预估资源、索引复用、分块校验续传。再按实验室需求增加调度器、作业队列和多主机管理|
|3|高频图表工作流|样式收藏、跨图刷选、撤销、批量重画、CJK 一致性、1×2 / 2×2 拼版、共享图例与可编辑标签。先量化前三个常用任务减少的手工步骤|
|4|补强生物学解释|可选 MEME 与有版本的 PWM 数据库、多组织图谱和 τ、完整时间序列及真正的协议专用 3′ UMI 入口。每项分别准备独立对照和失败样本|
|5|扩展体系与新模块|等两个现有插件能只凭明确定义的输入、输出和执行计划运转，再稳定 SDK 和第三方扩展。暂缓 WGCNA、BSA、代谢组联合、插件商店、重写前端及单纯扩充图数|

**建议下次给导师演示的五分钟**。先让旧 3′ 样本选普通 PE 时被拦住。接着切换至已核验的油菜比较，展示一个可信候选和一个无法拆分的同源组，再点开 NAC 的三个争议基因。最后从导出的配方在另一台电脑重画同一选集。这一演示同时回答功能是否完整、哪里会出错、如何追溯与能否复现。

<a id="artifacts"></a>

## 附件和复核入口

- [审计脚本](recheck.py) 在临时目录构造边界输入。它记录 v0.4.0 的实际行为，修复后应将预期改成第 7 节相应的正确行为再纳入 CI。脚本不发起 SSH 作业，不执行完整生信流程。
- [数值与证据摘要](audit_metrics.json) 含四个历史作业 ID、逐样本核对、作者计数下载地址及摘要、GO 敏感性、成员及绘图检查。统计是旧结果的复核，不能标为已纠正的论文结果。
- [Run 与 MD5 对照](ena_run_check.tsv) 收录 6 个实际输入和 6 个稿件编号。[油菜候选表](brassica_PRJNA682529_candidate.tsv) 的 pilot 与 factorial 是建议子集标识。两个 TSV 保存 ENA 元数据快照，MD5 仅用来与档案原值对照。
- [10 份 WT 作者计数表的下载地址和质控记录](geo_WT_count_metadata.tsv) 另列原六样本标记、非零行数、总计数和完整表摘要。此附件记录了额外核对的四份 WT 表，脚本的 `--geo` 只重查用于旧结果比较的六份。
- [逐位点家族对照](family_locus_check.tsv) 由 M2 输出和 PlantTFDB 两个家族页面当次的转录本 ID 聚合而来。`project_label_NOT_symbol` 是软件生成的标签，不能当作官方符号。复核脚本读取该静态快照，不会默默切换在线版本。跨版本复核可对两个页面各提取唯一转录本 ID，去末尾点加数字，按 locus 去重后按字典序排序，以 LF 逐行并保留末尾换行，用 SHA-256 对照 JSON 的 `db_locus_sha256`。

在项目根目录 PowerShell 中用项目环境执行。第一条无需历史数据和网络，第二条依赖本机保留的 case_studies，第三条还会核查完整本地 FASTQ 摘要并联网读取 GEO 元数据和公开作者计数表。命令依次为可选的三种复核范围。

```powershell
./.venv/Scripts/python.exe docs/review_v0.4.0/recheck.py --probes-only
./.venv/Scripts/python.exe docs/review_v0.4.0/recheck.py
./.venv/Scripts/python.exe docs/review_v0.4.0/recheck.py --md5 --geo
```
