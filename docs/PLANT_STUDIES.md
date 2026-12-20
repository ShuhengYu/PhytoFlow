# 真实植物案例与数据来源 · Public plant studies

**PhytoFlow 0.9.1a1**　前四模块的默认案例均来自公开植物数据。运行已有的下游分析、重新拟合模型和查看已归档结果代表不同的操作，下文逐项区分。绘图工坊中的教学数据可含模拟值，见[植物科研绘图案例](BIOCHART_PLANT_CASES_zh.md)。示例统计用于检查软件行为，不能单凭案例推出新的生物学结论。

Public inputs are available in the optional local study pack. Uploaded files stay on the computer during these examples. Data links identify the source records and are displayed as text. There is no background download. The workbench remains usable for local inputs without the pack. Run history, external programs and private server profiles are separate.

## 1　组装、注释和泛基因组

| 入口 | 原始材料与处理 | 可检查的结果 |
|---|---|---|
| 组装与注释评估 | [拟南芥 TAIR10.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001735.4/)，全量 FASTA、GFF3、AGP、assembly_report、assembly_stats。另含 TAIR 的 GO 与转座元件、QUAST 报告、BUSCO 组装及蛋白两侧的摘要和全表 | 7 条序列共 119,668,634 bp，38,312 个基因，60,329 个纳入线性统计的转录本。可复查序列、父子关系、相位、重复区间、功能交集和来源 |
| 多组装比较 | [白菜 GCF_000309985.2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000309985.2/) 和 [甘蓝 GCF_000695525.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000695525.1/) 逐序列长度，共 33,986 条 | 重算 Nx、Lx 等。长度表没有碱基信息，GC 和缺口留空。要比较自己的完整指标，可从评估结果把多个组装带入此页 |
| 泛基因组 | [Bayer 等的甘蓝数据](https://github.com/AppliedBioinformatics/Brassica_oleracea_rapa_napus_code)，转置 86 份材料和全部 58,315 个位点的二元表，无预筛选。保留原许可 | 90% 软核心门槛下，核心 45,961、软核心 4,274、其他共享 8,073、特有 7。频谱全表在 `spectrum.tsv`，预览矩阵按类别抽取。二元 PAV 不提供剂量 |
| 泛基因家族 | 下述五物种项目的 OrthoFinder 根层级。按拟南芥 TCP、WRKY、NAC 命中蛋白登录号匹配，保留可唯一归入一个家族的 153 个 HOG | 用映射表汇总同源群的家族剂量和存在性。其他物种的成员数来自 HOG 归属，未逐个重新验证结构域 |

### 拟南芥的 12 个输入文件

在「基因组分析 → 组装与注释评估」点「下载拟南芥输入 · ZIP」。解压后按 `inputs.json` 选择文件，可从 FASTA 或 GFF3 单独起步。这个包还包含来源校验记录和 `options.json`。「重开评估 ZIP」读取分析后的结果包。读取输入格式见[使用说明](GENOME_ASSESSMENT_zh.md)。

- 序列与结构注释取自 [NCBI 原始发布目录](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/735/GCF_000001735.4_TAIR10.1/)。打包前核对官方文件校验值，将七条序列对应的 AGP 串接，原始来源记录在 `AGP_sources.json`。五条核染色体 119,146,348 bp，两个细胞器合计 522,286 bp。
- [TAIR10 转座元件表](https://www.arabidopsis.org/api/download-files/download?filePath=Genes%2FTAIR10_genome_release%2FTAIR10_transposable_elements%2FTAIR10_Transposable_Elements.txt)与 [TAIR10 GFF3](https://www.arabidopsis.org/api/download-files/download?filePath=Genes%2FTAIR10_genome_release%2FTAIR10_gff3%2FTAIR10_GFF3_genes_transposons.gff)按 31,189 个母元件、坐标和方向一致性核对。对[原版参考序列](https://www.arabidopsis.org/api/download-files/download?filePath=Genes%2FTAIR10_genome_release%2FTAIR10_chromosome_files%2FTAIR10_chr_all.fas.gz)和 RefSeq 的五条核染色体逐条核对大写序列指纹，未跨版本映射线粒体。采用 34,856 个 transposon_fragment 片段和母元件的 18 个超家族或分类标签，转成 BED4。来源和指纹在 `TAIR10_TE_sources.json`。已知元件片段并集为 23,276,368 bp，占核染色体 19.54%，占全部输入 19.45%。直接按母元件首尾跨度计算会多计 590,297 bp。该比例仅覆盖输入的转座元件。
- [GO / TAIR 注释](https://geneontology.org/docs/download-go-annotations/)采用 2026-05-21 版本的本地转换表，按 GO_BP、GO_CC、GO_MF 分列，保留 141,333 条基因与词条记录。2,102 行未匹配到当前模型。按 [GO 根术语说明](https://geneontology.org/GO_REF/0000015.html)分开记录 11,028 个非特异单元格。767 个已匹配基因仅有根术语。具体功能覆盖为 21,123 / 38,312，蛋白编码子集为 20,962 / 27,562。这里按基因 ID 计数，不能从基因命中直接推断每个异构体的功能。
- 独立运行 [QUAST 5.2.0](https://pypi.org/project/quast/5.2.0/) 生成 `report.tsv`，参数 `-m 1 -t 1 --split-scaffolds --no-html --no-plots --no-sv --no-read-stats`，未使用参考比对。软件只导入这份已有报告。原序列 N50 为 23,459,830 bp，L50 为 3。按连续至少 10 个 N 计算，非空片段 N50 为 11,194,537 bp，L50 为 5。
- `split_sensitivity.tsv` 保持同一批输入序列，分别比较 N 串与全部非 ACGT 字符。原始 N 串对应 95 个缺口，99 个非空片段，若计入 3 个端部空段则为 102。NCBI 给出 102，软件按非空片段保留复核提示。QUAST 5.2.0 常规处理将其他模糊碱基转为 N，按其拆分约定在本例可重现 107。长度门槛、端部空段及字符转换会影响计数。算法分别见 [QUAST 手册](https://quast.sourceforge.net/docs/manual.html)与[对应版本源码](https://github.com/ablab/quast/blob/quast_5.2.0/quast_libs/qutils.py)。

- [BUSCO 5.8.3](https://anaconda.org/bioconda/busco/files?version=5.8.3) 离线实测用了 [viridiplantae_odb10](https://busco-data.ezlab.org/v5/data/file_versions.tsv) 2024-01-08 版，425 个标记。组装侧对完整 FASTA 使用 Miniprot 0.13 与 HMMER 3.4。蛋白侧使用同一套注释经家族模块提取的 27,533 条代表蛋白。组装和蛋白分别有 424 与 423 个完整标记。按未舍入计数计算，蛋白侧低 0.2353 个百分点。程序导入这两份摘要及全表，软件内不再运行 BUSCO。输入包中的 `BUSCO_sources.json` 保留参数、工具出处、原始指纹及去除摘要临时路径的说明。
- 两侧均未检出 `113024at33090`。`143978at33090` 在组装侧为完整单拷贝，在蛋白侧为片段化。`223902at33090` 由组装侧单拷贝对应蛋白侧重复。组装侧 424 个完整匹配中，12 个 Miniprot 预测含内部终止密码子。应结合原始比对与模型复核。[BUSCO 解释说明](https://busco.ezlab.org/busco_userguide.html)讨论了物种、材料与模型的影响。
- 同次评估使用 BBTools 39.33，连续 N 门槛为 10。99 个非空片段的跨度合计 119,482,990 bp。逐段扣除 94 个短 N 后为 119,482,896 bp，恰与 BBTools 一致。决定 N50 的片段中有 7 个短 N，两种长度分别为 11,194,537 和 11,194,530 bp。相同输入在不同计数约定下可能得出不同结果。

### 油菜 ZS11 的独立核查

另取 [BnaOmics 的 ZS11 HZAU v0](https://bnaomics.ocri-genomics.net/download/public/reference-genome-sequences-and-gene-annotation/B_napus_cv_ZS11/HZAU_v0/) 全组装、GFF3 与同版 CDS。此项目用于大文件核验，未内置原始油菜基因组。序列共 1,010,887,456 bp，3,332 条记录。注释有 100,919 个基因和 107,233 个转录本。按转录方向，在 418,842 次下游 CDS 相位核查中记录 110,260 次差异，涉及 49,637 个转录本。

按 [GFF3 相位定义](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md) 和累计长度余数分开复核。在首段相位为 0 且有多段 CDS 的模型里，19,260 个只符合相位，49,464 个只符合余数，14,879 个全为 0 无法区分。49,464 个仅符合余数者中有 49,462 个的来源栏为 EVM。首段非零的 196 个模型不参与这一分类，其中 173 个也有相位提示。单段模型 23,434 个。来源标签只能说明文件中的记录，不能据此推断具体软件行为。

独立按序列名和链方向拼接完整 CDS 区间，不裁去每段起始处的相位碱基。按转录本 ID 对照 [发布方的 zs11.all.v0.cds.fa.gz](https://bnaomics.ocri-genomics.net/download/public/reference-genome-sequences-and-gene-annotation/B_napus_cv_ZS11/HZAU_v0/zs11.all.v0.cds.fa.gz)，统一大写后 107,233 条均与同名序列的 SHA-256 一致。该外部核查说明两份文件在 CDS 序列上相符，不能代替对基因模型、完整性或翻译产物的验证。软件仍按原始相位记录待核查模型。

### Genome assessment in English

Select **Genome assessment → Run Arabidopsis study** to compute from the local inputs. **Arabidopsis inputs · ZIP** contains the twelve files, their role map, identifiers, checksums and the CLI command. For your own data choose FASTA or a length index, GFF3/GTF, or both. A paired reference enables strand-aware boundary checks. Only FASTA carries base information. Functional coverage needs models. BED and bedGraph use zero-based half-open intervals. GFF3, AGP and exported intervals are one-based inclusive. Source-specific results include separate gene denominators, not a sum of database hits.

The full reference and 27,533 representative proteins were assessed independently with BUSCO 5.8.3, viridiplantae_odb10 (2024-01-08). The application reads the resulting marker tables and summaries. Of 425 markers, 424 were complete on the assembly side and 423 in the protein set. Two changed status. Twelve complete Miniprot matches had internal stops and need review. The optional tracks and reports are inputs from completed analyses. The assessment does not run an assembler, predict genes or align reads. Missing information remains unavailable. Use **Results ZIP** for tables, plots, options and hashes. A result snapshot contains the assessment and omits the original sequences. Reopen to inspect it, or rerun with the original inputs. The terminal repeat search is descriptive. Partial CDS models, alternative starts, separate stop features and organellar codes require source review.

## 2　比较进化

打开「比较进化」。五物种项目提供 84 个已完成的分析输入，可切换树与核型合图、Ks、区块、定年、家族与分支等视图。使用上述拟南芥、白菜和甘蓝，以及 [Tarenaya hassleriana GCF_000463585.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000463585.1/) 和 [Carica papaya GCF_054855325.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_054855325.1/)。载入验证输入指纹并在本机重建图表。树、共线性和分支计数来自既有项目，未在打开时重新执行 OrthoFinder、WGDI、IQ-TREE、MCMCTree 或 CAFE。定年和分支结果依赖校准、模型及外群设置，不能直接把 Ks 峰或物种分歧时间解释为加倍时间。

The five-taxon Brassicales project is a replay of 84 stored analytical inputs. The viewer redraws local plots and allows inspection of alternative models and filters. It does not refit the upstream phylogenetic or dating analyses on load.

## 3　基因家族

选择拟南芥 TCP 案例。按 [PF03634](https://www.ebi.ac.uk/interpro/entry/pfam/PF03634/) 版本 PF03634.21 的已存命中和 MAFFT 比对，核对参考蛋白并重算下游特征。24 个候选成员、5 条核染色体。比对和 HMM 搜索结果来自已完成的全参考分析，未在示例里再次运行两个外部工具。距离树和启动子基序可用于检查候选，不能据此推断调控因果。多物种页用 [PF03106](https://www.ebi.ac.uk/interpro/entry/pfam/PF03106/) 的拟南芥 72 个与[甘蓝型油菜 ZS11 HZAU v0](https://bnaomics.ocri-genomics.net/download/public/reference-genome-sequences-and-gene-annotation/B_napus_cv_ZS11/HZAU_v0/) 275 个 WRKY 候选。参考版本与同工型筛选都会改变计数。

The TCP workflow rechecks 24 candidate proteins using archived PF03634.21 hits and a MAFFT alignment. It recomputes downstream views locally. The separate WRKY inventory contains 347 candidates across two references.

## 4　转录组、证据和共表达

| 入口 | 数据与处理 | 解读限制 |
|---|---|---|
| 双组比较 | [PRJNA1222333](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1222333)，拟南芥 WT 45 天对 25 天，各 3 个文库，38,295 行。使用已有 HISAT2 与 featureCounts 计数，在本机重算差异与富集。GO 表去除上述三类根术语后保留 130,305 行 | 不重跑原始读段比对。阈值与分析引擎会影响筛出的集合 |
| 多处理比较与基因证据 | [GSE289280](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289280)，相同研究的作者计数，37,336 行。两组各 5 个 WT 样本。证据页含归档的 DESeq2、edgeR 结果及 Python moderated t 结果，表达为 CPM，家族表来自 TAIR10.1 TCP | 与六样本分析共享材料。不能作为独立重复。三个拟合使用相同输入行集，各自可检验的集合仍可能不同 |
| 油菜萌发 | [GSE277254](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE277254) 中 JY1605 的 15 个样本，100,919 行。8 h 和 36 h 分别在 8°C 与 25°C 的四种条件各对干种子 DS，每组 3 个样本 | 四个比较共用对照，时间、温度、萌发阶段不能单独辨别 |
| WGCNA | 同一油菜研究的两个材料、30 个文库。按表达过滤后选 1,800 个基因，使用本机 WSL 中的 R 4.1.2 / WGCNA 1.70.3 复算。预览可直接打开该结果，检查功率、模块、样本和导出子网 | 功率 14 为探索性回退选择。5 个模块，导出 30,000 条边。度数仅适用于该子图，关联不等于调控 |

The two-group example recomputes from stored counts. The author matrix and the read-derived matrix overlap. Three fits on the same 10 libraries are not independent validation datasets. The rapeseed case offers 15 libraries from one line for four contrasts and all 30 libraries for an exploratory network. Loading the network displays a saved fit. A fresh fit requires a configured R/WGCNA environment.

### 叶片富集表的三个计数

使用六文库拟南芥案例的本机默认设置，38,295 行中有 18,508 个基因进入检验背景，其中 2,955 个上调、4,369 个下调。共有 2,295 个 GO 条目满足背景筛选条件并参与多重检验校正。2,175 个条目至少命中一个差异基因，其中 87 个达到 FDR < 0.05。气泡图和报告中的条目表展示该次分析的有命中条目，查看显著结果时需核对 FDR 列。改变差异基因阈值并重新绘制后，任务卡片跟随当前结果，日志保留当时的统计。

The local six-library study tests 2,295 GO terms including 120 without overlap. A total of 2,175 terms have hits, and 87 pass FDR < 0.05. Replotting with changed gene-selection thresholds recomputes enrichment when the original annotation snapshot is available.

### 将叶片比较关联到 TCP

先运行双组比较的拟南芥公开案例，再打开基因家族的 TCP 案例，在“关联转录组”选择刚完成的叶片任务。使用默认本机 Python 引擎和阈值时，表达矩阵匹配 24 个成员，其中 17 个有可用的差异检验，上调 2 个、下调 2 个。其余 7 个单列为未检验或统计值缺失。热图按基因标准化 log₂(CPM + 1)，效应条形图为两组 log₂(归一化计数 + 1) 的均值差。未关联任务时上下调数留空。通过任务 ID 及表达、差异和分组三个输出的指纹核对后，家族报告才附带叶片研究来源。

Run the six-library comparison first. In the TCP workflow, link the completed RNA job. With default Python settings the matrix contains all 24 members. Seventeen have finite tests, including two up and two down. The seven without tests are not counted as nonsignificant. The heatmap uses row-standardized log₂(CPM + 1). The effect is a difference of means on the log₂(normalized count + 1) scale.

## 数据完整性与版本

本机 `plant_studies/index.json` 列出 35 份文件的大小与 SHA-256。程序先核对清单，再核对实际输入。未安装案例包时仍可用自己的文件。已导出的表格项目按原始主表和附表指纹识别来源，改表后不继承原研究归属。旧版模拟数据入口仅供兼容性测试和绘图教学使用。对外分发数据前请核对各来源的授权、引用和版本要求。
