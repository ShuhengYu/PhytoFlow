# 组装与注释评估 · 0.9.1a1

打开左侧「基因组分析」，选择「组装与注释评估」。首次可选「运行拟南芥真实案例」。软件读取同版参考及配套表格，按本机文件走一遍计算流程。已有项目可直接选文件后点「开始评估」。在结果中点序列、筛选坐标范围，核查异常记录，最后保存「完整结果 ZIP」和「离线报告 HTML」。

要快速比较多套组装，可从多个评估结果分别点击「加入多组装比较」。也可到「多组装比较」直接读长度表。比较前先确认两套数据是否包含细胞器、未定位序列以及相同的长度门槛。按记录、按 N 串切分、按 AGP 组件得到的统计应分开比较。

## 准备输入

基础输入至少一项。纯文本可直接读取或用 gzip 压缩。表格按 UTF-8 读取。配对时序列名必须一致，包括版本号，程序不会自动把 Chr1 改成 RefSeq 登录号。FASTA 使用每条描述行第一个空白前的标识。

| 文件 | 何时需要 | 主要产物 |
|---|---|---|
| 核酸 FASTA 或 .fai 索引 | 评估组装或加载区间 | 连续性、长度分布、逐序列指标。只有 FASTA 能计算 GC、缺口、末端与碱基窗口 |
| GFF3 或 GTF | 评估已有结构注释 | 基因、转录本、CDS、外显子、内含子、非编码 RNA、父子关系和异常定位 |
| 功能表 TSV | 配合结构注释。可为长表、宽表或 eggNOG-mapper 注释表 | 逐库覆盖、精确交集、按基因类型分母、逐基因命中和单列的 GO 根术语 |
| NCBI assembly_report.txt、assembly_stats.txt、AGP | 选填，配合组装或索引 | 区分核染色体、细胞器等，逐项核对官方记录，拆解 AGP 组件与间隔 |
| 重复序列 BED4、候选着丝粒 BED3+ | 选填，配合组装或索引 | 第 4 列提供重复类别。统计覆盖区间并集，显示各类与总体占比、候选位置 |
| 有序、互不重叠的 bedGraph | 选填，配合组装或索引 | 长度加权深度、显式区间占比、覆盖阈值、窗口 GC 与深度 |
| BUSCO short_summary 文本或 JSON | 独立的组装入口与蛋白或转录本入口 | C、S、D、F、M、谱系、n 与已报告的内部终止信息 |
| BUSCO full_table.tsv | 分别导入带坐标的组装全表和蛋白全表，保留原始表头 | 按标记归并命中，校验配对条件，输出状态矩阵与差异标记，可点击回查靶标 |
| QUAST report.tsv、Merqury .qv、LTR_retriever .LAI | 选填，可来自此前独立完成的评估 | 保留已有报告中的指标、样本名或基因组长度，LAI 区分原始与校正值 |

外部报告在本地解析。软件不启动组装器、基因预测器、比对器或这些外部评价工具。请核对参考版本、输入范围和运行参数。多样本报告中的数值不会靠样本名自动认定为当前组装的指标。已有 Linux 或 WSL 任务可只带回所需文件。

## 读结果时先看分母

1. **连续性。** `continuity.tsv` 和 `nx.tsv` 分开列出原始记录、剔除长度达到门槛的连续 N 后的非空片段。默认门槛为 10。短 N 串留在片段内，端部缺口不产生零长片段。Nx 是降序累积首次达到 x% 时的长度，Lx 是达到目标所需的记录数。auN 为长度平方和除以总长。指定预期基因组长度后才计算 NGx 和 LGx，达不到的目标留空。
2. **碱基和末端。** GC 分母只含 A、C、G、T。N、其他模糊碱基与小写单独统计。默认 100 kb 窗口，尾窗可短于整窗。末端默认各取最多 50 kb，短记录的两端互不重叠。搜索 TTTAGGG 及反向互补的精确串联重复，最少 5 个重复单元，可调。基序命中只能提供线索，不能单独证明端粒完整或达到 T2T。
3. **坐标与深度。** GFF、AGP 和导出坐标采用从 1 开始的闭区间。BED 和 bedGraph 输入采用从 0 开始的左闭右开区间。缺失深度保持未知，显式 0 才是零深度。阈值覆盖率需要逐位点深度或每段恒定深度。平滑后的窗口均值无法还原逐位点覆盖率。重复区域相互重叠时，总覆盖率需用区间并集。
4. **结构与相位。** 基因长取基因组跨度，外显子与内含子按转录本统计，去重剪接位点另表列出。每个转录本的拼接长度及 CDS 长度分别取各自区间并集。代表转录本先选 CDS 最长，再选外显子合计最长，最后按 ID 排序。GTF 可从子特征推断包络。环状越界、异常父子关系、跨剪接和相位不连续需查看 `flags.tsv` 和 `flag_examples.tsv`。异常类型可以重叠，不能相加当作错误率。
5. **序列与注释联合检查。** FASTA 与注释匹配且开启复核时，按转录方向核对内含子边界和拼接 CDS 的首尾三联体。每个内含子按序列、跨度与链去重。只把链、相位、阅读框和外显子范围等符合条件的模型纳入 ATG 与 TAA/TAG/TGA 描述。相位待复核、部分模型等单列。替代起始、不同遗传密码、GTF 独立终止特征和来源约定都会影响解读。此项未验证蛋白功能和内部终止。
6. **功能覆盖。** 长表列名用 `gene_id`、`database`、`term`，每条命中一行。省略 term 列表示每行声明一次命中。宽表第一列是 ID，其余各列用数据库名。请提供原始命中值，空白、NA 或短横线表示无命中。精确 ID 优先，歧义别名跳过。转录本或蛋白命中可上卷到对应基因，基因命中不下传给每个转录本。关注全部基因与蛋白编码基因两个分母，不能把各库命中相加。按 [GO 根术语说明](https://geneontology.org/GO_REF/0000015.html)，仅含 GO:0003674、GO:0005575、GO:0008150 的单元格单列，不计为具体功能。
7. **核查基因列表。** `functional_intersections.tsv` 给出互斥组合。点击交集表中的组合编号或用编号过滤 `gene_hits.tsv`，可回查相应基因。位序按 `functional_coverage.tsv` 去掉并集行后的数据库顺序。`functional_types.tsv` 可核对每种基因类型的分母。参考统计中标为 review 的项目需回看原表、取样范围和算法约定。

## CDS 相位提示很多时

先看“CDS 相位复核”。`phase_summary.tsv` 统计的是每一段和前面各段的关系，一份转录本可以贡献多次核查。“相位记录方式”面板按转录本计数。点明细进入 `phase_sources.tsv`，再点具体模式的数字，可以查看该组内的转录本、序列名、坐标和原始相位冲突数。在 `transcripts.tsv` 中用 `phase_group` 与 `phase_pattern` 两列可以复现选择。分组编号只在当前评估内有效。

- 来源值取自 CDS 行第 2 列，保留大小写，最长 1,024 个字符。点号表示未注明。同一转录本含多种 CDS 来源时单列成混合组，来源留空但有分组编号。第 2 列的标签不能单独证明由哪种软件生成。
- 在链方向明确、相位齐全、区间可用且首段相位为 0 的多段模型中，以转录方向累计此前 CDS 长度 L。若累计了 4 个碱基，则到下个完整密码子还隔 2 个碱基，L 除以 3 的余数为 1。
- `phase_only` 为各后续段仅符合 (−L) mod 3，`remainder_only` 为各段仅符合 L mod 3。全零时两者相同，归入 `all_zero`。`neither` 表示两种算法都不能解释完整的相位序列。`excluded` 包含单段、首段非零、信息不全或区间冲突等情况。逐转录本查看具体原因。
- 这项比较用于识别记录习惯差异。软件保留原始相位，不以另一种模式抵消警告，也不据此判定基因模型错误。可对照同版本公开 CDS 或蛋白，核对输入版本、坐标、链和例外标记。

## 怎么复核 BUSCO

打开「导入外部评估报告」。同一侧可只选摘要、只选全表或同时选择。若同时选择，请使用同一次运行的输出。已用 [BUSCO 5.8.3](https://anaconda.org/bioconda/busco/files?version=5.8.3) 的真实文件复查，其他版本请先核对列名和统计口径。

1. 两份摘要各保留计算模式、谱系、标记总数与比例。两份全表还需标记 ID 集合完全相同。若已知谱系日期相冲突、缺失谱系或分母不同，将只展示各自结果。没有全表时，比例差使用外部报告的舍入值。有配对全表时，使用完整标记数的差除以标记总数再乘 100。
2. 在「总览 → 逐标记复核 → 明细」点击某个标记，精确查询两侧的命中。每个重复标记 D 在分母中只计一次。组装原始位置保留 BUSCO 的顺序，负链可能从大坐标写到小坐标。蛋白 ID 的命名取决于上传时的注释版本。
3. `busco_counts.tsv` 列出各类标记数，`busco_markers.tsv` 逐标记列出状态和命中行数，`busco_hits.tsv` 保留命中，`busco_transitions.tsv` 按组装状态为行、蛋白状态为列，`busco_changes.tsv` 只列变化。S 与 D 都属于完整匹配。F 和 M 分别表示片段化和未检出。`busco_stops.tsv` 仅在摘要提供相关信息时出现。完整标记内的终止密码子需要复核，不能据此直接修改标记类别。
4. 全表需原始 BUSCO 谱系与标记总数行、以 `# Busco id` 开头的制表符分隔表头，以及所有未检出的标记。组装输入带坐标，蛋白表不带坐标。每份全表解压后不超过 32 MiB，最多 5 万标记、20 万命中行，摘要不超过 2 MiB。转录本模式请使用摘要。

## 片段 N50 有少量差异时

检查 `split_sensitivity.tsv` 中的切分字符、门槛和端部空段。若切分位置相同，再比较 `fragments.tsv` 中每条片段的原始长度、短 N 数和扣除短 N 后的长度。主结果保留短 N。对照保持片段起止位置，扣除短 N 后去除零长项并重新排序。`.fai` 没有碱基信息，无法执行这项对照。

## 保存和重算

结果 ZIP 包含离线 HTML、可编辑 SVG、全量 TSV、`options.json`、`summary.json`、`manifest.json` 和说明。预览为精选子集，完整数据在表内。序列图最多显示最长 24 条，异常示例有限，计数见汇总表。`summary.json` 记录每个输入文件名、原始字节数和 SHA-256，`manifest.json` 记录结果文件的指纹。原始输入需自行保存。快照重开会检查清单和结构，不能证明数据出处或替代重算。分享结果前请检查文件名、来源说明和表中标识是否可公开。

源代码环境下可执行下列命令。请使用新目录或空目录。可选参数见 `--help`。第二条需配套的本机案例包。

```text
python -m phytoflow.genome_qc --assembly plant.fa.gz --annotation models.gff3.gz --functions functions.tsv --out qc
python -m phytoflow.genome_qc --reference --out tair
python -m phytoflow.genome_qc --verify qc/PhytoFlow_Genome_QC.zip
python -m phytoflow.genome_qc --assembly plant.fa.gz --annotation models.gff3.gz --functions functions.tsv --options qc/options.json --out rerun
```

## 资源与格式

FASTA 或索引文件的磁盘大小上限 32 GiB，注释 4 GiB，功能表 1 GiB。最多 30 万条序列、60 万个窗口和 500 万个特征，结果 ZIP 上限 768 MiB。达到解析上限前也可能耗尽本机内存。联合核查会临时占用约每碱基 1 字节磁盘，结束后关闭临时文件。大基因组可增大窗口、关闭边界检查或先只用 .fai 查看长度。缩小范围时同步裁剪配套文件，明确记录分母变化。

参考 [GFF3 规范](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md)、[NCBI 注释特例](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/file-formats/annotation-files/about-ncbi-gff3/)、[AGP 规范](https://www.ncbi.nlm.nih.gov/genbank/genome_agp_specification/)、[BUSCO 手册](https://busco.ezlab.org/busco_userguide.html)、[QUAST 手册](https://quast.sourceforge.net/docs/manual.html)、[Merqury QV 输出](https://github.com/marbl/merqury/blob/master/eval/qv.sh)和 [LAI 输出](https://github.com/oushujun/LTR_retriever/blob/master/bin/LAI_calc3.pl)。
