# 位点项目向导与读深提取 · Locus projects and BAM depth

## 先选项目，再核对材料

在「泛基因家族」选择核查、微共线性、单倍型或 SV，展开「材料与文件向导」。如果已有完整 ZIP，可沿用原上传入口。

1. 先选参考组装和材料。每份材料用独立的代码、材料名、物种、组装版本和注释版本。只有确认相同时才用首份材料的信息填补空格。代码以英文字母开头，只用英文字母、数字和下划线，最长 12 个字符。
2. 逐行填写目标，或切换为已有的 UTF-8 TSV。表头和示例可在「输入格式」核对。选择基因组与注释时可用原文件或 gzip 压缩文件。如果浏览器无法自动压缩，请先在本机将这两类文件分别压成 `.gz`。
3. 选「生成项目并在本机校验」。检查材料数、位点、警告、`project.json` 和各表前 10 行。预览只在本机进行，不会提交任务或把数据送到计算节点。项目 ZIP 上限 512 MiB，解压后的 ZIP 条目总计不超过 1 GiB。大型项目应先缩小到相关区域，并保留一致的序列名和坐标。
4. 核实后选「提交已校验项目」。应用复核同一个 ZIP 的 SHA-256。更改文件、材料、执行配置或分析参数后，重新预览。可在提交前保存输入 ZIP。只有确认数据获准传输时才选 SSH。

| 入口 | 所需输入 | 校验要点 |
| --- | --- | --- |
| 缺失位点核查 | 1–26 份 FASTA 与 GFF3、查询蛋白 FASTA、目标表 | 查询 ID 集合须一致。目标区间从 1 开始，包含两端。序列名、起点和终点同时留空会搜索全组装。 |
| 微共线性 | 2–26 份 GFF3、目标表、同源表 | 各材料共享至少一个目标家族。每个目标都要有同源群和 GFF3 基因记录，另列出周围基因的同源群。 |
| 单倍型与启动子 | 同一物种 2–128 份材料、参考代码、来源、编码序列表，或目标表与逐材料的 FASTA 和 GFF3 | 各位点要列齐所有材料，缺测用 `NA`。用基因和转录本 ID 明确异构体。参考和至少一个其他材料需有合格 CDS。可另加基序和表型。 |
| SV 交叉解析 | 参考组装名、来源、GFF3 与一份 VCF 或 BED | VCF 若声明 `##reference`，须精确匹配。目标基因可选，未限定时使用注释中的全部基因，最多 50,000 个。另传基因型需原文件没有样本列，表达表须能匹配材料与基因。 |

项目结构和表头详见[泛基因组与位点说明](PANGENOME.md)及[单倍型和结构变异说明](VARIANTS.md)。单表格式检查无法替代项目中的跨文件核对。

## 选择位点核查方式

默认 `tblastn` 保留原有流程。选 `miniprot` 可检查跨内含子的蛋白比对。选「双后端」会分别运行二者。选择执行环境、填写可信工具目录并运行「工具预检」。需要的工具缺失或版本不可核实时，任务会停止。可在已有的独立环境中按需安装，再执行 `miniprot --version` 或 `tblastn -version`。

- 覆盖比例与一致性阈值分别应用于两个后端，E 值只用于 BLAST。`miniprot` 输出的 [PAF 与 GFF3](https://lh3.github.io/miniprot/miniprot.html) 记录经查询 ID、链向和区间校验。原始比对坐标相对临时窗口，`miniprot_hits.tsv` 为原组装的 1 基闭区间。不同窗口分开搜索，避免强命中掩盖另一窗口的部分命中。
- 完整未注释候选要求全长查询、起始和终止密码子、相容的 CDS 相位，以及按原序列重建的完整阅读框。移码、内部终止或假基因注释只支持候选。候选和单纯未命中均不自动赋予拷贝数。达到命中上限时保留待复核状态。
- 双后端先看 `absence_comparison.tsv`，其中两者的分类相邻。用 `tblastn_review.tsv`、`miniprot_review.tsv` 追查分歧。分类或位置矛盾时，`review.tsv` 不继承任一方的坐标或分数，状态保留未知或冲突。同一判定的公共比对指标来自 miniprot。只有符合原有独立缺失证据规则且两侧均未命中的区间才可能在双后端得到可靠缺失。单独的 miniprot 未命中保留未知。
- 在「核查结果 → 位点工作台」导入校验过的 `loci.tsv`。仍需结合组装质量、同源关系和独立证据解释结果。

## 从 BAM 到剂量表

在「泛基因家族」展开「从比对文件提取目标读深」。同一项目使用相同组装和坐标系。提供每份材料的来源和坐标排序 BAM，匹配一个 BAI 或 CSI。可批量选择 `sample.bam` 与 `sample.bam.bai`、`sample.bai` 或相应的 CSI。核对按文件名建议的材料名。最多 200 份，BAM 与索引合计限 16 GiB。若同一材料有多个测序批次，先在上游核对样本身份并准备一个一致的 BAM。

两份区间文件使用制表符和 **0 基半开区间**，允许省略表头，每表最多 12 MiB。区间须满足 `0 ≤ start < end ≤ 序列长度`。目标表的末三列按下列业务标识解释，不能填写 BED6 的评分或链向。

```tsv
chrom	start	end	locus_id	gene_id	subgenome
```

参考表使用 `chrom`、`start`、`end` 三列。请选择独立、具有代表性的基线区域，避开目标、异常重复和低可比对片段。预检核对 BAM 文件头、参考名称及长度、可用的 M5 摘要、索引类型与序列数、坐标和资源。正式提交后还会运行 `samtools quickcheck` 并重建临时索引确认排序。若索引字节不同，会比较两份索引在全部计算窗口上的深度和。该检查仅说明本次窗口上的一致性，不能替代全文件质量审查。

| 引擎 | CIGAR D | CIGAR N | 双端重叠 |
| --- | --- | --- | --- |
| [samtools bedcov -j](https://www.htslib.org/doc/samtools-bedcov.html) | 跳过 | 跳过 | 分别计数 |
| [bedtools coverage -hist -split](https://bedtools.readthedocs.io/en/latest/content/tools/coverage.html) | 计入 | 跳过 | 分别计数 |
| [mosdepth --by](https://github.com/brentp/mosdepth) | 跳过 | 跳过 | 校正重叠 |

三者均需要 samtools。排除标志掩码 `3844` 对应未比对、次要比对、质控失败、标记重复和补充比对。以上差异可导致同一 BAM 的测量值不同。跨材料比较时，请固定引擎、比对方法和过滤方式。不要把不同引擎的结果平均为一次测量。

同一目标内重叠区间取并集。基线区间也合并重叠。深度和除以相应并集的总碱基数得到 `mean_depth` 和 `reference_depth`。`depth_ratio` 为二者之比，`log2_ratio` 为以 2 为底的对数。基线深度必须为正。实测零深度保留 0，比值为 0，对数为 `NA`。缺失输出会阻止导入。

先「校验输入与环境」，再「开始提取」。SSH 预检只传程序，正式提交才传材料、区间、BAM 与索引。每次最多 8 线程，并遵守节点的上限、负载和并发约束。完成后预览前 10 行、下载 `depth.tsv` 或导入下方剂量表。导入只更新深度表，若已有深度表会先询问。核对其他表的 `accession`、`locus_id`、`gene_id` 和亚基因组后再计算。深度提取不自动推断整数拷贝数，涉及倍性、可比对性或同源拷贝时要另行验证。

保留原始 BAM、索引、输入和审计 ZIP。ZIP 包含区间、样本与文件摘要、命令、版本、日志、窗口深度及汇总，不归档原始 BAM 和原索引。mosdepth 可能附带新生成的区间结果索引。分享前检查数据许可、样本信息与工具路径。

## English quick guide

Open **Pan-family**, select a locus workflow and expand **Project wizard**. Enter assembly identities, attach files and fill target rows or select a UTF-8 TSV. The wizard accepts raw or gzipped genome and annotation files. **Build and check locally** verifies IDs and coordinates without invoking an analysis backend. Review the project, up to ten rows per table and warnings. Save the ZIP if needed. **Submit checked project** binds the same ZIP to its SHA-256. Editing inputs or settings clears that preview. Legacy ZIP and compact-table entry points remain available.

- **Locus review** uses 1–26 assemblies with matched GFF3, FASTA, query proteins and targets. Use 1-based inclusive windows or three missing coordinates for a genome search. Keep `tblastn` as default, choose splice-aware `miniprot` or compare both. Sequence coverage and identity are assessed separately. Only BLAST uses the E-value. Inspect `absence_comparison.tsv` and the two original reviews. A hit alone cannot resolve dosage. An intact unannotated model requires an independently reconstructed reading frame. A missed alignment alone stays unknown. Dual mode additionally requires both searches to miss before the existing independent deletion criteria can establish a supported absence.
- **Micro-synteny** uses GFF3s from at least two materials, target families and a homolog map that includes every target and its neighbors. **Haplotypes** accept 2–128 accessions of one species. Choose a reference and supply per-accession sequence rows or transcript IDs with matched genomes and annotations. **SV** uses a GFF3 and VCF or BED on the same reference, with optional target, genotype and expression tables. See the [variant guide](VARIANTS.md) for full headers.
- **Measure target depth** accepts up to 200 coordinate-sorted BAMs and their BAI or CSI indexes on one assembly, 16 GiB combined. Supply tab-separated, zero-based half-open target windows (`chrom, start, end, locus_id, gene_id, subgenome`) and disjoint reference regions (`chrom, start, end`), up to 12 MiB per table. Preflight checks local references, interval bounds, tools and resources. SSH preflight sends code only. Explicit submission transfers inputs and rechecks sort order and indexes. Keep the original files locally.
- All depth engines require samtools. Unmapped, secondary, QC-failed, duplicate and supplementary alignments are excluded. With these settings samtools and mosdepth skip CIGAR D and N. Bedtools counts D and skips N. Samtools and bedtools count overlapping mates separately. Mosdepth corrects eligible mate overlaps. Use one engine consistently. Depth is length-weighted over interval unions. A zero target mean has ratio 0 and log₂ ratio `NA`. Nonpositive baseline depth blocks the run.
- Review or download `depth.tsv`, then import it into dosage analysis. Match sample, locus, gene and subgenome IDs. Copy number requires separate interpretation. Only verified, completed runs can be imported. Preserve the audit ZIP, which includes original alignment hashes, interval tables, window measurements, commands and versions. Original BAMs and their indexes remain outside the result ZIP. Check paths and sample permissions before sharing.
