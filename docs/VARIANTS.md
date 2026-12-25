# 单倍型、启动子与结构变异 · Haplotypes, promoters and structural variants

已有组装和染色体配对表时，先读[双组装变异比较](SYRI_PAIR.md)。默认排除未经筛选评估的事件。变更筛选条件后须重新复核项目。

适用于 0.9.5a1。English instructions follow the Chinese guide.

## 选择入口

使用[材料与文件向导](LOCUS_PROJECTS.md)可直接录入每份材料的组装与注释版本、选择文件并在本机预览。基因组提取模式会按指定基因及转录本检查对应关系。

| 目的 | 操作 | 先核实 |
| --- | --- | --- |
| 比较编码与上游序列 | 「泛基因家族」→「单倍型与启动子」 | 同一物种、对应锚定位点、转录方向与定相状态 |
| 核对已有结构变异 | 「泛基因组」→「结构变异 × 基因与表达」 | 参考组装、染色体名和断点约定一致 |
| 检查文件 | 在「输入格式」选择相应表或变异文件 | 单文件检查只验证格式。项目运行还会联查材料、注释和坐标 |

从文件生成本地项目，或直接上传 ZIP。项目文件平放在根目录，使用 UTF-8。TSV 首行是字段名，每个单元格非空，未知量用 `NA`。下文表头用制表符分隔，方括号表示可选列，实际文件去掉括号。项目 ZIP 上限 512 MiB，内部条目总计最多 1 GiB，单份附表最多 48 MiB。输入规范与格式检查器共享 [schema.json](../phytoflow/comparative/schema.json)。

## 单倍型与启动子

每个位点、每份材料只能指定一条已解析的编码等位序列。请先用同源、树和邻域证据确认位点对应关系。多倍体应分开处理已确认的同源拷贝。未定相的杂合序列、多个候选转录本、拷贝数和二元 PAV 都不能直接用于此处的分型。程序不推断定相。

1. 若组装与注释版本说明可共用，选择「从单个文件建立本地项目」中的序列表和参考代码。代码也作为材料名。需要独立版本、正式材料名或自动提取时用完整项目。
2. 在项目的 `project.json` 中写入 `format`（`phytoflow.haplotype/1`）、`reference`（有效材料代码）、`source`（可核对的来源）和 `species` 数组。每个对象含 `code`、`species`、`accession`、`assembly_version`、`annotation_version`。材料代码以字母开头，总长 1–12 个 ASCII 字母、数字或下划线。物种名统一，代码和材料名各自唯一。
3. 项目内放入下列两类输入之一。每个位点须列出所有材料。缺测时基因与转录本同时填 `NA`。序列表中对应序列也填 `NA`。不要把同一材料的基因或转录本分配给多个位点。

```text
sequences.tsv
code	locus_id	gene_id	transcript_id	cds	[protein]	[promoter]

targets.tsv
code	locus_id	gene_id	transcript_id
```

- `sequences.tsv` 给出转录方向的未比对 CDS，最长 30,003 bp。蛋白列可选，提供时须与翻译一致。上游区为紧靠基因、按转录方向排列的最多 2,000 bp。选择 1,000–2,000 bp 的窗口，截取离基因最近的碱基。
- `targets.tsv` 需要每个材料的 `code.fna.gz` 和 `code.gff.gz`。将文件名中的 `code` 替换成实际代码。按精确 GFF3 ID 指定基因和转录本。检查链向、父子关系、外显子编码片段与相位。负链反向互补。上游使用注释基因边界，紧邻碱基为 −1。
- 支持 2–128 份材料、1–50 个位点、共不超过 2,000 行，每个位点可用 CDS 总计最多 1 Mb。标准遗传密码，要求 ATG 起始、整密码子且无歧义和内部终止。末端终止子另记。参考及至少另一份材料需通过质控。缺测及不完整模型见 `hap_members.tsv`。同一材料编码质控失败时，上游也排除。

### 启动运行

选择已装有 MAFFT 和 PAL2NAL 的环境。在 Ubuntu 中可使用 `sudo apt install mafft pal2nal`，核对 `mafft --version` 和 `command -v pal2nal.pl`。Windows 可选 WSL，需 Ubuntu-22.04 和 Python 3.10 以上。在工具预检中核对这两项。缺失或版本不能确认时会阻断任务。选择异机执行时，先确认数据处理权限。执行程序会接收临时编号和所选 CDS、蛋白及完整上游序列。基因组原件、材料名、基序表和表型表留在本机。

MAFFT 单线程对齐蛋白，PAL2NAL 回译密码子，结果必须重建每条输入且与蛋白比对逐列一致。完整启动子至少两份时单独做核酸比对，无需提供基序表。

### 可选附表

```text
motifs.tsv
motif_id	consensus	source

traits.tsv
code	trait	unit	value	source
```

- 只扫描使用者提供的 DNA IUPAC 定义。每条 4–40 bp，至少三个字符不是 N，附可查的 URL、DOI 或 PMID，最多 64 条。软件检查来源格式，实际出处和适用性须人工核实。允许重叠命中，双链同位置合并。用同一基序、比对列集合及链向匹配参考。只给出序列候选。缺测、截短或有歧义的上游不报零。可比位点数、命中及相对变化见 `motif_comparison.tsv` 和 `motif_sites.tsv`。
- 每个材料每个性状或表达指标只能有一个独立观测。各指标分别统一单位与来源，最多 30 项。多处理应以不同指标名区分。按编码单倍型分组。全组 Kruskal–Wallis 要求至少两组且每组至少两份材料。两两 Mann–Whitney 要求所比两组各至少两份。总数分别不超过 8、12 时做精确置换，保留并列秩。其余用卡方和带并列秩、连续性校正的正态近似。全组与两两检验各自在项目内对有效 P 值做 BH 校正。恒定值或样本不足只描述。结果见 `hap_phenotypes.tsv`、`hap_kw.tsv`、`hap_mw.tsv`，没有控制群体结构。

### 阅读变异结果

- `Hap`、`Prot`、`Up` 分别表示精确相同的编码 DNA、蛋白和上游序列组。按频数降序、同频按序列排序，编号仅在当前位点内有意义。`hap_frequencies.tsv`、`promoter_frequencies.tsv` 以各自可用材料数为分母。末端终止子不参加分组。
- `coding_changes.tsv` 逐材料相对参考报告 SNP 和连续整密码子插缺。同一密码子多碱基变化按完整密码子比较氨基酸。`promoter_changes.tsv` 的负坐标相对基因，`before_offset` 表示插入位置后方的碱基坐标，0 为基因边界。`window_edge` 可能由截窗造成。插缺方向仅针对指定参考。参考上游缺失时仍可对齐其他材料，方向性差异留空。
- `hap_markers.tsv` 和 `promoter_markers.tsv` 按 `code_order` 记录所有变异列。比对列从 1 开始。`reference_after` 是空位前的参考碱基数。从上游窗口起点或 CDS 起点分别计数。横线是比对空位。不可用的材料不拼入等位矩阵。
- `hap_diversity.tsv` 与 `promoter_diversity.tsv` 只保留所有参与序列都为 A/C/G/T 的列。π 是成对差异均值除以共同可比长度，最少两份。每个多等位列计一个分离位点。Tajima’s D 按同一掩膜计算，至少四份材料、存在分离位点且方差大于零。`NA` 配有原因。小面板、非随机抽样和群体结构会影响解释，不能据此推断选择。

## 结构变异与基因区域

本机流式读取已有事件。请先将上游工具的结果整理到同一线性参考。图路径名、另一份组装的坐标和原始断点描述不能直接替用。软件不检出新变异，也不做坐标转换。变异源和 GFF3 使用相同的序列名称。`project.json` 含 `format`（`phytoflow.sv/1`）、`assembly`（组装标识）与 `source`（上游来源）。VCF 声明 `##reference` 时，两处组装标识须完全相同。

放入 `annotation.gff3` 及 `variants.vcf` 或 `variants.bed`，可追加 `.gz`。可选 `targets.tsv`、`expression.tsv` 和 `genotypes.tsv`。有样本列的 VCF 直接读取 GT，不能再附基因型表。

```text
variants.bed
chrom	start	end	svtype	[variant_id	[chrom2	start2	[length]]]

targets.tsv
gene_id	[family]

genotypes.tsv
variant_id	accession	gt	source

expression.tsv
accession	gene_id	sample_id	tissue	condition	unit	value	source
```

### 变异坐标与过滤

- 扩展 BED 必须按上面的列顺序，允许 4、5、7、8 列。区域用 0 基半开区间。INS 用相同起止点表示切点，第 6、7 列填点号，第 8 列填写实际插入长度。TRA 第一个位置占 1 bp，第二位置的 `start2` 从 0 开始。其余类型用参考跨度表示长度。可省略表头。省略第 5 列或填点号时，系统按文件行号生成 `bed_N`，从 1 计数，包含表头和注释行。文件重排后行号可能改变。跨表联查请使用稳定、唯一的变异 ID。
- VCF 4.x 只接受单一 ALT，请在上游拆分多等位并正确重编码 GT。符号型 DEL、DUP、INV 按左锚点之后的 `POS+1` 至 `END`（含）解释，可用一致的绝对 `SVLEN` 推算末端。输出的 `start0` 和 `end0` 用 0 基半开区间。字面量插缺先除去共有前后缀。INS 在 POS 之后。只有切点严格落在区域内部才算命中，参考覆盖长度为 0。只触及边界时另记，不做表达检验。
- TRA 只核对两处断点，不填跨度。符号记录给出 `CHR2` 和 1 基 `POS2`（或 `END`）。跨染色体 BND 推荐提供互指的 `MATEID`，按第一条 ID 合并，核对配对坐标与两个基因型。无配对 ID 时只交一个明确的合并事件。普通染色体内 BND 不推断类型。带不确定区间、无法解释或不符合条件的事件记录在 `sv_excluded.tsv`。
- 默认长度至少 50 bp，TRA 除外。未知长度的 INS 只有门槛为 1 时才能保留。VCF 默认要求 `PASS`。点号表示未评估，必须主动选择才纳入。更换项目后重新核对。没有合格事件时只返回诊断包。

### 数量、富集和表达

1. 按 GFF3 精确基因 ID 选择目标，默认全部。基因体按注释范围，启动子为上游 1,000–2,000 bp。外侧上游从启动子之外开始，下游从基因外开始，默认各 2,000 bp。设为 0 关闭两侧。方向不明时不推断上下游。按 `##sequence-region` 裁剪。外显子和各转录本相邻外显子间的内含子分别取并集，可能交叠。缺少完整转录本外显子信息时两类均记为未知。基因与区域明细表为 1 基闭区间。
2. `sv_counts.tsv` 和 `sv_lengths.tsv` 统计整体类型和长度，未知长度单列。`sv_variants.tsv` 逐事件，`sv_genes.tsv` 逐基因，`sv_hits.tsv` 逐事件与基因对。`sv_features.tsv` 区分空区间和无法评估。附家族列时另出 `sv_families.tsv`，每个家族内按区域去重计事件，并给出可评估基因数。不同区域、基因与家族可共享同一事件。
3. `sv_enrichment.tsv` 逐类型和区域统计命中目标基因并集的独立事件数。只有确认变异和目标基因未按彼此重叠进行选择，且注释的 `##sequence-region` 从 1 开始并覆盖完整染色体，才进行单侧富集检验。多个家族共用一个目标集合。针对单个家族推断时请预先限定该家族并考虑跨项目多重比较。每次将同一染色体的事件按一个共同偏移量循环平移，保留事件长度与相对间距。跨染色体断点分别随所在染色体平移。偏移量来自 PCG64，默认种子 731，见 `sv_shifts.tsv`。P 值为 999 次中不小于观察数的次数加 1 后除以 1,000。对所有有效类型与区域组合整体做 BH 校正。随机均值为零时倍数为 NA。该模型假设染色体上的位置可交换。组装缺口、可检测性与取样偏倚均可影响结果。
4. `sv_samples.tsv` 记录表达和基因型配对。只用完整双等位 GT。至少一个 ALT 为携带，全部为 0 为参考型。样本 FT 不通过、已知零深度、GT 部分或全部缺失、未报告、低于设定的 GQ / DP 或开启阈值却没有相应字段均记为未知。阈值只适用于自带样本的 VCF。外置基因型必须注明来源。没有基因型的项目只能做区域分析。
5. 表达量使用 TPM、CPM 或 `normalized_count`。按基因、组织、条件、单位、来源分层。每个材料在层内先对可用测量取均值。在 `sv_tests.tsv` 中，左侧为携带，右侧为明确参考。每组至少三份独立材料。合计不超过 12 份时穷举双侧 Mann–Whitney 置换，更多时采用带并列与连续性校正的正态近似。有效检验在整个项目内做 BH 校正。关联不代表因果。另行检查群体结构、批次、组织、处理与取样时间。

上限为 250,000 条输入记录、5,000 个 VCF 样本、50,000 个目标基因和 250,000 对事件与基因记录。每份表达表和外置基因型表最多 350,000 行。最多保留 30,000 个表达比较、500,000 个样本配对。事件涉及超过 4,096 条序列时不做平移检验。

## 保存与再分析

点图中标记或聚焦后按回车查看细节。SVG 保存当前页，工坊接收当前图的可用数据。基因轨道转为当前页区域计数。分布图不自动重复统计。基因预览最多 500 个有记录的基因，每基因 200 个事件、30 个完整比较和 30,000 个观测。完整 TSV 不按预览截断。

下载任务 ZIP 保存输入与校验值、参数、版本、日志和全量结果。命令逐条记录在 `commands.json`（外部工具任务）。工坊导出的绘图 ZIP 只供图形重绘。分享前检查材料权限、原始序列、表型、命令与本机路径。

## English guide

Open **Pan-families → Haplotypes & promoters** or **Pan-genomes → Structural variants × genes & expression**. Use the local project builder or upload a flat ZIP. The tab-separated headers above use brackets for optional fields. Remove the brackets in actual UTF-8 files. No empty cells. Use `NA` for missing observations. Check files with Input formats before submission. Project validation also checks joins, coordinates and limits. See the [shared schema](../phytoflow/comparative/schema.json). Limits are 512 MiB per ZIP, 1 GiB across its entries and 48 MiB per TSV.

### Resolved alleles

Use one verified coding allele per accession and anchored locus. Review homology and neighborhood evidence first. Keep distinct homeologs separate. Phasing, inference of unobserved copies and genotyping from reads are outside this workflow.

- With shared versions, build a project from `sequences.tsv`. The code is also used as the accession name. For separate accession names or versions, supply `project.json` with `format` set to `phytoflow.haplotype/1`, the `reference` code, a traceable `source` and a `species` array. Each entry needs `code`, `species`, `accession`, `assembly_version` and `annotation_version`. Use distinct codes and accession names within one species. Codes start with an ASCII letter and use up to 12 letters, digits or underscores.
- Use either `sequences.tsv` or `targets.tsv` with each accession’s `<code>.fna.gz` and `<code>.gff.gz`. Supply every accession for every locus. If absent from the input model use NA for both gene and transcript and the sequence fields. Gene and transcript IDs must match GFF3 exactly and be unique within the accession. Genomic extraction checks parentage, strand, CDS order and phase. Limits are 2–128 accessions, 1–50 loci, 2,000 rows and 1 Mb of eligible coding DNA per locus.
- Provide unaligned CDS in transcription orientation (≤30,003 bp), optionally a matching protein and the immediately upstream sequence (≤2,000 bp). Select 1,000–2,000 bp closest to the annotated gene boundary. The nearest base is −1. The standard genetic code, ATG start, complete unambiguous codons and no internal stops are required. A terminal stop is recorded separately. Review QC and excluded alleles in `hap_members.tsv`. The reference and at least one other accession must be eligible.
- Select a backend with Python ≥3.10, MAFFT and PAL2NAL. On Windows the WSL option uses Ubuntu-22.04. On Ubuntu try `sudo apt install mafft pal2nal`, check `mafft --version` and `command -v pal2nal.pl`, then run Tool Preflight. The worker receives temporary aliases and the nominated CDS, protein and available complete upstream sequences. Check permissions before choosing an external machine. Source genomes, motif definitions and traits stay local. Missing tools stop the run.
- MAFFT aligns proteins on one thread. PAL2NAL projects codons. Returned alignments must reconstruct the sequence inputs and preserve translation. At least two complete upstream sequences from eligible coding alleles trigger a separate nucleotide alignment even without motifs. Each of `Hap`, `Prot` and `Up` denotes an exact sequence group within a locus, ordered by descending frequency then sequence. Terminal stops are excluded. Frequency denominators count eligible accessions for each sequence type.
- `coding_changes.tsv` gives per-accession SNPs and contiguous in-frame indels relative to the nominated reference. Multiple substitutions in one codon share a whole-codon effect. Inspect `promoter_changes.tsv` for upstream offsets. `before_offset` identifies the base after an insertion cut, with 0 at the gene boundary. Treat `window_edge` gaps as potentially censored. Without a reference promoter, only unpolarized columns can be interpreted. The two marker tables use one-based alignment columns and `code_order`. `reference_after` counts preceding ungapped reference bases from the window or CDS start. A dash denotes an alignment gap.
- Both diversity tables exclude columns unless all eligible sequences have A/C/G/T. With at least two usable sequences, π is the mean number of pairwise differences divided by the shared callable length. A multiallelic column counts as one segregating site. Tajima’s D also needs at least four accessions, a segregating site and positive variance. Inspect undefined states. Small, ascertained or structured panels cannot support selection claims from this summary.
- Optional `motifs.tsv` accepts up to 64 IUPAC DNA definitions of 4–40 bp, at least three characters other than N and a URL, DOI or PMID per record. Review the source yourself. The program checks its format. Both strands and overlapping sites are scanned. Coincident hits are collapsed. Sharing requires the same motif, strand and complete alignment footprint. Truncated or ambiguous promoters remain unassessed. Sequence candidates alone cannot establish regulation.
- Optional `traits.tsv` takes one measurement or NA per accession and trait, with one source and unit per trait and up to 30 traits. Separate conditions by trait name. The coding haplotypes define groups. Kruskal–Wallis requires ≥2 groups with ≥2 observations each. Each Mann–Whitney comparison requires ≥2 observations on both sides. Exact permutation is used up to totals of 8 and 12 respectively, retaining ties. Larger comparisons use chi-square and tie- and continuity-corrected normal approximations. Apply BH separately to the two families of defined tests across loci and traits. Constant or undersized groups have descriptive statistics only. No population adjustment is made.

### Supplied structural variants

Use a common linear reference. Normalize graph paths or coordinates in the upstream tool first. Inputs are `project.json` (`format` set to `phytoflow.sv/1`, `assembly` and `source`), `annotation.gff3`, and either `variants.bed` or `variants.vcf`. GFF3, VCF and BED can be gzipped. If present, `##reference` must equal `assembly`. Optional `targets.tsv` restricts genes by exact IDs and can add family labels. Computation is local.

1. Extended BED uses 4, 5, 7 or 8 ordered columns as shown above and zero-based half-open coordinates. Use equal endpoints for INS with dots in fields 6 and 7 and its actual length in field 8. Use a one-base first TRA locus and zero-based `start2`. Optional headers must match the schema. If field 5 is omitted or a dot, the ID is `bed_N` from the one-based file line number, counting header and comment lines. Reordering can change these IDs. Use stable unique IDs for joins.
2. VCF 4.x requires one ALT. Split multiallelic calls and recode GT upstream. Symbolic DEL, DUP and INV use one-based POS+1 through END inclusive or a consistent absolute SVLEN. Literal indels are trimmed of common padding. An insertion is a cut after POS with zero reference bases. Only interior cuts hit a region. Edge-only contacts are retained separately. TRA uses two point loci and has no measured length. Supply CHR2 and one-based POS2 or END for symbolic TRA. For interchromosomal breakends, use reciprocal MATEIDs or one collapsed record. A pair uses the first ID and checks both calls. Inspect `sv_excluded.tsv` for unresolved alleles, uncertain breakpoints, filters and other exclusions.
3. Minimum length defaults to 50 bp except TRA. An insertion of unknown length requires the minimum of 1. Only PASS is accepted by default. Explicitly opt into unassessed dot filters for the current project. If no events qualify, inspect the diagnostic ZIP.
4. Feature coordinates are one-based inclusive. Gene bodies follow the annotation. The outer upstream flank begins beyond the promoter. The downstream flank begins outside the gene. Each defaults to 2,000 bp and can be disabled with zero. Declared sequence bounds clip intervals. Missing strand prevents orientation. Exons and within-transcript introns have separate unions and can overlap across isoforms. Incomplete exon annotation gives unknown values. Review counts and size bins, event and gene tables, region definitions, pairwise hits and optional family totals. Each family counts distinct events and reports assessed gene denominators.
5. The enrichment table counts distinct events hitting the union of assessed target intervals per type and region. Multiple families form one target set. To test a particular family, prespecify it and account for comparisons across projects. Enable inference only when variants and targets were selected independently of their overlap and GFF3 `##sequence-region` covers complete chromosomes from 1. Each of 999 circular shifts moves all events on a chromosome by a common offset, preserving lengths and spacing. Breakends follow their respective chromosomes. Offsets use PCG64 with default seed 731 and are saved in `sv_shifts.tsv`. The one-sided P value is one plus the number of null counts at least as large as observed, divided by 1,000. BH covers defined type–region tests together. Zero simulated mean gives undefined fold. Chromosome-wide exchangeability may fail with assembly gaps, accessibility bias or ascertainment.
6. Supply `expression.tsv` with TPM, CPM or normalized_count and use GT-bearing VCF or an external `genotypes.tsv` with a site-only input. An explicit complete biallelic GT carrying ALT is compared with a called all-zero GT. Missing, partial, filtered, zero-depth and omitted calls stay unknown. Positive DP or GQ thresholds require VCF fields meeting the corresponding limits. Expression replicates are averaged within accession, gene, tissue, condition, unit and source. The left group is carrier and the right is called reference. Two-sided Mann–Whitney needs three accessions per group. Use exact permutations through 12 total and a tie- and continuity-corrected approximation above that. BH covers all defined expression tests. Interpret associations as exploratory. Check population structure, batches, timing and tissue.
7. Limits are 250,000 input records, 5,000 VCF samples, 50,000 target genes, 250,000 event–gene contacts, 350,000 rows per auxiliary genotype or expression file, 30,000 expression comparisons and 500,000 sample pairs. The shift test is unavailable above 4,096 event contigs.

### Export

Select a mark or focus it and press Enter for details. The SVG is the current page. Studio receives the displayed data, using region counts for the interval view. Gene previews cover up to 500 genes with contacts and up to 200 events, 30 complete comparisons and 30,000 observations per gene. The full tables are in the job ZIP with inputs, parameters, versions, logs, fingerprints and applicable tool commands. A Studio ZIP replays the plot only. Inspect sequences, traits, paths and permissions before sharing.
