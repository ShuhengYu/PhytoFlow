# 泛基因组与泛基因家族 · Pangenome and pan-family analysis

只有组装与注释时，先读[组装与注释建表](PAN_PREP.md)。导入前分清代表基因计数、二元存在和未知格。比较一对染色体级组装请见[双组装变异比较](SYRI_PAIR.md)。

[单倍型、启动子与外部结构变异的项目格式和统计口径 · Alleles, promoters and SV projects](VARIANTS.md)

适用 0.9.5a1。先用界面的「输入格式」核对表头和标识，再分析并保存完整结果 ZIP。文件使用 UTF-8，附表用制表符分隔。没有配套案例包也可以导入自己的表和项目。下列代码块只说明文件结构。

## 从同源群矩阵开始

1. 打开「泛基因组」，导入首列为同源群 ID、其余列为材料的矩阵，末列可为 `Total`。逐行指定要排除的外类群，按需限定同源群。主表最多 150,000 行，最多 600 万个单元格，保留 2–200 份内群材料。整个分析请求含附表和参数，编码为 JSON 后上限 24 MiB。
2. 指定矩阵含义。存在 / 缺失只能是 `0`、`1` 或 `NA`。拷贝表需独立的非负整数计数。保留测得的零，用 `NA` 记录未知。全为 0、1 的表即使标为拷贝数也不进入 CAFE5。表达量及注释成员数不能证明 DNA 剂量。
3. 勾选需要的进阶分析。内群有缺测的行记为 `uncertain`，完整全零行记为 `absent`。两者都不参加拟合、排序和分层统计。其余按全体检出、仅一份检出、检出比例达到门槛、其余共享的顺序互斥划分为 `core`、`private`、`soft`、`shared`。门槛大于 0.5 且不超过 1。`analysis_scope.tsv` 给出删除数。
4. 点击分析，在图表上方切换视图。导出 ZIP 保存输入、SHA-256、筛选与方法参数、全量计算表。用「恢复」重新计算。单独保存 SVG 时导出当前视图。工坊可调整排版，转入对象以提示为准。

### 累计与新增同源群

至少 4 份内群材料。对有 k 份检出的群，N 份材料无放回排列时，第 n 份首次检出的概率为 `C(N−n,k−1)/C(N,k)`。分别拟合精确期望与固定种子下多次随机排列的均值。原尺度最小二乘拟合累计量 `N(n) = κ n^γ`（从 n=1 起，0 ≤ γ ≤ 1）和新增量 `ΔN(n) = κd n^(−α)`（从 n=2 起，α ≥ 0）。

`heaps_curve.tsv` 和 `heaps_fit.tsv` 给出曲线、残差平方和、R²、拟合参数及重抽样区间。γ > 0 或 α ≤ 1 分别指向开放，反之指向闭合。平坦曲线的 R²、不可估计的参数保留 `NA`。累计增长在有限样本下很常见。两个模型方向不一致、区间跨界或新增量退化时，避免对总体下结论。排列数 10–500，重抽样 20–1,000，默认种子 731。95% 百分位区间对精确曲线重抽同源群，对排列均值重抽排列，后者只反映蒙特卡洛误差。两者都未重抽新材料。

### 材料结构、内容树和互斥交集

Jaccard 使用检出状态，Bray–Curtis 要求有多拷贝观测。PCA 对材料 × 同源群矩阵逐列中心化，保留原尺度。PCoA 对距离平方双中心化，保留负特征值，贡献率以正特征值之和为分母。可用正轴不足两条时不画二维图。内容树使用 UPGMA 或无根 NJ，示意图按拓扑对齐，Newick 保留估计枝长与负值。基因内容树不能代替物种树。

`distance.tsv`、`ordination.tsv`、`eigenvalues.tsv`、`tree.nwk` 和 `intersections.tsv` 记录全量结果。交集位串按距离表的原始材料顺序读取，1 表示检出。前 N 项在页内显示，工坊最多绘制前 30 项，其侧栏统计只覆盖转入组合。得分图直接绘制两条已算得分轴，距离热图沿用树的叶序。密集图可稀疏标出轴标签，所有距离仍绘出。

### 附表与分层推断

| 附表 | 必填列 | 规则 |
| --- | --- | --- |
| 特征 | `group_id` 或 `gene_id`，随后 1–24 列数值 | 每个 ID 一行，可用 `length_bp`、`cds_bp`、`exon_count`、`expression_mean`、`ka_ks` 等 |
| GO / KEGG | `group_id` 或 `gene_id`、`term_id`、`term_name`、`ontology` | 一行一个 ID 与一个条目。来源为 GO、GO_BP、GO_CC、GO_MF 或 KEGG，保留条目版本 |
| 映射 | `gene_id`、`group_id` | 每个基因唯一归属。没有映射时直接按完整 ID 与同源群匹配 |

先看 `attachment_matches.tsv` 的匹配和排除原因。同一群内多个基因按每个指标的可用值取中位数，注释取并集。总体 Kruskal–Wallis 与双侧 Mann–Whitney 分别在可检验的总体项、全部两两项内做 BH 校正。总样本量 ≤8、两组总量 ≤12 时分别使用精确置换，否则用渐近法。缺少对照或全体同值时检验留空。结果见 `features_by_group.tsv`、`features_summary.tsv`、`feature_tests.tsv`。

GO 去掉三个根条目，GO 和 KEGG 各以有本库有效注释的合格群为背景。背景 ≥5,000 时条目规模限定 5–1,500。同一数据库、同一层的单侧超几何检验含符合条件的零命中条目，一起做 BH。预览最多 20 个有命中的条目，显示不等于显著。检查 `enrichment_summary.tsv` 与 `enrichment.tsv`。同一参考物种的注释覆盖、基因间连锁、样本结构和重复注释都会影响解释。

## 种内材料与位点证据

在「基因家族分析」选择流程。家族项目沿用 [联合分析格式](COMPARATIVE.md)。`cross_species` 是默认种间模式，至少两个物种。选择 `within_species` 时提供同一物种至少两份不同材料，版本差异不能代替材料差异。每份组装的 `species`、`accession`、`assembly_version`、`annotation_version` 组合必须唯一。若项目声明 `family_mode`，它必须与界面一致。`assembly_scope.tsv` 记录模式。互惠命中、相似性或共线性提供同源候选，种内等位和复制关系、种间直系和旁系关系仍需核查。

### 任意亚基因组的份额

在「泛基因家族」导入 `expression`，需要剂量时另加 `depth`。两表用 `accession, locus_id, gene_id` 精确对应，同一基因的亚基因组标签须一致。可按希望的顺序声明逗号分隔的 2–32 个标签，如 `A,B,D`。自动模式只能识别实际出现的标签，整列缺失时应显式声明。

同一材料、位点、样本、代次、品系、组织、处理及单位内，每侧须有一个成员。TPM 和 CPM 分开。表达量和有来源的整数剂量分别按各自完整、正的合计计算份额。某一侧缺失或重复时，相应比较保留 `incomplete_or_ambiguous`。总量为零的份额保留 `NA`。`share_difference_i` 等于表达份额减剂量份额。两侧时另有表达份额之差和 `log2(sub1/sub2)`，任一表达为零不计算对数比。没有独立剂量信息时只解读表达份额。保留输入、处理条件、单位和来源，避免把多个转录本当成独立拷贝。

### 位点项目 ZIP

可用[材料与文件向导](LOCUS_PROJECTS.md)填写材料、选择文件、预览并提交以下项目。在「泛基因家族」还可从排序 BAM 和独立基线 BED 提取读深，再导入剂量分析。

项目根目录直接放置 `project.json`、`targets.tsv` 和每份材料的 `<code>.gff.gz`。两个流程的文件不可混用。以下为结构说明，替换括号内的标识和版本。材料代码以英文字母开头，仅含字母、数字及下划线，最长 12 个字符。代码和材料名均不重复。上传上限 512 MiB，ZIP 展开条目合计上限 1 GiB。表格不超过 48 MiB，目标最多 500 行。

```json
{
  "format": "phytoflow.micro/1",
  "species": [
    {"code": "M1", "species": "<species>", "accession": "<first>", "assembly_version": "<genome>", "annotation_version": "<annotation>"},
    {"code": "M2", "species": "<species>", "accession": "<second>", "assembly_version": "<genome>", "annotation_version": "<annotation>"}
  ]
}
```

**缺失位点核查** 使用 `phytoflow.absence/1`，1–26 份组装。增加 `queries.faa` 和每份材料的 `<code>.fna.gz`。GFF3 与基因组的序列名须精确一致。查询蛋白 ID 与目标中的集合一致，至少 15 aa。先在相应环境执行 `tblastn -version` 再预检。Ubuntu 可安装 `sudo apt install ncbi-blast+`。Windows 可配置原生 BLAST+ 目录或选择已有的 WSL 后端。SSH 仅用于明确获准的远程输入。缺工具或无法核实版本时任务停止。

`targets.tsv` 使用 `code, locus_id, subgenome, query_id, seqid, start, end` 七列，可加 `gene_id, source, event, evidence`。列间使用制表符。每个材料与位点只列一次。坐标从 1 起且包含两端。三个坐标字段都填 `NA` 可搜索全组装。没有划分亚基因组时使用明确的范围标签，如 `nuclear`。指定的基因需有匹配 GFF3 记录。

默认使用 tblastn。另可选择 miniprot 或双后端，分别验证 `miniprot --version` 和所需工具。默认覆盖度 ≥0.90、一致性 ≥0.85。仅 tblastn 使用 E 值 ≤10⁻⁵。查阅 `review.tsv`、所选后端的命中表和命令日志。双后端用 `absence_comparison.tsv` 并列核对两份原判。成链的基因组片段与经相位校验的注释 CDS 命中分开报告。跨内含子的读框变化并不能证明移码。内部终止和假基因注释只支持候选。多位置强命中、注释不一致和冲突证据需人工复核。

| 分类 | 传入 `loci.tsv` 的含义 |
| --- | --- |
| `annotated_present` | 注释与比对一致，`present` |
| `unannotated_intact` | 未注释的连续完整开放阅读框候选，含起始和终止，`unknown` |
| `pseudogene` 或 `partial_hit` | 假基因或局部命中候选，`unknown` |
| `ambiguous_hit` | 定位或证据矛盾，`conflict` |
| `not_detected` | 单独未命中为 `unknown`，有冲突则保留 `conflict` |
| `true_absence` | 满足区间和独立证据条件才传入 `reliable_absence`，限于该位点 |

可靠缺失需要已定位区间、有来源和说明的 `independent_deletion`、`assay_absence` 或 `syntenic_deletion` 事件，不能同时指定基因。还要求无比对命中、无重叠基因、无模糊碱基，标准氨基酸查询长度至少 50 aa、至少 8 种残基，窗口至少覆盖查询长度的 3 倍，搜索 E 值门槛不严于 10⁻⁵。软件检查字段和测量条件，事件真实性和证据独立性由使用者核实。即使满足条件也不能推出基因组其他位置没有同源拷贝。可一键将经过文件校验的 `loci.tsv` 传到位点工作台。

**局部微共线性** 使用 `phytoflow.micro/1`，2–26 份组装，在本机执行。`targets.tsv` 的列为 `code, gene_id, family`，增加 `homology.tsv` 的 `code, gene_id, group_id`。每个材料内一个基因只归属一个同源群，目标须能匹配基因和同源群。提供覆盖全组装的同源关系可减少未解析侧翼。

默认上下游各 7 个基因，可选 2–25 个，默认每侧至少 2 个锚点。仅使用窗口内唯一的同源群，按基因先后比较正向及反向排列。两侧有支持、方向可辨、跨材料互为唯一最佳且组内各对方向相容才聚类。并列拷贝、单侧断裂、边界和缺少同源标签需单独检查。图中相邻材料间显示连线，按基因次序排布。点击箭头或按 Enter 检查同源群。SVG 保留选中状态，工坊箭头图使用基因组实际坐标。倒位、串联、未配对均为候选，不能直接认定结构变异。见 `sites.tsv`、`flanks.tsv`、`micro_pairs.tsv`、`micro_links.tsv` 和逐组图。

`micro_pairs.tsv` 中的 `direction` 描述侧翼顺序，`target_strands` 记录两个目标本身同向或反向。仅当双方已锚定、同一目标群在各自窗口中唯一且链向已知时，才解释 `strand_vs_flanks`。紫红色箭头表示至少一次比较不一致。例如，短倒位内的目标可能反向，较远的侧翼仍保持正向。`mixed` 表示同一目标在不同配对中同时有一致和不一致的证据。证据不足保留 `unknown`。请同时检查组装方向、注释和独立结构证据。

**留存审计记录**。结果 ZIP 和日志含原始输入，可能包含本机路径和工具信息。请在本地保留，向他人分享前单独检查许可和敏感字段。

## English quick reference

See [Locus projects and BAM depth](LOCUS_PROJECTS.md) for the four project wizards, optional splice-aware miniprot and dual-backend review, and extracting target depth from sorted BAMs.

**Pangenome.** Import a UTF-8 table with one group per row and a column per material. Mark measured copy counts or binary presence explicitly. Preserve `NA` and specify outgroups. Advanced analyses use rows observed in every ingroup material and detected at least once. Complete rows with all zeros and incomplete rows are counted separately. The four mutually exclusive strata are core, private (one detection), soft core (at or above the threshold, below core) and other shared groups. The panel allows 2–200 ingroup materials, 150,000 rows, six million cells and a 24 MiB encoded request. A matrix containing only zeros and ones cannot establish copy dosage for CAFE5.

**Accumulation and structure.** With at least four ingroup materials, fit the exact expectation without replacement and a seeded mean over randomized orders. Use original-scale least squares for the cumulative curve from n=1 and increments from n=2. A positive γ or α ≤ 1 points towards openness in the respective model. Inspect goodness of fit, disagreements and interval boundaries before interpretation. Bootstrap intervals resample groups for the exact expectation and orders for the random mean. The latter describe Monte Carlo error. Neither samples new accessions. See `heaps_fit.tsv` and `heaps_curve.tsv`.

PCA uses centered, unscaled features. PCoA uses double-centered squared distances with variance fractions over positive axes. Select Jaccard for presence or Bray–Curtis for measured counts with multicopy observations. Inspect negative eigenvalues, unavailable axes and negative branches. UPGMA and unrooted NJ summarize gene content. Read `tree.nwk` for branch lengths. Exclusive intersection masks follow the original order of `distance.tsv`. Studio plots supplied scores, orders the matrix by leaves and draws up to 30 of the transferred patterns. Their side bars count only groups in the transferred patterns. Save the current SVG separately. The results ZIP retains tables, parameters and input hashes.

**Optional attachments.** Start numeric features or functional annotations with `group_id` or `gene_id`. Use exact IDs. Supply a two-column `gene_id` to `group_id` mapping if needed. Each gene maps to one group. Feature tables allow 1–24 numeric columns. Annotation tables require `term_id`, `term_name` and `ontology` (GO, GO_BP, GO_CC, GO_MF or KEGG). Check `attachment_matches.tsv`. Within a group, take medians by feature and deduplicate terms. Adjust defined Kruskal–Wallis tests together and all defined pairwise two-sided Mann–Whitney tests separately. Use exact label permutations through n=8 and paired-group total n=12 respectively. Test overrepresentation with one-sided hypergeometric tests within each database's annotated background. Exclude GO roots. At background size ≥5,000, retain terms covering 5–1,500 groups. BH includes eligible zero-hit tests within each database and stratum. A displayed hit need not be significant.

**Families and bias.** See [comparative inputs](COMPARATIVE.md). Use `within_species` with distinct accessions of one species. The default `cross_species` needs two species. Keep assembly and annotation versions separate. Similarity and collinearity provide candidate relationships. For bias, match expression and depth by accession, locus and gene. Declare the expected subgenomes in order if a label may be absent throughout. Otherwise observed labels are sorted. Compare one member per side within each accession, locus, sample, generation, line, tissue, condition and unit. Each measured expression or dosage total must independently be complete and positive. Per-side differences use expression share minus dosage share. For two sides inspect the expression-share contrast and log2 ratio. Zero denominators, ambiguous sides and unavailable values stay unresolved.

**Project files.** Use the JSON structure above and flat UTF-8 tab-separated files. Include `<code>.gff.gz` for each assembly. Upload at most 512 MiB, up to 1 GiB of ZIP entries, 48 MiB per table and 500 targets.

* For `phytoflow.absence/1` (1–26 assemblies), add `queries.faa` and each `<code>.fna.gz`. Use `code, locus_id, subgenome, query_id, seqid, start, end` as tab-separated fields in `targets.tsv`. Optional fields are `gene_id, source, event, evidence`. Supply a 1-based inclusive interval, or three `NA` fields for a whole-assembly search. Use matching IDs and query proteins ≥15 aa. Install BLAST+ (Ubuntu `sudo apt install ncbi-blast+`), verify `tblastn -version` and rerun Tool Preflight on the chosen backend. No simulated search is available.
* Inspect genomic HSPs and separate phase-checked CDS support. Default coverage is 0.90, identity 0.85 and E-value 10⁻⁵. Splicing can explain frame changes. An unannotated complete ORF, potential pseudogene or partial hit remains a candidate. No hit alone is unknown. Reliable absence requires an independently documented `independent_deletion`, `assay_absence` or `syntenic_deletion`, an unambiguous interval with no hits or gene overlap, no named gene, a standard query ≥50 aa with ≥8 residue types, a window at least three times the query length and an E-value cutoff ≥10⁻⁵. Verify the provenance of the event yourself. This is locus-specific. Check `review.tsv` and raw output before sending `loci.tsv` to the locus workbench.
* For `phytoflow.micro/1` (2–26 assemblies), use `code, gene_id, family` in `targets.tsv` and `code, gene_id, group_id` in `homology.tsv`. Compare ±7 flanking genes by default (2–25 allowed), requiring two ordered unique matches on each side by default. Clusters use reciprocal unique best matches, complete linkage and consistent orientation. Inspect unresolved flanks, contig edges and repeated groups separately. Adjacent rows are linked in the rank diagram. Select a gene with the mouse or Enter. Studio uses genomic coordinates. Inversions, tandem copies and gaps need independent review.

* In `micro_pairs.tsv`, `direction` describes gene order on the flanks. `target_strands` compares the targets themselves. Interpret `strand_vs_flanks` only for anchored, same-group targets unique in each window with known strands. Magenta marks at least one discordant comparison. A short inversion can flip the target within forward flanks. Mixed comparisons and insufficient evidence are labelled `mixed` and `unknown` respectively. Check the assembly, annotation and independent structural evidence.

Retain the audit ZIP locally. Check inputs, command logs, paths, permissions and unpublished data before sharing.
