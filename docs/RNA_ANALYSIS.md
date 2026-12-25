# GSEA 与实验设计 · GSEA & study design

在 RNA-seq 工作台选择 **GSEA 与实验设计**，或按 Ctrl+K 搜索 GSEA。粘贴 UTF-8 TSV/CSV 或选择文件，检查表头，点击 **计算并预览**。文件框只预览开头，计算使用全文。三个模式各自保留当前窗口的草稿。修改输入后需重新计算。

In the RNA-seq workspace open **GSEA & study design**, or find GSEA with Ctrl+K. Paste UTF-8 TSV/CSV or select files, check the headers and choose **Run analysis**. The file preview shows only the beginning. Each tab uses the full input and keeps a draft in this window. Run again after editing.

| 模式 · Tab | 第一张表 · First table | 第二张表 · Second table |
|---|---|---|
| GSEA · Ranked enrichment | `gene_id,metric` | `set_id,gene_id` |
| 多因素比较 · Batch-adjusted contrast | `gene_id` 后接每个样本一列 · one column per sample | `sample_id,condition,batch` |
| 时间趋势 · Time trends | `gene_id` 后接每个样本一列 · one column per sample | `sample_id,condition,time` |

## 排序富集 · Ranked enrichment

1. 用所有可检验基因的有方向统计量，如 t 值或 Wald 统计量。每个基因一行，至少两个不同分值。按 `metric` 降序，同分按 `gene_id` 升序。同分顺序可能影响富集方向。若指标只有一个符号，正负 ES 表示排序首尾。
2. 每行一对集合与基因，集合内不可重复。匹配区分大小写。按交集大小筛选，默认 10 到 500。无交集、全表命中、超出范围或命中权重全零均保留排除原因。若基因集较小，先核对 ID，再按研究计划调整范围。
3. 选择指标绝对值权重或等权。一次置换在完整排序中等概率无放回抽取相同数量的基因。同一交集大小共享一组随机抽样，不置换表型。默认 1,000 次，种子 731。查看同号次数和尾数，次数过少时增加置换次数。
4. 选择集合查看核心基因。点 **在绘图工坊打开曲线** 可将完整排序、命中、权重及首峰规则传给 `rank_enrichment`。编辑图中的权重或规则后，需要回分析页重算才能解释对应的统计量。

Use one signed statistic per tested gene, such as a t or Wald statistic. Keep the complete list before significance filtering. At least two distinct scores are required. Scores descend, with tied gene IDs in ascending order. Direction can depend on tie order. For one-sided scores, direction describes rank position. Supply one unique membership pair per row and match IDs exactly. Matched sizes default to 10–500. Rows with no overlap, all genes hit, an ineligible size or zero total hit weight retain an exclusion reason.

Choose absolute or uniform weights. Each draw samples a uniform subset of genes without replacement from the full ranking. Sets of equal matched size share a PCG64 stream seeded by `[seed, size]`. The default is 1,000 gene-set permutations with seed 731. Phenotypes stay fixed. Inspect the same-sign and tail counts. Increase permutations when those counts are small. Select a set and choose **Open ranked curve in Studio** to transfer all ranks, hits, weights and the first-peak rule. After changing the plotted scoring options, rerun the analysis with matching settings.

| 量 · Measure | 计算与解释 · Calculation |
|---|---|
| ES | N 个基因中有 m 个命中。命中增加其权重占命中总权重的比例，未命中减 `1/(N−m)`。取绝对值最大的有符号累积分数。 A hit adds its fraction of total hit weight. A miss subtracts `1/(N−m)`. ES is the signed running sum at its largest absolute excursion. |
| 核心基因 · Leading edge | 正向从首位至峰位的命中。负向从末位往前取峰位之后的命中。 Positive scores include hits through the peak. Negative scores include hits after the trough, counted from the end. |
| NES | `ES / null_mean_abs`，分母为同号有效置换 ES 的平均绝对值。 The denominator is the mean absolute valid same-sign null ES. |
| 名义 P · Nominal P | `(tail_count + 1)/(same_sign + 1)`。尾部包含等值，容差 `1e−12`。命中总权重为零的抽样剔除。 The same-sign tail includes equal magnitudes within `1e−12`. Zero-weight draws are excluded. |
| BH FDR | 仅对有名义 P 的集合做 Benjamini–Hochberg 校正。没有同号抽样时，只保留可计算的 ES 与核心基因。 BH adjusts only sets with a nominal P. If the same-sign null is empty, NES, P and adjusted P are unavailable. |

**正负峰并列**时，观测、置换与从本页打开的绘图均在绝对值相差 `1e−12` 以内取首峰。例如五个基因等权，第 2、4 位命中，取第 1 位的 −1/3。fgsea 的等峰处理和浮点舍入可能给出不同方向或零。旧绘图配方沿用严格最大值。独立实现的随机抽样也会影响 NES 与 P。

**Tied opposite peaks** use the first absolute maximum within `1e−12` in the observed score, permutations and transferred curve. With five genes and uniform hits at ranks 2 and 4, the first peak is −1/3 at rank 1. Tie handling and floating-point rounding in fgsea can yield another direction or zero. Earlier chart recipes retain their strict maximum. Independent random streams also affect NES and P.

## 原始计数 · Raw counts

两个计数模式均要求基因与样本 ID 各自唯一，计数列与样本表逐一对应。确认输入为未归一化的非负整数，避免将 TPM、FPKM 或已取对数的值四舍五入后送入。用全表每列总数计算 CPM，保留至少两个样本 CPM ≥ 1 的基因。仅探索性 OLS 和时间轨迹使用 `log2(CPM + 0.5)`，两个 R 模型以原始计数为输入。空文库会报错。筛选过的计数表会改变归一化分母，强组成偏移或离群样本会影响结果。

Both count tabs require unique genes and sample IDs, exact agreement between count columns and the sample sheet, and unnormalized nonnegative integer counts. Avoid rounded TPM, FPKM or transformed values. CPM uses each full input column total before filtering. Empty libraries fail validation. All models require CPM ≥ 1 in at least two samples. Exploratory OLS and time profiles use `log2(CPM + 0.5)`. Both R models start from raw counts. Prefiltering the input changes library totals. Check for composition shifts and outliers.

### 多因素比较 · Batch-adjusted contrast

只接受分类加性模型 `~ batch + condition`。填入对照与处理标签，恰好两个条件，每组至少两个独立重复。至少两个批次，每批至少两个样本。检查每批两组的重复数。不满秩、完全混杂或残差自由度不足 2 时停止。存在空单元时，只有同时含两组的批次能识别条件效应。

**探索性 OLS（默认）** 逐基因普通最小二乘拟合，`effect` 是校正批次后的处理减对照，单位为上述对数表达量。假定样本独立、残差近似正态、同一基因方差相等且各批次处理效应一致。探索性双侧 t 检验、95% 置信区间及已检验基因内的 BH 校正。残差标准差 ≤ `1e−10` 时不检验。模型未拟合交互、配对或负二项分布，未调用 DESeq2。页面最多预览 100 个基因。可将全部已检验基因的 t 值送入 GSEA，超过 50,000 时停止传送。

The fixed categorical model `~ batch + condition` estimates treatment minus control on the scale of the selected model. Supply exactly two conditions with ≥2 independent replicates each and ≥2 batches with ≥2 samples each. Inspect the batch-by-condition counts. A deficient rank, complete confounding or residual degrees of freedom below two stops the fit. With empty cells, only batches containing both conditions identify the contrast.

**Exploratory OLS (default)** assumes independent samples, approximately normal residuals, equal within-gene variance and a common treatment effect across batches. Results include a two-sided Student t test, a 95% confidence interval and BH adjustment across tested genes. Residual SD ≤ `1e−10` precludes testing. The fit omits interactions, pairing, negative-binomial modeling and DESeq2. Preview up to 100 genes. Send all tested t statistics to GSEA when there are 2–50,000 tested genes.

#### 本地 R 选项 · Local R options

方法与执行位置分别选择。可用本机 PATH 中的 `Rscript`，或从 Windows 选择默认 WSL 发行版中的 `/usr/bin/Rscript`。留空使用该默认路径。也可在多因素比较和 WGCNA 中填写可信 Conda 或 Micromamba 环境的 Linux 绝对路径，如 `/opt/envs/r/bin/Rscript`。路径仅限英文字母、数字、下划线、点、加号、@、短横线和斜线，不得有空白、相对路径或连续两点。运行前检查文件及执行权限。切到本机或 OLS 会清空路径，导出包不写入此路径。请自行保留环境位置和包版本。在选定位置安装匹配的 R 和 Bioconductor 包。应用仅传递数字矩阵给固定脚本。缺 R、依赖不可用、过滤后少于两个基因或拟合失败时停止。请根据研究设计选择方法，避免按命中数量选模型。这里仍假定独立样本和跨批次共同效应，无交互和配对。

| 方法 · Method | 拟合与推断 · Fit and inference |
|---|---|
| [DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) | 保留基因估计中位数比值大小因子，负二项模型，未收缩 log₂ 倍数变化、Wald 统计量与正态近似区间。保留 Cook 距离过滤，关闭自动替换与独立过滤。Median-ratio normalization on retained genes, negative-binomial GLM, unshrunken log₂ fold change, Wald statistic and normal interval. Cook's filtering stays active. Count replacement and independent filtering are disabled. |
| [limma-voom](https://bioconductor.org/packages/release/bioc/manuals/limma/man/limma.pdf) + edgeR | 沿用全表文库总量，过滤后用 edgeR 做 TMM 归一化。voom 精度权重、经验贝叶斯调节 t 检验和后验方差区间。TMM on retained genes with full input library totals. Voom precision weights, moderated t tests and intervals using posterior variance and total degrees of freedom. |

Select native Rscript on PATH, or the default WSL distribution's `/usr/bin/Rscript` from Windows. Leave the WSL field blank for the default. For a trusted Conda or Micromamba environment, use the absolute Linux path of its executable, e.g. `/opt/envs/r/bin/Rscript`. Both the design and WGCNA forms check custom paths. Spaces, traversal, and shell syntax are rejected. Keep the location separately as it is omitted from exports. Install the requested packages in that environment. Missing dependencies or model errors stop the analysis. The fixed local script receives numeric matrices only. The design assumes independent samples and a common treatment effect across batches, without pairing or interactions.

两种方法均输出处理减对照、标准误、双侧 P、95% 置信区间和有效检验范围内的 BH。缺乏有效检验的行标为 `r_not_tested`，不插补。仅传递全部有效的有向统计量给 GSEA。导出时重新拟合，包内 `r/` 可按原版本运行 `Rscript --vanilla design.R`。行号按输入基因顺序从 1 开始，样本列顺序见 `samples.tsv`。检查 `normalization.tsv`、`manifest.json` 和版本表后再解读结果。

Both R methods report treatment minus control, SE, two-sided P, 95% CI and BH across valid tests. Rows without a valid test have status `r_not_tested` and missing values. Only a complete ranking of tested statistics transfers to GSEA. Export refits the model. To reproduce it, use matching package versions and run `Rscript --vanilla design.R` inside `r/`. Indices follow original gene order starting at one. Check `samples.tsv`, `normalization.tsv`, `manifest.json` and the version table.

### 时间趋势 · Time trends

每次一个条件，至少三个不同数值时间点，单位一致，每个时点至少两个独立重复。按时间升序对每个时点的对数表达量取均值，逐基因跨时间标准化。总体标准差 ≤ `1e−10` 的平坦轨迹不入簇。欧氏距离 k-means++ 默认 4 簇，种子 731。五个起点每个最多迭代 100 步，取已收敛且无空簇的最小簇内平方和解。按中心峰值时间编号。时间点等权、等距展示。此分析描述轨迹形状，不调整批次、不处理配对、不检验时间效应。

Use one condition, ≥3 distinct numeric times in the same unit and ≥2 independent replicates per time. Average log expression at each time in ascending order. Standardize each gene across times, excluding flat profiles with population SD ≤ `1e−10`. Euclidean k-means++ defaults to four clusters and seed 731. Of five starts with up to 100 Lloyd steps each, retain the converged nonempty fit with lowest within-cluster sum of squares. Labels follow centroid peak time. Times have equal weight and spacing. These descriptive profiles omit batch adjustment, pairing and time-effect tests.

## 导出与上限 · Export and limits

**分享前请检查 ZIP 中的原始输入。** `inputs.json` 包含提交的完整表格文本和参数。`manifest.json` 记录软件版本、方法、警告、参数、输入与归档文件 SHA-256。TSV 中以 `=`、`+`、`-`、`@` 开头的文本加单引号。未检验或不可计算处写 `NA`，具体原因见 `status`。

**Check the original inputs before sharing the ZIP.** `inputs.json` contains the full submitted tables and settings. `manifest.json` records versions, methods, warnings, parameters and SHA-256 hashes for input text and archived payloads. In TSV files, an apostrophe protects text starting with `=`, `+`, `-` or `@`. See `status` for untested or unavailable values marked `NA`.

| 模式 · Tab | 导出表 · Tables |
|---|---|
| GSEA | `gsea.tsv`, `ranking.tsv`, `leading_edge.tsv`, `unmatched.tsv`, `permutations.tsv` |
| 多因素 · Contrast | `effects.tsv`, `model_matrix.tsv`, `replicates.tsv`, `samples.tsv` |
| 趋势 · Trends | `centers.tsv`, `trajectories.tsv`, `samples.tsv` |

- 请求总计 · Complete request ≤24 MiB. 输出未压缩 · Uncompressed output ≤96 MiB.
- GSEA ≤50,000 genes, ≤2,000 sets, ≤300,000 memberships. Matched-size limits 1–5,000. Permutations 100–65,536. Across distinct eligible sizes, ≤450,000 draws and ≤64 million sampled hits.
- 原始计数 · Counts 0–2,147,483,647. ≤200 samples, ≤150,000 genes, ≤4 million cells including the gene ID column. Trends `k` 2–12. Clustered genes × times × `k` ≤12 million.
