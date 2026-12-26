# B4.2　双材料染色体比较 / SyRI pair review

按“查询相对参考”的方向评估两套近缘组装，保留区块、候选结构事件、支持记录和未覆盖区间。回导 T2.4 后可在本机检查参考坐标与基因的重叠关系。此流程没有样本基因型或表达测量，无法判断携带者、群体频率或表达效应。

## 配对和范围

1. 分别填写参考与查询的材料代码和组装版本。两个代码须不同。每侧选择一份完整 DNA FASTA，可另选同版本 GFF3。参考注释是 T2.4 的必要输入，可在比较完成后补齐。查询注释仅用于本机坐标核对。
2. 提供完整 UTF-8 制表符配对表。首列为 1–32 位 ASCII 字母、数字、下划线或短横线。两侧各自每个序列必须恰好出现一次。名称取 FASTA 首个空白前的标识，大小写和长度须一致。序列名与组装版本只用字母、数字、下划线、点或短横线，首位限字母、数字或下划线，最多 80 位。
3. 预检核对名称、长度、方向、序列摘要、工具和资源。首版限单套染色体级组装，1–32 对，每侧总长不超过 5 亿 bp。每对短侧与长侧的长度比低于 0.5 会阻断，低于 0.8 需复核。所有未配对片段都必须处理，应用不会自动去除未定位序列。明确缩小范围时请保留排除清单及范围说明。
4. 提交后从会话记录刷新进度。检查序列映射、区块、事件和排除原因。下载核验包并保存，再决定是否交给 T2.4。关闭会话前请完成所需的下载和交接。
5. 若运行被中断，请先确认计算端进程和锁状态。单次取消请求会发出停止信号，只有退出及清理后才认定已取消。应用不会自动重试。

配对表格式示例使用模拟名称和长度。示例中的查询 `A02` 只在工作副本中反向互补。

```tsv
pair_id	ref_seqid	qry_seqid	ref_bp	qry_bp	orientation
P1	Chr1	A01	140000	140050	+
P2	Chr2	A02	120000	120000	-
```

按 `pair_id` 排序后在两侧建立一致短名，例如 `C0001`。配对表、原名、长度和两个方向的序列摘要保留在 `pairs.tsv` 与 `sequence_map.tsv`。原始负向查询的工作区间 `[a,b)` 变换为 `[L-b,L-a)`，切点 `x` 变换为 `L-x`。人工指定的整条反向互补不计作生物学倒位。所有配对在同一轮全组装比对中分析，不能把逐对独跑的结果用于推断全局易位。

## 环境

本地试用使用 Windows 上的 WSL Ubuntu-22.04 和独立的 Linux 工具目录。外部程序不随桌面软件分发。服务启动时可通过 `PHYTOFLOW_B4_BIN_DIRS` 指向核准的 Linux 绝对 bin 目录，多目录用冒号分隔。不能在请求中指定可执行文件、解释器、shell 参数或工作根。首次接入的精确组合为 minimap2 2.31-r1302、samtools 1.25、SyRI 1.8.2、NumPy 2.3.5、pandas 3.1.2、pysam 0.24.1。SSH 仅接受已保存配置，使用外部资源须另获授权。本地验收未覆盖远端执行。

总线程数 `T` 限 2–8，`M=T−1`。以下阶段串行运行。外部环境须提供支持扩展 CIGAR 的 minimap2 与支持 BAM 输入的 SyRI。无需绘图程序。

```text
minimap2 -ax asm5 --eqx -t M ref.fa qry.fa
samtools sort -@ M -m 256M -o align.bam align.sam
samtools quickcheck align.bam
samtools index -@ M align.bam
syri -c align.bam -r ref.fa -q qry.fa -F B --nc 1
```

程序将比对标准输出写入私有 `align.sam`。SAM、BAM、索引、规范 FASTA 和临时工作区不会随结果 ZIP 交付。记录命令、版本、退出码及中间文件摘要。原始流只传参考 FASTA、查询 FASTA 和未压缩的配对表。两侧注释及目标基因表留在本机。

两条 B4 工作流共用会话额度。每件和每次传输最多 16 GiB，会话最多 256 件、合计 24 GiB。工作端和桌面两层结果 ZIP 各自压缩前后均不超过 1 GiB。两套组装的总碱基数记为 G，线程数 T 取 2–8。G ≤ 50,000,000 时，最低可用内存为 `1.5 GiB + 12G 字节 + T × 256 MiB`。超过这一分界点沿用 `4 GiB + 12G 字节 + T × 512 MiB`。例如合计 280 kb、双线程约需 2.003 GiB。内存未知或不足均停止。本地一分钟负载须低于系统 CPU 数，同时检查可见核、内存与工作卷空间。预检只给出预算下界，不能保证高重复或大规模数据的实际峰值。超过预算、存在复杂多倍体或多对多配对时，请转独立离线评估。

## 结果解释

- `raw/syri.out`、`raw/syri.vcf` 和 `raw/syri.log` 保留工具原件。解析器针对 1.8.2 的十二列原始表和 4.3 原始 VCF，按 ID 核对。支持子比对块不重复计作父事件。`blocks.tsv` 的两个端点均为原始名称下的升序 0 基半开区间，链单列。
- `summary.json` 和 `unmapped.tsv` 分列两侧总长度、未知碱基、主比对和补充比对的对齐并集、未覆盖量及工具 NOTAL 区间。只累计 `=`、`X` 的双侧对齐，排除次级命中、插入、缺口、跳过和剪切。未覆盖与工具 NOTAL 可能重叠，不可相加或直接认定为缺失。
- `event_map.tsv` 连接规范 ID、源行号、父 ID、坐标、过滤标记及两种格式的输出状态。`excluded.tsv` 保留证据不足的原始类型和理由。未决方向、无可靠参考第二断点、矛盾的原表与 VCF 或缺少支持证据都会阻止相应事件转出。
- INV 需要可核验的反向子比对和反向互补序列。DUP 需要明确的查询侧拷贝增加及第二份拷贝的证据。TRA 需要两个可唯一定位的参考端点，跨染色体的参考与查询区块本身不足以证明第二个参考断点。复杂重排及无法确证的事件保留为区块或排除记录。
- `variants.bed` 固定八列。`variants.vcf` 使用 4.2、精确参考版本、8 列、单一符号 ALT，不生成样本、GT 或质量值。`<TRA>` 与 `CHR2,POS2` 是本项目的交接扩展。每个非空文件经本机 `sv_io.records` 回读，并逐 ID 比对参考、端点和长度。

| 手算事件 | 参考坐标 | 可左锚定时的 VCF |
|---|---|---|
| 删除第 101–150 bp | `[100,150)` | `POS=100 END=150 SVLEN=-50` |
| 第 100 bp 后插入 50 bp | `[100,100)` | `POS=100 END=100 SVLEN=50` |
| 染色体首端开始的倒位 | `[0,b)` | 无左锚点，不生成 POS=0 |

**过滤证据**　SyRI 1.8.2 的写出程序会自动填入 PASS 和 GT。源标签保留在原件和审计中。没有独立过滤证据时，派生 VCF 使用 `FILTER=.`，默认排除。BED 没有过滤字段，不能用它绕过这一限制，因此本版本的可交接 BED 可能只有表头。没有可交接事件的比较仍可正常结束并下载区块和审计。

## 本机交接

1. 选择有事件的格式。补件只接受参考侧 GFF3 或与已绑定参考注释字节相同的文件。每序列核对 `##sequence-region`。若缺声明，只有完整 FASTA 与显式全长染色体或区域特征共同证实范围时才补写工作副本。范围冲突或不明时请提供完整同版注释。目标 TSV 可选。
2. 复核启动子范围 1000–2000 bp，侧翼 0–100000 bp，最小长度默认 50 bp。TRA 不按长度排除。只有明确勾选才纳入过滤状态未评估的事件。应用不把当前事件选出的目标当作独立富集面板。
3. 生成项目后，核对 ZIP、筛选回执和既有项目向导的结构预览。ZIP 只有 `project.json`、一份参考注释、一份事件文件和可选 `targets.tsv`。项目不超过 512 MiB，最多 5 万个目标基因、25 万条变异。改变参数或文件后须重新生成并预览。
4. 结构通过且实际可纳入事件大于 0 时，点击确认，以同一 ZIP 提交本机 T2.4。对照 `sv_variants.tsv`、`sv_excluded.tsv`、`sv_hits.tsv`。插入切点恰触边界时只记边界，不作为区域内命中。若筛选后没有事件，请保留审计，不能据此报告没有差异。
5. 交接后直接查看任务结果。VCF 回执中的 `allow_unfiltered` 记录本次是否放行未评估事件，`unassessed_included` 只统计通过其他筛选并实际纳入的 `FILTER=.` 事件。上方新任务表单恢复为默认排除，不会更改已提交的任务。

## English quick guide

Add both assembly lengths to get G in bases. With T threads (2–8), the free RAM floor is 1.5 GiB + 12G bytes + 256 MiB per thread up to and including 50 million bases. Larger pairs retain 4 GiB + 12G bytes + 512 MiB per thread. Missing or insufficient free memory blocks submission. These floors do not predict peak usage.

Compare a query assembly against a reference using a complete, one-to-one table of homologs. Do not infer links from sequence size, names or chromosome order. Review all missing, extra, repeated and length-mismatched sequences. An explicitly reversed query is restored to its original coordinates for reporting.

Inspect the verified blocks, event map and exclusions before creating a local T2.4 project. The automatic PASS written by SyRI 1.8.2 does not establish independent filtering. Unassessed records use FILTER=. and are excluded by default. Rebuild the review when changing thresholds, target files or inclusion policy. Submit only after the same ZIP passes the existing project preview and the review has at least one eligible event. Save the ZIP and review receipt before closing the session. The VCF result records the filter policy (`allow_unfiltered`) and the number of unassessed events that survived every other filter (`unassessed_included`). The new-run form above the result defaults to excluding unassessed calls.
