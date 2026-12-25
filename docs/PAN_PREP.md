# B4.1　泛基因组矩阵准备 / Pan-genome preparation

> **WSL · MMseqs2 工作目录**　中间文件需要符号链接，工作目录应位于 Linux 原生文件系统，避免使用 `/mnt/` 下的 Windows 挂载盘。若创建链接失败，请先调整工作目录并重新预检。
>
> **WSL · MMseqs2** requires a working directory on a native Linux filesystem that supports symbolic links. Avoid Windows volumes under `/mnt/`. Check the working directory and repeat preflight after a link error.

本工具为同种材料选择可核验的核基因编码代表，生成计数表、独立的存在性表和成员审计。一个代表对应一个通过核验的注释基因。注释数不能推断染色体剂量。计数为 0 仅表示当前范围内未检出。

## 本地试用流程

1. 打开泛基因组准备页。填写物种、材料的生物学倍性及组装表示方式。首版接受 3–128 份材料，同批次的三个值须一致。`primary` 表示主组装，`single_haplotype` 表示单套单倍型组装。
2. 每份材料填写短代码、材料名、组装版本及注释版本，各选一个 DNA FASTA 和配套 GFF3，均可用 gzip。材料代码以英文字母开头，最多 12 位，后续仅用英文字母、数字和下划线。代码与材料名分别忽略大小写查重。禁止使用缺测词、系统设备名、`group_id`、`Orthogroup` 和 `Total`。最终列按代码 ASCII 顺序冻结。
3. 选择代表规则和分群方法。两种代表规则都先核对完整翻译，再比较已去终止密码子的长度。默认按可翻译 CDS 长度排序。另一项按蛋白长度排序，完整模型上的次序应一致。长度相等时选择解码后转录本 ID 的 UTF-8 字节序较小者。
4. 点击“预检输入与环境”。本机检查原件、材料一致性、文件结构和容量。WSL 预检只收到工作程序、固定选项及必要规模数字。确认列出的每项警告后提交。若版本、程序摘要、原件或警告变化，须重新预检。预检通过仍可能在翻译或外部工具执行时发现异常。
5. 从会话记录选择作业，点击“刷新作业”读取阶段、传输量或终态。先看 `materials.tsv` 及逐模型审计，再用“代表计数 → T1”或“PAV → T1”。限定分母需在清单下明确勾选。保留来源 JSON 和结果 ZIP，T1 的普通结果包不会自动附带本次来源。
6. 需要更换材料时请先保存结果。主动释放输入或关闭会话后，原来的会话文件不可复用。已释放原件的作业在当前会话仍可下载核验包，重新交接需再次选择文件、预检和运行。停止后请检查实际终态。若显示“中断”，须先确认计算端是否仍有进程，应用不会自动重提。

只接收经用户核对的手选文件。软件不会从 M1 作业中自动取出注释。若 M1 回执显示注释已被扣留，请先解决冲突，不能把作业内的原始 `mapped.gff3` 当作合格注释。M1 的导入资格也不保证 CDS 相位和翻译合格。

## 输入与代表规则

FASTA 以首个空白前的标识建立可随机读取的本机磁盘索引。GFF3 使用 UTF-8 九列、1 基闭区间及 `ID` 和 `Parent` 图。先按原始逗号拆分多个 Parent，再逐个解码一次。禁止循环、重名基因或转录本、范围冲突和不一致的多段 CDS ID。同一 CDS 可由多个有效转录本共享。

正链按起点升序拼接，负链按终点降序逐段反向互补。首段相位须为 0，后续期望值为 `(-已拼接长度) mod 3`。内部片段从第一位开始参与翻译，相位不会触发逐段裁剪。拼接后须为 A/C/G/T，至少 6 bp，长度可被三整除，起始为 ATG。禁止内部终止。末端需核实 TAA、TAG 或 TGA。单列 `stop_codon` 须在成熟转录本上紧邻 CDS 或恰好覆盖其最后三位。跨外显子的独立终止依赖明确的外显子坐标。禁止用未注释的下游碱基补齐。

`isoform_audit.tsv` 的 `record_no` 在材料内稳定，与 `cds_parts.tsv`、`rank.tsv` 对照。`source_lines` 指向 GFF3 原行。`phase_missing` 说明未给相位，`phase_mismatch` 说明相位与已拼接长度冲突，`stop_unverified` 说明终止证据不足。`out_of_scope` 用于明确非编码、假基因或不支持的遗传密码表等。身份或坐标无法确定、任一材料完全无代表、群成员不守恒均会阻断交接。

下例含两段 CDS，首段 4 bp，第二段期望相位 2。对应的正链 DNA 为 `ATGACCAATAA`，去除内含子后得到 `ATGAAATAA`，代表蛋白为 `MK`。

```tsv
chr1	demo	gene	1	11	.	+	.	ID=g1
chr1	demo	mRNA	1	11	.	+	.	ID=t1;Parent=g1
chr1	demo	CDS	1	4	.	+	0	Parent=t1
chr1	demo	CDS	7	11	.	+	2	Parent=t1
```

该短序列只用于核对翻译规则。外部搜索与分群须使用有充分长度和同源信息的真实或独立构造的蛋白集合。

## 计算环境和边界

| 选择 | 首版核验的软件组合 | 结果含义 |
|---|---|---|
| OrthoFinder | OrthoFinder 2.5.5、DIAMOND 2.1.11、MCL 22-282、FastME 2.1.6.3、NumPy 2.3.5、SciPy 1.17.1 | 同源群。明示未分配蛋白单列，不能擅自创建私有群 |
| MMseqs2 | `mmseqs version` 返回 `20.ae60e` | 序列簇。保留工具实际给出的单成员簇，不据此确认直系同源关系 |

工具由独立 Linux 环境提供，桌面包不包含以上外部程序。可选 Linux 原生或 Windows 上的 WSL Ubuntu-22.04。任务线程 1–8。服务启动时可使用 `PHYTOFLOW_B4_BIN_DIRS` 指向已核准的 Linux 绝对 bin 目录，多项按冒号分隔。指定后缺项会阻断。桌面不能通过业务请求指定目录、命令或参数。已保存的 SSH 配置须另获资源使用授权，本地试用未验证外部服务器。

OrthoFinder 使用 `-f proteomes -t T -a 1 -S diamond`。私有派生目录中的 `.faa.gz` 经回读和摘要核对后，用 `.faa` 交给该版本。需主程序成功退出，并实际记录三个间接依赖的调用。子调用记录仅证明调用发生。MMseqs2 采用 `easy-cluster representatives.faa clusters tmp --min-seq-id 0.5 -c 0.8 --cov-mode 0 --threads T`。不同引擎的群数和单例比例需分开报告。

每会话两条 B4 流程共用 256 个文件、24 GiB 暂存上限。单件和每次传输均不超过 16 GiB。多材料展开总量不超过 64 GiB，每份材料最多 50 万条蛋白且展开后蛋白 FASTA 不超过 2 GiB，合计最多 100 万条，每条最多 10 万 aa。工作程序和桌面两层归档各自压缩前后均不超过 1 GiB。容量估算只能作为准入下界，重复序列或高密度命中会增加实际开销。本地一分钟负载须低于系统 CPU 数，另核可见 CPU、可用内存及工作卷空间。超出预算请缩小明确的研究范围并重新核验，或转独立离线流程。

## 读表与复用

`id_map.tsv` 连接材料、组装与注释版本、原始基因、转录本、全局短 ID、工具 ID 和序列摘要。全局 ID 只在本作业有效。`assignments.tsv` 中每条入选蛋白必须且只能出现一次。`pan_map.tsv` 的 `gene_id` 为已经归组的全局短 ID。`observed_counts.tsv` 记录实际分配数，用于核账。`cell_audit.tsv` 的 `*` 代表该材料整列无法完整评估。

| 材料 C 的状态 | 已观察的分组成员数 | 严格 GeneCount | 独立 PAV |
|---|---:|---|---|
| 充分评估 | 0 | 0 | 0 |
| 充分评估 | 2 | 2 | 1 |
| 有未解决的编码基因 | 0 | NA | NA |
| 有未解决的编码基因 | 2 | NA | 1 |

默认 `strict` 原样读取 `GeneCount.tsv` 或 `PAV.tsv`。`eligible_only` 从经核对的成员表重算两种矩阵，再逐格核对实测成员计数。此探索视图只统计通过且已归组的代表。来源记录含分母、排除率、材料顺序、矩阵与清单 SHA-256。切换视图请重新预览，避免混合不同分母。

T1 直通限 15 万群、200 份内群材料、含标识列最多 600 万格及 24 MiB 请求。附表映射另限 20 万行和 48 MiB。缺测行归入 `uncertain`。额外分析需要至少一个完整且有检出的群，Heaps 至少需要四份内群材料。二元 PAV 使用 Jaccard。Bray–Curtis 需要合格计数中至少一个值大于 1。工坊只读取 T1 生成并通过校验的坐标、距离和交集表。

## English quick guide

Choose 3–128 comparable accessions of one species, one biological ploidy and one assembly mode. Supply a matching nuclear DNA FASTA and GFF3 per accession. Preflight inspects files locally and checks only the required tools. Review warnings, submit once and refresh the session job list. Download both the verified result ZIP and the separate T1 provenance record before closing the session.

One selected representative is retained per eligible gene. Shared segments, phase, splice order, stop evidence and exclusion reasons are traceable to the original GFF3. Inspect the material summary and member reconciliation before transfer. A strict missing count may coexist with confirmed presence. The exploratory subset requires separate acknowledgement and a new transfer. Never infer genomic loss, chromosome dosage or an interspecies phylogeny directly from these annotation counts.
