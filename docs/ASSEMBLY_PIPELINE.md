# M1 植物组装、质量检查与注释迁移

在“组装与注释评估”展开“组装、质量检查与注释迁移”。已有结果仍可在下方直接做本机评估。外部程序需要另行准备。

## 选择起点

| 入口 | 必要输入 | 交付内容 |
|---|---|---|
| 已有组装 | 目标组装 DNA FASTA | QUAST 单组装报告、BUSCO 组装摘要与全表 |
| HiFi 组装 | 1–16 份植物 HiFi FASTQ 或 FASTA、预计单倍体大小（bp） | hifiasm 主组装 GFA、FASTA、统计和上述评估结果 |
| 两个入口均可选 Liftoff | 参考 FASTA 及其 GFF3 | 迁移 GFF3、逐基因核查表、低支持与未映射清单 |
| 离线脚本 | 选择步骤、Bash 或 Slurm、线程与内存 | 仅生成可审计脚本 ZIP，无样本和上游计算结果 |

- 输入支持普通文本与 `.gz`。每条 FASTQ 读段占四行，序列和质量值等长。组装 FASTA 用唯一简短的 ASCII 序列标识。GFF3 需为 UTF-8 九列文件，含带唯一 `ID` 的 `gene` 行，使用参考序列名和 1 基闭区间，不附嵌入的 FASTA。
- 单文件最大 1 GiB，提交输入合计最多 1,020 MiB。直接运行限单倍体或二倍体植物，目标与参考各不超过 500 Mb。超出范围会给出估算或阻断原因。更大任务请在集群另行安排组装，后续步骤可参考离线脚本。内存和磁盘估算随读段总量与组装大小变化，实际峰值还受重复及杂合程度影响。
- HiFi 模式使用 [hifiasm 主组装](https://hifiasm.readthedocs.io/en/latest/parameter-reference.html)。设置倍性和 `-l` 重复清理等级，单倍体的 `-l` 等级请选择 0。预计大小低于 100 Mb 时使用 `-f 0`。只从主组装图含真实序列的 `S` 记录导出 FASTA，另记 `L` 连接数。不会自动挑选单倍型图。预计大小同时用于估计读段深度和 M1 的 NGx 分母。请在报告中注明子集范围，不能用片段的完整度推断全基因组质量。

## 准备环境与提交

1. 使用 Linux、Windows 的 WSL Ubuntu-22.04，或“服务器”页预先保存的 SSH 配置。计算端需要 Python 3.10+。SSH 需事先核验主机密钥并配置非交互认证。请核实数据使用权限，尤其是远端传输与保存许可。
2. 在目标环境安装 [QUAST](https://quast.sourceforge.net/docs/manual.html)、[BUSCO](https://busco.ezlab.org/busco_userguide)、HMMER 和 Miniprot。选择组装时另需 hifiasm，迁移时另需 [Liftoff](https://github.com/agshumate/Liftoff) 和 minimap2。请先验证环境，界面不会安装工具。填写可信的 Linux `bin` 绝对路径，多个路径用逗号分隔。SSH 仅允许工作根目录或其同级 `envs` 中的真实目录。使用不含空格的路径。若工作根目录为 `/work/jobs`，可在 `/work/envs/phytoflow_asm` 安装工具并填入 `/work/envs/phytoflow_asm/bin`。请按实际授权目录替换示例路径。
3. 在计算端工作根目录或所选 `bin` 的父目录下，放置完整、已解压且无符号链接的 `busco_downloads/lineages/<谱系名>/`。核对 `dataset.cfg`、`hmms/` 及其他谱系文件，谱系名与目录一致，例如 `embryophyta_odb10`。选择适合目标类群的谱系。要求 BUSCO 支持离线 Miniprot 模式。程序会探测帮助选项，使用 `--offline`，支持时附加 `--opt-out-run-stats`。[BUSCO 从 5.6 开始收集匿名运行统计](https://busco.ezlab.org/busco_userguide)。从该版本起，若无法核实关闭选项，软件会阻止运行。
4. 点击“预检文件与环境”。文件暂存在当前桌面会话并计算 SHA-256。SSH 预检发送检测程序、参数与输入摘要，不传序列正文。核实工具版本、资源和计算位置后，再点击提交。作业将复检工具、输入和谱系。SSH 使用 `nice -n 10`，线程不得超过 8 和配置上限。每阶段核对一分钟负载与配置门限，同一工作根用互斥锁限制一个重任务。锁文件保留，请勿手动删除。
5. 在“作业记录”查看最近 30 份本机记录。取消后等待计算端确认。断线时任务可能仍运行，重连只恢复已提交作业的监控。请勿仅因断线就重复提交。预检阻断、取消和失败任务都不能回导。
6. 已核验任务可保存结果 ZIP，或点击“回导至 M1 评估”重新计算现有报告。请另存 M1 报告 ZIP。原始组装任务包与 M1 报告包各自保留不同证据。

## 核对结果

- `outputs/assembly.fa` 对应 M1 `assembly`。`report.tsv` 对应 `quast`，使用 `--min-contig 1`，核对记录数、总长、最长序列和 N50。M1 的按缺口切分统计可能与整条 FASTA 记录统计不同。
- `short_summary.txt` 与 `full_table.tsv` 对应 `busco_genome` 和 `busco_genome_table`。核对 BUSCO 版本、谱系、标记数与各状态比例，保留内部终止密码子警示。此处评估的是组装序列，并未对迁移后的蛋白再次运行 BUSCO。
- `mapped.gff3` 存在有效映射时对应 `annotation`。`gene_audit.tsv` 列出参考与目标坐标及覆盖率、一致性。`low_support.tsv` 列出低支持或缺指标的映射。`unmapped_features.txt` 保留上游原始未映射列表。未出现在两份输出中的参考基因列为 `unreported`。标识冲突阻断回导。零个基因映射时仅回导可核验的组装和评估证据。
- **迁移成功不能保证 CDS 可直接翻译。** Liftoff 可能输出 `.` 相位，也可能调整基因边界。`liftoff_audit.json` 分列参考与迁移的 CDS 行数和相位缺失数。两份解压后的 FASTA 字节一致时，还统计基因坐标或链方向变化数。原始 GFF3 的缺失值保持原样。请用可信模型和序列证据核实阅读框及转录本边界。
- `preflight.json`、`commands.json`、`run.json`、`manifest.json`、日志及图文件保留审计信息。命令按实际参数记录，未使用随机种子的命令其 `seed` 为空。脚本、每个直接执行工具的版本和 SHA-256、谱系文件摘要、输入和结果摘要均可核对。回传压缩包及展开结果均限 1 GiB。超限时请在计算端核查原文件。
- “释放”只移除当前会话的暂存文件。已提交作业在 SSH 配置工作根或 Linux/WSL 的 `~/.local/share/phytoflow/assembly-jobs/` 下按任务标识保留输入与结果。本机保存作业历史。确认完成、备份和权限后再按所在单位规则处理。**归档可能含路径、序列与注释，共享前请审阅。**

## 离线脚本

这里生成可审计脚本包，不代表软件内置运行。在独立目录解压后，审阅 `README.txt`、`manifest.json` 和脚本，执行 `sha256sum --strict -c SHA256SUMS`，按清单逐项准备合法的数据库、软件及 `inputs/<步骤>/`。各步骤独立使用自己的输入。Bash 使用 `bash run.sh`，Slurm 从解压目录执行 `sbatch run.sh`。完成后用相同参数执行 `bash verify.sh`，再按 `M1_MAPPING.tsv` 核对。

| 模板 | 核对与回导 |
|---|---|
| [Hi-C 与 YaHS](https://github.com/c-zhou/yahs) | 确认 Hi-C BAM 对应同一组装，核对 scaffold FASTA 和 AGP 的名称与长度 |
| [EDTA](https://github.com/oushujun/EDTA) | 先核对改名，再将 GFF3 转为 BED4。起点减 1，终点不变，保留类别 |
| [BRAKER3](https://github.com/Gaius-Augustus/BRAKER) | 核对 RNA 与蛋白证据、许可和可写配置，配对导入软屏蔽组装及 GFF3 |
| [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper) | 数据库版本和蛋白 ID 与基因模型一致后再导入功能注释 |

再次启动时逐项核对上次输入、可执行文件及输出摘要，核验完成的步骤才会跳过。失败日志保留在 `runs/`。工具、资源或输入变化时请换用新解压目录。通过文件校验后仍须做生物学复核。

---

# M1 plant assembly, QC and annotation transfer

Open **Assembly, QC & annotation transfer** in Genome assessment. Existing assessment files can still be evaluated locally below this panel.

## Prepare and run

1. Choose a DNA assembly FASTA for QUAST and genome BUSCO, or 1–16 HiFi FASTQ/FASTA files for hifiasm followed by both checks. Plain and gzip files are supported. Use four-line FASTQ, matching sequence and quality lengths, and unique short ASCII assembly IDs. Optional Liftoff requires a reference FASTA and matching UTF-8 GFF3 with unique gene IDs, 1-based inclusive coordinates and no embedded FASTA.
2. For HiFi, give the expected haploid size in bp, ploidy and purge level. Use purge level 0 for haploids. Inputs below 100 Mb expected size use `-f 0`. Only sequence-bearing S records from the primary graph become contigs. The graph and link count are retained. Read depth and NGx depend on the expected size. Report subsets as subsets.
3. Direct execution supports haploid and diploid plants up to 500 Mb per assembly. Limits are 1 GiB per file and 1,020 MiB total for submission. Memory and disk estimates are advisory. Plan larger or polyploid assemblies separately on a cluster.
4. Use Linux, WSL Ubuntu-22.04 or a saved SSH profile with a verified host key and noninteractive authentication. The node needs Python 3.10+, QUAST, BUSCO, HMMER and Miniprot. Add hifiasm for assembly and Liftoff with minimap2 for transfer. Enter trusted absolute Linux bin directories without spaces, comma-separated. SSH accepts directories under the job root or its sibling `envs`. For example, a job root of `/work/jobs` can use `/work/envs/phytoflow_asm/bin`. Substitute your authorized directory.
5. Extract a complete, link-free BUSCO lineage at `busco_downloads/lineages/LINEAGE` under the job root or environment prefix. Match the lineage to the plant and its dataset configuration. BUSCO must support offline Miniprot. The worker uses `--offline` and adds `--opt-out-run-stats` when supported. [BUSCO introduced anonymous usage reporting in 5.6](https://busco.ezlab.org/busco_userguide). From 5.6 onward an unverified opt-out blocks the run.
6. Check permissions before transfer. **Check files and tools** stages local files and computes digests. SSH preflight sends the probe, parameters and input digests. Submission sends the selected files and repeats the checks. SSH uses `nice -n 10`, caps threads at the smaller of 8 and the profile limit, checks load before each stage and locks the job root for a single heavy job. Leave the lock file in place.
7. Job history shows the latest 30 local records. Wait for cancellation confirmation. After a disconnect, reconnect to the existing job before deciding whether another submission is needed. Only verified jobs offer **Import into M1**. Save the upstream ZIP and the M1 assessment ZIP separately.

## Interpret and retain

The desktop independently recounts FASTA records, length, longest sequence and N50 against QUAST at minimum contig length 1. M1 gap-split measures can differ. Both BUSCO reports must agree on lineage, marker count, status and tool version. Internal stop warnings are preserved. This run measures genome completeness only.

Liftoff exports the original GFF3, `gene_audit.tsv`, `low_support.tsv`, `unmapped_features.txt` and `liftoff_audit.json`. Missing measurements, weak mappings and reference genes absent from both outputs need review. Conflicting IDs block import. Zero mapped genes leave the annotation slot empty. **Verify reading frames before translating CDS.** Phase may be missing after transfer. The audit counts affected reference and target rows without inferring phase. For byte-identical uncompressed FASTAs it also counts changes to gene coordinates or strands.

The result archive retains tool versions and hashes, lineage and input digests, commands, logs and output checksums. Commands without an explicit seed record a null seed. Both compressed and expanded return sizes are limited to 1 GiB. Review larger outputs on the node. Release removes session staging only. Submitted inputs and results remain under the SSH job root or `~/.local/share/phytoflow/assembly-jobs/` on Linux/WSL. Follow local retention policy. Review paths, sequences and annotations before sharing archives.

## Offline templates

The generator builds scripts only. It sends no jobs and ships no sample data. Extract privately and review the README, manifest, licenses, software, databases and resource settings. Check `sha256sum --strict -c SHA256SUMS`, supply independent inputs per recipe, then run `bash run.sh` or `sbatch run.sh` from the extracted root. Use `bash verify.sh` with the same settings. Completed steps recheck input, program and output digests before being skipped. Changed settings or inputs require a fresh extraction. Retain failed attempts in `runs/`.

Follow `M1_MAPPING.tsv`. Pair YaHS scaffold FASTA with the matching AGP. Check renamed EDTA sequence IDs and convert its GFF3 intervals to BED4 by subtracting one from starts only. Pair BRAKER3 models with the soft-masked genome. Match eggNOG-mapper protein IDs to the annotation before importing functions. Scientific review is still required.
