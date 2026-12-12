# PhytoFlow v0.5.1 修正与验证记录

2026-12-12，基线为 v0.5.0（c7382f5）及交接文档（9ed54c3）。本次仅在本地准备补丁。保留原标签、历史作业和 [Sprint B 汇总](../review_v0.4.0/sprint_b_revalidation_summary.json) 作为证据。旧汇总的材料、处理描述和统计数值已被本记录及 [v0.5.1 数据快照](validation.json) 取代。已有报告保留原口径，必须重新拟合才能采用新的计数定义。

## 对照 [v0.5.0 复审](../review_v0.5.0/REVIEW_zh.md)

| 事项 | 本次处理与证据 | 限制 |
| --- | --- | --- |
| P0.1 研究设计 | 按[原研究](https://www.mdpi.com/2073-4425/13/8/1493)修订 PRJNA682529。耐受系 2205 幼叶，75 mmol/L NaHCO₃，24 h 相对 0 h。选用 18 库中的 6 库，每组 3 个重复，每个重复混合 10 株。Darmor-bzh v10 用于比对。 | 无同步未处理对照，无法分离时间效应或推断耐受机制。 |
| P0.2 差异表达 | 用未舍入的效应量与校正 P 值判定显著。只修精度时，油菜 HISAT2 + DESeq2 从 16,895 修正为 16,893，原计数 Salmon + edgeR 从 17,876 修正为 17,875。下表另含 Salmon 输入变化。 | 阈值为绝对 log₂ 倍数变化 ≥ 1 且校正 P < 0.05。 |
| P0.3 富集 | 拟南芥用具有有效检验结果的 20,283 个基因作背景。2,382 个合格词条中包含 70 个零命中，BH 校正后 117 个显著。全部 37,336 行和有注释的已检验基因分别得到 615、103 个。 | 后两者为敏感性分析。快照 ora 中的 exported 记录旧输出行数，当前全表以 eligible 和复算记录为准。 |
| P0.4–5 方法与输入 | 前后端按运行模式限制选择，真实模式缺依赖时停止。逐库检查双端配对，计数矩阵与样本一一匹配，拒绝重复、缺列、多列、负数、非整数和零库。 | 每库抽查前 2,000 对。桌面端采用 Python moderated t，Linux 端运行 DESeq2 或 edgeR。 |
| P0.6 转录本 | M1、M2 共用区间解析，保留明确外显子、CDS 与 UTR 并集、仅 CDS 或仅 UTR 的来源。检查跨染色体、混链、越界及不完整覆盖。[油菜家族实跑](worker_checks.json)的 291 个 WRKY 成员未变，两模块结构差异由 186 个降至 0。 | 186 个来自并集，105 个只有 CDS。7 个与注释属性冲突。108,190 个模型中有 5,653 个长度和 2,411 个外显子数与来源属性不符。推断区间不能证明真实剪接边界。 |
| P0.7 图表与精度 | [127 对原始比较](../review_v0.5.0/ng86_pairs.tsv)中，两个指标同时满足 10⁻³ 容差的有 127 对，满足 10⁻⁴ 的有 65 对。分别报告交集、相关性样本量和历史线程。 | 受打印精度限制。重复 MAFFT 的差异仍未归因。 |
| P0.8 投稿输出 | [正文](../../manuscript/PhytoFlow_Manuscript_Draft.md)和[补充材料](../../manuscript/Supplementary_Information.md)作为 Word、LaTeX 唯一稿源。核对 11 张表和 5 张图，建立计数级复算包。 | 外部审稿访问、再分发许可及作者声明尚待落实。 |
| P1 交互及传输 | 重绘保存独立目录和原注释，家族联动使用实际阈值，绘图避免把未校正列误认成 FDR。SSH 上传使用磁盘暂存，下载校验后切换，加入重连入口，移除新安装的预设实验室配置。 | 合成数据实测涵盖传输与重绘。断网恢复、取消及跨系统原生窗口仍需人工验收。 |

## 数值与实跑范围

Salmon 主分析参考 [scaledTPM 定义](https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html)，在 Python 中按基因合计 TPM，再按该库估计片段总数缩放并取整。原始估计片段求和保留作敏感性分析。HISAT2 路线用 featureCounts。比较效应量时去掉跨方法均值门槛。

| 比较 | Salmon + DESeq2 | HISAT2 + DESeq2 | 交集 | Jaccard | Salmon + edgeR |
| --- | ---: | ---: | ---: | ---: | ---: |
| 油菜 2205，24 h 对 0 h | 15,489 | 16,893 | 13,482 | 0.7133 | 16,506 |
| [白菜 BL3F3，CC 对 KK](https://pubmed.ncbi.nlm.nih.gov/37199824/) | 257 | 331 | 169 | 0.4033 | 121 |

- 油菜 WRKY 中有 73 个符合主分析阈值，65 个上调、8 个下调。白菜 Salmon + edgeR 在原计数下为 440 个，说明结论受计数定义影响。[拟南芥 GSE289280](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289280) 的 10 个野生型样本使用公开计数，DESeq2 和 edgeR 分别检出 8,870 和 9,204 个。
- 归档输入重新拟合 9 组。独立目录解压复算包后，[复算 13 组](replay.json)的 DEG 数全部相符，9 份主分析 DE 表及拟南芥 GO 全表 SHA-256 与预期一致。其余 4 份校验显著基因数。[16 个参考文件摘要](reference_files.json)用于定位输入版本。
- [服务器复跑](worker_checks.json)包括白菜从 FASTQ 到 Salmon 差异分析、白菜从既有 BAM 重新计数到差异分析，以及油菜从基因组、GFF 和 HMM 开始的家族分析。其余 RNA 作业复用归档输入，未逐库重新比对。
- 通过 JobManager 提交 80 基因的合成计数任务，回传结果并生成 HTML。绝对效应量阈值 1 → 2 → 1 时，上调/下调依次为 16/15、14/12、16/15，富集词条为 5、4、5。恢复阈值后结果表与初次相同。

## 复现顺序

在仓库根目录使用 Python 3.10 或更高版本执行。图表和论文导出可直接读取仓库中的快照。

```sh
python -m pip install -r requirements.txt
python -m pip install "python-docx>=1.1"
python scripts/build_v05_manuscript_figures.py
python scripts/export_manuscript.py
python -m pytest -q
```

内部计数复算需先解压 PhytoFlow-0.5.1-review-data.zip，在解压目录执行下列命令。使用空的新输出目录，Rscript 在 PATH 中。本次环境为 R 4.5.3、DESeq2 1.50.2 和 edgeR 4.10.7。不同软件版本可能影响文本精度及文件摘要。

```sh
python replay_v051.py replay --out results --sensitivity
```

维护者可通过 [refit_v051.py](../../scripts/refit_v051.py) 读取原始作业和 quant.sf，使用 [collect_v051.py](../../scripts/collect_v051.py) 汇总本地归档，再用 [replay_v051.py](../../scripts/replay_v051.py) 的 pack 子命令打包。各脚本的 --help 列出参数。[check_v051_workers.py](../../scripts/check_v051_workers.py) 对比原作业和独立复跑目录。仅有源码无法还原归档输入。

## 本地验收与发布条件

- Windows 自动测试 109 项通过。四条警告包括一条 Starlette 测试依赖弃用提示和三条脏注释测试预期提示。对已解压的发行目录执行 `python scripts/smoke_desktop.py dist/v0.5.1`，本机服务返回 0.5.1。
- Word 转 PDF 检查正文 9 页、补充材料 5 页。Tectonic 编译两份 TeX，未见溢出版心的警告，Windows 上仍有字体映射路径提示。打包时保留 Word、PDF、Overleaf、Markdown 和独立图件。
- 本地发行文件和 SHA256SUMS.txt 位于 dist/v0.5.1，不随 Git 入库。原生窗口、macOS 与 Linux 包、四端 CI 和签名尚未完成验收。
- **投稿前**由作者确认通信邮箱、贡献、资金及利益声明，安排审稿人能访问的代码与数据入口。**公开前**检查历史内容和环境路径，核清第三方计数、注释、参考及附带软件的再分发条件。内部复算包禁止默认附到公开发布中。
