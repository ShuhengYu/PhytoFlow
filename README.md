# PhytoFlow v0.6.0a3 · Alpha 3 试用版

A bilingual plant omics desktop workbench for RNA-seq, gene families and **31 offline chart types**. Compare up to three full differential expression tables in Gene evidence, inspect individual genes, and save a portable project with your filters and notes.

**[下载 v0.6.0a3 · Download](https://github.com/ShuhengYu/PhytoFlow/releases/tag/v0.6.0a3)**　·　[校验值 · SHA-256](https://github.com/ShuhengYu/PhytoFlow/releases/download/v0.6.0a3/SHA256SUMS.txt)　·　[基因证据指南](docs/EVIDENCE_v0.6.0a3_zh.md)　·　[绘图专题指南](docs/BIOCHART_v0.6.0_zh.md)　·　[更新记录](CHANGELOG.md)

| Platform · 平台 | Desktop archive · 程序包 | Start · 启动方式 |
| --- | --- | --- |
| Windows x64 | [PhytoFlow-Windows-x64.zip](https://github.com/ShuhengYu/PhytoFlow/releases/download/v0.6.0a3/PhytoFlow-Windows-x64.zip) | 完整解压，双击 `PhytoFlow.exe`，保留 `_internal` |
| macOS Apple silicon · M 系列 | [PhytoFlow-macOS-arm64.zip](https://github.com/ShuhengYu/PhytoFlow/releases/download/v0.6.0a3/PhytoFlow-macOS-arm64.zip) | 解压后将 `PhytoFlow.app` 移至「应用程序」 |
| macOS Intel | [PhytoFlow-macOS-x86_64.zip](https://github.com/ShuhengYu/PhytoFlow/releases/download/v0.6.0a3/PhytoFlow-macOS-x86_64.zip) | 解压后将 `PhytoFlow.app` 移至「应用程序」 |
| Linux x64 | [PhytoFlow-Linux-x64.tar.gz](https://github.com/ShuhengYu/PhytoFlow/releases/download/v0.6.0a3/PhytoFlow-Linux-x64.tar.gz) | 解压后运行 `./PhytoFlow/PhytoFlow`，可加 `--web` |

本版为公开试用版。默认沿用 0.6 试用工作区，与 [v0.5.2 稳定版](https://github.com/ShuhengYu/PhytoFlow/releases/tag/v0.5.2) 分开。自定义的 `PHYTOFLOW_DATA_DIR` 优先。请在退出前把需要保留的项目与图稿另存为 ZIP。项目含输入数据和备注，分享前请检查权限和隐私。

**快速体验**　打开「基因证据」，选择「达标未入图」，查看模拟基因 DemoA01。它在三份结果中均达标，按表达方差排第 15。将热图行数从 10 改为 15，再点「更新结果」。该基因会进入热图，三份结果共同达标的基因仍为 8 个。也可以在详情页把基因定位到火山图。

**First run**　Check the archive against the release checksum before extracting it. Keep the whole folder together. Windows uses Edge WebView2. Linux builds target Ubuntu 24.04 x86-64. Add `--web` to use a local browser. The programs have no publisher signature. The Mac builds are not notarized. Follow the Mac instructions below if necessary.

The preview has its own 0.6 workspace by default. Keep it separate from the stable workspace if setting `PHYTOFLOW_DATA_DIR`. The [standalone audit script](scripts/audit_evidence.py) checks saved gene evidence projects with the Python 3.10+ standard library. Run `python -I -S scripts/audit_evidence.py PhytoFlow_Evidence.zip`. To generate a simulated offline gallery with 15 views across seven topics, use `python scripts/build_biochart_examples.py dist/gallery_new` with a new output path.

Keep `RUNTIME_NOTICES.txt`, `RUNTIME_COMPONENTS.json` and `THIRD_PARTY_LICENSES.md` with the application. Look in `_internal` on Windows and Linux or `Contents/Resources` on macOS.

## Historical results and stable release

The numerical manuscript records use v0.5.1 and v0.5.2. They do not describe this preview. The refreshed [stable downloads](https://github.com/ShuhengYu/PhytoFlow/releases/tag/v0.5.2) use [aa59b29](https://github.com/ShuhengYu/PhytoFlow/tree/aa59b29850785bc77f5bd01dbdda5630d4fd744f), which postdates the original v0.5.2 tag. See the [scientific verification record](docs/review_v0.5.1/VALIDATION_zh.md).

### First launch on macOS · Mac 首次打开

Both v0.6.0a3 Mac executables have ad hoc signatures. They lack Apple Developer ID signatures and notarization, so macOS may block the first launch. The automated native window tests did not cover first launch after download on a user's Mac.

| About This Mac · 关于本机 | Download · 下载文件 |
| --- | --- |
| Apple silicon · Apple 芯片（M 系列） | `PhytoFlow-macOS-arm64.zip` |
| Intel processor · Intel 处理器 | `PhytoFlow-macOS-x86_64.zip` |

1. In Terminal, type `shasum -a 256` followed by a space, drag the **Mac ZIP** into the window and press Return. Compare all 64 characters with the same filename in the trusted release record. A match confirms file integrity only.
2. If you trust the source and your institution allows it, extract the ZIP, move `PhytoFlow.app` to Applications and open it. If the alert only says Apple cannot verify the developer or check the app for malware, choose **Done**. Follow [Apple's instructions](https://support.apple.com/en-us/102445) under **System Settings → Privacy & Security → Open Anyway** for PhytoFlow only.
3. **Stop** if the digest differs or macOS reports damage or malware. If the option is unavailable on a managed Mac, contact IT. Keep system protections enabled.

两个 Mac 版本均为临时签名，尚未使用 Apple Developer ID 签名或通过 Apple 公证。首次启动时系统可能拦截应用。自动化窗口测试未覆盖用户下载后的首次启动。

1. 在「终端」输入 `shasum -a 256` 并加一个空格，拖入上表对应的 **Mac 安装包 ZIP** 后回车。与可信发行记录中同名文件的 64 位摘要逐位核对。摘要一致只说明文件相同。
2. 确认来源可信、摘要一致且单位允许后，解压并将 `PhytoFlow.app` 移至「应用程序」再打开。仅当提示 Apple 无法验证开发者或无法检查是否含恶意软件时，点「完成」，再按 [Apple 官方说明](https://support.apple.com/zh-cn/102445) 前往「系统设置 → 隐私与安全性」，仅对 PhytoFlow 选择「仍要打开」并确认。
3. **摘要不符、提示已损坏或检测到恶意软件时，请停止操作。** 受管理的 Mac 若无此选项，请联系单位 IT 人员。请保留系统安全保护。

## Start from a checkout

Use Python 3.10 or later and an activated virtual environment. Run these commands in the repository root.

```sh
python -m pip install -r requirements.txt
python -m phytoflow.main
```

Use `python -m phytoflow.main --web` to launch in the default browser. For a packaged build, verify the archive SHA-256 against the release record before extracting the entire directory. Keep the executable together with its dependencies. Follow your institution's rules for unsigned packages.

## First analysis

1. Select the built-in local RNA demonstration, run preflight, then start the job. This uses synthetic data and the demo quantifier.
2. Open the completed report, inspect the count matrix and compare the recorded method with your selection. Replot at a second threshold. Each replot is saved below `results/replots` and the original analysis remains available.
3. For your own data choose one of the routes below. Use exactly two groups. A sample sheet needs unique `sample` and `condition` columns. For reads, add `fastq_1` and, for paired data, `fastq_2`. Use absolute paths accessible in the execution environment. The upload option stages the listed desktop libraries and rewrites the paths for the worker.
4. For a family analysis, supply reference FASTA and GFF3/GTF from the same assembly, a profile HMM, and optionally a completed expression job with matching locus identifiers. Check the matched and untested counts and the interval provenance before interpreting the heatmap.

| Task | Local desktop | SSH Linux |
| --- | --- | --- |
| Real reads | Native Kallisto on PATH | fastp, Salmon or HISAT2 plus samtools and featureCounts |
| Differential expression | Python moderated t test | R with DESeq2 or edgeR |
| Protein family | HMMER, MAFFT and UPGMA | HMMER and/or BLAST seed, MAFFT, FastTree or IQ-TREE |
| Charts | Paste, import or use job results | Rendered on the desktop |

For SSH, first verify the host identity using your normal OpenSSH setup. The app uses batch mode and strict known-host checking. Add your own server profile, an absolute writable Linux work directory, the Conda base and three environment names. Probe the profile before starting. Use Reconnect on an existing job after a connection loss. Creating a new job creates a separate run.

For a count matrix, use unique gene IDs in the first column followed by nonnegative integer counts. The remaining columns must match the sample sheet exactly. Do not supply TPM or CPM. The paired-end guard checks a prefix of up to 2,000 pairs per library. For tagged libraries use appropriately processed gene counts. The annotation table requires `gene_id`, `term_id`, `term_name` and optionally `ontology`, in that order. Convert native GAF and eggNOG output first.

## Results and limitations

The R worker now converts gene-level Salmon TPM to scaled counts before fitting. It uses unrounded effects and adjusted P values for DEG selection. Over-representation uses the genes with valid statistics and retains zero-hit terms in the correction. The local and remote statistical models differ. A replot changes selection thresholds on an existing fit.

| Contrast | Primary DESeq2 calls | Alignment-based DESeq2 calls | Shared |
| --- | ---: | ---: | ---: |
| B. napus 2205, 24 h vs 0 h under NaHCO3 | 15,489 | 16,893 | 13,482 |
| B. rapa BL3F3, CC vs KK | 257 | 331 | 169 |

The [original B. napus study](https://www.mdpi.com/2073-4425/13/8/1493) used line 2205 in this subset. Darmor-bzh v10 is the mapping reference. The [B. rapa study](https://pubmed.ncbi.nlm.nih.gov/37199824/) compared nvQTL7 genotypes. The Arabidopsis analysis uses published [GSE289280](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289280) counts for ten wild-type samples, yielding 8,870 DESeq2 calls and 117 significant GO terms. The [supplement](manuscript/Supplementary_Information.md) lists the individual accessions, count sensitivity and historical thread settings.

Inferred transcript intervals do not establish true exon boundaries. Protein-family calls, distance classes, Ka/Ks ratios and promoter matches are exploratory. The workbench supports a two-group comparison. It does not resolve homeolog-specific read allocation or infer genome duplication from synteny.

## Rebuild the paper and check the software

```sh
python -m pytest -q
python -m pip install "python-docx>=1.1"
python scripts/build_v05_manuscript_figures.py
python scripts/export_manuscript.py
```

The figure script reads [validation.json](docs/review_v0.5.1/validation.json) and the motif library. It replaces only the marked Markdown tables. Edit narrative text in the [manuscript](manuscript/PhytoFlow_Manuscript_Draft.md) and supplement. The exporter reads both source files and bundles only the linked images. Historical Sprint B launchers require the original laboratory environment. The internal count-level replay package and the original reads are separate from this checkout.

## Check the packaged interface

After building the desktop folder, run `python scripts/smoke_desktop.py dist --ui` from the checkout. The optional UI test needs Node.js, Playwright and a Chromium browser on the development machine. Set `PHYTOFLOW_BROWSER=chrome` to use an installed Chrome. End users do not need Node.js or Playwright.

The check launches the packaged service with a temporary data directory and tests both demo workflows, gene evidence projects, all 31 chart previews, filtering, zoom, export state and responsive layouts in Chinese and English. It uses a browser and leaves verification of the native window and platform file dialogs to a separate desktop test.

The [follow-up validation](docs/review_v0.5.2/VALIDATION_zh.md) distinguishes native UI
checks, saved-file checks and plant reprocessing from the results of the original release.
See the [comparison guide](scripts/compare/README.md) for the experiments behind Tables S7–S10.

## Replay a BioChart export from v0.6.0a3

Each newly exported chart ZIP includes the plotting table, settings, rendering modules,
license, pinned direct Python requirements and a bilingual README. Review the table and
recipe before sharing. In a compatible fresh Python environment, extract the whole ZIP,
install its requirements and run `python reproduce_chart.py`. Rendering is offline once
the dependencies are installed. The desktop executable and a source checkout are not needed.
Older ZIPs do not acquire the new runtime automatically. Re-export them with the updated build.

The script verifies the exact bytes and shape of the normalized table. Preserve line endings
when moving it between operating systems. Review `import_warnings` in `recipe.json` for limits
that applied during import. The table in the ZIP contains all retained rows, including rows
that may be hidden in a plot. The new files are written to `reproduced/` beside the launcher.

Open an exported ZIP in the chart gallery to edit it without executing bundled code. Cross-platform recomputation of log values can differ at the last few digits. A checksum mismatch still stops strict script replay. See the [comparison rules](docs/EVIDENCE_v0.6.0a3_zh.md) before opting in to a separate roundoff report.

## License

[MIT](LICENSE) covers the application. External software and reference data retain their own [licenses and citation requirements](THIRD_PARTY_LICENSES.md).
