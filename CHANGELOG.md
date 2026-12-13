# Changelog

All notable changes to **PhytoFlow** are documented in this file.

## [v0.6.0a3] — 2026-12-13

**Alpha 3 · 公开试用版**　请按处理器选择下方的桌面包。Apple M 系列选 `macOS-arm64`，Intel Mac 选 `macOS-x86_64`。下载完整程序包并核验 `SHA256SUMS.txt`。Windows 和 Linux 请保留整个目录。Mac 解压后将应用移至「应用程序」。本版未使用 Apple Developer ID 签名，未公证。请参阅 [Mac 首次启动与校验说明](https://github.com/ShuhengYu/PhytoFlow/blob/v0.6.0a3/README.md#first-launch-on-macos--mac-首次打开)。若系统提示损坏、恶意软件或哈希不符，请停止使用。

- 新增基因证据工作区。并排查看最多三份差异结果，区分未受检与未达标，按基因查明热图选行原因，添加备注并保存项目。
- 工坊现有 31 类离线图，含 7 个植物研究专题、15 种专题视图。支持回开图稿 ZIP、火山图定位和图中数据核查。
- 修正临界数值判定和跨平台复现提示。项目和图稿均含数据，分享前请检查权限。默认使用独立的 0.6 试用目录。

**English**　Compare gene-level evidence, annotate candidates, reopen plot bundles, and audit project statistics with Python's standard library. This alpha adds seven plant visualization topics and 15 views. It retains strict checks on exported tables and reports small platform differences in derived display values. The preview uses a separate workspace by default.

[基因证据 · Gene evidence](https://github.com/ShuhengYu/PhytoFlow/blob/v0.6.0a3/docs/EVIDENCE_v0.6.0a3_zh.md) · [绘图专题 · Charts](https://github.com/ShuhengYu/PhytoFlow/blob/v0.6.0a3/docs/BIOCHART_v0.6.0_zh.md) · [稳定版 · Stable v0.5.2](https://github.com/ShuhengYu/PhytoFlow/releases/tag/v0.5.2)

## [v0.5.2] — 2026-12-12

- Redesigned the bilingual desktop interface, workflow summaries, job history, server setup and plugin navigation.
- Open the plot studio directly in the 24-chart gallery, filter by use, save favorites locally and preview figures alongside their settings.
- Invalidate old checks and exports when inputs change. Preserve SSH transfer checks across patch versions.
- Verify extracted desktop archives on Windows x64, Linux x64 and both Mac architectures with both demos and all 24 chart previews in Chromium. Publish the verified archives with SHA-256 checksums.
- Retain the v0.5.1 manuscript and scientific validation snapshot unchanged.

## [v0.5.1] — 2026-12-12

This release supersedes the scientific interpretation and numerical summaries below for v0.5.0. Existing jobs are preserved. Rerun RNA analyses to apply the new count definition and enrichment background.

- Corrected PRJNA682529 to the line 2205 NaHCO3 time course. Refit nine archived analyses. The primary Salmon input now uses scaled TPM. The four summed-estimate fits remain sensitivity analyses.
- Removed pre-selection rounding and cross-unit expression filters in manuscript comparisons. Limited primary over-representation to tested genes and retained the full eligible term table.
- Enforced sample and count matching, paired library checks and mode-specific method validation. Shared the transcript interval parser across RNA and protein workflows.
- Added original annotation snapshots, versioned replots and threshold-aware family links. Repaired adjusted-P column inference.
- Added strict SSH host verification, staged downloads with result checksums, reconnect controls, disk-backed uploads and explicit library path remapping. New installations have no laboratory server profile.
- Rebuilt manuscript tables and figures from a frozen snapshot. Word and LaTeX now share the Markdown source. See [v0.5.1 verification](docs/review_v0.5.1/VALIDATION_zh.md).

## [v0.5.0] — 2026-12-12

### Added
- **Gmove Exon-less `CDS + UTR` Reconstruction**: Automatic contiguous `CDS + UTR` interval merging in both `phytoflow/core/preflight.py` and `plugins/plant-rnaseq/scripts/run_rnaseq_remote.py` for exon-less Genoscope/Gmove plant GFF3s (verified 100% recovery of all 108,190 loci on BnaOmics *Brassica napus* Darmor-bzh v10).
- **3′-Tag / UMI Paired-End Protocol Guard (`PROTOCOL_3PRIME_MISMATCH`)**: Pre-alignment check in `preflight.py` and `run_rnaseq_remote.py` blocking asymmetric poly(T)10 / mate-length 3′-UMI libraries before `fastp` and directing users to Matrix mode.
- **First-Class Remote Matrix Route (`input_type="matrix"`)**: Direct server-side `DESeq2`/`edgeR` + full-universe GO/KEGG enrichment for author UMI/count tables, emitting honest `cpm_matrix.tsv` without fabricating TPM.
- **Physical Opposite-Strand Cis-Element Deduplication**: Emits `cis_elements_canonical_sites.tsv` collapsing opposite-strand reverse-complement pairs (e.g., MeJA `CGTCA-motif`/`TGACG-motif` → `MeJA_CGTCA_TGACG`) alongside raw strand hits.
- **M2 Identity Separation**: Explicit three-column separation (`project_id`, `gene_id`, `official_symbol`) in `family_members.tsv`.
- **Full Real-Server Sprint B Revalidation & v0.5.0 Manuscript Suite**:
  - 19.39 GB allotetraploid *B. napus* `PRJNA682529` (`Salmon` vs `HISAT2+featureCounts` $r=0.9823$, `DESeq2` vs `edgeR` $r=0.99996$, 0 sign flips; linked 291-member `BnaWRKY` with balanced A/C subgenome response).
  - Full 10-WT *A. thaliana* `GSE289280` Author-UMI Matrix validation (8/8 canonical markers incl. `WRKY53`/`WRKY6`; linked `AtWRKY` & `AtNAC`).
  - 1.05 GB diploid *B. rapa* `PRJDB14827` standard-PE dual-engine validation ($r=0.9661$ / $0.9997$, 0 sign flips) + 5-portal real production M2 worker benchmark (`75.0–135.3 s`).

### Fixed (Sprint A Scientific & Engineering Hardening)
- **Nei–Gojobori (1986) $K_a/K_s$ Stop-Codon Bias**: Excluded stop-codon point mutations per codon position per Nei & Gojobori (1986) Eq. 1 (`127/127` exact `Sd`/`Nd` match vs `KaKs_Calculator 2.0 -m NG`; $K_a/K_s$ $r=0.9989$; removed spurious `"Purifying selection"` labels on saturated/$K_s \approx 0$ pairs).
- **Full-Universe GO BH FDR & Preserved DESeq2 `NA`**: Included $k=0$ eligible GO terms in BH multiple-testing denominator $m$ and preserved explicit `de_status` diagnostics (`ok`, `all_zero`, `independent_filtered`, `cooks_outlier_or_untested`).
- **3-Way `gene:` Prefix Parity**: Harmonized Ensembl Plants `gene:` stripping across `preflight.py`, M1, and M2.
- **Zero Silent Fallbacks**: Local non-demo M2 without HMM/FASTA raises explicit `RuntimeError`; 1-sample/group Python DE outputs `padj = NaN` (`no_replicates`).
- **BioChart Gallery P0 Fixes**: Strict `padj` separation in Volcano (refuses to masquerade raw `pvalue` as FDR), exact 15-region 4-set Venn ellipse geometry, full-data 50k+ histogram ZIP export, uncapped 501+ sample PCA with exact 95% $\chi^2_2$ ellipse, Bray–Curtis PCoA guards, `"Other"` aggregation before 100% stacked-bar normalization, separate Pearson/Spearman $P$-values in scatter, `NA` gray cells in correlation heatmap, unclipped linkage in clustered heatmap, natural sort + 9+ groups in chromosome map, and monotonic preview revision export lock.
- **Security & Thread Safety**: Scoped read-only HMAC `file_token` (rejecting master `api_token` in `?token=` with HTTP 401), `Cache-Control: no-store` on `/`, and shared global `MPL_RENDER_LOCK` (`69/69 pytest` passing).

## [v0.4.0] — 2026-12-11
- Added 24-tool 100%-offline **BioChart Gallery** with 4 input modes (`.xlsx`/`.csv`/`.tsv`, clipboard paste, plant demo templates, 1-click job-artifact import) and Illustrator SVG / TrueType PDF / 300–600 DPI PNG / script ZIP export (`50/50 pytest`).

## [v0.3.0] — 2026-12-11
- Redesigned desktop workbench UI, interactive table explorer, bilingual i18n/theme toggle, scoped read-only artifact links, and added macOS Intel x86\_64 CI target.

## [v0.2.0] — 2026-12-11
- Completed M1–M4 plant multi-omics workbench, initial RNA-seq & Gene Family pipelines, standalone Windows bundle, and initial manuscript draft.
