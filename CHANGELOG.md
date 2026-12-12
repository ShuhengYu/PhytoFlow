# Changelog

All notable changes to **PhytoFlow** are documented in this file.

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
