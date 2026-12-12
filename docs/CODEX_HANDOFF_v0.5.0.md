# PhytoFlow v0.5.0 — Handoff & Verification Brief for Codex

> **Purpose**: Complete status handoff summarizing all Sprint A (P0/P1 code & statistical hardening), Sprint B (real-server revalidation including 19.39 GB allotetraploid *Brassica napus* `PRJNA682529`), and Sprint C (manuscript/figures/Word/LaTeX rebuild & `v0.5.0` 4-platform GitHub Release) completed directly in response to `docs/review_v0.4.0/REVIEW_zh.md`.

---

## 1. Repository & Release State

- **Workspace**: `F:\PhytoFlow` (isolated Python 3.13.3 venv: `F:\PhytoFlow\.venv`)
- **GitHub Repository (Private)**: `https://github.com/ShuhengYu/PhytoFlow`
- **Release Tag & CI**: **`v0.5.0`** (`https://github.com/ShuhengYu/PhytoFlow/releases/tag/v0.5.0`)
  - CI Run `48958466544`: **8/8 jobs green** (`ubuntu-latest`, `macos-latest`, `windows-latest` all passed `69/69 pytest`; all 4 standalone desktop bundles built & attached: `PhytoFlow-Windows-x64.zip`, `PhytoFlow-macOS-arm64.zip`, `PhytoFlow-macOS-x86_64.zip`, `PhytoFlow-Linux-x64.tar.gz`).
- **Key Commits since `v0.4.0` (`c26eb92`)**:
  1. `950e514` — **Sprint A**: Eliminated all silent fallbacks, fixed all P0/P1 stats, NG86 $K_a/K_s$, 4-set Venn, BioCharts, `file_token` isolation & global `MPL_RENDER_LOCK` (`68/68 pytest`).
  2. `baa507f` — **Sprint B (Parts 0, 1, 2, 4)**: Real-server revalidation on `gls` (127-pair NG86 audit, 3′-UMI PE guard + 10-WT `GSE289280` Author-UMI Matrix DE/M2, 5-portal real production M2 worker, 1.05 GB diploid *B. rapa* `PRJDB14827` standard-PE dual-engine).
  3. `b21681a` — **Gmove GFF3 Fix + Sprint B Part 3**: Automatic contiguous `CDS + UTR` exon reconstruction for exon-less Gmove plant GFF3s (`preflight.py` & `run_rnaseq_remote.py`, parity test added -> `69/69 pytest`) + full **19.39 GB *Brassica napus* Darmor-bzh v10 `PRJNA682529 pilot_6`** dual-engine M1 + linked `BnaWRKY` M2 revalidation.
  4. `c7382f5` — **Sprint C (`v0.5.0` Release)**: Regenerated all publication SVG/PNG figures (`scripts/build_v05_manuscript_figures.py`), rewrote `manuscript/PhytoFlow_Manuscript_Draft.md` & `Supplementary_Information.md`, exported Word (`.docx`) & LaTeX/Overleaf ZIP (`scripts/export_manuscript.py`), bumped version to `0.5.0`, updated `README.md` & `CHANGELOG.md`.

---

## 2. Point-by-Point Closure of `docs/review_v0.4.0/REVIEW_zh.md` Findings

| Review Finding (v0.4.0) | Fix Implemented (v0.5.0) | Verification / Regression Test |
| :--- | :--- | :--- |
| **`PRJNA1222333` is a 3′-UMI/poly(T) library (not standard PE) & wrong SRA IDs in manuscript** | Added `check_pe_library_protocol()` (`PROTOCOL_3PRIME_MISMATCH`) in both `preflight.py` and `run_rnaseq_remote.py`; added first-class remote `matrix` route emitting honest `cpm_matrix.tsv`; replaced flagship raw-PE case with **19.39 GB *B. napus* `PRJNA682529`** + **1.05 GB *B. rapa* `PRJDB14827`**; corrected `GSE289280` (`GSM8788316..25`, all 10 WT) & `SRR32309061..67` accessions. | Real `gls` negative control blocked `PRJNA1222333` PE FASTQs in **10.0 s** (`R1 poly(T)10 = 95.7%` vs `R2 = 1.9%`); 10-WT Author-UMI Matrix recovered **8/8 canonical markers** (including `WRKY53` +2.35 & `WRKY6` +1.60). |
| **Gmove exon-less GFF3 (discovered during `PRJNA682529` run on BnaOmics Darmor-bzh v10)** | BnaOmics Darmor-bzh v10 has `108,190 mRNA + 491,921 CDS + 105,551 UTR` and **0 explicit `exon`/`gene` rows**. Added contiguous `CDS + UTR` exon merging in `preflight.py` & `run_rnaseq_remote.py`. | `test_gmove_exonless_cds_utr_reconstruction_parity` (exact 980 bp / 3 exons on `A01p00020.1_BnaDAR`) + 100% recovery of all **108,190** genes in `Salmon` & `HISAT2+featureCounts`. |
| **NG86 $K_a/K_s$ stop-codon denominator bias (`-0.0306` offset) & `"Purifying selection"` label on saturated pairs** | Excluded stop-codon point mutations per codon position per Nei & Gojobori (1986) Eq. 1 in `gene_family.py` & `run_genefamily_remote.py`; explicit `status` diagnostics (`ok`, `saturated_ks_gt2`, `jc_saturated_ks`, `ks_near_zero`); removed unverified selection labels. | `scripts/run_sprint_b_part0_ng86_audit.py`: **127/127 exact `Sd`/`Nd`** ($10^{-4}$) vs `KaKs_Calculator 2.0 -m NG`; 68 reliable ($K_s \le 2$) pairs: $K_a$ $r=0.999972$, $K_a/K_s$ $r=0.998949$ ($\rho=0.998053$, mean diff `+0.0102`); spotlight `AT1G69810__AT5G15130` error cut 38×–53×. |
| **5-species stress test used embedded standalone script instead of real M2 production worker + `gene:` prefix missing in M2 worker** | Synchronized `_normalize_plant_gene_id()` across `preflight.py`, M1, and M2 (`gene:` stripped everywhere); ran all 5 portals through real `JobManager` + `run_genefamily_remote.py` (full 7 stages). | `scripts/run_sprint_b_part2_5species_worker.py`: **5/5 PASS** in 75.0–135.3 s (`NCBI RefSeq` 72, `Ensembl Plants` 175, `NGDC/GWH` 288, `BRAD` 297, `BnaOmics` 291), **0 residual `gene:` IDs**. |
| **GO BH omitted `k=0` eligible terms; DESeq2 `NA` coerced to `1.0`; Matrix mode fabricated TPM** | Included all eligible $5 \le K \le 1500$ terms (incl. $k=0$) in BH denominator $m$ in `run_deseq2_enrich.R`; preserved `de_status` (`ok`, `all_zero`, `independent_filtered`, `cooks_outlier_or_untested`); Matrix mode writes `cpm_matrix.tsv` only. | Verified on 10-WT `GSE289280` (`2,607` eligible terms, `615` FDR<0.05) vs exact R `stats::fisher.test` + `p.adjust("BH")`: max $|\Delta\log_{10} p| = 4.26\times 10^{-14}$, max $|\Delta\log_{10} p_{\text{adj}}| = 5.68\times 10^{-14}$. |
| **M2 nomenclature overwrite & opposite-strand MeJA cis double-counting** | Separated `project_id` (`PF_AtWRKY_058`), `gene_id` (`AT5G13080`), `official_symbol` (`WRKY75`); added `cis_elements_canonical_sites.tsv` collapsing opposite-strand reverse-complement loci (`MeJA_CGTCA_TGACG`). | Verified in Part 1C/1D/2: `AtWRKY` cis `1,444 -> 1,304` (MeJA `280 -> 140`); `AtNAC` `2,186 -> 1,965`; `B. napus` `5,693 -> 5,166`. |
| **All 7 BioChart Gallery & Local Engine P0 defects (`recheck.py` probes)** | Fixed Volcano `pvalue`→`padj` masquerade, 1-vs-1 Python DE (`padj=NaN`), 50k+ histogram ZIP truncation, 4-set Venn `ABD`/`ACD` swap (0/15 ellipse mismatches), 501+ sample PCA cap & exact 95% $\chi^2_2$ radius, local non-demo M2 silent fallback, PCoA guards, stacked-bar `"Other"` order, scatter separate Pearson/Spearman $P$, corr-heatmap `NA` gray cells, unclipped clustered heatmap linkage, natural chrom sort & 9+ groups, monotonic `bcState.rev` export lock. | All locked in `tests/test_sprint_a_regressions.py` (**69/69 `pytest` passing, 0 PhytoFlow warnings**). |
| **Security & Concurrency (`file_token`, `Cache-Control`, `MPL_RENDER_LOCK`)** | Rejected master `api_token` in `?token=` with HTTP 401; added `Cache-Control: no-store` on `/`; shared global `MPL_RENDER_LOCK` (`phytoflow/core/mpl_lock.py`). | Verified in `tests/test_api_security.py` & `tests/test_sprint_a_regressions.py`. |

---

## 3. Master Ground-Truth Data & Manuscript Artifacts to Inspect

1. **Consolidated Sprint B Real-Server Audit JSON (version-controlled)**:
   - `docs/review_v0.4.0/sprint_b_revalidation_summary.json`
   - `manuscript/figures/external_accuracy_benchmark_v05.json`
2. **Sprint B Reproduction Scripts**:
   - `scripts/run_sprint_b_part0_ng86_audit.py`
   - `scripts/run_sprint_b_part1_arabidopsis.py`
   - `scripts/run_sprint_b_part2_5species_worker.py`
   - `scripts/run_sprint_b_part3_brassica_prjna682529.py`
   - `scripts/run_sprint_b_part4_brapa_pe_dual_engine.py`
3. **Sprint C Manuscript, Figures & Exports**:
   - `manuscript/PhytoFlow_Manuscript_Draft.md`
   - `manuscript/Supplementary_Information.md`
   - `manuscript/word/PhytoFlow_Manuscript.docx` & `PhytoFlow_Supplementary_Information.docx`
   - `manuscript/latex/PhytoFlow_Manuscript.tex`, `Supplementary_Information.tex`, `references.bib`, `PhytoFlow_Overleaf_Bundle.zip`
   - `manuscript/figures/Fig1_Bnapus_PRJNA682529_MultiOmics.png` (`.svg`), `Fig2A_GSE289280_10WT_Volcano.png`, `Fig2B_GSE289280_10WT_GO_Enrichment.png`, `Fig3*`, `Fig4*`, `Fig_Benchmark_Summary.png`, `FigS1_External_GoldStandard_Validation.png`, `FigS2A/S2B`
   - `scripts/build_v05_manuscript_figures.py` & `scripts/export_manuscript.py`
4. **Raw Local Sprint B Job Stores (gitignored, on `F:`)**:
   - `case_studies/sprint_b_revalidation/part0_ng86_kaks_audit.json`
   - `case_studies/sprint_b_revalidation/part1_arabidopsis_audit.json` & `part1d_atnac_linked_10wt_audit.json` & `bench_gse289280_3way.json`
   - `case_studies/sprint_b_revalidation/part2_5species_production_m2_audit.json`
   - `case_studies/sprint_b_revalidation/part3_brassica_prjna682529_pilot_6_audit.json`
   - `case_studies/sprint_b_revalidation/part4_brapa_prjd14827_dual_engine_audit.json`

---

## 4. Open Items for Codex's Next-Round Review (Optional `v0.5.1` / Submission Polish)

1. Cross-verify every number, accession, table cell, and biological claim in `manuscript/PhytoFlow_Manuscript_Draft.md`, `manuscript/Supplementary_Information.md`, and `scripts/export_manuscript.py` against `docs/review_v0.4.0/sprint_b_revalidation_summary.json` and the production scripts (`preflight.py`, `run_rnaseq_remote.py`, `run_deseq2_enrich.R`, `run_genefamily_remote.py`).
2. Audit `v0.5.0` UI/UX and code quality for any remaining P1/P2 edge cases before final *Plant Methods* submission and switching the GitHub repository from Private to Public.
3. Author-supplied placeholders still pending in manuscript before submission: author emails (`corresponding_email@ncst.edu.cn`, `first_author_email@ncst.edu.cn`) and NSFC/provincial grant numbers.
