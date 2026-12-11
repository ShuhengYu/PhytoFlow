# Stage M2 — README (One-Click Plant Gene Family Analysis & Native RNA-seq Linkage)

## 1. Stage Objective
Deliver **PhytoFlow v0.2.0 (M2)** — turning PhytoFlow from a single-omics RNA-seq tool into an integrated **Plant Transcriptomics + Gene Family Multi-Omics Desktop Workbench**:
* **One-Click Plant Gene Family Pipeline (`plant-gene-family`, promoted to `ready`)**:
  1. Genome FASTA + GFF3 -> longest-isoform CDS, protein translation, exon/CDS coordinates, and strand-aware 2000 bp upstream promoters (zero manual protein/CDS prep needed);
  2. Real **HMMER3 (`hmmsearch`) + optional `BLASTP`** member identification & chromosomal order renaming (`AtWRKY1..N`);
  3. Exact **ExPASy ProtParam** physicochemical Table 1 (length, MW kDa, Bjellqvist pI, Kyte-Doolittle GRAVY, Ikai aliphatic index);
  4. Real **`MAFFT` MSA + `FastTree` / `IQ-TREE 3`** phylogeny + built-in offline conserved motif discovery;
  5. **4-in-1 Integrated Publication Figure** (Phylogeny + Pfam Conserved Domains + Conserved Motifs + Exon–Intron Gene Structure strictly aligned 1-to-1);
  6. **Chromosomal Physical Map** with tandem duplicate clusters + exact **Nei-Gojobori (1986) $K_a/K_s$** selection pressure analysis;
  7. **Built-in Offline 2000 bp Plant Cis-Regulatory Element Scanner** (20 curated Hormone / Stress / Defense / Light motifs — runs in < 1 s offline, completely eliminating PlantCARE web timeouts);
  8. **Native RNA-seq Linkage**: One-click dropdown linking any completed PhytoFlow RNA-seq job to render the phylogenetic-ordered family expression heatmap with DEG $\log_2\text{FC}$ bars and `*`/`**`/`***` significance markers.

## 2. Key Deliverables Built in M2
| Component | Path | Purpose |
| :--- | :--- | :--- |
| Gene Family Core Science Engine | `phytoflow/core/gene_family.py` | Longest CDS/protein/promoter extractor, ExPASy ProtParam, offline cis-scanner, PWM motif finder, Nei-Gojobori Ka/Ks, UPGMA fallback & 24-member WRKY demo |
| Local Zero-Dependency GF Engine | `phytoflow/core/local_gf_engine.py` | Cross-platform offline one-click gene family execution (Win/macOS/Linux) |
| Remote Linux GF Orchestrator | `plugins/plant-gene-family/scripts/run_genefamily_remote.py` | Detached Linux runner (`hmmsearch` + `blastp` + `mafft` + `FastTree`/`iqtree3` + Ka/Ks + cis) |
| Publication Figure & HTML Builder | `phytoflow/core/gf_report_builder.py` | Generates all 5 SVG+PNG figures + bilingual HTML report + Table 1 |
| Desktop UI Integration | `frontend/index.html`, `frontend/app.js`, `phytoflow/core/job_manager.py` | New sidebar tab 「基因家族一键分析」 with live completed RNA-seq linkage selector |
| Plugin Manifest | `plugins/plant-gene-family/plugin.manifest.json` | Promoted to `v0.2.0` (`status: ready`) |
| Unit & E2E Tests | `tests/test_gene_family.py` | ExPASy, Nei-Gojobori Ka/Ks, dual-strand cis-scanner, and full local API E2E |
| Real WRKY Case Study Runner | `scripts/run_wrky_case_study.py` | Reproducible *Arabidopsis* TAIR10.1 WRKY (`PF03106`) + `PRJNA1222333` runner |

## 3. Verification Summary (2026-12-11)
* **Local Unit & E2E Suite (`pytest -v`)**: **11/11 PASSED** (`11.24s`) — covers M1 RNA-seq + M2 Gene Family core physics, Ka/Ks math, dual-strand offline cis-scanning, and full 24-member synthetic WRKY API E2E.
* **Real Full-Genome *Arabidopsis thaliana* WRKY (`PF03106`) + `PRJNA1222333` Senescence Linkage on `gls`**:
  * Completed in **80.0 seconds** end-to-end (read-only invocation of `glsbase` tools `hmmsearch`, `mafft`, `FastTree`, zero extra disk duplication).
  * Identified **72 WRKY members** across all **5 nuclear chromosomes** (matching published TAIR10 literature count), **3 tandem** vs **49 WGD/segmental** paralogous pairs under strong purifying selection (**median $K_a/K_s = 0.182$**), discovered the exact canonical `WRKYGQK` core motif offline, confirmed massive **W-box / ABRE / MeJA** cis-element enrichment, and directly linked to `PRJNA1222333` revealing **29 significantly upregulated vs 2 downregulated WRKYs** during leaf senescence (including `WRKY75 / AT5G13080` at $+7.91\;\log_2\text{FC}, p_{\text{adj}} = 9.8\times 10^{-15}$).
  * Full Case Study report: [M2_CASE_STUDY_WRKY.md](M2_CASE_STUDY_WRKY.md).
