# Stage M1 — README (Foundation, Desktop Workbench & One-Click Plant RNA-seq)

## 1. Stage Objective
Deliver the **M1 Minimum Viable Product (MVP)** of **PhytoFlow**:
* Cross-platform native desktop shell (`pywebview` + `FastAPI` + decoupled vanilla ES frontend) ready for Windows / macOS / Linux packaging;
* Plant-specific Pre-flight Validator & GFF3 Auto-Cleaner;
* Local-Remote dual compute architecture (zero-dependency local mode + secure OpenSSH remote runner on lab server `gls` with isolated Conda environments `phytoflow_rna` and `phytoflow_r`);
* Full one-click Plant RNA-seq pipeline (`fastp` -> `Salmon` or `HISAT2+featureCounts` -> R `DESeq2/edgeR` -> non-model plant GO/KEGG enrichment -> SVG/PNG plots + bilingual HTML report + `reproducibility_bundle.json`);
* Interactive Plot Studio (live re-thresholding/re-coloring without re-running upstream steps);
* Declarative Plugin SDK v1 with `plant-rnaseq` (ready) and `plant-gene-family` (M2 scaffold);
* Automation CLI (`scripts/dev_automate.py`) & GitHub Actions CI/CD workflow (`.github/workflows/ci-build.yml`).

## 2. Key Deliverables Built in M1
| Component | Path | Purpose |
| :--- | :--- | :--- |
| Desktop Entrypoint | `phytoflow/main.py` | Launches native OS WebView window (EdgeWebView2/WKWebView/WebKitGTK) or `--web` fallback |
| REST API Backend | `phytoflow/api/app.py` | FastAPI endpoints for preflight, profiles, jobs, logs, file serving, and interactive replotting |
| Plant Pre-flight & Cleaner | `phytoflow/core/preflight.py` | FASTQ pairing/header checks, FASTA<->GFF3 chrom reconciliation, longest-isoform extraction |
| Local Lightweight Engine | `phytoflow/core/local_engine.py` | Built-in Brassicaceae demo, matrix DE, hypergeometric GO/KEGG, native Kallisto hook |
| Remote SSH Runner | `phytoflow/core/remote_ssh.py` | Safe OpenSSH/SCP orchestrator with LF normalization, `setsid` detach, and CPU load throttling |
| Remote Linux RNA-seq Runner | `plugins/plant-rnaseq/scripts/run_rnaseq_remote.py` | Self-contained remote pipeline (`fastp` + `Salmon`/`HISAT2+featureCounts` + R handoff) |
| Remote R Statistical Engine | `plugins/plant-rnaseq/scripts/run_deseq2_enrich.R` | `DESeq2` / `edgeR` DE + non-model plant `phyper` GO/KEGG enrichment |
| Publication Plot & Report | `phytoflow/core/report_builder.py` | SVG+PNG PCA/Volcano/Heatmap/Bubble plots + self-contained bilingual HTML report |
| Desktop UI Frontend | `frontend/index.html`, `styles.css`, `app.js` | 5-view modern desktop workbench (RNA-seq, Jobs/Logs, Plot Studio, Servers, Plugins) |
| Dev Automation & CI | `scripts/dev_automate.py`, `.github/workflows/ci-build.yml`, `phytoflow.spec` | Automated test, remote probe/smoke runs, and Win/macOS/Linux PyInstaller builds |

## 3. Isolated Server Environment Setup (`gls` / `10.58.43.129`)
To guarantee zero impact on the lab's existing shared environments:
* Created isolated workspace `/dm1/test/test_user/phytoflow_dev/jobs`
* Cloned `rna` -> `/dm1/test/test_user/miniconda3/envs/phytoflow_rna` (`fastp 1.4.0`, `salmon 2.12.0`, `hisat2 2.2.3`, `samtools 1.25`, `subread/featureCounts 2.1.1`, `seqkit 2.14.0`)
* Cloned `rnar` -> `/dm1/test/test_user/miniconda3/envs/phytoflow_r` (`R`, `DESeq2`, `edgeR`, `limma`, `ggplot2`, `pheatmap`)

## 4. Verification Summary (2026-12-10)
All automated tests and real remote server pipelines were verified end-to-end:
* **Local Unit & E2E Suite (`python scripts/dev_automate.py test`)**: **6/6 PASSED** (`6.4s`) — covers FASTQ pairing, dirty plant GFF3 chromosome harmonization & longest-isoform extraction, Plugin SDK v1 manifest loading, shared-server SSH load guardrails, remote state polling, FastAPI routes/frontend assets, local Brassicaceae E2E, and Interactive Plot Studio replotting.
* **Remote `gls` Server Health Probe (`python scripts/dev_automate.py probe-gls`)**: **PASSED** — detected 128 CPUs, 503.4 GiB RAM, 105 TB free on `/dm1`, isolated `phytoflow_rna` (`fastp 1.4.0`, `salmon 2.12.0`, `hisat2 2.2.3`, `samtools 1.25`, `featureCounts v2.1.1`, `seqkit 2.14.0`) and `phytoflow_r` (`R 4.5.3`, `DESeq2`, `edgeR`, `limma`, `ggplot2`, `pheatmap`), with automatic load-guardrail cap (`4 threads` at load ~138).
* **Remote `gls` E2E — Engine A (`fastp -> Salmon -> R DESeq2 -> GO/KEGG -> HTML Report`)**: **PASSED (~28s)** — `total_genes=80`, `num_samples=6`, `up_genes=16`, `down_genes=15`, `enriched_terms_fdr05=5` (recovered all 5 planted Brassicaceae glucosinolate/jasmonate/photosynthesis pathways).
* **Remote `gls` E2E — Engine B (`fastp -> HISAT2 | samtools sort -> featureCounts -> R DESeq2 -> GO/KEGG -> HTML Report`)**: **PASSED (~28s)** — `total_genes=80`, `num_samples=6`, `up_genes=16`, `down_genes=15`, `enriched_terms_fdr05=5` (100% consistent with Salmon engine).
* **Public Full-Genome *Arabidopsis thaliana* Case Study (`PRJNA1222333`, 38,295 genes, 6 PE runs / 2.22 GB)**: **PASSED on both engines** — mean $\log_2(\text{TPM}+1)$ Pearson $r = 0.9498$, 93.42% DEG overlap (6,223 shared DEGs), 10/10 identical top GO terms, and canonical leaf-senescence markers (`SAG12`, `WRKY75`, `ORE1/ANAC092`, `NAP/ANAC029`, `RBCS1A`, `CAB1`) validated. See full report: [M1_CASE_STUDY_PRJNA1222333.md](M1_CASE_STUDY_PRJNA1222333.md).

## 5. Task Automation Assessment
* **Implemented now (M1)**:
  1. `scripts/dev_automate.py` — single-command automation for local pytest, `gls` probing, local demo E2E, remote `gls` E2E, and PyInstaller builds.
  2. `.github/workflows/ci-build.yml` — automatic cross-OS testing and Win/macOS/Linux desktop bundle builds on GitHub push/tag.
* **Scheduled background monitoring (deferred to M1-late / M4)**:
  * Not required for fast M1 mini-tests (< 1 min). Recommended once multi-hour public Brassicaceae SRA downloads and full-genome benchmarks are launched on `gls` (e.g., 30-min scheduled watchdog checking `gls` load and pipeline progress).
