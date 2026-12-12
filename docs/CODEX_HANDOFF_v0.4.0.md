# PhytoFlow v0.4.0 — Comprehensive Project Handoff for Codex Review

> **Purpose**: Self-contained architectural, scientific, and product briefing summarizing the full development history, current codebase state, benchmark evidence, advisor feedback, and open design questions of **PhytoFlow (`v0.4.0`)**, so Codex can immediately inspect the workspace (`F:\PhytoFlow`) and provide deep, concrete recommendations without needing raw chat logs.

---

## 1. Project Identity, Team & Strategic Objective

- **Software**: **PhytoFlow** (`v0.4.0`, MIT License) — Cross-platform (Windows / macOS / Linux) double-click desktop workbench unifying **one-click plant RNA-seq**, **one-click plant gene family analysis with native RNA-seq linkage**, and an **offline 24-tool BioChart Gallery**.
- **Authors & Lab Context**:
  - **First Author**: Shuheng Yu (俞书恒), M.S. Candidate, College of Life Sciences, North China University of Science and Technology (NCST).
  - **Advisor / Corresponding Author**: Prof. Xiaoming Song (宋小明), plant / **Brassicaceae (*Brassica napus*, *B. rapa*, *B. oleracea*, *B. juncea*, *B. carinata*)** genomics & polyploid gene-family lab.
- **Repository (Private)**: `https://github.com/ShuhengYu/PhytoFlow` (`main` @ `c26eb92`, tag `v0.4.0`).
- **Dual Goal**:
  1. Ship a genuinely sticky, TBtools-level double-click desktop tool that wet-lab plant biologists actually love using on Windows/macOS laptops connected to shared rootless Linux servers.
  2. Publish a strong open-source software/tools paper in ***Bioinformatics***, ***Plant Methods***, or ***Plant Communications*** on a **2–3 month timeline**.
- **Shared Lab Server (`gls`)**: 128-core Linux server (non-root, no Docker, shared multi-user CPU contention — keep threads ≤ 4). Pre-existing isolated user-space Conda envs: `phytoflow_rna`, `phytoflow_r`, read-only `glsbase` (HMMER3, BLAST+, MAFFT, FastTree, IQ-TREE, KaKs_Calculator 2.0, BioPython), and read-only `wgdi` (PAML yn00/codeml, WGDI).

---

## 2. Current Architecture & Codebase Map (`F:\PhytoFlow`)

- **Runtime & Stack**: Python 3.13 + FastAPI + Uvicorn + `pywebview` (EdgeWebView2 / WKWebView / WebKitGTK, plus `--web` fallback) + zero-bundler vanilla ES JS (`frontend/`) + NumPy / Pandas / SciPy / Matplotlib / openpyxl / PyYAML / Jinja2. Packaged standalone via PyInstaller (`phytoflow.spec`) across 4 CI targets (`Windows-x64`, `macOS-arm64`, `macOS-x86_64`, `Linux-x64`).
- **Key Files**:
  - `phytoflow/main.py` — Race-free loopback `127.0.0.1` socket binding (`sockets=[sock]`), per-launch 256-bit `api_token`, native WebView shell, graceful shutdown.
  - `phytoflow/api/app.py` — `TrustedHostMiddleware`, `X-PhytoFlow-Token` + `SameSite=Strict` cookie + dedicated read-only HMAC `file_token` (`?token=` scoped strictly to `GET */file/*`), `Referrer-Policy: no-referrer`, `CSP: sandbox` on HTML/SVG artifacts, strict workspace path containment (`_resolve_safe_job_file`), all `/api/jobs/*`, `/api/profiles/*`, `/api/preflight`, and `/api/charts/*` endpoints.
  - `phytoflow/core/preflight.py` — Plant Pre-flight Validator & GFF3 Auto-Cleaner: FASTQ auto-pairing, Illumina multi-lane (`_S\d+_L\d{3}`) pseudoreplication warning, per-contig FASTA–GFF reconciliation (`CHROM_PARTIAL_MISMATCH`), RefSeq (`gene-`, `locus_tag`) & Ensembl (`gene:`) normalization, strand/phase-aware longest-isoform extraction.
  - `phytoflow/core/remote_ssh.py` — Rootless OpenSSH offload: single-stream LF-normalized `tar -xzf -` upload, detached `setsid nohup` execution with `/reattach`, automatic CPU-load thread guardrail (caps to ≤4 threads when load >90% cores), atomic upload swap & strict child-path safety.
  - `plugins/plant-rnaseq/` (`run_rnaseq_remote.py`, `run_deseq2_enrich.R`) — **M1 RNA-seq**: `fastp` → user-selectable `Salmon` or `HISAT2 + featureCounts` (sharing identical normalized `gene_id` universe via `cleaned.gtf` & `tx2gene.tsv`) → `DESeq2` (with `edgeR` fallback) → vectorized hypergeometric non-model GO/KEGG enrichment → bilingual HTML report + interactive Plot Studio (`POST /api/jobs/{id}/replot`).
  - `plugins/plant-gene-family/` (`run_genefamily_remote.py`, `phytoflow/core/gene_family.py`, `gf_report_builder.py`) — **M2 Gene Family (7 steps)**: longest-isoform proteome/CDS/2000 bp promoter → `hmmsearch` (+ optional `blastp`) → ExPASy ProtParam Table 1 → `MAFFT` + `FastTree`/`IQ-TREE` + zero-dep iterative PWM motif discovery → conservative physical-distance duplication (`Tandem` ≤200 kb, `Proximal` 200 kb–1 Mb, `Dispersed / WGD-candidate` synteny unverified) + saturation-aware Nei–Gojobori $K_a/K_s$ (`NaN`/`Undetermined` when saturated or $K_s \approx 0$) → offline 20-motif 2000 bp plant cis-element scanner → 5 SVG/PNG figures + **native dropdown linkage to completed PhytoFlow RNA-seq runs**.
  - `phytoflow/charts/` (`specs.py`, `io_parser.py`, `style.py`, `demo_data.py`, `renderers_basic.py`, `renderers_advanced.py`, `renderers_omics.py`, `engine.py`) — **v0.4.0 BioChart Gallery (24 offline publication charts)**: 10 Basic + 7 Advanced (PCA, PCoA, Corr Heatmap, Dual-Dendrogram Clustered Heatmap, Venn/Petal, UpSet, Bezier Sankey) + 7 Plant/Omics (Volcano, MA, GO/KEGG Bubble/Bar, Chrom Map, Exon–Intron/Motif Track, GWAS Manhattan, GWAS Q–Q with $\lambda_{\text{GC}}$). 4 input modes (`.xlsx`/`.csv`/`.tsv` with 60 MB XLSX zip-bomb guard & UTF-8/BOM/GB18030 detection & gene-ID text preservation; Excel clipboard paste; plant demos + template download; 1-click import from completed PhytoFlow jobs). Thread-safe `_render_lock`, Illustrator-editable SVG (`svg.fonttype='none'`), TrueType PDF (`pdf.fonttype=42`), 300/600 DPI PNG, and reproducible ZIP (`input_data.tsv` + `recipe.json` + `reproduce_chart.py`).
  - `frontend/` (`index.html`, `styles.css`, `app.js`, `biocharts.js`) — `v0.3.0`/`v0.4.0` desktop UI: true `中 / EN` i18n switch, collapsible 68px SVG rail, Light/Dark theme with pure-white scientific plot canvas invariant, progressive `<details>` parameter drawers, in-app embedded HTML report iframe, searchable/sortable DEG & Table 1 Explorer with `+ Highlight` & `Open in BioChart` bridges, unified Plot Studio (`Job Figures` | `BioChart Gallery`) + Lightbox zoom.
  - `tests/` — **50/50 `pytest` passing** (API security/auth/CSP, DOM-ID & ZH/EN i18n consistency, preflight, SSH safety, gene family math, local E2E, and all 24 BioCharts + parser/XLSX/job-import/reproduction).
  - `manuscript/` — Draft English manuscript (`PhytoFlow_Manuscript_Draft.md`), `Supplementary_Information.md`, publication SVG/PNG figures (`Fig2..Fig5`, `FigS1`), and auto-exported Word (`.docx`) & Overleaf LaTeX bundle (`scripts/export_manuscript.py`).

---

## 3. Completed Benchmarks & Real-Data Evidence

1. **M1 Real Plant RNA-seq (`PRJNA1222333`, *A. thaliana* Col-0 leaf senescence `WT_45d` vs `WT_25d`, 6 PE / 23.05M pairs / 38,295 shared genes, 4 threads on `gls`)**:
   - `HISAT2 + featureCounts + DESeq2` (810.1 s): 6,661 DEGs, 576 GO terms.
   - `Salmon + DESeq2` (1,045.1 s): 6,730 DEGs, 577 GO terms.
   - Cross-engine concordance: mean $\log_2(\text{TPM}+1)$ $r = 0.9498$ ($\rho = 0.9479$), $\log_2\text{FC}$ $r = 0.9263$, 6,223 shared DEGs (93.42%, Jaccard 0.8682), identical top-10 GO terms (ranks 6/7 swapped), 6/8 literature senescence/photosynthesis markers passed in both engines.
2. **M2/M3 Native Linked Gene Families**:
   - *AtWRKY* (`PF03106.23`, 80.0 s): 72 members, 26 estimable $K_a/K_s$ (median 0.257; 24 saturated excluded), 29 Up / 2 Down senescence DEGs (`WRKY75` $+7.91$).
   - *AtNAC* (`PF02365`, 55.1 s): 114 members, offline recovery of all 5 canonical NAC subdomains A–E, 47 estimable $K_a/K_s$ (median 0.260; 30 excluded), 37 Up / 5 Down DEGs (`ORE1` $+5.68$, `NAP` $+2.91$).
   - **5-Database Real Plant Genome Stress Test**: 5/5 PASS (<22 s each on 4 threads) — NCBI RefSeq *A. thaliana* (119.7 Mb, 72 WRKY, 9.6 s), Ensembl Plants *B. juncea* (933.5 Mb, 175 WRKY, 21.7 s), NGDC/GWH *B. carinata* (1,067.9 Mb, 288 WRKY, 20.2 s), BRAD *B. juncea* (904.9 Mb, 297 WRKY, 17.1 s), BnaOmics *B. napus* (923.8 Mb, 291 WRKY, 19.7 s).
3. **4 Independent Third-Party Gold-Standard Accuracy Benchmarks (`FigS1`, `Table S6`, `scripts/run_external_accuracy_benchmarks.py`)**:
   - **B1 BioPython `ProtParam`** (186 real proteins): MW $r = 1.000000$ (MAE 0.0026 kDa), GRAVY $r = 0.999999$ (MAE 0.0003), pI $r = 0.999796$ (MAE 0.0184).
   - **B2 Official `KaKs_Calculator 2.0`** (127 pairs): 54/54 (100%) saturated exclusions confirmed `NA` or $K_s > 2.0$ under `-m NG`; across 73 estimable pairs $K_a$ $r = 0.999996$, $K_s$ $r = 0.99022$, $K_a/K_s$ $r = 0.99724$ ($\rho = 0.9909$, MAE 0.0306); `-m YN` ($n=72$) $r = 0.9145$; **100% purifying-selection ($K_a/K_s < 1$) agreement** in both models.
   - **B3 Bioconductor `edgeR` GLM-QLF & `limma-voom` + exact `stats::fisher.test`** (`PRJNA1222333`, 14,578 expressed genes): `DESeq2` vs `edgeR` $\log_2\text{FC}$ $r = 0.9984$ (98.37% DEG overlap), vs `limma-voom` $r = 0.9890$ (97.50%), 5,983 (97.24%) 3-way consensus DEGs; across all 576 significant GO terms, exact `fisher.test` max $|\Delta\log_{10} p| = 4.26 \times 10^{-14}$.
   - **B4 `HMMER3` Pfam Envelopes & BioPython `Bio.Seq`**: Offline motifs hit 100.0% precision / 100.0% member recall in *AtWRKY*, 99.7% precision / 73.7% recall in *AtNAC*; offline 2000 bp cis-scanner matched BioPython on **3,720/3,720 cells (100.00%, 3,630 hits)**.

---

## 4. Recent Advisor Feedback & Known Current Limitations

- **Prof. Song's Latest WeChat Feedback**:
  1. Requested an OmicShare / 微生信 / ECharts-inspired categorized plotting hub (now delivered in `v0.4.0` as the 24-tool offline BioChart Gallery).
  2. Explicitly noted: *"I am still reviewing the RNA-seq and Gene Family modules; those parts may still need updates because some analyses are not complete enough yet."*
- **Known Current Limitations / Open Questions**:
  - **M1 RNA-seq**: Currently pairwise single-factor `Control vs Treatment` only (no multi-factor `genotype * treatment`, batch covariate, time-series LRT, automatic multi-lane FASTQ merging, chloroplast/mitochondrial read-fraction QC, or homoeolog-ambiguity reporting for allotetraploid *Brassica*).
  - **M2 Gene Family**: No `MCScanX`/`WGDI` collinear synteny block calling yet (though `wgdi` is installed on `gls`); no cross-species reference tree with curated *Arabidopsis* orthologs for automated subfamily assignment; no truncated/partial gene-model flagging or intron-phase tracks; no multi-tissue/multi-stress external atlas import + tissue-specificity index; offline PWM motif recall is 73.7% on divergent *AtNAC* (no optional remote MEME hook yet).
  - **Desktop UX / BioCharts / CI**: No bundled CJK font (e.g., Noto Sans CJK SC) yet for macOS/Linux Matplotlib exports; no first-run SSH onboarding wizard / 1-click remote Conda environment bootstrap (`Prepare Server`); no reusable saved chart style templates or 1×2 / 2×2 multi-panel Figure Composer (A–D PDF export); GitHub Actions free-tier macOS runners occasionally time out in queue (lacks workflow `concurrency` cancellation & release-only macOS gating).
  - **Manuscript Acceptance Risks**: Full RNA-seq → Gene Family end-to-end case study so far is only on diploid *A. thaliana* (no real public polyploid *Brassica* RNA-seq + Gene Family + published RT-qPCR validation yet); no controlled user usability comparison (completion rate / hands-on time / error rate vs manual CLI + TBtools-II).

---

## 5. Questions for Deep Holistic Review (Codex `6.3-astra`)

Please feel free to inspect any source file in `F:\PhytoFlow` (e.g., `phytoflow/api/app.py`, `plugins/plant-rnaseq/`, `plugins/plant-gene-family/`, `phytoflow/charts/`, `frontend/`, `manuscript/PhytoFlow_Manuscript_Draft.md`) and give us a **brutally honest, concrete, end-to-end improvement review** covering:
1. **Architecture, Code Quality & Edge Cases** — any subtle bugs, maintainability traps, or security/reliability gaps in the actual codebase (`v0.4.0`) that should be refactored now.
2. **Scientific Completeness (M1 RNA-seq + M2 Gene Family)** — what specific analyses will most impress Prof. Song (Brassicaceae genomics) and *Bioinformatics* / *Plant Methods* / *Plant Communications* reviewers without bloating the tool?
3. **BioChart Gallery & Desktop UX** — how to turn the 24-tool offline plotting hub and remote SSH experience into a truly sticky daily tool for wet-lab students.
4. **Manuscript & Benchmark Strategy** — what additional real *Brassica* / ground-truth / usability evidence will maximize first-round acceptance probability within a 2–3 month window?
5. **Prioritized `v0.5.0` Execution Plan** — exact top tasks ordered by Impact × Feasibility, and explicit non-goals to defer to `v1.0`.
