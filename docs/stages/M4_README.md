# Stage M4 — README (Multi-Dimensional Quantitative Benchmark & Tools Manuscript Package)

> **Status**: **Completed & Verified** (All real-data quantitative benchmarks compiled from verified M1–M3 runs, 22 publication vector/PNG figure assets assembled under `manuscript/figures/`, complete English Tools/Software manuscript draft + Supplementary Information drafted and peer-reviewed with Codex `gpt-6.2-sol`).

---

## 1. Stage M4 Deliverables

1. **Consolidated Quantitative Benchmark & Figure Assembler (`scripts/build_m4_benchmark_figure.py`)**:
   * Aggregates real outputs from M1 (`PRJNA1222333` Salmon vs HISAT2+featureCounts), M2 (*Arabidopsis* WRKY `PF03106` linked run), and M3 (*Arabidopsis* NAC `PF02365` linked run + 5-database Brassicaceae genome stress test + standalone `PhytoFlow.exe` verification).
   * Produces publication-ready 4-panel **`manuscript/figures/Fig_Benchmark_Summary.svg/.png`** and machine-readable **`manuscript/figures/benchmark_metrics_all.json`**, plus copies all 20 real case-study vector & raster figures (`Fig2A`–`Fig4C`) into `manuscript/figures/`.

2. **Submission-Ready English Tools Manuscript (`manuscript/PhytoFlow_Manuscript_Draft.md`)**:
   * Structured for high-impact bioinformatics/plant tools venues (**Bioinformatics**, **Plant Methods**, or **Plant Communications** Resource/Software).
   * Includes: Title & Keywords, Abstract, Introduction (with quantitative feature matrix comparing PhytoFlow vs TBtools, nf-core/rnaseq, Galaxy, OneStepRNA/iDEP, and custom CLI scripts), Implementation & Architecture, Results (M1 dual-engine concordance, M2/M3 linked WRKY & NAC senescence discovery, M3 5-database diploid-to-allotetraploid stress test, usability/security benchmark), Discussion (honest scope, limitations, future Plugin SDK roadmap), Data & Software Availability, and complete References.

3. **Supplementary Information (`manuscript/Supplementary_Information.md`)**:
   * Supplementary Tables S1–S5 (Public SRA accessions, software & tool version inventory, 20-element offline plant cis-regulatory library specification, 5-database genome assembly table, Codex 3-round security/algorithmic audit trail).
   * Exact step-by-step reproducibility commands, unsigned Windows/macOS first-launch guidance, and shared-server non-root Conda setup instructions.

4. **Independent Codex (`gpt-6.2-sol`) Journal Peer-Review Pass**:
   * Rigorous critical evaluation simulating a *Bioinformatics* / *Plant Communications* reviewer, with every concrete methodological, comparative, or claim-precision critique resolved directly in `manuscript/PhytoFlow_Manuscript_Draft.md`.

---

## 2. Headline Quantitative Metrics (100% Real Public Data)

| Benchmark Dimension | Verified Result | Artifact / Provenance |
| :--- | :--- | :--- |
| **M1 Cross-Engine RNA-seq Concordance** (`PRJNA1222333`, 6 PE runs, 23.05M read pairs, 38,295 genes) | Mean $\log_2(\text{TPM}+1)$ Pearson $r = 0.9498$ ($\rho = 0.9479$); $\log_2\text{FC}$ $r = 0.9263$; 6,223 shared DEGs (**93.42%** overlap, Jaccard **0.8682**); **10/10** identical top GO terms | `benchmark_summary_PRJNA1222333.json` |
| **M1 Runtime (4 threads on shared `gls`)** | HISAT2+featureCounts+DESeq2: **13.5 min** (`810.1 s`); Salmon+DESeq2: **17.4 min** (`1045.1 s`) | `pf_20261211_103314_201a91`, `pf_20261211_101224_f81f9a` |
| **M2 Linked *AtWRKY* (`PF03106`)** | **72 members** (5 chroms), **80.0 s**, offline Motif 1 `YRWRKYGQ`, **26 valid $K_a/K_s$ pairs** (median **0.257**; 24 saturated flagged `Undetermined`), **29 Up / 2 Down** senescence DEGs (`WRKY75` $+7.91$) | `pf_20261211_113550_ac675c` |
| **M3 Linked *AtNAC* (`PF02365`)** | **114 members** (5 chroms), **55.1 s**, offline recovery of all **5 canonical NAC subdomains (A–E)**, **47 valid $K_a/K_s$ pairs** (median **0.260**; 30 saturated flagged `Undetermined`), **37 Up / 5 Down** senescence DEGs (`ORE1` $+5.68$, `NAP` $+2.91$) | `pf_20261211_113111_91806b` |
| **M3 5-Database Plant Genome Stress Test** | **5/5 PASS** across NCBI RefSeq (`2n`, 120 Mb, 72 WRKY, 9.6 s), Ensembl Plants (`4n`, 934 Mb, 175 WRKY, 21.7 s), NGDC/GWH (`4n`, 1068 Mb, 288 WRKY, 20.2 s), BRAD (`4n`, 905 Mb, 297 WRKY, 17.1 s), BnaOmics (`4n`, 924 Mb, 291 WRKY, 19.7 s) | `m3_stress_and_nac_summary.json` |
| **Desktop Packaging & QA** | Standalone Windows `PhytoFlow.exe` (**180.8 MB**), native EdgeWebView2 GUI boot in **3.78 s**, **20/20 pytest** passing (including loopback session token auth & path containment) | `dist/PhytoFlow/PhytoFlow.exe`, `scripts/verify_exe_bundle.py` |
