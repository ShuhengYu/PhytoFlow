# Supplementary Information — PhytoFlow (v0.5.0)

**Manuscript**: *PhytoFlow: A Cross-Platform Desktop Workbench Unifying One-Click Plant Transcriptomics, Gene Family Analysis, and Offline Publication Plotting*

**Authors**: Shuheng Yu¹ and Xiaoming Song¹,\*  
¹ College of Life Sciences, North China University of Science and Technology, Tangshan 063210, Hebei, China (`*` Corresponding author)

---

## Supplementary Table S1. Verified Public Brassicaceae RNA-seq & Expression Datasets Used in v0.5.0 Validation

### S1A. Allotetraploid *Brassica napus* Cold-Stress Standard PE RNA-seq (`PRJNA682529 pilot_6`, 19.39 GB)

| Sample ID | Condition | SRA Run | BioSample | Read Pairs | Size (R1 + R2) | Symmetric PE Audit (R1 / R2) | MD5 Verified |
| :--- | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| `T0-1` | `T_0h` (Control) | `SRR13197314` | `SAMN16993239` | 21,789,838 | 3.00 GB | 150 bp (`1.00%` T10) / 150 bp (`1.00%` T10) | Local + `gls` |
| `T0-2` | `T_0h` (Control) | `SRR13197313` | `SAMN16993240` | 18,410,955 | 2.53 GB | 150 bp (`0.80%` T10) / 150 bp (`0.65%` T10) | Local + `gls` |
| `T0-3` | `T_0h` (Control) | `SRR13197304` | `SAMN16993241` | 25,767,565 | 3.54 GB | 150 bp (`0.60%` T10) / 150 bp (`0.75%` T10) | Local + `gls` |
| `T24-1` | `T_24h` (Cold 24h) | `SRR13197300` | `SAMN16993245` | 23,346,667 | 3.18 GB | 150 bp (`0.90%` T10) / 150 bp (`0.75%` T10) | Local + `gls` |
| `T24-2` | `T_24h` (Cold 24h) | `SRR13197299` | `SAMN16993246` | 25,503,735 | 3.49 GB | 150 bp (`1.45%` T10) / 150 bp (`0.65%` T10) | Local + `gls` |
| `T24-3` | `T_24h` (Cold 24h) | `SRR13197298` | `SAMN16993247` | 25,905,916 | 3.65 GB | 150 bp (`0.85%` T10) / 150 bp (`1.25%` T10) | Local + `gls` |

* Reference: BnaOmics *B. napus* cv. Darmor-bzh v10 (2n=4x=38, AACC, 923.8 Mb; Gmove GFF3: 108,190 `mRNA`, 491,921 `CDS`, 105,551 `UTR`, 0 explicit `exon` → reconstructed cleanly to 108,190 coding loci).

### S1B. Diploid *Brassica rapa* Early-Flowering NIL Standard PE RNA-seq (`PRJDB14827`, 1.05 GB)

| Sample ID | Condition | DDBJ/ENA Run | BioSample | Read Pairs | Size (R1 + R2) | Symmetric PE Audit (R1 / R2) | MD5 Verified |
| :--- | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| `BL3F3_CC_1` | `BL3F3_CC` (Early-flowering) | `DRR420813` | `SAMD00560951` | 1,794,185 | 178.6 MB | 150 bp (`0.50%` T10) / 150 bp (`0.65%` T10) | Local + `gls` |
| `BL3F3_CC_2` | `BL3F3_CC` (Early-flowering) | `DRR420814` | `SAMD00560952` | 2,158,343 | 216.9 MB | 150 bp (`0.70%` T10) / 150 bp (`0.80%` T10) | Local + `gls` |
| `BL3F3_CC_3` | `BL3F3_CC` (Early-flowering) | `DRR420815` | `SAMD00560953` | 1,990,151 | 199.3 MB | 150 bp (`0.35%` T10) / 150 bp (`1.10%` T10) | Local + `gls` |
| `BL3F3_KK_1` | `BL3F3_KK` (Control) | `DRR420816` | `SAMD00560954` | 1,630,864 | 158.7 MB | 150 bp (`0.95%` T10) / 150 bp (`0.90%` T10) | Local + `gls` |
| `BL3F3_KK_2` | `BL3F3_KK` (Control) | `DRR420817` | `SAMD00560955` | 1,549,672 | 153.2 MB | 150 bp (`0.65%` T10) / 150 bp (`0.85%` T10) | Local + `gls` |
| `BL3F3_KK_3` | `BL3F3_KK` (Control) | `DRR420818` | `SAMD00560956` | 1,439,734 | 142.4 MB | 150 bp (`0.75%` T10) / 150 bp (`1.20%` T10) | Local + `gls` |

* Reference: BRAD *B. rapa* Chiifu v4.1 (2n=20, AA, `A01`–`A10`, 47,526 genes).

### S1C. *Arabidopsis thaliana* Leaf Senescence 3′-UMI Protocol-Guard Cohort (`PRJNA1222333 / GSE289280`, All 10 WT Samples)

| Sample ID | Group | GEO Sample | Total Author UMI Counts | SHA-256 Verified | Notes |
| :--- | :--- | :--- | :---: | :---: | :--- |
| `WT_25d_1` | Control (`WT_25d`) | `GSM8788316` | 1,986,106 | PASS | Raw FASTQs (`SRR32309067` etc.) blocked by PE guard in 10.0 s (`R1 poly(T)10 = 95.7%` vs `R2 = 1.9%`) |
| `WT_25d_2` | Control (`WT_25d`) | `GSM8788317` | 2,343,212 | PASS | Author UMI-deduplicated counts imported via Remote Matrix route |
| `WT_25d_3` | Control (`WT_25d`) | `GSM8788318` | 1,549,593 | PASS | Author UMI-deduplicated counts imported via Remote Matrix route |
| `WT_25d_4` | Control (`WT_25d`) | `GSM8788319` | 1,827,674 | PASS | Author UMI-deduplicated counts imported via Remote Matrix route |
| `WT_25d_5` | Control (`WT_25d`) | `GSM8788320` | 985,639 | PASS | Author UMI-deduplicated counts imported via Remote Matrix route |
| `WT_45d_1` | Treatment (`WT_45d`) | `GSM8788321` | 963,557 | PASS | Author UMI-deduplicated counts imported via Remote Matrix route |
| `WT_45d_2` | Treatment (`WT_45d`) | `GSM8788322` | 977,910 | PASS | Author UMI-deduplicated counts imported via Remote Matrix route |
| `WT_45d_3` | Treatment (`WT_45d`) | `GSM8788323` | 637,536 | PASS | Author UMI-deduplicated counts imported via Remote Matrix route |
| `WT_45d_4` | Treatment (`WT_45d`) | `GSM8788324` | 906,980 | PASS | Author UMI-deduplicated counts imported via Remote Matrix route |
| `WT_45d_5` | Treatment (`WT_45d`) | `GSM8788325` | 1,223,813 | PASS | Author UMI-deduplicated counts imported via Remote Matrix route |

* Reference: NCBI RefSeq TAIR10.1 (`GCF_000001735.4`, 37,336 matrix genes) + Official TAIR GO GAF (2,607 eligible GO terms under $5 \le K \le 1500$).

---

## Supplementary Table S2. Complete Canonical Senescence Marker Recovery on 10-WT `GSE289280` Author-UMI Matrix

| Locus ID | Symbol | Biological Role | `DESeq2` 10-WT $\log_2\text{FC}$ ($p_{\text{adj}}$) | `edgeR` 10-WT $\log_2\text{FC}$ ($p_{\text{adj}}$) | Status |
| :--- | :--- | :--- | :---: | :---: | :---: |
| `AT5G45890` | `SAG12` | Canonical late-senescence cysteine protease | **$+13.890$** ($7.76 \times 10^{-23}$) | **$+13.549$** ($2.83 \times 10^{-9}$) | **UP (Both)** |
| `AT5G13080` | `WRKY75` | Positive senescence WRKY TF (`PF_AtWRKY_058`) | **$+8.364$** ($7.34 \times 10^{-16}$) | **$+8.096$** ($6.55 \times 10^{-9}$) | **UP (Both)** |
| `AT5G39610` | `ORE1 / ANAC092` | Master senescence NAC TF (`PF_AtNAC_101`) | **$+5.507$** ($8.35 \times 10^{-29}$) | **$+5.452$** ($6.68 \times 10^{-9}$) | **UP (Both)** |
| `AT1G69490` | `NAP / ANAC029` | ABA-induced senescence NAC TF (`PF_AtNAC_035`) | **$+3.543$** ($9.40 \times 10^{-15}$) | **$+3.506$** ($1.58 \times 10^{-6}$) | **UP (Both)** |
| `AT4G23810` | `WRKY53` | Early-to-mid senescence WRKY activator | **$+2.353$** ($6.32 \times 10^{-4}$) | **$+2.345$** ($4.26 \times 10^{-3}$) | **UP (Both)** |
| `AT1G62300` | `WRKY6` | Senescence & Pi-starvation WRKY TF | **$+1.597$** ($7.86 \times 10^{-4}$) | **$+1.610$** ($2.21 \times 10^{-3}$) | **UP (Both)** |
| `AT1G67090` | `RBCS1A` | Rubisco small subunit photosynthesis marker | **$-5.153$** ($1.46 \times 10^{-36}$) | **$-5.159$** ($6.64 \times 10^{-8}$) | **DOWN (Both)** |
| `AT1G29930` | `CAB1 / LHCB1.3` | Light-harvesting chlorophyll-binding protein | **$-5.665$** ($2.17 \times 10^{-28}$) | **$-5.674$** ($2.00 \times 10^{-7}$) | **DOWN (Both)** |

* **8/8 (100%)** pre-selected markers met $|\log_2\text{FC}| \ge 1, p_{\text{adj}} < 0.05$ in the expected direction in BOTH `DESeq2` and `edgeR` (including `WRKY53` and `WRKY6`, which failed to reach significance when raw 3′-UMI reads were misaligned as standard PE).

---

## Supplementary Table S3. Embedded Offline 20-Element Plant Cis-Regulatory Motif Library & Physical Deduplication

| Element | Category | Biological Role | Consensus Regex (Both Strands) | Canonical Physical Site Mapping |
| :--- | :--- | :--- | :--- | :--- |
| `ABRE` | Hormone | Abscisic acid (ABA) responsiveness | `ACGTG[GT]` | `ABRE` |
| `CGTCA-motif` | Hormone | MeJA responsiveness | `CGTCA` | **`MeJA_CGTCA_TGACG`** (reverse complement pair) |
| `TGACG-motif` | Hormone | MeJA responsiveness | `TGACG` | **`MeJA_CGTCA_TGACG`** (reverse complement pair) |
| `TCA-element` | Hormone | Salicylic acid responsiveness | `CCATCTTTTT\|TCAGAAGAGG` | `TCA-element` |
| `TGA-element` | Hormone | Auxin responsiveness | `AACGAC` | `TGA-element` |
| `AuxRR-core` | Hormone | Auxin responsiveness | `GGTCCAT` | `AuxRR-core` |
| `P-box` | Hormone | Gibberellin responsiveness | `CCTTTTG` | `P-box` |
| `GARE-motif` | Hormone | Gibberellin responsiveness | `TCTGTTG` | `GARE-motif` |
| `ERE` | Hormone | Ethylene responsiveness | `ATTTTAAA` | `ERE` |
| `MBS` | Stress | Drought inducibility (MYB binding) | `CAACTG` | `MBS` |
| `DRE/CRT` | Stress | Drought & cold responsiveness (CBF/DREB) | `[AG]CCGAC` | `DRE/CRT` |
| `LTR` | Stress | Low-temperature responsiveness | `CCGAAA` | `LTR` |
| `ARE` | Stress | Anaerobic induction | `AAACCA` | `ARE` |
| `W-box` | Defense | WRKY binding / defense & leaf senescence | `TTGAC[CT]` | `W-box` |
| `TC-rich` | Defense | Defense and stress responsiveness | `ATTTTCTCCA\|GTTTTCTTAC` | `TC-rich` |
| `WUN-motif` | Defense | Wound responsiveness | `AAATTTCCT` | `WUN-motif` |
| `G-box` | Light | Light & ABA responsiveness | `CACGTG` | `G-box` (palindromic locus deduplicated) |
| `Box-4` | Light | Light responsiveness | `ATTAAT` | `Box-4` (palindromic locus deduplicated) |
| `TCT-motif` | Light | Light responsiveness | `TCTTAC` | `TCT-motif` |
| `CAT-box` | Development | Meristem expression | `GCCACT` | `CAT-box` |

---

## Supplementary Table S4. Software Environment and Verified Tool Versions

| Layer / Conda Environment | Verified Software Versions |
| :--- | :--- |
| **Desktop Runtime (Windows 10)** | Python 3.13.3, FastAPI, Uvicorn, pywebview (EdgeWebView2), NumPy, Pandas, SciPy, Matplotlib, openpyxl, PyInstaller (`v0.5.0`) |
| **Remote RNA-seq Env (`phytoflow_rna`)** | `fastp 1.4.0`, `salmon 2.12.0`, `hisat2 2.2.3`, `samtools 1.25`, `featureCounts 2.1.1`, `seqkit 2.14.0`, Python 3.11.18 |
| **Remote R Statistics Env (`phytoflow_r`)** | `R 4.5.3`, `DESeq2`, `edgeR`, `limma`, `ggplot2`, `pheatmap` |
| **Remote Gene Family Env (`glsbase`, read-only)** | `HMMER3 (hmmsearch)`, `BLAST+ (makeblastdb/blastp)`, `MAFFT v7`, `FastTree 2`, `IQ-TREE 3`, `KaKs_Calculator 2.0` |

---

## Supplementary Table S5. Multi-Round Independent Code, Security & Scientific Audit Log

| Audit Round | Scope | Key Issues Identified | Resolution & Regression Verification |
| :---: | :--- | :--- | :--- |
| **Rounds 1–3** | `remote_ssh.py`, `preflight.py`, `api/app.py`, `main.py` | Unchecked `rmtree`, partial contig mismatch bypass, loopback auth, symlink escape, port TOCTOU race | Strict resolved-child guard, `CHROM_PARTIAL_MISMATCH`, `TrustedHostMiddleware` + 256-bit `X-PhytoFlow-Token`, retained bound socket (`20/20 pytest`) |
| **Rounds 4–6** | `v0.3.0` UI & `v0.4.0` 24-Tool BioChart Gallery | External-browser 401 mismatch, XLSX zip-bomb guard, TSV leading-tab stripping, stale render overwrite | Scoped read-only HMAC `file_token`, CSP sandbox, 60 MB XLSX cap, monotonic `renderSeq`, i18n state preservation (`50/50 pytest`) |
| **Round 7 (Sprint A)** | Full v0.4.0 forensic audit (Codex `6.3-astra`) | 3′-UMI PE misalignment risk; NG86 stop-codon denominator bias (`-0.0306`); GO BH omitting `k=0` terms; DESeq2 `NA` coercion; `gene:` prefix missing in M2 worker; raw `pvalue` mapped to `padj` in Volcano; 4-set Venn `ABD`/`ACD` swap; 500-point PCA cap & 50k histogram ZIP truncation; 1-vs-1 invalid Python DE; silent local M2 demo fallback; master `api_token` accepted in `?token=`; split Matplotlib locks | Eliminated all silent fallbacks; added `PROTOCOL_3PRIME_MISMATCH` PE guard & remote Matrix route (`cpm_matrix.tsv`); fixed NG86 Eq. 1 per-position stop-codon exclusion; full-universe GO BH; preserved DESeq2 `NA`; 3-way `gene:` parity; physical MeJA cis dedup; `project_id`/`gene_id`/`official_symbol` separation; exact 15-region 4-set Venn geometry; strict `padj` separation; unclipped hierarchical clustering; global `MPL_RENDER_LOCK`; rejected master token in `?token=` (`68/68 pytest`) |
| **Round 8 (Sprint B)** | Real-server *B. napus* Darmor-bzh v10 (19.39 GB) | BnaOmics Darmor-bzh v10 Gmove GFF3 contains `108,190 mRNA + 491,921 CDS + 105,551 UTR` with **0 explicit `exon`/`gene` rows** | Implemented automatic contiguous `CDS + UTR` exon merging in both `preflight.py` and `run_rnaseq_remote.py` with bit-for-bit parity test (`69/69 pytest`), recovering 100% of 108,190 loci for both `Salmon` and `HISAT2 + featureCounts` |

---

## Supplementary Table S6. Refreshed v0.5.0 Independent Third-Party Gold-Standard Accuracy Validation

| # | PhytoFlow Module | Independent Reference | Real Plant Test Set | Quantitative Concordance Metrics | Notes / Interpretation |
| :---: | :--- | :--- | :--- | :--- | :--- |
| **B1** | **ExPASy ProtParam Table 1** | BioPython `Bio.SeqUtils.ProtParam` | 186 real *A. thaliana* proteins (72 WRKY + 114 NAC) | **MW**: $r = 1.000000$, MAE $= 0.0026$ kDa<br>**GRAVY**: $r = 0.999999$, MAE $= 0.0003$<br>**pI**: $r = 0.999796$, MAE $= 0.0184$ | Exact MW & GRAVY; 0.018 pI reflects minor terminal $\text{p}K_a$ table convention |
| **B2** | **Fixed Nei–Gojobori (1986) Eq. 1 $K_a/K_s$** | Official `KaKs_Calculator 2.0` (`-m NG`) | 127 paralogous pairs (50 WRKY + 77 NAC; 68 reliable $K_s \le 2$) | **`Sd` & `Nd`**: **127/127 (100.0%)** exact to $10^{-4}$<br>**Reliable ($n=68$)**: $K_a$ $r = 0.999972$ (max diff $0.0060$); $K_s$ $r = 0.997461$; **$K_a/K_s$ $r = 0.998949$, $\rho = 0.998053$** (mean diff $+0.0102$) | Spotlight `AT1G69810__AT5G15130` error cut 38×–53× ($K_a$ 0.6899 vs 0.6895; $K_s$ 2.0639 vs 2.0747); $+0.0102$ reflects Eq. 1 per-position vs. global site rescaling in `KaKs_Calculator 2.0` |
| **B3** | **10-WT `DESeq2` & Full-Universe Hypergeometric GO** | Bioconductor `edgeR` GLM-QLF, `limma-voom`, & exact `stats::fisher.test` + `p.adjust("BH")` | `GSE289280` 10-WT (14,818 expressed genes; 2,607 eligible GO terms, 615 FDR $< 0.05$) | **DESeq2 vs. edgeR**: $r = 0.999275$ ($\rho = 0.999975$), 96.97% overlap, Jaccard $0.9336$<br>**DESeq2 vs. limma-voom**: $r = 0.992099$ ($\rho = 0.998429$), 96.69% overlap<br>**3-way consensus**: **7,118 / 7,423 (95.89%)** DEGs<br>**Exact Fisher $p$**: $\max|\Delta\log_{10} p| = 4.26 \times 10^{-14}$<br>**Exact Full-Universe BH**: $\max|\Delta\log_{10} p_{\text{adj}}| = 5.68 \times 10^{-14}$ | Machine IEEE-754 double-precision identity on both exact Fisher $p$-values and full-universe BH FDR (including $k=0$ eligible terms) |
| **B4** | **Offline PWM Motifs & 2000 bp Cis-Scanner** | Independent `HMMER3` Pfam envelopes & BioPython `Bio.Seq` | 186 proteins & 186 × 20 = 3,720 promoter cis cells (3,630 raw hits) | **AtWRKY motifs**: **100.0%** Pfam precision (219/219), **100.0%** member recall (72/72)<br>**AtNAC motifs**: **99.70%** Pfam precision (329/330), **73.68%** recall (84/114)<br>**Cis-scanner**: **3,720/3,720 (100.00%)** exact cell match | v0.5.0 physical deduplication collapses opposite-strand MeJA pairs (`AtWRKY` 1,444 → 1,304; MeJA 280 → 140; `AtNAC` 2,186 → 1,965) |

---

## Supplementary Figures

### Supplementary Figure S1
* **File**: `manuscript/figures/FigS1_External_GoldStandard_Validation.svg/.png`
* **Legend**: **Independent Third-Party Gold-Standard Accuracy Validation of PhytoFlow v0.5.0.** **(A)** Isoelectric point (pI), molecular weight, and GRAVY concordance against BioPython `ProtParam` across 186 real *Arabidopsis* proteins. **(B)** Fixed Nei–Gojobori (1986) Eq. 1 $K_a/K_s$ concordance against official `KaKs_Calculator 2.0 -m NG` across 68 reliable ($K_s \le 2$) pairs ($r = 0.998949$, $\rho = 0.998053$, 127/127 exact `Sd`/`Nd`). **(C)** Three-way Bioconductor DE concordance on 10-WT `GSE289280` (`DESeq2` vs. `edgeR` $r = 0.9993$ and `limma-voom` $r = 0.9921$; 7,118 three-way consensus DEGs) and exact full-universe `stats::fisher.test` + BH verification across 615 significant GO terms (2,607 eligible universe). **(D)** Offline PWM motif Pfam-domain precision/recall (`HMMER3`) and 100.0% (3,720/3,720 cells) both-strand promoter cis-element audit against BioPython `Bio.Seq`.

### Supplementary Figure S2
* **File**: `manuscript/figures/FigS2A_Bnapus_WRKY_KaKs.svg/.png` & `FigS2B_Bnapus_WRKY_ChromMap.svg/.png`
* **Legend**: **Allotetraploid *Brassica napus* cv. Darmor-bzh v10 `BnaWRKY` Paralog Selection & Chromosomal Distribution (291 Members).** **(A)** Descriptive Nei–Gojobori $K_a$ vs. $K_s$ scatter and $K_a/K_s$ distribution across 149 estimable paralogous pairs (median `0.2651`, 4 saturated/$K_s \approx 0$ pairs excluded). **(B)** Chromosomal physical map across the A (`A01`–`A10`, 141 members) and C (`C01`–`C09`, 144 members) subgenomes plus 5 anchored scaffolds (6 members).

---

## Supplementary Protocol: Installation, First-Launch Notes, and v0.5.0 Reproduction Commands

### 1. Unsigned Desktop Binary First-Launch Guidance
Prior to institutional EV code signing, operating systems may display a standard unknown-publisher warning on first launch:
* **Windows**: In SmartScreen, click *More info* → *Run anyway*.
* **macOS (Apple Silicon arm64 & Intel x86\_64)**: Control-click `PhytoFlow.app` → *Open*, or run `xattr -dr com.apple.quarantine PhytoFlow.app`.
* **Linux**: Mark the extracted binary executable (`chmod +x PhytoFlow`) and ensure WebKitGTK (`libwebkit2gtk-4.1-0`) is present, or launch with `./PhytoFlow --web`.

### 2. Reproducing All v0.5.0 Manuscript Results
```bash
git clone https://github.com/ShuhengYu/PhytoFlow.git
cd PhytoFlow

# Step 1: Run full automated QA & security regression suite (69 tests)
pytest -v

# Step 2: Part 0 — 127-pair fixed NG86 Ka/Ks audit vs KaKs_Calculator 2.0 (-m NG)
python scripts/run_sprint_b_part0_ng86_audit.py

# Step 3: Part 1 — Arabidopsis 3'-UMI PE protocol guard + 10-WT GSE289280 Matrix DE + linked AtWRKY
python scripts/run_sprint_b_part1_arabidopsis.py

# Step 4: Part 2 — 5-portal real 7-stage production M2 worker stress test
python scripts/run_sprint_b_part2_5species_worker.py

# Step 5: Part 3 — 19.39 GB B. napus PRJNA682529 (pilot_6) Salmon/HISAT2/edgeR + linked BnaWRKY
python scripts/run_sprint_b_part3_brassica_prjna682529.py --subset pilot_6

# Step 6: Part 4 — 1.05 GB B. rapa PRJDB14827 Salmon/HISAT2/edgeR + linked BraWRKY
python scripts/run_sprint_b_part4_brapa_pe_dual_engine.py

# Step 7: Regenerate all v0.5.0 publication figures and export Word + LaTeX/Overleaf bundles
python scripts/build_v05_manuscript_figures.py
python scripts/export_manuscript.py --repo-url https://github.com/ShuhengYu/PhytoFlow
```
