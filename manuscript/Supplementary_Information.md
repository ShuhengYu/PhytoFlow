# Supplementary Information — PhytoFlow

**Manuscript**: *PhytoFlow: A Cross-Platform Desktop Workbench Unifying One-Click Plant Transcriptomics and Gene Family Analysis*

**Authors**: Shuheng Yu¹ and Xiaoming Song¹,\*  
¹ College of Life Sciences, North China University of Science and Technology, Tangshan 063210, Hebei, China (`*` Corresponding author)

---

## Supplementary Table S1. Public *Arabidopsis thaliana* RNA-seq Dataset (`PRJNA1222333`)

| Sample ID | Experimental Group | SRA Run Accession | Layout | Compressed Size (R1 + R2) | Biological Context |
| :--- | :--- | :--- | :---: | :---: | :--- |
| `WT_25d_1` | Control (`WT_25d`) | `SRR32309727` | Paired-end (PE) | ~0.37 GB | Col-0 mature green leaves (25 days) |
| `WT_25d_2` | Control (`WT_25d`) | `SRR32309728` | Paired-end (PE) | ~0.37 GB | Col-0 mature green leaves (25 days) |
| `WT_25d_3` | Control (`WT_25d`) | `SRR32309729` | Paired-end (PE) | ~0.37 GB | Col-0 mature green leaves (25 days) |
| `WT_45d_1` | Treatment (`WT_45d`) | `SRR32309730` | Paired-end (PE) | ~0.37 GB | Col-0 naturally senescing leaves (45 days) |
| `WT_45d_2` | Treatment (`WT_45d`) | `SRR32309731` | Paired-end (PE) | ~0.37 GB | Col-0 naturally senescing leaves (45 days) |
| `WT_45d_3` | Treatment (`WT_45d`) | `SRR32309732` | Paired-end (PE) | ~0.37 GB | Col-0 naturally senescing leaves (45 days) |

* **Total Input Volume**: 23.05 million read pairs (2.22 GB compressed FASTQ).
* **Reference Genome & Annotation**: NCBI RefSeq `GCF_000001735.4` (TAIR10.1), 119.7 Mb, 38,295 quantified genes.
* **Functional Annotation**: Official TAIR Gene Ontology GAF (`gene_association.tair.gz`, 141,333 unique gene–GO pairs).

---

## Supplementary Table S2. Cross-Engine RNA-seq Concordance (`Salmon` vs. `HISAT2 + featureCounts`)

| Metric | `Salmon + DESeq2` | `HISAT2 + featureCounts + DESeq2` | Concordance / Notes |
| :--- | :---: | :---: | :--- |
| **Job ID** | `pf_20261211_101224_f81f9a` | `pf_20261211_103314_201a91` | Executed on `gls` (4 threads) |
| **Wall-Clock Runtime** | 1,045.1 s (17.4 min) | 810.1 s (13.5 min) | Includes index build + R + plotting |
| **Quantified Genes** | 38,295 | 38,295 | 100% shared gene universe |
| **Significant Up / Down DEGs** | 3,043 / 3,687 (6,730) | 3,040 / 3,621 (6,661) | 6,223 shared DEGs (93.42% overlap, Jaccard 0.8682) |
| **Enriched GO Terms (FDR < 0.05)** | 577 | 576 | 10/10 identical top GO terms |
| **Mean $\log_2(\text{TPM}+1)$ Pearson $r$** | — | — | **0.9498** (range 0.9486–0.9511; Spearman $\rho = 0.9479$) |
| **Genome-wide $\log_2\text{FC}$ Pearson $r$** | — | — | **0.9263** |
| **`SAG12` (`AT5G45890`) $\log_2\text{FC}$** | $+14.384$ ($p_{\text{adj}} = 4.31 \times 10^{-28}$) | $+14.414$ ($p_{\text{adj}} = 1.71 \times 10^{-22}$) | Classic senescence activator (UP) |
| **`WRKY75` (`AT5G13080`) $\log_2\text{FC}$** | $+7.867$ ($p_{\text{adj}} = 5.11 \times 10^{-14}$) | $+7.907$ ($p_{\text{adj}} = 9.79 \times 10^{-15}$) | Senescence WRKY TF (UP) |
| **`ORE1/ANAC092` (`AT5G39610`) $\log_2\text{FC}$** | $+5.666$ ($p_{\text{adj}} = 7.35 \times 10^{-23}$) | $+5.676$ ($p_{\text{adj}} = 6.96 \times 10^{-24}$) | Master senescence NAC TF (UP) |
| **`NAP/ANAC029` (`AT1G69490`) $\log_2\text{FC}$** | $+2.875$ ($p_{\text{adj}} = 1.15 \times 10^{-11}$) | $+2.912$ ($p_{\text{adj}} = 2.96 \times 10^{-13}$) | ABA-induced senescence NAC TF (UP) |
| **`RBCS1A` (`AT1G67090`) $\log_2\text{FC}$** | $-4.945$ ($p_{\text{adj}} = 5.56 \times 10^{-24}$) | $-4.958$ ($p_{\text{adj}} = 9.82 \times 10^{-27}$) | Photosynthesis Rubisco marker (DOWN) |
| **`CAB1/LHCB1.3` (`AT1G29930`) $\log_2\text{FC}$** | $-5.280$ ($p_{\text{adj}} = 3.25 \times 10^{-7}$) | $-5.485$ ($p_{\text{adj}} = 6.73 \times 10^{-8}$) | Light-harvesting complex (DOWN) |
| **`WRKY53` (`AT4G23810`) $\log_2\text{FC}$** | $+0.662$ ($p_{\text{adj}} = 0.407$, NS) | $-0.205$ ($p_{\text{adj}} = 0.853$, NS) | Early-senescence regulator (NS at 45d) |
| **`WRKY6` (`AT1G62300`) $\log_2\text{FC}$** | $+1.139$ ($p_{\text{adj}} = 0.138$, NS) | $+1.161$ ($p_{\text{adj}} = 0.110$, NS) | Early-senescence regulator (NS at 45d) |

---

## Supplementary Table S3. Embedded Offline 20-Element Plant Cis-Regulatory Motif Library

| Element | Functional Category | Biological Role | Consensus Regex (Both Strands) |
| :--- | :--- | :--- | :--- |
| `ABRE` | Hormone | Abscisic acid (ABA) responsiveness | `ACGTG[GT]` |
| `CGTCA-motif` | Hormone | MeJA responsiveness | `CGTCA` |
| `TGACG-motif` | Hormone | MeJA responsiveness | `TGACG` |
| `TCA-element` | Hormone | Salicylic acid responsiveness | `CCATCTTTTT\|TCAGAAGAGG` |
| `TGA-element` | Hormone | Auxin responsiveness | `AACGAC` |
| `AuxRR-core` | Hormone | Auxin responsiveness | `GGTCCAT` |
| `P-box` | Hormone | Gibberellin responsiveness | `CCTTTTG` |
| `GARE-motif` | Hormone | Gibberellin responsiveness | `TCTGTTG` |
| `ERE` | Hormone | Ethylene responsiveness | `ATTTTAAA` |
| `MBS` | Stress | Drought inducibility (MYB binding) | `CAACTG` |
| `DRE/CRT` | Stress | Drought & cold responsiveness (CBF/DREB) | `[AG]CCGAC` |
| `LTR` | Stress | Low-temperature responsiveness | `CCGAAA` |
| `ARE` | Stress | Anaerobic induction | `AAACCA` |
| `W-box` | Defense | WRKY binding / defense & leaf senescence | `TTGAC[CT]` |
| `TC-rich` | Defense | Defense and stress responsiveness | `ATTTTCTCCA\|GTTTTCTTAC` |
| `WUN-motif` | Defense | Wound responsiveness | `AAATTTCCT` |
| `G-box` | Light | Light & ABA responsiveness | `CACGTG` |
| `Box-4` | Light | Light responsiveness | `ATTAAT` |
| `TCT-motif` | Light | Light responsiveness | `TCTTAC` |
| `CAT-box` | Development | Meristem expression | `GCCACT` |

---

## Supplementary Table S4. Software Environment and Verified Tool Versions

| Layer / Conda Environment | Verified Software Versions |
| :--- | :--- |
| **Desktop Runtime (Windows 10)** | Python 3.13.3, FastAPI, Uvicorn, pywebview (EdgeWebView2), NumPy, Pandas, SciPy, Matplotlib, PyInstaller 6.22.3 (`PhytoFlow.exe` 180.8 MB) |
| **Remote RNA-seq Env (`phytoflow_rna`)** | `fastp 1.4.0`, `salmon 2.12.0`, `hisat2 2.2.3`, `samtools 1.25`, `featureCounts 2.1.1`, `seqkit 2.14.0`, Python 3.11.18 |
| **Remote R Statistics Env (`phytoflow_r`)** | `R 4.5.3`, `DESeq2`, `edgeR`, `limma`, `ggplot2`, `pheatmap` |
| **Remote Gene Family Env (`glsbase`, read-only)** | `HMMER3 (hmmsearch)`, `BLAST+ (makeblastdb/blastp)`, `MAFFT v7`, `FastTree 2`, `IQ-TREE 3` |

---

## Supplementary Table S5. Independent Multi-Round Code & Scientific Audit Log (Codex `gpt-6.2-sol`)

| Audit Round | Scope | Key Issues Identified | Resolution & Regression Test |
| :---: | :--- | :--- | :--- |
| **Round 1** | `phytoflow/core/remote_ssh.py` | Unchecked `rmtree` target in `download_directory`; non-atomic remote delete before `scp` in `upload_path`; masked exit status in `cancel_remote_job` | Strict resolved-child guard, staging+`mv` atomic swap, honest `kill` return code, SSH retry backoff (`tests/test_remote_ssh_safety.py`) |
| **Round 2** | `phytoflow/core/preflight.py`, `gene_family.py`, `run_genefamily_remote.py` | Partial FASTA–GFF contig mismatches ignored when $\ge 1$ contig matched; missing Ensembl `gene:` prefix; Illumina multi-lane splitting without warning; Jukes–Cantor saturation clamping (`Ks=3.2381`) and $K_s=0 \to K_a/K_s=0$; unverified `"WGD/Segmental"` label | Per-contig `CHROM_PARTIAL_MISMATCH`, `gene:` normalization, `ILLUMINA_LANE_RE` warning, `None`/`NaN` (`Undetermined`) on saturation/$K_s=0$, conservative `Tandem`/`Proximal`/`Dispersed / WGD-candidate` classes (`tests/test_preflight.py`, `tests/test_gene_family.py`) |
| **Round 3** | `phytoflow/api/app.py`, `phytoflow/main.py` | Unauthenticated loopback API; `deg-preview` missing symlink-escape guard; port TOCTOU race and abrupt `os._exit(0)` shutdown | `TrustedHostMiddleware`, 256-bit `X-PhytoFlow-Token` + `SameSite=Strict` cookie auth, shared `_resolve_safe_job_file`, bound socket passed via `sockets=[sock]`, unified graceful shutdown (`tests/test_api_security.py`) |
| **Round 4** | `manuscript/PhytoFlow_Manuscript_Draft.md` & Fig. 5D | Clarify `featureCounts` gene-ID identity via `cleaned.gtf`; avoid overstating single-contrast agreement, point $K_a/K_s$, WGD assignment, or proportional WRKY scaling; replace unmeasured step-count bars in Fig. 5D | Documented `cleaned.gtf -g gene_id` parity, reported 6/8 markers + GO rank 6/7 swap, stated conservative point $K_a/K_s$ & WRKY/1,000-protein density (`2.33` vs `2.95`), replaced Fig. 5D with directly measured wall-clock runtimes |
| **Round 5** | `v0.3.0` UI Redesign (`frontend/`, `api/app.py`, `main.py`) | External-browser report 401 auth mismatch; HTML/SVG iframe CSP isolation; `NaN` JSON serialization in table explorer; macOS Intel x86\_64 CI coverage | Scoped read-only HMAC `file_token` (`?token=`) + CSP `sandbox` headers, `.astype(object)` null guard, unified i18n/theme/table explorer, `macos-15-intel` CI build (`23/23 pytest`) |
| **Round 6** | `v0.4.0` 24-Tool Offline BioChart Gallery (`phytoflow/charts/`, `frontend/biocharts.js`) | Matplotlib concurrent render lock; XLSX zip-bomb guard; stale render overwrite; workbook sheet-name leak across uploads; TSV clipboard leading-tab stripping; language-switch state reset | Thread-safe `_render_lock`, 60 MB XLSX uncompressed cap, monotonic `renderSeq` + queued redraw, fresh-upload sheet reset, newline-only trim preserving TSV delimiters, i18n state preservation (`50/50 pytest`) |

---

## Supplementary Table S6. Independent Third-Party Gold-Standard Accuracy Validation

| # | PhytoFlow Module | Independent Gold-Standard Reference | Real Plant Test Set | Quantitative Concordance Metrics | Notes / Interpretation |
| :---: | :--- | :--- | :--- | :--- | :--- |
| **B1** | **ExPASy ProtParam Table 1** | BioPython `Bio.SeqUtils.ProtParam.ProteinAnalysis` | 186 real *A. thaliana* proteins (72 WRKY + 114 NAC) | **MW**: $r = 1.000000$, MAE $= 0.0026$ kDa<br>**GRAVY**: $r = 0.999999$, MAE $= 0.0003$<br>**pI**: $r = 0.999796$, MAE $= 0.0184$ | Exact MW & GRAVY; 0.018 pI difference reflects standard minor terminal $\text{p}K_a$ table convention |
| **B2** | **Saturation-Aware Nei–Gojobori $K_a/K_s$** | Official `KaKs_Calculator 2.0` (`-m NG` & `-m YN`) | 127 paralogous pairs (50 WRKY + 77 NAC; 73 estimable, 54 saturated) | **vs. `-m NG` ($n=73$)**: $K_a$ $r = 0.999996$ (MAE $0.0035$); $K_s$ $r = 0.99022$; $K_a/K_s$ $r = 0.99724$, $\rho = 0.9909$ (MAE $0.0306$)<br>**Saturation filter**: **54/54 (100.0%)** confirmed `NA` (32) or $K_s > 2.0$ (22)<br>**vs. `-m YN` ($n=72$)**: $K_a/K_s$ $r = 0.9145$, $\rho = 0.8382$ | **100.0%** purifying-selection direction agreement ($K_a/K_s < 1$) across all estimable pairs in both NG (73/73) and YN (72/72) |
| **B3** | **RNA-seq `DESeq2` & Vectorized Hypergeometric GO** | Independent Bioconductor `edgeR` (GLM-QLF), `limma-voom`, & exact `stats::fisher.test` | `PRJNA1222333` (14,578 expressed genes; 576 significant GO terms) | **DESeq2 vs. edgeR**: $\log_2\text{FC}$ $r = 0.9984$ ($\rho = 0.9998$), 6,053/6,153 (**98.37%**) DEG overlap, Jaccard $0.8824$<br>**DESeq2 vs. limma-voom**: $\log_2\text{FC}$ $r = 0.9890$ ($\rho = 0.9958$), 5,999 (**97.50%**) overlap<br>**3-way consensus**: **5,983 (97.24%)** DEGs<br>**GO vs. `fisher.test`**: $\max|\Delta\log_{10} p| = 4.26 \times 10^{-14}$ | Machine IEEE-754 double-precision identity across all 576 significant GO terms |
| **B4** | **Offline PWM Motifs & 2000 bp Cis-Scanner** | Independent `HMMER3` Pfam envelopes (`PF03106`/`PF02365`) & BioPython `Bio.Seq` | 186 proteins & 186 × 20 = 3,720 promoter cis cells (3,630 hits) | **AtWRKY motifs**: **100.0%** Pfam precision (219/219), **100.0%** member recall (72/72)<br>**AtNAC motifs**: **99.70%** Pfam precision (329/330), **73.68%** member recall (84/114)<br>**Cis-scanner**: **3,720/3,720 (100.00%)** exact cell match (3,630/3,630 hits) | Lower NAC recall honestly reflects 30 sequence-divergent N-terminal NACs below strict ungapped PWM cutoff; zero-error both-strand promoter scanner |

### Supplementary Figure S1
* **File**: `manuscript/figures/FigS1_External_GoldStandard_Validation.svg` / `.png`
* **Legend**: **Independent Third-Party Gold-Standard Accuracy Validation of PhytoFlow.** **(A)** Isoelectric point (pI), molecular weight, and GRAVY concordance against BioPython `ProtParam` across 186 real *Arabidopsis* proteins (72 WRKY + 114 NAC). **(B)** Paralogous $K_a/K_s$ concordance against official `KaKs_Calculator 2.0` (`-m NG`, $n=73$ non-saturated pairs, $r = 0.99724$, $\rho = 0.9909$; 54/54 saturated exclusions independently confirmed as `NA` or $K_s > 2.0$; `-m YN` cross-model $r = 0.9145$). **(C)** Three-way Bioconductor RNA-seq differential expression concordance on `PRJNA1222333` (`DESeq2` vs. `edgeR` GLM-QLF $r = 0.9984$ and `limma-voom` $r = 0.9890$; 5,983 three-way consensus DEGs) and machine-precision exact `stats::fisher.test` verification across all 576 significant GO terms ($\max|\Delta\log_{10} p| = 4.26 \times 10^{-14}$). **(D)** Offline PWM motif Pfam-domain precision/recall against independent `HMMER3` domain envelopes and 100.0% (3,720/3,720 cells) both-strand promoter cis-element audit against BioPython `Bio.Seq`.

---

## Supplementary Protocol: Installation, First-Launch Notes, and Reproduction Commands

### 1. Unsigned Desktop Binary First-Launch Guidance
Prior to institutional EV code signing, operating systems may display a standard unknown-publisher warning on first launch:
* **Windows**: In SmartScreen, click *More info* → *Run anyway*.
* **macOS**: Control-click `PhytoFlow.app` → *Open*, or run `xattr -dr com.apple.quarantine PhytoFlow.app`.
* **Linux**: Mark the extracted binary executable (`chmod +x PhytoFlow`) and ensure WebKitGTK (`libwebkit2gtk-4.1-0`) is present, or launch with `./PhytoFlow --web`.

### 2. Reproducing All Manuscript Results
```bash
# Clone the official repository
git clone https://github.com/ShuhengYu/PhytoFlow.git
cd PhytoFlow

# Step 1: Run automated QA & security test suite (23 tests)
pytest -v

# Step 2: Fetch public PRJNA1222333 dataset and run Salmon vs HISAT2+featureCounts benchmark
python scripts/fetch_case_study_prjna1222333.py
python scripts/run_case_study_benchmark.py

# Step 3: Run linked Arabidopsis WRKY (PF03106) and NAC (PF02365) + 5-database genome stress test
python scripts/run_wrky_case_study.py
python scripts/run_m3_multispecies_stress.py

# Step 4: Run 4-way independent third-party gold-standard accuracy benchmarks (Fig S1 + Table S6)
python scripts/run_external_accuracy_benchmarks.py

# Step 5: Compile consolidated M4 benchmark figure and manuscript Word/LaTeX exports
python scripts/build_m4_benchmark_figure.py
python scripts/export_manuscript.py --repo-url https://github.com/ShuhengYu/PhytoFlow

# Step 6: Build and boot-verify standalone Windows executable
pyinstaller --clean --noconfirm phytoflow.spec
python scripts/verify_exe_bundle.py
```
