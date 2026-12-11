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

# Step 1: Run automated QA & security test suite (20 tests)
pytest -v

# Step 2: Fetch public PRJNA1222333 dataset and run Salmon vs HISAT2+featureCounts benchmark
python scripts/fetch_case_study_prjna1222333.py
python scripts/run_case_study_benchmark.py

# Step 3: Run linked Arabidopsis WRKY (PF03106) and NAC (PF02365) + 5-database genome stress test
python scripts/run_wrky_case_study.py
python scripts/run_m3_multispecies_stress.py

# Step 4: Compile consolidated M4 benchmark figure and manuscript assets
python scripts/build_m4_benchmark_figure.py

# Step 5: Build and boot-verify standalone Windows executable
pyinstaller --clean --noconfirm phytoflow.spec
python scripts/verify_exe_bundle.py
```
