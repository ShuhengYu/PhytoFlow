# PhytoFlow

**One-Click Cross-Platform Plant Multi-Omics Desktop Workbench (Windows / macOS / Linux)**

[![Version: v0.5.0](https://img.shields.io/badge/Version-v0.5.0-064E3B.svg)](CHANGELOG.md)
[![License: MIT](https://img.shields.io/badge/License-MIT-emerald.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10+-blue.svg)](pyproject.toml)
[![Platform](https://img.shields.io/badge/Platform-Windows%20%7C%20macOS%20%7C%20Linux-teal.svg)](.github/workflows/ci-build.yml)
[![CI Build](https://github.com/ShuhengYu/PhytoFlow/actions/workflows/ci-build.yml/badge.svg)](https://github.com/ShuhengYu/PhytoFlow/actions/workflows/ci-build.yml)

**Repository**: <https://github.com/ShuhengYu/PhytoFlow> | **Authors**: Shuheng Yu & Xiaoming Song\* (College of Life Sciences, North China University of Science and Technology)

PhytoFlow is an open-source desktop application designed for wet-lab plant biologists who want **TBtools-like double-click simplicity** combined with **server-backed, reproducible end-to-end multi-omics pipelines**—from raw FASTQ files or author count matrices straight to publication-grade vector figures and bilingual reports, with zero root privileges and zero Docker required.

---

## Key Highlights (`v0.5.0`)

1. **True End-to-End One-Click Plant Multi-Omics Automation**:
   * **M1 Plant RNA-seq (`plant-rnaseq`)**: Accepts raw paired/single-end FASTQs (`fastp` → `Salmon` or `HISAT2 + featureCounts` → R `DESeq2`/`edgeR` → full-universe BH non-model plant GO/KEGG enrichment) **or** a first-class remote **Matrix route** (emitting honest `cpm_matrix.tsv`, preserving explicit DESeq2 `NA` diagnostics, and running full-universe BH GO enrichment including $k=0$ eligible terms).
   * **M2 Plant Gene Family (`plant-gene-family`)**: Single-click 7-stage workflow (`HMMER3`/`BLASTP` + ExPASy ProtParam Table 1 + `MAFFT` + `FastTree`/`IQ-TREE` + offline PWM motif discovery + distance-based paralogs with stop-codon-corrected Nei–Gojobori Eq. 1 $K_a/K_s$ + offline 2000 bp cis-element scanner with physical opposite-strand MeJA deduplication) with **native dropdown linkage to completed RNA-seq jobs** and clean `project_id` / `gene_id` / `official_symbol` separation.
2. **Plant-Specific Pre-Flight Guardrails (Validated on Real Public Archives)**:
   * **3′-Tag / UMI Paired-End Protocol Guard (`PROTOCOL_3PRIME_MISMATCH`)**: Intercepts asymmetric poly(T)/length 3′-UMI libraries (e.g., `PRJNA1222333`, `PRJNA1263448`) in ~10 s *before* alignment, guiding users to Matrix mode.
   * **Gmove Exon-less `CDS + UTR` Exon Reconstruction**: Automatically reconstructs exact spliced exons for Genoscope/Gmove plant GFF3s lacking explicit `exon`/`gene` features (e.g., *Brassica napus* Darmor-bzh v10 on BnaOmics: 108,190 loci recovered with zero preprocessing).
   * **Cross-Portal ID & Contig Harmonization**: Strips NCBI RefSeq `gene-` and Ensembl Plants `gene:` prefixes identically across pre-flight, M1, and M2; flags partial contig mismatches and Illumina multi-lane pseudoreplication.
3. **Zero-Root / Zero-Docker Hybrid Desktop Architecture**:
   * Native OS WebView (`pywebview`: EdgeWebView2 / WKWebView / WebKitGTK, plus `--web` fallback) with scoped read-only HMAC `file_token` isolation, `TrustedHostMiddleware`, CSP sandboxing, and global `MPL_RENDER_LOCK`.
   * Detached OpenSSH + user-space Conda offload (`setsid nohup`) with automatic CPU-load thread throttling for shared institutional Linux servers.
4. **100%-Offline 24-Tool BioChart Gallery (`phytoflow/charts/`)**:
   * Replaces external cloud plotting portals with 24 local publication tools across **Basic (10)**, **Advanced Statistical & Set (7)** (PCA, PCoA, correlation & unclipped-linkage clustered heatmaps, geometrically exact 2–4 set Venn / 5+ petal, UpSet, Sankey), and **Plant & Omics Specialty (7)** (Volcano with strict `padj` separation, MA, GO/KEGG bubble/bar, naturally sorted chromosome map, exon–intron/motif track, GWAS Manhattan & Q–Q).
   * Supports `.xlsx`/`.csv`/`.tsv`, direct Excel clipboard paste, built-in plant demos, **1-click import from completed PhytoFlow jobs**, Illustrator-editable **SVG / TrueType PDF / 300–600 DPI PNG**, and reproducible Python script ZIP bundles.

---

## Verified Real-Server Benchmarks (`v0.5.0`)

All metrics below were measured end-to-end on real public Brassicaceae datasets through PhytoFlow's hardened production workers (`docs/review_v0.4.0/sprint_b_revalidation_summary.json`):

| Validation Suite | Real Public Dataset / Genomes | Verified Results |
| :--- | :--- | :--- |
| **4n Polyploid Crop Dual-Engine M1 + M2** | ***B. napus* Darmor-bzh v10** (`PRJNA682529`, 19.39 GB PE, 6 BioSamples, 108,190 Gmove genes) | `Salmon` (25.6 min) vs `HISAT2+fC` (92.3 min): **$r=0.9823$**, 14,919 shared DEGs, **0 sign flips**; `DESeq2` vs `edgeR`: **$r=0.99996$** (99.56% overlap, **0 flips**); linked `BnaWRKY` (291 members, 2.6 min): **86 cold DEGs** (`74 Up / 12 Down`, balanced A 29.1% vs C 31.3%) |
| **3′-UMI Guard + 10-WT Matrix + M2** | ***A. thaliana* `PRJNA1222333 / GSE289280`** (10 WT UMI matrices, 10/10 SHA-256) | PE guard blocked 3′-UMI FASTQs in **10.0 s**; 10-WT Matrix `DESeq2` (48s) vs `edgeR` (24s): **$r=0.9898$**, Jaccard `0.9520`, **0 flips**, **8/8 canonical markers** recovered (incl. `WRKY53`/`WRKY6`); linked `AtWRKY` (`37 Up / 1 Dn`) & `AtNAC` (`44 Up / 9 Dn`) |
| **2n Crop Standard-PE Cross-Validation** | ***B. rapa* Chiifu v4.1** (`PRJDB14827`, 1.05 GB PE, 6 BioSamples) | `Salmon` (2.9 min) vs `HISAT2+fC` (8.2 min): **$r=0.9661$**, **0 flips**; `DESeq2` vs `edgeR`: **$r=0.9997$** (281/282 DEGs, **0 flips**); linked `BraWRKY` (150 members, 66s) |
| **5-Portal Production M2 Stress Test** | NCBI RefSeq, Ensembl Plants, NGDC/GWH, BRAD, BnaOmics (2n–4n) | **5/5 PASS** in **75.0–135.3 s** (full 7-stage M2 worker), **0 residual `gene:` IDs** |
| **Independent Gold-Standard Audits** | BioPython `ProtParam` & `Bio.Seq`, `KaKs_Calculator 2.0 -m NG`, `edgeR`/`limma-voom`/`fisher.test`, `HMMER3` | ProtParam MW/GRAVY $r=1.0000$; fixed NG86 **127/127 exact `Sd`/`Nd`**, $K_a/K_s$ $r=0.9989$; 3-way Bioconductor 95.9% consensus + exact Fisher/BH GO ($\max|\Delta\log_{10} p| = 4.26\times 10^{-14}$); cis-scanner **3,720/3,720 (100%)** |

---

## Quick Start

### 1. Download Pre-Built Desktop Release (Recommended for Wet-Lab Users)
Grab the standalone double-click bundle from the [GitHub Releases](https://github.com/ShuhengYu/PhytoFlow/releases) page (no Python, R, or Node installation required):
* **Windows x64**: `PhytoFlow-Windows-x64.zip` → extract and run `PhytoFlow.exe`
* **macOS Apple Silicon (M1–M4)**: `PhytoFlow-macOS-arm64.zip`
* **macOS Intel (x86\_64)**: `PhytoFlow-macOS-x86_64.zip`
* **Linux x64**: `PhytoFlow-Linux-x64.tar.gz`

### 2. Run from Source (Windows / macOS / Linux)
```bash
git clone https://github.com/ShuhengYu/PhytoFlow.git
cd PhytoFlow
python -m venv .venv
# Windows: .venv\Scripts\activate   |   macOS / Linux: source .venv/bin/activate
pip install -r requirements.txt
python -m phytoflow.main            # Native desktop window (or --web for browser mode)
```

### 3. Automated QA Suite & Reproduction Scripts
```bash
pytest -v                                                             # 69 automated QA & security checks
python scripts/run_sprint_b_part0_ng86_audit.py                       # 127-pair NG86 Ka/Ks audit
python scripts/run_sprint_b_part1_arabidopsis.py                      # 3'-UMI guard + 10-WT GSE289280 + AtWRKY
python scripts/run_sprint_b_part2_5species_worker.py                  # 5-portal real M2 production benchmark
python scripts/run_sprint_b_part3_brassica_prjna682529.py --dry-run   # 19.39 GB B. napus PRJNA682529 runner
python scripts/run_sprint_b_part4_brapa_pe_dual_engine.py             # 1.05 GB B. rapa PRJDB14827 runner
python scripts/build_v05_manuscript_figures.py                        # Regenerate v0.5.0 SVG/PNG figures
python scripts/export_manuscript.py --repo-url https://github.com/ShuhengYu/PhytoFlow
```

---

## Repository Layout

```text
PhytoFlow/
├── phytoflow/                 # Core desktop runtime, FastAPI API, pre-flight, engines, BioChart Gallery
├── frontend/                  # Decoupled zero-bundler ES JavaScript desktop workbench UI
├── plugins/
│   ├── plant-rnaseq/          # M1: One-click Plant RNA-seq plugin + Linux/R workers
│   └── plant-gene-family/     # M2: One-click Plant Gene Family plugin + remote HMMER/MAFFT/FastTree worker
├── manuscript/                # v0.5.0 Plant Methods manuscript (Markdown, Word .docx, LaTeX/Overleaf ZIP, SVG/PNG)
├── scripts/                   # Dev automation, Sprint B real-server benchmarks, figure & manuscript exporters
├── tests/                     # 69 automated unit, security, pre-flight, BioCharts, and E2E tests
├── docs/                      # Stage README/PIPELINE specs & v0.4.0/v0.5.0 forensic audit reports
├── phytoflow.spec             # Cross-platform PyInstaller bundle spec
├── CHANGELOG.md               # Release changelog (v0.1.0 – v0.5.0)
├── LICENSE                    # MIT License
└── THIRD_PARTY_LICENSES.md    # Third-party bioinformatics tool licenses & citations
```

---

## License & Citation

PhytoFlow is released under the **MIT License** (see [LICENSE](LICENSE) and [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md)). Every completed run emits `reproducibility_bundle.json` containing exact software versions, parameters, input checksums, commands, and full citations.
