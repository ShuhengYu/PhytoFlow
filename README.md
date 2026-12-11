# PhytoFlow

**One-Click Cross-Platform Plant Multi-Omics Desktop Workbench (Windows / macOS / Linux)**

[![License: MIT](https://img.shields.io/badge/License-MIT-emerald.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10+-blue.svg)](pyproject.toml)
[![Platform](https://img.shields.io/badge/Platform-Windows%20%7C%20macOS%20%7C%20Linux-teal.svg)](.github/workflows/ci-build.yml)
[![CI Build](https://github.com/ShuhengYu/PhytoFlow/actions/workflows/ci-build.yml/badge.svg)](https://github.com/ShuhengYu/PhytoFlow/actions/workflows/ci-build.yml)

**Repository**: <https://github.com/ShuhengYu/PhytoFlow> | **Authors**: Shuheng Yu & Xiaoming Song\* (College of Life Sciences, North China University of Science and Technology)

PhytoFlow is an open-source desktop application designed for wet-lab plant biologists who want **TBtools-like double-click simplicity** combined with **end-to-end automated multi-omics pipelines** (from raw FASTQ files straight to publication-grade vector figures and reproducible bilingual reports).

---

## Key Highlights

1. **True End-to-End One-Click Automation**: Drop in raw plant FASTQ files (or a count matrix), genome FASTA, GFF3/GTF, and sample sheet -> receive cleaned matrices (Counts/TPM), PCA, Volcano, Clustered DEG Heatmap, non-model plant GO/KEGG enrichment, and a self-contained bilingual (ZH/EN) HTML report.
2. **Local-Remote Hybrid Desktop Architecture (Zero Root / Zero Docker)**:
   * **Local Mode**: Native desktop window (`pywebview` via EdgeWebView2 / WKWebView / WebKitGTK) with built-in zero-R lightweight execution and synthetic Brassicaceae demo for instant offline verification on any laptop.
   * **Remote SSH Mode**: Seamlessly connects to your lab's shared Linux server (no root, no Docker — pure OpenSSH + user-space Conda) to run heavy plant genomes (`fastp -> Salmon / HISAT2+featureCounts -> R DESeq2/edgeR`) detached in the background with automatic CPU-load thread guardrails, pulling only compact results and figures back to your desktop.
3. **Plant Genomics Pre-flight Validator & GFF3 Auto-Cleaner**: Catches chromosome naming drift (`Chr1` vs `chr1`), malformed/orphan exons, multi-isoform redundancy (extracts longest isoform + `tx2gene.tsv`), sample sheet errors, and large-genome RAM limits *before* wasting hours of compute.
4. **Unified Publication Plot Studio + 24-Tool Offline BioChart Gallery (`v0.4.0`)**:
   * **Job Figures Mode**: Adjust $|\log_2\text{FC}|$, `padj`, journal palettes, and highlighted gene IDs in real time and re-export vector **SVG + PNG** figures without re-running upstream alignment.
   * **Offline BioChart Gallery (24 Tools)**: Synthesizes OmicShare/微生信/ChiPlot/HiPlot & ECharts-style visual gallery UX 100% locally (zero data upload, zero paywall) across **Basic Plots (10)**, **Advanced Statistical & Set Plots (7)** (PCA, PCoA, Correlation Heatmap, Clustered Heatmap, Venn/Petal, UpSet, Sankey), and **Plant & Omics Specialty Plots (7)** (Volcano, MA, GO/KEGG Bubble/Bar, Chromosome Map, Gene Structure/Motif Track, GWAS Manhattan & Q–Q). Supports `.xlsx`/`.csv`/`.tsv` upload, direct Excel clipboard paste, built-in plant demos & templates, **1-click import from completed PhytoFlow jobs**, Illustrator-editable **SVG / TrueType PDF / 300–600 DPI PNG**, and reproducible Python script ZIP bundles (`50/50 pytest`).
5. **Extensible Plugin SDK v1**: Declarative `plugin.manifest.json` architecture ready for **M2 One-Click Plant Gene Family Analysis** (with offline cis-element scanner and native RNA-seq expression heatmap linkage) and future modules (WGCNA, metabolomics integration, BSA, resequencing).

---

## Quick Start

### 1. Run from Source (Windows / macOS / Linux)
```bash
git clone https://github.com/ShuhengYu/PhytoFlow.git
cd PhytoFlow
python -m venv .venv
# Windows:
.venv\Scripts\activate
# macOS / Linux:
# source .venv/bin/activate

pip install -r requirements.txt
python -m phytoflow.main          # Opens native desktop window
# Or run in browser mode:
python -m phytoflow.main --web
```

### 2. Dev & QA Automation CLI
```bash
python scripts/dev_automate.py test                       # Unit + local E2E pytest suite
python scripts/dev_automate.py probe-gls                  # Inspect remote Linux server health & Conda envs
python scripts/dev_automate.py demo-local                 # Local Brassicaceae one-click demo
python scripts/dev_automate.py demo-gls --aligner salmon  # Remote E2E smoke test on gls (<=4 threads)
python scripts/dev_automate.py build-desktop              # Build standalone desktop bundle via PyInstaller
```

### 3. Cross-Platform Standalone Releases
GitHub Actions (`.github/workflows/ci-build.yml`) automatically runs the full test matrix and builds standalone installers/bundles for:
* **Windows** (`dist/PhytoFlow/PhytoFlow.exe`)
* **macOS** (`dist/PhytoFlow.app`)
* **Linux** (`dist/PhytoFlow/PhytoFlow`)

---

## Repository Layout

```text
PhytoFlow/
├── phytoflow/                 # Core desktop runtime, FastAPI API, pre-flight, engines, report builder
├── frontend/                  # Decoupled zero-bundler modern desktop workbench UI
├── plugins/
│   ├── plant-rnaseq/          # M1: Ready — One-click Plant RNA-seq plugin + Linux/R scripts
│   └── plant-gene-family/     # M2: Ready — One-click Plant Gene Family plugin + remote HMMER/MAFFT/FastTree orchestrator
├── manuscript/                # M4: English Tools manuscript draft, Supplementary Information & vector figures
├── scripts/                   # Dev automation, public case studies, stress test, EXE verifier & M4 benchmark builder
├── tests/                     # Automated unit, safety, pre-flight, and E2E test suite
├── docs/stages/               # Per-stage README.md & PIPELINE.md documentation (M1, M2, ...)
├── PIPELINE.md                # Full technical pipeline & reproducibility specification
├── phytoflow.spec             # Cross-platform PyInstaller bundle spec
├── LICENSE                    # MIT License
└── THIRD_PARTY_LICENSES.md    # Third-party bioinformatics tool licenses & citations
```

---

## Roadmap & Stage Documentation

| Stage | Scope | Documentation | Status |
| :--- | :--- | :--- | :---: |
| **M1** | Cross-platform desktop shell, Plant Pre-flight & GFF3 cleaner, Local + Remote SSH dual engine, One-Click Plant RNA-seq (`fastp` + `Salmon`/`HISAT2+featureCounts` + `DESeq2/edgeR` + GO/KEGG + Interactive Studio + Bilingual HTML Report), Plugin SDK v1 | [M1_README.md](docs/stages/M1_README.md) · [M1_PIPELINE.md](docs/stages/M1_PIPELINE.md) | **Completed & Verified** |
| **M2** | One-Click Plant Gene Family Analysis (HMM+BLAST, ExPASy Table 1, MAFFT+FastTree/IQ-TREE, 4-in-1 tree/domain/motif/gene structure plot, chromosome map & Nei-Gojobori Ka/Ks, offline 2000 bp plant cis-element scanner, native RNA-seq expression heatmap linkage) | [M2_README.md](docs/stages/M2_README.md) · [M2_PIPELINE.md](docs/stages/M2_PIPELINE.md) · [M2_CASE_STUDY_WRKY.md](docs/stages/M2_CASE_STUDY_WRKY.md) | **Completed & Verified** |
| **M3** | Multi-species 5-database plant genome stress test (NCBI RefSeq, Ensembl Plants, NGDC/GWH, BRAD, BnaOmics), *Arabidopsis* NAC (`PF02365`) linked case study, 3-round Codex (`gpt-6.2-sol`) security/algorithmic hardening (`20/20 pytest`), standalone Windows `PhytoFlow.exe` build & boot verification | [M3_README.md](docs/stages/M3_README.md) · [M3_PIPELINE.md](docs/stages/M3_PIPELINE.md) | **Completed & Verified** |
| **M4** | Quantitative multi-dimensional benchmark summary & vector figures (`manuscript/figures/`), submission-ready English Tools manuscript draft + Supplementary Information, independent Codex peer-review revision | [M4_README.md](docs/stages/M4_README.md) · [M4_PIPELINE.md](docs/stages/M4_PIPELINE.md) · [PhytoFlow_Manuscript_Draft.md](manuscript/PhytoFlow_Manuscript_Draft.md) | **Completed & Verified** |

---

## License & Citation

PhytoFlow is released under the **MIT License** (see `LICENSE` and `THIRD_PARTY_LICENSES.md`). Every completed run automatically generates `reproducibility_bundle.json` containing exact software versions, parameter snapshots, input checksums, commands, and full references for manuscript Methods sections.
