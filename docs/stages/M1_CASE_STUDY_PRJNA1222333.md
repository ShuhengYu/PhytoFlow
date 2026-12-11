# Stage M1 Public Real-Data Case Study & Cross-Engine Benchmark (`PRJNA1222333`)

> **Purpose**: Real full-genome plant RNA-seq stress test and publication-grade Case Study validating PhytoFlow's end-to-end remote Linux automation (`fastp` -> `Salmon` vs `HISAT2 + featureCounts` -> R `DESeq2` -> TAIR10 GO Enrichment -> SVG/PNG Figures & Bilingual HTML Report) on 100% public, reviewer-reproducible data.

---

## 1. Public Dataset & Reference Provenance

* **BioProject**: [`PRJNA1222333`](https://www.ebi.ac.uk/ena/browser/view/PRJNA1222333) — *SnRK2.4 and SnRK2.10 redundantly control developmental leaf senescence by sustaining ABA production and signaling* (*Arabidopsis thaliana* Col-0, Brassicaceae).
* **Comparison**: Wild-type 45-day senescing leaves (`WT_45d`, Treatment, n = 3) vs Wild-type 25-day mature leaves (`WT_25d`, Control, n = 3).
* **Reference Genome & Annotation**: NCBI RefSeq `GCF_000001735.4` (TAIR10.1, 7 sequences / ~119.7 Mb; 38,295 genes parsed automatically by PhytoFlow's GFF3 cleaner with NCBI `gene-` prefix normalization).
* **Functional Annotation**: Official Gene Ontology Consortium TAIR GAF (`tair.gaf.gz`) + `go-basic.obo` -> 141,333 gene–GO pairs (`arabidopsis_tair10_go.tsv`).
* **Reproducible Acquisition Script**: `python scripts/fetch_case_study_prjna1222333.py`
* **Reproducible Benchmark Script**: `python scripts/run_case_study_benchmark.py`

| Sample | Condition | SRA Run | Paired-End Reads | Compressed Size (R1+R2) |
| :--- | :--- | :--- | ---: | ---: |
| `WT_25d_1` | Control | `SRR32309067` | 5,012,184 | 489.2 MB |
| `WT_25d_2` | Control | `SRR32309066` | 5,835,926 | 572.4 MB |
| `WT_25d_3` | Control | `SRR32309065` | 4,086,940 | 398.4 MB |
| `WT_45d_1` | Treatment | `SRR32309062` | 2,514,894 | 245.1 MB |
| `WT_45d_2` | Treatment | `SRR32309061` | 2,736,075 | 259.5 MB |
| `WT_45d_3` | Treatment | `SRR32309060` | 2,859,672 | 252.9 MB |
| **Total** | **3 vs 3** | **6 PE runs (12 files)** | **23,045,691** | **2.22 GB** |

---

## 2. Cross-Engine Benchmark Results (`gls` Server, Load-Guarded 8 Threads)

Executed automatically from Windows desktop via PhytoFlow Remote SSH Mode against `gls` (`Intel Xeon Gold 6430`, isolated Conda environments `phytoflow_rna` & `phytoflow_r`, zero root / zero Docker):

| Metric | Engine A (`fastp + Salmon + DESeq2`) | Engine B (`fastp + HISAT2 + featureCounts + DESeq2`) |
| :--- | :---: | :---: |
| **Job ID** | `pf_20261211_101224_f81f9a` | `pf_20261211_103314_201a91` |
| **End-to-End Wall Time** | ~18.5 min (incl. `salmon index -k 23` + `--validateMappings`) | **13.5 min** (`810.1 s`, piped `hisat2 \| samtools sort`, zero SAM on disk) |
| **Quantified Genes** | 38,295 | 38,295 |
| **Upregulated DEGs** ($\log_2\text{FC} \ge 1, p_{\text{adj}} < 0.05$) | 3,043 | 3,040 |
| **Downregulated DEGs** ($\log_2\text{FC} \le -1, p_{\text{adj}} < 0.05$) | 3,687 | 3,621 |
| **Total Significant DEGs** | 6,730 | 6,661 |
| **Enriched GO Terms** (FDR < 0.05) | 577 | 576 |

### Cross-Engine Concordance Metrics
* **Mean per-sample $\log_2(\text{TPM}+1)$ Pearson $r$** (38,295 genes): **`0.9498`** (`0.9486` – `0.9511`)
* **Mean per-sample $\log_2(\text{TPM}+1)$ Spearman $\rho$**: **`0.9479`** (`0.9465` – `0.9488`)
* **Genome-wide $\log_2\text{FC}$ Pearson $r$**: **`0.9263`**
* **Shared Significant DEGs**: **`6,223`** (**`93.42%`** overlap of smaller set; Jaccard = **`0.8682`**)
* **Top-10 Enriched GO Terms Overlap**: **10 / 10 identical** (`chloroplast stroma`, `chloroplast envelope`, `structural constituent of ribosome`, `chloroplast thylakoid membrane`, `ribosome`, `thylakoid`, `translation`, `mRNA binding`, `cytosolic ribosome`, `plastid`).

---

## 3. Biological Validation (Canonical Leaf Senescence Markers)

PhytoFlow accurately recovered textbook *Arabidopsis* leaf senescence markers across both quantification engines (ready for direct linkage into **M2 One-Click NAC / WRKY Gene Family Analysis**):

| Gene ID | Symbol | Biological Role | Salmon $\log_2\text{FC}$ ($p_{\text{adj}}$) | HISAT2+fC $\log_2\text{FC}$ ($p_{\text{adj}}$) |
| :--- | :--- | :--- | :---: | :---: |
| `AT5G45890` | **SAG12** | Classic senescence-associated cysteine protease (UP) | **+14.384** ($4.3\times 10^{-28}$) | **+14.414** ($1.7\times 10^{-22}$) |
| `AT5G13080` | **WRKY75** | SA/ABA senescence WRKY transcription factor (UP) | **+7.867** ($5.1\times 10^{-14}$) | **+7.907** ($9.8\times 10^{-15}$) |
| `AT5G39610` | **ORE1 / ANAC092** | Master NAC leaf senescence regulator (UP) | **+5.666** ($7.3\times 10^{-23}$) | **+5.676** ($7.0\times 10^{-24}$) |
| `AT1G69490` | **NAP / ANAC029** | ABA-induced NAC senescence TF (UP) | **+2.875** ($1.1\times 10^{-11}$) | **+2.912** ($3.0\times 10^{-13}$) |
| `AT1G67090` | **RBCS1A** | Rubisco small subunit 1A — photosynthesis (DOWN) | **-4.945** ($5.6\times 10^{-24}$) | **-4.958** ($9.8\times 10^{-27}$) |
| `AT1G29930` | **CAB1 / LHCB1.3** | Light-harvesting chlorophyll-binding protein (DOWN) | **-5.280** ($3.2\times 10^{-7}$) | **-5.485** ($6.7\times 10^{-8}$) |

---

## 4. Real-World Engineering Hardening Discovered & Fixed During This Run
1. **NCBI RefSeq Plant GFF3 Normalization**: Automatically strips `gene-` prefix (`gene-AT1G01010` -> `AT1G01010`) and handles `lnc_RNA`/`ncRNA` parents so RefSeq plant annotations match TAIR/eggNOG/Ensembl IDs with zero manual editing.
2. **Vectorized Genome-Scale GO Enrichment**: Replaced R inner filtering loop with `split(annot$gene_id, annot$term_id)` + generic GO root filtering (`GO:0008150`/`0003674`/`0005575`), cutting 38,295-gene × 5,000-term enrichment to **< 1 second**.
3. **HPC-Resilient SSH Polling & Detached Re-Attach**: Caught transient SSH poll timeout without failing healthy background jobs (15-retry backoff + 8s polling cadence) and added `POST /api/jobs/{id}/reattach` + `JobManager.reattach_remote_job()` so users can close their laptop overnight and re-attach seamlessly.
4. **38k-Gene Publication Plot Scaling**: Adaptive scatter size/alpha, balanced Up/Down DEG heatmap sampling, PCA replicate label de-overlapping, and per-sample remote progress percentages.
