# PhytoFlow: A Cross-Platform Desktop Workbench Unifying One-Click Plant Transcriptomics and Gene Family Analysis

**Authors**: Shuheng Yu¹ and Xiaoming Song¹,\*

**Affiliation**:  
¹ College of Life Sciences, North China University of Science and Technology, Tangshan 063210, Hebei, China

**Correspondence**:  
\* Xiaoming Song, Ph.D., Professor, College of Life Sciences, North China University of Science and Technology, Tangshan 063210, Hebei, China. Email: `[corresponding_email@ncst.edu.cn]`  
First author: Shuheng Yu (M.S. Candidate), College of Life Sciences, North China University of Science and Technology. Email: `[first_author_email@ncst.edu.cn]`

**Running Title**: PhytoFlow: One-Click Plant Multi-Omics Desktop Workbench

**Target Venues**: *Bioinformatics* (Application Note / Original Paper), *Plant Methods* (Software), or *Plant Communications* (Resource / Software)

**Keywords**: Plant transcriptomics; RNA-seq automation; Gene family analysis; Brassicaceae; Polyploid plant genomes; Desktop bioinformatics workbench; Reproducible workflows

---

## Abstract

### Motivation
Wet-lab plant biologists routinely perform paired RNA-seq differential expression and gene family analyses to identify candidate transcription factors and functional loci. Yet existing software forces a trade-off between command-line workflow engines (e.g., `nf-core/rnaseq`, Snakemake) that require Linux, Docker, or root administration, and modular graphical toolkits (e.g., TBtools-II, Galaxy, and external web portals such as MEME Suite and PlantCARE) that require users to manually chain disparate utilities, reformat intermediate tables, and rely on third-party web servers. Furthermore, plant genomics introduces distinct technical failure modes—heterogeneous GFF3/GTF dialects across public repositories, pervasive alternative splicing, and gigabase-scale polyploid crop genomes that exceed laptop memory while campus Linux servers disallow root or Docker containers.

### Results
We present **PhytoFlow**, an open-source, cross-platform (Windows, macOS, Linux) double-click desktop workbench engineered around a hybrid local–remote architecture requiring neither root privileges nor Docker. PhytoFlow integrates: (i) a **Plant Pre-flight Validator & GFF3 Auto-Cleaner** that resolves chromosome drift, normalizes heterogeneous repository gene identifiers (`gene-`, `gene:`, `locus_tag`), flags multi-lane Illumina pseudoreplication, and extracts longest coding isoforms prior to compute; (ii) an integrated **Plant RNA-seq Pipeline** (`fastp` → `Salmon` or `HISAT2 + featureCounts` → `DESeq2/edgeR` → custom non-model plant GO/KEGG enrichment) paired with an interactive vector Plot Studio; and (iii) an integrated **Plant Gene Family Module** (`HMMER3/BLASTP`, ExPASy ProtParam physicochemical Table 1, `MAFFT` + `FastTree`/`IQ-TREE`, zero-dependency conserved motif discovery, distance-based duplication classification with saturation-aware Nei–Gojobori $K_a/K_s$, and a built-in offline 2000 bp plant cis-regulatory element scanner) with **native linkage to completed RNA-seq runs**. On a six-library public *Arabidopsis thaliana* leaf senescence contrast (`PRJNA1222333`, 23.05M read pairs), `Salmon` and `HISAT2+featureCounts` showed high cross-engine agreement across 38,295 shared genes (mean $\log_2(\text{TPM}+1)$ Pearson $r = 0.9498$, $\log_2\text{FC}$ $r = 0.9263$, 93.42% DEG overlap, and the same ten leading GO terms with ranks 6 and 7 exchanged) in 13.5–17.4 minutes on 4 threads. Native transcriptome linkage completed *AtWRKY* (72 members; 29 Up / 2 Down senescence DEGs, including `WRKY75` at $+7.91\;\log_2\text{FC}$) in 80.0 s and *AtNAC* (114 members; offline recovery of all five canonical NAC subdomains A–E; 37 Up / 5 Down DEGs, including `ORE1/ANAC092` at $+5.68$ and `NAP/ANAC029` at $+2.91$) in 55.1 s. Across five public plant genome databases spanning diploid *A. thaliana* and ~1 Gb allotetraploid *Brassica* crops (NCBI RefSeq, Ensembl Plants, NGDC/GWH, BRAD, BnaOmics), PhytoFlow achieved a 100% pass rate (5/5) in under 22 s per genome.

### Availability and Implementation
PhytoFlow is implemented in Python (FastAPI, pywebview, NumPy/Pandas/SciPy/Matplotlib), vanilla ES JavaScript, and R (`DESeq2/edgeR`), and is distributed under the permissive **MIT License** with standalone desktop build specifications (`PyInstaller`) and automated CI workflows for Windows, macOS, and Linux. Every completed run emits a machine-readable `reproducibility_bundle.json` capturing exact tool versions, parameters, commands, and citations. Source code, test suites, public case-study scripts, and pre-built bundles are openly available at `https://github.com/ShuhengYu/PhytoFlow` (archived on Zenodo upon publication).

---

## 1. Introduction

Transcriptome profiling (RNA-seq) and genome-wide gene family characterization represent the two most widely adopted computational analyses in contemporary plant molecular biology, stress physiology, and crop improvement. A typical functional genomics study follows a tightly coupled trajectory: investigators first quantify genome-wide transcriptional responses to a developmental or stress cue (e.g., drought, salinity, pathogen challenge, or leaf senescence) and subsequently dissect candidate transcription factor (TF) families—such as WRKY, NAC, MYB, or bHLH—to integrate phylogeny, conserved domains and motifs, exon–intron architecture, chromosomal duplication history, promoter cis-regulatory elements, and expression dynamics into publication-ready figures.

Despite the maturity of underlying algorithms (`fastp`, `Salmon`, `HISAT2`, `featureCounts`, `DESeq2`, `HMMER3`, `MAFFT`, `FastTree`), bridging raw sequencing data and genome assemblies to integrated biological interpretation remains a persistent practical barrier for wet-lab plant researchers. Current tools fall into three fragmented paradigms (Table 1):

1. **Command-line workflow managers** (e.g., `nf-core/rnaseq` [Ewels et al., 2020], Snakemake pipelines [Mölder et al., 2021]) deliver strong scalability and reproducibility, yet require Linux shell proficiency, container engines (Docker/Singularity) frequently prohibited on shared institutional servers without root privileges, and offer no integrated desktop visualization or downstream gene family analysis.
2. **Modular desktop toolkits** (exemplified by TBtools and TBtools-II [Chen et al., 2020; Chen et al., 2023]) dramatically lowered barriers for individual plant bioinformatics tasks through double-click desktop interfaces. However, executing a complete RNA-seq or gene family study in a modular toolbox still requires chaining separate sub-tools sequentially, reformatting intermediate tables between modules, and switching to external web portals (ExPASy ProtParam, MEME Suite, PlantCARE) that impose sequence limits, queue delays, or intermittent downtime.
3. **Web-based analysis portals** (e.g., Galaxy [Galaxy Community, 2024], iDEP [Ge et al., 2018]) simplify entry-level analyses but face multi-gigabyte FASTQ upload bottlenecks, restricted storage quotas, limited support for custom non-model plant genomes, and privacy concerns for pre-publication crop assemblies.

Moreover, plant genomes expose routine edge cases that break general-purpose pipelines configured for human or mouse references: (i) incompatible GFF3/GTF naming conventions across NCBI RefSeq (`gene-` prefixes and `locus_tag` mappings), Ensembl Plants (`gene:` prefixes), NGDC/GWH, BRAD, and species-specific databases such as BnaOmics; (ii) extensive alternative splicing requiring longest-isoform deduplication for family mining and gene-level `tx2gene` aggregation for transcript quantification; and (iii) frequent whole-genome duplication (WGD) and allopolyploidy producing 0.9–1.1 Gb crop genomes (e.g., *Brassica napus*, *B. juncea*, *B. carinata*) that overwhelm desktop memory while shared university servers enforce strict non-root policies and multi-user CPU contention.

To address these gaps directly, we developed **PhytoFlow**, a double-click cross-platform desktop workbench built specifically for plant biologists. Rather than forcing users to choose between desktop usability and server-grade end-to-end automation, PhytoFlow pairs a native desktop interface with secure, rootless remote SSH execution, automated plant GFF3 pre-flight validation, interactive vector figure customization, and a first-class closed loop linking RNA-seq differential expression directly to one-click gene family characterization.

### Table 1. Feature Comparison of PhytoFlow Against Widely Used Bioinformatics Platforms

| Capability | **PhytoFlow (v0.2.0)** | **TBtools-II** | **nf-core/rnaseq** | **Galaxy** | **iDEP / ShinyGO** | **Manual CLI + R** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Double-click desktop GUI (Win/macOS/Linux)** | **Yes (Native WebView)** | Yes (Java Swing) | No (CLI) | No (Web) | No (Web) | No (CLI) |
| **One-click end-to-end FASTQ → Report + Figures** | **Yes (single launch)** | Partial (modular tools) | Yes (CLI config) | Manual workflow | No (matrix only) | No (manual scripts) |
| **Zero-root / Zero-Docker remote Linux SSH offload** | **Yes (OpenSSH + Conda)** | No (local Java only) | Requires Docker/Singularity | Server admin | Cloud server | Manual SSH |
| **Shared-server CPU-load thread guardrail** | **Yes (automatic)** | No | Executor-dependent | Queue-based | N/A | Manual |
| **Plant GFF3 auto-cleaner (RefSeq/Ensembl/polyploid)** | **Yes (built-in)** | Separate utilities | Manual GTF prep | Separate tools | Model species | Custom scripts |
| **Dual RNA-seq engines (Salmon & HISAT2+featureCounts)** | **Yes (user-selectable)** | Limited | Yes | Separate tools | No | Manual |
| **Non-model plant custom GO/KEGG background** | **Yes (TSV/GAF upload)** | Yes | No (downstream) | Separate tools | Limited | Manual R |
| **Integrated 7-step Gene Family pipeline** | **Yes (single launch)** | Modular sub-tools | No | No | No | Manual CLI+web |
| **Offline 2000 bp plant cis-element scanner** | **Yes (20 motifs, offline)** | External PlantCARE | No | No | No | External web |
| **Native RNA-seq ↔ Gene Family expression linkage** | **Yes (dropdown link)** | Manual matrix join | No | No | No | Custom R |
| **Interactive post-run SVG/PNG Plot Studio** | **Yes (no re-alignment)** | Separate plotters | No | Limited | Yes | Manual R edits |
| **Machine-readable `reproducibility_bundle.json`** | **Yes (auto-generated)** | No | Nextflow trace | History export | Partial | Manual |
| **Open-source license** | **MIT** | Source-available / free | MIT | AFL-3.0 | GPL-3.0 | Custom |

---

## 2. Implementation and Architecture

### 2.1 Hybrid Local–Remote Desktop Architecture and Security Model
PhytoFlow is structured into three decoupled layers: (1) a zero-bundler ES JavaScript workbench frontend (`frontend/`); (2) a loopback-only FastAPI/Uvicorn REST service (`phytoflow/api/app.py`) wrapped in a native operating-system WebView via `pywebview` (Microsoft EdgeWebView2 on Windows, WKWebView on macOS, WebKitGTK on Linux, with a `--web` browser fallback); and (3) a declarative Plugin SDK (`plugins/*/plugin.manifest.json`) supporting dual execution backends.

Because a local desktop API invokes compute jobs and SSH sessions, PhytoFlow enforces defense-in-depth hardening verified through three independent security/code review passes:
* **Race-free loopback binding**: `phytoflow/main.py` binds and retains a dedicated `127.0.0.1` TCP socket before passing it directly to `uvicorn.Server.run(sockets=[sock])`, eliminating port-hijacking TOCTOU windows and guaranteeing startup readiness before opening the UI.
* **Per-launch session authentication & DNS-rebinding defense**: `TrustedHostMiddleware` restricts requests to `127.0.0.1`/`localhost`, while every desktop launch generates a 256-bit cryptographically random token (`secrets.token_urlsafe(32)`) injected into the workbench HTML and enforced via the `X-PhytoFlow-Token` header on `/api/*` endpoints (paired with a `SameSite=Strict; HttpOnly` cookie for embedded plot/report views).
* **Strict workspace path containment**: All artifact downloads and table previews resolve canonical paths and reject symbolic-link or directory-traversal escapes outside the job workspace.
* **Rootless, container-free remote offload**: In Remote SSH Mode, PhytoFlow relies solely on native OpenSSH (`ssh`/`scp`, honoring `~/.ssh/config`) and isolated user-space Conda environments. Scripts and small configs are LF-normalized and uploaded in a single `tar -xzf -` SSH stream (avoiding `sshd MaxStartups` throttling on busy campus servers), launched detached via `setsid nohup ... < /dev/null` so closing the laptop never interrupts server runs, and monitored via resilient state polling with automatic reconnect (`/api/jobs/{id}/reattach`). A built-in load guardrail inspects remote CPU count and 1-minute load average (`os.getloadavg()`), automatically throttling thread allocation (e.g., $\le 4$ threads when load exceeds 90% of cores) to protect multi-user laboratory servers.

### 2.2 Plant Genomics Pre-Flight Validator and GFF3 Auto-Cleaner
Prior to committing compute resources, `phytoflow/core/preflight.py` executes automated plant-specific diagnostics:
1. **FASTQ integrity and Illumina multi-lane detection**: Automatically pairs paired-end (`_1/_2`, `_R1/_R2`, `_R1_001/_R2_001`) and single-end `.fastq`/`.fq.gz` files, validates record headers and read/quality length parity, strips single-lane `_S\d+_L\d{3}` suffixes cleanly, and emits an explicit pseudoreplication warning whenever multiple sequencing lanes (`L001`, `L002`, …) are detected for the same biological sample.
2. **Per-contig FASTA–GFF reconciliation**: Rather than passing on a single shared contig, PhytoFlow resolves every annotated contig in the GFF3/GTF against the reference FASTA (exact, case-insensitive, and `Chr`/`chr`-prefix-normalized). Any absent annotated contigs trigger a `CHROM_PARTIAL_MISMATCH` warning (or blocking error when $>50\%$ of annotated contigs are missing).
3. **Cross-database gene-ID normalization and isoform deduplication**: Strips NCBI RefSeq (`gene-`) and Ensembl Plants (`gene:`) prefixes, reconciles numeric/placeholder IDs via `locus_tag`, parses `mRNA`/`transcript`/`lnc_RNA`/`ncRNA` parents, respects 5′-most CDS `phase` (`0`/`1`/`2`) and strand orientation (`+`/`-`), and emits `cleaned.gff3`, `tx2gene.tsv`, `longest_isoforms.tsv`, and spliced `transcripts.fa`.

### 2.3 One-Click Plant RNA-seq Module (`plant-rnaseq`)
The RNA-seq module supports raw FASTQ directories, pre-computed count matrices, and an offline synthetic Brassicaceae demonstration dataset. On remote Linux servers, a self-contained stdlib-only orchestrator (`plugins/plant-rnaseq/scripts/run_rnaseq_remote.py`) runs:
1. **Quality control**: `fastp` adapter trimming and Q20 filtering with per-sample QC metrics.
2. **Dual quantification engines on an identical gene universe**: Before quantification, the remote cleaner parses the raw GFF3/GTF once and emits synchronized `tx2gene.tsv`, `transcripts.fa`, and a standardized `cleaned.gtf` in which every `exon` record explicitly carries the identical normalized `gene_id` and `transcript_id` attributes. Users can select either quasi-mapping (`Salmon` with `--validateMappings --gcBias --seqBias` aggregated to `gene_id` via `tx2gene.tsv`) or splice-aware alignment (`HISAT2` → `samtools sort` → `featureCounts -a cleaned.gtf -t exon -g gene_id`, adding `-p --countReadPairs` for paired-end libraries). Sharing the exact same normalized `gene_id` mapping guarantees 1-to-1 gene-universe comparability across both backends.
3. **Differential expression & non-model plant enrichment**: `Rscript` (`plugins/plant-rnaseq/scripts/run_deseq2_enrich.R`) executes `DESeq2` (with automatic fallback to `edgeR` when biological replicates are limited), outputting normalized `tpm_matrix.tsv`, `counts_matrix.tsv`, and `deg_results.tsv`, followed by vectorized hypergeometric GO/KEGG enrichment accepting custom TSV/GAF/eggNOG-mapper annotation tables (automatically filtering overly generic ontology roots and extreme background sizes, $5 \le \text{bg} \le 1500$, with Benjamini–Hochberg FDR correction).
4. **Interactive Plot Studio & Bilingual Reporting**: Compact results are pulled locally to render vector **SVG + PNG** figures (PCA, Volcano, top-DEG clustered Z-score Heatmap, GO/KEGG Enrichment Bubble Plot) and a self-contained bilingual (ZH/EN) HTML report. Users can dynamically tune $|\log_2\text{FC}|$, `padj`, colorblind-safe journal palettes, top-$N$ heatmap count, and highlighted gene IDs with instant re-rendering (`POST /api/jobs/{id}/replot`) without re-running upstream alignment.

### 2.4 One-Click Plant Gene Family Module (`plant-gene-family`) and Native RNA-seq Linkage
Given a genome FASTA, GFF3/GTF, and Pfam `.hmm` profile (plus optional seed protein FASTA and an optional completed PhytoFlow RNA-seq job selected from a dropdown), PhytoFlow executes an integrated 7-step workflow:
1. **Proteome, CDS & promoter extraction**: Extracts longest-isoform proteins ($\ge 20\text{ aa}$), corresponding CDS sequences, exon/CDS coordinates, and strand-aware upstream 2000 bp promoter sequences.
2. **Family identification**: Executes `hmmsearch --domtblout -E <evalue>` (intersected with `blastp` when seed proteins are supplied for high specificity) and assigns sequential chromosomal family names (`<Prefix>1..N`).
3. **Physicochemical Table 1**: Computes ExPASy ProtParam-compatible length (aa), molecular weight (kDa), Bjellqvist isoelectric point (40-step bisection), Kyte–Doolittle GRAVY, and Ikai Aliphatic Index.
4. **Phylogeny & zero-dependency motif discovery**: Runs `MAFFT --auto` followed by `FastTree -lg -gamma` (or `IQ-TREE` with `-m MFP -B 1000`), alongside an iterative log-odds position-weight-matrix (PWM) conserved motif finder (8 ungapped 12-aa motifs seeded from cross-family 6-mers) requiring zero external MEME installation.
5. **Conservative duplication classification & saturation-aware Nei–Gojobori $K_a/K_s$**: Identifies nearest-neighbor paralogous pairs ($\ge 35\%$ aligned identity over $\ge 30$ residues) from the MAFFT alignment. To avoid asserting collinear whole-genome duplication without synteny verification, pairs are classified transparently by physical distance: **Tandem** (same chromosome, $\le 200\text{ kb}$), **Proximal** (same chromosome, $200\text{ kb}\text{–}1\text{ Mb}$), or **Dispersed / WGD-candidate** (interchromosomal or $>1\text{ Mb}$, synteny unverified). Protein alignments are back-translated to codons for exact Nei–Gojobori (1986) $K_a$, $K_s$, and $K_a/K_s$ with Jukes–Cantor correction. Whenever aligned sites are insufficient ($S < 5$ or $N < 10$), substitution proportions saturate ($p_S \ge 0.74$ or $p_N \ge 0.74$), or $K_s \le 10^{-4}$, PhytoFlow records `NaN` (`Undetermined`) rather than clamping $K_s$ or reporting spurious $K_a/K_s = 0$.
6. **Built-in offline 2000 bp plant cis-element scanner**: Scans both strands of all family promoters offline against a curated 20-element plant regulatory motif library spanning four functional groups—Hormone (ABRE, CGTCA/TGACG MeJA, TCA, TGA, AuxRR-core, P-box, GARE, ERE), Abiotic Stress (MBS, DRE/CRT, LTR, ARE), Defense/Senescence (W-box, TC-rich, WUN-motif), and Light/Development (G-box, Box-4, TCT-motif, CAT-box).
7. **Integrated publication figures & RNA-seq linkage**: Renders five synchronized SVG+PNG figures: (i) **4-in-1 Integrated Figure** (rectangular phylogram, Pfam domains, conserved motifs, and 5′→3′ exon–intron structure); (ii) **Chromosomal Physical Map** highlighting tandem clusters; (iii) **Promoter Cis-Element Heatmap**; (iv) **$K_a$ vs. $K_s$ & Selection Pressure Plot** (transparently annotating excluded saturated pairs); and (v) **Phylogeny-Aligned Linked RNA-seq Expression Heatmap** combining sample row Z-scores with side-by-side $\log_2\text{FC}$ bars and FDR significance stars (`*`, `**`, `***`).

---

## 3. Results

### 3.1 Public Plant RNA-seq Validation and Cross-Engine Concordance (`PRJNA1222333`)
To evaluate end-to-end cross-engine agreement and biological consistency on real public data, we processed a six-library *Arabidopsis thaliana* Col-0 natural leaf senescence contrast (`PRJNA1222333`: 3 biological replicates of senescing leaves `WT_45d` vs. 3 replicates of mature green leaves `WT_25d`; 23.05M paired-end read pairs, 2.22 GB compressed) against NCBI RefSeq TAIR10.1 (`GCF_000001735.4`) and the official TAIR Gene Ontology annotation (141,333 gene–GO associations) via PhytoFlow Remote SSH Mode on a shared 128-core Linux server (`gls`, capped at 4 threads).

Both quantification backends completed end-to-end from a single launch: `HISAT2 + featureCounts + DESeq2` finished in **13.5 min (810.1 s)** and `Salmon + DESeq2` finished in **17.4 min (1,045.1 s)** (including de novo index construction). Across all **38,295 shared normalized gene IDs**, cross-engine agreement was high (Fig. 5A; Supplementary Table S2):
* **Expression quantification**: Per-sample $\log_2(\text{TPM}+1)$ Pearson correlation ranged from $r = 0.9486$ to $0.9511$ (mean $r = 0.9498$; mean Spearman $\rho = 0.9479$).
* **Differential expression**: Gene-wise $\log_2\text{FC}$ correlated at Pearson $r = 0.9263$. `Salmon + DESeq2` identified 6,730 DEGs (3,043 Up / 3,687 Down; $|\log_2\text{FC}| \ge 1, p_{\text{adj}} < 0.05$) and `HISAT2 + featureCounts + DESeq2` identified 6,661 DEGs (3,040 Up / 3,621 Down), sharing **6,223 DEGs** (**93.42%** overlap of the smaller set; Jaccard index **0.8682**).
* **Functional enrichment & marker recovery**: Across combined DEGs (not direction-stratified), both engines recovered the exact same ten leading GO terms—with ranks 6 and 7 exchanged (`translation` vs. `thylakoid`)—centered on chloroplast/plastid and ribosomal components (`chloroplast stroma`, `chloroplast envelope`, `structural constituent of ribosome`, `chloroplast thylakoid membrane`, `ribosome`; $p_{\text{adj}} < 10^{-79}$, 576–577 total enriched terms at FDR $< 0.05$; Fig. 2B). Among eight pre-selected literature senescence/photosynthesis markers, **six met the DEG cutoff in the expected direction in both engines** (Fig. 2A, Fig. 5A): **`SAG12`** (`AT5G45890`, $\log_2\text{FC} = +14.41$, $p_{\text{adj}} = 1.71 \times 10^{-22}$), **`WRKY75`** (`AT5G13080`, $+7.91$), **`ORE1/ANAC092`** (`AT5G39610`, $+5.68$), and **`NAP/ANAC029`** (`AT1G69490`, $+2.91$) upregulated, alongside **`RBCS1A`** (`AT1G67090`, $-4.96$) and **`CAB1/LHCB1.3`** (`AT1G29930`, $-5.49$) downregulated; two early-senescence regulators (`WRKY53` and `WRKY6`) did not reach the significance cutoff in either engine at this 45-day late-senescence time point (Supplementary Table S2).

### 3.2 Native Transcriptomics–Gene Family Closed Loop on *AtWRKY* and *AtNAC*
To validate PhytoFlow's RNA-seq ↔ Gene Family integration across two major plant transcription factor families, we executed analyses of *Arabidopsis* **WRKY** (`PF03106.23`) and **NAC** (`PF02365`) linked directly to the completed `PRJNA1222333` RNA-seq job (`pf_20261211_103314_201a91`):

1. ***Arabidopsis* WRKY Family (`PF03106.23`, Job `pf_20261211_113550_ac675c`, 80.0 s on 4 threads)**:
   * Identified **72 WRKY members** (`AtWRKY1`–`AtWRKY72`) distributed across all 5 nuclear chromosomes, matching the canonical TAIR10 catalog (72–74 coding loci).
   * PhytoFlow's offline PWM motif finder recovered the hallmark DNA-binding heptapeptide (**Motif 1: `YRWRKYGQ`**) plus conserved $\text{C}_2\text{H}_2$/$\text{C}_2\text{HC}$ zinc-finger blocks (`CPARKHVE`, `SIVITTYE`, `PYPRSYYR`) aligned tightly to the FastTree phylogram and exon–intron gene structures (Fig. 3A).
   * Distance-based paralog classification categorized **3 Tandem**, **1 Proximal**, and **46 Dispersed / WGD-candidate** pairs (reflecting genomic distance without collinear synteny assignment). Excluding 24 pairs marked `Undetermined` due to Jukes–Cantor saturation or $K_s \approx 0$, the **26 estimable pairs** yielded point estimates below 1.0 (**median $K_a/K_s = 0.257$**; Fig. 3C), consistent with purifying constraint.
   * Offline 2000 bp promoter scanning detected pervasive **W-box**, **ABRE**, and **MeJA (`CGTCA`/`TGACG`)** motifs, while native RNA-seq linkage spotlighted **29 Upregulated and 2 Downregulated WRKY senescence DEGs** (Fig. 3B, Fig. 5C), led by **`WRKY75` (`AT5G13080`, $+7.91\;\log_2\text{FC}$, $p_{\text{adj}} = 9.79 \times 10^{-15}$)**.

2. ***Arabidopsis* NAC Family (`PF02365`, Job `pf_20261211_113111_91806b`, 55.1 s on 4 threads)**:
   * Identified **114 NAC members** (`AtNAC1`–`AtNAC114`) across all 5 nuclear chromosomes, consistent with published *A. thaliana* NAC inventories (105–117 genes).
   * Without invoking MEME, PhytoFlow's zero-dependency motif engine recovered **all five canonical N-terminal NAC subdomains (A through E)** in conserved order across the 114 proteins (Fig. 4A): **`M1: LPPGFRFH`** (subdomain A), **`M5: GEKEWYFF`** (subdomain B), **`M3: NWIMHEYR`** (subdomain C), **`M2: TGSGYWKA`** (subdomain D), and **`M4: GMKKTLVF`** (subdomain E).
   * Distance-based paralog analysis categorized **13 Tandem**, **3 Proximal**, and **61 Dispersed / WGD-candidate** pairs; among **47 estimable pairs** (with 30 remaining pairs flagged `Undetermined`), **median $K_a/K_s$ was `0.260`** (all estimable point estimates $< 1.0$; Fig. 4C).
   * Native `PRJNA1222333` linkage uncovered **37 Upregulated and 5 Downregulated NAC DEGs** (Fig. 4B, Fig. 5C), highlighting known leaf-senescence NAC regulators **`ORE1/ANAC092`** (`AT5G39610`, $+5.68\;\log_2\text{FC}$), **`ORS1/ANAC059`** (`AT3G29035`), **`NAP/ANAC029`** (`AT1G69490`, $+2.91\;\log_2\text{FC}$), and **`ANAC046`** (`AT3G04060`).

### 3.3 Five-Database Diploid-to-Allotetraploid Plant Genome Stress Test
To test parser resilience and polyploid throughput across real-world plant genome repositories with divergent GFF3 formatting, we benchmarked PhytoFlow's proteome extraction and `PF03106.23` WRKY scanning across **five heterogeneous public databases** spanning diploid *A. thaliana* (`2n`) and four ~0.9–1.1 Gb allotetraploid *Brassica* crop assemblies (`4n`, 237–1,544 contigs; Table 2, Fig. 5B).

### Table 2. Five-Database Real Plant Genome Stress Test (4 Threads on Shared Linux Server `gls`)

| # | Public Repository | Species & Assembly (Ploidy) | Genome Size | Contigs | Longest Proteins | WRKY Hits (`PF03106`) | WRKY / 1,000 Proteins | End-to-End Runtime | Result |
| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | **NCBI RefSeq** | *Arabidopsis thaliana* TAIR10.1 (`2n`) | 119.7 Mb | 7 | 27,537 | **72** | 2.61 | **9.6 s** | PASS |
| 2 | **Ensembl Plants** | *Brassica juncea* ASM1870372v1 (`4n`, AABB) | 933.5 Mb | 1,544 | 75,016 | **175** | 2.33 | **21.7 s** | PASS |
| 3 | **NGDC / GWH** | *Brassica carinata* 10167 (`4n`, BBCC) | 1,067.9 Mb | 262 | 102,123 | **288** | 2.82 | **20.2 s** | PASS |
| 4 | **BRAD** | *Brassica juncea* Braju_tum_V2.0 (`4n`, AABB) | 904.9 Mb | 747 | 100,829 | **297** | 2.95 | **17.1 s** | PASS |
| 5 | **BnaOmics** | *Brassica napus* Darmor-bzh v10 (`4n`, AACC) | 923.8 Mb | 237 | 108,190 | **291** | 2.69 | **19.7 s** | PASS |

All five assemblies passed cleanly (**5/5 = 100%**) with zero manual GFF3 preprocessing. Every ~1 Gb allotetraploid crop genome completed compressed FASTA/GFF3 parsing, longest-isoform CDS translation, and `hmmsearch` in **17.1–21.7 seconds** (mean **19.7 s** across the four *Brassica* assemblies). Across the four allotetraploid *Brassica* assemblies, raw `PF03106` WRKY screen counts ranged from **175 to 297**, compared with **72** in diploid *A. thaliana*. Comparing the two independent *B. juncea* releases directly illustrates sensitivity to upstream annotation differences: Ensembl Plants ASM1870372v1 yielded **2.33 WRKY hits per 1,000 extracted proteins** (175 / 75,016) whereas BRAD Braju_tum_V2.0 yielded **2.95 WRKY hits per 1,000 extracted proteins** (297 / 100,829), reflecting differences in both predicted coding-locus counts and gene-model curation across releases.

### 3.4 Operational Usability, Measured Runtime Profile, Packaging, and Quality Assurance
After initial input selection and parameter configuration, users launch each complete multi-stage RNA-seq or linked gene family pipeline with a single execution action—eliminating manual intermediate file reformatting and external web-portal handoffs across all verified workflows (measured end-to-end wall-clock runtimes summarized in Fig. 5D: 13.5–17.4 min for 23.05M-read-pair plant RNA-seq, 55.1–80.0 s for full linked WRKY/NAC characterization, and 17.1–21.7 s per ~1 Gb *Brassica* proteome+HMM screen on 4 threads). The packaged standalone Windows desktop bundle (`dist/PhytoFlow/PhytoFlow.exe`, **180.8 MB**) requires no Python, R, or Node installation by end users, launches its native EdgeWebView2 window in **3.78 s**, enforces per-launch session-token authentication (blocking unauthenticated API requests with HTTP 401), and passes **20/20 automated `pytest` tests** covering GFF3 cleaning, Illumina multi-lane warnings, Nei–Gojobori saturation edge cases, SSH safety guardrails, API security, and full local end-to-end execution.

---

## 4. Discussion

PhytoFlow bridges a practical divide in plant functional genomics by combining **TBtools-like double-click accessibility** with **server-backed, reproducible end-to-end automation**. Crucially, its rootless SSH offload model matches the real IT infrastructure of most agricultural and plant biology laboratories, where students work on Windows or macOS laptops connected to a shared Linux server that forbids Docker or `sudo`.

We emphasize three intentional design boundaries and areas for future expansion via PhytoFlow's declarative Plugin SDK v1:
1. **Collinear synteny verification**: PhytoFlow's built-in gene family module classifies paralogs transparently by genomic distance (`Tandem`, `Proximal`, `Dispersed / WGD-candidate`) rather than claiming whole-genome duplication blocks without synteny proof. Integrating an optional collinear synteny plugin (wrapping `MCScanX` or `WGDI`) will enable confirmed WGD/segmental block calling and cross-species macrosynteny plots in future releases.
2. **Offline vs. comprehensive cis-element databases**: Our embedded 20-motif plant cis-regulatory library eliminates PlantCARE's web upload timeouts and guarantees offline reproducibility for the most frequently interpreted hormone, stress, defense, and light motifs. Because the motif library is modular, users and plugin authors can extend it with JASPAR Plantae PWM profiles or custom TF-binding motifs.
3. **Cross-platform packaging verification**: Continuous integration workflows (`.github/workflows/ci-build.yml`) automate test matrices and standalone packaging across Windows, macOS, and Linux, while real-machine GUI and server-offload execution in this study were directly verified on Windows 10 and CentOS/Ubuntu Linux (`gls`). Practical guidance for unsigned macOS Gatekeeper / Windows SmartScreen first-launch approvals is provided in Supplementary Information prior to institutional code-signing.

Looking ahead, PhytoFlow's declarative `plugin.manifest.json` specification provides a clean foundation for community-contributed plant omics plugins—including weighted gene co-expression network analysis (WGCNA), multi-omics metabolome–transcriptome integration, bulked segregant analysis (BSA-seq), and pan-genome presence/absence visualization—all inheriting the same pre-flight guardrails, remote SSH engine, Plot Studio, and provenance tracking.

---

## 5. Data and Software Availability

* **Public Sequencing Data**: *Arabidopsis thaliana* Col-0 leaf senescence RNA-seq (`PRJNA1222333`; SRA accessions `SRR32309727`–`SRR32309732`), downloaded from NCBI SRA / ENA.
* **Public Genomes & Functional Annotations**: *A. thaliana* TAIR10.1 (`GCF_000001735.4`, NCBI RefSeq), official TAIR GO GAF (`gene_association.tair.gz`), Pfam profiles `PF03106.23` (WRKY) and `PF02365` (NAM/NAC), and polyploid *Brassica* assemblies from Ensembl Plants (`ASM1870372v1`), NGDC/GWH (`GWHDTZS00000000`), BRAD (`Braju_tum_V2.0`), and BnaOmics (`Darmor-bzh v10`).
* **Software & Reproducibility Scripts**: PhytoFlow is openly released under the **MIT License** at `https://github.com/ShuhengYu/PhytoFlow` (to be archived on Zenodo upon acceptance). Exact reproduction scripts (`scripts/fetch_case_study_prjna1222333.py`, `scripts/run_case_study_benchmark.py`, `scripts/run_wrky_case_study.py`, `scripts/run_m3_multispecies_stress.py`, `scripts/build_m4_benchmark_figure.py`, `scripts/verify_exe_bundle.py`) and machine-readable benchmark summaries are bundled in the repository.

## Author Contributions, Funding, and Competing Interests

* **Author Contributions**: **X.S.** conceived and supervised the project, guided plant multi-omics biological requirements, and revised the manuscript. **S.Y.** designed and implemented the PhytoFlow desktop workbench, remote SSH pipelines, gene family analysis modules, multi-species benchmarks, and drafted the manuscript. Both authors read and approved the final manuscript.
* **Funding**: `[Insert National Natural Science Foundation of China / Hebei Provincial grant numbers here]`.
* **Competing Interests**: The authors declare no competing financial or non-financial interests.

---

## 6. References

1. Chen C, Chen H, Zhang Y, et al. (2020) TBtools: an integrative toolkit developed for interactive analyses of big biological data. *Molecular Plant*, 13(8), 1194–1202.
2. Chen C, Wu Y, Li J, et al. (2023) TBtools-II: a "one for all, all for one" bioinformatics platform for biological big-data mining. *Molecular Plant*, 16(11), 1733–1742.
3. Chen S, Zhou Y, Chen Y, Gu J (2018) fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics*, 34(17), i884–i890.
4. Eddy SR (2011) Accelerated Profile HMM Searches. *PLoS Computational Biology*, 7(10), e1002195.
5. Ewels PA, Peltzer A, Fillinger S, et al. (2020) The nf-core framework for community-curated bioinformatics pipelines. *Nature Biotechnology*, 38(3), 276–278.
6. Galaxy Community (2024) The Galaxy platform for accessible, reproducible, and collaborative data analyses: 2024 update. *Nucleic Acids Research*, 52(W1), W83–W94.
7. Ge SX, Son EW, Yao R (2018) iDEP: an integrated web application for differential expression and pathway analysis of RNA-Seq data. *BMC Bioinformatics*, 19, 534.
8. Katoh K, Standley DM (2013) MAFFT Multiple Sequence Alignment Software Version 7: improvements in performance and usability. *Molecular Biology and Evolution*, 30(4), 772–780.
9. Kim D, Paggi JM, Park C, Bennett C, Salzberg SL (2019) Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. *Nature Biotechnology*, 37(8), 907–915.
10. Lescot M, Déhais P, Thijs G, et al. (2002) PlantCARE, a database of plant cis-acting regulatory elements and a portal to tools for in silico analysis of promoter sequences. *Nucleic Acids Research*, 30(1), 325–327.
11. Liao Y, Smyth GK, Shi W (2014) featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. *Bioinformatics*, 30(7), 923–930.
12. Love MI, Huber W, Anders S (2014) Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15(12), 550.
13. Mölder F, Jablonski KP, Letcher B, et al. (2021) Sustainable data analysis with Snakemake. *F1000Research*, 10, 33.
14. Nei M, Gojobori T (1986) Simple methods for estimating the numbers of synonymous and nonsynonymous nucleotide substitutions. *Molecular Biology and Evolution*, 3(5), 418–426.
15. Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C (2017) Salmon provides fast and bias-aware quantification of transcript expression. *Nature Methods*, 14(4), 417–419.
16. Price MN, Dehal PS, Arkin AP (2010) FastTree 2 – approximately maximum-likelihood trees for large alignments. *PLoS ONE*, 5(3), e9490.
17. Robinson MD, McCarthy DJ, Smyth GK (2010) edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics*, 26(1), 139–140.

---

## Figure Legends

* **Figure 1 (Architecture & Workflow Overview)**: Conceptual diagram of PhytoFlow's hybrid Local–Remote desktop architecture, Plant Pre-flight Validator, dual-engine RNA-seq pipeline, and 7-step Gene Family module with native RNA-seq linkage (see `PIPELINE.md` and stage pipeline specs).
* **Figure 2 (M1 Real Plant RNA-seq Results on `PRJNA1222333`)**: (`manuscript/figures/Fig2A_PRJNA1222333_Volcano.svg` – `Fig2D_PRJNA1222333_DEG_Heatmap.svg`) Volcano plot highlighting senescence activators (`SAG12`, `WRKY75`, `ORE1`) and photosynthetic repressors (`RBCS1A`, `CAB1`), non-model GO enrichment bubble plot, PCA, and top-DEG clustered heatmap generated by one-click PhytoFlow execution.
* **Figure 3 (M2 Linked *Arabidopsis* WRKY Family Analysis)**: (`manuscript/figures/Fig3A_AtWRKY_4in1_Structure.svg` – `Fig3C_AtWRKY_KaKs.svg`) 4-in-1 aligned phylogram/domain/offline-motif/gene-structure plot for 72 *AtWRKY* members, phylogeny-aligned `PRJNA1222333` senescence expression heatmap (29 Up / 2 Down), and saturation-filtered Nei–Gojobori $K_a/K_s$ distribution (median 0.257).
* **Figure 4 (M3 Linked *Arabidopsis* NAC Family Analysis)**: (`manuscript/figures/Fig4A_AtNAC_4in1_Structure.svg` – `Fig4C_AtNAC_KaKs.svg`) 4-in-1 integrated plot for 114 *AtNAC* members demonstrating offline recovery of canonical NAC subdomains A–E, linked senescence heatmap (37 Up / 5 Down highlighting `ORE1`, `ORS1`, `NAP`), and $K_a/K_s$ plot (median 0.260).
* **Figure 5 (M4 Quantitative Benchmark Summary)**: (`manuscript/figures/Fig_Benchmark_Summary.svg`) **(A)** Cross-engine $\log_2\text{FC}$ concordance across 38,295 shared gene IDs (`Salmon` vs. `HISAT2+featureCounts`, $r = 0.9263$, 93.42% DEG overlap); **(B)** 5-database plant genome stress test comparing identified WRKY hits and end-to-end runtimes across diploid *A. thaliana* and ~1 Gb allotetraploid *Brassica* crops; **(C)** Native transcriptome-linked DEG discovery across *AtWRKY* and *AtNAC*; **(D)** Directly measured end-to-end wall-clock runtime profile (seconds, log scale; 4 threads on `gls`) across all verified public workflows.
