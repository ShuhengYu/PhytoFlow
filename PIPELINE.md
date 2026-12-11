# PhytoFlow Technical Pipeline Specification (`PIPELINE.md`)

This document defines the exact end-to-end scientific workflows, data contracts, statistical methods, shared-server guardrails, and reproducibility standards implemented across PhytoFlow.

---

## 1. Unified Execution & Data Flow

```text
User Inputs (Raw FASTQ / Matrix + Genome FASTA + GFF3 + Sample Sheet + Optional GO/KEGG Table)
        │
        ▼
[Stage 0: Plant Pre-flight Validator & GFF3 Auto-Cleaner]
  ├─ FASTQ gzip & header validation + automatic PE (_1/_2, _R1/_R2) / SE pairing
  ├─ Genome FASTA stats (chrom count, Mb, GC%) & RAM warning (>500 Mb local)
  ├─ GFF3/GTF inspection: chrom-prefix harmonization (Chr1 <-> chr1), orphan exon removal
  └─ Longest-isoform extraction -> cleaned.gtf + tx2gene.tsv + transcripts.fa
        │
        ├── Local Mode (Zero R / Zero WSL / Zero Docker)
        │     ├─ Matrix input OR Native Kallisto OR built-in k-mer demo quantifier (<=50k reads)
        │     ├─ Median-of-ratios normalization + Empirical-Bayes moderated t-test + BH FDR
        │     └─ Exact hypergeometric GO/KEGG over-representation (scipy.stats.hypergeom + BH)
        │
        └── Remote SSH Mode (No root / No Docker — OpenSSH + User-Space Conda)
              ├─ Server health probe (CPU, load1m, RAM, disk, isolated Conda tools)
              ├─ Shared-server load guardrail: threads = min(req, max_threads, 4 if load>=ratio*cores)
              ├─ LF-normalized script & JSON staging + detached `setsid nohup` execution
              ├─ Step 1: fastp QC & adapter trimming (per-sample resumable .done checkpoints)
              ├─ Step 2a (Salmon): salmon index + salmon quant --validateMappings -> tx2gene sum
              ├─ Step 2b (HISAT2): hisat2-build + hisat2 | samtools sort (zero SAM on disk) + featureCounts
              ├─ Step 3: Rscript run_deseq2_enrich.R (DESeq2 or edgeR + exact phyper GO/KEGG + BH FDR)
              └─ Pull compact results/ back to local desktop workspace
        │
        ▼
[Stage 6: Publication Vector Figures + Bilingual HTML Report + Reproducibility Bundle]
  ├─ PCA (log2 TPM+1 SVD), Volcano Plot, Clustered Z-score DEG Heatmap, GO/KEGG Bubble Plot (SVG + PNG)
  ├─ Self-contained offline Bilingual (ZH/EN) HTML report (`report.html`)
  ├─ Interactive Plot Studio (`POST /api/jobs/{id}/replot`) without re-running upstream alignment
  └─ `reproducibility_bundle.json` (OS, tool versions, input SHA-256, parameters, commands, citations)
```

---

## 2. Core Data Contracts

### 2.1 Sample Grouping Sheet (`sample_sheet.csv` or `.tsv`)
Required columns: `sample`, `condition`. Optional columns: `fastq_1`, `fastq_2`.
```csv
sample,condition,fastq_1,fastq_2
CK_1,Control,/path/CK_1_1.fastq.gz,/path/CK_1_2.fastq.gz
MeJA_1,Treatment,/path/MeJA_1_1.fastq.gz,/path/MeJA_1_2.fastq.gz
```

### 2.2 Non-Model Plant Functional Annotation Table (`plant_go_kegg.tsv`)
Allows GO/KEGG enrichment for **any** plant species (no Bioconductor `org.Db` required):
```tsv
gene_id	term_id	term_name	ontology
BraA0001_GSL_01	GO:0019761	glucosinolate biosynthetic process	GO_BP
BraA0001_GSL_01	ko00966	Glucosinolate biosynthesis	KEGG
```

### 2.3 Plugin SDK v1 Manifest (`plugins/<plugin-id>/plugin.manifest.json`)
Every pipeline module declares:
* Metadata: `schema_version`, `id`, `name`, `name_zh`, `version`, `category`, `status`
* Supported runtimes: `supported_modes` (`local`, `remote_ssh`)
* Declarative UI inputs & parameters (`inputs[]`, `parameters[]`)
* Step progress blueprint (`steps[]`) and expected deliverable artifacts (`outputs[]`)

### 2.4 Standardized Output Directory (`results/`)
Every RNA-seq run (local or remote) emits an identical directory structure:
* `counts_matrix.tsv` — Gene-level raw integer read counts
* `tpm_matrix.tsv` — Gene-level TPM normalized expression matrix
* `deg_results.tsv` — `gene_id`, `baseMean`, `control_mean`, `treatment_mean`, `log2FoldChange`, `stat`, `pvalue`, `padj`
* `enrichment_results.tsv` — `ontology`, `term_id`, `term_name`, `count`, `bg_count`, `rich_factor`, `pvalue`, `padj`, `genes`
* `plots/` — `pca_plot`, `volcano_plot`, `deg_heatmap`, `enrichment_bubble` (each in `.svg` and `.png`)
* `report.html` — Self-contained interactive bilingual report
* `reproducibility_bundle.json` — Complete provenance snapshot

---

## 3. Shared-Server & Engineering Guardrails
1. **Strict Command Quoting**: All remote SSH paths/arguments pass through `shlex.quote`; embedded Python literals use `json.dumps`.
2. **Windows -> Linux CRLF Hygiene**: Uploaded scripts and JSON files are forcibly LF-normalized (`\n`).
3. **Zero Uncompressed SAM Files**: HISAT2 streams directly into `samtools sort` via pipe to prevent disk exhaustion on multi-sample plant datasets.
4. **Resumable Checkpointing**: Completed QC samples, genome indices, BAMs, and Salmon outputs are detected and skipped automatically when `resume=true`.
5. **Load-Aware Thread Capping**: Remote runs respect `min(requested_threads, profile.max_threads)` and automatically throttle to `<= 4` threads if remote 1-minute load average exceeds `load_guard_ratio * cpu_count`.

---

## 4. M2 Plant Gene Family Pipeline & Transcriptomics Linkage (`plant-gene-family`)

See full specification in [docs/stages/M2_PIPELINE.md](docs/stages/M2_PIPELINE.md) and real *Arabidopsis thaliana* WRKY (`PF03106`) validation in [docs/stages/M2_CASE_STUDY_WRKY.md](docs/stages/M2_CASE_STUDY_WRKY.md):
* **Automatic Genome-to-Proteome Preparation**: Extracts longest-isoform CDS, protein translation, exon/CDS coordinates, and strand-aware 2000 bp upstream promoters directly from Genome FASTA + GFF3.
* **Identification & Evolution**: `hmmsearch` (+ optional `blastp` cross-validation) -> ExPASy ProtParam Table 1 -> `MAFFT` + `FastTree` / `IQ-TREE 3` -> offline conserved motif discovery -> Tandem/WGD classification + exact Nei-Gojobori (1986) $K_a/K_s$.
* **Offline 2000 bp Cis-Element Scanner**: Dual-strand scan across 20 curated Hormone/Stress/Defense/Light plant cis-elements in < 1 second with zero external web-server dependency.
* **Native RNA-seq Linkage**: Directly binds any completed PhytoFlow RNA-seq job (`tpm_matrix.tsv` + `deg_results.tsv`) to render the phylogenetic-ordered family expression heatmap with DEG $\log_2\text{FC}$ bars and significance stars.

