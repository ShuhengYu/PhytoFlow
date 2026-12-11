# Stage M1 — PIPELINE Specification (Plant RNA-seq End-to-End)

## 1. M1 Execution Pipeline Details

### Step 1 — Plant Pre-flight & GFF3 Cleaning (`preflight`)
* **Inputs**: FASTQ directory (or sample sheet with explicit `fastq_1`/`fastq_2`), Genome FASTA (`.fa`/`.fasta`/`.gz`), Annotation (`.gff3`/`.gtf`/`.gz`).
* **Actions**:
  1. Validates `.fastq.gz` header format (`@`, `+`, `len(seq) == len(qual)`) and PE/SE mate pairing.
  2. Harmonizes chromosome names between FASTA and GFF3 (handles `Chr1` vs `chr1` vs `1`).
  3. Removes malformed lines and exons lacking `Parent`/`transcript_id`.
  4. Emits `cleaned.gtf` (for `featureCounts`), `tx2gene.tsv` (for `Salmon`/`Kallisto`), `longest_isoforms.tsv`, and `transcripts.fa` (reverse-complemented for `-` strand genes).

### Step 2 — Quality Control (`qc`)
* **Remote Linux (`phytoflow_rna`)**: `fastp -i R1 -I R2 -o clean_R1 -O clean_R2 -w <threads> -j fastp.json -h fastp.html`
* **Checkpoint**: Per-sample `.done` flag skips completed samples on resume.
* **Output**: `results/qc_summary.json` (clean reads, Q30%, GC%).

### Step 3 — Alignment & Quantification (`quant`)
* **Engine A — `salmon` (Default, low RAM & fast)**:
  * `salmon index -t transcripts.fa -i salmon_idx -k 23 -p <threads>`
  * `salmon quant -i salmon_idx -l A -1 clean_R1 -2 clean_R2 --validateMappings -p <threads> -o salmon_quant/<sample>`
  * Summarizes transcript-level `NumReads` and `TPM` to gene-level matrices using `tx2gene.tsv`.
* **Engine B — `hisat2_featurecounts` (Classical splice-aware genome alignment)**:
  * `hisat2-build -p <threads> genome.fa hisat2_idx/genome`
  * `hisat2 -p <threads> -x hisat2_idx/genome -1 clean_R1 -2 clean_R2 | samtools sort -@ 4 -o <sample>.sorted.bam -`
  * `samtools index <sample>.sorted.bam`
  * `featureCounts -T <threads> -a cleaned.gtf -t exon -g gene_id -p --countReadPairs -o featurecounts.txt *.sorted.bam`
  * Computes length-normalized gene-level TPM alongside raw integer counts.
* **Outputs**: `results/counts_matrix.tsv`, `results/tpm_matrix.tsv`.

### Step 4 — Differential Expression (`de`)
* **Remote Linux (`phytoflow_r`)**: Runs `run_deseq2_enrich.R` with `DESeq2` (Wald test with automatic dispersion fallback for tiny demo datasets) or `edgeR` (QLF test).
* **Local Zero-R Mode**: Median-of-ratios size-factor normalization + empirical-Bayes moderated t-test + Benjamini-Hochberg FDR adjustment (`phytoflow.core.local_engine.run_differential_expression_python`).
* **Output**: `results/deg_results.tsv`.

### Step 5 — Non-Model Plant GO/KEGG Functional Enrichment (`enrich`)
* Accepts any custom 4-column (`gene_id`, `term_id`, `term_name`, `ontology`) plant annotation table.
* Computes exact hypergeometric tail probability (`phyper(k-1, K, M-K, N, lower.tail=FALSE)` in R; `scipy.stats.hypergeom.sf` in Python) + Benjamini-Hochberg FDR (`padj`).
* **Output**: `results/enrichment_results.tsv`.

### Step 6 — Publication Figures, Interactive Studio & Reproducibility (`report`)
* Generates vector **SVG** + high-DPI **PNG** plots (`pca_plot`, `volcano_plot`, `deg_heatmap`, `enrichment_bubble`).
* Embeds all tables, KPIs, figures, and `reproducibility_bundle.json` into a single offline bilingual HTML report (`results/report.html`).
* Supports live re-plotting via `POST /api/jobs/{job_id}/replot` without re-running steps 1–5.

---

## 2. Built-in Synthetic Brassicaceae Validation Dataset
`scripts/generate_demo_data.py` generates a reproducible 2-chromosome (`ChrA01`, `ChrA02`), 80-gene Brassicaceae mini-genome featuring:
* 16 planted upregulated genes in glucosinolate biosynthesis (`GO:0019761`, `ko00966`) and jasmonic acid response (`GO:0009753`);
* 14 planted downregulated genes in photosynthesis (`GO:0015979`, `ko00195`);
* 50 background housekeeping genes;
* 6 paired-end 100 bp FASTQ.gz libraries (`CK_1..3` vs `MeJA_1..3`) with Negative Binomial overdispersion.

This enables deterministic `< 60 s` end-to-end validation of every tool (`fastp`, `Salmon`, `HISAT2`, `samtools`, `featureCounts`, `DESeq2`, enrichment, plots) without burdening shared lab servers.
