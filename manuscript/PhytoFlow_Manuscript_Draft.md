# PhytoFlow for plant RNA sequencing and gene family analysis on desktops and remote Linux systems

Shuheng Yu and Xiaoming Song

College of Life Sciences, North China University of Science and Technology, Tangshan 063210, Hebei, China

Corresponding author Xiaoming Song

## Abstract

### Background

Plant researchers often use different programs for transcript quantification, gene family identification and visualization. The same locus can acquire different identifiers and exon boundaries across these steps. A family heatmap can then omit genes for technical reasons that are difficult to distinguish from a lack of expression.

### Results

We developed PhytoFlow, a desktop application that links gene-level differential expression to protein family candidates and records how transcript boundaries were obtained. We used version 0.5.1 for the primary analyses of two paired-end Brassica datasets and a published Arabidopsis count matrix. We used version 0.5.2 for follow-up comparisons and reprocessing. In Brassica napus, 13,482 genes met the differential expression criteria with both Salmon and HISAT2 plus featureCounts. The Jaccard index was 0.7133 in B. napus and 0.4033 in B. rapa. In B. rapa, DESeq2 and edgeR effect sizes were highly correlated on the same Salmon input, yet only 116 genes met both sets of criteria. In Arabidopsis, restricting the enrichment background to genes with valid statistics reduced the number of significant Gene Ontology terms from 615 to 117. Of 291 B. napus WRKY candidates, 186 had inferred exon boundaries incorporating untranslated regions and 105 had coding sequence evidence alone.

### Conclusions

The examples show how quantification, eligibility for testing and annotation completeness affect interpretation of family-level expression. PhytoFlow exposes these choices through input checks, linked reports and downloadable tables. Agreement between pipelines measures sensitivity to analysis choices. Ground truth for individual loci remains unknown.

Keywords — Brassica, RNA sequencing, gene families, enrichment, plant genome annotation, reproducibility

## Background

A plant gene family study involves several decisions before biological interpretation. The analyst must choose a reference, link transcripts to genes, select a protein model per locus and decide which expression measurements support statistical comparisons. In an allopolyploid crop, related sequences may also compete for short reads. Successful import into a plotting tool gives little information about these decisions.

TBtools and TBtools-II support interactive analysis of biological datasets [1, 2]. Galaxy, nf-core and Snakemake provide environments or conventions for reproducible workflows [6, 7, 14]. iDEP integrates analysis and interpretation of expression data [8]. We focus on a narrower question. Can the analyst trace an expression call and a family structure back to the same reference locus, see which genes were eligible for each comparison and repeat the analysis with different thresholds?

PhytoFlow separates computationally intensive Linux jobs from local visualization. A shared annotation reader supplies transcript intervals to the RNA and protein workflows. We evaluated the consequences of these design choices with real plant annotations, count matrices and paired-end data. We did not measure comparative usability or throughput against other applications.

## Implementation

### Execution modes and provenance

A Python service connects a desktop webview or browser to a job manager. The two analysis modules run locally or stage a configuration and worker scripts through OpenSSH. Job directories contain tables, figures, an HTML report and a machine-readable record of parameters and commands. An offline gallery provides 24 chart types. Users can reuse input data and figure settings without uploading tables to a plotting service.

### Table 1. Supported analysis routes in PhytoFlow 0.5.1

| Input | Local analysis | Remote Linux analysis |
| --- | --- | --- |
| Paired reads | Native Kallisto [21] | fastp and Salmon or HISAT2 with featureCounts [3, 10, 12, 16] |
| Gene counts | Python moderated t test | DESeq2 or edgeR [13, 19] |
| Reference and HMM | HMMER, MAFFT and UPGMA | HMMER, optional seed filtering, MAFFT and FastTree or IQ-TREE [5, 9, 17] |
| Synthetic example | Built-in demonstration | RNA example only |

The local test uses a moderated variance estimate on log-transformed normalized counts. All inferential RNA results reported here used the remote R implementation. PhytoFlow validates method selection before job submission. Real local family analysis requires MAFFT for tree construction. The demonstration includes synthetic sequences and does not establish biological performance.

### Input checks and interval reconstruction

The paired-read screen examines up to 2,000 pairs per library. It checks paired identifiers, record structure and sequence and quality lengths. One flag requires at least 25% of sampled reads in one mate and less than 10% in the other to contain ten consecutive thymidines. A second flag requires a median read length at most 32 bases in one mate and at least 50 in the other. These heuristics direct users to review library chemistry. They do not classify every protocol or validate the entire file.

For each transcript, the reader checks contig, strand and coordinate bounds. Explicit exons must cover the declared coding sequence (CDS) and untranslated regions (UTRs). In the absence of exons, it takes the union of overlapping or adjacent CDS and UTR intervals, retaining gaps. Each covered base contributes once. The transcript audit distinguishes explicit exons, inferred unions and models supported by only one feature class. It flags differences from the annotated number of exons and spliced length. The reader warns about unsupported trans-splicing records and standalone exon or UTR features without a parent. RNA quantification uses all modeled transcripts. Protein analysis selects the longest translated isoform at each locus.

### Differential expression and over-representation

The statistical input is a nonnegative integer matrix with unique genes, nonempty libraries and an exact match to the two-group sample sheet. In the Salmon route we sum transcript TPM by gene, divide by the sum of gene TPM in that sample and multiply by the total estimated fragments. We round this result to obtain integer estimated counts. This implements the scaledTPM transformation described for tximport [22]. We compared it with rounding summed estimated fragments per gene. The alignment route counts fragments assigned to annotated exons. Both routes use the same reference within each species.

DESeq2 fits a condition-only model with alpha set to 0.05. The edgeR route uses TMM normalization and a quasi-likelihood F test. We retained missing adjusted P values, including those produced by independent filtering. We required a finite adjusted P value below 0.05 and an absolute log2 fold change of at least 1, evaluated before display rounding. Without two biological replicates per group the software provides descriptive effects only. Replotting applies new cutoffs to the stored fit and saves the derived report separately. Changing a display cutoff does not re-estimate dispersions or repeat independent filtering.

For each pair of methods we calculated Pearson r and Spearman rho on gene-level log2 fold changes with valid statistics in both analyses. These correlations use neither a normalized-count threshold nor a counts-per-million threshold. We calculated the Jaccard index from the full intersection and union of the two significant gene sets. Opposite directions were counted only in their intersection.

The primary Gene Ontology analysis used genes with a finite effect and adjusted P value as the population. Tests used the upper tail of the hypergeometric distribution and the combined set of higher and lower expression calls. We excluded the three ontology roots. For the reported dataset, terms with 5 to 1,500 background genes entered one Benjamini–Hochberg correction, including terms with zero selected genes. The threshold for a significant term was 0.05. Sensitivity analyses restricted the population to annotated tested genes or expanded it to all matrix rows [23].

### Protein families and linked expression

We searched representative proteins with WRKY (PF03106.23) or NAC (PF02365.22) profiles at an E-value cutoff of 0.00001. We aligned candidates with MAFFT and used FastTree for the reported runs. The workflow maps expression to family members by gene identifier. It counts unmatched loci, all-zero expression profiles and missing statistics separately. A zero profile can also lack a valid test.

For exploratory paralog comparisons, the workflow requires at least 30 aligned nongap residues and at least 35% identity. It selects nearest candidates and labels same-sequence pairs by start position distance up to 200 kb or from above 200 kb to 1 Mb. Other pairs are labeled dispersed. Codon comparisons use the Nei–Gojobori method with a Jukes–Cantor correction [15]. Ratios are withheld when estimates are undefined or synonymous divergence exceeds 2. We compared a separate fixed alignment set with KaKs_Calculator [20]. Promoter analysis searches both strands of up to 2,000 upstream bases using 20 patterns (Table S3). These matches are sequence candidates [11].

## Results

### Agreement depended on both the crop and the processing step

For B. napus we selected six of the 18 libraries in PRJNA682529 [24]. The original study sampled young leaves of line 2205 after 0 and 24 hours of exposure to 75 mmol/L sodium bicarbonate. Each time point had three biological replicates, each pooling ten plants. We used Darmor-bzh v10 as the reference for 140,724,676 read pairs. The analysis estimates the 24-hour change relative to baseline in one line. Time effects cannot be separated from treatment effects without a contemporaneous untreated group.

For B. rapa we compared BL3F3 CC with KK at 14 days after sowing using six libraries from PRJDB14827 [25]. These groups were homozygous for the CHOY and Kohiki alleles at nvQTL7, respectively. The Chiifu v4.1 reference contained 83,470 transcripts at 47,526 loci, including 11,810 loci with multiple transcripts. The six libraries provided 10,562,949 read pairs. Table S1 gives the individual runs for all three datasets.

### Table 2. Pairwise agreement across five comparisons

<!-- auto compare -->

| Species | Pair | Shared | Union | J | n | r | rho |
| --- | --- | --- | --- | --- | --- | --- | --- |
| B. napus | S/H | 13,482 | 18,900 | 0.7133 | 56,167 | 0.9168 | 0.9443 |
| B. napus | D/E | 14,988 | 17,007 | 0.8813 | 60,734 | 0.9981 | 0.9996 |
| B. rapa | S/H | 169 | 419 | 0.4033 | 21,863 | 0.8827 | 0.9106 |
| B. rapa | D/E | 116 | 262 | 0.4427 | 22,513 | 0.9973 | 0.9998 |
| A. thaliana | D/E | 8,815 | 9,259 | 0.9520 | 20,283 | 0.9963 | 0.9993 |

<!-- end -->

S/H compares Salmon scaled TPM and HISAT2 plus featureCounts under DESeq2. D/E compares DESeq2 with edgeR using the same scaled counts in each crop or the published Arabidopsis matrix. J denotes the Jaccard index. The column n counts genes contributing to both correlations. No gene significant in both members of any pair had opposite signs.

![Figure 1. Differential gene overlap and effect correlation. Each line connects two different summaries of the same comparison. The horizontal axis starts at 0.30. Method codes follow Table 2.](figures/Fig1_concordance.png)

In B. napus the Salmon and alignment routes identified 15,489 and 16,893 differentially expressed genes (DEGs), respectively. In B. rapa the corresponding counts were 257 and 331. Although the two statistical engines applied to B. rapa Salmon data produced nearly identical effect rankings, edgeR identified only 121 DEGs. Their intersection was 116 of 262 genes called by at least one engine. A high correlation alone would have obscured this difference.

### Sensitivity to the input count definition

Using summed estimated fragments in place of scaled TPM changed the B. rapa edgeR count from 121 to 440. The DESeq2 count changed from 257 to 282. In B. napus, where the Gmove annotation supplied one transcript per gene, the DESeq2 count changed from 15,489 to 16,917. This experiment changes the input representation for each fit. It cannot identify which calls are correct or attribute the entire difference to alternative splicing.

![Figure 2. Sensitivity to the Salmon import method. Both routes use the same archived quantifications and unrounded differential statistics. Panel axes have different ranges. Table S4 reports the individual fits.](figures/Fig2_count_sensitivity.png)

### Gene structures and expression in four candidate sets

The B. napus annotation supplied 108,190 transcript models without explicit exons. The spliced lengths of 5,653 models and exon counts of 2,411 models differed from the corresponding source fields. These sets may overlap. Among 291 WRKY candidates, a previous CDS-only rendering differed from the RNA intervals for 186 members. Re-extraction with the shared reader reproduced the same family member table and brought all 291 interval sets into agreement. Of these, 105 contained only CDS features. Agreement between implementations cannot establish the missing UTR boundaries.

### Table 3. Family expression linked to DESeq2 results

<!-- auto families -->

| Set | Matched | Zero | Untested | Higher | Lower |
| --- | --- | --- | --- | --- | --- |
| BnaWRKY | 291 | 46 | 92 | 65 | 8 |
| BraWRKY | 150 | 46 | 93 | 0 | 0 |
| AtWRKY | 72 | 9 | 13 | 37 | 1 |
| AtNAC | 114 | 31 | 47 | 44 | 9 |

<!-- end -->

Bna, Bra and At denote B. napus, B. rapa and Arabidopsis thaliana. All members matched by gene identifier. Zero denotes all-zero profiles, which are included in the untested column. Higher and lower refer to the first group in each contrast relative to the second.

![Figure 3. Distribution of family members by test status and direction. Bar lengths are counts. The light segment includes genes filtered from inference.](figures/Fig3_family.png)

In line 2205, 73 WRKY candidates met both thresholds. The count includes 65 with higher expression and eight with lower expression at 24 hours. Six family members were on five unplaced scaffolds. We did not assign these to either subgenome. In B. rapa, 57 WRKY candidates had valid tests and none passed both cutoffs. A missing or nonsignificant test cannot establish absence of a response.

### A published count matrix and the enrichment denominator

We used the ten wild-type samples from GSE289280 [26] to compare leaves at 45 days with leaves at 25 days. A separate paired-read guard test included the first three replicates per group. In the first library, 95.7% of sampled first mates and 1.9% of second mates contained the poly(T) tract. The screen stopped at this library. The expression analysis used the authors’ UMI count data for all ten samples.

Of 37,336 rows, DESeq2 returned 20,283 valid tests and identified 8,870 DEGs. The remaining rows comprised 14,476 all-zero genes, 2,568 independently filtered genes and nine genes without a usable test. The eight marker genes in Table S2 agreed in direction between engines. This small panel provides a biological consistency check.

Of the tested genes, 15,487 had non-root annotations, including 6,960 DEGs. The primary analysis tested 2,382 terms, including 70 with zero hits, and identified 117 significant terms. Restricting the population to annotated tested genes yielded 103. Including all rows yielded 615 (Table S6). These backgrounds answer different sampling questions. Genes without eligible tests cannot enter the DEG list.

![Figure 4. Eight lowest adjusted P values in the primary Arabidopsis over-representation analysis. Ribosome-related and plastid terms are prominent. Enrichment of the combined list does not imply activation.](figures/Fig4_GO.png)

### Sensitivity of family comparisons

We compared protein properties against Biopython [4] for 186 Arabidopsis candidates. Mean absolute differences were 0.0026 kDa for molecular mass, 0.0184 for isoelectric point and 0.00026 for the grand average of hydropathy. The Arabidopsis WRKY set shared all 72 loci with an archived comparison list. The NAC sets shared 112 of 115 loci in their union. AT3G46565 and AT5G04395 occurred only in the PhytoFlow set, whereas AT5G04400 occurred only in the comparison list. Four of the 114 NAC proteins were shorter than 100 residues, including the 86-residue AT3G46565 model. Differences between TAIR10 and the RefSeq annotation require locus-level inspection before treating the disagreements as classification errors.

Two four-thread MAFFT runs with the same 72 ungapped WRKY proteins produced alignments of 2,772 and 2,793 columns. The resulting 51 and 50 candidate pairs shared 44 pairs. Median reportable Ka/Ks values were 0.3174 and 0.3026, respectively. On 127 fixed codon alignments, both printed substitution counts agreed with KaKs_Calculator to within 0.001 for every pair and within 0.0001 for 65 pairs. The maximum absolute difference was 0.0003. This check holds pairing and alignment fixed.

### Comparison with TBtools-II and gffread

We used the same archived inputs to compare PhytoFlow 0.5.2 with two TBtools-II [2] Java components (Table S7). Across the five contrasts in Table 2, the two programs agreed on all 15 exclusive and shared region counts. For the four families in Table 3, TBtools-II selected 627 member records from each of the count and differential expression tables in aggregate. The selected rows matched the source values. An external summary of these rows agreed with the linked PhytoFlow reports on matching, zero profiles, unavailable tests and both directions of change. Increasing the absolute log2 fold change cutoff from 1 to 2 reduced the B. napus WRKY calls from 73 to 41. Restoring the cutoff recovered both the original totals and identical PNG exports for all four families.

The comparison identifies where the workflow integrates separate operations. The TBtools-II adapter selected rows from each table and a separate script classified their test status. The PhytoFlow report took the family, matrix and fitted statistics together and returned these counts with the heatmap. We evaluated these components only. Neither interaction time nor the full range of functions in the TBtools-II interface was assessed.

We also compared transcript identifiers, contigs, strands and ordered exon intervals with gffread 0.12.7 [27] (Table S8). Both tools agreed on all 83,470 B. rapa transcripts. Under standard GTF conversion, the B. napus output from gffread contained exon rows for 59,458 transcripts and CDS rows without exon rows for the other 48,732. All 108,190 interval sets agreed when we used the gffread option to force exon output. A downstream reader restricted to exon rows would therefore depend on the conversion settings. PhytoFlow records which intervals rely on CDS alone.

### Repeating the alignment under controlled thread settings

We repeated MAFFT 7.526 three times per setting with the same 72 Arabidopsis WRKY proteins in identical order. All three default four-thread alignments differed. Each of the other settings, one thread and four threads with serial iterative refinement, gave a single alignment across its three runs. The two stable settings produced different alignments (Table S9). The results are consistent with the documented sensitivity of parallel refinement [28]. They do not identify a preferred biological alignment or establish the sole cause of the historical difference.

### Reprocessing both crops from the original reads

We reprocessed 151,287,625 read pairs across 12 libraries using the version 0.5.2 worker on the same Linux host. Each crop went through both quantification routes from FASTQ in new working directories. All four count matrices and all six differential expression tables matched their version 0.5.1 refits byte for byte (Table S10). The differences between routes in Table 2 therefore persisted after rebuilding the inputs to each fit.

## Discussion

The main practical finding was the gap between effect correlation and agreement on a thresholded list. In B. rapa, changing how Salmon quantities entered the model had a larger effect on the number of edgeR calls than switching the alignment route under DESeq2. Both the count definition and the model should therefore accompany a reported DEG total. The two engines also handle low counts differently. Our common test set conditions the correlation on the availability of adjusted P values and excludes some low-information genes.

A shared interval reader removes a source of disagreement between quantification and structural plots. It cannot resolve an inconsistent annotation. A CDS-only model provides a lower bound on the transcribed interval. Likewise, a genome coordinate and sequence similarity do not establish homeology or a whole-genome duplication event. Assigning reads among related copies would require a separate benchmark with known read origins. Inferring evolutionary relationships would require collinearity evidence and assessment of alignment and tree uncertainty.

The current workflow supports a single two-group contrast. A more complex design requires an external model, for example with limma [18]. The B. napus example omits the second line and cannot estimate a genotype-by-time interaction. None of the case studies establishes treatment-specific tolerance mechanisms. We also did not test interactive performance with a representative panel of users. The archived wall times in the supplement describe individual runs under variable server load.

## Availability and reproducibility

PhytoFlow 0.5.1 and 0.5.2 use Python 3.10 or later and are distributed under the MIT license. External programs and data retain their respective terms. The project repository is https://github.com/ShuhengYu/PhytoFlow. Source access and the count-level review package must be arranged with the authors while the repository is private.

The supplementary tables identify the public RNA accessions and reference versions. The source tree includes the numerical snapshot, input digests, scripts for regenerating the tables and figures and an exporter for the Word and LaTeX documents. The review package starts from gene counts. It does not reproduce mapping or protein family discovery from raw sequence data.

## Author contributions and declarations

Shuheng Yu developed the software, conducted the analyses and prepared the manuscript. Xiaoming Song supervised the project, advised on biological and visualization requirements and revised the manuscript. The authors report no competing interests. This study reanalyzed public plant datasets.

## References

1. Chen C, Chen H, Zhang Y, et al. (2020) TBtools: an integrative toolkit developed for interactive analyses of big biological data. Molecular Plant, 13(8), 1194–1202.

2. Chen C, Wu Y, Li J, et al. (2023) TBtools-II: a "one for all, all for one" bioinformatics platform for biological big-data mining. Molecular Plant, 16(11), 1733–1742.

3. Chen S, Zhou Y, Chen Y, Gu J (2018) fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics, 34(17), i884–i890.

4. Cock PJA, Antao T, Chang JT, et al. (2009) Biopython: freely available Python tools for computational molecular biology and bioinformatics. Bioinformatics, 25(11), 1422–1423.

5. Eddy SR (2011) Accelerated Profile HMM Searches. PLoS Computational Biology, 7(10), e1002195.

6. Ewels PA, Peltzer A, Fillinger S, et al. (2020) The nf-core framework for community-curated bioinformatics pipelines. Nature Biotechnology, 38(3), 276–278.

7. Galaxy Community (2024) The Galaxy platform for accessible, reproducible, and collaborative data analyses: 2024 update. Nucleic Acids Research, 52(W1), W83–W94.

8. Ge SX, Son EW, Yao R (2018) iDEP: an integrated web application for differential expression and pathway analysis of RNA-Seq data. BMC Bioinformatics, 19, 534.

9. Katoh K, Standley DM (2013) MAFFT Multiple Sequence Alignment Software Version 7: improvements in performance and usability. Molecular Biology and Evolution, 30(4), 772–780.

10. Kim D, Paggi JM, Park C, Bennett C, Salzberg SL (2019) Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. Nature Biotechnology, 37(8), 907–915.

11. Lescot M, Déhais P, Thijs G, et al. (2002) PlantCARE, a database of plant cis-acting regulatory elements and a portal to tools for in silico analysis of promoter sequences. Nucleic Acids Research, 30(1), 325–327.

12. Liao Y, Smyth GK, Shi W (2014) featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. Bioinformatics, 30(7), 923–930.

13. Love MI, Huber W, Anders S (2014) Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology, 15(12), 550.

14. Mölder F, Jablonski KP, Letcher B, et al. (2021) Sustainable data analysis with Snakemake. F1000Research, 10, 33.

15. Nei M, Gojobori T (1986) Simple methods for estimating the numbers of synonymous and nonsynonymous nucleotide substitutions. Molecular Biology and Evolution, 3(5), 418–426.

16. Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C (2017) Salmon provides fast and bias-aware quantification of transcript expression. Nature Methods, 14(4), 417–419.

17. Price MN, Dehal PS, Arkin AP (2010) FastTree 2 – approximately maximum-likelihood trees for large alignments. PLoS ONE, 5(3), e9490.

18. Ritchie ME, Phipson B, Wu D, et al. (2015) limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Research, 43(7), e47.

19. Robinson MD, McCarthy DJ, Smyth GK (2010) edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics, 26(1), 139–140.

20. Wang D, Zhang Y, Zhang Z, Zhu J, Yu J (2010) KaKs_Calculator 2.0: a toolkit incorporating gamma-series methods and sliding window strategies. Genomics, Proteomics & Bioinformatics, 8(1), 77–80.

21. Bray NL, Pimentel H, Melsted P, Pachter L (2016). Near-optimal probabilistic RNA-seq quantification. Nature Biotechnology 34, 525–527.

22. Soneson C, Love MI, Robinson MD (2015). Differential analyses for RNA-seq. Transcript-level estimates improve gene-level inferences. F1000Research 4, 1521. See also the Bioconductor tximport vignette on scaledTPM.

23. Gene Ontology Consortium. GO enrichment analysis. https://geneontology.org/docs/go-enrichment-analysis/

24. Xu Y, Tao S, Zhu Y, et al. (2022). Identification of alkaline salt tolerance genes in Brassica napus L. by transcriptome analysis. Genes 13, 1493. doi 10.3390/genes13081493.

25. Nishikawa M, Tamiru-Oli M, Hara M, et al. (2023). Non-vernalization requirement for flowering in Brassica rapa conferred by a dominant allele of FLOWERING LOCUS T. Theoretical and Applied Genetics 136, 132. doi 10.1007/s00122-023-04378-y.

26. Anielska-Mazur A, Rachowka J, Polkowska-Kowalczyk L, et al. (2026). SnRK2.4 and SnRK2.10 redundantly control developmental leaf senescence by sustaining ABA production and signaling. Plant Physiology 201, kiag502. doi 10.1093/plphys/kiag502.

27. Pertea G, Pertea M (2020). GFF Utilities: GffRead and GffCompare. F1000Research 9, 304. doi 10.12688/f1000research.23297.2.

28. MAFFT. Multithreading in MAFFT. https://mafft.cbrc.jp/alignment/software/multithreading.html. Accessed 12 December 2026.
