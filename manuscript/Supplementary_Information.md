# Supplementary information for PhytoFlow

Shuheng Yu and Xiaoming Song

Tables S1 to S6 describe the primary analysis with version 0.5.1. Tables S7 to S10 document the follow-up comparisons, alignment sensitivity tests and reprocessing with version 0.5.2.

## Table S1. Sample identifiers and input checks

### S1A. Brassica napus, PRJNA682529

The 2205 line was exposed to 75 mmol/L NaHCO3. The numerator is T24 and the baseline is T0. The six biological replicates represent 140,724,676 read pairs in 19,394,098,945 compressed bytes. Darmor-bzh v10 is the BnaOmics reference. The second line and the intermediate time point were excluded.

<!-- auto oil -->

| Sample | Run | BioSample | Read pairs | Bytes |
| --- | --- | --- | --- | --- |
| T0-1 | SRR13197314 | SAMN16993239 | 21,789,838 | 3,004,192,930 |
| T0-2 | SRR13197313 | SAMN16993240 | 18,410,955 | 2,530,277,753 |
| T0-3 | SRR13197304 | SAMN16993241 | 25,767,565 | 3,536,484,430 |
| T24-1 | SRR13197300 | SAMN16993245 | 23,346,667 | 3,181,048,936 |
| T24-2 | SRR13197299 | SAMN16993246 | 25,503,735 | 3,492,193,727 |
| T24-3 | SRR13197298 | SAMN16993247 | 25,905,916 | 3,649,901,169 |

<!-- end -->

### S1B. Brassica rapa, PRJDB14827

We compared CC with KK at nvQTL7 using the BRAD Chiifu v4.1 assembly and gene models. The six samples represent 10,562,949 read pairs in 1,049,144,560 compressed bytes. Each row in S1A and S1B represents the two mates together. File sizes and MD5 values were checked for all 24 FASTQ files.

<!-- auto rapa -->

| Sample | Run | BioSample | Read pairs | Bytes |
| --- | --- | --- | --- | --- |
| BL3F3_CC_1 | DRR420813 | SAMD00560951 | 1,794,185 | 178,595,170 |
| BL3F3_CC_2 | DRR420814 | SAMD00560952 | 2,158,343 | 216,879,800 |
| BL3F3_CC_3 | DRR420815 | SAMD00560953 | 1,990,151 | 199,334,568 |
| BL3F3_KK_1 | DRR420816 | SAMD00560954 | 1,630,864 | 158,687,078 |
| BL3F3_KK_2 | DRR420817 | SAMD00560955 | 1,549,672 | 153,243,498 |
| BL3F3_KK_3 | DRR420818 | SAMD00560956 | 1,439,734 | 142,404,446 |

<!-- end -->

### S1C. Arabidopsis thaliana, GSE289280 and PRJNA1222333

We used the published wild-type UMI counts for 45 versus 25 days. Column sums are counts in the gene matrix. Run accessions identify the corresponding sequencing libraries. The paired-read negative control used replicates 1 through 3 in each age group and stopped on the first library. This is a single rejection event.

<!-- auto wt -->

| Sample | GEO | Run | Column sum |
| --- | --- | --- | --- |
| WT_25d_1 | GSM8788316 | SRR32309067 | 1,986,106 |
| WT_25d_2 | GSM8788317 | SRR32309066 | 2,343,212 |
| WT_25d_3 | GSM8788318 | SRR32309065 | 1,549,593 |
| WT_25d_4 | GSM8788319 | SRR32309064 | 1,827,674 |
| WT_25d_5 | GSM8788320 | SRR32309063 | 985,639 |
| WT_45d_1 | GSM8788321 | SRR32309062 | 963,557 |
| WT_45d_2 | GSM8788322 | SRR32309061 | 977,910 |
| WT_45d_3 | GSM8788323 | SRR32309060 | 637,536 |
| WT_45d_4 | GSM8788324 | SRR32309055 | 906,980 |
| WT_45d_5 | GSM8788325 | SRR32309054 | 1,223,813 |

<!-- end -->

## Table S2. Expression markers in the ten wild-type samples

D and E denote DESeq2 and edgeR. Effects are log2 fold changes at 45 days relative to 25 days. Adjusted P values are shown to three significant figures. These genes are a selected consistency panel and do not measure classification accuracy.

<!-- auto markers -->

| Locus | Marker | D effect | D adj. P | E effect | E adj. P |
| --- | --- | --- | --- | --- | --- |
| AT5G45890 | SAG12 | +13.890 | 7.76e-23 | +13.549 | 2.83e-09 |
| AT5G13080 | WRKY75 | +8.364 | 7.34e-16 | +8.096 | 6.55e-09 |
| AT5G39610 | ORE1 | +5.507 | 8.35e-29 | +5.452 | 6.68e-09 |
| AT1G69490 | NAP | +3.543 | 9.4e-15 | +3.506 | 1.58e-06 |
| AT4G23810 | WRKY53 | +2.353 | 0.000632 | +2.345 | 0.00426 |
| AT1G62300 | WRKY6 | +1.597 | 0.000786 | +1.610 | 0.00221 |
| AT1G67090 | RBCS1A | -5.153 | 1.46e-36 | -5.159 | 6.64e-08 |
| AT1G29930 | CAB1 | -5.665 | 2.17e-28 | -5.674 | 2e-07 |

<!-- end -->

![Figure S1. Effects for the eight Arabidopsis markers in Table S2. Each point is an estimated effect. Vertical offsets separate the two fits.](figures/FigS1_markers.png)

## Table S3. Promoter patterns used by the offline scanner

The scanner searches the forward and reverse strands independently with non-overlapping matches per pattern on each strand. It records the raw matches and merges reverse-complement aliases for the same physical site. The two MeJA rows share a site key. A match alone does not establish transcription factor binding.

<!-- auto motifs -->

| Element | Category | Pattern | Site key |
| --- | --- | --- | --- |
| ABRE | Hormone | ACGTG[GT] | ABRE |
| CGTCA-motif | Hormone | CGTCA | MeJA_CGTCA_TGACG |
| TGACG-motif | Hormone | TGACG | MeJA_CGTCA_TGACG |
| TCA-element | Hormone | CCATCTTTTT\|TCAGAAGAGG | TCA-element |
| TGA-element | Hormone | AACGAC | TGA-element |
| AuxRR-core | Hormone | GGTCCAT | AuxRR-core |
| P-box | Hormone | CCTTTTG | P-box |
| GARE-motif | Hormone | TCTGTTG | GARE-motif |
| ERE | Hormone | ATTTTAAA | ERE |
| MBS | Stress | CAACTG | MBS |
| DRE/CRT | Stress | [AG]CCGAC | DRE/CRT |
| LTR | Stress | CCGAAA | LTR |
| ARE | Stress | AAACCA | ARE |
| W-box | Defense | TTGAC[CT] | W-box |
| TC-rich | Defense | ATTTTCTCCA\|GTTTTCTTAC | TC-rich |
| WUN-motif | Defense | AAATTTCCT | WUN-motif |
| G-box | Light | CACGTG | G-box |
| Box-4 | Light | ATTAAT | Box-4 |
| TCT-motif | Light | TCTTAC | TCT-motif |
| CAT-box | Development | GCCACT | CAT-box |

<!-- end -->

## Table S4. RNA analysis inputs, results and archived resource use

Bna and Bra denote B. napus and B. rapa. WT denotes all ten wild-type samples. WT6 uses the first three replicates per group from the published count matrix. S denotes Salmon with scaled TPM, H denotes HISAT2 with featureCounts, D denotes DESeq2 and E denotes edgeR.

<!-- auto runs -->

| Route | Valid | Higher | Lower | DEGs | Raw | Threads | Time (s) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Bna S+D | 60,734 | 7,768 | 7,721 | 15,489 | 16,917 | 8 | 1535.2 |
| Bna H+D | 60,642 | 8,211 | 8,682 | 16,893 | 16,893 | 8 | 5535.6 |
| Bna S+E | 71,667 | 8,142 | 8,364 | 16,506 | 17,875 | 4 | 2890.3 |
| Bra S+D | 22,513 | 116 | 141 | 257 | 282 | 8 | 174.1 |
| Bra H+D | 24,831 | 154 | 177 | 331 | 331 | 8 | 489.1 |
| Bra S+E | 29,789 | 54 | 67 | 121 | 440 | 8 | 141.0 |
| WT D | 20,283 | 3,984 | 4,886 | 8,870 | 8,870 | 4 | 48.0 |
| WT E | 22,860 | 4,125 | 5,079 | 9,204 | 9,204 | 4 | 24.0 |
| WT6 D | 18,801 | 3,216 | 3,946 | 7,162 | 7,162 | 4 | 40.0 |

<!-- end -->

The second column gives the number of genes with finite adjusted P values and effect estimates. Raw gives the number of DEGs after fitting the archived counts without display rounding. Only the four Salmon fits change input representation. Threads and time refer to individual archived runs, including their original upstream processing where applicable. They do not measure the duration of the statistical refits or provide controlled speed comparisons.

The archived RNA tools were fastp 1.4.0, Salmon 2.12.0, HISAT2 2.2.3, samtools 1.25 and featureCounts 2.1.1. Refits used R 4.5.3, DESeq2 1.50.2 and edgeR 4.10.7. Method-specific mean abundance is stored as DESeq2 normalized counts or TMM-normalized counts per million. Neither mean was used to select the correlation set.

## Table S5. Archived family runs and sources of variation

Run identifiers are suffixes of the recorded jobs. Time is wall time for one archived run. Valid of all gives the number of reportable Ka/Ks ratios and the candidate pair count. The median uses reportable ratios only.

<!-- auto history -->

| Set | Run | Threads | Time (s) | Genes | Valid of all | Median |
| --- | --- | --- | --- | --- | --- | --- |
| AtWRKY | 406d47 | 4 | 74.2 | 72 | 25 of 51 | 0.3174 |
| AtNAC | a3e152 | 4 | 66.0 | 114 | 46 of 75 | 0.3011 |
| AtWRKY | fd78c1 | 4 | 75.0 | 72 | 27 of 50 | 0.3026 |
| BjuEnWRKY | ae956b | 4 | 105.1 | 175 | 99 of 105 | 0.2562 |
| BcaWRKY | 9931f8 | 4 | 132.2 | 288 | 158 of 163 | 0.2708 |
| BjuBrWRKY | b592ec | 4 | 120.1 | 297 | 161 of 163 | 0.2753 |
| BnaWRKY | d152a2 | 4 | 135.3 | 291 | 149 of 153 | 0.2651 |
| BraWRKY | c8ff61 | 8 | 66.0 | 150 | 89 of 97 | 0.2590 |
| BnaWRKY | 4455d5 | 8 | 155.0 | 291 | 149 of 153 | 0.2651 |

<!-- end -->

AtWRKY and AtNAC use NCBI RefSeq TAIR10.1. BjuEnWRKY and BjuBrWRKY are B. juncea from Ensembl Plants ASM1870372v1 and BRAD Braju_tum_V2.0, respectively. BcaWRKY uses B. carinata GWHDTZS00000000 (10167_v1). BnaWRKY and BraWRKY use the references in S1A and S1B. The linked sets in Table 3 use runs 4455d5, c8ff61, 406d47 and a3e152, in that order.

The two Arabidopsis WRKY alignments used MAFFT 7.526 with automatic strategy selection and four threads. Their candidate sets shared 44 pairs. Table S9 examines the sensitivity of this analysis to parallel refinement. The separate fixed-alignment check used 50 WRKY and 77 NAC pairs. Of these, 68 had usable ratios from both implementations with Ks at most 2. The Pearson correlation for the ratios was 0.998949. Printed Sd and Nd values both differed by less than 0.001 in 127 of 127 pairs and by less than 0.0001 in 65 of 127. Tool output precision limits the comparison.

## Table S6. Dependence of GO over-representation on the reference population

The tested background is the primary comparison. The annotated subset requires at least one non-root term. All rows is a diagnostic analysis that includes genes with no opportunity to meet the DEG criteria. The count of zero-hit terms is included in the number of tests used for adjustment.

<!-- auto go -->

| Background | Genes | DEGs | Terms | Zero hits | FDR < 0.05 |
| --- | --- | --- | --- | --- | --- |
| Tested | 20,283 | 8,870 | 2,382 | 70 | 117 |
| Annotated | 15,487 | 6,960 | 2,382 | 70 | 103 |
| All rows | 37,336 | 8,870 | 2,607 | 117 | 615 |

<!-- end -->

In the tested population 76.4% of genes had a non-root annotation. Of the 117 significant terms with this background, 114 were also significant with all rows as the population. The change in the background alters term membership and the null distribution.

## Table S7. Comparison of family reporting with TBtools-II row selection and independent summarization

| Family | Selected | All zero | Untested | At 1 | At 2 | Restored |
| --- | --- | --- | --- | --- | --- | --- |
| BnaWRKY | 291 | 46 | 92 | 65/8 | 38/3 | 65/8 |
| BraWRKY | 150 | 46 | 93 | 0/0 | 0/0 | 0/0 |
| AtWRKY | 72 | 9 | 13 | 37/1 | 28/0 | 37/1 |
| AtNAC | 114 | 31 | 47 | 44/9 | 33/8 | 44/9 |

Entries at each absolute log2 fold change cutoff give higher/lower counts at adjusted P below 0.05. The untested column includes all-zero profiles. These are repeated summaries of fixed fits. The 627 records are family memberships across datasets. We supplied gene counts for the zero-profile check and did not compare heatmap intensities.

For each set we ran the installed TBtools-II TableRowManipulator twice with exact identifiers, once per table. An independent Python summary of its output supplied the comparison values. The PhytoFlow 0.5.2 linked report was rendered three times per family. We checked the fill color of each of 1,881 bars in the exported SVG files against the expected status and direction in input order. On returning to the initial threshold, each of the four PNGs was byte-identical to the first export. For the five pairs in Table 2, we supplied identical gene sets to TBtools-II GetOverlapSets and the PhytoFlow Venn renderer. We verified TBtools-II memberships against set arithmetic and read the three displayed counts from each PhytoFlow plot. Left-only, right-only and shared counts in table order were 2007/3411/13482, 501/1518/14988, 88/162/169, 141/5/116 and 55/389/8815. The Java adapter and driver are in scripts/compare. The installed binary is identified by its SHA-256 digest in docs/review_v0.5.2/comparison.json.

## Table S8. Transcript interval agreement with gffread 0.12.7

| Reference | Conversion | PhytoFlow | With exon | CDS fallback | Equal |
| --- | --- | --- | --- | --- | --- |
| Darmor-bzh v10 | Standard | 108190 | 59458 | 48732 | 108190 |
| Darmor-bzh v10 | Forced | 108190 | 108190 | 0 | 108190 |
| Chiifu v4.1 | Standard | 83470 | 83470 | 0 | 83470 |
| Chiifu v4.1 | Forced | 83470 | 83470 | 0 | 83470 |

We converted the original annotations with gffread -T and repeated the conversion with --force-exons added. The fourth column gives the number of transcript IDs with at least one exon row in the gffread GTF. For transcripts without exon rows we compared their CDS intervals, retaining their CDS-only status. The last column counts matches between sorted interval lists after this fallback, including contig and strand. No extra transcript IDs occurred in either conversion. These comparisons assess consistency of representation. They cannot establish the biological accuracy of transcript boundaries.

## Table S9. Sensitivity of Arabidopsis WRKY candidate pairs to MAFFT threading

| Setting | Run | Columns | Pairs | Valid | Median Ka/Ks |
| --- | --- | --- | --- | --- | --- |
| One thread | 1 to 3 | 2859 | 50 | 27 | 0.290132 |
| Four threads | 1 | 2771 | 52 | 30 | 0.336255 |
| Four threads | 2 | 2815 | 48 | 27 | 0.317449 |
| Four threads | 3 | 2762 | 50 | 27 | 0.308919 |
| Serial refinement | 1 to 3 | 2767 | 52 | 30 | 0.310512 |

The two historical runs in Table S5 had identical input FASTA hashes. Each repeat used --auto with --thread 1 or --thread 4. Serial refinement used --thread 4 --threadit 0. Settings were interleaved across three rounds. We checked all ungapped sequences and compared SHA-256 digests of the alignments and sorted pair sets. A pooled row denotes three identical results within that setting. The fifth column gives the number of pairs with reportable ratios. We verified the pair selection and the reportable ratios against both historical tables before summarizing new alignments. These runs quantify sensitivity and do not replace the historical results.

## Table S10. Reprocessing from the paired reads in Table S1

| Crop | Route | Fit | Archived | Replay | Lost | Gained | Reversed |
| --- | --- | --- | --- | --- | --- | --- | --- |
| B. napus | Salmon | DESeq2 | 15,489 | 15,489 | 0 | 0 | 0 |
| B. napus | Salmon | edgeR | 16,506 | 16,506 | 0 | 0 | 0 |
| B. napus | HISAT2 | DESeq2 | 16,893 | 16,893 | 0 | 0 | 0 |
| B. rapa | Salmon | DESeq2 | 257 | 257 | 0 | 0 | 0 |
| B. rapa | Salmon | edgeR | 121 | 121 | 0 | 0 | 0 |
| B. rapa | HISAT2 | DESeq2 | 331 | 331 | 0 | 0 | 0 |

The archived column gives the number of genes meeting both cutoffs in the version 0.5.1 refits. Lost and gained refer to membership relative to that column. The last column counts changes in direction among genes called in both analyses. The last three columns compare each fit with its own replay, whereas Table 2 compares analytical choices.

Using the 0.5.2 RNA worker on the original Linux host, we created four empty job directories and disabled resume. Each job read six paired libraries, ran fastp, rebuilt the reference index and quantified expression. The HISAT2 route included featureCounts. The two Salmon fits per crop used the same newly generated scaled TPM counts. The additional edgeR fit used the same R script as the primary analysis.

All 24 compressed input files matched the archived 16-character SHA-256 prefixes. The four count matrices and six full differential expression tables matched the full SHA-256 digests of their respective refits. We also checked each column against the corresponding library by gene identifier. No count differed. The comparison concerns these tables on one host. It does not establish cross-platform or bitwise reproducibility of intermediate files.

## Reproduction and scope

The primary numerical snapshot is in docs/review_v0.5.1/validation.json. The accompanying reference_files.json records SHA-256 digests of the reference inputs used in the archive. The worker_checks.json file records a new B. rapa Salmon run from FASTQ, a featureCounts run from cached B. rapa alignments and an independent B. napus family extraction. The two B. rapa workers reproduced the count and DE tables from the refits. The B. napus worker reproduced the same membership table. Seven WRKY models disagreed with at least one source metadata field.

For details of the inputs and commands, see scripts/compare/README.md. Records for Tables S7 to S10 are in docs/review_v0.5.2.

From the repository root, run python scripts/build_v05_manuscript_figures.py to rebuild the figures and marked tables from the numerical snapshot. The command python scripts/export_manuscript.py converts both Markdown files to Word and LaTeX. These operations require no connection to a compute server.

To repeat the statistical fits, extract the count-level review package and run python replay_v051.py replay --out results --sensitivity in its directory with the R packages in S4. The output records each DEG count and compares the primary result digests. Source-level reprocessing additionally requires the original public reads, reference resources and external tools. Software packaging tests alone do not validate those computations.
