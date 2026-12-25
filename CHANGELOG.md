# Changelog

All notable changes to **PhytoFlow** are documented in this file.

## [v1.0.0]

- Apply a two-tier free-memory check to paired assemblies. The small-input tier covers up to 50 million combined bases. Larger inputs retain the previous budget. Insufficient or unknown capacity blocks execution.
- Select a trusted Rscript executable in the default WSL distribution for batch-adjusted contrasts and WGCNA. Validate the path and permissions locally. Keep local paths out of exported settings.
- Show the native Linux filesystem requirement for MMseqs2 scratch space. Keep WSL mount limitations visible before submission.
- Accept pypdf 6.x for source installs. Preserve independent PDF image and text checks and record the renderer version with each composition.
- Use consistent version metadata across the desktop, package and verification tools. Read the [offline guide](docs/OFFLINE_GUIDE.md) before using a stable workspace.

## [v0.9.5a1] · Internal preview

- Prepare within-species count and presence matrices from assemblies and GFF3 with explicit representative and exclusion audits. Keep [OrthoFinder groups and MMseqs2 clusters](docs/PAN_PREP.md) distinct.
- Check chromosome pairing and coordinates across [two assemblies](docs/SYRI_PAIR.md). Review the resulting candidate events and inclusion settings before a local structural variant analysis.
- Compose [2–16 panels](docs/PANEL_COMPOSER.md) from current single-chart renders or validated SVG. Inspect geometry, warnings and format availability before exporting. Reopen a bundle with input checks or recompose static sources.
- Preserve small vector collections in individual SVG charts. Pin registered bytes through download and native save, including when a chart is evicted during transfer.
- Extend the opt-in empty-profile desktop diagnostic and package checks for the three new workflows. External analysis programs remain separate installations.

## [v0.9.4a2] · Internal preview

- Stream up to 16 GiB of assembly inputs with per-file SHA-256 verification, cancellation and 24 GiB of session storage. [Assembly guide](docs/ASSEMBLY_PIPELINE.md)
- Measure the visible CPU set before any optional pinning. Direct assembly retains its eight-thread ceiling. Offline Bash and Slurm templates support up to 256 threads, shared eggNOG databases and explicit input policies.
- Retain disputed Liftoff models for review while importing verified sequences, QUAST and BUSCO into M1. Audit duplicate gene IDs as conflicts across every copy.
- Add optional local R fits for the batch-adjusted contrast. DESeq2 and limma-voom include a replay kit, version receipts and signed statistics for GSEA. [RNA analysis guide](docs/RNA_ANALYSIS.md)

## [v0.9.4a1] · Development preview

- Evaluate existing assemblies or run small HiFi jobs with hifiasm, QUAST and offline BUSCO. Transfer reference annotations with Liftoff, review low support, missing genes and CDS phase, then import verified outputs into genome assessment. [Assembly guide](docs/ASSEMBLY_PIPELINE.md)
- Generate Bash and Slurm bundles for YaHS, EDTA, BRAKER3 and eggNOG-mapper with input checks and restart records. Generation alone does not run these programs.
- Build locus, microsynteny, haplotype and structural variant projects from local files. Compare miniprot and tblastn evidence side by side. Compute target and reference depth with samtools, bedtools or mosdepth and review unresolved dosage records. [Project guide](docs/LOCUS_PROJECTS.md)
- Run seeded pre-ranked GSEA, send a selected set to the plot studio, inspect additive batch and condition models, and cluster time profiles. [RNA analysis guide](docs/RNA_ANALYSIS.md)
- Add eight input formats and nine tool probes. Bound remote assembly and comparative jobs by the saved thread and load limits and coordinate them with a shared job lock.

## [v0.9.3a2] · Development preview

- Compare resolved alleles of anchored genes. Inspect coding and promoter variation, sequence groups, nucleotide diversity, Tajima’s D and optional trait comparisons. Scan only user-sourced motif definitions.
- Import existing VCF or BED calls against a matching GFF3. Count distinct events, view both breakends, test region enrichment for independently selected panels, and compare accessions with measured expression and explicit genotypes.
- Assemble a reusable project locally, download the displayed SVG or edit the plotted data in Studio. See the [bilingual guide](docs/VARIANTS.md).

## [v0.9.3a1] · Development preview

- Add optional exact and randomized accumulation fits, resampling intervals, PCA, PCoA, content trees, intersection tables and stratified feature and enrichment tests. Report the complete ingroup analysis set.
- Add within-species family analysis, independent expression and dosage shares for named subgenomes, and checks against binary presence data entering copy-number workflows.
- Review candidate absences using translated genomic alignments, annotated CDS evidence and independently sourced interval events. Inspect ordered flanks and candidate rearrangements across assemblies.
- Transfer calculated axes, ordered distances, exclusive patterns and locus views into Studio. Preserve their validators in offline replot bundles. See [input formats and limits](docs/PANGENOME.md).

## [v0.9.2a1] · Development preview

- Open comparative evolution on an interactive species tree with public, credited inputs. Explore supported views and inspect the requirements for the others. Keep marker ranks separate from base-pair coordinates.
- Browse 60 chart types by purpose, choose your own input or a simulated template, and resume the most recent local draft in the current session.
- Organize direct links into three workbenches. Transfer measured counts and outgroups between pan-genome and evolution tools, and keep the selected reference for exact gene-ID matches across family and expression analyses.
- Add an opt-in native window diagnostic and independent archive checks with empty data directories.

## [v0.9.1a1] · Development preview

- Run comparative projects through native tools, WSL or SSH. Review executable identities, logs, commands, input hashes and job failures in Tool Preflight and the job archive.
- Track locus evidence, copy number, independent depth and matched expression. Inspect missing calls, measurement units and per-stratum sample sizes.
- Use one set of input descriptions for format previews, validation and data loading. Inspect all five differential-expression states and lock heatmap rows to a selected intersection.
- Browse 60 chart types in six groups. Edit physical page sizes, type, line weights and categorical colours. Older archives open with their original style settings.
- Build previews locally. The source tree needs no optional plant study pack to process user data.

## [v0.8.0] · Publication styling, vector family reports & WGCNA network handoff · 2026-12-19

- **BioChart publication style studio**: add five journal-oriented presets (`default`, `molecular_plant`, `plant_physiology`, `nar`, `nature_minimal`), legend position & column-count controls, automatic/manual x-axis label rotation, custom HEX color strips, one-click style reset, and full offline ZIP replay round-trip support across all 31 chart templates.
- **Pure-vector gene-family reports**: upgrade gene-family report figures (four-in-one tree/domain/motif/exon-intron structure, chromosome map, 5-category promoter *cis*-element heatmap, integer-tick *Ka*/*Ks* selection plot, and linked expression heatmap) to 300 dpi PNG + pure-vector SVG + PDF with zero embedded rasters.
- **WGCNA → BioChart co-expression network handoff**: add explicit **Visible subgraph → Studio** and configurable **Top N TOM edges → Studio** (30–200 edges) transfers in Research, plus a direct **Plot module co-expression network** shortcut in `FitExplorer` with undirected semantics locked for WGCNA sources and full non-causal provenance notes.
- **Assembly & Evolution native exports**: add opt-in right-extended step curve (`step`) and `N50` vertical reference guide options to `line_area` for assembly continuity handoffs (preserving backwards-compatible defaults), and label CAFE5 branch gain/loss annotations explicitly in Evolution Atlas exports.
- **Integrity & regression hardening**: add comprehensive unit and offline replay regression suites covering BioChart styling, WGCNA network handoff consistency, local expression/paired-profile/resource integrity, and gene-family vector export verification.

## [v0.7.0a4] · From data to research reports · 2026-12-15

- Group tools by question, suggest local file routes, search analysis and chart names, and compare local and SSH capacity.
- Check family presence and copy dosage independently. Trace missing calls to individual loci and preserve outgroups.
- Preview a synthetic WGCNA fit offline. Review module and sample trees, correlations, alternate traits and edge coverage, or preflight and recover a remote fit.
- Explore candidate counts across strict GS and MM cutoffs. Inspect passing genes, export separate test flags, and share aggregate HTML without scripts or sample and gene lists.
- Trace per-sample expression, stratified displays and retained TOM neighbors for a selected gene, with explicit heatmap transfer.
- Reject incomplete heatmap matrices and hidden sample truncation. Label correlation stars by correction method and retain legacy replay semantics. Improve CJK font fallback.
- Compose validated SVG panels, printable reports, portable slides, visual briefs and optional silent recordings. Save local drafts on demand with revision checks and reopen portable books from their data and figures.
- Rehearse each slide, keep short speaking notes separate from full captions, and flag text shortened in silent recordings.
- Exercise new imports and exports in packaged workbench and native desktop checks.

## v0.7.0a3 · WGCNA and linked analyses · Preview

- Fit signed co-expression networks from counts or normalized log data with an optional external R installation. Export portable inputs, script, QC, module membership, adjusted tests, TOM edges and software versions.
- Report fallback powers, edge caps and pre/post-cap degree. Support coverage-first or global edge ranking, including empty graphs.
- Reuse M1 counts, combine a globally adjusted treatment contrast with matching family IDs, and send five result types and module–trait associations to the chart studio.
- Support large plant count tables within explicit row, cell and gene–contrast budgets. Keep the full input behind a short read-only preview.

## v0.7.0a2 · Integrated analyses · Local preview

- Add visible back navigation, per-tab drafts, local memory and disk checks, and links from RNA-seq and family analyses.
- Stream FASTA lengths and base counts, read FAI and annotation summaries, and compare gene content with explicit outgroups and missing calls.
- Queue local family jobs sequentially and combine completed jobs. Run shared-control integer count screens with within-contrast and global BH adjustments.
- Import WGCNA networks and export Gephi tables, SVG views and replayable input archives. External assemblers and WGCNA fitting are separate.

## v0.7.0a1 · Genome evolution · Development preview

- Let GTK finish delivering native file and export replies before closing the last window. Add a controlled close-during-export check and cancel stale dialog probes.
- Keep the Ks smoothing grid and prominence reference independent of the plotted range. Flag possible YN00 ceiling values while preserving the original estimates.
- Export a self-contained Chinese-language report comparing NG86 and YN00 on the same WGDI anchors. Inspect window transitions, missing values, repeated pairs and sensitivity to peak settings.

- Trace named anchors among members of a root HOG, including outgroups, in the Copy numbers view. Count complete one-to-one assignments per comparison before and after block filters and inspect how many use each pair.
- Compare a fixed Ks window across prefixes sorted by anchor count and by a reproducible hash. Inspect overlap, missing medians and all possible proportions when the cutoff splits tied lengths. Follow the last retained block back to the dot plot.
- Compare paired multi-copy gene trees using exact N0 member IDs, including other root HOGs in the same OG. Inspect self Ks and cross-species links separately. Collect the selected OG trees or rebuild protein trees with MAFFT and IQ-TREE 2 in a portable job kit.
- Optionally check SH-aLRT and UFBoot for a declared method on fully linked groups. Keep missing labels separate. Review the alignment and bootstrap diagnostics in tree_qc.tsv before interpreting support.
- Filter by per-taxon copy bounds and audit the coverage of selected controls, including hidden outgroups. Check group counts at an explicit threshold and export the complete selection trail.
- Attach proposed chromosome models to internal nodes. Check symbolic neighbors on input or projected tracks and WGDI color coverage across all taxa, including controls. Inspect the individual spans, supporting blocks and target ranks.
- Record command file hashes without storing executable paths. Check for software changes before reusing a family task. Collect existing results offline.

- Navigate indexed WGDI volumes by focal species and outgroup role. Verify a selected ZIP and every receipt before switching to its dot plot. Track or cancel large imports at checkpoints.
- Inspect families with one copy in each ingroup species and a different count in at least one outgroup. Keep full-matrix filters while viewing only the ingroup.

- Open the bilingual guide to find views for a research question and see which inputs are still needed. Switch tree figures between a compact index and an expanded row for each internal node, with branch changes, node ages and separate event labels.
- Align species-specific self Ks profiles and karyotypes with the time tree. Check each denominator and restrict alternative runs to the same estimator and unit. Expand the figure to pan and zoom while keeping the active view and its filters.
- Inspect the effect of omitting one local outgroup at a time on a fixed branch. Export matched marker draws and paired transitions between window classifications.
- Added 24 linked views. The eight-taxon simulation includes two successive outgroups and 19 views. Additional data enable MCMC diagnostics, dating contrasts, CAFE5 refits, member locations and within-family anchor pairs.
- Link observed N0 members to a chromosome and rank, follow same-family pairs within an event window, and separate pairs without scores from pairs outside the window. Inspect family changes under a second clock and compare family-level BH screens, including sensitivity to reported zeros.
- Project named reference segments with explicit anchor and gap cutoffs. Inspect local support for a boundary on both sides and distinguish a direct span from one with unmapped intervening anchors.
- Estimate and compare ortholog modes using complete loci and matched bootstrap draws. Audit the additional constraints contributed by comparisons between outgroups during marker selection.
- Schedule up to 1,176 comparisons across 48 taxa, collect chosen jobs early or create indexed desktop volumes. Use normalized coordinates for member placement and original job numbers for Ks updates.
- Compare a full CAFE5 run with an ingroup refit using matched edges and family IDs. Verify observed tip counts, inspect direction changes, and export both paired totals and the full union for the selected edge.
- Trace shared reference anchors to self pairs and three mutually linked loci. Choose individual Ks overlays and add restartable WGDI Ks batches after a structural screen.
- Recompute self Ks distributions after omitting each chromosome in turn. Inspect a fixed window, compare valid and missing counts and distinguish lack of coverage from loss of a mode.
- Compare two independently scaled time trees by exact descendant sets. Check both endpoints of a nominated event against the second tree. View a single-file offline HTML review with an English analysis record.
- Select an optional budget for new Ks runs using stable whole-block sampling. Structural coverage retains the complete set of filtered blocks. Audit the fate of each family submitted to CAFE5, with optional range filtering.
- Optional per-locus maximum likelihood trees, IQ-TREE gCF and an independent split audit show which trees are decisive for each internal edge. Inspect aligned branches and colored reference tracks from the same atlas.
- Compare rooted clades and unrooted splits on identical leaf sets, first on the full trees and then on both induced ingroups. Inspect the tips involved in a conflict or a missing resolution. The primary tree retains sole ownership of the dated nodes and family changes.
- Inspect observed counts without a dated tree, link OrthoFinder N0 members to WGDI anchors by taxon and ID, and compare tip counts to the CAFE5 reconstruction before tracing a family across branches.
- Added ksrates trio and consensus tables, a three-point check of supplied ortholog modes, an explicit overlay choice, scope notes printed with figures and an audit of directional P-values for reciprocal blocks.
- Added an optional marker preparation script in multi-species kits. Check single-copy root HOGs, syntenic candidates or their intersection. The panel preserves outgroups and records exclusions, alignment positions and input checksums.
- MCMCTree can run two additional prior-only chains and compare each node to the posterior. Verified PAML node identities map the traces back to their descendant sets. Separate raw time traces and equal-tailed intervals can be exported.
- Added data-only import and standalone replay for genome evolution projects, with input checksums and per-comparison statistics.
- Added WGDI, IQ-TREE 2, CAFE5 and MCMCTree job kits, explicit local and SSH runs, OrthoFinder input checks, recovery history and a multi-species WGDI plan. The analysis programs remain optional external installations.
- Added a separate 0.7 preview workspace. The published 0.6.0a3 downloads remain unchanged.
