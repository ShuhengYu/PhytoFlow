# Comparative plant workflows · 多物种与位点分析

See the [pan-genome and pan-family guide](PANGENOME.md) for accumulation, stratified statistics, within-species inputs, locus review, micro-synteny and subgenome comparisons.

For coding haplotypes, promoter matches, phenotype comparisons and structural variants on an annotated genome, see [Haplotypes, promoters and structural variants](VARIANTS.md).

## Start with a trusted toolchain

Open **Tool Preflight** and choose a backend. Add trusted executable directories in search order, one absolute directory per line. Rerun the scan after any change. A version probe checks visibility and identity. Run a small, known project to check dependencies, numerical output and resource limits before a larger job.

| Backend | Where the programs run | Setup |
| --- | --- | --- |
| native | Operating system running PhytoFlow | Install tools on its PATH or add local binary directories. A Linux executable inside WSL requires the WSL backend on Windows. |
| wsl | Ubuntu-22.04 under Windows | Check `wsl.exe --list --verbose` and `wsl.exe -d Ubuntu-22.04 --exec python3 --version`. Use Linux paths. |
| ssh | Linux host from the selected SSH profile | Verify the host key, account, noninteractive authentication, Python path and allowed threads. Confirm that you can transfer the input to this host. |

WSL and SSH require Python 3.10 or later on the worker. The scan needs no project. A submitted remote job stages the worker and selected inputs in temporary storage. Large jobs also need space for uncompressed working files, intermediate alignments and raw logs. Check the node's job policy before submitting. Each application instance runs one comparative job and can queue one more.

From a source installation, run the same checks in a terminal.

```text
python scripts/check_comparative_tools.py --installation
python scripts/check_comparative_tools.py --backend native --require family
python scripts/check_comparative_tools.py --backend wsl --bin-dir /opt/phytoflow/bin
```

The first command prints a suggested Linux micromamba recipe. Review the package terms and dependency resolution, then run the recipe in a new environment on the chosen worker. The script performs no installation. Enter the actual environment's bin directory and check again. Keep a working environment pinned. For OrthoFinder, check that its launcher preserves the selected PATH for DIAMOND, MCL and FastME. On POSIX the workflow records their calls and rejects an incomplete trace. Other platforms retain the program's native log and label the child calls unverified.

A diagnostic returns 0 if all requested probes passed, 1 if a required tool is missing or unverified, and 2 if the diagnostic job failed. Consult the report ZIP in the indicated output folder. An analysis with missing required tools stops. Repair the environment and resubmit.

## Prepare a project ZIP

For the four locus workflows, [build and check a project from individual files](LOCUS_PROJECTS.md) or upload a ready ZIP. The same guide covers dual tblastn and miniprot calls and measured depth from indexed BAMs.

Use a flat ZIP with UTF-8 `project.json` at its root, tab-separated tables with headers, and the files required for one project. The upload limit is 512 MiB. The archive reader limits expanded entries to 1 GiB in total and 25,000 files. Compressed genomic inputs have additional per-file checks. Remote results also need to fit the transfer limit. Use short, case-insensitively unique taxon codes beginning with an ASCII letter, followed by up to 11 ASCII letters, digits or underscores. Preserve source identifiers and record assembly and annotation versions separately. Supply only data you are allowed to process.

### Joint family analysis

Set `format` to `phytoflow.family/1`. Set `species` to an array of 2–26 assembly objects. The default `cross_species` mode requires at least two species. For a single species select `within_species` and provide distinct accessions. A declared `family_mode` must match the task. Each object needs `code`, `species`, `accession`, `assembly_version` and `annotation_version`. An accession should identify the biological material consistently across related inputs. Include a protein profile named `family.hmm`.

For each code choose one route.

* Use paired `<code>.fna.gz` genomic FASTA and `<code>.gff.gz` GFF3 with matching sequence names and gene, transcript and CDS relationships. The app selects the longest translated isoform with at least 20 residues, breaking ties by transcript ID. Review the transcript audit and warning files under `preprocessing/`. Promoter retrieval uses up to 2,000 upstream bases.
* Supply `<code>.jsonl.gz` with one gene object per line. Each requires `gene_id`, `tx_id`, `protein`, `chrom`, `start`, `end` and `strand` (+ or −). Provide `protein_id`, `cds`, `promoter`, `exon_intervals`, `exon_source` and `cds_intervals` when available. Sequences are uppercase and ungapped. Intervals use pairs of 1-based inclusive genomic coordinates, lower endpoint first. An optional `records_sha256` on the assembly refers to the compressed file.

Member identity combines species, accession, assembly version, annotation version and gene ID. The joint alignment and both trees contain members from all selected taxa. Inspect sequence and independent domain E-values, the member-to-transcript map, structure and promoter coverage, codon eligibility and rejected pairs. Motifs and short promoter matches are hypotheses. Sequence similarity alone does not establish conserved function.

`family_tree` requires HMMER, BLASTP, MAFFT, trimAl, FastTree, IQ-TREE, PAL2NAL and PAML yn00. The full `family` task adds a genome-wide DIAMOND search and MCScanX. For the Ka/Ks summary, check the selected pair limit, shared codons and filtering flags. Only pairs with at least 30 comparable codons and a finite estimate with 0 < Ks < 3 enter the descriptive summary.

### Orthology, divergence dates and count changes

Use `format` = `phytoflow.orthology/1` and a `taxa` object keyed by 3–128 codes. Put source accessions, versions and input hashes in the metadata for each code. The combined `species` task runs all three analyses on their respective declared inputs.

| Task | Required data |
| --- | --- |
| `orthology` | One gzipped protein FASTA per code, named `<code>.faa.gz`, or the complete marker panel below. Protein IDs must be unique per taxon. OrthoFinder uses DIAMOND, MCL and FastME. Inspect unassigned proteins as well as groups. A marker panel supports conclusions about those markers only. |
| `dating` | `orthologs.tsv` with `locus_id`, `code`, `protein_id`, `protein`, `cds`. Supply one matching protein and CDS per locus and taxon. Declare `rooted_tree` as rooted Newick, `time_unit_ma` as millions of years per time unit, and `calibrations` as objects with a pipe-delimited clade of codes, `lower`, `upper` in Ma and a verifiable `source`. Include a root calibration. |
| `expansion` | `counts.tsv` with `family_id` and one complete, nonnegative integer column per code. Resolve unknown counts first. Provide an ultrametric Newick `count_tree` with positive branch durations and its `dated_source` for CAFE5. |

Dating uses MAFFT and PAL2NAL per marker with MCMCTree on the concatenated DNA partition. Inspect the two posterior chains, the optional prior-only comparison, chain lengths, split R-hat, effective sample size and calibration sensitivity. A successful exit alone cannot establish convergence. Check the source of the separate time tree before interpreting branch changes. The count matrix and calibrated marker panel are independent inputs even when run together.

## Copy evidence, dosage and expression

Use the format panel for field definitions, validation and available examples. A verified offline pack is optional. A short input preview illustrates a format. Run the complete project for quantitative analysis.

* Keep genome-wide presence/absence separate from family membership, local annotation, flanking anchors and independent DNA depth. Report observed accessions and callable denominators. Preserve unresolved annotation and conflicting evidence.
* Match depth and expression by `accession`, `locus_id` and `gene_id`. Provide a normalized depth ratio, log2 ratio, or paired target and reference mean depth. Record the reference and ploidy. Use source calls where documented. A baseline and rounding tolerance are needed to infer integer copies from ratios. A relative homoeolog dose depends on the assumed total copy number.
* Keep TPM and CPM separate. Retain biological zeros, missing measurements and untested genes as distinct states. Use raw integer counts with a sample design for count-based differential expression. For multiple biological samples give each a unique sample ID.
* Within each locus, subgenome, generation, tissue, treatment and unit, the dosage analysis averages repeats of a single gene and dose within a line. It excludes ambiguous lines and reports counts. Correlations use observed doses. Rank comparisons use 0, 1, 2 and 3+ copies. Review sample sizes, adjusted probabilities and the underlying observations. The additive and constant curves compare residuals on positive doses. A better fit to a constant is only consistent with compensation. It cannot identify the mechanism.
* Gene Evidence distinguishes up, down, other tested, untested and absent. Review both row-selection rules before interpreting a heatmap next to a network intersection. Lock rows to compare the same genes across panels.

## Keep an audit copy

The comparative result ZIP includes `run.json`, version and file hashes in `manifest.json`, staged inputs, available raw outputs, tool probes, command records and logs. Check completion and warnings before using results. A missing seed means the command did not specify or expose one. Keep the original upload and source checksums as well. A locus export records the input tables, results, parameters and SHA-256 values in its analysis package.

运行与失败日志可能含本机路径、计算节点信息和原始数据。完整审计包应留在本地。分享前单独核对数据授权和敏感字段。工具缺失时请按诊断修复后在原后端重新预检，预检通过后再运行实际项目。
