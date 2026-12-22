# Brassicaceae · offline worked project

The desktop opens a local, editable analysis of eight Brassicaceae species. No remote service or installed analysis tool is needed to inspect, filter or export it. Opening a project never reruns the upstream analyses. The larger optional research collections have separate permissions.

## Credit and license

Adapted by the PhytoFlow project from these 2026 deposits. The data and derived example inputs are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Credit the authors, link the sources and license, and indicate further changes when reusing them. No endorsement is implied.

- Adekola Oluwatosin Owoyemi, Sierra Sanders, Catherine A. Chaison, Matthew A. Marano & Claudio Casola. [Protein sequences and gene-family clustering behind the Brassicaceae de novo gene catalog](https://doi.org/10.5281/zenodo.24296595). Root HOGs, longest isoforms and the rooted species tree.
- Adekola Oluwatosin Owoyemi, Sierra Sanders, Catherine A. Chaison, Matthew A. Marano & Claudio Casola. [The Brassicaceae de novo gene catalog and the alignments it rests on](https://doi.org/10.5281/zenodo.24765900). Corrected node ages, file version 2.1.
- Adekola Oluwatosin Owoyemi, Sierra Sanders & Claudio Casola. [A 23-way whole-genome alignment of Brassicaceae (21 species and 2 outgroups) built with Progressive Cactus](https://doi.org/10.5281/zenodo.22137464). Independent check of marker numbering against the deposited subset of annotations.

## How to read the example

The root HOG table was restricted to eight taxa. We retained groups with one to seven recorded members in every taxon, sorted by SHA-256 of the UTF-8 HOG identifier and selected the first 1,500 of 11,675 eligible groups. This deliberately excludes incompletely observed families and high-copy tails. Selection affects every fitted rate and count. The example cannot estimate genome-wide turnover or presence/absence. No empty annotation was converted to zero.

The topology was pruned to these taxa. Branch durations from the corrected table were summed across collapsed nodes, with all tips at 0 Ma. The comparison tree retains source substitution lengths on the same pruned topology. It is a consistency check on a single source. There are no posterior intervals or independent clock estimates here. Aethionema arabicum is the outgroup within this sample.

Two single-rate CAFE5 5.1.0 fits use the same time tree. Fit A covers all 1,500 selected families. Fit B uses the 1,175 with at most three copies in each taxon. The displayed gains and losses count families with reconstructed increases or decreases along a branch. No significance calls or family test results are supplied. The two fits share observations. Each contains the counts, changes, clade summary and the first nine lines of its CAFE report.

Twenty-four single-copy trees and eight multi-copy trees were inferred separately from deposited proteins with MAFFT 7.490 and IQ-TREE 2.0.7 (LG+G4, one thread, seed 314159). We took the first eligible groups in the selected order, requiring 100–600 standard amino acids after terminal stop removal, and at most 14 members for a multi-copy group. Single-copy trees use species labels. Multi-copy trees use deposited member IDs and the parent OG. No bootstrap values are inferred from this sample.

## Marker order

The colored tracks show ordered markers. Each color identifies the chromosome of the single Arabidopsis thaliana member in that HOG (At1–At5). Unassignable markers remain uncolored. Axes use one-based ranks within the selected, placeable markers for each named sequence group. These groups include linkage groups and scaffolds. They are not physical chromosome spans or inferred ancestral chromosomes.

The member map reconstructs the builder's order only when all 32 input hashes match the example. We sort within a sequence group by the ordinal part of each sampled ID, checking the group totals and every available anchor. We can place 19,224 of 19,687 members. The 463 without a supported order remain in the denominator. The map includes multiple copies, even when a member does not participate in a pairwise anchor. Select a track to inspect that sequence, or a colored segment to retrieve the bin containing its first rank. This action includes unchanged families and retains the selected branch.

For each taxon we checked the tag patterns against published gene starts in the separate annotation subset. Among 8,141 mapped annotations, 779,016 of 779,031 within-group ordinal comparisons agreed. Fifteen discordances in Arabidopsis thaliana illustrate the limits of this proxy. This check validates a numbering convention, not individual positions for all sampled proteins. See validation.json in the asset for the breakdown.

Pairwise anchors join HOGs with exactly one recorded member in each of the two taxa. Within a sequence-group pair we sort by the left rank, then split on a change in direction or a jump greater than five ranks on either axis. Only runs of at least five anchors are shown. These short runs illustrate marker order. They are not whole-genome synteny calls from WGDI or MCScanX. No Ks, inferred event, p-value or bp length is supplied. A local rank table has the explicit header `chr` and `marker_count` separated by a tab.

## Rebuild

Download the five original files listed in `scripts/build_evolution_atlas.py` from the linked records. Keep the original filenames in a directory called `sources`. Install PhytoFlow and provide the specified external programs on PATH. In a fresh working directory from the repository root run the following commands. The builder checks all five SHA-256 digests, processes sequences locally and writes only the allowlisted plotting inputs, checks and credit into the asset.

```shell
python -m scripts.build_evolution_atlas prepare sources work
python -m scripts.build_evolution_atlas fit sources work
python -m scripts.build_evolution_atlas infer sources work
python -m scripts.build_evolution_atlas bundle sources work
```

Keep raw sequences and job logs outside the application tree. Check outputs and update the two content fingerprints explicitly for a reviewed data revision. Tool builds and floating-point environments can affect fitted results.
