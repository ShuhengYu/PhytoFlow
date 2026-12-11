# Stage M2 — PIPELINE Specification (One-Click Plant Gene Family + RNA-seq Linkage)

## 1. End-to-End 7-Step Plant Gene Family Pipeline

```text
Inputs: Genome FASTA + GFF3/GTF + Pfam HMM (.hmm) [+ Optional Seed Proteins FASTA] [+ Optional Linked RNA-seq Job]
        │
        ▼
[Step 1: Genome -> Longest-Isoform Proteome, CDS & 2000 bp Promoters (`extract`)]
  ├─ Normalizes NCBI RefSeq `gene-` prefixes and harmonizes chromosome IDs
  ├─ Respects GFF3 CDS `phase` (0/1/2) & strand (`+`/`-`) -> exact translation
  ├─ Selects longest protein isoform per gene -> `longest_proteins.fa` & `longest_cds.fa`
  └─ Extracts strand-aware upstream 2000 bp promoter sequence per gene
        │
        ▼
[Step 2: Family Member Identification (`identify`)]
  ├─ Remote Mode: `hmmsearch --domtblout -E <evalue>` (+ optional `makeblastdb`/`blastp` intersection)
  ├─ Local Zero-Dep Mode: Native `hmmsearch` if in PATH, else built-in domain signature scanner
  └─ Sorts members by `(chrom, start)` and assigns canonical names (`<Prefix>1..N`)
        │
        ▼
[Step 3: ExPASy ProtParam Physicochemical Properties (`physico`)]
  └─ Computes AA length, MW (kDa), Bjellqvist pI (bisection), Kyte-Doolittle GRAVY, Ikai Aliphatic Index -> Table 1
        │
        ▼
[Step 4: MSA, Phylogeny & Conserved Motifs (`phylo`)]
  ├─ Remote Mode: `mafft --auto --thread <T>` -> `FastTree -lg -gamma` (or `iqtree3 -m MFP -B 1000`)
  ├─ Local Mode: Conserved-anchor alignment + UPGMA Newick builder
  └─ Iterative log-odds PWM conserved motif discovery (8 ungapped motifs, width 12 aa; zero MEME required)
        │
        ▼
[Step 5: Distance-Based Duplication Mode & Nei-Gojobori Ka/Ks (`synteny`)]
  ├─ Identifies nearest paralogous pairs (>= 35% alignment identity) from MSA
  ├─ Classifies Tandem (same chrom, <= 200 kb), Proximal (same chrom, 200 kb–1 Mb), or Dispersed / WGD-candidate (synteny unverified)
  └─ Back-translates protein alignment to codons -> exact Nei-Gojobori (1986) Ka, Ks, Ka/Ks (Jukes-Cantor; returns NaN/Undetermined when Ks=0, saturated p>=0.74, or insufficient sites)
        │
        ▼
[Step 6: Built-in Offline 2000 bp Plant Cis-Regulatory Element Scanner (`cis`)]
  └─ Scans both `+` and `-` strands against 20 curated plant cis-elements across 4 functional categories:
     Hormone (ABRE, CGTCA, TGACG, TCA, TGA, AuxRR-core, P-box, GARE, ERE),
     Stress (MBS, DRE/CRT, LTR, ARE), Defense (W-box, TC-rich, WUN), Light/Dev (G-box, Box-4, TCT, CAT-box)
        │
        ▼
[Step 7: Linked RNA-seq Heatmap & Publication Figures (`expr`)]
  ├─ Pulls compact remote results/ to desktop workspace
  ├─ Resolves linked completed RNA-seq `tpm_matrix.tsv`, `deg_results.tsv`, `sample_groups.json`
  └─ Renders 5 vector SVG+PNG figures (`four_in_one_structure`, `chromosome_map`, `cis_elements_heatmap`,
     `kaks_plot`, `linked_expression_heatmap`), self-contained bilingual `report.html` & `reproducibility_bundle.json`
```

## 2. Standardized Output Artifacts (`results/`)
* `family_members.tsv` — Gene ID, assigned family name, transcript ID, genomic coordinates, domain count, AA length
* `physicochemical_table.tsv` — Ready-to-publish Table 1 (ExPASy ProtParam metrics)
* `phylogeny.nwk` — Standard Newick tree file
* `kaks_pairs.tsv` — Paralogous gene pairs, identity %, distance-based duplication class (Tandem / Proximal / Dispersed / WGD-candidate), $K_a$, $K_s$, $K_a/K_s$ (with `NaN` for saturated/$K_s=0$ pairs), selection verdict
* `cis_elements_summary.tsv` & `cis_elements_hits.tsv` — Promoter element count matrix and exact coordinate hits
* `structure_metadata.json` — Exon/CDS/Domain/Motif coordinates and chromosome lengths
* `plots/*.svg` & `plots/*.png` — All 5 publication figures in vector & 220-DPI raster formats
* `report.html` & `reproducibility_bundle.json` — Offline bilingual interactive report and full provenance snapshot
