# Third-Party Software & Licenses

PhytoFlow itself is licensed under the **MIT License** (see `LICENSE`).

When executing bioinformatics pipelines (either via Local Mode or Remote SSH Mode), PhytoFlow orchestrates external open-source scientific tools installed in user-managed or isolated Conda/runtime environments. Users and redistributors should respect each tool's respective license and cite them properly in publications:

| Tool / Library | Role in PhytoFlow | License | Reference / URL |
| :--- | :--- | :--- | :--- |
| **fastp** | FASTQ QC & adapter trimming | MIT | Chen et al., *Bioinformatics* (2018) |
| **Salmon** | Alignment-free transcript quantification | GPLv3 | Patro et al., *Nature Methods* (2017) |
| **Kallisto** | Lightweight pseudoalignment quantification | BSD-2-Clause | Bray et al., *Nature Biotechnology* (2016) |
| **HISAT2** | Splice-aware genome alignment | GPLv3 | Kim et al., *Nature Biotechnology* (2019) |
| **SAMtools** | BAM sorting & indexing | MIT/Expat | Danecek et al., *GigaScience* (2021) |
| **featureCounts (Subread)** | Gene-level read counting | GPLv3 | Liao et al., *Bioinformatics* (2014) |
| **DESeq2** | Differential expression analysis | LGPL (>=3) | Love et al., *Genome Biology* (2014) |
| **edgeR** | Differential expression analysis | GPL (>=2) | Robinson et al., *Bioinformatics* (2010) |
| **HMMER** | Profile HMM search (M2 Gene Family) | BSD-3-Clause | Eddy, *PLoS Comput Biol* (2011) |
| **BLAST+** | Sequence homology search (M2) | Public Domain | Camacho et al., *BMC Bioinformatics* (2009) |
| **MAFFT** | Multiple sequence alignment (M2) | BSD-3-Clause | Katoh & Standley, *Mol Biol Evol* (2013) |
| **IQ-TREE / FastTree** | Phylogenetic tree inference (M2) | GPLv2+ | Minh et al., *Mol Biol Evol* (2020) |
| **MCScanX** | Synteny & collinearity detection (M2) | BSD-style | Wang et al., *Nucleic Acids Res* (2012) |
| **FastAPI / Uvicorn / pywebview** | Desktop runtime & local API | MIT / BSD | Python ecosystem |
