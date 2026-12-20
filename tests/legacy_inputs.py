"""Frozen, non-biological regression fixtures. Kept out of application builds."""
from __future__ import annotations

import gzip
import random
import re
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd


def generate_synthetic_brassicaceae_demo(demo_dir: Path, seed: int = 2026) -> Dict[str, str]:
    """Generate a tiny, biologically grounded Brassicaceae (Brassica rapa-like) mini RNA-seq dataset.

    Includes:
    - 2 chromosomes (ChrA01, ChrA02), 80 plant genes with realistic 2-exon GFF3 structures
    - Planted upregulated glucosinolate biosynthesis / jasmonate-response genes & downregulated photosynthesis genes
    - 6 paired-end FASTQ.gz samples (3 Control vs 3 MeJA_Treatment)
    - Sample sheet + custom non-model plant GO/KEGG functional annotation table
    """
    rng = random.Random(seed)
    demo_dir.mkdir(parents=True, exist_ok=True)
    fq_dir = demo_dir / "fastq"
    fq_dir.mkdir(exist_ok=True)

    bases = "ACGT"
    chrom_seqs: Dict[str, List[str]] = {"ChrA01": [], "ChrA02": []}
    gff_lines = ["##gff-version 3"]
    annot_rows = [("gene_id", "term_id", "term_name", "ontology")]

    gene_meta: List[Dict[str, object]] = []
    tx_seqs: Dict[str, str] = {}

    # Pathway templates for realistic plant enrichment results
    pathways = [
        ("up", "GO:0019761", "glucosinolate biosynthetic process", "GO_BP", "GSL_"),
        ("up", "GO:0009753", "response to jasmonic acid", "GO_BP", "JAZ_"),
        ("up", "ko00966", "Glucosinolate biosynthesis", "KEGG", "MYB28_"),
        ("down", "GO:0015979", "photosynthesis", "GO_BP", "PSBA_"),
        ("down", "ko00195", "Photosynthesis - antenna proteins", "KEGG", "LHCB_"),
        ("bg", "GO:0006412", "translation", "GO_BP", "RPL_"),
        ("bg", "GO:0005524", "ATP binding", "GO_MF", "KIN_"),
        ("bg", "GO:0005634", "nucleus", "GO_CC", "TF_"),
    ]

    pos_tracker = {"ChrA01": 1, "ChrA02": 1}
    for idx in range(1, 81):
        chrom = "ChrA01" if idx <= 40 else "ChrA02"
        if idx <= 16:
            reg, p_idx = "up", idx % 3
        elif idx <= 30:
            reg, p_idx = "down", 3 + (idx % 2)
        else:
            reg, p_idx = "bg", 5 + (idx % 3)

        _, term_id, term_name, ont, prefix = pathways[p_idx]
        gene_id = f"BraA{idx:04d}_{prefix}{idx:02d}"
        tx_id = f"{gene_id}.1"
        annot_rows.append((gene_id, term_id, term_name, ont))
        if reg == "up" and idx <= 12:
            annot_rows.append((gene_id, "ko00966", "Glucosinolate biosynthesis", "KEGG"))
        if reg == "down" and idx <= 26:
            annot_rows.append((gene_id, "ko00195", "Photosynthesis - antenna proteins", "KEGG"))

        # Intergenic spacer (200 bp) + Exon1 (240 bp) + Intron (80 bp) + Exon2 (240 bp)
        spacer = "".join(rng.choices(bases, k=200))
        exon1 = "".join(rng.choices(bases, k=240))
        intron = "".join(rng.choices(bases, k=80))
        exon2 = "".join(rng.choices(bases, k=240))

        chrom_seqs[chrom].append(spacer)
        pos_tracker[chrom] += len(spacer)
        g_start = pos_tracker[chrom]

        e1_start = g_start
        e1_end = e1_start + len(exon1) - 1
        chrom_seqs[chrom].append(exon1)
        pos_tracker[chrom] = e1_end + 1

        chrom_seqs[chrom].append(intron)
        pos_tracker[chrom] += len(intron)

        e2_start = pos_tracker[chrom]
        e2_end = e2_start + len(exon2) - 1
        chrom_seqs[chrom].append(exon2)
        pos_tracker[chrom] = e2_end + 1
        g_end = e2_end

        gff_lines.append(f"{chrom}\tPhytoFlowDemo\tgene\t{g_start}\t{g_end}\t.\t+\t.\tID={gene_id};Name={gene_id}")
        gff_lines.append(f"{chrom}\tPhytoFlowDemo\tmRNA\t{g_start}\t{g_end}\t.\t+\t.\tID={tx_id};Parent={gene_id}")
        gff_lines.append(f"{chrom}\tPhytoFlowDemo\texon\t{e1_start}\t{e1_end}\t.\t+\t.\tID={tx_id}.exon1;Parent={tx_id}")
        gff_lines.append(f"{chrom}\tPhytoFlowDemo\texon\t{e2_start}\t{e2_end}\t.\t+\t.\tID={tx_id}.exon2;Parent={tx_id}")

        tx_seqs[gene_id] = exon1 + exon2
        gene_meta.append({"gene_id": gene_id, "tx_id": tx_id, "reg": reg, "length": len(exon1) + len(exon2)})

    genome_fa = demo_dir / "brassicaceae_mini.fa"
    with genome_fa.open("w", encoding="utf-8", newline="\n") as fh:
        for chrom, parts in chrom_seqs.items():
            full = "".join(parts)
            fh.write(f">{chrom}\n")
            for i in range(0, len(full), 80):
                fh.write(full[i : i + 80] + "\n")

    gff_file = demo_dir / "brassicaceae_mini.gff3"
    gff_file.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")

    annot_file = demo_dir / "plant_go_kegg.tsv"
    with annot_file.open("w", encoding="utf-8", newline="\n") as fh:
        for row in annot_rows:
            fh.write("\t".join(row) + "\n")

    # Simulate 6 paired-end FASTQ samples (3 Control, 3 Treatment) + exact count table
    samples = [
        ("CK_1", "Control"),
        ("CK_2", "Control"),
        ("CK_3", "Control"),
        ("MeJA_1", "Treatment"),
        ("MeJA_2", "Treatment"),
        ("MeJA_3", "Treatment"),
    ]
    sample_sheet = demo_dir / "sample_sheet.csv"
    counts_dict: Dict[str, List[int]] = {"gene_id": [str(g["gene_id"]) for g in gene_meta]}

    def revcomp(s: str) -> str:
        return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]

    ss_rows = [("sample", "condition", "fastq_1", "fastq_2")]
    np_rng = np.random.default_rng(seed)

    for s_name, cond in samples:
        fq1 = fq_dir / f"{s_name}_1.fastq.gz"
        fq2 = fq_dir / f"{s_name}_2.fastq.gz"
        ss_rows.append((s_name, cond, str(fq1), str(fq2)))
        s_counts: List[int] = []
        read_idx = 0

        with gzip.open(fq1, "wt", encoding="utf-8", newline="\n") as f1, gzip.open(
            fq2, "wt", encoding="utf-8", newline="\n"
        ) as f2:
            for g in gene_meta:
                gid = str(g["gene_id"])
                reg = str(g["reg"])
                seq = tx_seqs[gid]
                base_mu = 25.0
                if reg == "up":
                    mu = base_mu * (5.5 if cond == "Treatment" else 1.0)
                elif reg == "down":
                    mu = base_mu * (0.22 if cond == "Treatment" else 1.2)
                else:
                    mu = base_mu * rng.uniform(0.7, 1.4)
                # Negative binomial overdispersion
                cnt = int(max(1, np_rng.negative_binomial(n=12, p=12.0 / (12.0 + mu))))
                s_counts.append(cnt)
                for _ in range(cnt):
                    read_idx += 1
                    frag_len = 220
                    start = rng.randint(0, max(0, len(seq) - frag_len))
                    frag = seq[start : start + frag_len]
                    r1 = frag[:100]
                    r2 = revcomp(frag[-100:])
                    qual = "I" * len(r1)
                    f1.write(f"@{s_name}_{read_idx}/1\n{r1}\n+\n{qual}\n")
                    f2.write(f"@{s_name}_{read_idx}/2\n{r2}\n+\n{qual}\n")

        counts_dict[s_name] = s_counts

    with sample_sheet.open("w", encoding="utf-8", newline="\n") as fh:
        for row in ss_rows:
            fh.write(",".join(row) + "\n")

    counts_file = demo_dir / "counts_matrix.tsv"
    pd.DataFrame(counts_dict).to_csv(counts_file, sep="\t", index=False)

    return {
        "demo_dir": str(demo_dir),
        "fastq_dir": str(fq_dir),
        "genome_fasta": str(genome_fa),
        "annotation_gff": str(gff_file),
        "sample_sheet": str(sample_sheet),
        "annotation_table": str(annot_file),
        "counts_matrix": str(counts_file),
    }


def generate_synthetic_wrky_demo(demo_dir: Path, seed: int = 2026) -> Dict[str, str]:
    """Generate a realistic 24-member synthetic plant WRKY family demo (with Group I/II/III + tandem pairs + promoters)."""
    rng = random.Random(seed)
    demo_dir.mkdir(parents=True, exist_ok=True)
    aa_to_codon = {
        "A": "GCT", "R": "CGT", "N": "AAT", "D": "GAT", "C": "TGT", "Q": "CAA", "E": "GAA",
        "G": "GGT", "H": "CAT", "I": "ATT", "L": "CTT", "K": "AAA", "M": "ATG", "F": "TTT",
        "P": "CCT", "S": "TCT", "T": "ACT", "W": "TGG", "Y": "TAT", "V": "GTT",
    }
    wrky_c2h2 = "DDGYRWRKYGQKVVKGNPNPRSYYKCTHPGCPVRKHVERASHDPKAVITTYEGKHNHDVP"
    wrky_c2hc = "DDGYRWRKYGQKEILNAKFPRSYFRCTHKYDQGCKATKQVQKQEDDPPMYRITYIGTHTCN"
    cis_pool = ["ACGTGG", "CGTCAT", "TGACGT", "TTGACT", "CAACTG", "CACGTG", "ATTAAT", "CCGAAA"]

    def rand_aa(n: int) -> str:
        return "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=n))

    def mutate_aa(s: str, rate: float = 0.12) -> str:
        # Preserve biologically invariant WRKYGQK core and zinc-finger C/H coordinating residues
        out = list(s)
        protected = set()
        m = re.search(r"WRKYGQK", s)
        if m:
            protected.update(range(m.start(), m.end()))
        for i, ch in enumerate(s):
            if ch in ("C", "H"):
                protected.add(i)
        for i in range(len(out)):
            if i not in protected and rng.random() < rate:
                out[i] = rng.choice("ADEFGIKLMNPQRSTVWY")
        return "".join(out)

    chrom_seqs: Dict[str, List[str]] = {f"Chr{i}": [] for i in range(1, 4)}
    pos_map = {f"Chr{i}": 1 for i in range(1, 4)}
    gff_lines = ["##gff-version 3"]

    for idx in range(1, 25):
        chrom = f"Chr{((idx - 1) // 8) + 1}"
        # Create realistic promoter with planted cis-elements (2000 bp)
        prom_chars = list("".join(rng.choices("ACGT", k=2100)))
        for _ in range(rng.randint(6, 14)):
            el = rng.choice(cis_pool)
            p0 = rng.randint(50, 1950)
            prom_chars[p0 : p0 + len(el)] = list(el)
        prom = "".join(prom_chars)
        chrom_seqs[chrom].append(prom)
        pos_map[chrom] += len(prom)

        # Group I (double WRKY), Group II (single C2H2), Group III (single C2HC)
        if idx <= 6:
            prot = "M" + rand_aa(45) + mutate_aa(wrky_c2h2, 0.08) + rand_aa(50) + mutate_aa(wrky_c2h2, 0.08) + rand_aa(40)
            n_exons = 4
        elif idx <= 16:
            prot = "M" + rand_aa(60) + mutate_aa(wrky_c2h2, 0.10) + rand_aa(65)
            n_exons = 3
        else:
            prot = "M" + rand_aa(55) + mutate_aa(wrky_c2hc, 0.10) + rand_aa(55)
            n_exons = 3

        cds_dna = "".join(aa_to_codon[a] for a in prot) + "TAA"
        gid = f"AT{((idx - 1) // 8) + 1}G{10000 + idx * 110:05d}"
        tid = f"{gid}.1"

        g_start = pos_map[chrom]
        chunk_len = (len(cds_dna) // (3 * n_exons)) * 3
        exon_coords = []
        cursor = 0
        for ex_i in range(n_exons):
            seg = cds_dna[cursor:] if ex_i == n_exons - 1 else cds_dna[cursor : cursor + chunk_len]
            cursor += len(seg)
            es = pos_map[chrom]
            ee = es + len(seg) - 1
            chrom_seqs[chrom].append(seg)
            pos_map[chrom] = ee + 1
            exon_coords.append((es, ee))
            if ex_i < n_exons - 1:
                intron = "".join(rng.choices("ACGT", k=120))
                chrom_seqs[chrom].append(intron)
                pos_map[chrom] += len(intron)
        g_end = exon_coords[-1][1]

        gff_lines.append(f"{chrom}\tPhytoFlowDemo\tgene\t{g_start}\t{g_end}\t.\t+\t.\tID={gid}")
        gff_lines.append(f"{chrom}\tPhytoFlowDemo\tmRNA\t{g_start}\t{g_end}\t.\t+\t.\tID={tid};Parent={gid}")
        for ex_i, (es, ee) in enumerate(exon_coords, start=1):
            gff_lines.append(f"{chrom}\tPhytoFlowDemo\texon\t{es}\t{ee}\t.\t+\t.\tID={tid}.ex{ex_i};Parent={tid}")
            gff_lines.append(f"{chrom}\tPhytoFlowDemo\tCDS\t{es}\t{ee}\t.\t+\t0\tID={tid}.cds{ex_i};Parent={tid}")

    genome_fa = demo_dir / "wrky_demo_genome.fa"
    with genome_fa.open("w", encoding="utf-8", newline="\n") as fh:
        for chrom, parts in chrom_seqs.items():
            full = "".join(parts)
            fh.write(f">{chrom}\n")
            for i in range(0, len(full), 80):
                fh.write(full[i : i + 80] + "\n")

    gff_file = demo_dir / "wrky_demo.gff3"
    gff_file.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")
    return {"genome_fasta": str(genome_fa), "annotation_gff": str(gff_file)}
