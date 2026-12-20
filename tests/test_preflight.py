"""Tests for Plant Pre-flight Validator & GFF3 Auto-Cleaner."""

from __future__ import annotations

import gzip
from pathlib import Path

from phytoflow.core.models import PreflightRequest
from phytoflow.core.preflight import (
    clean_plant_gff_and_extract_transcripts,
    discover_fastq_samples,
    inspect_gff,
    run_preflight,
)


def test_fastq_auto_pairing_and_se_fallback(tmp_path: Path) -> None:
    fq_dir = tmp_path / "fq"
    fq_dir.mkdir()
    for name in ("A_1.fastq.gz", "A_2.fastq.gz", "B_R1_001.fq.gz", "B_R2_001.fq.gz", "C.fastq.gz"):
        with gzip.open(fq_dir / name, "wt", encoding="utf-8") as fh:
            fh.write("@r1\nACGTACGT\n+\nIIIIIIII\n")

    samples, warns = discover_fastq_samples(fq_dir)
    assert not warns
    by_name = {s.sample: s for s in samples}
    assert by_name["A"].layout == "PE"
    assert by_name["B"].layout == "PE"
    assert by_name["C"].layout == "SE"


def test_plant_gff3_dirty_chrom_prefix_and_longest_isoform(tmp_path: Path) -> None:
    genome = tmp_path / "genome.fa"
    genome.write_text(">Chr1\n" + "ACGT" * 25 + "\n", encoding="utf-8")

    # Dirty plant GFF3: lowercase 'chr1', 2 isoforms for gene1, plus an orphan exon
    gff = tmp_path / "dirty.gff3"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tSrc\tgene\t1\t80\t.\t+\t.\tID=G1",
                "chr1\tSrc\tmRNA\t1\t40\t.\t+\t.\tID=G1.1;Parent=G1",
                "chr1\tSrc\texon\t1\t40\t.\t+\t.\tID=e1;Parent=G1.1",
                "chr1\tSrc\tmRNA\t1\t80\t.\t+\t.\tID=G1.2;Parent=G1",
                "chr1\tSrc\texon\t1\t80\t.\t+\t.\tID=e2;Parent=G1.2",
                "chr1\tSrc\texon\t81\t90\t.\t+\t.\tID=orphan_no_parent",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    stats = inspect_gff(gff)
    assert stats["gene_count"] == 1
    assert stats["transcript_count"] == 2
    assert stats["multi_isoform_genes"] == 1
    assert stats["orphan_exons"] == 1

    fq_dir = tmp_path / "fq"
    fq_dir.mkdir()
    with gzip.open(fq_dir / "S1_1.fastq.gz", "wt") as f1, gzip.open(fq_dir / "S1_2.fastq.gz", "wt") as f2:
        f1.write("@r1\nACGTACGT\n+\nIIIIIIII\n")
        f2.write("@r1\nTGCATGCA\n+\nIIIIIIII\n")

    ss = tmp_path / "samples.csv"
    ss.write_text("sample,condition\nS1,Control\nS2,Treatment\n", encoding="utf-8")

    report = run_preflight(
        PreflightRequest(
            mode="local",
            input_type="fastq",
            fastq_dir=str(fq_dir),
            genome_fasta=str(genome),
            annotation_gff=str(gff),
            sample_sheet=str(ss),
            auto_clean_gff=True,
        )
    )
    assert report.ok
    codes = {c.code for c in report.checks}
    assert "CHROM_PREFIX_FIXABLE" in codes
    assert "ISOFORM_AUTOCLEAN" in codes

    cleaned = clean_plant_gff_and_extract_transcripts(genome, gff, tmp_path / "cleaned")
    longest = Path(cleaned["longest_isoforms"]).read_text(encoding="utf-8")
    assert "G1\tG1.2\t80" in longest
    tx_fa = Path(cleaned["transcripts_fa"]).read_text(encoding="utf-8")
    assert ">G1.2 gene=G1" in tx_fa
    cleaned_gff_text = Path(cleaned["cleaned_gff"]).read_text(encoding="utf-8")
    assert "Chr1\tSrc\tgene" in cleaned_gff_text


def test_ncbi_refseq_plant_gene_id_normalization(tmp_path: Path) -> None:
    genome = tmp_path / "tair.fa"
    genome.write_text(">NC_003070.9\n" + "ACGT" * 40 + "\n", encoding="utf-8")
    gff = tmp_path / "tair.gff3"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "NC_003070.9\tRefSeq\tgene\t1\t120\t.\t+\t.\tID=gene-AT1G01010;locus_tag=AT1G01010",
                "NC_003070.9\tRefSeq\tmRNA\t1\t120\t.\t+\t.\tID=rna-NM_099983.2;Parent=gene-AT1G01010;locus_tag=AT1G01010",
                "NC_003070.9\tRefSeq\texon\t1\t60\t.\t+\t.\tID=exon-1;Parent=rna-NM_099983.2;locus_tag=AT1G01010",
                "NC_003070.9\tRefSeq\texon\t81\t120\t.\t+\t.\tID=exon-2;Parent=rna-NM_099983.2;locus_tag=AT1G01010",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    cleaned = clean_plant_gff_and_extract_transcripts(genome, gff, tmp_path / "out")
    tx2g = Path(cleaned["tx2gene"]).read_text(encoding="utf-8")
    assert "rna-NM_099983.2\tAT1G01010" in tx2g


def test_ensembl_gene_colon_prefix_and_partial_contig_mismatch(tmp_path: Path) -> None:
    genome = tmp_path / "bjun.fa"
    genome.write_text(">A01\n" + "ACGT" * 30 + "\n", encoding="utf-8")
    gff = tmp_path / "bjun.gff3"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "A01\tEnsembl\tgene\t1\t90\t.\t+\t.\tID=gene:BjuA00001",
                "A01\tEnsembl\tmRNA\t1\t90\t.\t+\t.\tID=transcript:BjuA00001.1;Parent=gene:BjuA00001",
                "A01\tEnsembl\texon\t1\t90\t.\t+\t.\tID=e1;Parent=transcript:BjuA00001.1",
                "B02\tEnsembl\tgene\t1\t90\t.\t+\t.\tID=gene:BjuB00002",
                "B03\tEnsembl\tgene\t1\t90\t.\t+\t.\tID=gene:BjuB00003",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    cleaned = clean_plant_gff_and_extract_transcripts(genome, gff, tmp_path / "ens_out")
    tx2g = Path(cleaned["tx2gene"]).read_text(encoding="utf-8")
    assert "transcript:BjuA00001.1\tBjuA00001" in tx2g

    fq_dir = tmp_path / "fq"
    fq_dir.mkdir()
    with gzip.open(fq_dir / "S1_S1_L001_R1_001.fastq.gz", "wt") as f1, gzip.open(
        fq_dir / "S1_S1_L001_R2_001.fastq.gz", "wt"
    ) as f2:
        f1.write("@r1\nACGTACGT\n+\nIIIIIIII\n")
        f2.write("@r1\nTGCATGCA\n+\nIIIIIIII\n")

    # 2 of 3 annotated contigs (67% > 50%) missing from FASTA -> blocking CHROM_PARTIAL_MISMATCH error!
    rep = run_preflight(
        PreflightRequest(
            mode="local",
            input_type="fastq",
            fastq_dir=str(fq_dir),
            genome_fasta=str(genome),
            annotation_gff=str(gff),
            auto_clean_gff=True,
        )
    )
    assert not rep.ok
    partial = [c for c in rep.checks if c.code == "CHROM_PARTIAL_MISMATCH"]
    assert len(partial) == 1 and partial[0].severity == "error"
    # Single-lane Illumina file strips _S1_L001 cleanly
    assert rep.detected_samples[0].sample == "S1"


def test_illumina_multilane_fastq_emits_explicit_warning(tmp_path: Path) -> None:
    fq_dir = tmp_path / "multilane"
    fq_dir.mkdir()
    for name in (
        "Col0_S1_L001_R1_001.fastq.gz",
        "Col0_S1_L001_R2_001.fastq.gz",
        "Col0_S1_L002_R1_001.fastq.gz",
        "Col0_S1_L002_R2_001.fastq.gz",
    ):
        with gzip.open(fq_dir / name, "wt", encoding="utf-8") as fh:
            fh.write("@r1\nACGTACGT\n+\nIIIIIIII\n")

    samples, warns = discover_fastq_samples(fq_dir)
    assert len(samples) == 2  # preserves both lane files without overwriting
    assert any("Multi-lane Illumina" in w and "Col0" in w for w in warns)


