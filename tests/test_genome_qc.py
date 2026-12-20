"""Small hand-checkable boundary tests. The offline plant examples use public data separately."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import random
import re
from zipfile import ZipFile

import pytest
from fastapi.testclient import TestClient

from phytoflow.api.app import create_app
from phytoflow.genome_qc.__main__ import main
from phytoflow.genome_qc.assembly import continuity
from phytoflow.genome_qc.engine import BUNDLE, assess, page, restore
from phytoflow.genome_qc.evidence import busco
from phytoflow.genome_qc.model import Options, check_roles
from phytoflow.research.figure_svg import static_svg


def files(tmp_path, **items):
    result = {}
    for role, text in items.items():
        f = tmp_path / (role + ".txt")
        f.write_bytes(text.encode("utf-8") if isinstance(text, str) else text)
        result[role] = f
    return result


def run(tmp_path, opts=None, **items):
    out = tmp_path / "results"
    out.mkdir()
    data = assess(files(tmp_path, **items), out, opts or Options())
    for name in data["figures"]:
        static_svg((out / (name + ".svg")).read_text("utf8"))
    return data


def rows(tmp_path, key):
    with (tmp_path / "results" / (key + ".tsv")).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def gff(*records):
    return "##gff-version 3\n" + "".join(
        f"{chrom}\ttest\t{kind}\t{a}\t{b}\t.\t{strand}\t{phase}\t{attrs}\n"
        for chrom, kind, a, b, strand, phase, attrs in records
    )


@pytest.mark.parametrize(
    "lengths,target",
    [
        ([50, 25, 20, 5], 100),
        ([8, 8, 6, 3], 63),
        ([1, 1, 1], 2),
        ([], 40),
        ([10**11, 3], 10**12),
    ],
)
def test_integer_thresholds_and_missed_targets(lengths, target):
    c = continuity(lengths, target)
    for points, span in [(c["Nx"], sum(lengths)), (c["NGx"], target)]:
        for x, pair in enumerate(points, 1):
            ordered = sorted(lengths, reverse=True)
            expected = next(
                (
                    (a, i)
                    for i, a in enumerate(ordered, 1)
                    if sum(ordered[:i]) * 100 >= span * x
                ),
                (None, None),
            )
            assert pair == expected
    if lengths:
        assert c["auN_bp"] == round(sum(i * i for i in lengths) / sum(lengths), 3)


def test_streamed_windows_gaps_and_terminal_arrays(tmp_path):
    seq = "CCCTAAA" * 6 + "a" * 56 + "n" * 18 + "G" * 75 + "TTTAGGG" * 5
    assert seq[98:116] == "n" * 18
    body = (
        "\ufeff>chr1 name\r\n"
        + "\r\n".join(seq[i : i + 7] for i in range(0, len(seq), 7))
        + "\r\n>other\nNnRYA\n"
    )
    d = run(
        tmp_path,
        Options(window_bp=100, end_bp=49, expected_bp=500),
        assembly=gzip.compress(body.encode()),
    )
    a = d["assembly"]
    assert a["records"]["count"] == 2 and a["records"]["NG50"] is None
    assert (
        a["gap_count"],
        a["gap_bp"],
        a["N_bp"],
        a["lowercase_acgt_bp"],
        a["other_IUPAC_bp"],
    ) == (1, 18, 20, 56, 2)
    assert a["both_ends"] == 1 and a["terminal_hits"] == 2
    assert [
        (r["max_tandem_units"], r["motif_strand"], r["distance_to_end_bp"])
        for r in rows(tmp_path, "ends")
    ][:2] == [("6", "-", "0"), ("5", "+", "0")]
    assert [(r["start_1"], r["end_1"]) for r in rows(tmp_path, "gaps")] == [
        ("99", "116")
    ]
    assert [int(r["N_bp"]) for r in rows(tmp_path, "windows")] == [2, 16, 0, 2]
    assert (
        sum(int(r["length_bp"]) for r in rows(tmp_path, "fragments"))
        == len(seq) + 5 - 18
    )
    assert a["fragments"]["N50"] == 110


def test_unwrapped_fasta_and_boundary_run(tmp_path):
    n = 2 * 1024**2
    seq = "ACGT" * (n // 4 - 2) + "N" * 45 + "G" * 83
    d = run(tmp_path, Options(window_bp=1024 * 1024), assembly=">long\n" + seq)
    assert d["assembly"]["records"]["span_bp"] == len(seq)
    assert d["assembly"]["gap_count"] == 1
    assert [int(x["length_bp"]) for x in rows(tmp_path, "fragments")] == [n - 8, 83]


@pytest.mark.parametrize("seed", [2, 18, 987])
def test_independent_sequence_and_window_accounting(tmp_path, seed):
    r = random.Random(seed)
    seqs = [
        "".join(
            r.choice(["A", "a", "t", "C", "G", "R", "nnNn", "N" * 19])
            for _ in range(170)
        )
        for i in range(15)
    ]
    s = "".join(f">chr{k}\n{x}\n" for k, x in enumerate(seqs))
    o = Options(window_bp=107, gap_min=7)
    d = run(tmp_path, o, assembly=s)
    a = d["assembly"]
    all_gaps = [len(g) for seq in seqs for g in re.findall("N{7,}", seq.upper())]
    assert a["gap_count"] == len(all_gaps)
    assert a["gap_bp"] == sum(all_gaps)
    chunks = [u for seq in seqs for u in re.split("N{7,}", seq.upper()) if u]
    assert sorted(len(v) for v in chunks) == sorted(
        int(row["length_bp"]) for row in rows(tmp_path, "fragments")
    )
    for row in rows(tmp_path, "windows"):
        seq = seqs[int(row["sequence"][3:])][
            int(row["start_1"]) - 1 : int(row["end_1"])
        ]
        assert int(row["length_bp"]) == len(seq)
        assert int(row["ACGT_bp"]) == sum(c in "ACGT" for c in seq.upper())
        assert int(row["lowercase_ACGT_bp"]) == sum(c in "acgt" for c in seq)


def test_no_false_measurements_from_index_or_only_ns(tmp_path):
    for name, text in [("fai", "chr1\t50\t0\t50\t51\n"), ("ns", ">chr1\n" + "N" * 50)]:
        p = tmp_path / name
        p.mkdir()
        d = run(p, assembly=text)
        assert d["assembly"].get("GC_pct") is None
        assert rows(p, "sequences")[0]["GC_pct"] == ""
        if name == "ns":
            assert not rows(p, "fragments") and d["flags"]["no_fragments"] == 1
        else:
            assert "gaps" not in d["tables"] and "ends" not in d["tables"]
            assert rows(p, "windows")[0]["N_bp"] == ""
        assert "genome" not in d["figures"]


@pytest.mark.parametrize(
    "bad",
    [
        ">chr1\nACGTZ\n",
        ">a\nAAA\n>a\nCCC\n",
        ">empty\n>c\nATA\n",
        "> \nAG\n",
        "x\t0\n",
        "x\t-2\n",
        "a\t1\na\t2\n",
        ">a\nAC\u0000GT\n",
    ],
)
def test_reject_invalid_sequences(tmp_path, bad):
    with pytest.raises(ValueError):
        run(tmp_path, assembly=bad)


@pytest.mark.parametrize(
    "role",
    [
        "functions",
        "centromeres",
        "repeats",
        "depth",
        "agp",
        "assembly_stats",
        "sequence_report",
        "other",
    ],
)
def test_roles_without_required_reference(role):
    with pytest.raises(ValueError):
        check_roles({role, "assembly" if role == "functions" else "annotation"})


# Annotation boundary cases


def test_unordered_multi_parent_isoforms_phase_and_aliases(tmp_path):
    text = gff(
        ("x", "exon", 1, 9, "+", ".", "Parent=t1,t2"),
        ("x", "exon", 20, 25, "+", ".", "Parent=t1"),
        ("x", "CDS", 2, 8, "+", 0, "Parent=t1;protein_id=QP"),
        ("x", "CDS", 20, 24, "+", 2, "Parent=t1;protein_id=QP"),
        ("x", "mRNA", 1, 25, "+", ".", "ID=t1;Parent=g1"),
        ("x", "mRNA", 1, 9, "+", ".", "ID=t2;Parent=g1"),
        ("x", "gene", 1, 25, "+", ".", "ID=g1;Name=alias;gene_biotype=protein_coding"),
        ("x", "gene", 20, 35, "-", ".", "ID=g2;Name=alias"),
        ("x", "gene", 38, 49, "+", ".", "ID=A%2CB"),
        ("x", "tRNA", 40, 45, "+", ".", "ID=t3;Parent=A%2CB"),
        ("x", "exon", 27, 29, "+", ".", "Parent=t1"),
        ("x", "exon", 1, 4, "+", ".", "Parent=gone"),
        ("other", "gene", 1, 100, "+", ".", "ID=outside"),
        ("x", "gene", 49, 51, "+", ".", "ID=long"),
    )
    hits = "ID\tdatabase\tterm\nQP\tGO\tterm1\nQP\tGO\tterm2\ng1\tPFAM\tP\ng2\tGO\tT\nA,B\tPFAM\t-\nalias\tGO\tT\nunknown\tGO\tT"
    d = run(tmp_path, assembly="x\t50", annotation=text, functions=hits)
    n = d["annotation"]
    assert (n["genes"], n["transcripts"], n["gene_union_bp"], n["CDS_union_bp"]) == (
        3,
        3,
        47,
        12,
    )
    assert n["phase_checks"] == 1 and n["excluded_rows"] == 2
    assert n["multi_isoform_genes"] == 1 and n["rna_types"] == {"tRNA": 1}
    genes = rows(tmp_path, "genes")
    assert (
        genes[0]["representative"] == "t1"
        and genes[0]["representative_spliced_bp"] == "15"
    )
    assert genes[2]["gene"] == "A,B" and genes[2]["representative"] == "t3"
    assert n["distributions"]["intron_bp"]["median"] == 10
    assert n["distributions"]["exon_bp"]["n"] == 3
    assert d["functions"]["union"][1:] == [2, 3, 66.666667, 1, 3, 33.333333]
    assert d["functions"]["unmatched_rows"] == 2
    for flag in (
        "outside_parent",
        "unresolved_parent",
        "unknown_sequence",
        "out_of_range",
        "ambiguous_function_id",
        "unknown_function_id",
    ):
        assert d["flags"][flag] == 1
    assert "cds_phase_inconsistent" not in d["flags"]


def test_reverse_phase_and_nested_exons(tmp_path):
    text = gff(
        ("x", "gene", 1, 40, "-", ".", "ID=g"),
        ("x", "mRNA", 1, 40, "-", ".", "ID=t;Parent=g"),
        ("x", "exon", 1, 10, "-", ".", "Parent=t"),
        ("x", "exon", 3, 4, "-", ".", "Parent=t"),
        ("x", "exon", 15, 40, "-", ".", "Parent=t"),
        ("x", "CDS", 5, 10, "-", 1, "Parent=t"),
        ("x", "CDS", 15, 18, "-", 2, "Parent=t"),
        ("x", "CDS", 25, 29, "-", 1, "Parent=t"),
    )
    d = run(tmp_path, annotation=text)
    assert "assembly" not in d and d["annotation"]["CDS_pct"] is None
    assert d["annotation"]["distributions"]["intron_bp"]["mean"] == 4
    assert d["annotation"]["phase_checks"] == 2
    assert "cds_phase_inconsistent" not in d["flags"]
    assert d["flags"]["overlapping_exons"] == 1
    assert rows(tmp_path, "transcripts")[0]["first_phase"] == "1"


def test_gtf_inferred_envelopes_and_eggnog(tmp_path):
    attrs = 'gene_id "g"; transcript_id "tx"; gene_type "protein_coding";'
    text = gff(
        ("ref", "exon", 5, 15, "+", ".", attrs),
        ("ref", "exon", 20, 25, "+", ".", attrs),
        ("ref", "CDS", 9, 14, "+", 0, attrs + ' protein_id "PP";'),
    )
    hits = "## annotation\n#query\tseed_ortholog\tevalue\tGOs\tKEGG_ko\tDescription\nPP\t1234\t1e-12\tGO:1\t-\tprotein"
    d = run(tmp_path, annotation=text, functions=hits)
    n = d["annotation"]
    assert n["format"] == "GTF" and n["inferred"] == {"genes": 1, "transcripts": 1}
    assert n["gene_types"] == {"protein_coding": 1}
    assert n["distributions"]["gene_span_bp"]["median"] == 21
    assert {r[0]: r[1] for r in d["functions"]["sources"]} == {
        "seed_ortholog": 1,
        "GOs": 1,
        "KEGG_ko": 0,
    }
    assert d["functions"]["union"][1:] == [1, 1, 100, 1, 1, 100]


def test_gene_only_and_wide_function_denominators(tmp_path):
    text = gff(
        ("x", "gene", 1, 10, "+", ".", "ID=g1"),
        ("x", "gene", 11, 20, "+", ".", "ID=g2"),
    )
    d = run(
        tmp_path,
        annotation=text,
        functions="gene_id\tDB_A\tDB_B\ng1\tA\t-\ng2\tNA\tb\n",
    )
    assert d["annotation"]["orphan_genes"] == 2
    assert d["functions"]["union"][1:] == [2, 2, 100, None, 0, None]
    assert rows(tmp_path, "genes")[0]["representative"] == ""


def test_trans_spliced_segments_do_not_create_artificial_introns(tmp_path):
    attrs = "ID=G;exception=trans-splicing"
    text = gff(
        ("mt", "gene", 1, 10, "+", ".", attrs),
        ("mt", "gene", 40, 60, "-", ".", attrs),
        ("mt", "mRNA", 80, 10, "+", ".", "ID=T;Parent=G;exception=trans-splicing"),
        ("mt", "exon", 1, 9, "+", ".", "Parent=T"),
    )
    d = run(tmp_path, assembly="mt\t100", annotation=text)
    assert d["annotation"]["gene_union_bp"] == 31
    assert d["annotation"]["genes"] == 1 and d["annotation"]["transcripts"] == 0
    assert d["flags"] == {"trans_splicing_excluded": 1, "trans_splicing_children": 1}
    assert len(rows(tmp_path, "discontinuous_genes")) == 2


@pytest.mark.parametrize(
    "text",
    [
        "bad\tlength",
        "x\tt\tgene\t15\t4\t.\t+\t.\tID=g",
        "x\tt\tgene\t0\t4\t.\t+\t.\tID=g",
        "x\tt\tgene\t1\t5\t.\t+\t.\tName=gene",
        "X\tt\tgene\t1\t5\t.\t+\t.\tID=g",
    ],
)
def test_reject_malformed_or_completely_unmatched_annotation(tmp_path, text):
    with pytest.raises(ValueError):
        run(tmp_path, assembly="x\t200", annotation=text)


# Tracks and reference reports


def test_repeat_unions_sparse_depth_and_regions(tmp_path):
    d = run(
        tmp_path,
        Options(window_bp=100),
        assembly=">1\n" + "ACGT" * 50 + "\n>2\nAAAA\n",
        depth="1\t0\t50\t0\n1\t50\t150\t4\n1\t160\t185\t20\n",
        repeats="1\t0\t90\tLTR\n1\t75\t120\tLTR\n1\t30\t70\tLINE\n1\t190\t200\tLINE",
        centromeres="1\t50\t110\n",
    )
    assert d["repeats"]["bp"] == 130
    assert d["repeats"]["top"][0][:3] == ["LTR", 2, 120]
    assert d["repeats"]["classes"] == 2
    assert d["depth"]["observed_bp"] == 175
    assert d["depth"]["mean_x"] == round(900 / 175, 5)
    assert d["depth"]["ge4x_pct"] == round(12500 / 175, 6)
    assert d["depth"]["ge10x_pct"] == round(2500 / 175, 6)
    assert d["flags"] == {"sparse_depth": 1}
    assert rows(tmp_path, "depth")[1]["mean_x"] == ""
    assert rows(tmp_path, "candidate_centromeres")[0]["start_1"] == "51"
    assert [float(r["repeats_pct"]) for r in rows(tmp_path, "windows")] == [100, 30, 0]
    assert d["tracks"][0]["bands"][1][6] == round(700 / 75, 3)
    assert d["gc_depth"]["values"] == [[50, 2], [50, round(700 / 75, 3)]]
    assert "gc_depth" in d["figures"]


@pytest.mark.parametrize(
    "role,value",
    [
        ("depth", "a\t1\t2\tNaN"),
        ("depth", "a\t0\t5\t1\na\t4\t6\t4"),
        ("depth", "a\t5\t10\t0\na\t0\t1\t1"),
        ("depth", "a\t0\t1\t-2"),
        ("depth", "a\t0\t101\t0"),
        ("depth", "b\t0\t100\t3"),
        ("centromeres", "a\t0\t0"),
        ("repeats", "a\t0\t99"),
        ("repeats", "a\t0\t99\tALL (union)"),
        ("repeats", "track name=Rpt"),
    ],
)
def test_bad_tracks(tmp_path, role, value):
    with pytest.raises(ValueError):
        run(tmp_path, assembly="a\t100", **{role: value})


AGP = "a\t1\t10\t1\tW\tC\t1\t10\t+\na\t11\t20\t2\tN\t10\tscaffold\tyes\tpaired-ends\na\t21\t30\t3\tW\tC\t11\t20\t-\n"
ROLES = "# Sequence-Name\tSequence-Role\tAssigned-Molecule\tAssigned-Molecule-Location/Type\tGenBank-Accn\tRelationship\tRefSeq-Accn\tAssembly-Unit\tSequence-Length\tUCSC-style-name\n"
ROLES += "A\tassembled-molecule\t1\tChromosome\tAB\t=\ta\tPrimary Assembly\t30\tchr1\n"
ROLES += "M\tassembled-molecule\tMT\tMitochondrion\tAM\t=\tx\tnon-nuclear\t10\tchrMT\n"
ROLES += "Other\tunplaced-scaffold\tna\tna\tna\t=\tna\tPrimary Assembly\t10\tna\n"
STATS = "\n".join(
    "all\tall\tall\tall\t" + key + "\t" + str(v)
    for key, v in [
        ("total-length", 40),
        ("scaffold-count", 2),
        ("contig-count", 4),
        ("scaffold-N50", 30),
        ("total-gap-length", 10),
        ("unspanned-gaps", 1),
        ("spanned-gaps", 0),
        ("component-count", 2),
        ("gc-perc", 44.3),
    ]
)


def test_roles_agp_and_ncbi_stats(tmp_path):
    d = run(
        tmp_path,
        assembly=">a\n" + "C" * 10 + "N" * 10 + "C" * 10 + "\n>chrMT\n" + "A" * 10,
        sequence_report=ROLES,
        agp=AGP + "chrMT\t1\t10\t1\tW\tD\t1\t10\t+\n",
        assembly_stats=STATS,
    )
    assert d["agp"]["components"] == 2 and d["agp"]["placements"] == 3
    assert d["agp"]["gap_overlap_bp"] == 10
    assert d["agp"]["gap_types"] == {"scaffold": 1}
    assert d["sequence_roles"]["unused_rows"] == 1
    assert [g[:4] for g in d["sequence_roles"]["groups"]] == [
        ["chromosome", 1, 30, 75],
        ["non_nuclear", 1, 10, 25],
    ]
    assert d["assembly_comparison"]["matched"] == 6
    assert d["assembly_comparison"]["review"] == [["contig-count", 4, 3, "review"]]
    assert d["flags"] == {"ncbi_difference": 1}


def test_agp_gaps_are_independent_of_n_runs(tmp_path):
    d = run(tmp_path, assembly=">a\n" + "C" * 5 + "N" * 12 + "C" * 13, agp=AGP)
    assert d["agp"]["gap_bp"] == 10
    assert d["agp"]["gap_overlap_bp"] == 7
    assert d["agp"]["within_component_N_run_bp"] == 5
    assert d["flags"] == {"agp_gap_not_covered": 1}


def test_fai_has_no_gap_overlap_or_contig_comparison(tmp_path):
    d = run(
        tmp_path,
        assembly="a\t30\nz\t10",
        sequence_report=ROLES,
        agp=AGP,
        assembly_stats=STATS,
    )
    assert d["agp"]["gap_overlap_bp"] is None
    assert d["flags"] == {"missing_sequence_role": 1}
    assert d["assembly_comparison"]["matched"] == 3
    assert all(
        r["status"] == "reference_only"
        for r in rows(tmp_path, "assembly_comparison")
        if "contig" in r["metric"]
    )


@pytest.mark.parametrize(
    "role,value",
    [
        ("agp", AGP.replace("\t21\t", "\t22\t")),
        ("agp", AGP.replace("\tN\t", "\tU\t")),
        ("agp", AGP.replace("\t3\tW", "\t4\tW")),
        ("agp", AGP.splitlines()[0]),
        ("sequence_report", ROLES.replace("\t30\t", "\t31\t")),
        ("sequence_report", ROLES + ROLES),
        ("assembly_stats", STATS + STATS),
        ("assembly_stats", "unit\tother\tall\tall\ttotal-length\t30"),
    ],
)
def test_invalid_reference_reports(tmp_path, role, value):
    with pytest.raises(ValueError):
        run(tmp_path, assembly="a\t30", **{role: value})


BC = "# The lineage dataset is: land_plants_odb10 (x)\n# BUSCO was run in mode: genome\n C:97.3%[S:90.2%,D:7.1%],F:1.1%,M:1.6%,n:1000\n"
BCJ = json.dumps(
    {
        "parameters": {"lineage_dataset": "db/land_plants_odb10", "mode": "proteins"},
        "results": {
            "Complete percentage": 95,
            "Single copy percentage": 85,
            "Duplicated percentage": 10,
            "Fragmented percentage": 2,
            "Missing percentage": 3,
            "n_markers": 1000,
            "n_busco": 1000,
        },
    }
)


def test_existing_evidence_imports(tmp_path):
    d = run(
        tmp_path,
        assembly="a\t400\n",
        busco_genome=BC,
        busco_genes=gzip.compress(BCJ.encode()),
        merqury="a 4 100 40 0.0001\nb 0 101 inf 0\n",
        quast="Assembly\tA\tB\n# contigs\t3\t4\nN50\t20\t-\nGC (%)\t44.2\t51.8",
        lai="Chr\tStart\tEnd\tIntact\tTotal\traw_LAI\tLAI\nwhole_genome\t1\t400\t1.5%\t5%\t30\t26.4\na\t90\t300\t-\t-\tNA\tNA",
    )
    e = d["external"]
    assert e["gene_minus_genome_pp"] == -2.3
    assert e["lai"][-2:] == [30, 26.4]
    assert e["merqury"][-1][-2:] == [None, 0]
    assert len(e["quast"]) == 5
    assert len(rows(tmp_path, "busco")) == 2
    assert not d["flags"]


def test_unmatched_external_inputs(tmp_path):
    d = run(
        tmp_path,
        assembly="a\t400\n",
        busco_genome=BC,
        busco_genes=BCJ.replace("1000", "1100"),
        lai="whole_genome\t1\t200\t0\t0\t0\t0",
    )
    assert "gene_minus_genome_pp" not in d["external"]
    assert d["flags"] == {"lai_length_mismatch": 1, "incomparable_busco": 1}


@pytest.mark.parametrize(
    "bad",
    [
        BC + BC,
        BC.replace("97.3", "93.2"),
        BC.replace("1000", "0"),
        BCJ,
        BCJ.replace("proteins", "genome").replace("1000", "1001", 1),
        "{}",
    ],
)
def test_inconsistent_completeness(bad):
    with pytest.raises(ValueError):
        busco(bad, "genome")


@pytest.mark.parametrize(
    "role,value",
    [
        ("merqury", "a 2 1 20 0.01"),
        ("merqury", "a 2 10 Inf 0.01"),
        ("lai", "x 1 10 0 2.1 3 2"),
        ("quast", "Assembly\tX\tX\nN50\t1\t2"),
        ("quast", "Assembly\tX\nGC (%)\t101"),
    ],
)
def test_invalid_external_tools(tmp_path, role, value):
    with pytest.raises(ValueError):
        run(tmp_path, assembly="a\t30", **{role: value})


# Snapshot, CLI and local API contracts


@pytest.mark.parametrize(
    "fields",
    [
        {"gap_min": 0},
        {"expected_bp": 1.2},
        {"end_bp": 2},
        {"min_units": 1},
        {"min_units": True},
        {"motif": "[AG]T"},
        {"window_bp": 0},
        {"label": "bad\nheader"},
        {"source": "x" * 1025},
        {"unknown": True},
    ],
)
def test_options(fields):
    with pytest.raises(ValueError):
        Options(**fields)


def test_reproducible_export_and_literal_search(tmp_path):
    source = ">a\n" + "GC" * 231 + "\n>a2\n" + "TG" * 200 + "\n>+3\nA\n>r(8)\nC"
    opts = Options(window_bp=100, source="field trial <x>", label="<i>plant</i>")
    d = run(tmp_path, opts, assembly=source)
    out = tmp_path / "results"
    assert b"&lt;i&gt;plant&lt;/i&gt;" in (out / "report.html").read_bytes()
    assert rows(tmp_path, "sequences")[2]["sequence"] == "'+3"
    assert [r[0] for r in page(out, d, "sequences", "(", 0)["rows"]] == ["r(8)"]
    assert [r[0] for r in page(out, d, "windows", "", 0, sequence="+3")["rows"]] == [
        "'+3"
    ]
    assert [
        v[1:3]
        for v in page(out, d, "windows", "", 0, sequence="a", start=100, end=101)[
            "rows"
        ]
    ] == [["1", "100"], ["101", "200"]]
    assert page(out, d, "windows", "", 0, limit=3, sequence="a")["more"]
    assert len(page(out, d, "windows", "", 3, limit=3, sequence="a")["rows"]) == 2
    for kw in [
        {"start": 1},
        {"sequence": "a", "end": 5},
        {"sequence": "a", "start": 15, "end": 13},
    ]:
        with pytest.raises(ValueError):
            page(out, d, "windows", "", 0, **kw)
    with pytest.raises(ValueError):
        page(out, d, "nx", "", 0, sequence="a")
    with pytest.raises(ValueError):
        page(out, d, "../other", "", 0)
    again = tmp_path / "again"
    again.mkdir()
    run(again, opts, assembly=source)
    assert (out / BUNDLE).read_bytes() == (again / "results" / BUNDLE).read_bytes()
    with ZipFile(out / BUNDLE) as z:
        assert "assembly.txt" not in z.namelist()
        assert all(str(tmp_path).encode() not in z.read(f) for f in z.namelist())
    check = tmp_path / "checked"
    check.mkdir()
    opened = restore(out / BUNDLE, check)
    assert opened == json.loads((out / "summary.json").read_bytes())
    assert not (check / "report.html").exists()


def test_restore_shape_hash_and_member_validation(tmp_path):
    run(tmp_path, assembly=">chr1\nCGATAGCAT\n")
    with ZipFile(tmp_path / "results" / BUNDLE) as z:
        original = {name: z.read(name) for name in z.namelist()}
    for kind in [
        "bytes",
        "member",
        "header",
        "coverage",
        "labels",
        "track",
        "count",
        "options",
        "absent",
        "version",
        "table",
        "svg",
    ]:
        d = original.copy()
        meta = json.loads(d["summary.json"])
        if kind == "bytes":
            d["sequences.tsv"] += b"\n"
        if kind == "member":
            d["../other.txt"] = b""
        if kind == "header":
            meta["tables"]["sequences"]["columns"][1] = None
        if kind == "coverage":
            meta["functions"] = {"union": None}
        if kind == "labels":
            meta["flags"] = {"x": -1}
        if kind == "track":
            meta["tracks"][0]["bands"][0][3] = "incorrect"
        if kind == "count":
            meta["tables"]["flags"]["rows"] = 1
        if kind == "options":
            d["options.json"] = b"{}"
        if kind == "absent":
            del d["options.json"]
        if kind == "version":
            del meta["version"]
        if kind == "table":
            d["sequences.tsv"] = d["sequences.tsv"].replace(b"chr1", b"other")
        if kind == "svg":
            d["sequences.svg"] = b"not an SVG"
        if kind != "bytes":
            d["summary.json"] = json.dumps(meta).encode()
            manifest = json.loads(d.pop("manifest.json"))
            manifest["sha256"] = {
                k: hashlib.sha256(v).hexdigest() for k, v in d.items()
            }
            d["manifest.json"] = json.dumps(manifest).encode()
        archive = tmp_path / (kind + ".zip")
        with ZipFile(archive, "w") as z:
            for key, value in d.items():
                z.writestr(key, value)
        out = tmp_path / kind
        out.mkdir()
        with pytest.raises(ValueError):
            restore(archive, out)
    assert not (tmp_path / "other.txt").exists()


def test_cli_and_options_replay(tmp_path, capsys):
    f = files(tmp_path, assembly=">x\nACGT\n")["assembly"]
    dest = tmp_path / "out"
    assert main(["--assembly", str(f), "--out", str(dest), "--quiet"]) == 0
    receipt = json.loads(capsys.readouterr().out)
    assert receipt["status"] == "assessed"
    assert (
        receipt["inputs"]["assembly"]["sha256"]
        == hashlib.sha256(f.read_bytes()).hexdigest()
    )
    assert main(["--verify", str(dest / BUNDLE)]) == 0
    assert json.loads(capsys.readouterr().out)["status"] == "verified"
    second = tmp_path / "second"
    assert (
        main(
            [
                "--assembly",
                str(f),
                "--options",
                str(dest / "options.json"),
                "--out",
                str(second),
            ]
        )
        == 0
    )
    assert (dest / BUNDLE).read_bytes() == (second / BUNDLE).read_bytes()
    assert main(["--assembly", str(f), "--out", str(second)]) == 2
    assert main(["--verify", str(dest / BUNDLE), "--out", str(second)]) == 2
    assert (
        main(["--reference", "--assembly", str(f), "--out", str(tmp_path / "lost")])
        == 2
    )
    assert main(["--assembly", str(f)]) == 2


def test_cancelled_during_analysis(tmp_path):
    out = tmp_path / "out"
    out.mkdir()

    def progress(stage, n):
        if stage == "tables":
            raise ValueError("Cancelled")

    with pytest.raises(ValueError, match="Cancelled"):
        assess(
            files(tmp_path, assembly=">chr1\nCAGT"), out, Options(), progress=progress
        )
    assert not (out / BUNDLE).exists()


@pytest.fixture
def qc_client(tmp_path):
    with TestClient(create_app(tmp_path / "api", api_token="test-token")) as client:
        yield client


ROOT = "/api/genome-qc/"
SESSION = {"X-PhytoFlow-Token": "test-token"}


def upload(client, key, partlist, content, **opts):
    header = json.dumps(
        {
            "options": opts,
            "files": [
                {"role": role, "name": name, "size": size}
                for role, name, size in partlist
            ],
        },
        ensure_ascii=False,
    ).encode()
    return client.post(
        ROOT + key,
        params={"header": len(header)},
        content=header + content,
        headers=SESSION,
    )


def test_local_api_end_to_end(qc_client):
    c = qc_client
    path = ROOT + "a" * 32
    assert c.get(path + "/status").status_code == 401
    assert c.post(path + "?header=3", content=b"abc").status_code == 401
    source = gzip.compress((">x\n" + "ATGC" * 99).encode())
    annotation = gff(("x", "gene", 101, 199, "+", ".", "ID=G")).encode()
    parts = [
        ("assembly", "序列.fa.gz", len(source)),
        ("annotation", "x.gff3", len(annotation)),
    ]
    r = upload(c, "a" * 32, parts, source + annotation, label="研究一", window_bp=100)
    assert r.status_code == 200
    assert (
        not r.json()["snapshot"] and r.json()["result"]["options"]["label"] == "研究一"
    )
    assert c.get(path + "/status", headers=SESSION).json()["stage"] == "ready"
    assert (
        c.get(
            path + "/table/genes?sequence=x&start=150&end=170", headers=SESSION
        ).json()["rows"][0][0]
        == "G"
    )
    assert (
        c.get(
            path + "/table/genes?sequence=x&start=200&end=230", headers=SESSION
        ).json()["rows"]
        == []
    )
    assert c.get(path + "/table/unknown", headers=SESSION).status_code == 422
    assert c.get(path + "/asset/no.tsv", headers=SESSION).status_code == 404
    for name in ["genes.tsv", "report.html", "sequences.svg", BUNDLE]:
        r = c.get(path + "/asset/" + name, headers=SESSION)
        assert r.status_code == 200 and r.headers["Cache-Control"] == "no-store"
        assert "attachment" in r.headers["Content-Disposition"]
    snapshot = r.content
    assert upload(
        c, "b" * 32, [("snapshot", "result.zip", len(snapshot))], snapshot
    ).json()["snapshot"]
    newer = ROOT + "b" * 32
    assert c.get(newer + "/asset/report.html", headers=SESSION).status_code == 404
    assert c.get(newer + "/asset/sequences.svg", headers=SESSION).status_code == 200
    assert c.get(newer + "/asset/" + BUNDLE, headers=SESSION).status_code == 404
    assert upload(c, "c" * 32, [("assembly", "wrong", 4)], b"xxxx").status_code == 422
    assert c.get(newer + "/table/genes", headers=SESSION).status_code == 200
    assert c.delete(newer, headers=SESSION).json() == {"released": True}
    assert c.get(newer + "/status", headers=SESSION).status_code == 404


def test_invalid_transfers_release_slots(qc_client):
    c = qc_client
    key = "d" * 32
    badgzip = gzip.compress(b">x\nCGAA")[:-3]
    for parts, body in [
        ([("assembly", "bad", 9)], b"abcd"),
        ([("assembly", "small", 1)], b"abc"),
        ([("assembly", "../bad", 4)], b"aaaa"),
        ([("assembly", "one", 2), ("assembly", "two", 2)], b"aaaa"),
        ([("other", "unknown", 4)], b"aaaa"),
        ([("assembly", "bad.gz", len(badgzip))], badgzip),
        ([("snapshot", "bad.zip", 4)], b"abcd"),
    ]:
        assert upload(c, key, parts, body).status_code == 422
        assert c.get(ROOT + key + "/status", headers=SESSION).status_code == 404
    assert upload(c, "bad-key", [("assembly", "s", 4)], b">a\nC").status_code == 422
    assert upload(c, key, [("assembly", "s", 4)], b">a\nC").status_code == 200
    assert upload(c, key, [("assembly", "s", 4)], b">b\nA").status_code == 429


def test_comparison_uses_exact_counts_and_genome_scores(tmp_path):
    from phytoflow.research.genomes import assembly
    from phytoflow.research.tables import Inputs, Report

    opts = Options(label="reference", source="source of study")
    d = run(
        tmp_path,
        opts,
        assembly=">ref\nAGGNN\n>extra\nA",
        annotation=gff(("ref", "gene", 1, 3, "+", ".", "ID=g")),
        functions="ID\tGO\ng\tGO:A",
        busco_genome=BC,
        busco_genes=BCJ,
        merqury="ref 2 100 30 .001",
        lai="whole_genome 1 6 50 75 40 31",
    )
    out = tmp_path / "results"
    query = Inputs(
        primary=(out / "comparison_lengths.tsv").read_text("utf8"),
        secondary=(out / "comparison_qc.tsv").read_text("utf8"),
    )
    preview = assembly(query, Report())
    row = dict(zip(preview["columns"], preview["rows"][0]))
    assert [
        row[k]
        for k in (
            "assembly",
            "N50",
            "span_bp",
            "GC_pct",
            "N_bp",
            "genes",
            "annotated",
            "BUSCO_C",
            "BUSCO_D",
            "QV",
            "LAI",
        )
    ] == ["reference", 5, 6, 50, 2, 1, 1, 97.3, 7.1, 30, 31]
    source = preview["selection"]["sources"]["reference"]
    assert (
        source["source"] == opts.source
        and source["assembly_sha256"] == d["inputs"]["assembly"]["sha256"]
    )
    assert source["BUSCO_n"] == 1000 and source["BUSCO_lineage"] == "land_plants_odb10"
    query.secondary = query.secondary.replace(source["assembly_sha256"], "wrong hash")
    with pytest.raises(ValueError):
        assembly(query, Report())


def test_comparison_unknowns_are_blank(tmp_path):
    run(
        tmp_path,
        assembly="a\t30",
        busco_genes=BCJ,
        merqury="a 2 100 40 0.0001\nb 0 101 inf 0",
        lai="whole_genome 1 600 1.5% 5% 30 26.4",
    )
    r = rows(tmp_path, "comparison_qc")[0]
    assert all(
        r[k] == ""
        for k in ("genes", "annotated", "QV", "BUSCO_C", "BUSCO_D", "BUSCO_n", "LAI")
    )
    assert all(
        rows(tmp_path, "comparison_lengths")[0][k] == ""
        for k in ("GC_bp", "ACGT_bp", "N_bp")
    )


@pytest.mark.parametrize("strand", ["+", "-"])
def test_split_codon_both_strands_and_shared_junctions(tmp_path, strand):
    # Three CDS segments with the start and stop crossing the two exon junctions.
    s = "A" + "GTATAG" + "TGGCTT" + "GCATAG" + "AA"
    spans = [(1, 1, 0), (8, 13, 2), (20, 21, 2)]
    if strand == "-":
        s = s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        spans = [(22 - b, 22 - a, phase) for a, b, phase in spans]
    items = [
        ("x", "gene", 1, len(s), strand, ".", "ID=G"),
        ("x", "mRNA", 1, len(s), strand, ".", "ID=T;Parent=G"),
        ("x", "mRNA", 1, len(s), strand, ".", "ID=U;Parent=G"),
    ]
    for a, b, phase in spans:
        items.extend(
            [
                ("x", "exon", a, b, strand, ".", "Parent=T,U"),
                ("x", "CDS", a, b, strand, phase, "Parent=T"),
            ]
        )
    d = run(tmp_path, assembly=">z\nNnn\n>x\n" + s.lower(), annotation=gff(*items))
    assert d["boundaries"] == {
        "junction": {"GT-AG": 1, "GC-AG": 1},
        "CDS_status": {"checked": 1},
        "initial": {"ATG": 1},
        "terminal": {"standard_stop": 1},
    }
    assert [row["transcripts"] for row in rows(tmp_path, "junctions")] == ["2", "2"]
    assert "boundaries" in d["figures"]
    assert rows(tmp_path, "cds_boundaries")[0]["strand"] == strand
    assert d["annotation"]["distributions"]["intron_bp"]["n"] == 4
    assert not d["flags"]


@pytest.mark.parametrize(
    "signal,label",
    [
        ("ATCCAC", "AT-AC"),
        ("AACCAT", "other"),
        ("GTNAAG", "GT-AG"),
        ("NTCAAG", "ambiguous"),
        ("GTA", "short"),
    ],
)
def test_only_boundary_nucleotides_are_classified(tmp_path, signal, label):
    seq = "NAG" + signal + "TAG"
    a = len(seq)
    text = gff(
        ("x", "gene", 1, a, "+", ".", "ID=G"),
        ("x", "mRNA", 1, a, "+", ".", "ID=T;Parent=G"),
        ("x", "exon", 1, 3, "+", ".", "Parent=T"),
        ("x", "exon", a - 2, a, "+", ".", "Parent=T"),
        ("x", "CDS", 1, 3, "+", 0, "Parent=T"),
        ("x", "CDS", a - 2, a, "+", 0, "Parent=T"),
    )
    d = run(tmp_path, assembly=">x\n" + seq, annotation=text)
    assert d["boundaries"]["junction"] == {label: 1}
    assert d["boundaries"]["initial"] == {"ambiguous": 1}
    assert d["boundaries"]["terminal"] == {"standard_stop": 1}


@pytest.mark.parametrize("fasta,enabled", [("x\t6", True), (">x\nATGTGA", False)])
def test_boundary_opt_out_or_length_only(tmp_path, fasta, enabled):
    text = gff(
        ("x", "gene", 1, 6, "+", ".", "ID=G"),
        ("x", "mRNA", 1, 6, "+", ".", "ID=T;Parent=G"),
        ("x", "CDS", 1, 6, "+", 0, "Parent=T"),
    )
    d = run(tmp_path, Options(boundaries=enabled), assembly=fasta, annotation=text)
    assert "boundaries" not in d and "cds_boundaries" not in d["tables"]


def test_unchecked_ends_are_not_called_as_absent(tmp_path):
    x = gff(
        ("x", "gene", 1, 12, "+", ".", "ID=g"),
        ("x", "mRNA", 1, 12, "+", ".", "ID=t;Parent=g"),
        ("x", "CDS", 1, 5, "+", 0, "Parent=t"),
        ("x", "CDS", 9, 12, "+", 2, "Parent=t"),
    )
    d = run(tmp_path, assembly=">x\nATGACGGGATGA", annotation=x)
    assert d["boundaries"]["CDS_status"] == {"phase_review": 1}
    assert d["boundaries"]["initial"] == {} and d["boundaries"]["terminal"] == {}
    assert rows(tmp_path, "cds_boundaries")[0]["terminal"] == ""
    assert "junctions" not in d["tables"]


def test_exact_source_combinations_partition_all_gene_ids(tmp_path):
    text = gff(
        *[
            (
                "x",
                "gene",
                i,
                i,
                "+",
                ".",
                f"ID=g{i};gene_biotype="
                + ("protein_coding" if i < 4 else "pseudogene"),
            )
            for i in range(1, 6)
        ]
    )
    hits = "ID\tdatabase\tterm\ng1\tA\ta\ng1\tB\tb\ng1\tA\tc\ng2\tA\td\ng5\tB\te\n"
    d = run(tmp_path, annotation=text, functions=hits)
    assert d["functions"]["protein_coding"] == ["protein_coding", 2, 3, 66.666667]
    assert "intersections" in d["figures"]
    assert {
        r["exact_id"]: int(r["genes"])
        for r in rows(tmp_path, "functional_intersections")
    } == {"S11": 1, "S10": 1, "S01": 1, "S00": 2}
    groups = page(tmp_path / "results", d, "gene_hits", "", 0, exact_id="S00")
    assert [r[0] for r in groups["rows"]] == ["g3", "g4"]
    with pytest.raises(ValueError):
        page(tmp_path / "results", d, "gene_hits", "", 0, exact_id="S0x")


@pytest.mark.parametrize(
    "hits",
    [
        "ID\tdatabase\tterm\ng1\tGO\tGO:0003674\ng2\tGO\tGO:0008150\ng2\tGO\tGO:0003700\ng3\tGO\tGO:0005575,GO:0003674\n",
        "gene_id\tGO\ng1\tGO:0003674\ng2\tGO:0008150\ng2\tGO:0003700\ng3\tGO:0005575; GO:0003674\n",
    ],
)
def test_go_roots_cannot_establish_specific_function(tmp_path, hits):
    text = gff(*[("x", "gene", i, i, "+", ".", f"ID=g{i}") for i in range(1, 4)])
    d = run(tmp_path, annotation=text, functions=hits)
    assert d["functions"]["go_root_cells"] == 3
    assert d["functions"]["go_root_only_genes"] == 2
    assert d["functions"]["union"][1] == 1
    assert [r["also_has_specific_hit"] for r in rows(tmp_path, "go_roots")] == [
        "0",
        "1",
        "0",
    ]


@pytest.mark.parametrize("threshold", [1, 7, 10, 100, 103])
def test_split_sensitivity_across_windows_and_terminal_empty_segments(
    tmp_path, threshold
):
    # Internal, both ends, fully uncertain, no gaps and a run continuing across two windows.
    seqs = [
        "NNNNNNNNNN" + "A" * 89 + "n" * 5 + "Y" * 4 + "N" * 5 + "C" * 209,
        "R" * 200,
        "n" * 151,
        "GTCa" + "n" * 10,
        "acgT",
        "C" * 93 + "n" * 202 + "GA",
    ]
    text = "".join(f">r{i}\n{x[:100]}\n{x[100:]}\n" for i, x in enumerate(seqs))
    data = run(tmp_path, Options(gap_min=threshold, window_bp=100), assembly=text)
    table = rows(tmp_path, "split_sensitivity")
    assert len(table) == 2 * len({1, 10, 100, threshold})
    for row in table:
        tag = row["split_on"]
        limit = int(row["minimum_bp"])
        pattern = re.compile(("N" if tag == "N" else "[^ACGT]") + f"{{{limit},}}")
        splits = [pattern.split(s.upper()) for s in seqs]
        nonempty = [len(k) for record in splits for k in record if k]
        assert int(row["nonempty"]) == len(nonempty)
        assert int(row["retained_bp"]) == sum(nonempty)
        assert int(row["empty_left"]) == sum(not rec[0] for rec in splits)
        assert int(row["empty_right"]) == sum(not rec[-1] for rec in splits)
        assert int(row["including_empty"]) == sum(map(len, splits))
        assert int(row["runs"]) == sum(len(rec) - 1 for rec in splits)
        if tag == "N" and limit == threshold:
            assert len(nonempty) == data["assembly"]["fragments"]["count"]
            assert int(row["removed_bp"]) == data["assembly"]["gap_bp"]


@pytest.mark.parametrize(
    "strand,first,second,third,expected",
    [
        ("+", 0, 2, 1, "phase_only"),
        ("-", 0, 2, 1, "phase_only"),
        ("+", 0, 1, 2, "remainder_only"),
        ("-", 0, 1, 2, "remainder_only"),
        ("+", 0, 1, 1, "neither"),
        ("+", 1, 0, 2, "nonzero_first"),
        ("+", 0, ".", 2, "missing_phase"),
        ("?", 0, 1, 2, "unknown_strand"),
    ],
)
def test_phase_pattern_checks_every_part_without_reclassifying_flags(
    tmp_path, strand, first, second, third, expected
):
    spans = [(1, 4), (8, 11), (18, 21)]
    if strand == "-":
        spans.reverse()
    d = run(
        tmp_path,
        annotation=gff(
            ("seq", "gene", 1, 21, strand, ".", "ID=G"),
            ("seq", "mRNA", 1, 21, strand, ".", "ID=T;Parent=G"),
            *(
                ("seq", "CDS", l, r, strand, p, "Parent=T")
                for (l, r), p in zip(spans, [first, second, third])
            ),
        ),
    )
    tx = rows(tmp_path, "transcripts")[0]
    assert tx["phase_pattern"] == expected
    assert tx["CDS_source"] == "test"
    assert d["annotation"]["phase_patterns"] == {expected: 1}
    if expected == "remainder_only":
        assert tx["phase_conflicts"] == "2"
        assert d["flags"]["cds_phase_inconsistent"] == 2
    if strand == "?":
        assert "phase_sources" not in d["tables"]
    else:
        row = rows(tmp_path, "phase_sources")[0]
        key = (
            expected
            if expected in ("phase_only", "remainder_only", "neither")
            else "excluded"
        )
        assert row[key] == "1" and row["models"] == "1"


def test_phase_source_drilldown_preserves_column_two_and_escapes_values(tmp_path):
    items = []
    for i, (left, right, phase) in enumerate(
        [
            ("EVM", "EVM", 1),
            ("EVM", "EVM", 2),
            ("EVM", "EVM", 0),
            (".", ".", 2),
            ("first", "other", 1),
            ("=A", "=A", 1),
            ("<i>", "<i>", 2),
        ]
    ):
        items += [
            f"x\t.\tgene\t1\t21\t.\t+\t.\tID=G{i}\n",
            f"x\t.\tmRNA\t1\t21\t.\t+\t.\tID=T{i};Parent=G{i}\n",
            f"x\t{right}\tCDS\t11\t15\t.\t+\t{phase}\tParent=T{i}\n",
            f"x\t{left}\tCDS\t1\t4\t.\t+\t0\tParent=T{i}\n",
        ]
    items.append(
        "x\tEVM\tmRNA\t1\t21\t.\t+\t.\tID=single;Parent=G0\nx\tEVM\tCDS\t1\t6\t.\t+\t0\tParent=single\n"
    )
    out = tmp_path / "results"
    d = run(tmp_path, annotation="".join(items))
    groups = {r["CDS_source"]: r for r in rows(tmp_path, "phase_sources")}
    assert set(groups) == {"EVM", ".", "", "'=A", "<i>"}
    evm = groups["EVM"]
    assert evm["models"] == "4" and evm["checked"] == "3" and evm["excluded"] == "1"
    assert evm["remainder_only"] == evm["phase_only"] == evm["neither"] == "1"
    for label, pattern, tx in (
        ("EVM", "excluded", "single"),
        ("EVM", "neither", "T2"),
        ("EVM", "phase_only", "T1"),
        (".", "phase_only", "T3"),
        ("", "remainder_only", "T4"),
        ("'=A", "remainder_only", "T5"),
    ):
        query = groups[label]["phase_group"] + "." + pattern
        subset = page(out, d, "transcripts", "", 0, exact_id=query)
        assert [r[0] for r in subset["rows"]] == [tx]
        assert not page(out, d, "transcripts", "no-such-tx", 0, exact_id=query)["rows"]
    for bad in [
        "P0.phase_only",
        "EVM.remainder_only",
        "P1.undefined",
        "P1.phase_only.excluded",
    ]:
        with pytest.raises(ValueError):
            page(out, d, "transcripts", "", 0, exact_id=bad)
    html = (out / "report.html").read_text("utf8")
    assert "&lt;i&gt;" in html and "<td><i>" not in html
    reopened = tmp_path / "reloaded"
    reopened.mkdir()
    assert (
        restore(out / BUNDLE, reopened)["annotation"]["phase_patterns"]
        == d["annotation"]["phase_patterns"]
    )


def test_phase_sources_distinguish_uninformative_zero_from_overlaps(tmp_path):
    d = run(
        tmp_path,
        annotation=gff(
            ("x", "gene", 1, 40, "+", ".", "ID=G"),
            ("x", "mRNA", 1, 40, "+", ".", "ID=A;Parent=G"),
            ("x", "mRNA", 1, 40, "+", ".", "ID=B;Parent=G"),
            ("x", "CDS", 1, 6, "+", "0", "Parent=A,B"),
            ("x", "CDS", 11, 16, "+", "0", "Parent=A"),
            ("x", "CDS", 6, 10, "+", "0", "Parent=B"),
        ),
    )
    assert d["annotation"]["phase_patterns"] == {"all_zero": 1, "overlap": 1}
    g = rows(tmp_path, "phase_sources")[0]
    assert g["all_zero"] == "1" and g["excluded"] == "1" and g["phase_only"] == "0"


def test_phase_records_are_distinct_from_affected_models(tmp_path):
    d = run(
        tmp_path,
        annotation=gff(
            ("chr", "gene", 1, 95, "+", ".", "ID=g1"),
            ("chr", "mRNA", 1, 95, "+", ".", "ID=t1;Parent=g1"),
            ("chr", "CDS", 1, 4, "+", "0", "Parent=t1"),
            ("chr", "CDS", 10, 13, "+", "1", "Parent=t1"),
            ("chr", "CDS", 20, 23, "+", "2", "Parent=t1"),
            ("chr", "gene", 100, 150, "-", ".", "ID=g2"),
            ("chr", "mRNA", 100, 150, "-", ".", "ID=t2;Parent=g2"),
            ("chr", "CDS", 100, 104, "-", "2", "Parent=t2"),
            ("chr", "CDS", 120, 123, "-", "0", "Parent=t2"),
        ),
    )
    assert d["annotation"]["phase_checks"] == 3
    assert d["annotation"]["phase_affected_transcripts"] == 1
    assert d["tables"]["phase_summary"]["preview"] == [
        ["+", 1, 0, 0, 1, 1, 1],
        ["+", 2, 0, 1, 0, 1, 1],
        ["-", 2, 0, 0, 1, 1, 0],
    ]
    assert d["flags"]["cds_phase_inconsistent"] == 2


def test_quast_preserves_user_selected_size_cutoffs(tmp_path):
    t = "Assembly\tref\tref_broken\n# contigs (>= 5000 bp)\t7\t61\nTotal length (>= 25000 bp)\t119668634\t119078010\n"
    x = run(tmp_path, assembly="a\t125", quast=t)
    assert len(x["external"]["quast"]) == 4
    assert x["external"]["quast"][1] == ["ref_broken", "# contigs (>= 5000 bp)", 61]


def test_repeat_role_denominators_and_interval_search(tmp_path):
    d = run(
        tmp_path,
        assembly="a\t30\nx\t10\n",
        sequence_report=ROLES,
        repeats="a\t0\t8\tTYPE1\na\t6\t9\tTYPE2",
    )
    assert d["repeats"]["bp"] == 9 and d["repeats"]["pct"] == 22.5
    assert d["tables"]["repeat_groups"]["preview"] == [
        ["chromosome", 1, 1, 30, 9, 30.0],
        ["non_nuclear", 1, 0, 10, 0, None],
    ]
    assert "repeats" in d["figures"]
    rows = page(
        tmp_path / "results", d, "repeat_intervals", "", 0, sequence="a", start=7, end=8
    )
    assert len(rows["rows"]) == 2


def test_input_pack_is_bounded_by_manifest(tmp_path, monkeypatch):
    from phytoflow import plant_studies as ps
    from phytoflow.genome_qc.engine import write_reference_inputs

    # A separate, tiny fixture ensures the writer has no dependency on the local study pack.
    root = tmp_path / "pack"
    root.mkdir()
    index = {}
    names = [
        *ps.REFERENCE.values(),
        "AGP_sources.json",
        "TAIR10_TE_sources.json",
        "BUSCO_sources.json",
    ]
    for name in names:
        test = name.encode()
        (root / name).write_bytes(test)
        index[name] = {"size": len(test), "sha256": hashlib.sha256(test).hexdigest()}
    unrelated = "private_notes.txt"
    (root / unrelated).write_text("not a study file")
    raw = json.dumps(index).encode()
    (root / "index.json").write_bytes(raw)
    monkeypatch.setattr(ps, "root", lambda: root)
    monkeypatch.setattr(ps, "INDEX_SHA256", hashlib.sha256(raw).hexdigest())
    with ZipFile(write_reference_inputs(tmp_path)) as z:
        assert set(z.namelist()) == set(names) | {
            "inputs.json",
            "options.json",
            "README.txt",
        }
        assert z.testzip() is None
        assert json.loads(z.read("inputs.json"))["roles"] == ps.REFERENCE
        assert (
            Options.model_validate_json(z.read("options.json")).label
            == ps.CITATIONS["quality"].name
        )
        for name in names:
            assert z.read(name) == name.encode()


FULL = "# The lineage dataset is: test_odb10 (Creation date: 2024-02-03, number of genomes: 23, number of BUSCOs: 4)\n"
GENOME = FULL + (
    "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\n"
    "1at10\tComplete\tchr\t29\t2\t-\t70.5\t8\n"
    "11at10\tComplete\tchr\t50\t125\t+\t80\t25\n"
    "3at10\tComplete\tchr\t128\t200\t+\t80\t24\n"
    "4at10\tMissing\n"
)
PROTEIN = FULL + (
    "# Busco id\tStatus\tSequence\tScore\tLength\n"
    "4at10\tMissing\n"
    "3at10\tComplete\tp3\t80\t24\n"
    "11at10\tFragmented\tp2\t45\t10\n"
    "1at10\tDuplicated\tp1\t70.3\t8\n"
    "1at10\tDuplicated\tp4\t65.3\t7\n"
)
SUMMARY = FULL + (
    "# BUSCO was run in mode: euk_genome_min\n"
    "C:75.0%[S:75.0%,D:0.0%],F:0.0%,M:25.0%,n:4,E:33.3%\n"
    "\t3\tComplete BUSCOs (C)\t(of which 1 contain internal stop codons)\n"
    "\t3\tComplete and single-copy BUSCOs (S)\n"
    "\t0\tComplete and duplicated BUSCOs (D)\n"
    "\t0\tFragmented BUSCOs (F)\n"
    "\t1\tMissing BUSCOs (M)\n"
)


def test_paired_marker_check_and_exact_hit_lookup(tmp_path):
    data = run(
        tmp_path,
        assembly="chr\t200",
        busco_genome=SUMMARY,
        busco_genome_table=GENOME,
        busco_genes_table=gzip.compress(PROTEIN.encode()),
    )
    ex = data["external"]
    assert ex["busco_comparison"]["changed"] == 2
    assert ex["busco_comparison"]["complete_genome_only"] == 1
    assert ex["busco_comparison"]["matrix"] == [
        [1, 1, 1, 0],
        [0] * 4,
        [0] * 4,
        [0, 0, 0, 1],
    ]
    assert ex["gene_minus_genome_pp"] == -25
    assert ex["busco_counts"]["genes"] == {"C": 2, "S": 1, "D": 1, "F": 1, "M": 1}
    assert ex["busco_stops"] == [["genome", 1, 3, 33.3]]
    assert data["flags"] == {"busco_internal_stops": 1}
    assert "busco" in data["figures"]
    assert "1 / 3 (33.3%)" in (tmp_path / "results" / "busco.svg").read_text("utf8")
    assert len(rows(tmp_path, "busco_markers")) == 8
    assert len(rows(tmp_path, "busco_hits")) == 7
    assert rows(tmp_path, "busco_hits")[0]["reported_start"] == "29"
    assert [r["marker"] for r in rows(tmp_path, "busco_changes")] == ["1at10", "11at10"]
    chosen = page(tmp_path / "results", data, "busco_hits", "", 0, exact_id="1at10")
    assert {r[3] for r in chosen["rows"]} == {"chr", "p1", "p4"}
    with pytest.raises(ValueError):
        page(tmp_path / "results", data, "busco_hits", "", 0, exact_id=".*")
    dest = tmp_path / "review"
    dest.mkdir()
    assert restore(tmp_path / "results" / BUNDLE, dest)["external"] == ex


@pytest.mark.parametrize(
    "other",
    [
        PROTEIN.replace("2024-02-03", "2025-01-01"),
        PROTEIN.replace("test_odb10", "other_odb10"),
        PROTEIN.replace("11at10", "111at10"),
    ],
)
def test_refuse_marker_comparison_but_show_both_panels(tmp_path, other):
    data = run(
        tmp_path,
        assembly="chr\t200",
        busco_genome_table=GENOME,
        busco_genes_table=other,
    )
    assert data["flags"]["incomparable_busco"] == 1
    assert "gene_minus_genome_pp" not in data["external"]
    assert "busco_comparison" not in data["external"]
    assert "busco_changes" not in data["tables"]
    assert len(rows(tmp_path, "busco_counts")) == 2


@pytest.mark.parametrize(
    "kwargs",
    [
        {"busco_genome_table": GENOME.replace("chr", "other")},
        {"busco_genome_table": GENOME.replace("\t200\t", "\t202\t")},
        {"busco_genome_table": PROTEIN},
        {"busco_genes_table": GENOME},
        {
            "busco_genes_table": PROTEIN.replace(
                "1at10\tDuplicated\tp4", "1at10\tComplete\tp4"
            )
        },
        {"busco_genes_table": PROTEIN.replace("p4", "p1")},
        {"busco_genes_table": PROTEIN.replace("4at10\tMissing\n", "")},
        {"busco_genes_table": PROTEIN.replace(FULL, "")},
        {"busco_genes_table": PROTEIN.split("1at10\tDuplicated\tp4")[0]},
        {"busco_genome": GENOME},
        {"busco_genome": SUMMARY.replace("E:33.3%", "E:2%")},
        {
            "busco_genome": SUMMARY.replace("2024-02-03", "2024-02-04"),
            "busco_genome_table": GENOME,
        },
        {"busco_genome": SUMMARY.replace("3\tComplete BUSCOs", "2\tComplete BUSCOs")},
        {"busco_genome": BC, "busco_genome_table": GENOME},
    ],
)
def test_reject_partial_duplicate_or_inconsistent_marker_tables(tmp_path, kwargs):
    with pytest.raises(ValueError):
        run(tmp_path, assembly="chr\t200", **kwargs)


def test_short_ns_are_retained_in_primary_spans_and_removed_in_sensitivity(tmp_path):
    d = run(
        tmp_path,
        assembly=">a\nNNNNNGA\nCNNNTTTNNNNNNNNNNAANNR\n>b\nNnN\n>c\nNNNNNNNNNNCCnnTG\n",
    )
    parts = rows(tmp_path, "fragments")
    assert [int(p["retained_N_bp"]) for p in parts] == [8, 2, 3, 2]
    assert [int(p["length_excluding_N_bp"]) for p in parts] == [6, 3, 0, 4]
    assert d["assembly"]["fragments"]["span_bp"] == 28
    assert d["assembly"]["pieces_excluding_n"] == {
        "count": 3,
        "span_bp": 13,
        "N50": 4,
        "L50": 2,
        "N90": 3,
        "L90": 3,
    }
