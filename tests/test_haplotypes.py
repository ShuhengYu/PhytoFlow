"""Boundary contracts for resolved plant alleles. No substitute for a tool or a measured panel."""
from __future__ import annotations

import json
import zipfile

import pytest

from phytoflow.comparative import bridge, formats, hap_variants, projects, tools
from phytoflow.comparative.haplotypes import checked, markers
from phytoflow.comparative.jobs import Request
from phytoflow.comparative.variant_inputs import parse_table
from phytoflow.comparative.variant_project import oriented, prepare
from phytoflow.comparative.variation_stats import compare, diversity, test_traits as analyze_traits


def test_shared_callable_mask_and_triallelic_column():
    d = diversity(["AA-A", "AC-A", "AGTC", "AANA"])
    assert (d["callable_bp"], d["excluded_bp"], d["segregating_sites"]) == (3, 1, 2)
    assert d["multiallelic_sites"] == 1
    assert d["pi"] == pytest.approx(8/18)
    assert d["theta_w"] == pytest.approx(2/(3*(1+1/2+1/3)))
    assert d["tajima_status"] == "defined"


@pytest.mark.parametrize("msa,reason", [
    (["A-", "-G"], "no_callable_sites"), (["A", "C"], "too_few_samples"),
    (["T", "A", "G"], "too_few_samples"), (["C"]*4, "monomorphic"),
])
def test_d_undefined_is_never_zero(msa, reason):
    d = diversity(msa)
    assert d["tajima_d"] is None and d["tajima_status"] == reason
    if reason == "no_callable_sites":
        assert d["pi"] is d["theta_w"] is d["segregating_sites"] is None
    if reason == "monomorphic":
        assert d["pi"] == 0


@pytest.mark.parametrize("msa", [[], ["AG"], ["", ""], ["TA", "TCG"]])
def test_bad_masks_rejected(msa):
    with pytest.raises(ValueError):
        diversity(msa)


def test_codon_effect_uses_the_two_whole_codons():
    changes = list(hap_variants.differences("ATGTCTGCT", "ATGAGTGAT"))
    assert [(r["ref_start"], r["effect"], r["codon_changes"]) for r in changes] == [
        (4, "synonymous", 2), (5, "synonymous", 2), (8, "nonsynonymous", 1)]
    assert [(r["aa_ref"], r["aa_alt"]) for r in changes] == [("S", "S"), ("S", "S"), ("A", "D")]


def test_pairwise_gap_runs_ignore_double_gaps():
    ref, alt = "ATG---------GGG", "ATGACC---GGTGGG"
    [ins] = hap_variants.differences(ref, alt)
    assert (ins["kind"], ins["ref_after"], ins["alt"], ins["aa_alt"]) == ("INS", 3, "ACCGGT", "TG")
    [deletion] = hap_variants.differences(alt, ref)
    assert deletion["effect"] == "inframe_del" and deletion["ref_start"] == 4
    assert deletion["aa_ref"] == "TG"
    with pytest.raises(ValueError, match="codon"):
        list(hap_variants.differences("ATGC-T", "ATGCCT"))


def test_promoter_window_edges_and_offsets():
    calls = list(hap_variants.upstream_differences("--ACG-TAC", "TTACCAT--"))
    assert [(r["kind"],r["status"]) for r in calls] == [
        ("INS","window_edge"), ("SNP","substitution"), ("INS","internal_gap"), ("DEL","window_edge")]
    assert calls[1]["ref_offset"] == -4 and calls[2]["before_offset"] == -3
    assert calls[3]["ref_offset"] == -2
    data = []
    matrix = markers({"a":"AC--", "b":"-CGT"}, "r", dict(a="A",b="B"), "L", data, True)
    assert all(x[1:3] == [None,None] for x in matrix)
    assert all(r["reference_base"] is None for r in data)


@pytest.mark.parametrize("dna,reason", [
    ("NA","no_cds"), ("ATGNNN","ambiguous_cds"), ("ATGAA","incomplete_codon"),
    ("ATGCC","incomplete_codon"), ("TTGAGA","nonstandard_start"), ("ATGTAACCGTAG","internal_stop"),
])
def test_code_qc_reasons_retained(dna, reason):
    seq, qc = prepare({"cds":dna,"promoter":"G"*1000},1000)
    assert seq is None and qc["coding_status"] == reason and qc["upstream_status"] == "coding_excluded"


@pytest.mark.parametrize("seq,reason", [("NA","missing"),("A"*999,"truncated"),("T"*999+"N","ambiguous")])
def test_coding_pass_does_not_make_upstream_callable(seq, reason):
    allele, qc = prepare({"cds":"ATGCCCTGA","protein":"MP","promoter":seq,"code":"A"},1000)
    assert qc["upstream_status"] == reason and qc["terminal_stop"] == "TGA"
    assert allele == dict(cds="ATGCCC", protein="MP")
    with pytest.raises(ValueError, match="protein"):
        prepare({"cds":"ATGCCCTGA","protein":"MF","code":"A"},1000)


def test_promoter_orientation_and_closest_segment():
    seq = "G"*1000+"T"*1000
    assert prepare({"cds":"ATGCCC","promoter":seq},1000)[0]["promoter"] == seq[-1000:]
    assert oriented(seq, True) == "A"*1000+"C"*1000
    assert oriented("TTGACY", True) == "RGTCAA"


def test_motifs_treat_palindromes_overlaps_and_unavailable_scans():
    wbox = dict(motif_id="W-box",consensus="TTGACY",source="https://pmc.ncbi.nlm.nih.gov/articles/PMC4191550/")
    gbox = dict(motif_id="G-box",consensus="CACGTG",source="https://pmc.ncbi.nlm.nih.gov/articles/PMC5619884/")
    assert hap_variants.scan("CACGTG",hap_variants.patterns(gbox)) == {(0,6):"both"}
    assert hap_variants.scan("TTGACCGGTCAA",hap_variants.patterns(wbox)) == {(0,6):"+",(6,12):"-"}
    with pytest.raises(ValueError):
        hap_variants.scan("TTGACN",hap_variants.patterns(wbox))
    rows = [dict(code=k,token=k,upstream_status="missing") for k in "abc"]
    reads = {"a":"TTGACC-","b":"TT-GACC"}
    counts, sites = hap_variants.promoter_comparison("L",rows,
        {k:{"promoter":s.replace("-","")} for k,s in reads.items()},reads,"a",[wbox])
    assert counts[1]["gain"] == counts[1]["loss"] == 1 and counts[1]["shared"] == 0
    assert counts[2]["hits"] is counts[2]["gain"] is None and counts[2]["status"] == "missing"
    assert [r["change"] for r in sites] == ["reference","gain"]
    counts, sites = hap_variants.promoter_comparison("L",rows,{"b":{"promoter":"TTGACC"}},{},"a",[wbox])
    assert counts[1]["hits"] == 1 and counts[1]["shared"] is None and sites[0]["change"] == "unpaired"


@pytest.mark.parametrize("motif,source", [
    ("TTGACY",""), ("TTGACY","NA"), ("TTGACY","author"), ("TTGACY","10.1/bad"),
    ("TTGACY","file:///private"), ("NNNNNN","PMID:1234567"), ("TTXACY","PMID:1234567"),
    ("AC","PMID:1234567"), ("G"*41,"PMID:1234567"),
])
def test_reject_untraceable_or_malformed_motifs(motif, source):
    with pytest.raises(ValueError):
        formats.check("hap_motifs",f"motif_id\tconsensus\tsource\nW\t{motif}\t{source}\n")


def test_rank_tests_missing_trait_and_exact_ties():
    assign = dict(A="Hap1",B="Hap1",C="Hap2",D="Hap2",E="Hap3",F=None)
    trait = [dict(code=k,trait="height",unit="cm",value=str(v),source="panel") for k,v in zip("ABCDF",[1,1,3,3,2])]
    data, omnibus, pairs = analyze_traits("locus",assign,trait)
    assert omnibus[0]["status"] == "insufficient" and omnibus[0]["p"] is None
    assert {r["code"]:r["status"] for r in data if r["status"]!="included"} == {"E":"no_measurement","F":"no_haplotype"}
    assert [r["p"] for r in pairs] == [pytest.approx(1/3), None, None]
    assert pairs[0]["method"] == "exact_permutation"
    del assign["E"]
    assert analyze_traits("locus",assign,trait)[1][0]["p"] == pytest.approx(1/3)
    assert compare([1,1,1],[1,1,1],3)["status"] == "constant"
    assert compare([1,2],[1,2,3],3)["p"] is None


# Validation at the archive and worker boundary.
def upload(tmp_path, *, extra=None, transform=None):
    taxa = [dict(code=c,species="Arabidopsis thaliana",accession="line "+c,assembly_version="v1",
                 annotation_version="r1") for c in "ABC"]
    project = dict(format="phytoflow.haplotype/1",species=taxa,reference="A",source="contract")
    if transform:
        transform(project)
    inputs = {"project.json":json.dumps(project),
              "sequences.tsv":"code\tlocus_id\tgene_id\ttranscript_id\tcds\tpromoter\n"
                              "A\tL1\tg1\tt1\tATGGTTTAA\t"+"A"*1000+
                              "\nB\tL1\tg2\tt2\tATGGTATAA\t"+"T"*1000+
                              "\nC\tL1\tNA\tNA\tNA\tNA\n"}
    inputs.update(extra or {})
    path = tmp_path/"upload.zip"
    with zipfile.ZipFile(path,"w") as z:
        for name,body in inputs.items():
            z.writestr(name,body)
    work = tmp_path/"job"
    work.mkdir()
    projects.stage(work,"haplotype",path)
    return work


def test_anonymous_worker_input_keeps_promoters_even_without_motifs(tmp_path):
    work = upload(tmp_path,extra={"traits.tsv":"code\ttrait\tunit\tvalue\tsource\nB\ttrait\tcm\t2.5\tlab\n"})
    assert [f.name for f in (work/"inputs").iterdir()] == ["alignment.json"]
    payload = json.loads((work/"inputs/alignment.json").read_bytes())
    assert payload == {"H0001":dict(reference="S0001",alleles={
        "S0001":dict(cds="ATGGTT",protein="MV",promoter="A"*1000),
        "S0002":dict(cds="ATGGTA",protein="MV",promoter="T"*1000)})}
    selection = json.loads((work/"selection.json").read_bytes())
    assert selection["samples"][2]["coding_status"] == "no_cds"
    assert set(selection["project_sha256"]) == {"project.json","sequences.tsv","traits.tsv"}
    assert "hap_alignment.py" in bridge.workers()
    assert set(tools.REQUIRES["haplotype"]) == {"mafft","pal2nal"}


@pytest.mark.parametrize("change", [
    lambda m:m.update(reference="D"),
    lambda m:m.update(source="unknown"),
    lambda m:m["species"][1].update(accession="line a"),
    lambda m:m["species"][1].update(species="Brassica rapa"),
    lambda m:m["species"][1].pop("assembly_version"),
    lambda m:m.update(unexpected="field"),
])
def test_bad_haplotype_metadata(tmp_path, change):
    with pytest.raises(ValueError):
        upload(tmp_path,transform=change)


@pytest.mark.parametrize("extra", [
    {"../other":"data"}, {"runner.py":"data"}, {"variants.bed":"data"}, {"targets.tsv":"data"},
    {"sequences.tsv":"code\tlocus_id\tgene_id\ttranscript_id\tcds\nA\tL\tg\tt\tATGTTT\n"},
    {"traits.tsv":"code\ttrait\tunit\tvalue\tsource\nD\ttrait\tcm\t5\tlab\n"},
    {"sequences.tsv":"code\tlocus_id\tgene_id\ttranscript_id\tcds\nA\tL\tNA\tNA\tNA\n"
                     "B\tL\tg\tt\tATGTTT\nC\tL\tg\tt\tATGTTT\n"},
])
def test_block_unknown_or_conflicting_allele_archive(tmp_path, extra):
    with pytest.raises(ValueError):
        upload(tmp_path,extra=extra)


@pytest.mark.parametrize("problem", [
    "A\tL\tg\tNA\tATGAAA", "A\tL\tNA\tNA\tATGAAA", "A\tL\tg\tt\tATG.X",
    "A\tL\tg\tt\tATGAAC\nA\tL\tg2\tt2\tATGAAC",
    "A\tL\tg\tt\tATGAAC\nA\tM\tg\tt\tATGAAA",
    "A\tL\tg\tt\tATGAAC\nA\tM\tg2\tt\tATGAAA",
    "A\t=L\tg\tt\tATGAAA",
])
def test_unresolved_or_duplicate_haplotype_rows(problem):
    with pytest.raises(ValueError):
        parse_table("hap_sequences","code\tlocus_id\tgene_id\ttranscript_id\tcds\n"+problem+"\n")


def test_translation_and_source_must_survive_worker(tmp_path):
    panel = {"alleles":{"A":{"cds":"ATGGCA","protein":"MA"},"B":{"cds":"ATGGCA","protein":"MA"}}}
    (tmp_path/"protein.afa").write_text(">A\nM-A\n>B\nMA-\n")
    for invalid in ("ATG---GCC", "ATGGCA---", "A-TG-C-A-"):
        (tmp_path/"codons.fa").write_text(">A\n"+invalid+"\n>B\nATGGCA---\n")
        with pytest.raises(ValueError):
            checked(tmp_path,panel)


def test_windows_startup_error_encoding():
    text = "找不到元素。"
    assert bridge.diagnostic((text+"\r\n").encode("utf-16-le"),"wsl") == text
    assert bridge.diagnostic(text.encode(),"wsl") == text
    assert bridge.diagnostic(b"failed\n","ssh") == "failed"


@pytest.mark.parametrize("kw", [dict(source="example"),dict(promoter_bp=999),dict(promoter_bp=2001)])
def test_require_uploaded_haplotype_and_1_to_2_kb(kw):
    with pytest.raises(ValueError):
        Request(task="haplotype",**{"source":"upload",**kw})
