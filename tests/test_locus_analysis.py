"""Numerical and missing-data invariants, independent of optional case packs."""
from __future__ import annotations

import hashlib
import io
import json
import zipfile

import numpy as np
import pytest

from phytoflow.api.comparative import export_loci
from phytoflow.comparative import dosage as d
from phytoflow.comparative.statistics import adjust, corr, grouped, scaling

LOCUS = "accession\tlocus_id\tgene_id\tsubgenome\tstate"
KEY = "accession\tlocus_id\tgene_id\tsubgenome"
RNA = KEY + "\tsample_id\ttissue\tcondition\tunit\texpression"
DNA = KEY + "\tsource\tcopy_number\tdepth_ratio"
DEG = "accession\tlocus_id\tgene_id\tworkflow\tcontrast\tlog2FoldChange\tpadj\tde_status"


def analyze(**tables):
    return d.analyze(d.Analysis(inputs=tables))


@pytest.mark.parametrize("end", ["", "\n", "\r\n"])
def test_last_blank_expression_is_missing_and_survives_export(end):
    # A terminal tab is a field separator, including at the very end of a TSV.
    raw = RNA + "\nA\tl\tg\tA\ts1\tleaf\tt\tTPM\t0\nB\tl\th\tA\ts2\tleaf\tt\tTPM\t" + end
    res = analyze(expression=raw)
    assert [r["expression"] for r in res["tables"]["expression"]] == [0, None]
    assert res["summary"]["expression"]["measured_zero"] == res["summary"]["expression"]["missing"] == 1
    with zipfile.ZipFile(io.BytesIO(export_loci(res).body)) as z:
        assert z.read("inputs/expression.tsv") == raw.encode()
        assert json.loads(z.read("analysis.json"))["sha256"]["inputs/expression.tsv"] == hashlib.sha256(raw.encode()).hexdigest()
    with pytest.raises(ValueError, match="TSV row"):
        analyze(expression=raw.rstrip())


def test_preserve_unresolved_final_depth_without_filling_in_a_baseline():
    raw = DNA + "\nA\tl\tg\tA\tsource\t0\t0\nB\tl\th\tA\tsource\t\t\n"
    a, b = analyze(depth=raw)["tables"]["depth"]
    assert a["copy_number"] == a["depth_ratio"] == 0
    assert b["copy_number"] is b["depth_ratio"] is None
    assert b["evidence"] == "unverified" and b["call_basis"] == "unresolved"


def test_group_membership_is_not_direct_identification():
    raw = "gene_id\tprotein_D\tprotein_G\na\tx\tx\nb\ty\tNA\nc\tNA\tz\nd\tNA\tNA\ne\tr\ts"
    res = analyze(members=raw)
    assert res["summary"]["membership"] == {
        "direct": 3, "orthogroup": 3, "both": 2, "direct_only": ["b"], "group_only": ["c"]
    }
    members = res["tables"]["members"]
    assert [r["support"] for r in members] == ["both","direct","orthogroup","review","both"]
    assert [r["review"] for r in members] == [False, False, True, True, True]


@pytest.mark.parametrize("table", [
    "a\tl\tNA\tA\tpresent", "b\tl\tNA\tA\treliable_absence", "c\tl\tg\tA\tmissing",
])
def test_unsupported_state_or_absence_rejected(table):
    with pytest.raises(ValueError):
        analyze(loci=LOCUS+"\n"+table)


@pytest.mark.parametrize("state", ["unknown","conflict","present"])
def test_do_not_fill_unverified_or_present_with_zero(state):
    with pytest.raises(ValueError):
        analyze(loci=LOCUS+"\tannotation_copy_count\none\tl\tg\tA\t"+state+"\t0")


def test_locus_denominators_keep_unknown_conflict_and_no_record_separate():
    raw = (LOCUS + "\tsource\tevent\tannotation_copy_count\n"
           "a\tl\tx\tA\tpresent\tNA\tNA\tNA\n"
           "b\tl\tNA\tA\tunknown\tNA\tNA\tNA\n"
           "c\tl\tNA\tA\treliable_absence\tassay\tdeletion\t0\n"
           "d\tl\ty\tA\tconflict\tNA\tNA\tNA\n"
           "e\tother\tz\tA\tpresent\tNA\tNA\t1\n")
    res = analyze(loci=raw)["tables"]
    assert res["spectrum"][0] == dict(locus_id="l",detected=1,total=5,fraction="1/5",
                                      reliable_absence=1,unknown=1,conflict=1,no_record=1)
    assert [r["annotation_copy_count"] for r in res["annotation"]] == [1,None,0,None,1]


def test_alleles_are_one_copy_and_duplications_require_evidence():
    raw = (LOCUS + "\tcopy_id\tallele_id\tseqid\tgene_order\tsynteny_block\tsynteny_screened\n"
           "a\tl\tx1\tA\tpresent\tx\t1\tc1\t2\tr\tyes\n"
           "a\tl\tx2\tA\tpresent\tx\t2\tc1\t2\tr\tyes\n"
           "a\tl\ty\tA\tpresent\ty\tNA\tc1\t13\tNA\tyes\n"
           "a\tl\tz\tA\tpresent\tz\tNA\tc2\t20\tr\tyes\n"
           "a\tl\tw\tA\tpresent\tw\tNA\tNA\tNA\tNA\tno\n")
    result = analyze(loci=raw)["tables"]
    assert result["annotation"][0]["annotation_copy_count"] == 4
    pairs = {(row["left"],row["right"]):row for row in result["duplications"]}
    assert pairs["x","x"]["relation"] == "allelic"
    assert pairs["x","y"]["relation"] == "tandem"
    assert pairs["x","y"]["gene_gap"] == 10
    assert pairs["x","z"]["relation"] == "segmental"
    assert pairs["y","z"]["relation"] == "dispersed"
    assert pairs["x","w"]["relation"] == "unresolved"
    assert len(pairs) == 7


def test_independent_depth_needs_source_and_ratio():
    for row in ("a\tl\tg\tA\tNA\t2\t1","a\tl\tg\tA\tref\t2\tNA"):
        with pytest.raises(ValueError):
            analyze(depth=DNA+"\n"+row)
    with pytest.raises(ValueError):
        analyze(depth=DNA+"\tlog2_ratio\na\tl\tg\tA\tref\t2\t1\t1")
    with pytest.raises(ValueError):
        analyze(depth=DNA+"\tmean_depth\treference_depth\na\tl\tg\tA\tref\t2\t1\t40\t20")


@pytest.mark.parametrize("measurement", ["1e-400", "-2.71E-10000"])
def test_extreme_values_do_not_become_zero(measurement):
    with pytest.raises(ValueError, match="numeric range"):
        d.number(measurement)
    assert d.number("0e-10000") == 0


def test_zero_ratio_is_incompatible_with_any_finite_log2_ratio():
    with pytest.raises(ValueError, match="ratios disagree"):
        analyze(depth=DNA+"\tlog2_ratio\na\tl\tg\tA\tref\t0\t0\t-50")
    with pytest.raises(ValueError, match="matched means disagree"):
        analyze(depth=DNA+"\tmean_depth\treference_depth\na\tl\tg\tA\tref\t0\t0\t1e-14\t10")


def test_zero_depth_and_missing_depth_stay_distinct():
    text = (KEY + "\tsource\tlog2_ratio\tdepth_ratio\tmean_depth\treference_depth\n"
            "a\tl\tg\tA\tref\tNA\t0\t0\t10\n"
            "b\tl\tg\tA\tref\tNA\tNA\tNA\tNA\n"
            "c\tl\tg\tA\tref\t-1\tNA\tNA\tNA\n"
            "d\tl\tg\tA\tref\tNA\tNA\t30\t20\n"
            "e\tl\tg\tA\tref\tNA\t0.7\tNA\tNA\n")
    assert {r["copy_number"] for r in analyze(depth=text)["tables"]["depth"]} == {None}
    result = d.analyze(d.Analysis(inputs={"depth":text}, baseline=2))
    table = result["tables"]["depth"]
    assert [r["copy_number"] for r in table] == [0,None,1,3,None]
    assert table[0]["log2_ratio"] is None and table[0]["direction"] == "loss"
    assert table[1]["evidence"] == "unverified" and table[1]["depth_ratio"] is None
    assert table[3]["direction"] == "gain"
    assert result["summary"]["depth"]["unresolved"] == 2


def test_subgenome_bias_keeps_measured_zero_and_rejects_ambiguous_pairs():
    rna = (RNA + "\na\tl\tx\tA\ts\tleaf\tday\tTPM\t0\na\tl\ty\tC\ts\tleaf\tday\tTPM\t2\n"
           "a\tl\tx\tA\ts\tleaf\tday\tCPM\tNA\na\tl\ty\tC\ts\tleaf\tday\tCPM\t0\n"
           "a\tl\tx\tA\ts\tleaf\tnight\tTPM\t0\na\tl\ty\tC\ts\tleaf\tnight\tTPM\t0")
    res = analyze(expression=rna)
    t = res["tables"]["bias"]
    assert len(t)==3 and t[0]["A_share"]==0 and t[0]["log2_A_C"] is None
    assert [r["status"] for r in t] == ["measured","incomplete_or_ambiguous","both_zero"]
    assert t[1]["A_share"] is None and t[2]["A_share"] is None
    assert res["summary"]["expression"]["missing"]==1 and res["summary"]["expression"]["measured_zero"]==4


def test_linked_report_preserves_units_missingness_and_five_states():
    rna = (RNA+"\na\tl\tx\tA\ts\tbud\tday\tCPM\t0\na\tl\tx\tA\ts\tbud\tday\tTPM\tNA\n"
           "b\tl\tx\tA\tq\tbud\tday\tTPM\t2")
    deg = (DEG+"\na\tl\tx\t1\tt-c\t1\t0.01\tok\na\tl\tx\t2\tt-c\t-1\t0.01\tok\n"
           "a\tl\tx\t3\tt-c\t2\t0.05\tok\na\tl\tx\t4\tt-c\t-3\tNA\tlow_count_untested")
    data = analyze(expression=rna,deg=deg,depth=DNA+"\na\tl\tx\tA\tref\t2\t1",
                   loci=LOCUS+"\na\tl\tx\tA\tpresent")
    links = data["tables"]["linkage"]
    assert [links[0][str(k)+" / t-c"] for k in range(1,5)] == ["up","down","other","untested"]
    assert links[1]["1 / t-c"] == "absent"
    assert links[0]["annotation_copy_count"]==1 and links[0]["copy_number"]==2
    assert links[0]["measured_TPM_samples"]==0 and links[0]["measured_CPM_samples"]==1
    assert links[1]["copy_number"] is None
    with zipfile.ZipFile(io.BytesIO(export_loci(data).body)) as z:
        checks = json.loads(z.read("analysis.json"))["sha256"]
        assert set(z.namelist())==set(checks)|{"analysis.json"}
        assert all(hashlib.sha256(z.read(n)).hexdigest()==h for n,h in checks.items())
        assert b"\tNA\t" in z.read("tables/expression.tsv")
        assert z.read("inputs/deg.tsv").decode()==deg


def test_replicates_are_averaged_within_a_stratum():
    rna = [RNA]
    wgs = [DNA]
    for i in range(4):
        wgs.append(f"{i}\tl\tx\tA\tref\t{i}\t{i/2}")
        for sample in ("s","t"):
            for unit in ("TPM","CPM"):
                rna.append(f"{i}\tl\tx\tA\t{sample}\tbud\tday\t{unit}\t{i*4 if unit=='TPM' else 5}")
    result = analyze(depth="\n".join(wgs),expression="\n".join(rna))["tables"]
    cpm,tpm = result["tests"]
    assert cpm["scaling"] == "closer_to_compensation" and cpm["spearman"] is None
    assert tpm["scaling"] == "closer_to_additive" and tpm["n"]==4 and tpm["observed_rows"]==8
    assert tpm["pearson_p"]==pytest.approx(2/24)
    assert all(r["method"]=="exact_permutation" for r in result["pairwise"])


@pytest.mark.parametrize("bad",[
    {"expression":RNA+"\na\tl\tx\tA\ts\tbud\tday\tcounts\t0"},
    {"expression":RNA+"\na\tl\tx\tA\ts\tbud\tday\tTPM\t-1"},
    {"depth":DNA+"\na\tl\tx\tC\td\t1\t1","expression":RNA+"\na\tl\tx\tA\ts\tbud\tday\tTPM\t2"},
    {"deg":DEG+"\na\tl\tx\t1\tt-c\t-3\tNA\tok"},
    {"deg":DEG+"\na\tl\tx\t1\tt-c\t-3\t0.01\tfiltered"},
])
def test_incompatible_or_uncertain_inputs_are_rejected(bad):
    with pytest.raises(ValueError):
        analyze(**bad)


def test_small_n_and_degenerate_distributions():
    empty=np.array([])
    assert corr(empty,empty,"pearson")==(None,None)
    assert grouped(empty,empty,{})[1]==[]
    assert scaling(np.ones(3),np.ones(3))["rmse_constant"] is None
    values=[dict(p=p) for p in [.06,None,.01,.03]]
    adjust(values,"p","q")
    assert [r["q"] for r in values]==[.06,None,.03,.045]
