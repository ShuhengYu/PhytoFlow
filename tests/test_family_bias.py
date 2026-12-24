"""Acceptance guards for assembly identity and measured subgenome bias."""
import io
import json
import math
import zipfile

import pytest

from phytoflow.api.comparative import export_loci
from phytoflow.comparative import dosage, family, jobs, projects

KEY="accession\tlocus_id\tgene_id\tsubgenome"
RNA=KEY+"\tsample_id\ttissue\tcondition\tunit\texpression\n"
DNA=KEY+"\tsource\tdepth_ratio\tcopy_number\n"
EXPR=RNA+"a\tl\tg1\tB\tr1\troot\tn\tTPM\t5\na\tl\tg2\tD\tr1\troot\tn\tTPM\t3\na\tl\tg3\tE\tr1\troot\tn\tTPM\t2\n"
DEPTH=DNA+"a\tl\tg1\tB\tWGS\t1\t2\na\tl\tg2\tD\tWGS\t.5\t1\na\tl\tg3\tE\tWGS\t1.5\t3\n"


def compare(rna=EXPR,dna=DEPTH,labels=()):
    tables={"expression":rna}
    if dna is not None:
        tables["depth"]=dna
    return dosage.analyze(dosage.Analysis(inputs=tables,subgenomes=labels))


def test_three_independent_doses_and_custom_column_order_survive_export():
    result=compare(labels=["E","B","D"])
    assert result["summary"]["bias"]["declared"]
    rec,=result["tables"]["bias"]
    assert rec["expression_total"]==10 and rec["dose_total"]==6
    assert "log2_sub1_sub2" not in rec and "A_share" not in rec
    for i,(label,x,y) in enumerate([("E",.2,.5),("B",.5,1/3),("D",.3,1/6)],1):
        assert rec[f"sub{i}"]==label
        assert rec[f"expression_share_{i}"]==pytest.approx(x)
        assert rec[f"dose_share_{i}"]==pytest.approx(y)
        assert rec[f"share_difference_{i}"]==pytest.approx(x-y)
    with zipfile.ZipFile(io.BytesIO(export_loci(result).body)) as archive:
        assert archive.read("inputs/expression.tsv").decode()==EXPR
        assert archive.read("inputs/depth.tsv").decode()==DEPTH
        assert b"share_difference_3" in archive.read(next(n for n in archive.namelist() if n.endswith("bias.tsv")))
        assert json.loads(archive.read("analysis.json"))["parameters"]["subgenomes"]==["E","B","D"]


def pair(raw):
    return "\n".join(raw.splitlines()[:3])


def test_two_noncanonical_subgenomes_auto_order_no_pseudocount():
    rec,=compare(pair(EXPR),pair(DEPTH))["tables"]["bias"]
    assert (rec["sub1"],rec["sub2"])==("B","D")
    assert rec["log2_sub1_sub2"]==pytest.approx(math.log2(5/3))
    assert rec["expression_share_contrast"]==.25
    assert rec["share_difference"]==pytest.approx(5/8-2/3)
    zero,=compare(pair(EXPR).replace("TPM\t3","TPM\t0"),None)["tables"]["bias"]
    assert zero["expression_share_1"]==1 and zero["expression_share_2"]==0
    assert zero["log2_sub1_sub2"] is None and zero["dose_share_2"] is None
    assert zero["dose_status"]=="incomplete_or_ambiguous" and zero["status"]=="measured"


def test_both_denominators_are_independent_and_zero_totals_never_imputed():
    rec,=compare(EXPR.replace("TPM\t5","TPM\tNA"))["tables"]["bias"]
    assert rec["expression_total"] is None and rec["status"]=="incomplete_or_ambiguous"
    assert rec["expression_share_2"] is None and rec["share_difference_2"] is None
    assert rec["dose_share_1"]==pytest.approx(1/3)
    rec,=compare(dna=pair(DEPTH))["tables"]["bias"]
    assert rec["dose_total"] is None and rec["expression_share_3"]==.2
    assert rec["dose_status"]=="incomplete_or_ambiguous"
    expr=EXPR
    dna=DEPTH
    for v in (5,3,2):
        expr=expr.replace(f"TPM\t{v}","TPM\t0")
    for v in (1,2,3):
        dna=dna.replace(f"\t{v}\n","\t0\n")
    rec,=compare(expr,dna)["tables"]["bias"]
    assert rec["expression_total"]==rec["dose_total"]==0
    assert rec["status"]==rec["dose_status"]=="all_zero"
    assert rec["expression_share_1"] is rec["dose_share_2"] is rec["share_difference_3"] is None


@pytest.mark.parametrize("substitution",[
    ("\tr1\t","\tr2\t"),("\troot\t","\tleaf\t"),("\tn\t","\tt\t"),("\tTPM\t","\tCPM\t"),
    ("a\tl\t","b\tl\t"),("a\tl\t","a\tm\t"),
])
def test_never_pool_across_strata(substitution):
    result=compare(EXPR.replace(*substitution,1),None)
    assert len(result["tables"]["bias"])==2
    assert all(r["status"]=="incomplete_or_ambiguous" and r["expression_total"] is None
               for r in result["tables"]["bias"])


@pytest.mark.parametrize("labels",[
    ["B"],["B","D"],["B","D","D"],["B","D","E","b"],["B","D","E","unknown"],
    ["B","D","E","=sum"],["B","D","E","a,b"],
])
def test_invalid_expected_or_misaligned_labels(labels):
    with pytest.raises(ValueError):
        compare(labels=labels)


def test_duplicate_members_missing_labels_and_explicit_absent_side():
    r,=compare(pair(EXPR),None,["B","D","E"])["tables"]["bias"]
    assert r["status"]=="incomplete_or_ambiguous" and r["expression_3"] is None
    result=compare(EXPR.replace("\tE\t","\tNA\t"),None)
    assert result["summary"]["bias"]["unlabelled"]==1
    assert result["tables"]["bias"][0]["expression_total"] is None
    twice=EXPR+"a\tl\tanother\tB\tr1\troot\tn\tTPM\t5\n"
    r,=compare(twice,None)["tables"]["bias"]
    assert r["expression_1"] is None and r["expression_share_2"] is None
    for bad in [EXPR+EXPR.splitlines(True)[1],EXPR+"a\tl\tg1\tD\tr2\troot\tn\tTPM\t5\n"]:
        with pytest.raises(ValueError):
            compare(bad,None)
    with pytest.raises(ValueError,match="Mismatch in subgenome"):
        compare(dna=DEPTH.replace("\tB\t","\tD\t"))


@pytest.mark.parametrize("source",["PAV","PAV panel","presence","presence_absence","binary","binary matrix","0/1","unknown","NA"])
def test_no_presence_as_independent_dose(source):
    with pytest.raises(ValueError):
        compare(dna=DEPTH.replace("WGS",source))


def test_explicit_pav_basis_wins_over_claimed_depth():
    bad="\n".join(row+"\t"+("matrix_type" if i==0 else "presence") for i,row in enumerate(DEPTH.splitlines()))
    with pytest.raises(ValueError,match="Presence"):
        compare(dna=bad)
    raw=DEPTH.replace("WGS","WGS presence checked with matched depth")
    assert compare(dna=raw)["tables"]["bias"][0]["dose_total"]==6


def assemblies():
    return [dict(code=c,species="Species one",accession=c,assembly_version="g1",annotation_version="a1")
            for c in ["A","B"]]


def test_species_modes_enforce_the_intended_identity():
    assert jobs.Request(task="family").family_mode=="cross_species"
    taxa=assemblies()
    family.validate_taxa(taxa,"within_species")
    with pytest.raises(ValueError,match="two species"):
        family.validate_taxa(taxa,"cross_species")
    taxa[1]["species"]="Species two"
    family.validate_taxa(taxa,"cross_species")
    with pytest.raises(ValueError,match="one species"):
        family.validate_taxa(taxa,"within_species")


@pytest.mark.parametrize("fields",[
    {"accession":"a"},{"accession":"A","assembly_version":"g2"},
    {"accession":"A","annotation_version":"a2"},{"code":"a"},{"code":"1bad"},
    {"annotation_version":"unknown"},{"species":"NA"},{"assembly_version":""},
])
def test_missing_duplicate_and_relabelled_materials_fail(fields):
    taxa=assemblies()
    taxa[1].update(fields)
    with pytest.raises(ValueError):
        family.validate_taxa(taxa,"within_species")


@pytest.mark.parametrize("mode",["within_species","cross_species"])
def test_staging_preserves_explicit_mode_and_detects_metadata_disagreement(tmp_path,mode):
    taxa=assemblies()
    proj=dict(format="phytoflow.family/1",species=taxa,family_mode=mode)
    bundle=tmp_path/"project.zip"
    with zipfile.ZipFile(bundle,"w") as z:
        z.writestr("project.json",json.dumps(proj))
        z.writestr("family.hmm","unit-test")
        for name in "AB":
            z.writestr(name+".jsonl.gz",name)
    work=tmp_path/"work"
    work.mkdir()
    if mode=="cross_species":
        with pytest.raises(ValueError,match="mode mismatch"):
            projects.stage(work,"family",bundle,family_mode="within_species")
    else:
        projects.stage(work,"family",bundle,family_mode="within_species")
        stored=json.loads((work/"inputs/project.json").read_bytes())
        assert stored["family_mode"]==mode and stored["origin"]=="user_supplied"
    with pytest.raises(ValueError):
        family.validate_taxa(taxa[:1],"within_species")
