"""Input contracts and exact row identity in chart handoffs."""
from __future__ import annotations

import json
import zipfile
from pathlib import Path

import pytest
from pydantic import ValidationError

from phytoflow.comparative import formats, pack
from phytoflow.core.models import JobConfig, PreflightRequest
from phytoflow.research.tables import Inputs as ResearchInputs
from phytoflow.evidence.analysis import Inputs, Settings, Study
from phytoflow.evidence.inputs import parse_source
from phytoflow.evidence.report import export_project, restore_project


def test_registry_has_unique_bilingual_formats_without_requiring_data_pack(monkeypatch):
    monkeypatch.setattr(pack,"available",lambda:False)
    rows = json.loads(Path(formats.__file__).with_name("schema.json").read_bytes())
    index = formats.catalog()
    assert rows == index and len({s["id"] for s in rows}) == len(rows) == 56
    assert {"asm_files", "asm_hifi_fastq", "depth_bams", "depth_targets_bed", "depth_reference_bed",
            "gsea_ranks", "gsea_sets", "rna_design"} <= set(formats.SCHEMA)
    assert {"hap_targets", "hap_sequences", "hap_motifs", "hap_traits",
            "sv_vcf", "sv_bed", "sv_targets", "sv_genotypes", "sv_expression"} <= set(formats.SCHEMA)
    assert {"pan_scores","pan_distances","pan_intersections"} <= set(formats.SCHEMA)
    assert {"pan_features","pan_terms","pan_map","absence_targets","micro_targets","micro_homology"} <= set(formats.SCHEMA)
    assert set(formats.MODULES)=={s["module"] for s in rows}
    for item in rows:
        assert len(item["title"])==len(item["meaning"])==2
        assert all(item["title"]+item["meaning"])
        assert set(item["key"]) <= set(item["fields"])
        if "repeat_key" in item:
            assert item["repeat_key"] in item["optional"]
    assert {k:formats.SCHEMA[k]["unit"] for k in ["tpm","cpm","counts"]} == {
        "tpm":"TPM","cpm":"CPM","counts":"counts",
    }


COUNTS = "gene_id\ts1\ts2\ng\t0\t3"
DESIGN = "sample_id\tcondition\ns2\ttreatment\ns1\treference"


def test_design_matches_by_id_and_excerpt_cannot_claim_a_complete_analysis():
    assert formats.validate_counts(COUNTS,DESIGN,"counts")["scope"]=="format_only"
    with pytest.raises(ValueError):
        formats.validate_counts(COUNTS,DESIGN.replace("s2","s3"),"counts")
    with pytest.raises(ValueError):
        formats.validate_counts(COUNTS,DESIGN.replace("s2","s1"),"counts")


@pytest.mark.parametrize("unit",["TPM","CPM","RPKM"])
def test_normalized_data_never_enters_count_fit(unit):
    with pytest.raises(ValueError):
        formats.validate_counts(COUNTS,DESIGN,unit)
    with pytest.raises(ValidationError):
        ResearchInputs(primary=COUNTS,secondary=DESIGN,analysis="rna",unit=unit)
    with pytest.raises(ValidationError):
        JobConfig(job_name="test",plugin_id="plant-rnaseq",input_type="matrix",unit=unit)
    with pytest.raises(ValidationError):
        PreflightRequest(input_type="matrix",unit=unit)


@pytest.mark.parametrize("value",["NA","-1","0.3","nan","infinity","","1e9","2147483648"])
def test_integer_count_limits(value):
    with pytest.raises(ValueError):
        formats.check("counts",COUNTS[:-1]+value,"counts")


@pytest.mark.parametrize("name,unit",[("tpm","TPM"),("cpm","CPM")])
def test_nonnegative_display_units_are_distinct(name,unit):
    data=COUNTS[:-1]+"3.5"
    assert formats.check(name,data,unit)["records"]==1
    with pytest.raises(ValueError):
        formats.check(name,data)
    with pytest.raises(ValueError):
        formats.check(name,data.replace("3.5","-0.2"),unit)


def test_sample_ids_are_conditional_and_never_invented():
    text = "accession\tlocus_id\tgene_id\tsubgenome\ttissue\tcondition\tunit\texpression"
    row = "a\tl\tg\tA\tleaf\tx\tTPM\t1"
    assert formats.check("expression",text+"\n"+row)["records"]==1
    with pytest.raises(ValueError,match="sample_id"):
        formats.check("expression",text+"\n"+row+"\n"+row)
    for second in ("s1","NA"):
        with pytest.raises(ValueError,match="sample_id"):
            formats.check("expression",text+"\tsample_id\n"+row+"\ts1\n"+row+"\t"+second)
    assert formats.check("expression",text+"\tsample_id\n"+row+"\ts1\n"+row+"\ts2")["records"]==2


def test_repeated_member_requires_a_distinct_analysis_and_contrast():
    raw=("accession\tlocus_id\tgene_id\tworkflow\tcontrast\tlog2FoldChange\tpadj\n"
         "a\tl\tg\tfit1\tA-B\t1.4\t0.01\na\tl\tg\tfit2\tA-B\t2.1\tNA")
    assert formats.check("linked_deg",raw)["records"]==2
    with pytest.raises(ValueError):
        formats.check("linked_deg",raw.replace("fit2","fit1"))


def study_inputs():
    def fit(text):
        return parse_source("fit","genes.tsv",("gene_id\tlog2FoldChange\tpadj\n"+text).encode())
    a=fit("A\t1\t.01\nB\t2\t.02\nC\t-2\t.01\nD\t-3\tNA\nE\t0\t.3")
    b=fit("A\t2\t.02\nB\t3\t.01\nC\t2\t.2\nD\t-2\t.02\nX\t2\t.01")
    matrix=parse_source("matrix","expr.tsv",b"gene_id\tp\tq\nA\t0\t3\nB\t0\t8\nC\t0\t40\nD\t0\t100",
                        {"unit":"CPM"})
    return Inputs((a,b),matrix=matrix)


def test_lock_aligns_both_pictures_and_keeps_all_memberships(tmp_path):
    raw=study_inputs()
    separate=Study(raw,Settings(labels=["left","right"],top=2))
    assert list(separate.heat_values().index)==["D","C"]
    assert separate.profile["displayed_intersection"]==0
    assert separate.detail("D")["A_state"]=="untested"
    assert separate.detail("E")["B_state"]=="absent"
    assert separate.detail("C")["B_state"]=="other"
    lock=Study(raw,Settings(labels=["left","right"],top=2,lock_rows=True))
    for k in ["shared","common_tested","union","patterns","fit_ids"]:
        assert lock.summary[k]==separate.summary[k]
    assert lock.detail("C")["selection"]=="not_shared"
    assert lock.profile["unit"]=="CPM"
    path=export_project(lock,tmp_path)
    with zipfile.ZipFile(path) as z:
        selection=json.loads(z.read("row_selection.json"))
        assert selection["heatmap_ids"]==["B","A"] and selection["lock_rows"]
        assert selection["selection"]["unit"]=="CPM"
    data,cfg,_=restore_project(path.read_bytes())
    assert data.matrix.metadata["unit"]=="CPM" and cfg.lock_rows
    for st in (lock,Study(data,cfg)):
        table=st.for_workbench("network_venn")[0]
        heat=st.for_workbench("radial_heatmap")[0]
        assert list(heat["gene_id"])==["B","A"]
        for _,group in table.groupby("group"):
            assert group.member.tolist()==list(heat["gene_id"])


def test_lock_requires_multiple_fits_and_an_expression_matrix():
    inputs=study_inputs()
    with pytest.raises(ValueError):
        Study(Inputs(inputs.fits),Settings(labels=["a","b"],lock_rows=True))
    with pytest.raises(ValueError):
        Study(Inputs(inputs.fits[:1],matrix=inputs.matrix),Settings(labels=["a"],lock_rows=True))
