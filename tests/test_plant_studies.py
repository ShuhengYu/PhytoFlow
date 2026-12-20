"""Public case identity, offline replay, and distinction between binary calls and dosage."""

from __future__ import annotations

import io
import json
import zipfile
from hashlib import sha256

import pytest

from phytoflow import plant_studies as studies
from phytoflow.api.research import restore_inputs
from phytoflow.research.genomes import pan, panfamily
from phytoflow.research.tables import Inputs, Report

PAV = "group_id,A,B,C\ng1,1,0,1\ng2,NA,0,1\ng3,0,1,0\n"


def fingerprint(text):
    return sha256(text.encode()).hexdigest()


def test_attribution_survives_project_restore_without_installed_pack(
    tmp_path, monkeypatch
):
    monkeypatch.setattr(studies, "root", lambda: tmp_path)
    assert not studies.available()
    monkeypatch.setitem(
        studies.TABLE_HASHES,
        "pan",
        {"primary": fingerprint(PAV), "secondary": fingerprint("")},
    )
    original = Inputs(
        primary=PAV, analysis="pan", public_case="pan", matrix_type="presence"
    )
    report = Report(True)
    view = pan(original, report)
    blob = report.finish("pan", original, view)
    with zipfile.ZipFile(io.BytesIO(blob)) as archive:
        meta = json.loads(archive.read("manifest.json"))
        assert meta["study"]["table_sha256"] == studies.TABLE_HASHES["pan"]
        assert "PAV.tsv" in archive.namelist()
        assert "copy_number.tsv" not in archive.namelist()
        assert b"copies" not in archive.read("materials.tsv")
        assert b"positive_calls" in archive.read("classification.tsv")
        assert archive.read("spectrum.tsv").decode().splitlines()[1:] == [
            "1\t1\t3",
            "2\t1\t3",
            "3\t0\t3",
        ]
    restored = Inputs(**restore_inputs(blob))
    assert restored == original
    assert restored.public_source("pan")["name"] == studies.CITATIONS["pan"].name
    assert pan(restored, Report())["plot"]["binary"]
    original.primary += "g4,0,0,1\n"
    restored = restore_inputs(original.model_dump_json().encode())
    assert restored["public_case"] == "" and restored["matrix_type"] == "presence"


@pytest.mark.parametrize(
    "change",
    [
        {"primary": PAV + "g4,1,0,0\n"},
        {"secondary": "different"},
        {"synthetic": True},
        {"public_case": "other"},
        {"public_case": "family"},
    ],
)
def test_study_name_cannot_confer_attribution(change, monkeypatch):
    monkeypatch.setitem(
        studies.TABLE_HASHES,
        "pan",
        {"primary": fingerprint(PAV), "secondary": fingerprint("")},
    )
    data = Inputs(**({"public_case": "pan", "primary": PAV} | change))
    with pytest.raises(ValueError):
        data.public_source("pan")


def test_pack_rejects_changed_assets_and_changed_index(tmp_path, monkeypatch):
    monkeypatch.setattr(studies, "root", lambda: tmp_path)
    asset = tmp_path / "plant.tsv"
    asset.write_bytes(b"abcd")
    index = tmp_path / "index.json"
    index.write_text(
        json.dumps({asset.name: {"sha256": fingerprint("abcd"), "size": 4}})
    )
    monkeypatch.setattr(studies, "INDEX_SHA256", sha256(index.read_bytes()).hexdigest())
    assert studies.available()
    assert studies.asset(asset.name) == asset
    with pytest.raises(ValueError):
        studies.asset("../plant.tsv")
    asset.write_bytes(b"dcba")
    with pytest.raises(ValueError, match="checksum"):
        studies.asset(asset.name)
    index.write_text(
        json.dumps({asset.name: {"sha256": fingerprint("dcba"), "size": 4}})
    )
    assert not studies.available()
    with pytest.raises(ValueError, match="index checksum"):
        studies.asset(asset.name)


def test_binary_calls_validate_all_rows_including_excluded_samples():
    data = Inputs(
        primary=PAV + "g4,2,0,0\n", matrix_type="presence", exclude="A", subset="g1"
    )
    with pytest.raises(ValueError, match="Presence requires"):
        pan(data, Report())
    data.primary = PAV
    data.subset = ""
    data.secondary = "family,group_id\nF,g1"
    with pytest.raises(ValueError, match="copy counts"):
        panfamily(data, Report())


def test_study_ids_and_sources():
    assert studies.evidence_source("family") == "GCF_000001735.4"
    assert studies.evidence_source("matrix") == "GSE289280"
    assert studies.tool_for("rna_seed") == "rna"
    assert set(studies.TABLE_HASHES) <= set(studies.CITATIONS)
    assert all(
        r.name and r.zh and r.en and all(s.startswith("https://") for s in r.links)
        for r in studies.CITATIONS.values()
    )
    assert all(
        len(v) == 64 for row in studies.TABLE_HASHES.values() for v in row.values()
    )


def test_optional_pack_when_installed():
    """The default source checkout does not distribute the offline data pack."""
    if not (studies.root() / "index.json").is_file():
        return
    assert studies.available()
    index = studies.verified_index()
    assert set(studies.REFERENCE.values()) <= index.keys()
    for name in index:
        assert studies.asset(name).name == name
    for key in sorted(studies.TABLES):
        data = Inputs(**studies.research_input(key), public_case=key)
        assert (
            data.public_source(studies.tool_for(key))["name"]
            == studies.CITATIONS[key].name
        )
        assert (data.matrix_type == "presence") == (key == "pan")
    with pytest.raises(ValueError):
        studies.research_input("../pan")


@pytest.mark.parametrize(
    "name,unit,deg,expected",
    [
        ("cpm_matrix.tsv", "CPM", "a\t.002\t1.2\nb\tNA\t2\n", (1, 1, 0)),
        ("tpm_matrix.tsv", "TPM", "a\t.4\t1.2\n", (1, 0, 0)),
        ("unknown.tsv", None, "a\tNA\t0\n", (0, None, None)),
        ("unknown.tsv", None, None, (0, None, None)),
    ],
)
def test_linked_study_units_missing_tests(
    tmp_path, monkeypatch, name, unit, deg, expected
):
    import pandas as pd

    from phytoflow.core import gf_report_builder as gf

    matrix = tmp_path / name
    matrix.write_text("gene_id\tA\tB\na\t1\t2\nb\t0\t0\n")
    members = pd.DataFrame({"gene_id": ["a", "b"], "family_name": ["m1", "m2"]})
    result = None
    if deg is not None:
        result = tmp_path / "deg_results.tsv"
        result.write_text("gene_id\tpadj\tlog2FoldChange\n" + deg)
        (tmp_path / "reproducibility_bundle.json").write_text(
            json.dumps(
                {
                    "tool_versions": {
                        "local_effect_definition": "mean_log2_norm_plus_one_v2"
                    }
                }
            )
        )
    titles = []

    def save(fig, _):
        titles.extend(a.get_title() + " " + a.get_xlabel() for a in fig.axes)
        gf.plt.close(fig)
        return {}

    monkeypatch.setattr(gf, "_save_fig", save)
    _, stats = gf.plot_linked_expression_heatmap(
        matrix, result, {}, members, ["a", "b"], tmp_path / "plot"
    )
    assert stats["expression_unit"] == unit
    assert f"log₂({unit or 'value'} + 1)" in titles[0]
    assert stats["matched_genes"] == 2 and stats["all_zero_genes"] == 1
    assert (
        stats["tested_genes"],
        stats["family_deg_up"],
        stats["family_deg_down"],
    ) == expected
    assert stats["untested_genes"] == 2 - expected[0]
    if result:
        assert "Δ mean log₂" in titles[1]
        assert ("no finite tests" in titles[1]) == (expected[0] == 0)
    _, absent = gf.plot_linked_expression_heatmap(
        None, None, {}, members, ["a"], tmp_path / "none"
    )
    assert not absent["linked"] and absent.get("family_deg_up") is None


def test_offline_source_note_uses_curated_study_only():
    from phytoflow.core.report_study import study_note

    record = studies.CITATIONS["leaves"]
    params = {
        "input_type": "public",
        "public_study": {"name": record.name, "zh": "<script>bad</script>"},
    }
    bundle = {"parameters": params}
    note = study_note(bundle, "leaves")
    assert "PRJNA1222333" in note and "CPM" in note and "<script>" not in note
    assert not study_note(bundle, "tcp")
    params["input_type"] = "custom"
    assert not study_note(bundle, "leaves")


def test_linked_public_study_requires_matching_job_files_and_groups(tmp_path):
    from phytoflow.core.report_study import link_hashes, verified_leaf_link

    groups = {"s1": "Control", "s2": "Treatment"}
    (tmp_path / "sample_groups.json").write_text(json.dumps(groups))
    m, d = tmp_path / "cpm_matrix.tsv", tmp_path / "deg_results.tsv"
    m.write_text("matrix")
    d.write_text("statistics")
    params = {
        "input_type": "public",
        "public_study": {"name": studies.CITATIONS["leaves"].name},
        "linked_table_sha256": link_hashes(tmp_path),
    }
    (tmp_path / "reproducibility_bundle.json").write_text(
        json.dumps({"job_id": "leaf", "parameters": params})
    )
    assert "linked_public_study" in verified_leaf_link("leaf", m, d, groups)
    assert not verified_leaf_link("different", m, d, groups)
    assert not verified_leaf_link("leaf", m, d, {})
    assert not verified_leaf_link("leaf", m, None, groups)
    replot = tmp_path / "replots" / "changed"
    replot.mkdir(parents=True)
    changed = replot / d.name
    changed.write_bytes(d.read_bytes())
    copied_groups = replot / "sample_groups.json"
    copied_groups.write_bytes((tmp_path / "sample_groups.json").read_bytes())
    bundle = replot / "reproducibility_bundle.json"
    assert not verified_leaf_link("leaf", m, changed, groups)
    repeated = {
        "job_id": "leaf",
        "replot_of": "leaf",
        "parameters": {**params, "padj_threshold": 0.01},
    }
    bundle.write_text(json.dumps(repeated))
    assert "linked_public_study" in verified_leaf_link("leaf", m, changed, groups)
    changed.write_text("modified")
    assert not verified_leaf_link("leaf", m, changed, groups)
    changed.write_bytes(d.read_bytes())
    bundle.write_text(json.dumps({**repeated, "replot_of": "different"}))
    assert not verified_leaf_link("leaf", m, changed, groups)
    bundle.write_text(json.dumps(repeated))
    copied_groups.write_text("{}")
    assert not verified_leaf_link("leaf", m, changed, groups)
    d.write_text("replacement")
    assert not verified_leaf_link("leaf", m, d, groups)
