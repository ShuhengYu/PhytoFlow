"""Contract, provenance, study consistency and API tests for the plant research case library."""

import base64
import hashlib
import io
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
import pytest
from fastapi.testclient import TestClient
from PIL import Image

from phytoflow.api.app import create_app
from phytoflow.api.chart_restore import restore_chart
from phytoflow.api.research import chart_input
from phytoflow.charts.case_library import CASES, case_data, case_options
from phytoflow.charts.engine import ALL_RENDERERS, BioChartManager, auto_map_columns
from phytoflow.charts.plant_catalog import PLANT_IDS
from phytoflow.charts.replay_files import SOURCES
from phytoflow.charts.series_catalog import SETTINGS, STUDIES
from phytoflow.charts.series_data import SEEDS, series_tables
from phytoflow.charts.specs import CHART_SPEC_MAP
from phytoflow.main import _save_plant_case, _save_plant_study

ROOT = Path(__file__).resolve().parents[1]


def case_df(k):
    return BioChartManager.case_table(k).df


def test_270_plant_cases_are_deterministic_bilingual_and_auto_mapped():
    chart_ids = Counter(c["chart_id"] for c in CASES.values())
    assert len(CASES) == 270 and len(chart_ids) == 60 and len(PLANT_IDS) == 29
    assert chart_ids.keys() == CHART_SPEC_MAP.keys() == ALL_RENDERERS.keys()
    assert sum(not c.get("study") for c in CASES.values()) == 120 and min(chart_ids.values()) >= 3
    assert len({c["area_zh"] for c in CASES.values()}) == 7
    assert len({c["title_zh"] for c in CASES.values()}) == len(CASES)
    assert len({c["title_en"] for c in CASES.values()}) == len(CASES)
    assert STUDIES.keys() == SEEDS.keys() and len(STUDIES) == 15
    assert SETTINGS.keys() <= CASES.keys()
    assert {c["chart_id"] for c in CASES.values() if c.get("study")} == set(CHART_SPEC_MAP)
    normalized = set()
    for key, c in CASES.items():
        assert c["id"] == key and c["synthetic"] is True
        for label in ("title_zh", "title_en", "tip_zh", "tip_en", "area_zh", "area_en"):
            assert c[label].strip()
        spec = CHART_SPEC_MAP[c["chart_id"]]
        ds = BioChartManager.case_table(key)
        assert ds.source_meta["case_id"] == key and ds.source_meta["demo"]
        assert not ds.warnings and not ds.df.empty
        assert ds.filename == key + "_simulated.tsv"
        assert case_data(key) == case_data(key)
        mapping = auto_map_columns(spec, ds)
        for role in spec.roles:
            if role.required:
                assert mapping[role.key], (key, role.key)
        for opt in spec.options:
            if opt.key not in c["options"]:
                continue
            selected = c["options"][opt.key]
            if opt.choices:
                assert selected in dict(opt.choices)
            if opt.input_type == "number":
                assert opt.min_val <= selected <= opt.max_val
        assert case_options(key)["title"] == c["title_en"]
        normalized.add(hashlib.sha256(ds.df.to_csv(sep="\t", index=False).encode()).digest())
    assert len(normalized) == len(CASES)


def test_preview_files_are_decodable_and_distinct():
    parent = ROOT / "frontend" / "plant_cases"
    assert {p.stem for p in parent.glob("*.webp")} == CASES.keys()
    digests = set()
    for key in CASES:
        src = parent / (key + ".webp")
        digests.add(hashlib.sha256(src.read_bytes()).digest())
        with Image.open(src) as img:
            assert img.format == "WEBP" and 150 <= img.width <= 540 and 100 <= img.height <= 330
            img.load()
    assert len(digests) == len(CASES)


@pytest.mark.parametrize("study", list(STUDIES))
def test_study_export_is_a_closed_ten_step_sequence_with_matching_tables(study):
    steps = [c for c in CASES.values() if c.get("study") == study]
    assert [c["step"] for c in steps] == list(range(1, 11))
    assert len({c["chart_id"] for c in steps}) == 10
    assert all(c["method_en"] and c["method_zh"] and c["study_tip_en"] and c["study_tip_zh"] for c in steps)
    before = series_tables(study)
    series_tables.cache_clear()
    assert before == series_tables(study)
    archive = BioChartManager.study_archive(study)
    assert archive == BioChartManager.study_archive(study)
    with ZipFile(io.BytesIO(archive)) as z:
        assert z.testzip() is None and len(z.namelist()) == 12
        data = json.loads(z.read("inputs.json"))
        assert data["synthetic"] and data["study"] == study
        assert "模拟" in z.read("README.txt").decode("utf-8-sig")
        for entry, step in zip(data["inputs"], steps, strict=True):
            assert entry["id"] == step["id"]
            raw = z.read(entry["filename"])
            assert raw.startswith(b"\xef\xbb\xbf")
            assert hashlib.sha256(raw).hexdigest() == entry["file_sha256"]
            assert raw == case_df(step["id"]).to_csv(index=False, sep="\t", lineterminator="\r\n").encode(
                "utf-8-sig"
            )


@pytest.mark.parametrize("study", ["rice", "potato"])
def test_gene_ids_boundaries_and_complete_members_are_consistent(study):
    a = case_df("volcano_plot-" + study).set_index("gene_id")
    b = case_df("ma_plot-" + study).set_index("gene_id")
    pair = case_df("effect_concordance-" + study).set_index("gene_id")
    assert (pair.effect_a == a.log2FoldChange).all() and (pair.padj_a == a.padj).all()
    assert (b.log2FoldChange == (pair.effect_a if study == "rice" else pair.effect_b)).all()
    hits = set(a[(a.padj.astype(float) < 0.05) & (a.log2FoldChange.astype(float).abs() >= 1)].index)
    long = case_df("enrichment_map-" + study)
    assert set(long.gene_id) <= hits
    indexed = case_df("enrich_bubble-" + study).set_index("term_name")
    for name, group in long.groupby("description"):
        n = len(set(group.gene_id))
        assert n == int(indexed.loc[name, "count"]) and set(group["count"]) == {str(n)}
        assert float(indexed.loc[name, "rich_factor"]) == pytest.approx(
            n / int(indexed.loc[name, "set_size"])
        )
        assert set(group.padj) == {indexed.loc[name, "padj"]}
    flow = case_df("categorical_chord-" + study)
    assert flow[flow.source == ("Root" if study == "rice" else "Cold")].weight.astype(int).sum() == len(hits)
    if study == "potato":
        assert case_df("sankey_alluvial-potato").Value.astype(int).sum() == len(a)


@pytest.mark.parametrize("key", ["maize", "tea"])
def test_association_views_reuse_the_same_markers_and_ld(key):
    full = case_df("gwas_manhattan-" + key).set_index("SNP")
    qq = case_df("gwas_qq-" + key).set_index("SNP")
    assert full.P.equals(qq.P)
    local = case_df("regional_assoc-" + key).set_index("marker")
    assert local.pval.equals(full.loc[local.index, "P"].rename_axis("marker"))
    assert local.position.tolist() == full.loc[local.index, "BP"].tolist()
    lead = local[local.lead == "1"].index.item()
    assert lead == full.P.astype(float).idxmin()
    h = case_df("haplotype_tile-" + key)
    allele = h.pivot(index="haplotype", columns="marker", values="allele")
    counts = h.groupby("haplotype").lines.first().astype(int).loc[allele.index]
    X = np.repeat((allele == "A").to_numpy().astype(float), counts, axis=0)
    squared = pd.DataFrame(np.corrcoef(X.T) ** 2, index=allele.columns, columns=allele.columns)
    pairs = case_df("ld_triangle-" + key)
    for row in pairs.itertuples():
        assert float(row.r2) == pytest.approx(squared.loc[row.marker_a, row.marker_b], abs=1e-10)
    assert np.allclose(squared.loc[lead, local.index], local.r2.astype(float))


def test_shared_group_totals_and_missing_plot_carry_through_to_linked_views():
    occupancy = case_df("pan_core_curve-canola")
    n = occupancy.families.astype(int).sum()
    pie = case_df("pie_donut-canola").set_index("Category").Count.astype(int)
    assert pie.sum() == n and pie["Core"] == int(occupancy.families.iloc[-1])
    assert case_df("nested_treemap-canola").weight.astype(int).sum() == n
    freq = case_df("stacked_bar-canola")
    assert (freq.Count.astype(int).groupby(freq.Sample).sum() == n).all()
    plots = case_df("field_layout-wheat")
    assert len(plots) == 48 and (plots.value == "").sum() == 1
    assert len(case_df("reaction_norm-wheat")) == 4 * 48 - 1
    pairs = case_df("paired_change-wheat")
    assert pairs.pair_id.nunique() == 32 and (pairs.value == "").sum() == 1


def test_cotton_edge_counts_and_cabbage_gene_ids_are_shared_across_figures():
    edges = case_df("interaction_network-cotton")
    assert len(edges) == case_df("categorical_chord-cotton").weight.astype(int).sum()
    genes = case_df("chrom_map-cabbage")
    cis = case_df("cis_track-cabbage")
    tips = case_df("annotated_tree-cabbage")
    assert set(genes.gene_id) == set(cis.gene_id) == set(tips[tips.group != ""].child)
    counts = case_df("sequence_logo-cabbage")[list("ACGT")].astype(int)
    assert (counts.sum(axis=1) == (cis.motif == "M1").sum()).all()


def test_api_case_and_study_authentication_and_independent_downloads(tmp_path):
    app = create_app(data_dir=tmp_path, api_token="case-validation")
    client = TestClient(app)
    headers = {"X-PhytoFlow-Token": "case-validation"}
    case = "annotated_matrix-rice"
    url = f"/api/charts/cases/{case}"
    assert client.post(url).status_code == 401
    query = "?token=" + app.state.file_token
    assert client.post(url + query).status_code == 401
    info = client.get("/api/charts/catalog", headers=headers).json()
    assert len(info["plant_cases"]) == 270 and info["total"] == 60
    item = client.post(url, headers=headers).json()
    data = item["dataset"]
    assert data["source_meta"]["case_id"] == case
    assert data["source_meta"]["synthetic"] is True
    for path in [f"/api/charts/file/case/{case}", "/api/charts/file/study/rice"]:
        assert client.get(path).status_code == 401
        r = client.get(path + query)
        assert r.status_code == 200
        if path.endswith("/rice"):
            assert r.content == BioChartManager.study_archive("rice")
        else:
            assert r.content == case_df(case).to_csv(sep="\t", index=False, lineterminator="\r\n").encode(
                "utf-8-sig"
            )
    for kind in ["case", "study"]:
        assert client.get(f"/api/charts/file/{kind}/missing" + query).status_code == 404
    assert client.post("/api/charts/cases/unknown", headers=headers).status_code == 404


@pytest.mark.parametrize("key", ["../samples", "C:/extra", "case.tsv", "", None])
def test_native_case_download_has_no_path_input(key):
    with pytest.raises(ValueError):
        _save_plant_case(None, None, BioChartManager, key)
    with pytest.raises(ValueError):
        _save_plant_study(None, None, BioChartManager, key)


def test_native_case_and_study_save_only_to_user_choice(tmp_path):
    class Picker:
        selection = None

        def create_file_dialog(self, _dialog, *, directory, save_filename):
            self.suggested = save_filename
            return self.selection

    picker = Picker()
    assert not _save_plant_case(picker, None, BioChartManager, "cis_track-a")
    assert not list(tmp_path.iterdir())
    target = tmp_path / "my-input.tsv"
    picker.selection = [target]
    assert _save_plant_case(picker, None, BioChartManager, "cis_track-a")
    assert picker.suggested.endswith("_simulated.tsv")
    assert target.read_bytes().startswith(b"\xef\xbb\xbf")
    picker.selection = str(tmp_path / "inputs.zip")
    assert _save_plant_study(picker, None, BioChartManager, "cotton")
    assert Path(picker.selection).read_bytes() == BioChartManager.study_archive("cotton")


def test_imported_job_and_base64_tree_offer_an_editable_edge_table(tmp_path):
    manager = BioChartManager(tmp_path)
    raw = b"((At01:0.1,At02:0.2):0.1,At03:0.8);"
    src = tmp_path / "phylogeny.nwk"
    src.write_bytes(raw)
    job = manager.import_job_file(job_id="run1", job_name="tree", file_path=src, chart_id="annotated_tree")
    upload = manager.parse_upload(
        chart_id="annotated_tree", filename="a.treefile", content_b64=base64.b64encode(raw).decode()
    )
    assert job["source_kind"] == "job" and upload["source_kind"] == "upload"
    assert job["source_meta"]["tips"] == 3
    assert upload["tree_tsv"] == job["tree_tsv"] and "At02" in job["tree_tsv"]
    assert job["source_meta"]["newick_sha256"] == hashlib.sha256(raw).hexdigest()


def test_research_projection_keeps_all_observations_and_only_required_columns():
    raw = "private,sequence,assembly,length\n" + "\n".join(f"omit,c{i},A,{110 + i}" for i in range(165))
    tsv = chart_input("assembly_nx", raw)
    assert (
        len(tsv.splitlines()) == 166 and "omit" not in tsv and tsv.startswith("assembly\tcontig\tlength_bp")
    )
    assert (
        chart_input("ecdf", "species\tgene_id\tlength_aa\tother\nBr\t001\t300\tomit")
        == "group\tgene_id\tvalue\nBr\t001\t300\n"
    )
    with pytest.raises(ValueError):
        chart_input("ma_plot", raw)


def test_forged_case_label_cannot_link_unrelated_data_to_example(tmp_path):
    manager = BioChartManager(tmp_path)
    opened = manager.load_case("ecdf-pine")
    ds = opened["dataset"]
    r = manager.render_chart(
        chart_id=opened["chart_id"],
        dataset_id=ds["dataset_id"],
        mapping=ds["suggested_mapping"],
        options=dict(opened["options"], dpi=120),
    )
    original = manager.resolve_render_file(r["render_id"], "zip")
    assert restore_chart(original.read_bytes(), manager)["dataset"]["source_meta"]["case_id"] == "ecdf-pine"
    changed = io.BytesIO()
    with ZipFile(original) as src, ZipFile(changed, "w") as dest:
        recipe = json.loads(src.read("recipe.json"))
        recipe["source_meta"]["case_id"] = "ecdf-wheat"
        for name in src.namelist():
            dest.writestr(name, json.dumps(recipe) if name == "recipe.json" else src.read(name))
    reopened = restore_chart(changed.getvalue(), manager)
    assert "case_id" not in reopened["dataset"]["source_meta"]


@pytest.mark.parametrize("example", ["enrichment_map-rice", "annotated_tree-pepper", "upset_plot-b"])
def test_portable_runtime_in_isolated_interpreter(tmp_path, example):
    manager = BioChartManager(tmp_path)
    case = manager.load_case(example)
    ds = case["dataset"]
    result = manager.render_chart(
        chart_id=case["chart_id"],
        dataset_id=ds["dataset_id"],
        mapping=ds["suggested_mapping"],
        options=dict(case["options"], dpi=120),
    )
    folder = tmp_path / "replay"
    with ZipFile(manager.resolve_render_file(result["render_id"], "zip")) as arc:
        assert all("runtime/" + item in arc.namelist() for item in SOURCES)
        arc.extractall(folder)
    subprocess.run(
        [sys.executable, "-I", "-B", str(folder / "reproduce_chart.py")], cwd=tmp_path, check=True, timeout=80
    )
    assert (folder / "reproduced" / (case["chart_id"] + ".png")).read_bytes() == (
        folder / (case["chart_id"] + ".png")
    ).read_bytes()
