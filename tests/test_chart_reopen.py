"""Data-only opening of local chart bundles. No restore path executes included code."""

from __future__ import annotations

import io
import json
import stat
from zipfile import ZipFile, ZipInfo

import pytest
from fastapi.testclient import TestClient

from phytoflow.api.app import create_app
from phytoflow.api.chart_restore import restore_chart
from phytoflow.charts.engine import BioChartManager
from phytoflow.core.archive_data import DataArchive, digest, json_object


def archive(items):
    buf = io.BytesIO()
    with ZipFile(buf, "w") as z:
        for key, value in items.items():
            z.writestr(key, value)
    return buf.getvalue()


def bundle():
    raw = b"group\tmember\r\nA\t001\r\nA\tNA\r\nB\t001\r\n"
    plotted = b"an original plot table"
    recipe = {
        "chart_id": "network_venn",
        "phytoflow_version": "0.6.0a2",
        "options": {"format": "long", "view": "matrix", "dpi": 120},
        "input_sha256": digest(raw),
        "plot_data_sha256": digest(plotted),
        "table_shape": [3, 2],
        "mapping": {"group": "group", "member": "member", "sets": []},
        "source_meta": {"demo": True, "untrusted": "ignore me"},
        "source_filename": r"C:\people\private\table.tsv",
    }
    return recipe, {
        "input_data.tsv": raw,
        "network_venn_plot_data.tsv": plotted,
        "reproduce_chart.py": b"raise RuntimeError('not data')",
    }


@pytest.mark.parametrize(
    "field,value",
    [
        ("input_sha256", "0" * 64),
        ("plot_data_sha256", "1" * 64),
        ("plot_data_sha256", None),
        ("table_shape", [2, 2]),
        ("table_shape", [200001, 2]),
        ("table_shape", [True, 2]),
        ("chart_id", "missing"),
        ("phytoflow_version", "<svg>"),
        ("import_warnings", ["truncated"]),
        ("options", {"width": 99}),
        ("options", {"palette": "missing"}),
        ("options", {"dpi": True}),
        ("options", {"view": "unknown"}),
        ("options", {"title": "title\nnew"}),
        ("options", {"format": "auto", "execute": False}),
        ("options", {"_job_chrom_lengths": {"A": -1}}),
        ("source_meta", "bad"),
        ("mapping", {"bad_role": "member"}),
        ("mapping", {"group": "not_present"}),
        ("mapping", {"sets": ["group", "group"]}),
    ],
)
def test_bad_recipes_and_digests_fail_before_caching(tmp_path, field, value):
    manager = BioChartManager(tmp_path)
    recipe, files = bundle()
    recipe[field] = value
    with pytest.raises(ValueError):
        restore_chart(archive({**files, "recipe.json": json.dumps(recipe)}), manager)
    assert not manager._datasets and not manager._renders


def test_selected_zip_members_only_no_extraction_no_code_execution(tmp_path):
    recipe, files = bundle()
    manager = BioChartManager(tmp_path)
    data = restore_chart(archive({**files, "recipe.json": json.dumps(recipe)}), manager)
    assert data["dataset"]["filename"] == "table.tsv"
    assert data["dataset"]["source_meta"]["demo"]
    assert "untrusted" not in data["dataset"]["source_meta"]
    assert not list(tmp_path.rglob("*.py"))
    assert manager.get_dataset(data["dataset"]["dataset_id"]).df["member"].tolist() == ["001", "NA", "001"]


def test_from_recent_and_restored_render_are_equivalent_and_editable(tmp_path):
    app = create_app(data_dir=tmp_path, api_token="test")
    client = TestClient(app)
    assert client.post("/api/charts/reopen", content=b"a").status_code == 401
    client.headers.update({"X-PhytoFlow-Token": "test"})
    route = "/api/charts/"
    assert client.post(route + "reopen/ch_expired").status_code == 404
    assert client.post(route + "reopen", content=b"bad").status_code == 400
    assert (
        client.post(route + "reopen", content=b"x", headers={"content-length": "51000000"}).status_code == 413
    )
    demo = client.post(route + "demo/genome_circos").json()
    original = client.post(
        route + "render",
        json={
            "chart_id": "genome_circos",
            "dataset_id": demo["dataset_id"],
            "options": {"dpi": 120, "title": "Example", "genes": "WRKY1\nWRKY5", "palette": "nature"},
            "mapping": demo["suggested_mapping"],
        },
    ).json()
    assert original["stats"]["highlighted_loci"] == 2
    recent = client.post(route + "reopen/" + original["render_id"]).json()
    buf = client.get(original["files"]["zip"]).content
    upload = client.post(route + "reopen", content=buf).json()
    assert recent["options"] == upload["options"]
    assert recent["mapping"] == upload["mapping"] and recent["options"]["genes"] == "WRKY1\nWRKY5"
    rp = client.post(
        route + "render",
        json={
            "dataset_id": recent["dataset"]["dataset_id"],
            "chart_id": recent["chart_id"],
            "options": recent["options"],
            "mapping": recent["mapping"],
        },
    ).json()
    assert rp["input_sha256"] == original["input_sha256"]
    assert rp["plot_data_sha256"] == original["plot_data_sha256"]
    assert rp["render_id"] != original["render_id"]
    assert buf == client.get(original["files"]["zip"]).content


@pytest.mark.parametrize(
    "raw",
    [
        b"[]",
        b'{"a":0,"a":1}',
        b'{"a": NaN}',
        b'{"a":1e309}',
        b'{"x":"\\ud800"}',
        b'{"n":' + b"[" * 20 + b"]" * 20 + b"}",
    ],
)
def test_json_rejects_nonfinite_duplicate_invalid_or_deep_data(raw):
    with pytest.raises(ValueError):
        json_object(raw)


def test_archive_constraints_for_both_project_types():
    link = ZipInfo("notes")
    link.create_system = 3
    link.external_attr = (stat.S_IFLNK | 0o777) << 16
    for name in ("../outside", r"..\outside", "/root", "C:file", link):
        with pytest.raises(ValueError):
            DataArchive(archive({name: b"text"}))
    with pytest.raises(ValueError):
        DataArchive(archive({"A": "1", "a": "2"}))
    with pytest.raises(ValueError):
        DataArchive(archive({"a": "1234"}), max_bytes=2)
    with pytest.raises(ValueError):
        DataArchive(archive({"a": "1", "b": "2"}), max_entries=1)
    with DataArchive(archive({"x": b"12"})) as data:
        assert data.read("x", 2) == b"12"
        with pytest.raises(ValueError):
            data.read("x", 1)
        with pytest.raises(ValueError):
            data.read("y", 20)
        with pytest.raises(ValueError):
            data.read("x", 3, "0" * 64)


def test_private_session_cache_never_removes_neighbouring_results(tmp_path):
    first = BioChartManager(tmp_path, session=True)
    second = BioChartManager(tmp_path, session=True)
    saved = tmp_path / "biocharts" / "kept.tsv"
    saved.write_text("saved")

    def write(folder):
        data = folder / "table.tsv"
        data.write_text("IDs")
        return data

    one = first.export_evidence("table", write)
    two = second.export_evidence("table", write)
    assert first.root != second.root
    assert not first.resolve_render_file(two["render_id"], "table")
    assert first.resolve_render_file(one["render_id"], "table").is_file()
    first.close()
    first.close()
    assert not first.root.exists()
    assert second.resolve_render_file(two["render_id"], "table").read_text() == "IDs"
    second.close()
    assert saved.read_text() == "saved"


@pytest.mark.parametrize("settings,expected", [({}, "raw"), ({"p_adjust": "bh"}, "bh"), ({"p_adjust": "raw"}, "raw")])
def test_correlation_replay_keeps_legacy_star_interpretation(tmp_path, settings, expected):
    matrix = b"A\tB\r\n3\t1\r\n1\t3\r\n2\t1\r\n"
    recipe = dict(chart_id="corr_heatmap", phytoflow_version="0.7.0a3", options=settings,
                  input_sha256=digest(matrix), table_shape=[3, 2], mapping={"features": ["A", "B"]})
    restored = restore_chart(archive({"recipe.json": json.dumps(recipe), "input_data.tsv": matrix}),
                             BioChartManager(tmp_path))
    assert restored["options"]["p_adjust"] == expected
