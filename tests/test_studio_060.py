"""Exercise transformations and failure cases as well as the gallery export smoke tests."""

import csv
import hashlib
import json
from zipfile import ZipFile

import matplotlib.pyplot as plt
import pytest
from fastapi.testclient import TestClient

from phytoflow.api.app import create_app
from phytoflow.charts.anchor_import import join_anchors, pairs
from phytoflow.charts.engine import ALL_RENDERERS, BioChartManager
from phytoflow.charts.studio_catalog import STUDIO_IDS

COORDS = """gene\tgenome\tchr\tlength\tstart\tend\tstrand
00123\tA\tA01\t1000000\t17800\t17999\t+
NA\tB\tB01\t200000\t34567\t35001\t-
"""
LINKS = {
    "mcscanx": "## Alignment 0: score=14 N=1 A01&B01 minus\n  0-  0:\t00123\tNA\t1e-10",
    "jcvi": "###\n00123\tNA\t70",
    "wgdi": "# Alignment 1: score=1\n00123 1 NA 12 -",
}


@pytest.fixture
def manager(tmp_path):
    return BioChartManager(tmp_path)


def draw(manager, key, source=None, *, mapping=None, **options):
    if isinstance(source, str):
        data = manager.parse_upload(chart_id=key, content_text=source)
    elif source is None:
        data = manager.load_demo(key)
    else:
        data = source
    return manager.render_chart(
        chart_id=key,
        dataset_id=data["dataset_id"],
        mapping=data["suggested_mapping"] if mapping is None else mapping,
        options={"dpi": 120, **options},
    )


@pytest.mark.parametrize("fmt", LINKS)
def test_gene_ranks_are_not_base_pairs(manager, fmt):
    data = manager.load_anchors(fmt, LINKS[fmt], COORDS)
    df = manager.get_dataset(data["dataset_id"]).df
    assert list(df.loc[0, ["gene_a", "gene_b", "start_a", "start_b"]]) == ["00123", "NA", "17800", "34567"]
    res = draw(manager, "synteny_atlas", data, view="local")
    assert res["inspector"]["rows"] == [["00123", "A01:17800-17999 +", "NA", "B01:34567-35001 -"]]
    with ZipFile(manager.resolve_render_file(res["render_id"], "zip")) as z:
        recipe = json.loads(z.read("recipe.json"))
        assert recipe["summary"]["anchors"] == 1
        assert recipe["source_meta"]["pairs_sha256"] == hashlib.sha256(LINKS[fmt].encode()).hexdigest()
        assert recipe["input_sha256"] == hashlib.sha256(z.read("input_data.tsv")).hexdigest()
        assert b"<text" in z.read("synteny_atlas.svg")


def test_anchor_limit_and_large_file():
    assert sum(1 for _ in pairs("###\n" + "a b\n" * 100_000, "jcvi")) == 100_000
    with pytest.raises(ValueError, match="100,000"):
        list(pairs("###\n" + "a b\n" * 100_001, "jcvi"))


def test_self_axes_and_partial_lengths(manager):
    coords = "gene\tgenome\tchr\tstart\tend\nx\tG\tC01\t9\t10\ny\tG\tC01\t40\t50\nz\tG\tC01\t1\t5\n"
    ds = manager.load_anchors("jcvi", "###\nx y\nz x\n###\nx y\n", coords)
    assert ds["source_meta"]["self_comparison"] and ds["source_meta"]["rank_only"]
    result = draw(manager, "synteny_atlas", ds, view="dots")
    rows = plot_rows(manager, result)
    assert len(rows) == 3 and rows[0]["rank_a"] == "2" and rows[1]["rank_b"] == "1"
    assert {rows[0]["genome_a"], rows[0]["genome_b"]} == {"G [A]", "G [B]"}
    with pytest.raises(ValueError):
        draw(manager, "synteny_atlas", ds, scale="bp")
    partial = "block\tgenome_a\tchr_a\tstart_a\tlength_a\tgenome_b\tchr_b\tstart_b\n1\tX\tA\t19\t\tY\tY\t3\n2\tX\tA\t1\t10\tY\tY\t5\n"
    with pytest.raises(ValueError, match="exceeds"):
        draw(manager, "synteny_atlas", partial, scale="rank")


def test_window_pages(manager):
    ds = manager.load_demo("synteny_atlas")
    batches = []
    for pos, n in [(0, 3), (3, 3), (6, 1)]:
        result = draw(manager, "synteny_atlas", ds, view="local", focus="B02", offset=pos, window=3)
        assert result["inspector"]["pager"] == {"offset": pos, "limit": 3, "count": n, "total": 7}
        batch = plot_rows(manager, result)
        assert len(batch) == n
        batches.extend(batch)
    entire = plot_rows(manager, draw(manager, "synteny_atlas", ds, view="local", focus="B02"))
    assert batches == entire
    with pytest.raises(ValueError, match="Offset"):
        draw(manager, "synteny_atlas", ds, view="local", focus="B02", offset=7)


def test_import_errors_are_client_errors(tmp_path):
    client = TestClient(create_app(data_dir=tmp_path))

    def submit(fmt, links, coordinates):
        return client.post(
            "/api/charts/anchors", json={"format": fmt, "links": links, "coordinates": coordinates}
        )

    assert submit("wgdi", LINKS["wgdi"], COORDS).status_code == 200
    assert submit("other", LINKS["wgdi"], COORDS).status_code == 400
    assert submit("mcscanx", LINKS["mcscanx"].replace("0-", "1-"), COORDS).status_code == 400
    assert submit("jcvi", "00123 NA", COORDS).status_code == 400
    assert "Missing coordinate" in submit("jcvi", "###\n00123 unknown", COORDS).json()["detail"]
    with pytest.raises(ValueError, match="unique"):
        join_anchors("jcvi", LINKS["jcvi"], COORDS + COORDS.splitlines()[1] + "\n")


@pytest.mark.parametrize("view", ["ribbons", "dots", "local"])
def test_block_focus_across_views(manager, view):
    res = draw(manager, "synteny_atlas", view=view, scale="rank", focus="B02")
    assert res["stats"] == {"anchors": 84, "blocks": 12, "filtered": 0, "focus": "B02"}
    assert len(res["inspector"]["rows"]) == 7
    assert all(0 <= x <= 1 and 0 <= y <= 1 for x, y, _ in res["inspector"].get("points", []))


@pytest.mark.parametrize(
    "change,reason",
    [
        ({"length_a": "9999999999"}, "conflicting chromosome lengths"),
        ({"start_b": "0"}, "integer"),
        ({"strand_a": "forward"}, "Strand"),
        ({"start_a": "3.2"}, "integer"),
        ({"end_a": "1"}, "start"),
        ({"chr_b": "extra"}, "one chromosome pair"),
    ],
)
def test_bad_loci_are_never_silently_dropped(manager, change, reason):
    ds = manager.load_demo("synteny_atlas")
    df = manager.get_dataset(ds["dataset_id"]).df
    for key, val in change.items():
        df.at[0, key] = val
    with pytest.raises(ValueError, match=reason):
        draw(manager, "synteny_atlas", ds)


def test_min_pairs_and_order(manager):
    with pytest.raises(ValueError, match="minimum"):
        draw(manager, "synteny_atlas", min_pairs=8)
    with pytest.raises(ValueError, match="order"):
        draw(manager, "synteny_atlas", order="missing,A,B")
    with pytest.raises(ValueError, match="Unknown or filtered"):
        draw(manager, "synteny_atlas", focus="B00")


def test_circos_requires_real_lengths(manager, tmp_path):
    text = "chrom\tstart\tend\tgene_id\nA\t15\t20\tG1\n"
    with pytest.raises(ValueError, match="Supply chromosome length"):
        draw(manager, "genome_circos", text, _job_chrom_lengths={"A": 20})
    p = tmp_path / "family_members.tsv"
    p.write_text(text, encoding="utf8")
    (tmp_path / "structure_metadata.json").write_text('{"chrom_lengths":{"A":5010}}', encoding="utf8")
    ds = manager.import_job_file(job_id="job", job_name="example", file_path=p, chart_id="genome_circos")
    res = draw(manager, "genome_circos", ds)
    recipe = json.loads(manager.resolve_render_file(res["render_id"], "recipe").read_text(encoding="utf8"))
    assert recipe["options"]["_job_chrom_lengths"] == {"A": 5010}
    assert res["stats"]["chromosomes"] == 1


def test_circos_links_and_track_order(manager):
    res = draw(manager, "genome_circos", tracks="bar_heat", links=False, focus="A01")
    assert res["stats"]["tracks"] == "bar, heat" and res["stats"]["links"] == 0
    res = draw(manager, "genome_circos", genes="WRKY1，WRKY2\nWRKY1")
    assert res["stats"]["highlighted_loci"] == 2
    assert [row["label"] for row in plot_rows(manager, res) if row["selected_locus"] == "1"] == [
        "WRKY1",
        "WRKY2",
    ]
    with pytest.raises(ValueError, match="Unknown locus"):
        draw(manager, "genome_circos", genes="WRKY000")
    with pytest.raises(ValueError, match="partner"):
        draw(manager, "genome_circos", "chrom\tstart\tlength\tto_chr\tto_pos\nA\t1\t100\tA\t101\n")
    with pytest.raises(ValueError, match="conflicting"):
        draw(manager, "genome_circos", "chrom\tstart\tlength\nA\t1\t100\nA\t2\t200\n")


def test_wide_long_network_intersections(manager):
    a = draw(manager, "network_venn", "group\tmember\nA\t001\nB\t001\nA\tNA\nA\tNA\nB\t1\n", focus="001")
    b = draw(manager, "network_venn", "A\tB\n001\t001\nNA\t1\nNA\t\n", view="matrix", focus="001")
    assert (
        a["stats"]
        == b["stats"]
        == {
            "members": 3,
            "shared": 1,
            "exclusive": 2,
            "duplicate_entries": 1,
            "patterns": 3,
            "focus": "001",
            "member_sets": ["A", "B"],
        }
    )
    assert a["inspector"]["rows"] == b["inspector"]["rows"]
    assert {p[2] for p in a["inspector"]["points"]} == {"001", "NA", "1"}


def test_wrong_set_counts_and_cleanup(manager):
    for size in [1, 9]:
        source = "group\tmember\n" + "".join(f"S{i}\tg\n" for i in range(size))
        with pytest.raises(ValueError, match="non-empty sets"):
            draw(manager, "network_venn", source)
    before = set(plt.get_fignums())
    res = draw(manager, "network_venn", "group\tmember\n" + "".join(f"{i % 2}\tG{i}\n" for i in range(1201)))
    assert res["inspector"]["auto_matrix"] and len(plot_rows(manager, res)) == 1201
    assert before == set(plt.get_fignums())
    with pytest.raises(ValueError, match="40 distinct"):
        draw(
            manager,
            "network_venn",
            "group\tmember\n"
            + "".join(f"S{i}\tG{j}\n" for j in range(1, 43) for i in range(6) if (j >> i) & 1),
            view="matrix",
        )
    assert before == set(plt.get_fignums()) and len(list(manager.root.glob("ch_*"))) == 1


def test_direction_sign_and_repeatability(manager):
    edges = "source\ttarget\tweight\nA\tB\t-0.6\nB\tA\t0.3\nB\tC\t0.7\n"
    with pytest.raises(ValueError, match="duplicate"):
        draw(manager, "interaction_network", edges, directed=False)
    with pytest.raises(ValueError, match="Self-loop"):
        draw(manager, "interaction_network", edges.replace("A\tB", "A\tA"))
    for view in ("layers", "ring", "force"):
        res = draw(manager, "interaction_network", edges, view=view, directed=True, cutoff=0.5, focus="A")
        assert res["stats"] == {"nodes": 3, "edges": 2, "filtered": 1, "focus": "A"}
        assert res["inspector"]["rows"] == [["A", "B", "Link", "-0.6"]]
    assert (
        res["inspector"]["points"]
        == draw(manager, "interaction_network", edges, cutoff=0.5, focus="A")["inspector"]["points"]
    )


def test_trait_adjustment_and_missing_cells(manager):
    text = "module\ttrait\tr\tP.value\nblue\tleaf\t-.5\t.01\nbrown\tstem\t.8\t\n"
    res = draw(manager, "module_trait", text)
    assert not res["mapping"]["padj"] and res["stats"]["significant"] is None
    with pytest.raises(ValueError, match="raw P"):
        draw(manager, "module_trait", text, mapping={"padj": "P.value"})
    res = draw(manager, "module_trait", text.replace("P.value", "FDR"), view="bubbles")
    assert res["stats"] == {"pairs": 2, "missing": 2, "with_padj": 1, "significant": 1}
    with pytest.raises(ValueError, match="Repeated"):
        draw(manager, "module_trait", text + text.splitlines()[1] + "\n")
    with pytest.raises(ValueError, match="row 2"):
        draw(manager, "module_trait", text.replace("-.5", "1.01"))


def test_grouped_profile_transformations(manager):
    text = "gene_id\tg1\tg2\n001\t1\t1\nNA\t-1\t2\n"
    out = draw(manager, "radial_heatmap", text, genes="001", view="full", transform="z")
    assert out["stats"]["profiles"] == 1 and out["stats"]["input_rows"] == 2
    assert out["inspector"]["key"] == "peek" and len(out["inspector"]["points"]) == 2
    with pytest.raises(ValueError, match="non-negative"):
        draw(manager, "radial_heatmap", text, transform="log")
    with pytest.raises(ValueError, match="Missing gene"):
        draw(manager, "radial_heatmap", text, genes="1")
    with pytest.raises(ValueError, match="unique"):
        draw(manager, "radial_heatmap", text.replace("NA", "001"))


def test_offline_sample_map(manager):
    table = "sample\tlon\tlat\tgroup\n01\t120\t35\tA\n02\t120.0\t35\tB\n03\t120\t50\tA\n"
    result = draw(manager, "sample_map", table, view="world")
    stats = result["stats"]
    assert (stats["samples"], stats["locations"], stats["co_located_sites"]) == (3, 2, 1)
    with ZipFile(manager.resolve_render_file(result["render_id"], "zip")) as z:
        assert "runtime/phytoflow/charts/land_110m.json" in z.namelist()
    filtered = draw(manager, "sample_map", table, focus="B")
    assert filtered["stats"]["samples"] == 1
    assert filtered["inspector"]["groups"] == ["A", "B"]
    assert len(filtered["inspector"]["points"]) == 1
    assert plot_rows(manager, filtered)[0]["group"] == "B"
    with pytest.raises(ValueError, match="sampling group"):
        draw(manager, "sample_map", table, focus="C")
    with pytest.raises(ValueError, match="longitude"):
        draw(manager, "sample_map", table.replace("120", "181"))
    with pytest.raises(ValueError, match="unique"):
        draw(manager, "sample_map", table.replace("02", "01"))


def test_register_all_studio_views():
    assert len(STUDIO_IDS) == 7 and STUDIO_IDS <= ALL_RENDERERS.keys()


@pytest.mark.parametrize("version", ["0.6.0a2", "0.7.0a5", "0.9.0a1", "0.10.0b2", "1.0.0rc1"])
def test_alpha_keeps_stable_workspace_separate(monkeypatch, tmp_path, version):
    from phytoflow import config

    monkeypatch.setattr(config, "__version__", version)
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path))
    monkeypatch.setenv("XDG_DATA_HOME", str(tmp_path))
    monkeypatch.setattr(config.Path, "home", lambda: tmp_path)
    monkeypatch.delenv("PHYTOFLOW_DATA_DIR", raising=False)
    preview = config.get_app_data_dir()
    assert preview.name.endswith("-preview-" + ".".join(version.split(".")[:2]))
    monkeypatch.setenv("PHYTOFLOW_DATA_DIR", str(tmp_path / "custom"))
    assert config.get_app_data_dir() == tmp_path / "custom"
    monkeypatch.delenv("PHYTOFLOW_DATA_DIR")
    monkeypatch.setattr(config, "__version__", "0.5.2")
    stable = config.get_app_data_dir()
    assert stable.name.lower() == "phytoflow" and stable.parent == preview.parent


def test_patch_preview_does_not_reuse_the_previous_alpha(monkeypatch,tmp_path):
    from phytoflow import config
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path))
    monkeypatch.setenv("XDG_DATA_HOME", str(tmp_path))
    monkeypatch.setattr(config.Path, "home", lambda: tmp_path)
    monkeypatch.delenv("PHYTOFLOW_DATA_DIR", raising=False)
    monkeypatch.setattr(config,"__version__","0.9.0a1")
    original=config.get_app_data_dir()
    monkeypatch.setattr(config,"__version__","0.9.1a1")
    preview=config.get_app_data_dir()
    assert preview != original and preview.name.endswith("-preview-0.9.1a1")
    monkeypatch.setenv("PHYTOFLOW_DATA_DIR",str(tmp_path / "project"))
    assert config.get_app_data_dir() == tmp_path / "project"


def plot_rows(manager, res):
    path = manager.resolve_render_file(res["render_id"], "table")
    with ZipFile(manager.resolve_render_file(res["render_id"], "zip")) as z:
        assert path.read_bytes() == z.read(path.name)
        assert (
            hashlib.sha256(path.read_bytes()).hexdigest()
            == json.loads(z.read("recipe.json"))["plot_data_sha256"]
        )
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def test_inspectable_results_are_not_preview_samples(manager):
    rows = plot_rows(manager, draw(manager, "network_venn", view="matrix"))
    assert len(rows) == 154
    assert sum(int(row["set_count"]) > 1 for row in rows) == 24
    assert sum(row["set_count"] == "3" for row in rows) == 5
    rows = plot_rows(manager, draw(manager, "synteny_atlas", view="local", focus="B02"))
    assert len(rows) == 7 and all(r["block"] == "B02" for r in rows)
    rows = plot_rows(manager, draw(manager, "genome_circos", tracks="bar", links=False))
    assert all(not row["heat"] and row["bar"] and not row["to_chr"] for row in rows)
    rows = plot_rows(manager, draw(manager, "interaction_network", cutoff=0.8))
    assert rows and all(abs(float(r["weight"])) >= 0.8 for r in rows)


def test_transformed_results_and_sensitive_columns(manager):
    data = "gene\tX\tY\n=1+1\t-3\t2\n001\t4\t4\n"
    rows = plot_rows(manager, draw(manager, "radial_heatmap", data, transform="z"))
    assert [r["gene"] for r in rows] == ["'=1+1", "'=1+1", "001", "001"]
    assert [float(r["value"]) for r in rows] == [-1, 1, 0, 0]
    rows = plot_rows(manager, draw(manager, "sample_map"))
    assert sum(int(r["group_count"]) for r in rows) == 57
    assert not any("sample" in r for r in rows)
    data = "module\ttrait\tr\tpadj\nm\tA\t-.3\t.05\nn\tB\t.3\t\n"
    rows = plot_rows(manager, draw(manager, "module_trait", data))
    assert [r["significant"] for r in rows] == ["1", "", "", ""]
    assert [r["missing_pair"] for r in rows] == ["0", "1", "1", "0"]
