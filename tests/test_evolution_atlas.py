"""The shipped, editable study is independent of optional collections and archived fixtures."""

import io
import json
import zipfile
from xml.etree.ElementTree import fromstring

import pytest

from phytoflow.evolution import reference, report
from phytoflow.evolution.figures import marker_summary
from phytoflow.evolution.karyotype import Segment
from phytoflow.evolution.study import Source
from phytoflow.evolution.wgdi import lens


@pytest.fixture(scope="module")
def atlas():
    return report.restore(reference.atlas_bytes())


def test_offline_scope_and_all_views(atlas):
    data = atlas.study
    assert data.atlas and not data.demo and not data.public_study
    assert len(data.sources) == 32
    assert len(data.cafe) == 14
    assert len(data.taxa) == len(data.tracks) == 8
    assert len(data.pairs) == 9
    assert len(data.observed.ids) == 1500
    assert data.observed.values.min() == 1 and data.observed.values.max() == 7
    assert data.tree.root.age == pytest.approx(33)
    assert len(data.refit.b.ids) == 1175
    assert atlas.summary()["atlas"]["license"] == "CC BY 4.0"
    assert not atlas.summary()["has_tests"]
    assert set(atlas.available) == {
        "atlas", "concordance", "topology", "families", "locations", "refit", "karyotype", "copies",
        "copytree", "dots", "circle", "locus", "depth", "projection", "chromosomes",
    }
    assert not data.diagnostics
    for chart in atlas.available:
        analysis = data.analyse(atlas.view.model_copy(deep=True, update={"chart": chart}))
        assert analysis.summary()["view"]["chart"] == chart
        figure = report.draw(analysis)
        assert fromstring(figure.svg(True)).tag.endswith("svg") and figure.targets
    assert "Aethionema arabicum" in report.draw(atlas).svg()
    assert "10.5281/zenodo.24765900" in report.review.methods(atlas)


def test_atlas_member_map_includes_multicopy_families(atlas):
    d = atlas.study
    view = atlas.view.model_copy(deep=True, update={"chart": "locations"})
    result = d.analyse(view)
    detail = result.summary()["locations"]
    taxa = detail["taxa"]
    assert len(taxa) == 8 and all(t["origin"] == "marker_order" for t in taxa)
    assert [sum(t[k] for t in taxa) for k in ("placed", "expected", "unplaced")] == [19224, 19687, 463]
    assert detail["total"] == 1780 and detail["rows"]
    assert all(row["change"] for row in detail["rows"])
    assert any(not row["anchored"] for row in detail["rows"])
    assert "marker order" in report.draw(result).svg()
    view.chart = "chromosomes"
    figure = report.draw(d.analyse(view))
    runs = [value for key, value, _ in figure.targets if key == "marker-run"]
    assert sum(bool(r[-1]) for r in runs) == 841
    assert sum(not r[-1] for r in runs) == 10
    species, seq, start, end, group = next(r for r in runs if r[-1])
    assert (species, seq, start, end, group) == ("BrapaFPsc", "A01", 4, 4, "At4")
    view.chart = "locations"
    view.locations = view.locations.model_copy(update={
        "species": species, "chromosome": seq, "start": start, "direction": "all",
    })
    selected = d.analyse(view).summary()["locations"]
    assert all(r["chromosome"] == seq for r in selected["rows"])
    assert any(r["rank"] == start for r in selected["rows"])


@pytest.mark.parametrize("unit", ["order", "bp"])
def test_imported_track_segments_keep_input_coordinates(unit):
    from phytoflow.evolution.models import Project, Track
    from phytoflow.evolution.study import Study

    raw = b"c1\t0\t40\tT\t0\t7\nc1\t52\t90\tU\n"
    study = Study(Project(tracks=[Track(file="t", species="A", unit=unit)]), {"t": Source("bands.tsv", raw)})
    analysis = study.analyse()
    assert analysis.view.chart == "chromosomes"
    figure = report.draw(analysis)
    bands = [value for key, value, _ in figure.targets if key == "track-run"]
    assert bands == [
        ["A", "c1", None, 90, "", unit, None, None],
        ["A", "c1", 0, 40, "T", unit, 0, 7],
        ["A", "c1", 52, 90, "U", unit, None, None],
    ]
    assert not any(key == "marker-run" for key, *_ in figure.targets)
    exported = list(report.tracks(analysis))
    assert exported[1:] == [["A", unit, "c1", 0, 40, "T", 0, 7], ["A", unit, "c1", 52, 90, "U", None, None]]
    # The visible letter and its band must refer to the same selection.
    root = fromstring(figure.svg(True))
    keys = [
        node.attrib["data-target"] for node in root.iter()
        if node.text == "T" and "data-target" in node.attrib
        and figure.targets[int(node.attrib["data-target"])][0] == "track-run"
    ]
    assert len(keys) == 1 and figure.targets[int(keys[0])][1] == bands[1]
    assert any(node.tag.endswith("rect") and node.attrib.get("data-target") == keys[0] for node in root.iter())


def test_example_contains_only_reviewed_inputs(atlas):
    with zipfile.ZipFile(io.BytesIO(reference.atlas_bytes())) as z:
        m = json.loads(z.read("project.json"))
        assert m["study"] == reference.ATLAS and not m["simulated"]
        assert set(z.namelist()) == {"project.json", "project.sha256", "credits.txt", "validation.json"} | {
            "inputs/" + name for name in m["sources"]
        }
        assert all(not z.read("inputs/" + name).lstrip().startswith(b">") for name in m["sources"])
        assert b"CC BY 4.0" in z.read("credits.txt")
    values = dict(atlas.study.sources)
    name = next(iter(values))
    values[name] = Source(values[name].name, b"modified")
    assert not reference.matches_atlas(values)
    assert not reference.matches_atlas({})


def test_damaged_example_is_not_substituted(monkeypatch, tmp_path):
    monkeypatch.setattr(reference, "__file__", str(tmp_path / "reference.py"))
    with pytest.raises(ValueError, match="unavailable"):
        reference.atlas_bytes()
    (tmp_path / "brassicaceae.pfatlas").write_bytes(b"broken")
    with pytest.raises(ValueError, match="integrity"):
        reference.atlas_bytes()


@pytest.mark.parametrize("chart", ["circle", "dots"])
def test_sequence_labels_cycle_matching_blocks_and_wrap(atlas, chart):
    view = atlas.view.model_copy(deep=True, update={"chart": chart})
    result = atlas.study.analyse(view)
    expected = [b.id for b in sorted(result.current.blocks.values(), key=lambda b: -b.n) if b.c1 == "Chr1"]
    assert expected[:2] == ["4", "20"]
    for current, wanted in [("", expected[0]), (expected[0], expected[1]), (expected[-1], expected[0])]:
        view.block = current
        fig = report.draw(atlas.study.analyse(view))
        node = next(t for t in fromstring(fig.svg(True)).iter() if t.text == "Chr1" and "data-target" in t.attrib)
        assert fig.targets[int(node.attrib["data-target"])][:2] == ["block", wanted]


def test_two_projects_keep_current_view_within_cache_limits(atlas):
    from phytoflow.api.evolution import Workspace

    cache = Workspace()
    other = report.restore(reference.atlas_bytes())
    first = cache.present(atlas, with_inputs=True)
    stale = cache.present(other, with_inputs=True)
    for chart in ("atlas", "families", "dots", "chromosomes", "copies", "locations", "refit"):
        active = other.study.analyse(other.view.model_copy(deep=True, update={"chart": chart}))
        last = cache.present(active)
        assert len(cache.results) <= 5
        assert sum(x.study.weight for x in cache.results.values()) <= 1_200_000
    assert stale["id"] not in cache.results
    assert cache.result(first["id"]) is atlas
    assert cache.result(last["id"]) is active


def test_marker_coordinates_never_create_physical_lengths():
    bp = {}
    assert lens(b"chr\tmarker_count\nA01\t42\n", bp) == {"A01": 42}
    assert bp == {}
    for raw in [b"A01\t42\n", b"chr\tmarker_count\nA01\t42\t9\n", b"chr\tmarker_count\nA01\t0\n"]:
        with pytest.raises(ValueError):
            lens(raw, {})
    assert list(marker_summary([Segment(1, 2, "At1", None)], 4, 4)) == []
    assert list(marker_summary([Segment(2, 4, "At2", None)], 4, 4)) == [(1, 4, "At2", 3)]
