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


def test_marker_coordinates_never_create_physical_lengths():
    bp = {}
    assert lens(b"chr\tmarker_count\nA01\t42\n", bp) == {"A01": 42}
    assert bp == {}
    for raw in [b"A01\t42\n", b"chr\tmarker_count\nA01\t42\t9\n", b"chr\tmarker_count\nA01\t0\n"]:
        with pytest.raises(ValueError):
            lens(raw, {})
    assert list(marker_summary([Segment(1, 2, "At1", None)], 4, 4)) == []
    assert list(marker_summary([Segment(2, 4, "At2", None)], 4, 4)) == [(1, 4, "At2", 3)]
