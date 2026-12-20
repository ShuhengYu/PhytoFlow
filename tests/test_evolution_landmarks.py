"""Anchor-bounded reference groups, directional equivalence and rank conservation."""

from collections import Counter
from zipfile import ZipFile

import pytest

from phytoflow.evolution import report
from phytoflow.evolution.figures import draw
from phytoflow.evolution.karyotype import parse_tracks
from phytoflow.evolution.landmarks import Landmarks
from phytoflow.evolution.models import Pair, Project, Track, View
from phytoflow.evolution.study import Source, Study
from phytoflow.evolution.wgdi import Anchor, Block


def case(swapped=False, unit="order", lens=True, labels="a 1 5 I\na 7 11 J\n", twice=False):
    points = [(1, 11), (3, 10), (5, 9), (7, 6), (8, 5), (9, 4), (11, 1)]
    content = "# Alignment 1: score=22 pvalue=0.04 N=7 " + ("a&b" if swapped else "b&a") + " minus\n"
    for x, y in points:
        content += f"A{y} {y} B{x} {x} 1\n" if swapped else f"B{x} {x} A{y} {y} 1\n"
    data = {"blocks": content, "tree": "(Ref,(T,X,Y));", "t": labels, "b": "b 100 12\n"}
    if lens:
        data["a"] = "a 100 12\n"
    ref = "a" if lens else ""
    p = Pair(
        name="pair",
        left="Ref" if swapped else "T",
        right="T" if swapped else "Ref",
        lens1=ref if swapped else "b",
        lens2="b" if swapped else ref,
        blocks="blocks",
    )
    pairs = [p, p.model_copy(update={"name": "second"})] if twice else [p]
    study = Study(
        Project(tree="tree", pairs=pairs, tracks=[Track(file="t", species="Ref", unit=unit)]),
        {k: Source(k, x.encode()) for k, x in data.items()},
    )
    return study, View(
        chart="projection",
        reference="Ref",
        outgroups=["Ref"],
        tree_paint="reference",
        paint_mode="groups",
        paint_min=2,
        paint_gap=2,
        paint_chr="I",
    )


def test_target_on_either_side_does_not_change_projection(tmp_path):
    d, v = case()
    s = d.analyse(v)
    d2, v2 = case(True)
    p = s.projection
    assert list(p.records()) == list(d2.analyse(v2).projection.records())
    assert list(p.chain_records()) == list(d2.analyse(v2).projection.chain_records())
    row = p.rows[0]
    assert row["bands"]["b"] == [(1, 5, ("J",)), (6, 7, ()), (8, 9, ("I",)), (10, 12, ())]
    assert row["qc"] == dict(observed=7, collisions=0, unmapped=1, short=1, retained=5, runs=2, no_anchors=0)
    assert row["highlight"] == 2
    hit = p.supporting(s, "pair", "b", 3, 7)
    assert hit["named"] and hit["refs"] == ["J"] and hit["total"] == 1
    r = hit["rows"][0]
    assert (r["id"], r["n"], r["overlap"], r["x"], r["y"], r["reverse"]) == ("1", 3, 3, 11, 9, True)
    assert p.supporting(s, "pair", "b", 6, 7)["total"] == 0
    assert s.summary()["paintable"]
    assert "REFERENCE GROUP" in draw(s).svg()
    assert "REFERENCE GROUPS" in draw(s, "karyotype").svg()
    assert "REFERENCE GROUPS" in draw(s, "atlas").svg()
    archive = report.save(s, tmp_path, "zip")
    with ZipFile(archive) as z:
        assert "results/projection_qc.tsv" in z.namelist()
        assert b"reverse" in z.read("results/projection_runs.tsv")
        restored, units, _ = parse_tracks([Track(file="groups")], lambda _: z.read("results/projected_groups.tsv"))
        assert units == {"T": "order"}
        assert [(r.start, r.end, r.group) for r in restored["T"]["b"]] == [(1, 5, "J"), (8, 9, "I")]
    assert report.restore(archive.read_bytes()).summary() == s.summary()


def test_minimum_gap_and_coordinate_checks():
    d, v = case()
    s = d.analyse(v.model_copy(update={"paint_min": 3}))
    assert s.projection.rows[0]["single"] == 5
    assert d.analyse(v.model_copy(update={"paint_gap": 1})).projection.rows[0]["single"] == 2
    assert d.analyse(v.model_copy(update={"paint_min": 4})).projection.rows[0]["uncovered"] == 12
    for params, reason in [
        ({"unit": "bp"}, "unit"),
        ({"lens": False}, "lens"),
        ({"labels": "a 0 2 B\n"}, "extent"),
        ({"labels": "z 1 3 B\n"}, "extent"),
        ({"labels": "a 1 14 B\n"}, "extent"),
    ]:
        data, view = case(**params)
        assert data.analyse(View(reference="Ref")).paint_issue == reason
        with pytest.raises(ValueError, match="one-based"):
            data.analyse(view)


def test_ties_direction_and_separate_intervals_never_join():
    d, v = case(labels="a 1 7 I\na 8 12 I\n")
    s = d.analyse(v.model_copy(update={"paint_gap": 8}))
    mapper = Landmarks(s)
    points = [(1, 1), (2, 2), (3, 3), (4, 3), (5, 5), (6, 4), (7, 6), (8, 8), (9, 9), (9, 10), (10, 11)]
    b = Block("k", "b", "a", 1, 10, 1, 11, len(points), None, [Anchor(x, y) for x, y in points], None)
    c = Counter()
    runs = list(mapper.project(b, True, c))
    assert [(r["start"], r["end"]) for r in runs] == [(1, 2), (6, 7)]
    assert c["retained"] == 4 and c["collisions"] == 4 and c["short"] == 3
    b.anchors = []
    assert not list(mapper.project(b, True, c)) and c["no_anchors"] == 1
    d, v = case(twice=True)
    s = d.analyse(v)
    assert len(list(s.projection.unique_records())) == 1
    assert "2 comparisons" in draw(s, "atlas").svg()


def test_projection_always_keeps_outgroups_with_rotated_internal_children():
    d, v = case()
    s = d.analyse(
        v.model_copy(update={"ingroup_only": True, "tree_order": "outside_last", "tree_flips": ["T|X|Y"]})
    )
    assert s.tip_order == ["Y", "X", "T"] and s.full_tip_order == ["Y", "X", "T", "Ref"]
    targets = draw(s).targets
    assert {v for k, v, _ in targets if k == "branch-link"} >= {"T|X|Y", "T", "X", "Y", "Ref"}
    assert [v for k, v, _ in targets if k == "paint-focus"][:2] == ["I", "J"]


@pytest.mark.parametrize("swapped", [True, False])
def test_boundary_requires_adjacent_runs_and_conserves_orientation(swapped):
    d, v = case(swapped, labels="a 1 6 I\na 7 11 J\n")
    # Same parent, but the final step is too long on one axis.
    narrow = d.analyse(v)
    assert narrow.projection.junctions.edge["count"] == 0
    s = d.analyse(v.model_copy(update={"paint_gap": 3, "paint_detail": True}))
    j = s.projection.junctions
    assert j.edge["count"] == 1 and j.edge["left"] == "I" and j.edge["right"] == "J"
    r = j.matches[1][0]
    assert (r["start"], r["end"], r["x"], r["y"]) == (5, 7, 9, 6)
    assert (r["before"], r["after"], r["n1"], r["n2"]) == ("J", "I", 3, 4)
    assert all(len(row) == 23 for row in j.records())
    fig = draw(s)
    assert "Reverse" in fig.svg() and "Reference boundary support" in fig.svg()
    assert any(hit[0] == "boundary-block" and hit[1] == ["pair", "1"] for hit in fig.targets)
    assert len([k for _, k in report.book_views(s) if k == "projection"]) == 2
    no_bridge, v = case(swapped)
    # The two flanks are close but an explicit unannotated anchor lies between them.
    a = no_bridge.analyse(v.model_copy(update={"paint_gap": 8}))
    assert a.projection.junctions.edge["count"] == 0
    assert a.projection.junctions.edge["gaps"] == 1
    assert a.projection.junctions.gaps[1][0][1] == ((7, 6),)
    assert "Gap × 1" in draw(no_bridge.analyse(v.model_copy(update={"paint_gap": 8, "paint_detail": True}))).svg()
    assert all(len(row) == 27 for row in a.projection.junctions.combined())
    assert all(len(row) == 23 for row in a.projection.junctions.records())


def test_no_boundary_is_not_evidence_of_absence():
    d, v = case(labels="a 1 6 I\na 7 11 I\n")
    s = d.analyse(v.model_copy(update={"paint_detail": True}))
    assert s.summary()["projection"]["junctions"] is None and not s.view.paint_detail
    d, v = case(labels="a 1 5 I\na 9 11 J\n")
    s = d.analyse(v.model_copy(update={"paint_detail": True}))
    assert not s.projection.junctions.edge["eligible"]
    assert "exceeds the rank-step" in draw(s).svg()


def test_layer_reuse_matches_cold_views_and_preserves_prior_focus():
    d, v = case(labels="a 1 6 I\na 7 11 J\n")
    first = d.analyse(v)
    saved = first.projection.rows[0]["highlight"]
    assert saved == 3  # Ranks 7, 8 and 9, including the annotated reference rank 6.
    switches = (
        {"paint_chr": "J"},
        {"paint_gap": 3, "paint_detail": True},
        {"paint_min": 4},
        {"max_p": 0.01},
        {"min_length": 8},
        {"window": (0.12, 0.13)},
        {"mode": "anchors"},
        {"outgroups": []},
        {"tree_order": "outside_last"},
        {"tree_flips": ["T|X|Y"]},
        {"reference": "T", "paint_mode": "chromosomes"},
        {"paint_natural": True},
    )
    for patch in switches:
        a = d.analyse(v.model_copy(update=patch))
        cold, base = case(labels="a 1 6 I\na 7 11 J\n")
        b = cold.analyse(base.model_copy(update=patch))
        assert a.summary() == b.summary() and draw(a).svg() == draw(b).svg()
    assert first.projection.rows[0]["highlight"] == saved
    assert len(d._layers) == 4
