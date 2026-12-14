"""A distribution alongside each leaf must remain matched to its source and scale."""

import csv
import json
from io import StringIO
from zipfile import ZipFile

from phytoflow.evolution import report
from phytoflow.evolution.demo import simulated
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import Event, Pair, Project, View
from phytoflow.evolution.study import Source, Study


def test_integrated_tree_records_roles_denominators_and_preserves_hidden_outgroups(tmp_path):
    d = simulated()
    s = d.study.analyse(d.view.model_copy(update={"tree_ks": "H1", "tree_details": True}))
    t = s.tree_profiles
    assert t.info() == s.summary()["tree_profiles"]
    assert [r["taxon"] for r in t.info()["rows"]] == s.tip_order
    assert t.rows["Bra"]["hits"] == 91 and t.rows["Bra"]["valid"] == 142
    assert t.rows["Bol"]["descendant"] and not t.rows["Ath"]["descendant"]
    assert t.rows["Cpa"]["outgroup"] and t.rows["Cpa"]["status"] == "absent"
    assert "hits" not in t.rows["Cpa"]
    assert "SELF Ks" in draw(s).svg() and "SELF Ks" not in draw(s, "families").svg()
    assert set(x[1] for x in draw(s).targets if x[0] == "tree-profile") == {
        r["series"] for r in t.rows.values() if r["series"]
    }
    assert s.branches == d.branches
    v = s.view.model_copy(update={"ingroup_only": True, "tree_order": "outside_first"})
    u = d.study.analyse(v)
    assert not u.tree_profiles.rows["Cpa"]["visible"] and u.tree_profiles.rows["Cpa"]["outgroup"]
    assert u.tree_profiles.rows["Bra"] == t.rows["Bra"]
    file = report.save(u, tmp_path, "zip")
    with ZipFile(file) as z:
        rows = list(csv.DictReader(StringIO(z.read("results/tree_ks.tsv").decode("utf-8-sig")), delimiter="\t"))
        assert len(rows) == 8
        for row in rows:
            if row["status"] == "absent":
                assert row["hits"] == row["histogram_96_bins"] == ""
            else:
                hist = json.loads(row["histogram_96_bins"])
                assert len(hist) == 96 and sum(hist) == int(row["on_axis"])
    assert report.restore(file.read_bytes()).tree_profiles.info() == u.tree_profiles.info()


def test_selection_does_not_substitute_a_different_hypothesis_or_source_when_hidden():
    d = simulated()
    v = d.view.model_copy(update={"tree_ks": "H2", "hypothesis": "H1"})
    s = d.study.analyse(v)
    assert s.tree_profiles.focal == "Ath" and s.contrast.info()["name"] == "H1"
    v.ingroup_only = True
    u = d.study.analyse(v)
    assert not u.tree_profiles and not u.view.tree_ks and u.contrast.info()["name"] == "H1"
    v = d.view.model_copy(update={"tree_ks": "H1", "min_length": 10000})
    a = d.study.analyse(v)
    assert a.tree_profiles.rows["Bra"]["status"] == "empty"
    assert a.tree_profiles.rows["Bra"]["hits"] is None and "No valid Ks" in draw(a).svg()


def test_two_suitable_runs_need_explicit_selection_no_pooling_or_peak_selection():
    d = simulated()
    p = d.study.project.model_copy(deep=True)
    for t in ("Bra", "Bol"):
        src = next(r for r in p.pairs if r.left == r.right == t)
        p.pairs.append(src.model_copy(update={"name": t + " II"}))
    study = Study(p, d.study.sources, demo=True)
    v = d.view.model_copy(update={"tree_ks": "H1", "tree_ks_sources": {"Bra": "Bra II", "Bol": "other"}})
    s = study.analyse(v)
    assert not s.view.tree_ks_sources
    assert s.tree_profiles.rows["Bra"]["series"] == "Bra × Bra"
    assert s.tree_profiles.rows["Bol"]["status"] == "choose"
    assert not s.tree_profiles.rows["Bol"]["series"] and "Select a run" in draw(s).svg()
    r = study.analyse(v.model_copy(update={"tree_ks_sources": {"Bol": "Bol II", "Cpa": "Bol II"}}))
    assert r.view.tree_ks_sources == {"Bol": "Bol II"}
    assert r.tree_profiles.rows["Bol"]["series"] == "Bol II"
    assert r.tree_profiles.rows["Bol"]["valid"] == 131


def test_all_valid_values_include_axis_overflow_and_refuse_another_estimator():
    data = {
        "tree": b"((A,B),C);",
        "f": b"# Alignment 1: score=6 N=2 c&d plus\na 1 b 3 1\nc 2 d 4 1\n",
        "a": b"id1\tid2\tks_NG86\tks_YN00\na\tb\t.1\t.1\nc\td\t.3\t.3\n",
        "b": b"id1\tid2\tks_NG86\na\tb\t4\nc\td\t5\n",
    }
    p = Project(
        tree="tree",
        pairs=[
            Pair(name="AA", left="A", right="A", blocks="f", ks="a"),
            Pair(name="BB", left="B", right="B", blocks="f", ks="b"),
            Pair(name="CC", left="C", right="C", blocks="f", ks="a", method="ks_YN00"),
        ],
    )
    v = View(
        x_max=1,
        outgroups=["C"],
        tree_ks="H",
        mode="anchors",
        events=[Event(name="H", branch="A|B", source="AA", interval=(0.1, 0.3))],
    )
    s = Study(p, {k: Source(k, b) for k, b in data.items()}).analyse(v)
    t = s.tree_profiles
    assert t.rows["A"]["hits"] == t.rows["A"]["valid"] == 2
    assert t.rows["B"]["status"] == "off_axis" and t.rows["B"]["valid"] == 2 and t.rows["B"]["hits"] == 0
    assert t.rows["C"]["outgroup"] and t.rows["C"]["status"] == "incompatible"
    assert "Outside axis" in draw(s).svg()
