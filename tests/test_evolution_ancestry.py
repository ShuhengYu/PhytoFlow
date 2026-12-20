"""Clade-bound order annotations and checks against unique target rank spans."""

import json
from zipfile import ZipFile

import pytest

from phytoflow.evolution import report
import legacy_evolution as demo
from phytoflow.evolution.ancestry import scan
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import Arrangement, Project, Track, View
from phytoflow.evolution.study import Source, Study


def tiny():
    rows = [
        "P\t1\t1\t2\tM",
        "P\t1\t3\t5\tM",
        "P\t1\t6\t10\tN",
        "P\t1\t11\t15\tM",
        "P\t2\t1\t5\tN",
        "P\t2\t9\t13\tM",
        "Q\tX\t1\t6\tM",
        "Q\tX\t7\t7\tZ",
        "Q\tX\t8\t13\tN",
        "X\t1\t1\t4\tN",
        "X\t2\t1\t4\tM",
    ]
    p = Project(tree="t", tracks=[Track(file="raw"), Track(file="bp", unit="bp", species="O")])
    sources = {
        "raw": Source("segments.tsv", ("\n".join(rows) + "\n").encode()),
        "t": Source("tree.nwk", b"((((P,Q),X),O),F);"),
        "bp": Source("O.tsv", b"1\t1\t500\tM\n1\t501\t900\tN\n"),
    }
    order = dict(name="Model", clade="P|Q", source="Test only", chromosomes=[dict(name="C", groups=["M", "N"])])
    rank = dict(
        name="Colors",
        clade="P|Q|X",
        source="Test only",
        chromosomes=[
            dict(name="C1", groups=["M", "N", "M"], intervals=[[1, 5], [6, 9], [15, 20]]),
            dict(name="C2", groups=["Z"], intervals=[[1, 6]]),
        ],
    )
    return Study(p, sources), View(
        chart="ancestry",
        tree_details=True,
        outgroups=["F", "O"],
        arrangements=[order, rank],
        ancestry={"min_span": 4, "max_gap": 3},
    )


def test_multiple_links_distinct_sequences_and_eligibility():
    study, v = tiny()
    s = study.analyse(v)
    p = s.ancestry.info()
    assert p["model"] == "Model" and not p["coverage"]
    r = p["rows"]
    assert [(x["taxon"], x["state"], x["origin"]) for x in r] == [
        ("P", "touching", "input"),
        ("Q", "apart", "input"),
        ("X", "apart", "input"),
        ("O", "insufficient", "bp"),
        ("F", "insufficient", "missing"),
    ]
    assert [x["outgroup"] for x in r] == [False] * 3 + [True, True]
    assert [x["descendant"] for x in r] == [True, True] + [False] * 3
    assert (r[0]["sequences"], r[0]["total"], r[0]["touching"]) == (2, 3, 2)
    assert [x["gap"] for x in p["hits"]] == [0, 0, 3]
    assert p["hits"][0]["a"] == 1 and p["hits"][2]["left"] == "N"
    v.ancestry.max_gap = 2
    assert study.analyse(v).ancestry.info()["rows"][0]["sequences"] == 1
    v.ingroup_only = True
    v.tree_flips = ["P|Q"]
    s = study.analyse(v)
    result = s.ancestry.info()
    assert len(result["rows"]) == 5 and result["rows"][0]["taxon"] == "Q"
    assert s.arrangements["P|Q"].name == "Model"
    assert "PROPOSED ANCESTRAL" in draw(s, "atlas").svg()
    v.tree_details = False
    assert "PROPOSED ANCESTRAL" not in draw(study.analyse(v), "atlas").svg()


def test_only_empty_ranks_bridge_upper_bound_including_conflicts():
    # A separate short interval of the same label cannot be silently absorbed.
    start = (1, 10, ("M",))
    end = (13, 21, ("N",))
    for barrier in (("N", "Z"), ("Z",), ("M", "N"), ("M",)):
        _, hits = scan({"c": [start, (11, 11, ()), (12, 12, barrier), end]}, {("M", "N")}, 3, 100)
        assert not hits
    _, hits = scan({"c": [start, (11, 12, ()), end]}, {("M", "N")}, 3, 2)
    assert hits["M", "N"][0].gap == 2
    assert not scan({"c": [start, end]}, {("M", "N")}, 3, 1)[1]


def test_wgdi_groups_with_repeats_and_multiple_models_roundtrip(tmp_path):
    study, v = tiny()
    v.ancestry.selected = "Colors"
    s = study.analyse(v)
    m = s.summary()["ancestry"]
    assert m["coverage"] and len(m["edges"]) == 3
    row = m["rows"][0]
    assert row["ranks"] == 15 and row["total"] == 3 and row["sequences"] == 2
    assert row["state"] == "detected" and row["touching"] is None
    assert "track coverage" in draw(s).svg()
    result = report.save(s, tmp_path, "zip")
    with ZipFile(result) as z:
        names = [k for k in z.namelist() if k.startswith("results/ancestry_")]
        assert len(names) == 5
        assert len(z.read("results/ancestry_neighbors.tsv").splitlines()) == 6
        assert len(z.read("results/ancestry_coverage.tsv").splitlines()) == 16
        assert len(z.read("results/ancestry_links.tsv").splitlines()) == 4
        assert "ancestry.py" in " ".join(z.namelist())
        assert json.loads(z.read("project.json"))["view"]["arrangements"][1]["chromosomes"][0]["intervals"][-1] == [
            15,
            20,
        ]
    assert report.restore(result.read_bytes()).summary() == s.summary()
    assert "covered_ranks" in report.save(s, tmp_path, "table").read_text(encoding="utf-8-sig").splitlines()[0]


def test_painting_scans_each_target_independently_and_keeps_baseline():
    d = demo.simulated()
    s = d.study.analyse(
        d.view.model_copy(
            update=dict(chart="ancestry", tree_paint="reference", reference="Ath", paint_mode="groups")
        )
    )
    t = s.ancestry.info()
    assert t["reference"] == "Ath"
    assert [r["taxon"] for r in t["rows"] if r["origin"] == "reference"] == ["Ath"]
    assert sum(r["origin"] == "projection" for r in t["rows"]) == len(s.projection.rows)
    assert any(r["outgroup"] for r in t["rows"])
    assert "ancestry" in s.available


@pytest.mark.parametrize(
    "edit",
    [
        {"clade": "O|Q"},
        {"clade": "Q"},
        {"name": "Colors"},
        {"clade": "P|Q|X"},
        {"chromosomes": [dict(name="C", groups=["M", "absent"])]},
        {"chromosomes": [dict(name="C", groups=["M", "M"])]},
        {"chromosomes": [dict(name="C", groups=["M", "N"], intervals=[[1, 5], [5, 10]])]},
        {"chromosomes": [dict(name="C", groups=["M"], intervals=[[0, 1]])]},
        {"chromosomes": [dict(name="C", groups=["M"], intervals=[[1, 2]]), dict(name="D", groups=["N"])]},
        {"chromosomes": [dict(name="one", groups=["M"])]},
        {"source": ""},
    ],
)
def test_wrong_model_does_not_rebind(edit):
    study, v = tiny()
    with pytest.raises(ValueError):
        v.arrangements[0] = Arrangement(**{**v.arrangements[0].model_dump(), **edit})
        study.analyse(v)
