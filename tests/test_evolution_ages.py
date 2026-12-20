"""Dating sensitivity uses matching nodes and matching edges for different purposes."""

from zipfile import ZipFile

import pytest

from phytoflow.evolution import report
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import Event, Project, TimeReference, View
from phytoflow.evolution.study import Source, Study

A = b"(((A:1,B:1)[&95%HPD={0.8,1.2}]:1,O1:2):1,O2:3)[&95%HPD={2.5,3.6}];"
B = b"(O2:6,(O1:5,(B:3,A:3)[&95%CI={2.5,4}]:2):1)[&95%CI={5,7}];"


def example(other=B, a=A, **overrides):
    ref = TimeReference(label="Second clock", tree="two", scale=5)
    params = dict(tree="one", scale=10, time_reference=ref)
    project = Project(**dict(params, **overrides))
    return Study(project, {"one": Source("A.tre", a), "two": Source("B.tre", other)})


def event(name, clade, age):
    return Event(name=name, branch=clade, age=age, evidence="Independent test age")


def test_rescale_then_compare_without_changing_evidence(tmp_path):
    s = example().analyse(
        View(
            chart="ages",
            age_focus="A|B",
            outgroups=["O1", "O2"],
            ingroup_only=True,
            events=[
                event("outside", "A|B", 12),
                event("inside", "A|B", 15),
                event("tip", "A", 5),
                event("undated", "A|B", None),
            ],
        )
    )
    c = s.ages
    assert c.monophyletic and c.matched == 3 and c.testable == 2 and c.separate == 1
    row = c.rows[c.focus]
    assert row["clade"] == "A|B" and row["delta"] == 5 and not row["overlap"]
    assert row["left"]["bounds"] == (8.0, 12.0) and row["right"]["bounds"] == (12.5, 20.0)
    assert row["left"]["ci"] == "HPD" and row["right"]["ci"] == "CI"
    assert c.rows[0]["clade"] == "A|B|O1|O2"
    assert [e["state"] for e in c.events] == ["outside", "inside", "inside", "branch_only"]
    assert "clock_b_events" in s.warnings
    assert "age-clade" in {t[0] for t in draw(s).targets}
    assert "Second clock" in draw(s).svg()
    table = report.save(s, tmp_path, "table")
    assert table.read_bytes() == report.tsv(c.records())
    p = report.save(s, tmp_path, "zip")
    restored = report.restore(p.read_bytes())
    assert restored.summary() == s.summary()
    with ZipFile(p) as z:
        assert z.read("results/age_comparison.tsv") == table.read_bytes()
        assert b"outside" in z.read("results/event_sensitivity.tsv")
        assert b"Second clock" in z.read("results/review.html")
        assert b"tree" in z.read("project.json")


def test_both_endpoints_must_survive_and_missing_is_not_zero():
    changed = b"((A:2,B:2):4,(O1:3,O2:3):3);"
    s = example(changed).analyse(
        View(outgroups=["O1", "O2"], age_focus="bad", events=[event("swapped", "A|B", 14)])
    )
    c = s.ages
    assert c.matched == 2 and len(c.rows) == 4 and c.focus == 0 and c.events[0]["state"] == "different_edge"
    assert c.events[0]["right"] is None
    assert sum(r["delta"] is None for r in c.rows) == 2
    assert next(r for r in c.rows if r["clade"] == "A|B")["delta"] == 0
    assert "parent differs" in draw(s, "ages").svg()


def test_pruning_never_manufactures_an_age_match():
    s = example(b"(((A:2,O1:2):2,B:4):2,O2:6);").analyse(
        View(outgroups=["O1", "O2"], chart="ages", ingroup_only=True)
    )
    assert "clock_b_ingroup" in s.warnings
    assert next(x for x in s.ages.rows if x["clade"] == "A|B")["right"] is None


def test_touching_intervals_count_and_numerical_veto():
    s = example(B.replace(b"2.5,4", b"2.4,4")).analyse()
    assert s.ages.testable == 2 and s.ages.separate == 0
    with pytest.raises(ValueError, match="tip IDs"):
        example(B.replace(b"O1", b"Q"))
    with pytest.raises(ValueError, match="primary dated"):
        example(scale=None)
    with pytest.raises(ValueError, match="ultrametric"):
        example(B.replace(b"O1:5", b"O1:4"))
    with pytest.raises(ValueError):
        example(b"((A,B),O1,O2);")


def test_long_tree_navigation_and_full_export():
    tree = "(T0:1,T1:1)"
    for n in range(2, 31):
        tree = f"({tree}:1,T{n}:{n})"
    data = (tree + ";").encode()
    s = example(data, data).analyse(View(chart="ages", age_focus="T0|T1"))
    assert s.ages.pages == 3 and s.ages.page == 2 and len(s.ages.visible) == 6
    assert len(list(s.ages.records())) == 31
    assert "page 3 of 3" in draw(s).svg()
