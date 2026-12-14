"""Display rotations leave rooted splits, counts, ages and evidence unchanged."""

from zipfile import ZipFile

import pytest

from phytoflow.evolution import report
from phytoflow.evolution.demo import simulated
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import Project, View
from phytoflow.evolution.study import Source, Study


def test_successive_outgroups_are_not_rerooted(tmp_path):
    src = Source("tree.nwk", b"(Cpa:4,(Cle:3,(Ath:2,(Bra:1,Bol:1):1):1):1);")
    d = Study(Project(tree="t", scale=1), {"t": src})
    v = View(outgroups=["Cle", "Cpa"], tree_order="outside_last")
    s = d.analyse(v)
    assert s.tip_order == ["Bra", "Bol", "Ath", "Cle", "Cpa"]
    assert s.tree.root.tips == ("Cpa", "Cle", "Ath", "Bra", "Bol")
    assert s.node_codes[s.root.key] == "R"
    r = d.analyse(v.model_copy(update={"tree_flips": ["Bol|Bra"]}))
    assert r.tip_order == ["Bol", "Bra", "Ath", "Cle", "Cpa"]
    assert s.branches == r.branches and s.node_codes == r.node_codes
    assert s.study.sources["t"].data == src.data
    assert "DISPLAYED ROOT" in draw(s).svg()
    assert draw(s).svg() != draw(r).svg()
    assert d.analyse(View(outgroups=["Cle", "Cpa"], tree_order="outside_first")).tip_order[:2] == ["Cpa", "Cle"]
    assert d.analyse(View()).tip_order == list(s.tree.root.tips)
    with pytest.raises(ValueError, match="internal nodes"):
        d.analyse(View(tree_flips=["Cpa"]))
    with pytest.raises(ValueError, match="internal nodes"):
        d.analyse(View(tree_flips=["Bol|Bra"] * 2))
    file = report.save(r, tmp_path, "zip")
    with ZipFile(file) as z:
        rows = z.read("results/tree_layout.tsv").decode("utf-8-sig").splitlines()
        assert any(row.startswith("Bol\t\t1\t") for row in rows)
        assert any(row.startswith("Bra\t\t2\t") for row in rows)
    assert report.restore(file.read_bytes()).summary() == r.summary()


def test_ingroup_root_hides_incoming_change_without_losing_original():
    demo = simulated()
    s = demo.study.analyse(demo.view.model_copy(update={"ingroup_only": True, "tree_order": "outside_last"}))
    assert s.root is not s.tree.root and s.node_codes[s.root.key] == "R"
    assert s.root.key not in s.visible and s.study.cafe[s.root.key] == demo.study.cafe[s.root.key]
    assert s.summary()["display_root"] == s.root.key
    assert set(s.tip_order) == set(s.root.tips)
    assert all(t not in s.out for t in s.tip_order)
    assert "No incoming edge" in draw(s).svg()
    assert "DISPLAYED ROOT" not in draw(demo.study.analyse(s.view.model_copy(update={"tree_ages": False}))).svg()
    assert [e["name"] for e in s.events if e["visible"]] == ["H1"]


def test_multifurcation_uses_first_and_last_display_children():
    d = Study(Project(tree="t"), {"t": Source("p", b"(Out,((A,B),C,D));")})
    s = d.analyse(View(outgroups=["Out"], tree_flips=["A|B|C|D"], tree_order="outside_last"))
    assert s.tip_order == ["D", "C", "A", "B", "Out"]
    assert "Topology only" in draw(s).svg()


@pytest.mark.parametrize("ingroup", [True, False])
def test_interleaved_ancestors_keep_counts_and_ages_bound_to_the_right_edges(ingroup, tmp_path):
    from phytoflow.evolution import branch_rows

    d = simulated()
    v = d.view.model_copy(
        update={
            "tree_details": True,
            "ingroup_only": ingroup,
            "tree_order": "outside_first",
            "tree_flips": ["Bol|Bra"],
        }
    )
    s = d.study.analyse(v)
    nodes = branch_rows.ordered(s)
    assert [n.name for n in nodes if not n.children] == s.tip_order
    assert len(set(nodes)) == len(nodes) == len(list(s.root.walk()))
    seq = {n: i for i, n in enumerate(nodes)}
    for n in nodes:
        if n.children:
            assert seq[s.children[n][0]] < seq[n] < seq[s.children[n][-1]]
    sc = draw(s)
    assert "R = displayed root" in sc.svg() and "INTERNAL NODES" not in sc.svg()

    def words(key):
        return [
            item[3]
            for item in sc.items
            if item[0] == "t" and item[-1] >= 0 and sc.targets[item[-1]][:2] == ["branch", key]
        ]

    assert not any(q.startswith(("+", "−")) for q in words(s.root.key))
    for n in nodes:
        w = words(n.key)
        if n is not s.root:
            up, down = s.study.cafe[n.key]
            assert f"+{up:,}" in w and f"−{down:,}" in w
        if n.children:
            assert f"{n.age:.4g} Ma" in w
    event = next(e for e in s.events if e["name"] == "H1")
    assert event["age"] is None and any(item[0] == "t" and item[3].startswith("WGT?") for item in sc.items)
    z = report.save(s, tmp_path, "zip")
    replay = report.restore(z.read_bytes())
    assert replay.view.tree_details and draw(replay).svg() == sc.svg()
    with ZipFile(z) as archive:
        rows = archive.read("results/tree_layout.tsv").decode("utf-8-sig").splitlines()
        assert rows[0].endswith("\tbranch_row")
        assert {r.split("\t")[0]: int(r.split("\t")[-1]) for r in rows[1:]} == {
            n.key: i + 1 for n, i in seq.items()
        }


def test_many_tips_on_short_branches_still_have_distinct_rows():
    from phytoflow.evolution import branch_rows

    names = [f"A{i}" for i in range(32)]
    clade = "(" + ",".join(t + ":0.001" for t in names) + "):0.999"
    d = Study(Project(tree="t", scale=1), {"t": Source("p", ("(Out:1," + clade + ");").encode())})
    s = d.analyse(View(outgroups=["Out"], tree_details=True, tree_order="outside_last"))
    positions, bottom = branch_rows.layout(s, 48, False, [])
    assert len(positions) == 35
    assert len(set(positions.values())) == 35
    assert min(positions.values()) > 135 and max(positions.values()) < bottom
    assert [n.name for n in sorted(positions, key=positions.get) if not n.children] == s.tip_order
    assert "0.001 Ma" in draw(s).svg()
