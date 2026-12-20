"""Keep taxon, assay, uncertainty and scope explicit in the family anchor matrix."""

from itertools import permutations, product
from math import factorial
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import pytest

from phytoflow.evolution import report
from phytoflow.evolution.assignments import complete_assignments
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import MemberGridQuery, Pair, Project, View
from phytoflow.evolution.study import Source, Study


def build(extra=None, n0=None, tree=True):
    data = {
        "n0": "HOG\tOG\tGene Tree Parent Clade\tA\tB\tO\n"
        + (n0 or "N0.HOG01\tOG1\tn1\ta,b,c\ta,b\tz\nN0.HOG02\tOG2\tn2\td\t\ty\nN0.HOG03\tOG3\tn3\tm\t\t\n"),
        "tree": "((A,B),O);",
        "AA": "# Alignment 1: score=7 pvalue=.07 N=2 x&y plus\na 1 b 3 1\nc 2 q 4 1\n"
        "# Alignment 3: score=7 pvalue=.03 N=2 y&x plus\nb 3 a 1 1\nq 4 c 2 1\n",
        "ak": "id1\tid2\tks_NG86\na\tb\t0\nc\tq\t1.21\n",
        "AB": "# Alignment 4: score=7 pvalue=.02 N=3 x&u plus\na 1 a 1 1\nc 2 b 2 1\nd 3 e 3 1\n",
        "AO": "# Alignment 5: score=3 pvalue=.01 N=2 x&r plus\na 1 z 7 1\nd 3 y 8 1\n",
        "ok": "id1\tid2\tks_NG86\na\tz\t-1\nd\ty\t2.25\n",
    }
    pairs = [
        Pair(name="self", left="A", right="A", blocks="AA", ks="ak"),
        Pair(name="A vs B", left="A", right="B", blocks="AB"),
        Pair(name="A vs O", left="A", right="O", blocks="AO", ks="ok"),
    ]
    if extra:
        data["more"] = extra
        data["ks2"] = "id1\tid2\tks_NG86\nz\ta\t0.6\ny\td\t2.25\n"
        pairs.append(Pair(name="repeat", left="O", right="A", blocks="more", ks="ks2"))
    if not tree:
        del data["tree"]
    return Study(
        Project(orthogroups="n0", tree="tree" if tree else "", pairs=pairs),
        {k: Source(k, v.encode()) for k, v in data.items()},
    )


def setting(**kw):
    return View(chart="copies", outgroups=["O"], member_grid={}, **kw)


def test_direct_pairs_outgroups_filtered_and_unsupported_states():
    d = build()
    s = d.analyse(setting(ingroup_only=True))
    g = s.member_grid
    assert s.copies.taxa == ["A", "B"]
    assert g.total == 6 and g.q.row == 1 and g.q.column == 6
    assert g.info()["column"]["outgroup"] and len(g.info()["column_links"]) == 5
    assert len(g.cells) == 15 and len(list(g.records())) == 16
    assert g.cells[1, 2]["ks"] == 0 and g.cells[1, 2]["evidence"][0]["raw"] == 1
    assert g.cells[1, 2]["evidence"][0]["p"] == 0.07
    assert g.cells[1, 4]["state"] == "direct"  # same literal gene ID in separate species
    assert g.cells[1, 4]["evidence"][0]["ks_status"] == "not_supplied"
    assert g.cells[1, 5]["state"] == "apart"
    assert g.cells[2, 4]["state"] == "context"
    assert g.cells[4, 6]["state"] == "unavailable"
    assert g.cells[1, 6]["evidence"][0]["ks_status"] == "unscored"
    strict = d.analyse(setting(max_p=0.05)).member_grid
    assert strict.cells[1, 2]["state"] == "filtered"
    assert strict.cells[1, 2]["ks"] is None
    assert g.cells[1, 2]["state"] == "direct"  # no mutation across views
    assert d.analyse(setting(min_length=4)).member_grid.stats["direct"] == 0


def test_separate_runs_keep_method_and_unmeasured_values_distinct_without_species_tree():
    d = build("# Alignment 9: score=2 N=2 r&x plus\nz 7 a 1 1\ny 8 d 3 1\n", tree=False)
    g = d.analyse(setting()).member_grid
    assert g.current["ks"] is None
    assert [r["ks"] for r in g.current["evidence"]] == [None, 0.6]
    assert g.current["state"] == "direct"
    assert sum(row[1:3] == [1, 6] for row in g.records()) == 2
    assert g.cells[1, 2]["ks"] == 0
    assert "multi" in draw(g.s).svg()


@pytest.mark.parametrize("gene", ["z 7 a 9 1", "z 7 other 1 1"])
def test_coordinate_conflicts_across_inputs_including_off_tile_ids(gene):
    d = build("# Alignment 9: score=2 N=2 r&x plus\n" + gene + "\ny 8 d 10 1\n")
    g = d.analyse(setting()).member_grid
    assert g.member(1)["conflict"] and g.current["state"] == "conflict"
    assert all(r["ks"] is None and not r["block"] for r in g.current["evidence"])
    assert g.cells[1, 2]["state"] == "conflict"


def test_page_symmetry_n0_order_transitions_and_fallback():
    many = "N0.HOG01\tOG1\tm\t" + ",".join("a" + str(i) for i in range(23)) + "\ta,b\tz\n"
    d = build(n0=many)
    s = d.analyse(setting())
    g = s.member_grid
    assert g.total == 26 and g.info()["pages"] == 3 and len(g.cells) == 24
    assert g.info()["column"]["index"] == 26
    ET.fromstring(draw(s).svg(True))
    inverse = s.view.model_copy(update={"member_grid": MemberGridQuery(row=26, column=1)})
    inv = d.analyse(inverse)
    assert inv.member_grid.tile is g.tile
    assert list(inv.member_grid.records()) == list(g.records())
    middle = d.analyse(s.view.model_copy(update={"member_grid": MemberGridQuery(row=13, column=13)}))
    assert middle.member_grid.q.row != middle.member_grid.q.column
    full = d.analyse(s.view.model_copy(update={"member_grid": MemberGridQuery(row=13, column=19)}))
    assert len(full.member_grid.cells) == 66 and len(full.member_grid.info()["rows"]) == 12
    assert d.analyse(s.view.model_copy(update={"chart": "dots"})).view.member_grid is None
    d = build()
    assert d.analyse(setting(copies={"family": "N0.HOG03"})).view.member_grid is None
    assert d.analyse(setting(copies={"query": "absent"})).view.member_grid is None
    other = d.analyse(setting(copies={"family": "N0.HOG02"})).member_grid
    assert other.total == 2 and other.current["ks"] == 2.25


def test_sampled_block_masks_ks_but_not_presence():
    d = build()
    pair = d.pairs["self"]
    pair.sampled = set()
    pair.subset = True
    g = d.analyse(setting()).member_grid
    edge = g.cells[1, 2]
    assert edge["state"] == "direct" and edge["ks"] is None
    assert edge["evidence"][0]["ks_status"] == "not_sampled"


def test_export_and_review_include_exactly_the_active_tile(tmp_path):
    d = build()
    s = d.analyse(setting())
    table = report.save(s, tmp_path, "table")
    assert table.name == "Evolution_family_anchor_grid.tsv"
    archived = report.save(s, tmp_path, "zip")
    with ZipFile(archived) as z:
        assert z.read("results/family_anchor_grid.tsv") == table.read_bytes()
        assert "家族锚点矩阵" in z.read("results/review.html").decode()
        assert b"15 distinct pairs" in z.read("results/methods.txt")
    again = report.restore(archived.read_bytes())
    assert again.summary() == s.summary()
    assert sum(k == "copies" for _, k in report.book_views(s)) == 2
    assert len(ET.fromstring(draw(s).svg())) > 12
    with pytest.raises(ValueError):
        MemberGridQuery(row=True)


def test_all_three_by_three_graphs_agree_with_enumerated_permutations():
    for masks in product(range(8), repeat=3):
        valid = [p for p in permutations(range(3)) if all(masks[i] & (1 << j) for i, j in enumerate(p))]
        n, paths = complete_assignments(masks)
        assert n == len(valid)
        assert paths == [[sum(p[i] == j for p in valid) for j in range(3)] for i in range(3)]
    n, paths = complete_assignments([4095] * 12)
    assert n == factorial(12)
    assert set(sum(paths, [])) == {factorial(11)}
    with pytest.raises(ValueError):
        complete_assignments([1] * 13)
    with pytest.raises(ValueError):
        complete_assignments([8] * 3)


def test_complete_assignments_are_comparison_specific_and_cover_members_on_other_pages(
    tmp_path,
):
    n0 = "N0.HOG01\tOG1\tm\ta,c\ta,b\t" + ",".join("o" + str(i) for i in range(14)) + "\n"
    d = build(n0=n0)
    # Independent reverse run with only the opposite two edges.
    more = Pair(name="other run", left="B", right="A", blocks="reverse")
    other = Source(
        "reverse",
        b"# Alignment 8: score=9 pvalue=.09 N=2 u&x minus\na 1 c 2 1\nb 2 a 1 1\n",
    )
    d = Study(
        d.project.model_copy(update={"pairs": [*d.project.pairs, more]}),
        {**d.sources, "reverse": other},
    )
    g = d.analyse(View(chart="copies", member_grid=dict(row=13, column=17))).member_grid
    assert len(g.matchings) == 2
    for match in g.matchings:
        assert match["after"] == 1 and match["forced"] == 2
        assert match["through"] is None
    s = d.analyse(View(chart="copies", member_grid=dict(row=1, column=3)))
    assert [m["through"] for m in s.member_grid.matchings] == [1, 0]
    strict = d.analyse(s.view.model_copy(update={"max_p": 0.05}))
    assert [(m["before"], m["after"]) for m in strict.member_grid.matchings] == [
        (1, 1),
        (1, 0),
    ]
    assert len(list(s.member_grid.assignments.rows(s.member_grid))) == 9
    with ZipFile(report.save(s, tmp_path, "zip")) as z:
        assert len(z.read("results/family_anchor_matchings.tsv").splitlines()) == 9
    assert "One-to-one assignments" in draw(s).svg()
    assert not build().analyse(setting()).member_grid.matchings


def test_assignment_conflicts_cannot_create_unique_matches():
    d = build(
        "# Alignment 9: score=2 N=2 r&x plus\nz 7 a 9 1\ny 8 d 10 1\n",
        n0="N0.HOG01\tOG1\tn1\ta,c\ta,b\tz\n",
    )
    g = d.analyse(setting()).member_grid
    m = g.matchings[0]
    assert m["conflict"] and m["after"] is None and m["before"] is None
    head, entry = list(g.assignments.rows(g))
    assert len(head) == len(entry)
    assert "Check ID conflicts" in draw(g.s).svg()
