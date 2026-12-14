"""Observed family counts, membership, export and model-to-table reconciliation."""

from __future__ import annotations

from xml.etree import ElementTree as ET
from zipfile import ZipFile

import pytest

from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import CopyQuery, LocusQuery, Pair, Project, View
from phytoflow.evolution.report import restore, save
from phytoflow.evolution.study import Source, Study

N0 = (
    "HOG\tOG\tGene Tree Parent Clade\tO2\tA\tO1\tB\n"
    "N0.HOG00\tOG1\tn0\tfoo\ta1\t\tb1\n"
    "N0.HOG01\tOG1\tn4\to2\ta2\tx\tb2\n"
    "N0.HOG02\tOG2\tn3\t\ta3, a4\t\t\n"
    "N0.HOG03\tOG3\tn7\ta1\t\ty\t\n"
)
BLOCK = "# Alignment 11: score=106 pvalue=0.02 N=2 c&d plus\na1 1 b1 3 1\na3 2 b3 4 1\n"
NAMES = ["O1", "O2"]


def study(raw=N0, tree="(((A,B),O1),O2);", pair=False):
    kwargs = {"orthogroups": "m"}
    data = {"m": Source("N0.tsv", raw.encode())}
    if tree:
        kwargs["tree"] = "t"
        data["t"] = Source("tree", tree.encode())
    if pair:
        kwargs["pairs"] = [Pair(name="AB", left="A", right="B", blocks="b")]
        data["b"] = Source("blocks", BLOCK.encode())
    return Study(Project(**kwargs), data)


def copies(st, hidden=False, **q):
    return st.analyse(View(chart="copies", outgroups=NAMES, ingroup_only=hidden, copies=CopyQuery(**q)))


def test_observed_counts_are_distinct_from_inferred_differences(tmp_path):
    st = study()
    a = copies(st)
    assert a.available == ["atlas", "copies"] and not a.study.cafe
    assert a.copies.stats == dict(all=4, single=1, shared=1, single_in=2, in_only=1, out_only=1, multiple=1)
    assert list(a.copies.records())[1] == ["N0.HOG00", "OG1", 1, 1, 0, 1]
    h = copies(st, True, subset="single_in", order="total")
    assert h.copies.taxa == ["A", "B"] and h.copies.stats == a.copies.stats
    assert h.copies.info()["ids"] == ["N0.HOG01", "N0.HOG00"]
    assert list(h.copies.records())[0] == ["family", "parent_OG", "O2", "A", "O1", "B"]
    assert h.summary()["copies"]["members"]
    assert not h.summary()["copies"]["trace"]
    assert ET.fromstring(draw(h).svg(True)) is not None
    z = save(h, tmp_path, "zip")
    with ZipFile(z) as src:
        assert "results/observed_copies.tsv" in src.namelist()
    b = restore(z.read_bytes())
    assert h.view == b.view and h.copies.info() == b.copies.info()
    assert len(save(h, tmp_path, "table").read_text(encoding="utf-8-sig").splitlines()) == 3


def test_gene_links_are_exact_and_scoped_to_taxon():
    st = study(pair=True)
    c = copies(st, query="A3")
    assert c.view.copies.species == "A"
    assert c.copies.genes == [dict(id="a3", linked=True), dict(id="a4", linked=False)]
    assert st.observed.locate("A", "a1")["family"] == "N0.HOG00"
    assert st.observed.locate("O2", "a1")["family"] == "N0.HOG03"
    assert st.observed.locate("B", "a1") is None
    assert st.observed.locate("A", "a") is None
    locus_view = st.analyse(View(chart="locus", locus=LocusQuery(species="A", gene="a1")))
    assert locus_view.summary()["anchor_family"] == dict(family="N0.HOG00", species="A", page=1, members_page=1)
    miss = copies(st, query="absent")
    assert not miss.copies.rows and "No families" in draw(miss).svg()
    assert copies(st, query="OG1").copies.info()["parent"] == "OG1"


def test_matrix_can_be_viewed_without_a_tree_and_does_not_imply_times():
    o = study(tree="")
    assert o.analyse().available == ["copies"]
    assert o.analyse().view.chart == "copies"
    assert o.analyse().tree is None
    assert "TABLE ORDER" in draw(o.analyse()).svg()
    assert copies(o, subset="out_only").copies.info()["ids"] == ["N0.HOG03"]
    q = o.analyse(View(copies=CopyQuery(subset="out_only")))
    assert q.view.copies.subset == "all" and not q.copies.out


@pytest.mark.parametrize(
    "raw,match",
    [
        (N0.replace("O1\tB", "O1\tY"), "match all tips"),
        (N0.replace("a3, a4", "a1, a4"), "repeated membership"),
        (N0.replace("N0.HOG00", "N1.HOG00"), "root-level"),
        ("Orthogroup\tA\tB\tO1\tO2\tTotal\nF1\t1\t2\t3\t4\t9\n", "Total"),
        ("Desc\tFamily ID\tA\tA\tO1\tO2\nx\tF1\t1\t2\t3\t4\n", "species"),
    ],
)
def test_wrong_denominators_are_blocked(raw, match):
    with pytest.raises(ValueError, match=match):
        study(raw)


def test_paginated_query_and_all_matching_export(tmp_path):
    text = "Orthogroup\tA\tB\tO1\tO2\tTotal\n" + "".join(f"OG{i}\t{i}\t1\t1\t1\t{i + 3}\n" for i in range(31))
    st = study(text)
    a = copies(st, order="range", page=98)
    assert a.view.copies.page == 3 and len(a.copies.rows) == 7
    assert a.copies.info()["ids"][:2] == ["OG6", "OG5"]
    assert len(save(a, tmp_path, "table").read_text().splitlines()) == 32
    assert copies(st, subset="single").copies.info()["ids"] == ["OG1"]
    s = copies(study(N0.replace("a3, a4", ", ".join(f"gene{n}" for n in range(150)))), query="gene124")
    assert s.view.copies.members_page == 4 and s.copies.genes[4]["id"] == "gene124"


def test_outgroup_single_copy_exceptions_remain_in_ingroup_display(tmp_path):
    d = study(N0 + "N0.HOG04\tOG4\tn4\to4\ta9\tx4, y4\tb9\n")
    for hidden in (False, True):
        s = copies(d, hidden, subset="single_diff")
        counts = s.copies.info()["stats"]
        assert counts["single_in"] == 3 and counts["single"] == 1 and counts["single_diff"] == 2
        assert list(s.copies.records())[1:] == [["N0.HOG00", "OG1", 1, 1, 0, 1], ["N0.HOG04", "OG4", 1, 1, 2, 1]]
        assert "1 copies" not in draw(s).svg(True)
        assert restore(save(s, tmp_path, "zip").read_bytes()).summary() == s.summary()
    no_out = d.analyse(View(chart="copies", copies=CopyQuery(subset="single_diff")))
    assert no_out.view.copies.subset == "all" and "single_diff" not in no_out.copies.info()["stats"]
