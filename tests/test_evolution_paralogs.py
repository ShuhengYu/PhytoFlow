"""Within-family links are always based on explicit member and anchor IDs."""

import json
from hashlib import sha256
from zipfile import ZipFile

from phytoflow.evolution import report, worker
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import Event, Pair, Project, View
from phytoflow.evolution.study import Source, Study


def source(k, txt):
    return Source(k, txt.encode())


def project():
    src = {
        "tree": source("tree", "(((A,B),C),O);"),
        "families": source(
            "families",
            "HOG\tOG\tGene Tree Parent Clade\tB\tA\tC\tO\n"
            "N0.HOG01\tog1\tn0\ta,b\ta,b,c,d\ta,b\ta,b\n"
            "N0.HOG02\tog2\tn1\tc,d\tX,Y\tc\td,c\n"
            "N0.HOG03\tog3\tn2\tX,Y\tz\t\t\n",
        ),
        "A": source(
            "A",
            "# Alignment 1: score=5 pvalue=.06 N=4 a&b plus\na 1 b 1 1\nc 2 d 2 1\nX 3 z 3 1\nm 6 n 6 1\n"
            "# Alignment 2: score=8 pvalue=.01 N=2 a&b plus\na 1 b 1 1\nX 3 Y 4 1\n"
            "# Alignment 3: score=5 pvalue=.09 N=2 b&a plus\nY 4 X 3 1\nb 1 a 1 1\n",
        ),
        "ak": source("ak", "id1\tid2\tks_NG86\nb\ta\t.2\nc\td\t-1\nm\tn\t.28\nX\tY\t0\n"),
        "B": source("B", "# Alignment 4: score=2 pvalue=.02 N=3 a&b plus\na 1 b 1 1\nc 3 d 4 1\nX 5 Y 5 1\n"),
        "bk": source("bk", "id1\tid2\tks_NG86\na\tb\t.4\nc\td\t.42\nX\tY\t.41\n"),
        "O": source("O", "# Alignment 5: score=4 N=2 c&d plus\na 1 b 3 1\nc 2 d 4 1\n"),
    }
    p = Project(
        tree="tree",
        orthogroups="families",
        pairs=[
            Pair(name="AA", left="A", right="A", blocks="A", ks="ak"),
            Pair(name="BB", left="B", right="B", blocks="B", ks="bk"),
            Pair(name="OO", left="O", right="O", blocks="O", ks="bk"),
        ],
    )
    return p, src


def view(**params):
    return View(
        chart="paralogs",
        outgroups=["O"],
        paralogs=params,
        events=[Event(name="H", source="AA", branch="A|B", interval=(0.2, 0.4))],
    )


def test_scoped_ids_repeats_zeroes_missing_uncorrected_interval_and_replay(tmp_path):
    p, src = project()
    st = Study(p, src)
    s = st.analyse(view())
    r = s.paralogs
    assert r.index.sizes == dict(descendant=1, shared=1, all_descendants=1, controls=1, paired=3, all=3)
    a = r.info()["selected"]
    assert (a["family"], a["descendants"], a["controls"], a["change"]) == ("N0.HOG01", 2, 1, None)
    assert (a["cell"]["hits"], a["cell"]["unestimated"]) == (1, 1)
    assert r.details[0]["blocks"] == 2 and r.details[0]["state"] == "hit"
    assert r.cell(0, "C")["hits"] is None
    assert r.cell(1, "A")["state"] == "outside"  # Ks 0 is measured
    assert r.cell(2, "A")["state"] == "single" and r.cell(2, "B")["state"] == "outside"
    assert r.meta["A"]["duplicates"] == 1 and r.meta["A"]["different"] == r.meta["A"]["unmatched"] == 1
    assert r.meta["O"]["outgroup"] and r.meta["O"]["role"] == "outgroup"
    assert len(list(r.records())) == 9 and len(list(r.records(selected=True))) == 5
    assert any(hit[0] == "paralog-focus" for hit in draw(s).targets)
    assert len(report.save(s, tmp_path, "table").read_text("utf-8-sig").splitlines()) == 5
    f = report.save(s, tmp_path, "zip")
    with ZipFile(f) as z:
        assert len(z.read("results/within_family_pairs.tsv").splitlines()) == 9
        assert len(z.read("results/within_family_counts.tsv").splitlines()) == 4
        review = z.read("results/review.html").decode()
        assert "家族锚点" in review and "unordered pairs of distinct genes" in review
        assert "runtime/phytoflow/evolution/paralogs.py" in z.namelist()
    assert s.summary() == report.restore(f.read_bytes()).summary()
    other = view(subset="all", query="n0.hog02", change="gain", page=31)
    other.mode = "anchors"
    other.tree_order = "outside_first"
    u = st.analyse(other)
    assert u.paralogs.index is r.index
    assert u.paralogs.visible[0] == "O" and u.view.paralogs.change == "all"
    assert u.view.paralogs.page == 1 and u.view.paralogs.family == "N0.HOG02"
    assert s.paralogs.q.family == "N0.HOG01"
    other.max_p = 0.05
    strict = st.analyse(other).paralogs
    assert strict.cell(0, "A")["state"] == "no_pair"  # reverse block P = .09
    assert strict.cell(0, "O")["state"] == "no_pair"
    assert strict.index is not r.index
    v = view()
    v.events[0].interval = (0, 0.1)
    event = st.analyse(v).paralogs
    assert event.index is not r.index and event.cell(1, "A")["hits"] == 1
    assert event.cell(0, "A")["state"] == "partial"


def test_choose_one_matching_self_run_per_species(tmp_path):
    p, src = project()
    p.pairs.append(p.pairs[1].model_copy(update={"name": "B second"}))
    p.pairs[-2].method = "ks"
    src["ok"] = source("ok", "id1\tid2\tks\na\tb\t0.21\n")
    p.pairs[-2].ks = "ok"
    st = Study(p, src)
    first = st.analyse(view(sources={"A": "B second", "other": "AA"})).paralogs
    assert first.meta["B"]["reason"] == "choose" and first.meta["O"]["reason"] == "method"
    assert first.cell(0, "B")["state"] == "unavailable" and first.q.sources == {}
    second = st.analyse(view(sources={"B": "B second"})).paralogs
    assert second.cell(0, "B")["hits"] == 1 and second.index.sizes["shared"] == 1
    source_data = src["A"].data.replace(b"a 1 b 1 1", b"a 5 b 1 1", 1)
    src["A"] = Source("A", source_data)
    r = Study(p, src).analyse(view()).paralogs
    assert r.meta["A"]["reason"] == "coordinates" and r.cell(0, "A")["pairs"] is None


def test_sample_overlap_does_not_mark_the_same_pair_twice(tmp_path):
    p, src = project()
    path = tmp_path / "a.collinearity"
    path.write_bytes(src["A"].data)
    meta, targets = worker.sample_targets(path, 1, True, ["A", "A"])
    ks = "id1\tid2\tks_NG86\n" + "".join(f"{g}\t{h}\t.3\n" for g, h in targets)
    meta["ks_sha256"] = sha256(ks.encode()).hexdigest()
    src["selection"] = source("selection", json.dumps(meta))
    src["ak"] = source("ak", ks)
    p.pairs[0].ks_sample = "selection"
    s = Study(p, src).analyse(view())
    d = s.paralogs
    assert d.meta["A"]["unsampled"] == 1
    assert d.details[0]["block"] in meta["selected"]
    assert d.details[0]["blocks"] == 2 and d.details[0]["ks"] == 0.3
    assert d.index.sizes["shared"] == 1
    assert any(row[10] == "unsampled" for row in list(d.records())[1:])


def test_outside_control_audit_keeps_hidden_unknown_and_low_copy_separate(tmp_path):
    import csv
    from io import StringIO

    p, src = project()
    data = Study(p, src)
    v = view(subset="all")
    v.ingroup_only = True
    s = data.analyse(v)
    a = s.paralogs
    assert set(a.controls) == {"O", "C"}
    assert a.meta["O"]["control"] and a.meta["C"]["control"]
    assert a.meta["C"]["sister"] and not a.meta["O"]["sister"]
    assert a.distribution == dict(hit=1, complete=0, incomplete=0, some=1, none=0, few=1, unavailable=0)
    assert a.row(0)["control_class"] == "hit" and a.row(0)["control_scored"] == 1
    assert a.row(1)["control_class"] == "some"
    assert a.row(2)["control_class"] == "few"
    assert len([r for r in draw(s).targets if r[0] == "pal-grade"]) == 6
    named = data.analyse(view(subset="all", controls="outgroups", control_state="complete"))
    b = named.paralogs
    assert b.controls == ["O"] and b.index is a.index and b.audit is not a.audit
    assert b.distribution["complete"] == 1 and b.before == 3 and b.matches.tolist() == [1]
    assert a.row(0)["retained"] and not b.row(0)["retained"]
    assert b.row(1)["control_class"] == "complete"
    sibling = data.analyse(view(subset="all", controls="sisters")).paralogs
    assert sibling.controls == ["C"]
    assert sibling.distribution["none"] == 1 and sibling.distribution["few"] == 2
    assert sibling.row(0)["controls"] == 1 and sibling.row(0)["control_hits"] == 0
    assert sibling.row(0)["control_multicopy"] == 1 and sibling.row(0)["control_anchored"] == 0
    # Moving the project outgroup boundary cannot reuse a stale control denominator.
    other = view(subset="all", controls="outgroups")
    other.outgroups = ["O", "C"]
    both = data.analyse(other).paralogs
    assert both.distribution == a.distribution and both.row(1)["control_class"] == "some"
    assert data.analyse(other.model_copy(update={"tree_order": "outside_first"})).paralogs.audit is both.audit
    with ZipFile(report.save(named, tmp_path, "zip")) as z:

        def rows(name):
            return list(
                csv.DictReader(
                    StringIO(z.read("results/within_family_" + name + ".tsv").decode("utf-8-sig")), delimiter="\t"
                )
            )

        counts = rows("counts")
        assert [r["family"] for r in counts if r["retained"] == "1"] == ["N0.HOG02"]
        assert [r["taxon"] for r in rows("coverage") if r["selected_control"] == "1"] == ["O"]
        controls = rows("controls")
        assert len(controls) == 7 and sum(int(r["retained"]) for r in controls) == 1
        assert sum(int(r["all_descendants_hit"]) for r in controls) == 1
        assert "家族锚点的对照范围" in z.read("results/review.html").decode()
    assert report.restore((tmp_path / "PhytoFlow_Evolution.zip").read_bytes()).summary() == named.summary()


def test_incomplete_control_is_not_a_fully_scored_nonhit_or_a_hit():
    p, src = project()
    data = Study(p, src)
    v = view(subset="all", controls="custom", selected_controls=["A"], control_state="incomplete")
    v.events[0] = Event(name="B", source="BB", branch="B", interval=(0.3, 0.4))
    s = data.analyse(v)
    a = s.paralogs
    assert a.before == 3 and a.matches.tolist() == [0]
    assert a.row(0)["control_scored"] == 1 and a.row(0)["control_complete"] == 0
    assert a.row(0)["control_class"] == "incomplete"
    assert a.row(1)["control_class"] == "complete"  # zero is a valid score
    changed = view(subset="all", controls="custom", selected_controls=["A", "O"], control_state="complete")
    # Stale custom selections fail closed, with no silent shrink to O.
    x = data.analyse(changed).paralogs
    assert x.controls == [] and x.missing == ["A"] and x.distribution["unavailable"] == 3
    assert len(x.matches) == 0 and x.row(1)["control_class"] == "unavailable"
    fresh = view(subset="all", controls="outgroups")
    fresh.outgroups = []
    y = data.analyse(fresh)
    assert y.paralogs.distribution["unavailable"] == 3
    assert draw(y)
    scoped = data.analyse(
        view(controls="custom", selected_controls=["O"], query="HOG02", subset="all", control_state="few")
    ).paralogs
    assert scoped.before == 1 and scoped.distribution["complete"] == 1 and len(scoped.matches) == 0
    assert scoped.all_hits["hit"] == 1


def test_invalid_controls():
    import pytest

    for controls, selected in (("outside", ["A"]), ("custom", []), ("custom", ["B", "B"]), ("custom", [""])):
        with pytest.raises(ValueError):
            view(controls=controls, selected_controls=selected)
