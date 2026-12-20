"""Full-tree versus a monophyletic refit, using deliberately unrelated CAFE node IDs."""

from hashlib import sha256
from zipfile import ZipFile

import pytest

from phytoflow.evolution import report
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import FamilyReference, Project, Receipt, RefitQuery, TimeReference, View
from phytoflow.evolution.study import Source, Study


def inputs():
    a = [
        ("f1", 3, 2, 2, 1, 1),
        ("f2", 1, 1, 1, 2, 1),
        ("f3", 6, 4, 2, 4, 1),
        ("f4", 1, 2, 2, 1, 2),
        ("only_a", 0, 2, 2, 2, 1),
    ]
    # Reverse family order, tip order and all numeric path labels in B.
    b = [("f4", 1, 2, 2), ("only_b", 2, 1, 1), ("f3", 6, 4, 3), ("f2", 1, 1, 2), ("f1", 3, 2, 4)]
    sources = {}

    def put(k, value):
        sources[k] = Source(k, value.encode())
        return k

    def fit(prefix, table, nodes, index, parent, report_text):
        def out(kind, fields, rows):
            return put(
                prefix + kind, "\n".join(["\t".join(fields), *("\t".join(map(str, r)) for r in rows)]) + "\n"
            )

        header = ["FamilyID", *nodes]
        deltas = [[r[i] - r[j] for i, j in zip(index, parent)] for r in table]
        return dict(
            report=put(prefix + "r", report_text),
            cafe=out(
                "c",
                ["Taxon_ID", "Increase", "Decrease"],
                [[k, sum(x[i] > 0 for x in deltas), sum(x[i] < 0 for x in deltas)] for i, k in enumerate(nodes)],
            ),
            changes=out("d", header, [[r[0], *d] for r, d in zip(table, deltas)]),
            counts=out("n", header, [[r[0], *(r[i] for i in index)] for r in table[::-1]]),
            tests=out("p", ["FamilyID", "Pvalue"], [[r[0], (i + 1) * 0.01] for i, r in enumerate(table)]),
        )

    fa = fit(
        "a",
        a,
        ["A<1>", "B<2>", "<3>", "O<4>", "<5>"],
        [1, 2, 3, 4, 5],
        [3, 3, 5, 5, 5],
        "Tree: ((A:1,B:1):1,O:2);\n# IDs of nodes: ((A<1>,B<2>)<3>,O<4>)<5>;\n",
    )
    fb = fit(
        "b",
        b,
        ["B<90>", "A<45>", "<7>"],
        [2, 1, 3],
        [3, 3, 3],
        "Tree: (B:1,A:1);\n# IDs of nodes: (B<90>,A<45>)<7>;\n",
    )
    p = Project(tree=put("tree", "(O:2,(A:1,B:1):1);"), scale=1, **fa, family_reference=FamilyReference(**fb))
    return p, sources


def receipt(files, sources, digit="a"):
    return Receipt(
        engine="cafe",
        parameters={},
        stats={},
        notes=[],
        matrix_sha256=digit * 64,
        job_sha256="f" * 64,
        outputs={k: sha256(sources[v].data).hexdigest() for k, v in files.items()},
    )


def test_refit_with_explicit_secondary_dates_never_weakens_time_checks(tmp_path):
    p, src = inputs()
    p.family_reference.clock = "comparison"
    with pytest.raises(ValueError, match="Supply clock B"):
        Study(p, src)
    p.time_reference = TimeReference(tree="clock", scale=1)
    src["clock"] = Source("clock", b"(B:4,(O:2,A:2):2);")
    with pytest.raises(ValueError, match="same rooted topology"):
        Study(p, src)
    src["clock"] = Source("clock", b"(O:4,(A:1.5,B:1.5):2.5);")
    s = Study(p, src).analyse(View(chart="refit", refit={"branch": "A"}))
    assert s.refit["clock"] == "comparison" and s.refit["edge"]["length_b_ma"] == 1.5
    assert s.refit["edge"]["length_a_ma"] == 1
    assert "Fit B uses clock B" in draw(s).svg()
    assert report.restore(report.save(s, tmp_path, "zip").read_bytes()).summary() == s.summary()
    p.family_reference = FamilyReference(
        clock="comparison", **{k: getattr(p, k) for k in p.family_reference.sources()}
    )
    with pytest.raises(ValueError, match="relative branch lengths disagree"):
        Study(p, src)
    p.family_reference.clock = "primary"
    assert Study(p, src).refit.metrics["different"] == 0


def test_refit_comparison_signs_and_reconstructed_roots(tmp_path):
    p, src = inputs()
    st = Study(p, src)
    s = st.analyse(View(outgroups=["O"], chart="refit", refit={"branch": "A"}))
    r = s.refit
    assert "refit_source" in s.warnings
    assert r["families_a"] == r["families_b"] == 5 and r["shared"] == 4
    assert r["omitted"] == ["O"] and set(r["branches"]) == {"A", "B"}
    assert r["edge"]["parent"] == "A|B" and r["edge"]["all_a"] == [2, 2]
    assert r["edge"]["cells"] == [[1, 0, 1], [0, 0, 1], [0, 0, 1]]
    assert [r["edge"][k] for k in ("reverse", "magnitude", "switch", "equal")] == [1, 1, 1, 1]
    assert r["total"] == 3 and r["family_rows"][0]["family"] == "f1"
    first = r["family_rows"][0]
    assert first["a"]["parent"] == 2 and first["b"]["parent"] == 4
    assert first["a"]["child"] == first["b"]["child"] == 3
    assert first["a"]["change"] == -first["b"]["change"] == 1
    assert first["a"]["p"] == 0.01 and first["b"]["p"] == 0.05
    assert "Paired states" in draw(s).svg()
    # Hiding O must leave both fits unchanged. The incoming edge to A|B is never reused.
    inner = st.analyse(s.view.model_copy(update={"ingroup_only": True}))
    assert inner.refit == s.refit
    assert "A|B" not in r["branches"] and len(st.matrix.columns) == 4
    for subset, total in dict(
        equal=1, reverse=1, magnitude=1, switch=1, different=3, common=4, only_a=1, only_b=1, all=6
    ).items():
        q = RefitQuery(branch="A", subset=subset, page=99)
        k = st.refit.info(q, True)
        assert k["total"] == total and q.page == 1
    table = report.save(s, tmp_path, "table").read_bytes()
    assert len(table.splitlines()) == 7
    path = report.save(s, tmp_path, "zip")
    with ZipFile(path) as z:
        assert z.read("results/refit_families.tsv") == table
        assert len(z.read("results/family_refit.tsv").splitlines()) == 3
        assert b"4 shared family IDs" in z.read("results/methods.txt")
        assert "家族重拟合" in z.read("results/review.html").decode()
        assert b"runtime/phytoflow/evolution/refit.py" in "\n".join(z.namelist()).encode()
    assert report.restore(path.read_bytes()).summary() == s.summary()


def test_zero_p_sensitivity_and_change_in_bh_screen(tmp_path):
    p, src = inputs()
    src["ap"] = Source("ap", b"FamilyID\tPvalue\nf1\t0\nf2\t.2\nf3\t.01\nf4\t0\nonly_a\t.5\n")
    src["bp"] = Source("bp", b"FamilyID\tPvalue\nf1\t.8\nf2\t0\nf3\t0\nf4\t0\nonly_b\t.9\n")
    s = Study(p, src).analyse(View(chart="refit", refit={"branch": "A", "subset": "bh_switch"}))
    m = s.study.matrix
    assert m.test_info == dict(tests=5, reported_zero=2, positive_min=0.01, raw_hits=3, bh_hits=3, bh_sensitivity=3)
    assert s.refit["tests_b"]["bh_sensitivity"] == 0 and s.refit["tests_b"]["bh_hits"] == 3
    assert s.refit["screen"] == dict(
        changed=3, zero_changed=3, raw_changed=2, bh_changed=2, both=2, a_only=1, b_only=1
    )
    assert {r["family"] for r in s.refit["family_rows"]} == {"f1", "f2"}
    for subset, ids in [("both", {"f3", "f4"}), ("only_a", {"f1"}), ("only_b", {"f2"}), ("neither", set())]:
        chosen = s.study.analyse(View(chart="refit", refit={"branch": "B", "subset": "bh_" + subset}))
        assert {r["family"] for r in chosen.refit["family_rows"]} == ids
    assert "cafe_p_zero" in s.warnings and m.adjusted[m.lookup["f1"]] == 0
    with ZipFile(report.save(s, tmp_path, "zip")) as z:
        assert len(z.read("results/paired_family_tests.tsv").splitlines()) == 5
        assert "家族检验的重复性" in z.read("results/review.html").decode()
        assert len(z.read("results/family_test_audit.tsv").splitlines()) == 3
    src["bp"] = Source("bp", b"FamilyID\tPvalue\nf1\t0\nf2\t0\nf3\t0\nf4\t0\nonly_b\t0\n")
    assert Study(p, src).refit.b.test_info["bh_sensitivity"] is None
    p.family_reference.tests = ""
    a = Study(p, src).analyse(s.view)
    assert a.view.refit.subset == "different" and a.refit["screen"] is None


def test_receipt_and_identity():
    p, src = inputs()
    q = p.family_reference
    fa = {k: getattr(p, k) for k in q.sources()}
    p.receipts = [receipt(fa, src)]
    q.receipt = receipt(q.sources(), src)
    assert Study(p, src).refit.same_source
    q.receipt = receipt(q.sources(), src, "b")
    with pytest.raises(ValueError, match="same original family table"):
        Study(p, src)
    q.receipt = receipt(q.sources(), src)
    src["bc"] = Source("bc", src["bc"].data + b"\n")
    with pytest.raises(ValueError, match="receipt"):
        Study(p, src)


def test_mismatched_tips_or_fitted_time_fail():
    p, src = inputs()
    # Shift every node in B for f1. All branch differences still match within B.
    src["bn"] = Source("bn", src["bn"].data.replace(b"f1\t2\t3\t4", b"f1\t3\t4\t5"))
    with pytest.raises(ValueError, match="Different observed counts"):
        Study(p, src)
    p, src = inputs()
    src["br"] = Source("br", src["br"].data.split(b"\n", 1)[1])
    with pytest.raises(ValueError, match="fitted times"):
        Study(p, src)
    p, src = inputs()
    p.counts = ""
    with pytest.raises(ValueError, match="Fit A needs"):
        Study(p, src)
    p, src = inputs()
    src["br"] = Source("br", src["br"].data.replace(b"B", b"O"))
    with pytest.raises(ValueError, match="topology or taxa"):
        Study(p, src)


def test_orthogroups_check_covers_b_only_families():
    p, src = inputs()
    p.orthogroups = "raw"
    src["raw"] = Source("raw", b"Desc\tFamily ID\tO\tA\tB\nX\tonly_b\t0\t12\t1\n")
    with pytest.raises(ValueError, match="Conflicting observed"):
        Study(p, src)


def test_identical_fits_and_query():
    p, src = inputs()
    p.family_reference = FamilyReference(**{k: getattr(p, k) for k in p.family_reference.sources()})
    st = Study(p, src)
    assert st.refit.metrics["different"] == 0
    assert st.refit.metrics["shared_edges"] == 4 and not st.refit.omitted
    assert st.analyse(View(chart="refit")).refit["family_rows"] == []
    s = st.analyse(View(chart="refit", refit={"branch": "O", "subset": "all", "query": "F2"}))
    assert len(s.refit["family_rows"]) == 1 and s.refit["family_rows"][0]["family"] == "f2"


def location_inputs(full=True, conflict=False, extra=0):
    from phytoflow.evolution.models import Pair

    p, src = inputs()
    for key, obj in list(src.items()):
        v = obj.data.decode()
        for i, k in enumerate(("f1", "f2", "f3", "f4", "only_a", "only_b"), 1):
            v = v.replace(k + "\t", f"N0.HOG{i}\t")
        src[key] = Source(key, v.encode())
    counts = [(3, 2, 1), (1, 1, 2), (6, 4, 4), (1, 2, 1), (0, 2, 2)]
    mat = ["HOG\tOG\tGene Tree Parent Clade\tB\tO\tA"]
    for i, (a, b, o) in enumerate(counts, 1):
        # The ID "a1" is used in two different species to detect a wrong ID-only join.
        def names(t, n, *, i=i):
            return ", ".join(t + str(i) + (str(k) if k else "") for k in range(n))

        mat.append(f"N0.HOG{i}\tOG{i}\tn0\t{names('b', b)}\t{names('a', o)}\t{names('a', a)}")
    src["N0"] = Source("N0.tsv", ("\n".join(mat) + "\n").encode())
    p.orthogroups = "N0"
    src["ab"] = Source(
        "a.collinearity",
        b"# Alignment 1: score=8 pvalue=0.1 N=2 A2&B1 plus\na1 1 b1 2 1\na2 5 b2 3 1\n"
        b"# Alignment 2: score=8 pvalue=0.5 N=2 A2&B1 plus\na1 1 b1 2 1\na4 6 b4 5 1\n",
    )
    pair = Pair(name="ab", left="A", right="B", blocks="ab")
    if full:
        rows = [
            ("A10", "a3", 1),
            ("A2", "a1", 2 if conflict else 1),
            ("A2", "a11", 3),
            ("A2", "a12", 4),
            ("A2", "a2", 5),
            ("A2", "a4", 6),
            ("A2", "noHOG", 9),
        ]
        rows.extend((f"A{20 + i}", f"unknown-{i}", 18) for i in range(extra))
        src["gff"] = Source("a.gff", "".join(f"{c}\t{g}\t1\t9\t+\t{r}\n" for c, g, r in rows).encode())
        pair.gff1 = "gff"
    p.pairs = [pair]
    return Study(p, src)


def mapped(st, **query):
    return st.analyse(View(chart="locations", outgroups=["O"], locations={"branch": "A", "species": "A", **query}))


def test_locate_members_not_duplicated_by_multiple_anchors(tmp_path):
    st = location_inputs()
    s = mapped(st, size=3)
    d = s.locations
    assert d.family_total == 5 and d.family_gain == d.family_loss == 2
    assert d.taxa["O"]["expected"] == 10 and d.taxa["O"]["placed"] is None
    assert d.taxa["A"]["origin"] == "coordinates" and d.taxa["B"]["origin"] == "anchors"
    assert d.taxa["A"]["placed"] == 6 and d.taxa["A"]["unplaced"] == 5
    assert d.taxa["A"]["gain"] == 4 and d.taxa["A"]["loss"] == 1
    assert d.taxa["B"]["placed"] == 3 and d.taxa["B"]["scope"] == "sister"
    assert d.chroms == ["A2", "A10"]
    assert d.bins["A2"].tolist() == [[2, 0, 0], [1, 1, 1], [0, 0, 0]]
    assert d.info()["total"] == 5 and len(list(d.records())) == 7
    assert "Chromosomal distribution" in draw(s).svg()
    assert all(r["copies"]["species"] == "A" for r in d.info()["rows"])
    assert s.summary()["locations"]["rows"][0]["chromosome"] == "A2"
    path = report.save(s, tmp_path, "zip")
    with ZipFile(path) as z:
        assert len(z.read("results/location_members.tsv").splitlines()) == 7
        assert len(z.read("results/location_windows.tsv").splitlines()) == 5
        assert len(z.read("results/location_taxa.tsv").splitlines()) == 4
        assert "分支家族" in z.read("results/review.html").decode()
    assert report.restore(path.read_bytes()).summary() == s.summary()
    region = mapped(st, chromosome="A2", start=6, size=3, direction="all", separate=True)
    assert region.view.locations.start == 4 and region.locations.info()["end"] == 6
    assert {r["gene"] for r in region.locations.info()["rows"]} == {"a12", "a2", "a4"}
    assert len(report.save(region, tmp_path, "table").read_bytes().splitlines()) == 4
    assert "Independent scales" in draw(region).svg()
    result = mapped(st, query="A11", gate="paired")
    assert result.locations.info()["family_total"] == 4
    f = result.locations.info()["rows"][0]
    assert f["anchored"] is False and f["change"] == 1 and f["secondary"] == -1
    assert mapped(st, gate="bh").locations.family_total == 5
    assert mapped(st, gate="paired", branch="A|B").view.locations.gate == "all"


def test_placement_is_structural_partial_and_conflict_aware():
    st = location_inputs(full=False)
    a = mapped(st, direction="all")
    t = a.locations.taxa["A"]
    assert t["origin"] == "anchors" and t["placed"] == 3 and t["unplaced"] == 8
    assert {r["gene"] for r in a.locations.info()["rows"]} == {"a1", "a2", "a4"}
    b = st.analyse(a.view.model_copy(update={"ingroup_only": True, "min_length": 5}))
    assert b.locations.info() == a.locations.info()
    bad = mapped(location_inputs(conflict=True))
    assert "location_unmatched" in bad.warnings
    assert bad.locations.taxa["A"]["problem"] == "anchor"
    assert bad.locations.taxa["A"]["placed"] is None and bad.view.locations.species == "B"


def test_map_pages_keep_session_state_and_proportions():
    s = mapped(location_inputs(extra=24), natural=False, chromosome="A43")
    assert s.locations.chroms[0] == "A10" and s.locations.seq_page == 2
    snapshots = [a.locations for a, k in report.book_views(s) if k == "locations"]
    assert len(snapshots) == 3 and sum(len(a.visible) for a in snapshots) == 26
    assert snapshots[0].visible[0] == "A10" and s.locations.visible == ["A42", "A43"]
    assert mapped(location_inputs(), size=1000000000).locations.bins["A2"].tolist() == [[3, 1, 1]]
