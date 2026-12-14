"""Multi-copy trees are joined by member, and tested without rerooting or pruning."""

from hashlib import sha256
import json
from zipfile import ZipFile

import pytest

from phytoflow.evolution import report
from phytoflow.evolution.copy_tree import CopyNewick
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import Pair, Project, View
from phytoflow.evolution.study import Source, Study

HEADER = "HOG\tOG\tGene Tree Parent Clade\tA\tB\tO\tP\n"
FAMILY = "N0.HOG01\tOG1\tn0\ta1,a2\tb1,b2\to1\tp1\n"
SIBLING = "N0.HOG02\tOG1\tn1\taa\tbb\t\t\n"
A = "((a1,b1)99:1,(a2,b2):1,o1,p1,(aa,bb));"
B = "(p1,(B|b2,A|a2)73:1,((bb,aa),o1),(B_b1,A_a1)90:1);"
TREES = f"method\tOG\tnewick\nRaw\tOG1\t{A}\nResolved\tOG1\t{B}"
AB = (
    "# Alignment 1: score=8 pvalue=.05 N=3 a&b plus\na1 1 b1 1 1\na2 2 b2 2 1\naa 3 bb 3 1\n"
    "# Alignment 2: score=4 pvalue=.01 N=2 a&b plus\na1 1 b1 1 1\nc 4 d 4 1\n"
)


def project(trees=TREES, matrix=HEADER + FAMILY + SIBLING, *, species="(((A,B),O),P);", blocks=AB, more=None):
    items = {"n": matrix, "t": trees}
    pairs = []
    if species:
        items["s"] = species
    if blocks:
        items["ab"] = blocks
        pairs.append(Pair(name="AB", left="A", right="B", blocks="ab"))
    if more:
        items["ba"] = more
        pairs.append(Pair(name="BA", left="B", right="A", blocks="ba"))
    p = Project(orthogroups="n", copy_trees="t", tree="s" if species else "", pairs=pairs)
    return Study(p, {k: Source(k, text.encode()) for k, text in items.items()})


def scene(st, params=None, **kw):
    return st.analyse(View(chart="copytree", outgroups=["O", "P"], copytree=params or {}, **kw))


def test_full_tree_display_linkage_no_ks_and_project_replay(tmp_path):
    s = scene(project())
    p = s.copytree
    r = p.info()
    assert r["stats"]["family"] == "N0.HOG01"
    assert r["tips"] == 16 and r["paired"] == 1 and r["foldable"] == 2
    assert r["stats"]["observed"] == r["stats"]["expected"] == 6
    assert r["stats"]["anchored"] == r["stats"]["shared"] == 2
    assert r["groups"][0]["a"] == ("99",) and r["groups"][0]["b"] == ("90",)
    assert r["links"][0]["block"] == "1" and r["links"][0]["blocks"] == 2
    assert r["members"][p.q.member - 1]["gene"] == "a1"
    assert p.result.scores["N0.HOG02"]["status"] == "no_outside"
    assert sum(g["outgroup"] for g in r["members"]) == 2
    assert r["sizes"] == dict(all=2, tested=1, multiple=1, shared=1, changed=0, anchored=1, untested=1)
    assert {"ct-group", "ct-expand", "ct-member"} <= {hit[0] for hit in draw(s).targets}
    assert "N0.HOG01" in draw(s).svg()
    dst = report.save(s, tmp_path, "zip")
    with ZipFile(dst) as z:
        for name, n in [("families", 2), ("members", 16), ("groups", 2), ("links", 2)]:
            assert len(z.read("results/copy_tree_" + name + ".tsv").splitlines()) == n + 1
        assert "多拷贝树" in z.read("results/review.html").decode()
        assert "runtime/phytoflow/evolution/copy_tree.py" in z.namelist()
        assert "runtime/phytoflow/evolution/copy_figure.py" in z.namelist()
    restored = report.restore(dst.read_bytes())
    assert restored.summary() == s.summary()
    assert list(restored.copytree.groups_table()) == list(p.groups_table())
    assert json.loads(list(p.groups_table())[1][10]) == [["A", "a1"], ["B", "b1"]]


def test_ingroup_only_rotate_search_and_pagination_preserve_full_mapping(tmp_path):
    d = project()
    p = scene(d).copytree
    v = scene(
        d, dict(fold=False, group=2, rotate=False, query="B2", subset="shared", pair_page=18), ingroup_only=True
    )
    assert v.copytree.result is p.result
    assert len(v.copytree.matches) == 1
    assert v.view.copytree.group == 2 and v.view.copytree.pair_page == 1
    assert v.copytree.genes[v.view.copytree.member - 1].gene == "a2"
    assert len(v.copytree.genes) == len(v.copytree.second) == 8
    assert not any(hit[0] == "ct-expand" for hit in draw(v).targets)
    assert len(report.save(v, tmp_path, "table").read_text("utf-8-sig").splitlines()) == 2
    q = scene(d, dict(cursor=2, member=128, group=2)).copytree
    assert q.q.family == "N0.HOG02" and q.genes[q.q.member - 1].family == q.q.family
    assert q.q.group == 1 and q.row["groups_a"] is None
    e = scene(d, dict(query="not_a_gene", member=12, pair_page=9))
    assert e.view.copytree.member == 0 and e.view.copytree.pair_page == 1
    assert "no match" in draw(e).svg()


def test_both_sides_root_dedup_zero_and_whole_input_context():
    # The {a1,b1} side occurs only as the complement of a labelled clade.
    t = scene(project("(a1,b1,((a2,b2):0,o1,p1,(aa,bb))96:1);")).copytree
    assert t.row["groups_a"] == 1 and t.row["excluded_zero_a"] == 1
    assert t.groups[0].a == ("96",) and t.row["groups_b"] is None and t.row["anchored"] == 1
    root = scene(project("((a1,b1)99:0,((a2,b2),o1,p1,(aa,bb))41:1);")).copytree
    assert root.row["groups_a"] == 2 and root.groups[0].a == ("99", "41")
    z = scene(project("((a1,b1):0,((a2,b2),o1,p1,(aa,bb)):0);")).copytree
    assert z.row["groups_a"] == 1 and z.row["excluded_zero_a"] == 1
    # Removing the other HOG would manufacture an additional exact group.
    contaminated = scene(project("((a1,b1,(aa,bb)),(a2,b2),o1,p1);"))
    assert contaminated.copytree.row["groups_a"] == 1
    assert contaminated.copytree.info()["foldable"] == 2
    assert "N0 FAMILY" in draw(contaminated).svg()


def test_exact_members_not_counts_and_escape_method_name(tmp_path):
    changed = TREES.replace("B|b2", "B|b1").replace("B_b1", "B_b2").replace("Raw", "<probe>")
    s = scene(project(changed))
    p = s.copytree
    assert p.row["groups_a"] == p.row["groups_b"] == 2
    assert p.row["shared"] == p.row["anchored"] == 0
    assert len(p.groups) == 4 and p.result.sizes["changed"] == 1
    assert sum(x.links["apart"] for x in p.groups) == 2
    assert all(x.a is None or x.b is None for x in p.groups)
    html = report.save(s, tmp_path, "html").read_text("utf-8")
    assert "<probe>" not in html and "&lt;probe&gt;" in html
    assert "<probe>" not in draw(s).svg()


def test_block_filters_conflicts_absent_and_no_context():
    d = project()
    p = scene(d).copytree
    t = scene(d, max_p=0.02).copytree
    assert t.result is not p.result and t.row["shared"] == 2 and t.row["anchored"] == 1
    assert t.groups[1].links["no_context"] == 1 and t.selected_links[0]["block"] == "2"
    r = scene(project(blocks=None)).copytree
    assert r.selected_links[0]["state"] == "no_comparison"
    t = scene(project(more="# Alignment 8: score=8 N=2 b&a plus\nb1 1 a1 8 1\nb2 2 a2 9 1\n")).copytree
    assert len(t.cross.bad) == 2 and t.row["anchored"] == 0
    assert t.selected_links[0]["state"] == "conflict" and not t.selected_links[0]["block"]


def test_untested_no_tree_partial_and_reused_accessions():
    d = project(species="", blocks=None)
    s = scene(d)
    assert s.copytree.row["status"] == "no_branch" and s.copytree.row["groups_a"] is None
    assert draw(s).svg()
    x = scene(project(A.replace("a2,", "").replace("(b2):1", "b2:1")))
    assert x.copytree.row["status"] == "partial" and x.copytree.info()["partial"] == 1
    same = HEADER + FAMILY.replace("b1,b2", "a1,b2")
    with pytest.raises(ValueError, match="one N0 match"):
        project(A, matrix=same + SIBLING)
    tree = A.replace("a1,b1", "A|a1,B|a1")
    x = scene(project(tree, matrix=same + SIBLING))
    assert x.copytree.row["groups_a"] == 2
    fail = scene(project(), dict(branch="A|B|O"))
    assert fail.copytree.row["status"] == "tested" and fail.copytree.row["groups_a"] == 0


@pytest.mark.parametrize(
    "bad",
    [
        TREES.replace("Resolved", "Raw"),
        TREES.replace("B_b1", "A_a2"),
        TREES.replace("B_b1", "X"),
        TREES.replace("B_b1,", "").replace("(A_a1)90:1", "A_a1:1"),
        TREES.replace("OG1", "OG2"),
        "method\tOG\tnewick",
        "ID\tOG\ttree\nA\tOG1\t" + A,
        A + A,
        A.replace("99:1", "99:-1"),
        A.replace("aa,bb", "aa,A_aa"),
    ],
)
def test_bad_copy_tree_inputs_rejected(bad):
    with pytest.raises(ValueError):
        project(bad)


def test_mixed_og_missing_member_table_and_size_limit():
    with pytest.raises(ValueError, match="Mixed"):
        project(A, matrix=HEADER + FAMILY + SIBLING.replace("OG1", "OG2"))
    with pytest.raises(ValueError, match="N0.tsv"):
        project(A, matrix="Orthogroup\tA\tB\tO\tP\tTotal\nOG1\t2\t2\t1\t1\t6\n")
    with pytest.raises(ValueError):
        CopyNewick(("(" + ",".join("x" + str(i) for i in range(129)) + ");").encode(), allow_unrooted=True)


def test_profile_ranges_include_hidden_taxa_and_replay_order(tmp_path):
    d = project()
    q = {"limits": {"P": (None, 1), "A": (2, None), "O": (1, 1)}}
    s = d.analyse(View(chart="copies", copies=q, ingroup_only=True, outgroups=["O", "P"]))
    info = s.copies.info()
    assert info["taxa"] == ["A", "B"] and info["all_taxa"] == ["A", "B", "O", "P"]
    assert info["ids"] == ["N0.HOG01"] and info["all_counts"] == [2, 2, 1, 1]
    assert info["profile_size"] == 1 and info["stats"]["all"] == 2
    assert "Copy filter" in draw(s).svg()
    z = report.save(s, tmp_path, "zip")
    s2 = report.restore(z.read_bytes())
    assert s.summary() == s2.summary() and s.copies.criteria == s2.copies.criteria
    with ZipFile(z) as ar:
        assert b"P\t1\t\t1" in ar.read("results/copy_limits.tsv")
        assert "Taxon-specific inclusive" in ar.read("results/review.html").decode()
    q["limits"] = {"P": (0, 0)}
    t = d.analyse(View(chart="copies", copies=q))
    assert t.copies.info()["ids"] == ["N0.HOG02"]
    q["subset"] = "shared"
    assert not d.analyse(View(chart="copies", copies=q)).copies.info()["ids"]
    for limits in ({"P": (-1, 1)}, {"P": (2, 1)}, {"P": (None, None)}, {"Y": (1, 1)}, {"P": (1.2, 1)}):
        with pytest.raises(ValueError):
            d.analyse(View(chart="copies", copies={"limits": limits}))


def test_collect_real_format_kit_with_sibling_and_resume(tmp_path):
    import subprocess
    import sys
    from phytoflow.evolution import copy_plan

    s = scene(project(), dict(subset="tested"))
    panel = copy_plan.panel(s, True)
    assert len(panel["groups"]["OG1"]["members"]) == 8
    assert panel["groups"]["OG1"]["focal"] == ["N0.HOG01"]
    assert panel["outgroups"] == ["O", "P"]
    assert len(copy_plan.panel(scene(project()), True)["groups"]["OG1"]["focal"]) == 2
    path = report.save(s, tmp_path, "tree-one")
    work = tmp_path / "space 物种"
    work.mkdir()
    with ZipFile(path) as z:
        assert set(z.namelist()) == {"panel.json", "copy_runner.py", "LICENSE", "README.txt"}
        assert json.loads(z.read("panel.json")) == panel
        z.extractall(work)
    for folder, raw in (("Gene_Trees", A), ("Resolved_Gene_Trees", B)):
        (work / folder).mkdir()
        (work / folder / "OG1_tree.txt").write_text(raw, encoding="utf8")
    command = [sys.executable, "-I", "copy_runner.py", "."]
    first = subprocess.run(command, cwd=work, check=True, capture_output=True)
    assert b"2 trees" in first.stdout
    out = work / "copy-output"
    raw = (out / "copy_trees.tsv").read_bytes()
    assert scene(project(raw.decode())).copytree.row["shared"] == 2
    assert sha256(raw).hexdigest() == json.loads((out / "receipt.json").read_bytes())["trees_sha256"]
    assert b"checked" in subprocess.run(command, cwd=work, check=True, capture_output=True).stdout
    (work / "Gene_Trees" / "OG1_tree.txt").write_text(A + "\n", encoding="utf8")
    assert subprocess.run(command, cwd=work, capture_output=True).returncode != 0
    assert (out / "copy_trees.tsv").read_bytes() == raw
    v = View(chart="copies", outgroups=["O", "P"], copies={"limits": {"A": (2, 2)}})
    assert copy_plan.panel(project().analyse(v), True) == panel


def test_collect_checks_og_paths_sequence_ids_and_input_set(tmp_path):
    from phytoflow.evolution import copy_plan, copy_runner

    d = project(trees="((a1,b1),a2,b2);", matrix=HEADER + FAMILY.replace("OG1", "../OG1"))
    with pytest.raises(ValueError, match="OG"):
        copy_plan.panel(scene(d), True)
    m = [["N0.HOG1", "A", "a|b"], ["N0.HOG1", "C", "r's"]]
    seqs, labels = copy_runner.prepare(b">A_a|b\nQLX*\n>r's\nFWK\n", m)
    assert seqs == {"PF0001": "QLX", "PF0002": "FWK"}
    assert copy_runner.translate("(PF0001:0.1,PF0002:0.2);", labels) == "('A|a|b':0.1,'C|r''s':0.2);"
    for bad in [b">a|b\nMP", b">a|b\nMP\n>a|b\nAG", b">a|b\nAG\n>r's\nA*KL", b">a|b\nM\n>q\nW"]:
        with pytest.raises(ValueError):
            copy_runner.prepare(bad, m)
    with pytest.raises(ValueError):
        copy_runner.translate("(PF0001,PF0001);", labels)
    with pytest.raises(ValueError):
        copy_runner.validate({"schema": copy_runner.SCHEMA, "groups": {"../x": {}}})
    with pytest.raises(ValueError):
        report.save(project().analyse(View(chart="copies", copies={"query": "none"})), tmp_path, "tree-list")


def test_intersect_with_copy_profile_and_exhaustive_self_sets(tmp_path):
    from phytoflow.evolution.models import Event

    d = project()
    p = d.project.model_copy(deep=True)
    source = dict(d.sources)
    for k, a in (("A", "a"), ("B", "b")):
        source[k] = Source(
            k, (f"# Alignment 1: score=8 pvalue=.05 N=2 x&y plus\n{a}1 1 {a}2 2 1\nother 2 new 3 1\n").encode()
        )
        source[k + "ks"] = Source(k + "ks", (f"id1\tid2\tks_NG86\n{a}1\t{a}2\t0.3\nother\tnew\t.6\n").encode())
        p.pairs.append(Pair(name=k + k, left=k, right=k, blocks=k, ks=k + "ks"))
    # Same coordinates for a gene across self and cross comparisons.
    source["ab"] = Source("ab", AB.replace("a&b", "x&x").replace("\na2 2 b2 2 1", "\nc2 2 c3 2 1").encode())
    st = Study(p, source)
    args = dict(
        copies={"limits": {"A": [2, 2], "O": [1, 1]}},
        events=[Event(name="H1", branch="A|B", source="AA", interval=(0.2, 0.4))],
    )
    qry = dict(branch="A|B", self_ks="complete", minimum=1, use_copies=True)
    s = scene(st, qry, **args)
    assert s.copytree.cohort.sizes == {"all": 1, "every": 1, "complete": 1}
    assert s.copytree.cohort.filtered["anchored"] == 1
    assert s.copytree.cohort.cells["N0.HOG01"]["possible"] == 2
    assert len(s.copytree.matches) == 1
    assert len(list(s.copytree.cohort_table())) == 3
    assert s.copytree.q.self_ks == "complete"
    assert s.copytree.row["anchored"] == 1
    assert scene(st, {**qry, "minimum": 2, "subset": "anchored"}, **args).copytree.matches == []
    assert scene(st, {**qry, "minimum": 2, "subset": "shared"}, **args).copytree.matches == ["N0.HOG01"]
    assert scene(st, {**qry, "branch": "A|B|O"}, **args).copytree.q.self_ks == "all"
    q = scene(st, qry, **args, max_p=0.02)
    assert q.copytree.matches == []
    assert q.copytree.cohort.sizes["all"] == 1
    with ZipFile(report.save(s, tmp_path, "zip")) as z:
        assert len(z.read("results/copy_tree_cohort.tsv").splitlines()) == 3
        assert "Cohort" in z.read("results/review.html").decode()


def test_removing_profile_keeps_the_selected_family_on_its_real_page():
    from phytoflow.evolution.demo import simulated

    study = simulated().study
    family = "N0.HOG0000041"
    one = study.analyse(View(chart="copies", copies={"limits": {"Bra": (7, 7)}, "family": family}))
    assert one.view.copies.family == family and one.view.copies.page == 1
    all_families = study.analyse(View(chart="copies", copies={"family": family}))
    assert all_families.view.copies.family == family and all_families.view.copies.page == 4
    first = study.analyse(View(chart="copies", copies={"page": 1}))
    assert first.view.copies.family == "N0.HOG0000001"


SCORED = TREES.replace("90:1", "80/95:1").replace("73:1", "94.1/100:1")


def test_support_is_opt_in_bound_to_method_and_replayable(tmp_path):
    a = scene(project(SCORED))
    assert a.copytree.support.options == ["Resolved"]
    assert not a.copytree.support.families
    assert not any(n == "copy_tree_support.tsv" for n, _ in report.results(a))
    for invert in [False, True]:
        header, *lines = SCORED.splitlines()
        st = project("\n".join([header, *(lines[::-1] if invert else lines)]))
        s = scene(st, {"support_method": "Resolved", "subset": "joint"})
        x = s.copytree.info()
        assert x["support"]["counts"] == {"pass": 1, "below": 0, "unknown": 0, "ineligible": 1}
        assert x["support"]["selected"]["passing"] == 2
        assert x["groups"][0]["support"] == dict(
            eligible=True, side="a" if invert else "b", values=(80.0, 95.0), status="pass"
        )
        assert x["groups"][1]["support"]["values"] == (94.1, 100.0)
        assert x["sizes"] == a.copytree.info()["sizes"]
        assert "SH-aLRT" in draw(s).svg()
        assert "94.1/100" in draw(s).svg()
        dst = report.save(s, tmp_path, "zip")
        with ZipFile(dst) as z:
            assert "分支支持度敏感性检查" in z.read("results/review.html").decode()
            assert len(z.read("results/copy_tree_support.tsv").splitlines()) == 3
            cohort = z.read("results/copy_tree_cohort.tsv").decode().splitlines()
            assert len(cohort) == 3 and cohort[-1].endswith("ineligible")
            assert "runtime/phytoflow/evolution/copy_support.py" in z.namelist()
        assert report.restore(dst.read_bytes()).summary() == s.summary()
        negative = scene(st, {"support_method": "Resolved", "subset": "joint", "alrt": 80.1})
        assert not negative.copytree.matches
        assert negative.copytree.support.counts["below"] == 1
        assert draw(negative).svg()


@pytest.mark.parametrize(
    "mark,state",
    [
        ("0/100", "below"),
        ("85/94.999", "below"),
        ("101/99", "unknown"),
        ("", "unknown"),
        ("0", "unknown"),
        ("x/9", "unknown"),
        ("80/95/0", "unknown"),
    ],
)
def test_support_missing_and_failing_do_not_collapse(mark, state):
    st = project(SCORED.replace("80/95:", mark + ":"))
    q = {"support_method": "Resolved"}
    a = scene(st, q).copytree
    assert a.support.counts[state] == 1 and a.support.counts["ineligible"] == 1
    assert a.info()["groups"][0]["support"]["status"] == state
    b = scene(st, dict(q, alrt=0, ufboot=0)).copytree
    assert b.support.counts["unknown" if state == "unknown" else "pass"] == 1
    c = scene(st, dict(q, minimum=1)).copytree
    assert c.support.counts["pass"] == 1
    assert a.result.scores == c.result.scores


def test_ambiguous_root_support_and_unlinked_groups():
    tree = "((a1,b1)88/96:1,((a2,b2)85/100:1,o1,p1,(aa,bb))88/96:1);"
    st = project(tree)
    with pytest.raises(ValueError, match="method"):
        scene(st, {"support_method": "Other"})
    with pytest.raises(ValueError, match="SH-aLRT"):
        scene(st, {"subset": "joint"})
    a = scene(st, {"support_method": "Input"}).copytree
    assert a.support.counts["unknown"] == 1
    b = scene(project(tree, blocks=None), {"support_method": "Input"}).copytree
    assert b.support.counts["ineligible"] == 2
    assert not b.info()["groups"][1]["support"]["eligible"]


def test_ml_log_qc_uses_the_last_value_and_keeps_missing_fields_blank():
    from phytoflow.evolution.copy_runner import log_metrics, qc_table

    line = b"NOTE: Bootstrap correlation coefficient of split occurrence frequencies: "
    raw = (
        b"****  TOTAL     8.19%  1 sequences failed composition chi2 test (p-value<5%; df=19)\n"
        b"WARNING: one issue\n" + line + b"0.973\n" + line + b"0.995\n"
    )
    description = b"WARNING: 22 near-zero internal branches (<0.0024) should be treated with caution\n"
    data = log_metrics(raw, description)
    assert data["report_warning_lines"] == 1 and data["report_sha256"] == sha256(description).hexdigest()
    assert data["near_zero_reported"] == 22 and data["near_zero_threshold"] == "0.0024"
    single = description.replace(b"22", b"1").replace(b"branches", b"branch")
    assert log_metrics(raw, single)["near_zero_reported"] == 1
    assert data["ufboot_last_printed"] == 0.995 and data["ufboot_checks"] == 2
    assert data["composition_failed"] == data["iqtree_warning_lines"] == 1
    assert data["log_sha256"] == sha256(raw).hexdigest()
    for val in (b"nan", b"1.002", b"-0.5"):
        assert log_metrics(raw + line + val, description)["ufboot_last_printed"] is None
    unknown = log_metrics(b"other version\n", b"other version\n")
    assert unknown["near_zero_reported"] is None and unknown["report_warning_lines"] == 0
    assert unknown["composition_failed"] is None
    info = dict(og="OG12", tips=9, aligned_columns=173, identical_copies=0, **unknown)
    row = qc_table({"OG12": info}).decode().splitlines()[1].split("\t")
    assert row[4:8] == ["", "0", "0", ""]
