"""Scientific invariants and real-format edge cases, with no external tools or private data."""

from __future__ import annotations

import json
from xml.etree import ElementTree as ET

import numpy as np
import pytest

from phytoflow.evolution import report
from phytoflow.evolution.demo import simulated
from phytoflow.evolution.density import density
from phytoflow.evolution.depth import sweep
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import Event, Pair, Project, Track, View
from phytoflow.evolution.study import Source, Study
from phytoflow.evolution.tree import Tree, read_cafe
from phytoflow.evolution.wgdi import gene_ranks, pair_values

TREE = b"((((A:1,B:1):1,C:2):1,O1:3):1,O2:4);"
IDS = b"# IDs of nodes: (O2<5>,(O1<4>,(C<3>,(B<2>,A<1>)<9>)<8>)<7>)<6>"
COUNTS = b"Taxon_ID\tIncrease\tDecrease\n<9>\t10\t5\nA<1>\t0\t6\n<7>\t32\t8\n"
HEADER = "id,chr1,chr2,start1,end1,start2,end2,pvalue,length,ks_median,block1,block2,ks\n"
BLOCK = "b1,a,b,1,5,5,2,0.04,3,0.2,1_3_5,5_4_2,0.1_-1_0.3\n"
MIRROR = "b2,b,a,2,5,5,1,0.04,3,0.2,2_4_5,5_3_1,0.3_-1_0.1\n"
ROWS = "# Alignment 1: score=22 pvalue=0.04 N=2 a&b minus\nA1 1 B3 3 1\nA2 2 B2 2 1\n"
KS = "id1\tid2\tks_NG86\tks_YN00\nB3\tA1\t0.1\t0.15\nA2\tB2\t0.3\t0.6\n"


def source(files):
    return {k: Source(k, v.encode() if isinstance(v, str) else v) for k, v in files.items()}


def sample(files=None, spec=None, **view):
    files = files or {"blocks": HEADER + BLOCK + MIRROR}
    p = Pair(left="A", right="A", name="AA", **(spec or {k: k for k in files}))
    return Study(Project(pairs=[p]), source(files)).analyse(View(**view))


@pytest.fixture(scope="module")
def demo():
    return simulated()


def test_successive_outgroups_do_not_merge_counts():
    study = Study(
        Project(tree="tree", cafe="counts", report="ids"), source(dict(tree=TREE, counts=COUNTS, ids=IDS))
    )
    params = dict(outgroups=["O1", "O2"], events=[Event(name="x", branch="A|B|C", evidence="w")])
    full = study.analyse(View(**params))
    ingroup = study.analyse(View(**params, ingroup_only=True))
    assert full.root.key == "A|B|C|O1|O2"
    assert ingroup.root.key == "A|B|C"
    assert ingroup.visible == {"A", "B", "C", "A|B"}
    assert ingroup.study.cafe == {"A|B": (10, 5), "A": (0, 6), "A|B|C|O1": (32, 8)}
    assert not ingroup.events[0]["visible"] and full.events[0]["visible"]
    assert "hidden_events" in ingroup.warnings
    assert "cafe_unchecked" in ingroup.warnings
    for n in ingroup.branches:
        if n["key"] in ("B", "C"):
            assert n["counts"] is None
    assert len(list(report.branches(ingroup))) == 10
    with pytest.raises(ValueError, match="monophyletic"):
        study.analyse(View(outgroups=["A"]))
    for invalid in [["MISSING"], ["O1", "O1"], ["A", "B", "C", "O1"]]:
        with pytest.raises(ValueError):
            study.analyse(View(outgroups=invalid))


def test_cafe_identifiers_topology_and_time():
    t = Tree(TREE, 100)
    notes = []
    rows = read_cafe(t, COUNTS, b"Tree:((((A:1,B:1):1,C:2):1,O1:3):1,O2:4):0\n" + IDS, notes)
    assert rows["A|B"] == (10, 5) and rows["A"] == (0, 6)
    assert notes == ["cafe_rescaled"]
    with pytest.raises(ValueError, match="relative branch lengths"):
        read_cafe(t, COUNTS, b"Tree:((((A:0.8,B:0.8):1.2,C:2):1,O1:3):1,O2:4):0\n" + IDS)
    with pytest.raises(ValueError, match="topology"):
        read_cafe(t, COUNTS, IDS.replace(b"A<1>", b"X<1>"))
    for invalid in [
        COUNTS + b"<6>\t1\t0\n",
        COUNTS + b"<9>\t0\t0\n",
        COUNTS.replace(b"10\t5", b"-1\t2"),
        COUNTS.replace(b"<9>", b"<99>"),
        COUNTS.replace(b"10\t5", b"1.72\t2"),
    ]:
        with pytest.raises(ValueError):
            read_cafe(t, invalid, IDS)
    # A CAFE analysis done on an intact subtree has no estimate for its stem.
    clade = b"Taxon_ID\tIncrease\tDecrease\n<8>\t0\t0\n<9>\t6\t8\n"
    assert read_cafe(t, clade, b"(C<3>,(B<2>,A<1>)<9>)<8>") == {"A|B": (6, 8)}
    with pytest.raises(ValueError, match="topology"):
        read_cafe(t, clade, b"(O2<3>,(B<2>,A<1>)<9>)<8>")
    assert read_cafe(t, b"clade\tincrease\tdecrease\nB|A\t1\t4\n") == {"A|B": (1, 4)}


def test_figtree_bounds_scale_and_topology():
    raw = b"#NEXUS\nBEGIN TREES;\n UTREE 1 = ((A:0.1,B:0.1)[&95%HPD={.08, .13}]:.2,C:0.3)[&95%HPD={.28,.37}];\nEND;"
    t = Tree(raw, 100)
    assert t.bykey["A|B"].bounds == pytest.approx((8, 13))
    assert t.bykey["A|B"].age == pytest.approx(10)
    assert t.root.age == pytest.approx(30)
    assert t.unit == "Ma" and t.root.interval == "HPD"
    assert "unscaled" in Tree(raw, None).warnings
    assert "rounded_tree" in Tree(b"(A:1,B:1.00001);").warnings
    assert Tree(b"(A,B,C);").unit == "topology"
    t = Tree(b"((A:1,B:1)[&95%CI={0.5,0.9}]:1,C:2);")
    assert t.bykey["A|B"].interval == "CI" and "age_outside_interval" in t.warnings


@pytest.mark.parametrize(
    "bad",
    [
        b"(A,A);",
        b"(A:1,B);",
        b"(A:1,B:2);",
        b"(A:1,B:1):0.2;",
        b"(A:-1,B:-1);",
        b"(A:NaN,B:1);",
        b"(A:0,B:0);",
        b"[&U](A,B);",
        b"(A,B);(D,C);",
        b"(A|C,B);",
        b"(A);",
        b"((A,B):1,C:1);",
        b"(A:1,B:1)[&95%HPD={2,1}];",
        b"#NEXUS\nbegin trees;translate 1 A, 2 B;tree x=(1,2);end;",
    ],
)
def test_reject_ambiguous_time_trees(bad):
    with pytest.raises(ValueError):
        Tree(bad)


def test_event_semantics(demo):
    s = demo.study
    branch = "Bni|Bol|Bra|Rsa"
    ev = Event(name="H", branch=branch, kind="WGT", interval=(0.24, 0.44), source="Bra × Bra")
    result = s.analyse(View(events=[ev]))
    assert result.events[0]["age"] is None
    assert result.events[0]["evidence_stats"]["hits"] == 91
    for patch in [
        dict(source="Bra × Cle"),
        dict(source="Ath × Ath"),
        dict(age=55, evidence="Independent estimate"),
        dict(branch=s.tree.root.key),
    ]:
        with pytest.raises(ValueError):
            s.analyse(View(events=[Event(**{**ev.model_dump(), **patch})]))
    with pytest.raises(ValueError):
        Event(name="X", branch=branch, status="supported", source=ev.source, interval=ev.interval)
    with pytest.raises(ValueError):
        Event(name="X", branch=branch, age=15, source=ev.source, interval=ev.interval)
    with pytest.raises(ValueError):
        s.analyse(View(events=[ev, ev]))
    good = Event(name="H", branch=branch, kind="WGT", age=20, evidence="Independent time", status="supported")
    assert s.analyse(View(events=[good])).events[0]["age"] == 20
    raw = Study(Project(tree="t"), source({"t": TREE}))
    with pytest.raises(ValueError):
        raw.analyse(View(events=[Event(name="X", branch="A", age=0.25, evidence="age")]))


def test_reference_contrast(demo):
    assert demo.depth.reference == "Cle" and demo.depth.total == 12922
    info = demo.contrast.info()
    assert (info["inside"], info["measured"], info["controls"]) == (4, 3, 1)
    rows = {r["taxon"]: r for r in info["rows"]}
    assert rows["Rsa"]["n"] is None and rows["Rsa"]["hits"] is None
    assert rows["Ath"]["role"] == "sister" and rows["Ath"]["hits"] == 2
    assert rows["Cle"]["role"] == "outgroup"
    assert rows["Bra"]["hits"] == 91
    assert rows["Bol"]["comparison"] == "Cle × Bol"
    assert rows["Bra"]["comparison"] == "Bra × Cle"
    assert len(next(iter(demo.contrast.records()))) == 20
    h2 = demo.study.analyse(demo.view.model_copy(update={"hypothesis": "H2", "chart": "contrast"}))
    assert h2.contrast.info()["inside"] == 6
    assert h2.contrast.info()["controls"] == 0
    assert h2.view.hypothesis == "H2"
    assert "contrast" not in demo.study.analyse(View()).available


def test_depth_sweep_exact_inclusive_distinct_partners():
    spans = [(2, 4, "Y"), (3, 6, "Y"), (8, 3, "Z"), (4, 4, "W")]
    runs = list(sweep(10, spans))
    assert [n for a, b, n in runs for i in range(a, b + 1)] == [0, 1, 2, 3, 2, 2, 1, 1, 0, 0]
    for pos in range(1, 11):
        expected = len({k for a, b, k in spans if min(a, b) <= pos <= max(a, b)})
        assert [n for a, b, n in runs if a <= pos <= b] == [expected]
    with pytest.raises(ValueError):
        list(sweep(9, [(1, 10, "Z")]))


def test_directional_reference_lookup():
    f = source({"xy": ROWS, "yx": ROWS.replace("a&b", "b&a"), "lens": "a\t500\t9\n", "bad": "a\t500\t10\n"})
    pairs = [
        Pair(name="xy", left="X", right="Y", blocks="xy", lens1="lens"),
        Pair(name="yx", left="Y", right="X", blocks="yx", lens2="lens"),
    ]
    s = Study(Project(pairs=pairs), f).analyse(View(chart="depth", reference="X"))
    assert s.depth.total == 9 and not s.depth.estimated
    assert [r["covered"] for r in s.depth.rows] == [2, 2]
    assert s.depth.rows[1]["intervals"][1] == ("a", 2, 3, 1)
    pairs[1].lens2 = "bad"
    with pytest.raises(ValueError, match="Inconsistent"):
        Study(Project(pairs=pairs), f).analyse(View(chart="depth", reference="X"))


def test_pair_status_reciprocal_duplicates_and_windows():
    smp = sample(window=(0.15, 0.25))
    assert len(smp.current.blocks) == 1
    assert smp.current.pair.duplicates == 1
    assert smp.current.blocks["b1"].reverse
    assert smp.current.values.tolist() == [0.2]
    assert smp.current.hit == {"b1"}
    assert smp.current.pair.method == "blockinfo"
    assert smp.view.chart == "ks"
    by_anchor = sample(mode="anchors", window=(0.15, 0.25))
    assert by_anchor.current.values.tolist() == [0.1, 0.3]
    assert by_anchor.current.missing == 1 and not by_anchor.current.hit
    assert sample(mode="anchors", window=(0.1, 0.3)).current.hit == {"b1"}
    assert not sample(max_p=0.001).current.blocks
    assert not sample(min_length=5).current.blocks
    sparse = sample({"blocks": HEADER + BLOCK.replace(",0.04,", ",,")}, max_p=0.2)
    assert sparse.current.omitted_p == 1 and "unreported_p" in sparse.warnings
    assert sample({"blocks": HEADER + BLOCK.replace(",0.04,", ",,")}, max_p=1).current.blocks


@pytest.mark.parametrize(
    "bad",
    [
        BLOCK.replace("0.1_-1_0.3", "0.1_-1"),
        BLOCK.replace("0.2,1_3", "0.9,1_3"),
        BLOCK.replace("1_3_5", "1_3_8"),
        BLOCK.replace("0.04", "1.1"),
        BLOCK + BLOCK,
        BLOCK + MIRROR.replace("0.2,2_4", "0.8,2_4"),
        BLOCK.replace(",1,5,", ",0,5,"),
    ],
)
def test_blockinfo_diagnostics(bad):
    with pytest.raises(ValueError):
        sample({"blocks": HEADER + bad})


def test_ks_missing_sentinel_and_density():
    raw = b"id1\tid2\tks\nx\ty\t-1\ny\tx\t-1\nz\ta\tNaN\nx\ta\t0\ny\ty\t1\n"
    data, duplicates = pair_values(raw, "ks", True)
    assert list(data.values()) == [None, None, 0] and duplicates == 2
    with pytest.raises(ValueError, match="Conflicting"):
        pair_values(raw + b"a\tx\t1\n", "ks", True)
    for values in [[], [0] * 100, [0.1, 0.3, 0.4, 0.4, 0.3, 0.8, 0.1]]:
        assert not density(values, 2.5, 0.04)["peaks"]
    values = np.r_[np.linspace(0.31, 0.37, 80), np.linspace(0.85, 0.94, 50), [5.0, 6.0, 7.0]]
    d = density(values, 1.5, 0.04)
    assert d["n"] == 133 and d["over"] == 3 and sum(d["hist"]) == 130
    assert len(d["peaks"]) == 2 and all(p["persistent"] for p in d["peaks"])
    for p in d["peaks"]:
        lo, hi = p["interval"]
        assert p["count"] == sum(lo <= v <= hi for v in values)
    assert d["median"] == pytest.approx(np.median(values))
    curve = np.array(d["curve"])
    assert (curve[1, 0] - curve[0, 0]) * curve[:, 1].sum() == pytest.approx(130 / 133, abs=0.002)


def test_wgdi_collinearity_and_ks():
    aa = sample({"blocks": ROWS, "ks": KS}, mode="anchors", block="1")
    assert aa.current.values.tolist() == [0.1, 0.3]
    assert aa.selection()["points"][0] == (1, 3, 0.1, "A1", "B3")
    assert aa.block_rows("b3")["total"] == 1
    assert aa.block_rows("NOSUCH")["total"] == 0
    assert aa.block_rows(page=3200)["page"] == 1
    with pytest.raises(ValueError, match="Anchor count"):
        sample({"blocks": ROWS.replace("N=2", "N=3")})
    with pytest.raises(ValueError, match="No Ks pairs matched"):
        sample({"blocks": ROWS, "ks": KS.replace("A1", "x").replace("A2", "y")})
    with pytest.raises(ValueError, match="lens"):
        sample({"blocks": ROWS, "lens1": "a\t100\t1\nb\t200\t4\n"})


def test_mcscanx_lookup_and_rank():
    raw = "## Alignment 0: score=60 e_value=1e-8 N=2 x&y plus\n 0- 0:\tA1\tB1\t0\n0- 1:\tA2\tB2\t0\n"
    coords = "x\tA2\t20\t29\nx\tA1\t11\t19\ny\tB1\t1\t5\ny\tB2\t8\t20\n"
    s = sample({"blocks": raw, "gff1": coords}, block="0")
    assert s.current.pair.source == "MCScanX"
    assert s.current.blocks["0"].p is None  # E value must not be reinterpreted as a P value.
    assert s.selection()["points"] == [(1, 1, None, "A1", "B1"), (2, 2, None, "A2", "B2")]
    with pytest.raises(ValueError, match="Chromosome mismatch"):
        sample({"blocks": raw.replace("x&y", "y&x"), "gff1": coords})
    with pytest.raises(ValueError):
        sample({"blocks": raw})


def test_track_optional_annotations_and_conflicts():
    study = Study(
        Project(tracks=[Track(species="A", file="t")]),
        source({"t": "c1\t1\t7\tred\t1\t3\nc1\t8\t10\t#00aacc\t2\t1\n"}),
    )
    s = study.analyse()
    assert s.view.chart == "chromosomes"
    assert list(report.tracks(s))[1][-2:] == [1, 3]
    assert "red" in s.study.groups
    with pytest.raises(ValueError, match="Overlapping"):
        Study(study.project, source({"t": "c\t1\t5\tred\nc\t5\t12\tblue\n"}))
    with pytest.raises(ValueError, match="Mixed"):
        Study(
            Project(tracks=[Track(species="A", file="t"), Track(species="A", file="u", unit="bp")]),
            source({"t": "c\t1\t5\tred", "u": "c\t10\t30\tgreen"}),
        )


def test_projection_conserves_target_ranks_and_traces_source_blocks(demo):
    from phytoflow.evolution.projection import segments

    assert list(segments(8, [(1, 3, "X"), (6, 2, "X"), (3, 5, "Z")])) == [
        (1, 2, ("X",)),
        (3, 5, ("X", "Z")),
        (6, 6, ("X",)),
        (7, 8, ()),
    ]
    s = demo.study.analyse(demo.view.model_copy(update={"chart": "projection"}))
    p = s.projection
    assert p.ref == "Cle" and len(p.rows) == 3
    for row in p.rows:
        assert row["single"] + row["ambiguous"] + row["uncovered"] == row["total"]
        assert sum(b - a + 1 for runs in row["bands"].values() for a, b, names in runs) == row["total"]
        c, a, b, refs = next((c, a, b, r) for c, runs in row["bands"].items() for a, b, r in runs if len(r) > 1)
        detail = p.supporting(s, row["name"], c, a, b)
        assert tuple(detail["refs"]) == refs
        assert all(x["overlap"] > 0 and x["id"] in s.samples[row["name"]].blocks for x in detail["rows"])
    with pytest.raises(ValueError, match="painted"):
        p.supporting(s, p.rows[0]["name"], "missing", 1, 2)
    new = demo.study.analyse(demo.view.model_copy(update={"window": (9, 10), "paint_chr": next(iter(p.lens))}))
    assert list(p.records()) == list(new.projection.records())
    assert any(row["highlight"] for row in new.projection.rows)


def test_all_layers_svg_integrity_and_zero_estimates(demo):
    assert len(demo.available) == 19
    for name in demo.available:
        fig = draw(demo, name)
        tree = ET.fromstring(fig.svg(True))
        assert tree.tag.endswith("svg")
        assert len(tree.findall(".//*[@data-target]")) >= 1
        assert all(
            int(node.attrib["data-target"]) < len(fig.targets) for node in tree.findall(".//*[@data-target]")
        )
        assert "data-target" not in fig.svg()
        assert "SIMULATION" in fig.svg()
    for k in ("atlas", "families", "karyotype"):
        assert draw(demo, k).svg()
    assert "Karyotype" not in draw(demo, "families").svg()
    assert "FAMILIES" not in draw(demo, "karyotype").svg()
    assert "age" in next(report.branches(demo))


def test_user_text_is_data_only():
    s = Study(
        Project(tree="t", species="mapping", name="=SUM(4,7)"),
        source({"t": "(A,B);", "mapping": "id\tlabel\nA\t<script>x</script>\n"}),
    ).analyse()
    svg = draw(s).svg(True)
    assert "<script>" not in svg and "&lt;script&gt;" in svg
    assert report.cell("=1+1") == "'=1+1"
    assert report.cell(" @x") == "' @x"
    assert report.cell(-2) == -2
    with pytest.raises(ValueError):
        Study(Project(tree="t", species="mapping"), source({"t": "(A,B);", "mapping": "X\tunknown"}))


def test_cafe_changes_verify_missing_zero_branches_and_copy_trajectory():
    files = source(
        dict(
            tree=b"((A:1,B:1):1,C:2);",
            cafe="#Taxon_ID\tIncrease\tDecrease\nA<1>\t1\t1\n<5>\t1\t0\n",
            ids="Tree:((A:1,B:1):1,C:2):0\n# IDs of nodes: ((A<1>,B<2>)<5>,C<3>)<4>",
            changes="FamilyID\tA<1>\tB<2>\tC<3>\t<4>\t<5>\n001\t2\t0\t0\t0\t5\nF02\t-1\t0\t0\t0\t0\n",
        )
    )
    p = Project(tree="tree", scale=1, cafe="cafe", report="ids", changes="changes")
    study = Study(p, files)
    assert study.matrix.zeroes == ["B", "C"]
    assert study.cafe["B"] == (0, 0)
    assert len(study.cafe) == 4 and len(study.matrix.ids) == 2
    assert study.matrix.page("A", sign="gain")["rows"] == [{"family": "001", "change": 2}]
    assert study.matrix.page("A", query="F02", sign="loss")["total"] == 1
    assert study.matrix.page("A", query="f02", sign="all")["rows"][0]["change"] == -1
    s = study.analyse(View(chart="families", family="001"))
    assert s.trajectory == {"A": 2, "A|B": 5, "B": 0, "C": 0}
    assert "Δ COPIES" in draw(s).svg()
    assert "cafe_zeroes" in s.warnings and "partial_counts" not in s.warnings
    assert "001" in report.tsv(report.branches(s)).decode()
    # Without a change matrix, never silently substitute zero.
    partial = Study(p.model_copy(update={"changes": ""}), files)
    assert "B" not in partial.cafe and "partial_counts" in partial.analyse().warnings
    with pytest.raises(ValueError, match="not found"):
        study.analyse(View(family="1"))
    for bad in (b"001\t-1", b"F02\t2", b"F02\tx", b"F02\t-1\t1"):
        changes = files["changes"].data.replace(b"F02\t-1", bad)
        if bad == b"F02\t-1\t1":
            changes = files["changes"].data.replace(b"F02\t-1\t0", bad)
        with pytest.raises(ValueError):
            Study(p, {**files, "changes": Source("bad", changes)})


def test_selection_does_not_leak_between_units():
    s = Study(
        Project(
            pairs=[
                Pair(name="raw", left="A", right="A", blocks="b"),
                Pair(name="pairs", left="A", right="A", ks="k"),
            ]
        ),
        source({"b": ROWS, "k": KS}),
    )
    a = s.analyse(View(chart="ks", comparison="raw", block="1"))
    assert a.view.comparison == "pairs" and not a.view.block
    assert s.analyse(View(chart="circle", comparison="pairs")).view.comparison == "raw"
    with pytest.raises(ValueError):
        s.analyse(View(comparison="missing"))


def test_reproducible_meta_roundtrip_and_bad_hashes(demo):
    data, keys = report.make_manifest(demo)
    inputs = {a: demo.study.sources[k].data for k, a in keys.items()}
    restored = report.load_manifest(json.loads(report.encode(data)), lambda n: inputs[n])
    assert demo.summary() == restored.summary()
    assert dict(report.results(demo)) == dict(report.results(restored))
    with pytest.raises(ValueError, match="SHA-256"):
        report.load_manifest(data, lambda n: inputs[n] + b"x")
    data["checks"]["counts"] = 0
    with pytest.raises(ValueError, match="checks differ"):
        report.load_manifest(data, inputs.get)


def test_coordinates_and_reciprocal_conflicts():
    assert gene_ranks(b"track name=xyz\nx\t9\t12\tg2\nx\t0\t7\tg1\n") == {"g1": ("x", 1), "g2": ("x", 2)}
    assert gene_ranks(b"x\t0\t10\t123\t0\t+\n") == {"123": ("x", 1)}
    for data in (
        b"x\t0\t10\t123\n",
        b"x\t4\t4\tg1\n",
        b"x\tg1\t21\t18\n",
        b"x\tg1\t1\t3\t+\t1\nx\tg2\t4\t5\t-\t1\n",
    ):
        with pytest.raises(ValueError):
            gene_ranks(data)
    with pytest.raises(ValueError, match="Conflicting reciprocal"):
        sample({"blocks": HEADER + BLOCK + MIRROR.replace("0.3_-1_0.1", "0.1_-1_0.3")})


def test_comparisons_keep_identifiers_at_publication_scale():
    from phytoflow.evolution.synteny import axis_labels

    assert axis_labels(["Bra_A01", "Bra_A02"], "Bra") == {"Bra_A01": "A01", "Bra_A02": "A02"}
    assert axis_labels(["a", "a-1"], "a") == {"a": "a", "a-1": "a-1"}
    assert axis_labels(["B01", "B02"], "B")["B01"] == "B01"


def test_topology_only_explicit_root_preserves_original_and_successive_controls(tmp_path):
    raw = b"#NEXUS\nbegin trees; utree ml = [&U] (A:0.1,B:0.23,(C:0.34,(O1:0.16,O2:0.72)85:0.41)91:0.12); end;"
    p = Project(tree="t", root_on=["O2"])
    st = Study(p, source({"t": raw}))
    some = st.analyse(View(outgroups=["O1", "O2"], ingroup_only=True))
    assert "rooted_topology" in some.warnings
    assert some.ingroup.key == "A|B|C" and some.tree.unit == "topology"
    assert not any(n.length or (n.children and n.name) for n in st.tree.nodes)
    assert {n.key for n in st.tree.root.children} == {"A|B|C|O1", "O2"}
    assert st.analyse().out == {"O2"}
    with pytest.raises(ValueError, match="rooting taxa"):
        st.analyse(View(outgroups=["O1"]))
    saved = report.save(some, tmp_path, "zip")
    restored = report.restore(saved.read_bytes())
    assert restored.study.sources[restored.study.project.tree].data == raw
    topology = dict(report.results(restored))["rooted_topology.nwk"]
    assert set(Tree(topology).bykey) == set(st.tree.bykey)


def test_rooting_accepts_both_sides_and_suppresses_old_bifurcation():
    from phytoflow.evolution.tree import root_topology

    raw = b"(('O''Brien',O2),((B,C),A));"
    for split in (["O'Brien", "O2"], ["A", "B", "C"]):
        rooted = Tree(root_topology(raw, split))
        assert len(rooted.nodes) == 9
        assert set(rooted.tips[-len(split) :]) == set(split)
    rooted = Tree(root_topology(b"(A,B,(C,(D,E)));", ["A", "B"]))
    assert set(child.key for child in rooted.root.children) == {"A|B", "C|D|E"}
    assert "D|E" in rooted.bykey


def test_rooting_fails_closed_on_conflicting_scientific_inputs():
    from phytoflow.evolution.tree import root_topology

    for split in (["O1", "A"], ["bad"], ["O1", "O1"], ["A", "B", "C", "O1"]):
        with pytest.raises(ValueError):
            root_topology(TREE, split)
    with pytest.raises(ValueError, match="rooted tree"):
        Tree(b"[comment] [&U] (A,B,C);")
    with pytest.raises(ValueError, match="age intervals"):
        root_topology(b"((A,B)[&95%HPD={1.2,2.3}],C);", ["C"])
    for extra in [dict(scale=1), dict(cafe="x"), dict(changes="x")]:
        with pytest.raises(ValueError, match="Rooting requires"):
            Study(Project(tree="t", root_on=["O2"], **extra), source({"t": TREE, "x": "test"}))


def test_two_outgroups_have_independent_denominators_and_explicit_gaps(tmp_path):
    files = source(dict(tree="(((A,B),X),Y);", blocks=ROWS, x="b\t25\t6\n", y="a\t41\t10\n"))
    specs = [
        Pair(name="AX", left="A", right="X", blocks="blocks", lens2="x"),
        Pair(name="YA", left="Y", right="A", blocks="blocks", lens1="y"),
        Pair(name="XA2", left="A", right="X", blocks="blocks"),
    ]
    study = Study(Project(tree="tree", pairs=specs), files)
    s = study.analyse(View(chart="outgroups", outgroups=["Y", "X"]))
    assert s.controls.info()["complete"] == 1 and s.controls.missing == 2 and s.controls.observed == 3
    assert "shared_reference" in s.warnings
    rows = list(s.controls.records())
    assert rows[1][2:7] == ["AX", "lens", 6, 1, 2] and rows[1][-3] == pytest.approx(2 / 6)
    assert rows[2][2:4] == ["XA2", "shared"]
    assert rows[3][2:5] == ["YA", "lens", 10] and rows[3][-3] == pytest.approx(0.2)
    assert rows[4][3] == "missing" and rows[4][-3:] == [None] * 3
    assert report.save(s, tmp_path, "table").read_bytes() == report.tsv(s.controls.records())
    assert "outgroups.tsv" in dict(report.results(s))
    assert study.analyse(View(outgroups=["X", "Y"], min_length=3)).controls.rows[0]["one"] == 0
    assert "outgroups" not in study.analyse(View(outgroups=["Y"])).available


def test_bp_mismatch_is_detected_even_with_matching_gene_counts():
    files = source(dict(tree="(((A,B),X),Y);", blocks=ROWS, x="b\t25\t6\n", x2="b\t24\t6\n"))
    specs = [Pair(name=t, left=t, right="X", blocks="blocks", lens2=f) for t, f in [("A", "x"), ("B", "x2")]]
    s = Study(Project(tree="tree", pairs=specs), files).analyse(View(chart="outgroups", outgroups=["X", "Y"]))
    assert "reference_conflict" in s.warnings and s.depth is None
    assert [r["status"] for r in s.controls.references] == ["conflict", "missing"]
    assert s.controls.missing == 4 and s.controls.observed == 0
    assert draw(s).svg()


@pytest.mark.parametrize("reversed_input", [False, True])
@pytest.mark.parametrize("p,max_p,expected", [("0.067", 0.05, 0), (".05", 0.05, 1), ("", 0.05, 0), ("", 1, 1)])
def test_reciprocal_direction_does_not_change_filter(reversed_input, p, max_p, expected):
    other = MIRROR.replace(",0.04,", "," + p + ",")
    data = HEADER + (other + BLOCK if reversed_input else BLOCK + other)
    s = sample({"blocks": data}, max_p=max_p)
    assert len(s.current.blocks) == expected and "mirror_p" in s.warnings
    records = list(report.mirrors(s))
    assert len(records) == 2 and records[1][-1] == bool(expected)
    assert records[1][-2] == (float(p) if p else None)
    assert set([records[1][2], records[1][4]]) == {0.04, float(p) if p else None}


def test_tree_projection_direct_and_explicit_selection(demo):
    assert demo.paint_layer("atlas") == "segments"
    selected = demo.study.analyse(demo.view.model_copy(update={"tree_paint": "reference", "reference": "Cpa"}))
    assert selected.paint_layer("atlas") == "reference"
    assert selected.paint_layer("families") == ""
    fig = draw(selected)
    assert "REFERENCE SEQUENCES" in fig.svg() and "No comparison" in fig.svg()
    assert "SEGMENT KEY" not in fig.svg() and "SIMULATION" in fig.svg()
    name, chrom, first, last = next(v for k, v, _ in fig.targets if k == "paint-link")
    assert selected.projection.supporting(selected, name, chrom, first, last)["total"]
    hidden = selected.study.analyse(selected.view.model_copy(update={"ingroup_only": True}))
    assert "REFERENCE SEQUENCES" in draw(hidden).svg()
    assert hidden.depth.reference == "Cpa" and "Cpa" not in hidden.root.tips
    assert "REFERENCE SEQUENCES" not in draw(selected, "families").svg()


def test_automatic_projected_tracks_never_pool_comparisons():
    f = source({"xy": ROWS, "tree": "((Y,Z),X);", "lens": "a\t500\t9\n"})
    p = Pair(name="xy", left="X", right="Y", blocks="xy", lens1="lens")
    s = Study(Project(tree="tree", pairs=[p]), f).analyse(View(reference="X"))
    assert "karyotype" in s.available and "chromosomes" not in s.available
    assert "Observed extent" in draw(s, "karyotype").svg()
    assert s.paint_layer("atlas") == "reference"
    t = s.study.analyse(s.view.model_copy(update={"tree_paint": "none"}))
    assert not t.paint_layer("atlas") and t.paint_layer("karyotype") == "reference"
    dup = Study(Project(tree="tree", pairs=[p, p.model_copy(update={"name": "xy2"})]), f)
    fig = draw(dup.analyse(View(reference="X")))
    assert "2 comparisons" in fig.svg() and not any(t[0] == "paint-link" for t in fig.targets)


def test_display_bin_averages_and_exact_intervals():
    from phytoflow.evolution.projection import blended_runs

    runs = [(1, 3, ()), (4, 8, ("A",)), (9, 10, ())]

    def color(names):
        return "#000000" if not names else "#FFFFFF"

    assert list(blended_runs(runs, 10, 2, color)) == [(1, 5, "#666666"), (6, 10, "#999999")]
    for bins in range(1, 18):
        actual = list(blended_runs(runs, 10, bins, color))
        assert [i for a, b, _ in actual for i in range(a, b + 1)] == list(range(1, 11))
        for a, b, rgb in actual:
            f = round(255 * sum(4 <= i <= 8 for i in range(a, b + 1)) / (b - a + 1))
            assert rgb == "#" + f"{f:02X}" * 3
