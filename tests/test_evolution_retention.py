"""The reference denominator is actual anchored positions, not segment spans."""

import json
from zipfile import ZipFile

import pytest

from phytoflow.evolution import report
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import Pair, Project, RetentionQuery, View
from phytoflow.evolution.study import Source, Study


def prepare(*, rev=False, bad="", missing=False):
    def block(idx, chroms, values, p=".01"):
        return f"# Alignment {idx}: score=9 pvalue={p} N={len(values)} {chroms} plus\n" + "".join(
            f"{a} {i} {b} {j} 1\n" for a, i, b, j in values
        )

    def to(x, y):
        return ("G" + str(x), x, "G" + str(y), y)

    own = block(1, "a&a", [to(1, 3), to(2, 4)]) + block(2, "a&a", [to(3, 1), to(4, 2)])
    own += block(3, "a&a", [to(1, 5)]) + block(4, "a&a", [to(3, 5)], ".8")
    links = [("R1", 1, "G1", 1), ("R2", 2, "G2", 2), ("R3", 3, "G6", 6)]
    blocks = [links, [("R1", 1, "G3", 3), ("R2", 2, "G4", 4)], [("R1", 1, "G5", 5)], [links[0]]]
    if bad == "coordinates":
        blocks[1][1] = ("R2", 2, "bad", 4)
    cross = "".join(
        block(j + 1, "a&r" if rev else "r&a", [(g, x, b, y) if rev else (b, y, g, x) for b, y, g, x in items])
        for j, items in enumerate(blocks)
    )
    ks = (
        "id1\tid2\tks_NG86\nG3\tG1\t0.25\nG2\tG4\t0.8\nG1\tG5\t0.3\nG3\tG5\t" + ("-1" if missing else "0.35") + "\n"
    )
    files = {
        "own": own,
        "cross": cross,
        "Ks": ks,
        "ref": "r\t80\t8\n",
        "focal": "a\t100\t10\n",
        "other": "a\t101\t10\n" if bad == "lengths" else "a\t100\t10\n",
    }
    p = Project(
        pairs=[
            Pair(name="A-A", blocks="own", ks="Ks", left="A", right="A", lens1="focal"),
            Pair(
                name="A-O",
                blocks="cross",
                left="A" if rev else "O",
                right="O" if rev else "A",
                lens1="other" if rev else "ref",
                lens2="ref" if rev else "other",
            ),
        ]
    )
    return Study(p, {k: Source(k, v.encode()) for k, v in files.items()})


def exercise(study, *, min_length=1, p=1, window=(0.25, 0.35), **opts):
    return study.analyse(
        View(chart="retention", window=window, min_length=min_length, max_p=p, retention=RetentionQuery(**opts))
    )


@pytest.mark.parametrize("rev", [True, False])
def test_exact_gene_triangles_and_missing_sites(rev, tmp_path):
    st = prepare(rev=rev)
    a = exercise(st)
    d = a.retention
    assert d.total == dict(all=3, multi=2, linked=2, estimated=2, hit=1, triangle=1, tri_hit=1)
    assert len(d.found) == 2 and len(d.current.targets) == 3
    assert len(d.current.edges) == 3 and d.current.hits == 3
    assert d.detail()["tri_hit"]
    assert a.summary()["retention"]["count"] == 2
    assert "Shared reference anchors" in draw(a).svg()
    records = list(d.records())
    assert len(records) == 4 and len({len(r) for r in records}) == 1
    assert len(json.loads(records[1][-2])) == 3 and records[1][7] == "R1"
    assert d.rows is exercise(st, subset="multi", cursor=2).retention.rows
    q = exercise(st, query="r2")
    assert q.retention.detail()["rank"] == 2 and q.retention.total == d.total
    assert exercise(st, query="absent").retention.detail() is None
    assert exercise(st, subset="all", cursor=40).retention.detail()["rank"] == 3
    unfiltered = exercise(st, subset="tri_hit", window=None).retention
    assert unfiltered.subset == "triangle" and unfiltered.cursor == 1
    assert unfiltered.total["tri_hit"] == 0 and list(unfiltered.records())[1][15] is None
    strict = exercise(st, p=0.05).retention
    assert strict.total["linked"] == 2 and not strict.total["triangle"]
    assert strict.rows is not d.rows
    none = exercise(st, min_length=5)
    assert not none.retention.total and none.retention.current is None and draw(none)
    archive = report.save(a, tmp_path, "zip")
    with ZipFile(archive) as z:
        assert b"focal_loci_json" in z.read("results/reference_anchors.tsv")
        assert b"Triples required" in z.read("results/methods.txt")
    assert report.restore(archive.read_bytes()).summary() == a.summary()


def test_estimate_is_per_anchor_not_block_median():
    s = exercise(prepare(missing=True))
    r = s.retention.current
    assert r.triple and not r.in_window and r.estimated == 2 and r.hits == 2
    # Block 1 contains Ks=0.25 and 0.8. Its median falls outside.
    assert "1" not in s.current.hit


@pytest.mark.parametrize("bad", ["coordinates", "lengths"])
def test_blocking_coordinate_errors_only_affect_trace(bad):
    a = exercise(prepare(bad=bad))
    assert a.retention.problem == bad
    assert not a.retention.rows
    assert draw(a) and draw(a, "dots")
    header, error = list(a.retention.records())
    assert len(header) == len(error) and error[-1] == bad
