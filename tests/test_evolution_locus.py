"""Direct links, rank-only joins and deterministic independent WGDI validation."""

from __future__ import annotations

from xml.etree import ElementTree as ET

import pytest

from phytoflow.evolution.demo import simulated
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import LocusQuery, Pair, Project, Receipt, View
from phytoflow.evolution.report import digest, restore, save
from phytoflow.evolution.study import Source, Study
from scripts.sample_wgdi_blocks import sample

RAW = """# Alignment 3: score=20 pvalue=0.04 N=3 A0&B1 minus
A1 1 B4 4 1
A2 2 B3 3 -1
A3 3 B1 1 -1
"""
RAW2 = """# Alignment 7: score=10 pvalue=0.11 N=2 B1&E4 plus
B3 3 E2 2 1
B4 4 E3 3 1
"""
INFO = (
    "id,chr1,chr2,start1,end1,start2,end2,pvalue,length,ks_median,block1,block2,ks\n"
    "d,B1,E4,3,4,2,3,.1,2,.3,3_4,2_3,0.2_0.4\n"
)


def make(data=RAW2, lens=None):
    src = dict(x=RAW, y=data, tree="((A,B),E);", **(lens or {}))
    a, b = ("a", "b") if lens else ("", "")
    p = Project(
        tree="tree",
        pairs=[
            Pair(left="A", right="B", name="AB", blocks="x", lens2=a),
            Pair(left="B", right="E", name="BE", blocks="y", lens1=b),
        ],
    )
    return Study(p, {k: Source(k, v.encode()) for k, v in src.items()})


def query(d, gene="B3", **opts):
    return d.analyse(View(chart="locus", outgroups=["E"], locus=LocusQuery(species="B", gene=gene), **opts))


def test_direct_gene_neighbors_on_either_axis_and_missing():
    d = make()
    s = query(d)
    assert s.locus.info()["rank"] == 3
    assert [r.gene for r in s.locus.rows] == ["A2", "E2"]
    assert [r.block.reverse for r in s.locus.rows] == [True, False]
    states = {r["species"]: r for r in s.locus.status}
    assert states["E"]["outgroup"] and states["B"]["state"] == "no_data"
    assert query(d, gene="B1").locus.status[-1]["state"] == "no_anchor"
    assert query(d, max_p=0.1).locus.status[-1]["state"] == "filtered"
    assert query(d, gene="B99").locus.problem == "unknown_gene"
    assert len({len(r) for r in s.locus.records()}) == 1
    xml = ET.fromstring(draw(s).svg(True))
    assert xml.tag.endswith("svg")
    assert "OUT" in draw(s).svg()


def test_repeated_links_do_not_create_extra_rows_or_lose_provenance(tmp_path):
    s = query(make(RAW2 + RAW2.replace("Alignment 7", "Alignment 8")))
    assert s.locus.info()["total"] == 2 and s.locus.info()["raw"] == 3
    assert "B3" in save(s, tmp_path, "table").read_text(encoding="utf-8-sig")
    new = restore(save(s, tmp_path, "zip").read_bytes())
    assert new.locus.info() == s.locus.info()


def test_locus_coordinates_are_checked_even_for_filtered_blocks():
    for text in (RAW2.replace("B3 3", "B3 1"), RAW2.replace("B3 3", "B7 3")):
        assert query(make(text), max_p=0.05).locus.problem == "conflict"
    assert query(make(INFO)).locus.problem == "unverified"
    lens = dict(a="B1 6000 7", b="B1 6010 7")
    assert query(make(INFO, lens)).locus.problem == "conflict"
    lens["b"] = lens["a"]
    s = query(make(INFO, lens))
    assert s.locus.info()["total"] == 2 and s.locus.rank_only
    with pytest.raises(ValueError):
        LocusQuery(species="A", rank=1, gene="A1", chromosome="A0")
    with pytest.raises(ValueError):
        LocusQuery(species="A", rank=4)


def test_simulated_rank_links_and_self_direction():
    d = simulated()
    s = d.study.analyse(d.view.model_copy(update={"chart": "locus"}))
    assert s.locus.rank_only and len(s.locus.rows) >= 3
    assert s.locus.species in s.out
    b = d.current.pair.blocks[0]
    a = b.anchors[1]
    for c, k, g in [(b.c1, a.x, a.y), (b.c2, a.y, a.x)]:
        loc = LocusQuery(species="Bra", chromosome=c, rank=k)
        r = d.study.analyse(d.view.model_copy(update={"chart": "locus", "locus": loc}))
        assert any(x.block.id == b.id and x.rank == g for x in r.locus.rows)


def test_relabeling_self_as_cross_species_rejected():
    p = Project(
        pairs=[Pair(left="A", right="B", blocks="data", name="changed")],
        receipts=[
            Receipt(
                engine="wgdi",
                parameters={"self": True, "method": "ks_NG86"},
                stats={},
                notes=[],
                outputs={"blocks": digest(RAW.encode())},
                job_sha256="1" * 64,
            )
        ],
    )
    with pytest.raises(ValueError, match="self-comparison"):
        Study(p, {"data": Source("x", RAW.encode())})


def test_sample_ignores_enumeration_and_keeps_whole_blocks():
    orig = sample(RAW + RAW2, "A", "B", 2)
    other = sample(RAW2.replace("Alignment 7", "Alignment 45") + RAW, "A", "B", 2)
    assert [r[0] for r in orig[1]] == [r[0] for r in other[1]]
    assert sum(len(r[3]) for r in orig[1]) == 5
    with pytest.raises(ValueError):
        sample(RAW.replace("N=3", "N=4"), "A", "B", 1)
    with pytest.raises(ValueError):
        sample(RAW * 2, "A", "B", 2)


def test_sample_retains_both_directional_ps_and_ranks_once():
    mirror = """# Alignment 9: score=20 pvalue=0.17 N=3 B1&A0 minus
B1 1 A3 3 -1
B3 3 A2 2 -1
B4 4 A1 1 1
"""
    n, [(rank, first, raw, pairs)] = sample(RAW + mirror, "A", "A", 1)
    assert n == 1 and len(pairs) == 3 and first == "3"
    assert raw == RAW + mirror and rank == sample(mirror, "A", "A", 1)[1][0][0]
    st = Study(
        Project(pairs=[Pair(name="AA", left="A", right="A", blocks="aa")]),
        {"aa": Source("blocks.collinearity", raw.encode())},
    )
    assert len(st.pairs["AA"].blocks) == 1
    assert not st.analyse(View(max_p=0.05)).current.blocks
    assert st.analyse(View(max_p=0.2)).current.blocks.keys() == {"3"}
