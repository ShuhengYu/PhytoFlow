"""Selection sensitivity must account for ties, missing Ks, partial samples and replay."""

from __future__ import annotations

import csv
import io
import json
from hashlib import sha256
from itertools import combinations, product
from types import SimpleNamespace
from zipfile import ZipFile

import pytest

from phytoflow.evolution import report, worker
from phytoflow.evolution.block_selection import cut_range, levels
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import Pair, Project, View
from phytoflow.evolution.study import Source, Study


def example(*, backwards=False, **kwargs):
    first = "id,chr1,chr2,start1,end1,start2,end2,length,pvalue,ks_median\n"
    data = [
        ("A", 25, 0.24),
        ("B", 15, 0.45),
        ("C", 15, None),
        ("D", 15, 2.0),
        ("E", 15, 0.32),
        ("F", 15, 0.48),
        ("G", 5, None),
        ("H", 4, 0),
    ]
    rows = []
    for j, (name, n, ks) in enumerate(data):
        a, b = 1 + 30 * j, n + 30 * j
        rows.append(f"{name},a,b,{a},{b},{a},{b},{n},{0.7 if j == 2 else 0.01},{ks if ks is not None else ''}\n")
    if backwards:
        rows.reverse()
    p = Pair(name="S", left="A", right="B", blocks="file", lens1="lens", lens2="lens")
    files = {
        "file": Source("blocks.csv", (first + "".join(rows)).encode()),
        "lens": Source("lens", b"a\t900\t299\nb\t900\t299\n"),
    }
    view = dict(chart="ks", x_max=1.0, window=(0.24, 0.45), ks_prefix=3)
    return Study(Project(pairs=[p]), files).analyse(View(**{**view, **kwargs}))


def test_filter_order_missing_boundaries_and_off_axis():
    s = example()
    a = s.block_selection
    assert a.scheme == "coordinate hash"
    assert a.k == 3 and a.n == 8
    assert a.summary[0] == dict(k=8, valid=6, missing=2, hits=3, median=0.385, fraction=0.5)
    assert a.ties == dict(anchors=15, size=5, take=2, through=6, min=1 / 3, max=1, can_empty=False)
    assert list(example(backwards=True).block_selection.members()) == list(a.members())
    assert example(ks_prefix=8).block_selection.shared == 8
    assert example(ks_prefix=1).block_selection.summary[1]["hits"] == 1
    assert example(ks_prefix=99).view.ks_prefix == 8
    c = example(max_p=0.05, min_length=15).block_selection
    assert c.n == 5 and c.ties["size"] == 4 and c.summary[0]["missing"] == 0
    assert c.trials[0][-1]["fraction"] == c.trials[1][-1]["fraction"] == 0.6
    assert example(window=(0, 0.24)).block_selection.summary[0]["hits"] == 2
    assert example(window=None).view.ks_prefix == 0
    assert example(window=(0.1, 1.1)).view.ks_prefix == 0
    assert example(ks_prefix=0).block_selection is None
    assert example(min_length=25).view.ks_prefix == 0
    assert example(chart="dots").view.ks_prefix == 0
    assert example(ks_omit=True).view.ks_prefix == 3  # interspecies, omission unavailable
    for value in [-1, 40001, True, 1.25]:
        with pytest.raises(ValueError):
            View(ks_prefix=value)
    assert len(levels(40000, 128)) <= 44
    assert {1, 48, 40000, 128} <= set(levels(40000, 128))


def test_all_tie_extremes_against_exhaustive_choices():
    # Test every ternary assignment of missing, hit and other to five positions.
    def hit(x):
        return x.ks == 1

    for states in product((None, 1, 2), repeat=5):
        fixed, *tied = [SimpleNamespace(n=3 if not i else 2, ks=x) for i, x in enumerate(states)]
        for size in range(1, 5):
            bound = cut_range([fixed, *tied], hit, size + 1)
            fractions = []
            missing = False
            for group in combinations(tied, size):
                vals = [a.ks for a in [fixed, *group] if a.ks is not None]
                if vals:
                    fractions.append(vals.count(1) / len(vals))
                else:
                    missing = True
            assert bound["min"] == min(fractions, default=None)
            assert bound["max"] == max(fractions, default=None)
            assert bound["can_empty"] == missing


def sampled(tmp_path):
    raw = "".join(
        f"# Alignment {i}: score=6 pvalue=0.02 N=1 a&b plus\nX{i} {i} Y{i} {i} 1\n" for i in range(1, 9)
    ).encode()
    path = tmp_path / "blocks.collinearity"
    path.write_bytes(raw)
    meta, targets = worker.sample_targets(path, 4, True, ["Sp", "Sp"])
    order = sorted(meta["selected"], key=meta["selected"].get)
    bottom = order[0]
    ks = b"id1\tid2\tks_NG86\n" + b"".join(
        f"{x}\t{y}\t{-1 if x[1:] == bottom else 0.32}\n".encode() for x, y in targets
    )
    meta["ks_sha256"] = sha256(ks).hexdigest()
    source = {
        "b": Source("blocks", raw),
        "k": Source("ks", ks),
        "l": Source("lens", b"a\t50\t8\nb\t50\t8\n"),
        "m": Source("sample.json", json.dumps(meta).encode()),
    }
    pair = Pair(name="test", left="Sp", right="Sp", blocks="b", ks="k", lens1="l", lens2="l", ks_sample="m")
    return Study(Project(pairs=[pair]), source), order


def test_sampled_pool_and_first_missing(tmp_path):
    study, order = sampled(tmp_path)
    s = study.analyse(View(chart="ks", ks_prefix=1, window=(0.2, 0.4)))
    d = s.block_selection
    assert d.retained == 8 and d.n == 4 and d.scheme == "verified sample"
    assert [b.id for b in d.by_hash] == [b.id for b in d.by_size] == order
    assert d.summary[1]["fraction"] is None and d.summary[2]["valid"] == 0
    assert d.ties["can_empty"] and d.ties["min"] == d.ties["max"] == 1
    assert "Only sampled blocks" in draw(s).svg()
    assert s.summary()["block_selection"]["cutoffs"] == [order[0], order[0]]
    assert list(d.members())[1][4] is None
    assert study.analyse(s.view.model_copy(update={"mode": "anchors"})).view.ks_prefix == 0
    other = study.analyse(s.view.model_copy(update={"ks_omit": True}))
    assert other.view.ks_omit and other.view.ks_prefix == 0


def test_table_graph_methods_and_readback(tmp_path):
    s = example()
    original = s.summary()
    assert draw(s).svg().count("sensitivity to block selection") == 2
    plots = [draw(a, k) for a, k in report.book_views(s) if k == "ks"]
    assert len(plots) == 2 and "block selection" not in plots[0].title and "block selection" in plots[1].title
    assert any(x[0] == "prefix-size" and x[1] == 3 for x in plots[1].targets)
    data = report.save(s, tmp_path, "table").read_bytes()
    table = list(csv.DictReader(io.StringIO(data.decode("utf-8-sig")), delimiter="\t"))
    assert len(table) == 2 * len(s.block_selection.sizes)
    assert len([r for r in table if r["focused"] == "1"]) == 2
    zpath = report.save(s, tmp_path, "zip")
    with ZipFile(zpath) as z:
        assert data == z.read("results/ks_block_selection.tsv")
        assert len(z.read("results/ks_block_order.tsv").splitlines()) == 9
        assert "区块选择敏感性" in z.read("results/review.html").decode()
        assert "deterministic hash order" in z.read("results/methods.txt").decode()
        assert "runtime/phytoflow/evolution/block_selection.py" in z.namelist()
    assert original == report.restore(zpath.read_bytes()).summary() == s.summary()
