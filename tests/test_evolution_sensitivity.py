"""Scientific and replay checks for chromosome-wise omission, independent of sorting."""

from zipfile import ZipFile

import pytest

from phytoflow.evolution import report
from phytoflow.evolution.density import density
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import Pair, Project, View
from phytoflow.evolution.study import Source, Study


def case(rows, *, other=False, total=14, **view):
    blocks = []
    ks = ["id1\tid2\tks_NG86\n"]
    for i, (x, y, k) in enumerate(rows, 1):
        blocks.append(
            f"# Alignment {i}: score=2 pvalue=0.01 N=1 chr{x}&chr{y} plus\nG{i} {2 * i} H{i} {2 * i + 1} 1\n"
        )
        ks.append(f"G{i}\tH{i}\t{k if k is not None else -1}\n")
    lens = "".join(f"chr{i}\t500\t100\n" for i in range(1, total + 1))
    spec = Pair(name="test", left="A", right="B" if other else "A", blocks="b", ks="k", lens1="l", lens2="l")
    data = {k: Source(k, "".join(t).encode()) for k, t in (("b", blocks), ("k", ks), ("l", lens))}
    v = {"chart": "ks", "ks_omit": True, "window": (0.23, 0.37), "x_max": 1.0, "bandwidth": 0.025, **view}
    return Study(Project(pairs=[spec]), data).analyse(View(**v))


ROWS = [
    (1, 1, 0.28),
    (1, 2, 0.29),
    (3, 1, 0.30),
    (2, 2, 0.31),
    (3, 2, 0.32),
    (4, 4, 0.32),
    (4, 1, 0.28),
    (2, 3, 0.30),
    (3, 3, 0.27),
    (3, 2, 0.31),
    (2, 4, 0.31),
    (4, 2, 2.1),
    (4, 1, None),
    (5, 5, None),
]


@pytest.mark.parametrize("mode", ["blocks", "anchors"])
def test_two_endpoints_missing_and_same_chromosome(mode):
    s = case(ROWS, mode=mode)
    d = s.omission
    assert d.primary["hits"] == 11 and d.primary["axis"] == 11 and d.primary["valid"] == 12
    assert d.primary["position"] == pytest.approx(0.30, abs=0.02)
    for i, r in enumerate(d.trials, 1):
        kept = [z for x, y, z in ROWS if i not in (x, y)]
        valid = [v for v in kept if v is not None]
        assert len(valid) == r["valid"] == 12 - r["removed"]
        assert kept.count(None) == r["missing"] == 2 - r["removed_missing"]
        n = sum(0.23 <= v <= 0.37 for v in valid)
        assert n == r["hits"] and r["fraction"] == pytest.approx(n / len(valid))
    assert d.trials[0]["state"] == "insufficient"  # seven on-axis even with eight valid
    assert d.trials[4]["state"] == "unrepresented" and d.trials[4]["removed_missing"] == 1
    assert d.unrepresented == 10 and d.evaluated + d.sparse == 4
    assert d.detected == d.evaluated and d.evaluated > 0
    assert draw(s).targets[1][:2] == ["omit-row", 1]


def test_absence_vs_all_removed_or_constant():
    s = case(ROWS, window=(0.6, 0.8))
    assert s.omission.evaluated and not s.omission.detected
    assert s.omission.primary["state"] == "absent"
    assert not density([0.4] * 9 + [1.01], 1, 0.05)["peaks"]
    o = case([(1, 1, 0.4)] * 9 + [(1, 2, 1.01)]).omission
    assert o.primary["state"] == "insufficient"
    assert o.trials[0]["fraction"] is None
    assert o.trials[0]["valid"] == 0 and o.trials[0]["state"] == "insufficient"
    assert not case(ROWS, other=True).view.ks_omit
    assert not case(ROWS, window=None).view.ks_omit
    assert not case(ROWS, window=(0.7, 1.5)).view.ks_omit
    assert not case(ROWS, chart="dots").view.ks_omit


def test_all_pages_table_report_and_replay(tmp_path):
    s = case(ROWS, ks_omit_page=2)
    o = s.summary()["omission"]
    assert o["pages"] == 2 and len(o["rows"]) == 2
    assert o["rows"][0]["chromosome"] == "chr13"
    assert case(ROWS, ks_omit_page=32).view.ks_omit_page == 1
    pages = [draw(a, k).svg() for a, k in report.book_views(s) if k == "ks"]
    assert len(pages) == 3 and "page 1 of 2" in pages[1] and "page 2 of 2" in pages[2]
    assert "sensitivity to chromosome" not in pages[0]
    assert s.view.ks_omit_page == 2
    t = report.save(s, tmp_path, "table").read_bytes()
    assert len(t.splitlines()) == 16
    path = report.save(s, tmp_path, "zip")
    with ZipFile(path) as z:
        assert z.read("results/ks_chromosome_omission.tsv") == t
        assert "逐条剔除染色体" in z.read("results/review.html").decode()
        assert b"fixed interval" in z.read("results/methods.txt")
        assert "runtime/phytoflow/evolution/sensitivity.py" in z.namelist()
    assert report.restore(path.read_bytes()).summary() == s.summary()
