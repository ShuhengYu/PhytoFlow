"""A plot limit must not move an interior mode. Alternate estimators must preserve pairing."""

import base64
import hashlib
import json
import re
from zipfile import ZipFile

import numpy as np
import pytest

from phytoflow.evolution import report
from phytoflow.evolution.density import density
from phytoflow.evolution.ks_compare import paired_series, scored
from phytoflow.evolution.models import Pair, Project, View
from phytoflow.evolution.study import Source, Study
from phytoflow.evolution.worker import block_rank

HEADER = "id1\tid2\tks_NG86\tks_YN00\n"
ROWS = "# Alignment 1: score=34 pvalue=0.01 N=4 a&b plus\na 1 e 1 1\nb 2 f 2 1\nc 3 g 3 1\nd 4 h 4 1\n"
MIRROR = "# Alignment 2: score=31 pvalue=0.3 N=4 b&a plus\ne 1 a 1 1\nf 2 b 2 1\ng 3 c 3 1\nh 4 d 4 1\n"
DATA = "e\ta\t0.1\t0.17\nb\tf\t0.3\t99\nc\tg\t-1\t0.2\nd\th\t0\tnan\n"


def case(raw=ROWS + MIRROR, table=HEADER + DATA, method="ks_NG86", cross=False, sample=None, **settings):
    files = {"c": raw, "k": table}
    if sample is not None:
        files["s"] = json.dumps(sample)
    pair = Pair(
        name="test",
        left="X",
        right="Y" if cross else "X",
        blocks="c",
        ks="k",
        method=method,
        ks_sample="s" if sample else "",
    )
    study = Study(Project(pairs=[pair]), {k: Source(k, v.encode()) for k, v in files.items()})
    return study.analyse(View(**settings))


def decode(path):
    text = path.read_text("utf-8")
    payload = json.loads(re.search(r'<script id="dataset" type="application/json">(.*?)</script>', text, re.S)[1])
    assert text.count("<script") == 2 and text.count("</script>") == 2
    js = re.search("<script>(.*)</script>", text, re.S)[1]
    hashed = base64.b64encode(hashlib.sha256(js.encode()).digest()).decode()
    assert "script-src 'sha256-" + hashed + "'" in text
    assert "connect-src 'none'" in text
    return payload


@pytest.mark.parametrize("h", [0.003, 0.025, 0.06, 0.1, 0.14])
def test_plot_limit_never_moves_supported_peak(h):
    # A narrow mode close to the upper edge of an exploratory 0.24–0.45 window.
    values = np.r_[np.linspace(0.432, 0.462, 107), np.linspace(0.81, 0.87, 40), [3.3, 5, 99]]
    rows = [density(values, x, h) for x in (1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 20)]

    def first(d):
        return min(d["peaks"], key=lambda p: abs(p["ks"] - 0.447))

    assert abs(first(rows[0])["ks"] - 0.447) < 0.02
    for r in rows:
        assert first(r) == first(rows[0])
        assert sum(r["hist"]) + r["over"] == r["n"] == len(values)


def test_visible_curve_keeps_narrow_maximum_when_zoomed_out():
    values = np.r_[np.linspace(0.431, 0.438, 120), np.linspace(11.223, 11.228, 100)]
    fitted = density(values, 20.0, 0.003)
    assert len(fitted["peaks"]) == 2
    curve = np.asarray(fitted["curve"])
    assert len(curve) <= 1442 and np.all(np.diff(curve[:, 0]) > 0)
    for peak in fitted["peaks"]:
        item = np.argmin(abs(curve[:, 0] - peak["ks"]))
        assert curve[item, 0] == pytest.approx(peak["ks"], abs=1e-8)
        assert curve[item, 1] == pytest.approx(peak["height"], abs=1e-8)


def test_prominence_reference_not_reset_when_high_mode_is_hidden():
    data = np.r_[np.linspace(0.31, 0.37, 16), np.linspace(2.5, 2.55, 1000)]
    assert not density(data, 1, 0.06)["peaks"]
    assert all(p["ks"] > 2 for p in density(data, 3, 0.06)["peaks"])


def test_duplicate_within_block_changes_weights_without_changing_original():
    assert scored([(1, 0, 0.1), (1, 0, 0.1), (2, 0.4, 0.8), (3, 0.6, 99), (4, None, 0.9)]) == [
        [4, 5, 0.2, 0.8],
        [4, 4, 0.2, 0.45],
        [3, 3, 0, 0.1],
        [2, 2, 0.2, 0.45],
    ]
    assert scored([(1, 0, 99), (2, None, 0)])[-1] == [0, 0, None, None]


@pytest.mark.parametrize("method", ["ks_NG86", "ks_YN00"])
def test_preserves_active_source_mirror_and_nonnegative_rows(tmp_path, method):
    a = case(method=method, window=(0.2, 0.5))
    original = report.encode(a.summary())
    assert a.current.info()["dual_ks"]
    assert ("yn00_cap" in a.warnings) == (method == "ks_YN00")
    payload = decode(report.save(a, tmp_path, "ks-compare"))
    (s,) = payload["series"]
    assert payload["window"] == [0.2, 0.5]
    assert s["stats"]["zero_ng"] == s["stats"]["yn99"] == 1
    assert (s["raw_alignments"], s["raw_anchors"], s["targets"], s["sampled"]) == (2, 8, 4, 1)
    (row,) = s["blocks"]
    assert row[3:5] == [0.3, 1]
    assert row[6][0] == [3, 3, 0.1, 0.2]
    assert row[6][1] == [2, 2, 0.2, (99 + 0.17) / 2]
    assert row[6][2:] == [[1, 1, 0.1, 0.17]] * 2
    assert len(s["profiles"]) == 8
    assert all(len(t["grid"]) == 24 and len(t["axes"]) == 9 for t in s["profiles"])
    assert original == report.encode(a.summary())
    with ZipFile(report.save(a, tmp_path, "zip")) as z:
        assert z.read("runtime/frontend/kslab/template.html").startswith(b"<!doctype html>")
        assert z.read("runtime/phytoflow/evolution/ks_compare.py")


def test_escaped_text_and_preserved_gene_ids(tmp_path):
    fragment = "</script><b>test</b>"
    a = case(
        ROWS.replace("a 1", fragment + " 1"), (HEADER + DATA).replace("e\ta\t", "e\t" + fragment + "\t"), cross=True
    )
    payload = decode(report.save(a, tmp_path, "ks-all"))
    row = payload["series"][0]
    assert row["pairs"][0][0] == fragment and "profiles" not in row
    assert payload["example_window"]


def test_wrong_or_unavailable_second_column_cannot_modify_active_analysis(tmp_path):
    a = case(table=(HEADER + DATA).replace("ks_YN00", "other"))
    assert not a.current.info()["dual_ks"]
    with pytest.raises(ValueError, match="ks_YN00"):
        report.save(a, tmp_path, "ks-all")
    bad = case(table=(HEADER + DATA).replace("\t99\n", "\tbad\n"))
    before = report.encode(bad.summary())
    with pytest.raises(ValueError):
        report.save(bad, tmp_path, "ks-compare")
    assert before == report.encode(bad.summary())


def test_hash_sample_stops_shared_pair_from_entering_unselected_block():
    blocks = [("1", "a", "e", "b", "f"), ("2", "a", "e", "c", "g")]
    body = "".join(
        f"# Alignment {k}: score=12 pvalue=0.1 N=2 a&b plus\n{x} 1 {y} 1 1\n{v} {k}0 {w} {k}0 1\n"
        for k, x, y, v, w in blocks
    )
    plan = {block_rank("X", "X", [(x, y), (v, w)]): (k, v, w) for k, x, y, v, w in blocks}
    h = min(plan)
    k, v, w = plan[h]
    table = HEADER + "a\te\t0.1\t0.2\n" + f"{v}\t{w}\t0.3\t0.5\n"

    def sha(x):
        return hashlib.sha256(x.encode()).hexdigest()

    plan = dict(
        schema="phytoflow.wgdi-sample/1",
        source=sha(body),
        ks_sha256=sha(table),
        left="X",
        right="X",
        sampled=1,
        population=2,
        pairs=2,
        raw_alignments=1,
        selected={k: h},
    )
    a = case(body, table, sample=plan)
    s = paired_series(a.study, a.study.project.pairs[0], "self")
    assert [r[0] for r in s["blocks"]] == [k]
    assert s["blocks"][0][6][0] == [2, 2, 0.2, 0.35]
    assert s["population"] == 2 and s["sampled"] == 1
