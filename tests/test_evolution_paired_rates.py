"""Marker-level NG86 validation, outgroup scope, joint uncertainty and replay."""

from __future__ import annotations

import io
import json
import os
import random
import zipfile
from pathlib import Path

import numpy as np
import pytest

from phytoflow.evolution import ortholog_ks as yn
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import Project, View
from phytoflow.evolution.rates import position
from phytoflow.evolution.report import restore, save
from phytoflow.evolution.study import Source, Study


def rows(n=36):
    # AO and BO are identical per draw, so the joint SD must be the SD of AB.
    for i in range(n):
        ab = 0.068 + 0.0015 * i
        for o, a in (("C", 0.43), ("D", 0.83)):
            base = str(a + 0.003 * i) if i and i != 3 else "NA"
            yield [f"M{i}", "A", "B", o, "80", str(ab), base, base, "a" * 64]


def analyse(values, tree="(((A,B),C),D);"):
    data = "\n".join([yn.HEADER, *["\t".join(r) for r in values]]) + "\n"
    s = Study(Project(tree="t", rates="r"), {"t": Source("t", tree.encode()), "r": Source("r", data.encode())})
    return s.analyse(View(chart="rates", outgroups=["D"]))


def test_shared_locus_draws_and_modes_are_order_invariant(tmp_path):
    records = list(rows())
    s = analyse(records)
    random.Random(73).shuffle(records)
    assert analyse(records).rates.rows == s.rates.rows
    assert s.rates.info()["markers"] == 36 and s.rates.info()["compatible"] == []
    assert s.rates.order == []
    r, t = s.rates.rows
    assert r["complete"] == 34 and r["draws"] == 400 and r["negative_draws"] == 0
    assert r["adjusted"] == r["original"] and r["original"] == t["original"]
    assert r["ksrates_sd"] is None and r["sd"] == pytest.approx(r["orig_sd"]) and r["sd"] > 0
    assert not r["flags"] and position([0.3, 0.32], r) == "higher"
    c = r["components"][0]
    assert 0.08 < c["mode"] < 0.11 and c["reference"] < 0.002 and 0.01 <= c["bandwidth"] < 0.03
    assert len(c["profile"]) == 256 and c["within"] == 36
    assert "NG86" in draw(s).svg()
    data = save(s, tmp_path, "zip").read_bytes()
    assert restore(data).rates.info() == s.rates.info()
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        file = next(x for x in z.namelist() if x.endswith("/marker_modes.tsv") or x == "marker_modes.tsv")
        text = z.read(file).decode("utf8").splitlines()
        assert len(text) == 6 and "bandwidth" in text[0]
        assert len({len(r.split("\t")) for r in text}) == 1
    header, *lines = list(s.rates.records())
    assert all(len(line) == len(header) for line in lines)
    assert lines[0][3] is False and lines[1][3] is True


@pytest.mark.parametrize(("bad", "flag"), [("NA", "sparse"), ("7.71", "sparse"), ("1.1", "constant")])
def test_one_unusable_distant_outgroup_does_not_hide_the_other(bad, flag):
    data = list(rows())
    for row in data:
        if row[3] == "D":
            row[6] = bad
    s = analyse(data)
    good, excluded = s.rates.rows
    assert not good["flags"] and flag in excluded["flags"]
    assert position([0.3, 0.32], excluded) == "flagged"
    assert excluded["adjusted"] is excluded["sd"] is None
    assert excluded["components"][1]["valid"] == (0 if bad == "NA" else 36)
    assert "rate_invalid" in s.warnings and "NA" in draw(s).svg()
    json.dumps(s.rates.info(), allow_nan=False)


def test_mask_per_pair_and_report_incomplete_overlap():
    data = list(rows(16))
    for i, row in enumerate(data[::2]):
        if i < 8:
            row[6] = "NA"
        if i > 10:
            row[7] = "NA"
    c = analyse(data).rates.rows[0]
    assert c["shared"] == 3 and c["complete"] == 3
    assert "few_complete" in c["flags"] and c["adjusted"] is not None


@pytest.mark.parametrize(
    "mutation", ["wrong_role", "hash", "duplicate", "length", "missing", "conflict", "negative", "unknown"]
)
def test_marker_errors(mutation):
    data = list(rows(10))
    if mutation == "wrong_role":
        data[0][2:4] = ["C", "B"]
    if mutation == "hash":
        data[-1][-1] = "0" * 64
    if mutation == "duplicate":
        data.append(data[-1])
    if mutation == "length":
        data[1][4] = "70"
    if mutation == "missing":
        data.pop()
    if mutation == "conflict":
        data[0][5] = "0.1122"
    if mutation == "negative":
        data[0][6] = "-1"
    if mutation == "unknown":
        data[0][3] = "E"
    with pytest.raises(ValueError):
        analyse(data)


def test_ng86_lower_triangle_reads_only_dS_and_rejects_incomplete():
    text = """(A) Nei-Gojobori (1986) method
Note: dN/dS (dN, dS)
T000
T001  1.0000 (0.0241 0.0241)
T002 -1.0000 (0.0013 -1.0000) 0.0000 (0.0000 0.0000)
T003  0.5000 (0.0500 0.1000) -nan (-nan -nan) 2.0 (1.8000 0.9000)
(B) Yang and Nielsen
"""
    out = yn.parse_result(text, list("BXAT"))
    assert out == {
        ("B", "X"): "0.0241",
        ("A", "B"): "NA",
        ("A", "X"): "0.0000",
        ("B", "T"): "0.1000",
        ("T", "X"): "NA",
        ("A", "T"): "0.9000",
    }
    with pytest.raises(ValueError, match="Incomplete"):
        yn.parse_result(text.replace("(0.0241 0.0241)", ""), list("BXAT"))


def test_panel_hash_stop_and_multicall_binary_name(tmp_path, monkeypatch):
    source = tmp_path / "codons.tsv"
    source.write_text(
        "locus\ttaxon\tcomplete_codons\n" + "".join("l1\t" + s + "\t" + "ATG" * 20 + "\n" for s in "CAB")
    )
    (tmp_path / "markers.json").write_text(
        json.dumps(dict(taxa=list("ABC"), aligned_loci=1, outputs={source.name: yn.digest(source)}))
    )
    program = tmp_path / "yn00"
    program.write_bytes(b"program")
    monkeypatch.setattr(yn.shutil, "which", lambda cmd: str(program))
    original = Path.resolve
    monkeypatch.setattr(
        Path, "resolve", lambda p, *a, **kw: tmp_path / "baseml" if p == program else original(p, *a, **kw)
    )

    def fake(base, names, row, binary):
        assert binary == os.path.abspath(program) and names == list("ABC")
        return {("A", "B"): "0.05", ("A", "C"): "NA", ("B", "C"): "0.69"}, "YN00"

    monkeypatch.setattr(yn, "estimate", fake)
    stop = tmp_path / "STOP"
    stop.touch()
    with pytest.raises(ValueError, match="STOP"):
        yn.run(tmp_path, [("A", "B", "C")])
    stop.unlink()
    directory = yn.run(tmp_path, [("A", "B", "C")])
    assert (directory / "ortholog_ks.tsv").read_text().splitlines()[1].startswith("l1\tA\tB\tC\t20\t0.05\tNA\t0.69")
    assert json.loads((directory / "run.json").read_bytes())["missing"]["A|C"] == 1
    with pytest.raises(ValueError, match="Already"):
        yn.run(tmp_path, [("A", "B", "C")])
    source.write_text(source.read_text().replace("ATG", "TAA"))
    with pytest.raises(ValueError, match="checksum"):
        yn.read_panel(tmp_path)


def test_highly_skewed_counts_do_not_turn_missing_draws_into_zero_modes():
    from phytoflow.evolution.paired_rates import _modes

    draws = np.array([[0] * 10, list(range(10)), [8] * 10, [9] * 10])
    c, m = _modes([*np.linspace(0.6, 0.7, 8), None, 10.0], draws, ("A", "B"))
    assert c["n_draws"] == 2 and np.all(np.isnan(m[-2:]))
    assert np.isfinite(m[:2]).all() and m[0] > 0.59
