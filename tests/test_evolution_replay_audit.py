"""A replay should be informative about floating differences and strict about identity."""

import json
import math
from pathlib import Path

import pytest

from phytoflow.core.archive_data import digest
from phytoflow.evolution import replay_audit as audit


def files(root: Path, name: str, before: bytes, after: bytes):
    results = root / "results"
    replay = root / "reproduced"
    results.mkdir()
    replay.mkdir()
    (results / name).write_bytes(before)
    (replay / name).write_bytes(after)
    (root / "results.sha256.json").write_text(json.dumps({name: digest(before)}))
    return replay


TABLE = (
    "parameter\tmean1_input_units\tmean2_input_units\trank_folded_split_Rhat\tbulk_ESS\t"
    "tail_ESS\treview_parameter\tidentical_time_matrices\tdraws_per_chain\tgeneration_step\tclade\n"
    "t_n6\t.93\t.94\t1.00002\t43000.54\t80203.24311177658\t0\t0\t40000\t50\tA|B\n"
).encode()
OTHER = TABLE.replace(b"80203.24311177658", b"80203.2431117764")


@pytest.mark.parametrize("name", sorted(audit.DIAGNOSTICS))
def test_mcmc_drift_is_measured_not_erased(tmp_path, name):
    out = files(tmp_path, name, TABLE, OTHER)
    check = audit.verify(tmp_path, out, [name])
    assert check["numeric"] == 1 and check["exact"] == 0 and check["passed"]
    record = check["files"][name]
    assert record["changed"] == {"tail_ESS": 1}
    assert record["max_abs"] > 1e-10 and record["max_rel"] < 1e-12
    assert not audit.verify(tmp_path, out, [name], strict=True)["passed"]
    (tmp_path / "results" / name).write_bytes(OTHER)
    result = audit.verify(tmp_path, out, [name])
    assert result["files"][name]["state"] == "reference_changed" and not result["passed"]


@pytest.mark.parametrize(
    "change",
    [
        OTHER.replace(b"t_n6", b"t_n7"),
        OTHER.replace(b"40000", b"40001"),
        OTHER.replace(b"0\t0\t4", b"1\t0\t4"),
        OTHER.replace(b"A|B", b"B|A"),
        OTHER.replace(b".93", b".931"),
        OTHER.replace(b"1.00002", b"NaN"),
        OTHER * 2,
    ],
)
def test_counts_identity_review_flags_and_large_differences_fail(tmp_path, change):
    name = "prior_diagnostics.tsv"
    out = files(tmp_path, name, TABLE, change)
    assert not audit.verify(tmp_path, out, [name])["passed"]


def test_only_named_mcmc_floats_can_differ_in_diagnostics(tmp_path):
    name = "statistics.json"
    raw = b'{"diagnostics":{"rows":[{"rhat":1.1,"review":true}]},"median":0.9}'
    new = raw.replace(b"1.1,", b"1.10000000000001,")
    out = files(tmp_path, name, raw, new)
    assert audit.verify(tmp_path, out, [name])["numeric"] == 1
    for bad in (new.replace(b"true", b"1"), new.replace(b"0.9", b"0.9000000000001")):
        (out / name).write_bytes(bad)
        assert not audit.verify(tmp_path, out, [name])["passed"]


# Cross-platform example from the A. thaliana YN00 series. All estimates,
# support counts and the mode itself were identical, but not its ordinate.
H1, H2 = 0.39668467870280505, 0.3966846787028049


def peaks(height, ks=1.8193359375, **extra):
    peak = dict(height=height, ks=ks, count=90, persistent=True, **extra)
    return json.dumps(dict(series=[dict(name="Ath YN00", peaks=[peak])])).encode()


def modes(height):
    return (
        "\t".join(audit.PEAK_COLUMNS)
        + f"\nAth YN00\tself\tblocks\t0.1\t1.8193359375\t{height}\t1.71\t1.91\t90\t1103\t1.81\t1.82\t1\n"
    ).encode()


@pytest.mark.parametrize(
    "name,make,field",
    [
        ("statistics.json", peaks, "series.peaks.height"),
        ("modes.tsv", modes, "density"),
    ],
)
def test_peak_roundoff_requires_named_finite_heights_and_is_reported(tmp_path, name, make, field):
    out = files(tmp_path, name, make(H1), make(H2))
    summary = audit.verify(tmp_path, out, [name])
    entry = summary["files"][name]
    assert summary["passed"] and entry["state"] == "numeric" and entry["changed"] == {field: 1}
    assert entry["max_peak_height_ulps"] == 3 and entry["peak_height_limit_ulps"] == 32
    assert not audit.verify(tmp_path, out, [name], strict=True)["passed"]
    for offset in [32, 33]:
        (out / name).write_bytes(make(H1 + offset * math.ulp(H1)))
        assert audit.verify(tmp_path, out, [name])["passed"] is (offset == 32)
    for bad in [None, False, float("inf"), float("nan"), 0, -H2, H1 + 1e-13]:
        (out / name).write_bytes(make(bad))
        assert not audit.verify(tmp_path, out, [name])["passed"]


@pytest.mark.parametrize(
    "bad",
    [
        peaks(H2, ks=math.nextafter(1.8193359375, 2)),
        peaks(H2).replace(b"90,", b"91,"),
        peaks(H2).replace(b"true", b"1"),
        peaks(H2).replace(b'"height":', b'"height": 0, "height":'),
        peaks(H2).replace(b"Ath YN00", b"Ath NG86"),
        peaks(H2, other=H2),
    ],
)
def test_peak_drift_cannot_mask_other_json_changes(tmp_path, bad):
    name = "statistics.json"
    out = files(tmp_path, name, peaks(H1), bad)
    assert not audit.verify(tmp_path, out, [name])["passed"]


def test_peak_drift_cannot_mask_other_table_changes(tmp_path):
    name = "modes.tsv"
    out = files(tmp_path, name, modes(H1), modes(H2))
    for before, after in [
        (b"1.8193359375", b"1.8193359375000003"),
        (b"90\t", b"91\t"),
        (b"1.81\t", b"1.8100000000000001\t"),
        (b"1.91\t", b"1.9100000000000001\t"),
        (b"mode_Ks", b"density"),
        (b"1\n", b"0\n"),
    ]:
        (out / name).write_bytes(modes(H2).replace(before, after))
        assert not audit.verify(tmp_path, out, [name])["passed"]


def test_extra_and_missing_files_and_other_tables(tmp_path):
    name = "blocks.tsv"
    out = files(tmp_path, name, TABLE, OTHER)
    assert not audit.verify(tmp_path, out, [name])["passed"]
    (out / name).write_bytes(TABLE)
    assert audit.verify(tmp_path, out, [name], strict=True)["passed"]
    (tmp_path / "results" / "extra.tsv").touch()
    assert not audit.verify(tmp_path, out, [name])["matching_file_sets"]
    (tmp_path / "results" / name).unlink()
    assert audit.verify(tmp_path, out, [name])["files"][name]["state"] == "missing"
