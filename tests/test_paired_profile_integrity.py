"""Paired FASTQ guard shared by the application and the portable worker."""
import gzip
import importlib.util
from pathlib import Path

import pytest

from phytoflow.core.preflight import check_pe_library_protocol
from phytoflow.core.worker_contract import paired_profile


def make(file, lengths, mate="", header=None):
    body = []
    for i, n in enumerate(lengths):
        key = f"s{i}{mate}" if header is None else header
        body.append(f"@{key}\n{'A'*n}\n+\n{'I'*n}\n")
    text = "".join(body).encode("ascii")
    file.write_bytes(gzip.compress(text) if file.name.lower().endswith(".gz") else text)
    return file


@pytest.fixture(scope="module")
def worker():
    src = Path(__file__).resolve().parents[1] / "plugins/plant-rnaseq/scripts/run_rnaseq_remote.py"
    spec = importlib.util.spec_from_file_location("test_portable_pe", src)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.check_pe_library_protocol


def rejects(x, y, worker):
    r = check_pe_library_protocol(x, y)
    assert not r["ok"] and not r["suspicious_3prime"] and r["reads_checked"] == 0
    ok, message = worker(x, y)
    assert not ok and message.startswith("FASTQ_INVALID:")
    return r["reason"]


def test_reused_file_is_not_a_pair(tmp_path, worker):
    f = make(tmp_path / "one.fq", [60])
    assert "same FASTQ" in rejects(f, tmp_path / "." / "one.fq", worker)


@pytest.mark.parametrize("first,second", [
    ("x 2:N:0:TAG", "x 1:N:0:TAG"), ("x 1:Y:0:TAG", "x 1:Y:0:TAG"),
    ("x/1 2:N:0:TAG", "x/2 2:N:0:TAG"), ("x/2", "x/1"),
])
def test_explicit_mate_conflicts(tmp_path, worker, first, second):
    a = make(tmp_path / "a.fq", [56], header=first)
    b = make(tmp_path / "b.fq", [56], header=second)
    assert "mate number" in rejects(a, b, worker)


@pytest.mark.parametrize("first,second", [
    ("x 1:N:0:TAG+GT", "x 2:N:0:TAG+GT"), ("x/1", "x/2"),
    ("x 1 length=151", "x 1 length=151"), ("x", "x"),
])
def test_matching_headers_and_mixed_case_compression(tmp_path, worker, first, second):
    a = make(tmp_path / "a.FQ.GZ", [110], header=first)
    b = make(tmp_path / "b.fastq.Gz", [120], header=second)
    assert check_pe_library_protocol(a, b)["ok"]
    assert worker(a, b)[0]


@pytest.mark.parametrize("left,right,median,flag", [
    ([31,33], [50,50], 32., True), ([32,33],[51,51],32.5,False),
    ([31,30,50],[49,51,50],31.,True), ([32,32],[49,50],32.,False),
])
def test_median_is_not_the_upper_middle_read(tmp_path, worker, left, right, median, flag):
    x = make(tmp_path / "x.fq", left, "/1")
    y = make(tmp_path / "y.fq", right, "/2")
    assert paired_profile(x, y)[0][2] == median
    assert check_pe_library_protocol(x, y)["suspicious_3prime"] is flag
    assert worker(x, y)[0] is not flag


def test_corrupt_deflate_block_returns_validation_error(tmp_path, worker):
    a = make(tmp_path / "a.fq", [55])
    b = tmp_path / "b.fq.gz"
    b.write_bytes(gzip.compress(b"test")[:10] + b"\xff" * 100)
    assert "compressed FASTQ" in rejects(a, b, worker)

