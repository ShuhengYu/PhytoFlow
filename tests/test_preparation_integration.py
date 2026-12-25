"""Integration checks using only generated local records. No optional programs are launched."""
from __future__ import annotations

import hashlib
import io
import re
import threading
from types import SimpleNamespace

from fastapi.testclient import TestClient
import pytest

from phytoflow.api.app import create_app
from phytoflow.assembly_pipe import transport
from phytoflow.comparative import b4_streams as wire, bridge, formats, jobs, pan_prep_io, results, runtime, tools

PAN = "/api/comparative/pan-prep"
PAIR = "/api/comparative/syri-pair"


def test_preparation_format_catalogue_matches_worker_contract():
    expected = {
        "pan_prep_materials": ("code", "ID"), "pan_gene_counts": ("group_id", "copies"),
        "pan_isoform_audit": ("code record_no", "mixed"), "syri_pairs": ("pair_id", "bp"),
        "syri_blocks": ("block_id", "bp"),
    }
    assert len(formats.SCHEMA) == 56 and expected.keys() == pan_prep_io.FORMATS.keys()
    for k, (keys, unit) in expected.items():
        item = formats.SCHEMA[k]
        assert item["id"] == item["kind"] == k
        assert item["fields"] == pan_prep_io.FORMATS[k] and item["key"] == keys.split()
        assert item["module"] == "M1" and item["unit"] == unit
        for zh, en in (item["title"], item["meaning"]):
            assert not zh.isascii() and en.isascii()


def test_preparation_format_previews_validate_rows_and_matrix_columns():
    data = {
        "pan_prep_materials": [f"{c} acc{i} spp asm{i} ann{i} 2 primary {2*i:032x} {2*i+1:032x}"
                               for i, c in enumerate("ABC", 1)],
        "pan_isoform_audit": ["A 1 1-2 a at Chr1 + 9 2 TAA selected NA 1 G001_000001"],
        "syri_pairs": ["p1 Chr1 qry 5000 4000 -"],
        "syri_blocks": ["B1 Chr1 0 1 qry 1 2 - SYN NA"]
    }
    for key, rows in data.items():
        raw = "\t".join(formats.SCHEMA[key]["fields"]) + "\n" + "\n".join(r.replace(" ", "\t") for r in rows)
        report = formats.check(key, raw)
        assert report["records"] == len(rows) and report["scope"] == "format_only"
        with pytest.raises(ValueError):
            formats.check(key, raw + "\n" + raw.splitlines()[1])
    header = "group_id\tA\tB\tC\n"
    assert formats.check("pan_gene_counts", header + "OG1\t0\t2147483647\tNA")["fields"] == header.strip().split()
    for bad in ("OG1\t0\t-1\tNA", "OG1\t0\t2147483648\tNA", "OG1\t\t1\tNA"):
        with pytest.raises(ValueError):
            formats.check("pan_gene_counts", header + bad)


def test_dependency_groups_match_probes_and_keep_sv_local():
    for task, opt, group in [("pan_prepare", {"cluster_engine": "orthofinder"}, "orthology"),
                             ("pan_prepare", {"cluster_engine": "mmseqs2"}, "pan_mmseqs2"),
                             ("syri_pair", {}, "syri_pair")]:
        assert tools.dependency_group(dict(task=task, **opt)) == group
        assert tools.dependency_group(dict(task="preflight", probe_task=task, **opt)) == group
    assert tools.REQUIRES["orthology"] == ("orthofinder", "diamond", "mcl", "fastme")
    assert tools.REQUIRES["pan_mmseqs2"] == ("mmseqs2",)
    assert tools.REQUIRES["syri_pair"] == ("minimap2", "samtools", "syri")
    assert tools.REQUIRES["sv"] == () and "mmseqs" not in tools.SPECS
    with pytest.raises(ValueError):
        tools.dependency_group(dict(task="pan_prepare", cluster_engine="automatic"))
    with pytest.raises(ValueError):
        tools.dependency_group(dict(task="preflight", probe_task="unknown"))


def test_bare_version_banners_are_not_generic_success_lines():
    for key, command, option, banner in (("mmseqs2", "mmseqs", "version", "20.ae60e"),
                                         ("syri", "syri", "--version", "1.8.2")):
        names, args, pattern, package = tools.SPECS[key]
        assert names == [command] and args == [option] and key == package
        assert re.search(pattern, "warning\n" + banner + "\r\n", re.I)[1] == banner
        assert not re.search(pattern, "probe failed " + banner, re.I)


def test_three_worker_inventories_and_wsl_commands_are_distinct(monkeypatch):
    assembly, compare, prep = bridge.workers(assembly=True), bridge.workers(), bridge.workers(b4=True)
    assert (len(assembly), len(compare), len(prep)) == (6, 13, 19)
    assert set(prep) == wire.WORKERS and compare.items() <= prep.items()
    assert "asm_worker.py" in assembly and "asm_worker.py" not in prep
    assert wire.worker_hashes() == {n: hashlib.sha256(p.read_bytes()).hexdigest() for n, p in prep.items()}
    with pytest.raises(ValueError):
        bridge.workers(assembly=True, b4=True)
    monkeypatch.setattr(bridge.sys, "platform", "win32")
    monkeypatch.setattr(bridge.shutil, "which", lambda name: name)
    assert bridge.command_for("wsl")[-5:] == ["python3", "-I", "-B", "-c", bridge.BOOTSTRAP]
    assert bridge.command_for("wsl", bootstrap="control")[-8:] == [
        "nice", "-n", "10", "python3", "-I", "-B", "-c", "control"]


def test_assembly_stream_is_not_a_preparation_frame(tmp_path):
    envelope, raw = tmp_path / "meta", tmp_path / "reads"
    envelope.write_bytes(b"request")
    raw.write_bytes(b"@id\nAG\n+\n!!\n")
    item = SimpleNamespace(path=raw, size=raw.stat().st_size, digest=hashlib.sha256(raw.read_bytes()).hexdigest())
    buf = io.BytesIO()
    transport._write_streams(buf, envelope, {"reads.fastq": item}, lambda: False)
    assert buf.getvalue() == b"request" + raw.read_bytes()
    assert wire.MARKER not in buf.getvalue() and "depth_streams" in bridge.BOOTSTRAP
    assert "input_streams" not in bridge.BOOTSTRAP


def test_preparation_dispatch_precedes_legacy_inventory(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(runtime, "inventory", lambda *a, **kw: pytest.fail("full probe"))
    monkeypatch.setattr(wire, "execute_b4", lambda *a: calls.append(a))
    monkeypatch.setattr(wire, "bridge_b4", lambda *a: calls.append(a))
    cfg = dict(b4_version=1, task="syri_pair", backend="wsl")
    runtime.execute(tmp_path, cfg, None, None)
    bridge.bridge(tmp_path, cfg, None, None, None)
    assert len(calls) == 2 and all(args[:2] == (tmp_path, cfg) for args in calls)
    for value in (None, 2, True, "1"):
        with pytest.raises(ValueError):
            runtime.execute(tmp_path, dict(cfg, b4_version=value), None, None)
    with pytest.raises(ValueError):
        bridge.bridge(tmp_path, {"task": "pan_prepare"}, None, None, None)


def test_old_job_request_and_pair_table_stay_separate(tmp_path):
    for task in ("syri_pair", "pan_prepare"):
        with pytest.raises(ValueError):
            jobs.Request(task=task)
    manager = jobs.Jobs(tmp_path, None)
    for prefix in ("pp_", "sp_"):
        folder = manager.root / (prefix + "a" * 24)
        folder.mkdir(parents=True)
        with pytest.raises(ValueError):
            manager.path(folder.name)
    assert results.TABLES["pairs"] == "pair_scope.tsv"
    assert wire.syri_pair.TABLES["pairs"] == "pairs.tsv"
    assert "0-based" in results.PREPARATION_COORDINATES["syri_pair"]


def test_upload_ownership_cleanup_and_readonly_capability(tmp_path):
    a = create_app(data_dir=tmp_path, api_token="first")
    b = create_app(data_dir=tmp_path, api_token="second")
    with TestClient(a) as c, TestClient(b) as other:
        path = a.state.b4_jobs.root
        token = a.state.file_token
        assert c.get(PAN + "/jobs/file/table/counts?token=" + token).status_code == 401
        assert c.get(PAN + "/jobs?token=" + token).status_code == 401
        assert other.get(PAIR + "/file/x/results.zip?token=" + token).status_code == 401
        c.headers.update({"X-PhytoFlow-Token": "first"})
        other.headers.update({"X-PhytoFlow-Token": "second"})
        r = c.post(PAN + "/inputs?role=genome", content=b">a\nAG\n").json()
        name = "/inputs/" + r["file_id"]
        assert c.delete(PAIR + name).status_code == 404
        assert other.delete(PAN + name).status_code == 404
        assert c.delete(PAN + name).status_code == 204
        assert path.is_dir() and path != b.state.b4_jobs.root
    assert not path.exists() and not b.state.b4_jobs.root.exists()


def test_wait_endpoint_bounds_do_not_start_tasks(tmp_path):
    app = create_app(data_dir=tmp_path, api_token="test")
    with TestClient(app, headers={"X-PhytoFlow-Token": "test"}) as c:
        for prefix in (PAN, PAIR, "/api/comparative"):
            assert c.get(prefix + "/jobs").json() == []
            for t in (-1, 121):
                assert c.get(prefix + "/jobs/not-a-job?wait_seconds=" + str(t)).status_code == 422
            assert c.get(prefix + "/jobs").json() == []


def test_comparison_wait_releases_lock_and_reports_original_status(tmp_path, monkeypatch):
    manager = jobs.Jobs(tmp_path, None)
    admitted = threading.Event()
    finish = threading.Event()
    def fake(work, *args):
        admitted.set()
        assert finish.wait(10)
        return dict(status="failed", error="example refused", settings={}, stage="check")
    monkeypatch.setattr(jobs, "bridge", fake)
    monkeypatch.setattr(jobs, "stage", lambda *a, **kw: None)
    with manager.pool:
        info = manager.submit(jobs.Request())
        assert admitted.wait(10)
        assert manager.status(info["key"])["status"] == "running"
        finish.set()
        report = manager.status(info["key"], wait_seconds=10)
        assert report["status"] == "failed" and report["error"] == "example refused"
        assert not manager.active and not manager.finished
