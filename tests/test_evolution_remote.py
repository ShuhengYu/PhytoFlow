"""No network, credential lookup or biology tools required."""

import json
import os
import shlex
import subprocess
import sys
import time
from types import SimpleNamespace

import pytest

from phytoflow.config import ServerProfile
from phytoflow.evolution import jobs, remote
from phytoflow.evolution.worker import STALE_SECONDS, options


@pytest.fixture
def profile():
    return ServerProfile(
        id="test", host="example.invalid", name="test", user="qa", remote_work_root="/work/Project A", max_threads=2
    )


@pytest.mark.parametrize(
    "field,value",
    [
        ("host", "-bad"),
        ("user", "wrong name"),
        ("ssh_alias", "-x"),
        ("remote_work_root", "../tmp"),
        ("remote_work_root", "/"),
        ("remote_work_root", "/path/../dir"),
        ("remote_work_root", "/tmp\n"),
        ("port", 65536),
    ],
)
def test_profile_boundaries(profile, field, value):
    setattr(profile, field, value)
    with pytest.raises(ValueError):
        remote.validate(profile, "")


def test_command_arguments_and_path(profile):
    remote.validate(profile, "/opt/tool suite/bin")
    command = remote.command("/opt/tool suite/bin", remote.CREATE, profile.remote_work_root)
    assert shlex.split(command) == [
        "env",
        "PATH=/opt/tool suite/bin:$PATH",
        "python3",
        "-I",
        "-c",
        remote.CREATE,
        profile.remote_work_root,
    ]
    for path in ("auto", "/tmp:/home", "/tmp/../other", "/tmp;other", "/tmp/$(true)"):
        with pytest.raises(ValueError):
            remote.validate(profile, path)


def test_status_execution_and_stale_signal(tmp_path):
    start = tmp_path / "started"
    pulse = tmp_path / "heartbeat"

    def status(action="read"):
        return json.loads(
            subprocess.check_output(
                [sys.executable, "-I", "-c", remote.STATUS, str(tmp_path), action, str(STALE_SECONDS)]
            )
        )

    assert status()["status"] == "unknown"
    start.touch()
    assert status()["status"] == "running"  # grace period before first heartbeat
    stale = time.time() - STALE_SECONDS - 5
    os.utime(start, (stale, stale))
    assert status("stop")["status"] == "unknown"
    assert not (tmp_path / "STOP").exists()
    pulse.touch()
    assert status()["status"] == "running"
    assert status("stop")["status"] == "cancelling"
    assert (tmp_path / "STOP").is_file()
    (tmp_path / "terminal.json").write_text('{"status":"cancelled"}')
    assert status()["status"] == "cancelled"


def test_lost_launch_reply_no_retry_changed_profile_and_resume(tmp_path, monkeypatch, profile):
    store = SimpleNamespace(get=lambda name: profile)
    manager = remote.RemoteJobs(tmp_path, store)
    req = remote.Submission(profile_id=profile.id, task=jobs.Task(engine="cafe"))
    settings = {"engine": "cafe", "parameters": options({"engine": "cafe", "parameters": {"threads": 6}})[1]}
    calls = []
    response = {"status": "running"}

    def send(server, cmd, timeout, retries):
        assert server == profile and retries == 1
        program = shlex.split(cmd)[3]
        calls.append(program)
        if program == remote.PROBE:
            result = {"tools": {"cafe5": True}, "python": [3, 10], "cpus": 16, "load": 1.5}
        elif program == remote.CREATE:
            result = {}
        elif program == remote.LAUNCH:
            raise subprocess.TimeoutExpired("ssh", 10)
        else:
            assert program == remote.STATUS
            result = response
        return 0, json.dumps(result), ""

    def upload(server, directory, local_paths, timeout):
        assert server == profile and directory.startswith(profile.remote_work_root + "/ssh_")
        assert json.loads(local_paths["task.json"].read_bytes())["parameters"]["threads"] == 2
        assert "run_analysis.py" in local_paths and "inputs/families.tsv" in local_paths

    monkeypatch.setattr(remote.ssh, "run_ssh_command", send)
    monkeypatch.setattr(remote.ssh, "upload_bundle", upload)
    result = manager.start(req, settings, {"families.tsv": b"x", "time.nwk": b"y"})
    key = result["id"]
    assert result["status"] == "unknown" and calls == [remote.PROBE, remote.CREATE, remote.LAUNCH]
    assert jobs.history(manager.root)[0]["status"] == "unknown"
    resumed = remote.RemoteJobs(tmp_path, store)
    profile.host = "different.invalid"
    with pytest.raises(ValueError, match="profile changed"):
        resumed.inspect(key)
    assert len(calls) == 3
    profile.host = "example.invalid"
    assert resumed.inspect(key)["status"] == "running"
    response.update(status="completed", bytes=4)
    with pytest.raises(ValueError, match="digest"):
        resumed.inspect(key)
    response.update(sha256=remote.digest(b"1234"))
    assert resumed.inspect(key)["status"] == "completed"
    assert jobs.history(manager.root)[0]["status"] == "completed"
    file = manager.root / key / "results.zip"
    file.write_bytes(b"4321")
    with pytest.raises(ValueError, match="digest"):
        resumed.output(key)
    file.write_bytes(b"1234")
    assert resumed.output(key) == file and calls.count(remote.LAUNCH) == 1
    assert calls.count(remote.STATUS) == 3  # subsequent local reads require no network


def test_local_reopen_and_tamper(tmp_path, monkeypatch):
    manager = jobs.LocalJobs(tmp_path)
    key = "evo_20261214_102030_0123456789"
    folder = manager.root / key
    folder.mkdir(parents=True)
    (folder / "task.json").write_text('{"engine":"wgdi"}')
    pulse = folder / "heartbeat"
    pulse.touch()
    assert manager.inspect(key)["status"] == jobs.history(manager.root)[0]["status"] == "running"
    assert manager.inspect(key, True)["status"] == "cancelling"
    # FAT-family volumes can round os.utime up to the next even second.
    # Check the precise boundary against the *stored* mtime, then real wall time.
    stamp = pulse.stat().st_mtime
    with monkeypatch.context() as context:
        context.setattr(jobs, "time", SimpleNamespace(time=lambda: stamp + STALE_SECONDS))
        assert manager.inspect(key)["status"] == "cancelling"
        context.setattr(jobs, "time", SimpleNamespace(time=lambda: stamp + STALE_SECONDS + 0.01))
        assert manager.inspect(key)["status"] == "unknown"
    stale = time.time() - STALE_SECONDS - 5
    os.utime(pulse, (stale, stale))
    assert manager.inspect(key)["status"] == "unknown"
    (folder / "terminal.json").write_text(
        json.dumps({"status": "completed", "bytes": 2, "sha256": remote.digest(b"ab")})
    )
    (folder / "results.zip").write_bytes(b"ba")
    with pytest.raises(ValueError, match="digest"):
        manager.output(key)
    with pytest.raises(ValueError):
        manager.inspect("evo_../" + key)


@pytest.mark.parametrize("when", ["create", "upload", "launch"])
def test_prelaunch_failures_have_a_local_receipt_and_do_not_retry(tmp_path, monkeypatch, profile, when):
    store = SimpleNamespace(get=lambda _: profile)
    req = remote.Submission(profile_id=profile.id, task=jobs.Task(engine="cafe"))
    settings = {"engine": "cafe", "parameters": options({"engine": "cafe"})[1]}
    steps = []

    def call(server, cmd, timeout=35):
        program = shlex.split(cmd)[3]
        steps.append(program)
        if program == remote.PROBE:
            return {"tools": {"cafe5": True}, "python": [3, 10], "cpus": 4, "load": 0}
        if program == remote.CREATE and when == "create":
            raise ValueError("No folder")
        return {}

    def upload(*a, **kw):
        if when == "upload":
            raise RuntimeError("No upload")

    monkeypatch.setattr(remote, "call", call)
    monkeypatch.setattr(remote.ssh, "upload_bundle", upload)
    m = remote.RemoteJobs(tmp_path, store)
    inputs = {"families.tsv": b"x", "time.nwk": b"y"}
    if when == "launch":
        assert m.start(req, settings, inputs)["status"] == "unknown"
        assert steps.count(remote.LAUNCH) == 1
        assert jobs.history(m.root)[0]["status"] == "unknown"
    else:
        with pytest.raises(ValueError, match="Staging failed before launch"):
            m.start(req, settings, inputs)
        saved = jobs.history(m.root)[0]
        assert saved["status"] == "failed"
        n = len(steps)
        j = remote.RemoteJobs(tmp_path, store).inspect(saved["id"])
        assert j["status"] == "failed" and "before launch" in j["log"] and j["ssh"]
        assert remote.LAUNCH not in steps and len(steps) == n


def test_local_restarts_honor_heartbeat_and_require_terminal_receipt(tmp_path, monkeypatch):
    monkeypatch.setattr(jobs, "_runtime", lambda: (["unused"], {}))
    calls = []

    def worker(*args, **kwargs):
        calls.append(kwargs["cwd"])
        return SimpleNamespace(poll=lambda: 0)

    monkeypatch.setattr(jobs.subprocess, "Popen", worker)
    cfg = {"engine": "cafe", "parameters": options({"engine": "cafe"})[1]}
    m = jobs.LocalJobs(tmp_path)
    key = m.start(cfg, {})
    folder = m.root / key
    (folder / "results.zip").write_bytes(b"partial")
    assert m.inspect(key)["status"] == "unknown"
    (folder / "heartbeat").touch()
    resumed = jobs.LocalJobs(tmp_path)
    with pytest.raises(ValueError, match="Active local analysis"):
        resumed.start(cfg, {})
    assert len(calls) == 1
    assert resumed.inspect(key, True)["status"] == "cancelling"
    with pytest.raises(ValueError, match="Active local analysis"):
        resumed.start(cfg, {})
    jobs.write_terminal(folder, dict(status="cancelled", elapsed=573))
    assert m.inspect(key) == resumed.inspect(key)
    assert m.inspect(key)["elapsed"] == 573
    other = resumed.start(cfg, {})
    assert other != key and len(calls) == 2
    jobs.write_terminal(m.root / other, dict(status="failed", elapsed=7, error="Missing external executable."))
    assert m.inspect(other) == resumed.inspect(other)
    assert "Missing external executable." in m.inspect(other)["log"]
    assert other not in resumed.runs


def test_local_spawn_failure_survives_restart(tmp_path, monkeypatch):
    monkeypatch.setattr(jobs, "_runtime", lambda: (["unused"], {}))

    def fail(*args, **kwargs):
        raise FileNotFoundError("unavailable")

    monkeypatch.setattr(jobs.subprocess, "Popen", fail)
    m = jobs.LocalJobs(tmp_path)
    with pytest.raises(ValueError, match="Local worker did not start"):
        m.start({"engine": "cafe", "parameters": options({"engine": "cafe"})[1]}, {})
    h = jobs.history(m.root)
    assert len(h) == 1 and h[0]["status"] == "failed"
    assert "did not start" in jobs.LocalJobs(tmp_path).inspect(h[0]["id"])["log"]
