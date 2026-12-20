"""Tests for Remote SSH thread guardrails, quoting safety, and state polling."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import pytest

from phytoflow.config import ServerProfile
from phytoflow.core.remote_ssh import (
    cancel_remote_job,
    compute_safe_threads,
    download_directory,
    poll_remote_job,
    upload_path,
)


def test_shared_server_thread_guardrail() -> None:
    profile = ServerProfile(
        id="example-cluster",
        name="Shared Lab Server",
        host="example.invalid",
        user="example_user",
        max_threads=8,
        load_guard_ratio=0.90,
    )
    # Normal load -> respects max_threads cap
    assert (
        compute_safe_threads(requested=32, profile=profile, cpu_count=128, load_1m=20.0)
        == 8
    )
    assert (
        compute_safe_threads(requested=6, profile=profile, cpu_count=128, load_1m=20.0)
        == 6
    )
    # High shared load (load=135 on 128 cores) -> throttles down to <= 4
    assert (
        compute_safe_threads(
            requested=16, profile=profile, cpu_count=128, load_1m=135.0
        )
        == 4
    )
    assert (
        compute_safe_threads(requested=2, profile=profile, cpu_count=128, load_1m=135.0)
        == 2
    )


def test_poll_remote_job_parses_sections_cleanly() -> None:
    profile = ServerProfile(
        id="example-cluster",
        name="Shared Lab Server",
        host="example.invalid",
        user="example_user",
    )
    fake_stdout = '__PID__\nALIVE\n\n__STATE__\n{"status": "running", "progress_pct": 46}\n__LOG__\n[qc] ok\n'
    with patch(
        "phytoflow.core.remote_ssh.run_ssh_command", return_value=(0, fake_stdout, "")
    ):
        res = poll_remote_job(profile, "/work/jobs/j1", 12345)
    assert res["ok"] is True
    assert res["alive"] is True
    assert res["state"]["status"] == "running"
    assert res["state"]["progress_pct"] == 46
    assert "[qc] ok" in res["log_tail"]


def test_download_directory_rejects_unsafe_remote_paths(tmp_path: Path) -> None:
    profile = ServerProfile(
        id="example-cluster",
        name="Shared Lab Server",
        host="example.invalid",
        user="example_user",
    )
    sentinel = tmp_path / "keep_me.txt"
    sentinel.write_text("safe", encoding="utf-8")
    for bad in ("/", ".", "..", ""):
        with pytest.raises(ValueError):
            download_directory(profile, bad, tmp_path)
    assert sentinel.exists()


def test_upload_path_rejects_root_and_cancel_honors_exit_code(tmp_path: Path) -> None:
    profile = ServerProfile(
        id="example-cluster",
        name="Shared Lab Server",
        host="example.invalid",
        user="example_user",
    )
    with pytest.raises(ValueError):
        upload_path(profile, tmp_path, "/", recursive=True)
    with patch(
        "phytoflow.core.remote_ssh.run_ssh_command",
        return_value=(1, "", "No such process"),
    ):
        assert cancel_remote_job(profile, 999999) is False
    with patch("phytoflow.core.remote_ssh.run_ssh_command", return_value=(0, "", "")):
        assert cancel_remote_job(profile, 12345) is True
