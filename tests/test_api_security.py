"""Tests for Desktop Loopback API authentication, Host header guard, and workspace path containment."""

from __future__ import annotations

from pathlib import Path

from fastapi.testclient import TestClient

from phytoflow.api.app import create_app


def test_loopback_session_token_protects_api_and_injects_meta(tmp_path: Path) -> None:
    app = create_app(data_dir=tmp_path, api_token="test-secret-token-123")
    client = TestClient(app)

    # /api/health remains accessible for readiness probes
    assert client.get("/api/health").status_code == 200

    # Privileged API rejects missing or wrong token
    assert client.get("/api/jobs").status_code == 401
    assert client.get("/api/jobs", headers={"X-PhytoFlow-Token": "wrong"}).status_code == 401

    # Valid token succeeds
    assert client.get("/api/jobs", headers={"X-PhytoFlow-Token": "test-secret-token-123"}).status_code == 200

    # Root HTML injects meta tag and sets SameSite=Strict HttpOnly cookie
    root = client.get("/")
    assert root.status_code == 200
    assert 'name="phytoflow-token" content="test-secret-token-123"' in root.text
    assert root.cookies.get("phytoflow_token") == "test-secret-token-123"


def test_trusted_host_blocks_dns_rebinding(tmp_path: Path) -> None:
    app = create_app(data_dir=tmp_path, api_token="tok")
    client = TestClient(app)
    res = client.get("/api/health", headers={"Host": "evil.attacker.example"})
    assert res.status_code == 400


def test_workspace_file_containment_blocks_escape(tmp_path: Path) -> None:
    outside = tmp_path / "outside_secret.txt"
    outside.write_text("secret", encoding="utf-8")

    app = create_app(data_dir=tmp_path / "appdata")
    jm = app.state.job_manager
    client = TestClient(app)

    # Create a minimal job state pointing output outside workspace
    from phytoflow.core.models import JobConfig, JobState

    job_dir = tmp_path / "appdata" / "jobs" / "job_escape_test"
    job_dir.mkdir(parents=True)
    st = JobState(
        job_id="job_escape_test",
        status="completed",
        config=JobConfig(job_name="escape", plugin_id="plant-rnaseq", execution_mode="local", input_type="demo"),
        local_work_dir=str(job_dir),
        outputs={"evil": str(outside)},
    )
    jm._jobs[st.job_id] = st

    res = client.get("/api/jobs/job_escape_test/file/evil")
    assert res.status_code == 403
