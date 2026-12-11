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


def test_external_browser_report_link_query_token_scoped_to_files_only(tmp_path: Path) -> None:
    app = create_app(data_dir=tmp_path / "appdata", api_token="tok-report-999")
    jm = app.state.job_manager
    client = TestClient(app)

    from phytoflow.core.models import JobConfig, JobState

    job_dir = tmp_path / "appdata" / "jobs" / "job_rep_test"
    res_dir = job_dir / "results"
    res_dir.mkdir(parents=True)
    rep = res_dir / "report.html"
    rep.write_text("<html><body>PhytoFlow Report OK</body></html>", encoding="utf-8")

    st = JobState(
        job_id="job_rep_test",
        status="completed",
        config=JobConfig(job_name="rep", plugin_id="plant-rnaseq", execution_mode="local", input_type="demo"),
        local_work_dir=str(job_dir),
        outputs={"report_html": str(rep)},
    )
    jm._jobs[st.job_id] = st

    # External browser opening report without cookie MUST succeed with valid ?token=
    ok_res = client.get("/api/jobs/job_rep_test/file/report_html?token=tok-report-999")
    assert ok_res.status_code == 200
    assert "PhytoFlow Report OK" in ok_res.text
    assert ok_res.headers.get("referrer-policy") == "no-referrer"

    # Wrong or missing ?token= is rejected
    assert client.get("/api/jobs/job_rep_test/file/report_html").status_code == 401
    assert client.get("/api/jobs/job_rep_test/file/report_html?token=wrong").status_code == 401

    # Query token MUST NOT bypass header auth on privileged endpoints
    assert client.get("/api/jobs?token=tok-report-999").status_code == 401

