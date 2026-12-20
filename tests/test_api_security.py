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

    # External browser opening report without cookie MUST succeed ONLY with derived read-only file_token
    ftok = app.state.file_token
    assert ftok and ftok != "tok-report-999"
    ok_res = client.get(f"/api/jobs/job_rep_test/file/report_html?token={ftok}")
    assert ok_res.status_code == 200
    assert "PhytoFlow Report OK" in ok_res.text
    assert ok_res.headers.get("referrer-policy") == "no-referrer"
    assert "sandbox" in (ok_res.headers.get("content-security-policy") or "")

    # Master api_token in ?token= query string MUST be rejected (prevents master token leakage in URLs!)
    assert client.get("/api/jobs/job_rep_test/file/report_html?token=tok-report-999").status_code == 401

    # Wrong or missing ?token= is rejected
    assert client.get("/api/jobs/job_rep_test/file/report_html").status_code == 401
    assert client.get("/api/jobs/job_rep_test/file/report_html?token=wrong").status_code == 401

    # Neither master token nor file_token in query string may bypass header auth on privileged endpoints
    assert client.get("/api/jobs?token=tok-report-999").status_code == 401
    assert client.get(f"/api/jobs?token={ftok}").status_code == 401

    # Root HTML must carry Cache-Control: no-store
    root_res = client.get("/")
    assert root_res.headers.get("cache-control") == "no-store"


def test_deg_preview_search_sort_pagination_and_open_folder(tmp_path: Path) -> None:
    app = create_app(data_dir=tmp_path / "appdata")
    jm = app.state.job_manager
    client = TestClient(app)

    from phytoflow.core.models import JobConfig, JobState

    job_dir = tmp_path / "appdata" / "jobs" / "job_deg_exp"
    res_dir = job_dir / "results"
    res_dir.mkdir(parents=True)
    (res_dir / "deg_results.tsv").write_text(
        "gene_id\tbaseMean\tlog2FoldChange\tpvalue\tpadj\n"
        "AT5G45890_SAG12\t1200\t14.41\t1e-25\t1e-22\n"
        "AT5G13080_WRKY75\t800\t7.91\t1e-17\t1e-14\n"
        "AT1G67090_RBCS1A\t5000\t-4.96\t1e-29\t1e-26\n"
        "AT4G23810_WRKY53\t300\t0.32\t\t\n",
        encoding="utf-8",
    )
    st = JobState(
        job_id="job_deg_exp",
        status="completed",
        config=JobConfig(job_name="deg_exp", plugin_id="plant-rnaseq", execution_mode="local", input_type="demo"),
        local_work_dir=str(job_dir),
    )
    jm._jobs[st.job_id] = st

    # Search + sig filter + abs_lfc desc sort
    r = client.get("/api/jobs/job_deg_exp/deg-preview?only_sig=true&sort_by=abs_lfc&sort_dir=desc&page=1&page_size=2")
    assert r.status_code == 200
    data = r.json()
    assert data["total_all"] == 4
    assert data["total"] == 3
    assert len(data["rows"]) == 2
    assert data["rows"][0]["gene_id"] == "AT5G45890_SAG12"

    r_q = client.get("/api/jobs/job_deg_exp/deg-preview?q=wrky")
    assert r_q.status_code == 200 and r_q.json()["total"] == 2

    r_open = client.post("/api/jobs/job_deg_exp/open-folder")
    assert r_open.status_code == 200
    assert r_open.json()["path"].endswith("results")


def test_frontend_dom_ids_and_i18n_keys_consistent() -> None:
    import re

    root = Path(__file__).resolve().parent.parent / "frontend"
    html_txt = (root / "index.html").read_text(encoding="utf-8")
    js_txt = (root / "app.js").read_text(encoding="utf-8")
    bc_txt = (root / "biocharts.js").read_text(encoding="utf-8")

    html_ids = set(re.findall(r'id="([^"]+)"', html_txt))
    js_ids = set(re.findall(r'\$\("([^"]+)"\)', js_txt + "\n" + bc_txt))
    assert not (js_ids - html_ids), f"JS references missing HTML IDs: {sorted(js_ids - html_ids)}"

    # Verify every data-i18n / data-i18n-placeholder / data-i18n-title key exists in BOTH zh & en
    i18n_keys = set(re.findall(r'data-i18n(?:-[a-z]+)?="([^"]+)"', html_txt))
    zh_block = js_txt.split("zh: {", 1)[1].split("  en: {", 1)[0]
    en_block = js_txt.split("  en: {", 1)[1].split("const state", 1)[0]
    zh_keys = set(re.findall(r'^\s*([a-zA-Z0-9_]+)\s*:', zh_block, flags=re.M))
    en_keys = set(re.findall(r'^\s*([a-zA-Z0-9_]+)\s*:', en_block, flags=re.M))
    assert not (i18n_keys - zh_keys), f"Missing zh i18n keys: {sorted(i18n_keys - zh_keys)}"
    assert not (i18n_keys - en_keys), f"Missing en i18n keys: {sorted(i18n_keys - en_keys)}"



