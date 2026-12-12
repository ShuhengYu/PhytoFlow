"""End-to-end test of PhytoFlow local RNA-seq pipeline, interactive plot studio, and FastAPI endpoints."""

from __future__ import annotations

import time
from pathlib import Path

from fastapi.testclient import TestClient

from phytoflow.api.app import create_app


def test_local_demo_pipeline_and_interactive_replot_e2e(tmp_path: Path) -> None:
    app = create_app(data_dir=tmp_path)
    client = TestClient(app)

    # Health, static frontend assets & plugins check
    assert client.get("/api/health").status_code == 200
    assert client.get("/").status_code == 200
    assert client.get("/static/styles.css").status_code == 200
    assert client.get("/static/app.js").status_code == 200
    plugins = client.get("/api/plugins").json()
    assert any(p["id"] == "plant-rnaseq" for p in plugins)

    # Pre-flight on built-in demo
    pf = client.post("/api/preflight", json={"mode": "local", "input_type": "demo"}).json()
    assert pf["ok"] is True

    # Submit built-in Brassicaceae demo job
    job = client.post(
        "/api/jobs",
        json={
            "job_name": "E2E_Brassicaceae_Demo",
            "execution_mode": "local",
            "input_type": "demo",
            "threads": 2,
        },
    ).json()
    job_id = job["job_id"]

    # Poll until completed (should finish within ~5-10 seconds)
    final = None
    for _ in range(60):
        final = client.get(f"/api/jobs/{job_id}").json()
        if final["status"] in ("completed", "failed"):
            break
        time.sleep(0.3)

    assert final is not None
    assert final["status"] == "completed", f"Job failed: {final.get('error')}"
    metrics = final["summary_metrics"]
    assert metrics["total_genes"] == 80
    assert metrics["num_samples"] == 6
    assert metrics["up_genes"] >= 10
    assert metrics["down_genes"] >= 8
    assert metrics["enriched_terms_fdr05"] >= 2

    # Verify files served safely
    assert client.get(f"/api/jobs/{job_id}/file/report_html").status_code == 200
    assert client.get(f"/api/jobs/{job_id}/file/volcano_svg").status_code == 200
    assert client.get(f"/api/jobs/{job_id}/file/reproducibility_bundle").status_code == 200

    # Verify interactive plot studio re-rendering without re-running upstream
    original = Path(final["outputs"]["enrichment_results"])
    old = original.read_bytes()
    replot_resp = client.post(
        f"/api/jobs/{job_id}/replot",
        json={
            "log2fc_threshold": 1.5,
            "padj_threshold": 0.01,
            "palette": "plant_green",
            "highlight_genes": ["BraA0001_GSL_01"],
            "top_n_heatmap": 20,
        },
    )
    assert replot_resp.status_code == 200
    assert Path(replot_resp.json()["report_html"]).exists()
    changed = client.get(f"/api/jobs/{job_id}").json()
    first = Path(changed["outputs"]["enrichment_results"])
    assert first != original and first.is_file() and original.read_bytes() == old
    reset = client.post(f"/api/jobs/{job_id}/replot", json={"log2fc_threshold": 1, "padj_threshold": 0.05})
    assert reset.status_code == 200
    restored = client.get(f"/api/jobs/{job_id}").json()
    current = Path(restored["outputs"]["enrichment_results"])
    assert current != first and current.read_bytes() == old
    assert original.read_bytes() == old and first.exists()
    assert client.get(f"/api/jobs/{job_id}/file/report_html").status_code == 200
