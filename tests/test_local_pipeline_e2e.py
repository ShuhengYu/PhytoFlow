"""End-to-end test of PhytoFlow local RNA-seq pipeline, interactive plot studio, and FastAPI endpoints."""

from __future__ import annotations

import csv
import time
from pathlib import Path

from fastapi.testclient import TestClient

from phytoflow.api.app import create_app


def assert_term_counts(job):
    path = Path(job["outputs"]["enrichment_results"])
    with Path(str(path) + ".all.tsv").open(encoding="utf8", newline="") as f:
        all_rows = list(csv.DictReader(f, delimiter="\t"))
    metrics = job["summary_metrics"]
    assert metrics["enrichment_tested_terms"] == len(all_rows)
    assert metrics["enrichment_hit_terms"] == sum(int(r["count"]) > 0 for r in all_rows)
    assert metrics["enriched_terms_fdr05"] == sum(
        float(r["padj"]) < 0.05 for r in all_rows
    )
    html = Path(job["outputs"]["report_html"]).read_text("utf8")
    assert f"参与检验 {len(all_rows)} 项" in html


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

    # Historical synthetic input is a unit-test fixture, never a runtime option.
    from legacy_inputs import generate_synthetic_brassicaceae_demo
    files = generate_synthetic_brassicaceae_demo(tmp_path / "fixture")
    assert not client.post("/api/preflight", json={"mode":"local", "input_type":"demo"}).json()["ok"]
    assert client.post("/api/jobs", json={"job_name":"retired", "input_type":"demo"}).status_code == 422
    assert client.post("/api/demo/generate").status_code == 410
    config = {k:files[k] for k in ("counts_matrix","sample_sheet","annotation_table")}
    config.update(input_type="matrix",control_group="Control",treatment_group="Treatment")
    pf = client.post("/api/preflight",json={**config,"mode":"local"}).json()
    assert pf["ok"] is True, pf
    job = client.post("/api/jobs",json={**config, "job_name":"E2E_Matrix_Fixture",
                                      "execution_mode":"local","threads":2}).json()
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
    assert_term_counts(final)

    # Verify files served safely
    assert client.get(f"/api/jobs/{job_id}/file/report_html").status_code == 200
    assert client.get(f"/api/jobs/{job_id}/file/volcano_svg").status_code == 200
    assert (
        client.get(f"/api/jobs/{job_id}/file/reproducibility_bundle").status_code == 200
    )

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
    assert_term_counts(changed)
    view = changed["summary_metrics"]["view_thresholds"]
    assert view == {"log2fc_threshold": 1.5, "padj_threshold": 0.01}
    assert changed["config"] == final["config"]
    path = f"/api/jobs/{job_id}/deg-preview?only_sig=true"
    active = client.get(path).json()
    assert active["total"] == sum(
        changed["summary_metrics"][k] for k in ("up_genes", "down_genes")
    )
    assert client.get(path + "&lfc_min=1.5&padj_max=0.01").json() == active
    assert (
        client.get(path + "&lfc_min=1&padj_max=0.05").json()["total"]
        == metrics["up_genes"] + metrics["down_genes"]
    )
    first = Path(changed["outputs"]["enrichment_results"])
    assert first != original and first.is_file() and original.read_bytes() == old
    reset = client.post(
        f"/api/jobs/{job_id}/replot",
        json={"log2fc_threshold": 1, "padj_threshold": 0.05},
    )
    assert reset.status_code == 200
    restored = client.get(f"/api/jobs/{job_id}").json()
    assert_term_counts(restored)
    assert restored["summary_metrics"]["view_thresholds"] == {
        "log2fc_threshold": 1.0,
        "padj_threshold": 0.05,
    }
    assert (
        client.get(path).json()["total"] == metrics["up_genes"] + metrics["down_genes"]
    )
    current = Path(restored["outputs"]["enrichment_results"])
    assert current != first and current.read_bytes() == old
    assert original.read_bytes() == old and first.exists()
    assert client.get(f"/api/jobs/{job_id}/file/report_html").status_code == 200
