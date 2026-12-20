"""Unit, API, security and rendering tests for the PhytoFlow BioChart gallery."""

from __future__ import annotations

import base64
import io
import subprocess
import sys
import zipfile
from pathlib import Path

import openpyxl
import pytest
from fastapi.testclient import TestClient

from phytoflow.api.app import create_app
from phytoflow.charts import CHART_SPECS
from phytoflow.charts.engine import reproduce_from_bundle
from phytoflow.charts.io_parser import MAX_UPLOAD_BYTES, parse_uploaded_payload
from phytoflow.core.models import JobConfig, JobState


def test_biochart_catalog_has_all_charts_and_thumbnails(tmp_path: Path) -> None:
    app = create_app(data_dir=tmp_path)
    client = TestClient(app)
    res = client.get("/api/charts/catalog")
    assert res.status_code == 200
    data = res.json()
    assert data["total"] == 60
    assert len({c["id"] for c in data["charts"]}) == 60
    cats = {c["id"]: c["count"] for c in data["categories"]}
    assert cats == {"01": 16, "02": 9, "03": 7, "04": 7, "05": 12, "06": 9}
    assert data["all_charts"]["count"] == sum(cats.values()) == data["total"]
    pairs = [(name, group["id"]) for group in data["categories"] for name in group["chart_ids"]]
    assert len(pairs) == len(set(k for k, _ in pairs)) == data["total"]
    assert dict(pairs) == {ch["id"]: ch["category"] for ch in data["charts"]}
    from phytoflow.charts.engine import ALL_RENDERERS
    assert set(ALL_RENDERERS) == dict(pairs).keys()
    assert all(group["label_zh"] and group["label_en"] for group in data["categories"])
    for ch in data["charts"]:
        assert "<svg " in ch["thumbnail_svg"]
        assert ch["name_zh"] and ch["name_en"]


@pytest.mark.parametrize("chart_id", [spec.id for spec in CHART_SPECS])
def test_all_charts_demo_render_and_exports(tmp_path: Path, chart_id: str) -> None:
    app = create_app(data_dir=tmp_path)
    client = TestClient(app)

    # Load plant demo
    ds_res = client.post(f"/api/charts/demo/{chart_id}")
    assert ds_res.status_code == 200, ds_res.text
    ds = ds_res.json()
    assert ds["rows"] >= 3 and ds["cols"] >= 2

    # Render PNG + SVG + PDF + reproducible ZIP bundle
    ren_res = client.post(
        "/api/charts/render",
        json={
            "chart_id": chart_id,
            "dataset_id": ds["dataset_id"],
            "mapping": ds["suggested_mapping"],
            "options": {"dpi": 120, "palette": "nature"},
        },
    )
    assert ren_res.status_code == 200, ren_res.text
    ren = ren_res.json()

    png_r = client.get(ren["files"]["png"])
    svg_r = client.get(ren["files"]["svg"])
    pdf_r = client.get(ren["files"]["pdf"])
    zip_r = client.get(ren["files"]["zip"])

    assert png_r.status_code == 200 and png_r.content.startswith(b"\x89PNG")
    assert svg_r.status_code == 200 and b"<svg" in svg_r.content
    # Every built-in demo should be reusable in a portable plate.
    from phytoflow.research.figure_svg import static_svg
    figure = static_svg(svg_r.content.decode("utf-8"))
    assert static_svg(figure.xml().decode()).xml() == figure.xml()
    assert pdf_r.status_code == 200 and pdf_r.content.startswith(b"%PDF-")
    assert zip_r.status_code == 200
    with zipfile.ZipFile(io.BytesIO(zip_r.content)) as zf:
        names = set(zf.namelist())
        assert {"recipe.json", "input_data.tsv", "reproduce_chart.py", "requirements.txt",
                "README.txt", "runtime/LICENSE", "runtime/phytoflow/charts/engine.py"}.issubset(names)

    reopened = client.post("/api/charts/reopen", content=zip_r.content)
    assert reopened.status_code == 200, reopened.text
    payload = reopened.json()
    assert payload["chart_id"] == chart_id
    assert payload["original"]["input_sha256"] == ren["input_sha256"]
    assert payload["original"]["plot_data_sha256"] == ren["plot_data_sha256"]
    assert payload["dataset"]["rows"] == ds["rows"]
    assert payload["dataset"]["source_meta"]["demo"] is True


def test_io_parser_bom_gb18030_xlsx_and_gene_id_preservation() -> None:
    # 1. UTF-8 BOM + gene IDs that Excel/pandas often mangles (MARCH1, 00123)
    raw_bom = "\ufeffgene_id,log2FC,padj\nMARCH1,2.45,0.001\n00123,-1.85,0.004\nAT5G45890,9.12,1e-20\n".encode("utf-8")
    tbl = parse_uploaded_payload(filename="bom.csv", content_b64=base64.b64encode(raw_bom).decode("ascii"))
    assert tbl.encoding == "utf-8-sig"
    assert tbl.df["gene_id"].tolist() == ["MARCH1", "00123", "AT5G45890"]

    # 2. GB18030 Chinese CSV exported by Windows Excel
    raw_gb = "基因名,分组,表达量\n拟南芥WRKY75,衰老组,148.5\n拟南芥RBCS1A,对照组,185.0\n".encode("gb18030")
    tbl_gb = parse_uploaded_payload(filename="cn.csv", content_b64=base64.b64encode(raw_gb).decode("ascii"))
    assert tbl_gb.encoding == "gb18030"
    assert tbl_gb.df.iloc[0, 0] == "拟南芥WRKY75"

    # 3. Multi-sheet .xlsx workbook streamed via openpyxl read_only=True
    wb = openpyxl.Workbook()
    ws1 = wb.active
    ws1.title = "Metadata"
    ws1.append(["Key", "Val"])
    ws1.append(["Species", "Arabidopsis"])
    ws2 = wb.create_sheet("DEGs")
    ws2.append(["gene_id", "log2FoldChange", "padj"])
    ws2.append(["00042", 3.5, 0.0001])
    ws2.append(["SAG12", 12.1, 1e-25])
    buf = io.BytesIO()
    wb.save(buf)
    wb.close()
    b64_xlsx = base64.b64encode(buf.getvalue()).decode("ascii")

    tbl_x = parse_uploaded_payload(filename="deg.xlsx", content_b64=b64_xlsx, sheet_name="DEGs")
    assert tbl_x.sheet_name == "DEGs"
    assert tbl_x.available_sheets == ["Metadata", "DEGs"]
    assert tbl_x.df["gene_id"].tolist() == ["00042", "SAG12"]

    # 4. Upload byte ceiling guardrail
    oversized = "a" * (int(MAX_UPLOAD_BYTES * 1.5))
    with pytest.raises(ValueError, match="safety limit"):
        parse_uploaded_payload(filename="huge.csv", content_b64=oversized)


def test_biochart_job_import_security_csp_and_reproduce(tmp_path: Path) -> None:
    app = create_app(data_dir=tmp_path / "appdata", api_token="tok-biochart-777")
    jm = app.state.job_manager
    client = TestClient(app)
    hdr = {"X-PhytoFlow-Token": "tok-biochart-777"}

    # Seed a completed RNA-seq job with deg_results.tsv
    job_dir = tmp_path / "appdata" / "jobs" / "job_rna_bc"
    res_dir = job_dir / "results"
    res_dir.mkdir(parents=True)
    (res_dir / "deg_results.tsv").write_text(
        "gene_id\tbaseMean\tlog2FoldChange\tpadj\n"
        "SAG12\t4800\t14.41\t1.7e-22\n"
        "WRKY75\t1900\t7.91\t9.8e-15\n"
        "RBCS1A\t9200\t-4.96\t9.8e-27\n"
        "ACT2\t3100\t0.12\t0.81\n",
        encoding="utf-8",
    )
    st = JobState(
        job_id="job_rna_bc",
        status="completed",
        config=JobConfig(job_name="PRJNA_Test", plugin_id="plant-rnaseq", execution_mode="local", input_type="demo"),
        local_work_dir=str(job_dir),
    )
    jm._jobs[st.job_id] = st

    # Auth required on /api/charts/*
    assert client.get("/api/charts/catalog").status_code == 401
    assert client.get("/api/charts/catalog", headers=hdr).status_code == 200

    # List job artifacts
    arts = client.get("/api/charts/job-artifacts", headers=hdr)
    assert arts.status_code == 200
    assert arts.json()[0]["job_id"] == "job_rna_bc"

    # Path traversal blocked
    evil = client.post(
        "/api/charts/import-job",
        headers=hdr,
        json={"job_id": "job_rna_bc", "artifact_name": "../secret.tsv", "chart_id": "volcano_plot"},
    )
    assert evil.status_code == 403

    # Valid import + render volcano plot
    imp = client.post(
        "/api/charts/import-job",
        headers=hdr,
        json={"job_id": "job_rna_bc", "artifact_name": "deg_results.tsv", "chart_id": "volcano_plot"},
    )
    assert imp.status_code == 200
    ds = imp.json()
    assert ds["source_kind"] == "job"

    ren = client.post(
        "/api/charts/render",
        headers=hdr,
        json={
            "chart_id": "volcano_plot",
            "dataset_id": ds["dataset_id"],
            "mapping": ds["suggested_mapping"],
            "options": {"pin_genes": "SAG12,WRKY75", "dpi": 120},
        },
    )
    assert ren.status_code == 200
    rdata = ren.json()
    assert rdata["stats"]["n_up"] == 2 and rdata["stats"]["n_down"] == 1

    # SVG served via /file/ enforces CSP sandbox + no-referrer + rejects missing or master ?token=
    ftok = app.state.file_token
    svg_url = rdata["files"]["svg"]
    assert client.get(svg_url).status_code == 401
    assert client.get(f"{svg_url}?token=tok-biochart-777").status_code == 401
    svg_res = client.get(f"{svg_url}?token={ftok}")
    assert svg_res.status_code == 200
    assert "sandbox" in (svg_res.headers.get("content-security-policy") or "")
    assert svg_res.headers.get("referrer-policy") == "no-referrer"

    # Template download works with derived read-only ?token=
    tpl = client.get(f"/api/charts/file/template/volcano_plot?token={ftok}")
    assert tpl.status_code == 200 and b"gene_id" in tpl.content

    # Reproducible ZIP bundle actually reproduces the figure cleanly
    zip_res = client.get(f"{rdata['files']['zip']}?token={ftok}")
    assert zip_res.status_code == 200
    repro_dir = tmp_path / "重绘 example 🌱"
    with zipfile.ZipFile(io.BytesIO(zip_res.content)) as zf:
        zf.extractall(repro_dir)
    import json

    recipe = json.loads((repro_dir / "recipe.json").read_text(encoding="utf-8"))
    out = reproduce_from_bundle(repro_dir / "input_data.tsv", recipe, repro_dir / "out")
    assert Path(out["svg"]).exists() and Path(out["pdf"]).exists() and Path(out["png"]).exists()
    replay = subprocess.run([sys.executable, "-I", "-X", "utf8=0", str(repro_dir / "reproduce_chart.py")],
                            cwd=tmp_path, check=True, timeout=120, stdout=subprocess.PIPE)
    assert b"reproduced/" in replay.stdout
    assert recipe["table_shape"] and "import_warnings" in recipe
    data = repro_dir / "input_data.tsv"
    assert data.read_bytes()==(repro_dir / "reproduced" / data.name).read_bytes()
    data.write_bytes(data.read_bytes()+b"\n")
    with pytest.raises(ValueError, match="input_data.tsv has changed"):
        reproduce_from_bundle(data, recipe, repro_dir / "out")
    for ext in ("svg", "pdf", "png"):
        assert (repro_dir / "reproduced" / ("volcano_plot." + ext)).stat().st_size > 0


def test_heatmap_sample_boundaries_and_missing_calls():
    import numpy as np
    import pandas as pd
    from phytoflow.charts import CHART_SPEC_MAP, auto_map_columns
    from phytoflow.charts.io_parser import ParsedTable
    from phytoflow.charts.renderers_advanced import render_cluster_heatmap, render_corr_heatmap

    df = pd.DataFrame({"gene": ["a", "b", "c"], **{f"S{n}": [1, 2, 3] for n in range(81)}})
    src = ParsedTable(df, "test.tsv", "utf8", "\t")
    cols = auto_map_columns(CHART_SPEC_MAP["cluster_heatmap"], src)
    assert len(cols["values"]) == 81
    with pytest.raises(ValueError, match="80"):
        render_cluster_heatmap(df, cols, {})
    with pytest.raises(ValueError, match="35"):
        render_corr_heatmap(df, {}, {})
    limited = {"row_id": "gene", "values": ["S0", "S1"]}
    for missing in ["NA", "", float("nan"), np.inf]:
        with pytest.raises(ValueError, match="invalid values"):
            render_cluster_heatmap(df.assign(S0=[1, 2, missing]), limited, {})
    with pytest.raises(ValueError, match="nonnegative"):
        render_cluster_heatmap(df.assign(S1=[1, -2, 3]), limited, {"preset": "log2_zscore"})


def test_correlation_heatmap_adjustment_excludes_constants_and_diagonal():
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
    from scipy import stats
    from phytoflow.charts.renderers_advanced import render_corr_heatmap
    from phytoflow.charts.style import pval_to_stars

    df = pd.DataFrame({
        "a": [1, 2, 3, 4, 5, 6, np.inf], "b": [1, 2, 3, 4, 5, 6.4, 7],
        "c": [1, 2, 4, 3, 6, 4, 7], "constant": [1]*7,
    })
    pairs = [(0, 1), (0, 2), (1, 2)]
    p = np.array([stats.pearsonr(df.iloc[:6, i], df.iloc[:6, j])[1] for i, j in pairs])
    for method, ps in [("bh", stats.false_discovery_control(p)), ("raw", p)]:
        fig, meta = render_corr_heatmap(df, {"features": list(df.columns)}, {"p_adjust": method})
        try:
            assert meta == dict(n_vars=4, n_obs=6, n_omitted=1, n_pairs=3, p_adjust=method)
            marks = {t.get_position(): t.get_text() for t in fig.axes[0].texts}
            assert marks[3, 3] == "NA" and marks[1, 0].splitlines()[0] != "1.00"
            for (i, j), value in zip(pairs, ps):
                assert marks[j, i].count("*") == pval_to_stars(value).count("*")
        finally:
            plt.close(fig)


def test_vector_heatmap_keeps_first_row_on_top_and_full_label_space():
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
    from matplotlib.collections import QuadMesh
    from phytoflow.charts.renderers_advanced import render_cluster_heatmap, render_corr_heatmap
    from phytoflow.charts.style import publication_rc
    from phytoflow.research.figure_svg import static_svg

    df = pd.DataFrame({"gene": ["long_locus_identifier_0123456789", "x", "y"],
                       "S1": [1., 2., 3.], "S2": [3., 1., 6.]})
    with publication_rc():
        for render, mapping in ((render_cluster_heatmap, {"row_id": "gene", "values": ["S1", "S2"]}),
                                (render_corr_heatmap, {"features": ["S1", "S2"]})):
            fig, _ = render(df, mapping, {"preset": "raw_counts", "cluster_rows": False})
            try:
                ax = fig.axes[0]
                cells = next(c for c in ax.collections if isinstance(c, QuadMesh))
                assert ax.get_ylim()[0] > ax.get_ylim()[1]
                if render is render_cluster_heatmap:
                    np.testing.assert_array_equal(cells.get_array().reshape(3, 2), df[["S1", "S2"]].values)
                    right = max(t.get_window_extent(fig.canvas.get_renderer()).x1 for t in ax.get_yticklabels())
                    assert right < fig.axes[-1].get_window_extent().x0
                buf = io.StringIO()
                fig.savefig(buf, format="svg", bbox_inches="tight")
                assert "<image " not in buf.getvalue()
                assert not static_svg(buf.getvalue()).raster
            finally:
                plt.close(fig)
