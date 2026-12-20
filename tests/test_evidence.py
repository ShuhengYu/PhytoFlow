"""Frozen-fit comparisons, eligibility, exact identifiers, view recovery and local imports."""

from __future__ import annotations

import csv
import gzip
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import openpyxl
import pytest
from fastapi.testclient import TestClient

from phytoflow.api.app import create_app
from phytoflow.core.models import JobConfig, JobState
from phytoflow.evidence.analysis import Inputs, Settings, Study
from legacy_evidence import demonstration
from phytoflow.evidence.inputs import parse_source
from phytoflow.evidence.report import export_project, restore_project, table_bytes
from phytoflow.evidence.view import Subset, View

HEADER = "gene_id\tlog2FoldChange\tpadj\n"


def src(text, kind="fit", **meta):
    return parse_source(kind, "table.tsv", text.encode(), meta)


def example():
    a = src(
        HEADER + "NA\t1\t0.049999999999999996\n001\t-3\t.05\nx\t2\t.001\nX\t-2\t.001\na.1\t0\t0\nb\tNA\t.\n",
        contrast="t / c",
    )
    b = src("ID,logFC,FDR\nNA,-1,0\nx,2,NA\n001,3,.005\nc,1,0\na.1,0,.1\n", contrast="c / t")
    return Study(Inputs((a, b)), Settings(labels=["one", "two"]))


def test_status_strict_cutoffs_eligibility_and_full_id_matching():
    study = example()
    summary = study.summary
    assert summary["rows"] == 7 and summary["present_all"] == 4
    assert (summary["union"], summary["shared"], summary["opposing"]) == (5, 1, 1)
    assert (summary["common_tested"], summary["common_union"]) == (3, 2)
    assert summary["patterns"] == [
        {"pattern": "11", "count": 1, "common": 1},
        {"pattern": "10", "count": 2, "common": 0},
        {"pattern": "01", "count": 2, "common": 1},
    ]
    assert summary["pairs"][0]["jaccard"] == 0.2
    assert summary["pairs"][0]["common_jaccard"] == 0.5
    assert summary["pairs"][0]["opposing"] == 1
    assert set(summary["warnings"]) == {"different_ids", "contrast", "opposing"}
    assert study.detail("001")["A_state"] == "other"
    assert study.detail("NA")["A_state"] == "up"
    assert study.detail("NA")["B_state"] == "down"
    assert study.detail("x")["B_state"] == "untested"
    assert study.detail("X")["B_state"] == "absent"
    assert study.detail("b")["A_log2FC"] is None
    assert study.detail("a.1")["A_state"] == "other"
    assert study.page(subset="incomplete")["total"] == 3
    assert study.page(subset="conflict")["rows"][0]["gene_id"] == "NA"
    assert study.page(subset="pattern:10", common=True)["total"] == 0
    assert study.page(query="x")["total"] == 2
    assert study.page(query="x", exact=True)["total"] == 1
    assert study.page(query="a.", exact=False)["total"] == 1
    assert study.page(query="a", exact=True)["total"] == 0
    assert study.page(query="(", exact=False)["total"] == 0
    assert study.page(sort="abs_lfc", desc=True)["rows"][0]["gene_id"] == "001"
    assert study.page(page=777, size=2)["page"] == 4
    assert study.page(subset="shared", family=True)["total"] == 0
    assert study.page(subset="shared")["total"] == 1  # no mutation from prior query
    with pytest.raises(ValueError):
        study.page(subset="pattern:abc")
    with pytest.raises(ValueError):
        study.page(sort="variance_rank")
    with pytest.raises(ValueError):
        study.detail("a")


def test_zero_effect_empty_set_and_no_common_support():
    fit = src(HEADER + "g\t0\t0\n")
    study = Study(Inputs((fit, src(HEADER + "h\tNA\tNA\n"))), Settings(labels=["A", "B"], lfc=0))
    assert study.summary["pairs"][0]["jaccard"] is None
    assert "no_common" in study.summary["warnings"]
    assert study.summary["union"] == study.summary["common_union"] == 0
    with pytest.raises(ValueError, match="empty"):
        study.for_workbench("network_venn")
    with pytest.raises(ValueError):
        study.heat_values()
    assert "duplicates" in Study(Inputs((fit, fit)), Settings(labels=["A", "B"])).summary["warnings"]


def test_display_pool_never_changes_fit_universe_and_ties_are_stable():
    fit = src(
        "gene_id\tlog2FC\tpadj\tde_status\n"
        "z\t2\t.001\tok\ny\t.1\t.8\tok\nx\tNA\tNA\tall_zero\nw\t1\tNA\tindependent_filtered\n"
        "v\t2\t.001\tok\nout\t-2\t.001\tok\n"
    )
    family = src(
        "gene_id\tfamily_name\tchrom\nz\tWRKY1\t01\ny\tWRKY2\t02\nx\tAlpha\t03\nw\tBeta\t04\nv\tDelta\t05\nq\tTheta\t09\n",
        "family",
    )
    rows = ["z\t0\t3", "y\t3\t0", "x\t0\t0", "w\t2\t2", "q\t1\t0", "out\t1\t99", "unused\t1\t1000"]
    for order in [rows, list(reversed(rows))]:
        matrix = src("gene_id\tp\tq\n" + "\n".join(order), "matrix")
        st = Study(Inputs((fit,), family, matrix), Settings(labels=["test"], top=1))
        s = st.summary
        assert (s["fit_ids"], s["rows"], s["union"], s["matched"]) == (6, 7, 3, 5)
        assert (s["pool"], s["profile"]["varying"], s["profile"]["constant"], s["profile"]["missing"]) == (
            6,
            3,
            2,
            1,
        )
        assert s["retained"] == 0 and s["omitted"] == 2 and s["extra"] == 1
        assert s["profile"]["cutoff_tie"]
        assert st.page(subset="in_a")["total"] == 6
        assert st.page(subset="unmatched")["rows"][0]["gene_id"] == "q"
        assert st.page(subset="group:independent_filtered")["total"] == 1
        assert st.page(subset="group:all_zero")["total"] == 1
        assert st.page(subset="selected")["rows"][0]["gene_id"] == "y"
        assert st.page(subset="missing_matrix")["total"] == 1
        assert st.page(query="wrky", family=True)["total"] == 2
        assert st.detail("out")["selection"] == "outside"
        assert st.detail("z")["selection"] == "below_rank"
        assert st.detail("x")["selection"] == "constant"
        assert st.detail("v")["selection"] == "no_matrix"
        assert st.detail("q")["A_state"] == "absent"
        assert st.detail("z")["variance"] == pytest.approx(2)
        assert st.detail("z")["chrom"] == "01"
        assert [item["z"] for item in st.detail("z")["profile"]] == [-1, 1]
        assert [item["z"] for item in st.detail("w")["profile"]] == [0, 0]
        assert list(st.heat_values().index) == ["y"]
        np.testing.assert_allclose(st.heat_values(), [[2, 0]])
        tbl, mapping, opts = st.for_workbench("radial_heatmap")
        assert list(tbl.columns) == ["gene_id", "p", "q"]
        assert mapping["values"] == ["p", "q"] and opts["transform"] == "z"
    raw = Study(Inputs((fit,), family, matrix), Settings(labels=["A"], top=2, log=False))
    assert raw.detail("z")["variance"] == pytest.approx(4.5)


def test_workbench_handoff_uses_selected_denominator():
    study = example()
    joint, mapping, options = study.for_workbench("network_venn", common=True)
    full, *_ = study.for_workbench("network_venn", common=False)
    assert set(joint.member) == {"001", "NA"} and len(full) == 6
    assert len(joint) == 3 and set(joint.group) == {"one", "two"}
    assert options["format"] == "long" and mapping["member"] == "member"


@pytest.mark.parametrize(
    "kind,text",
    [
        ("fit", "gene_id,logFC,pvalue\ng,3,0.003"),
        ("fit", "gene_id,logFC,FDR,padj\ng,3,0,0"),
        ("fit", "gene_id,logFC,FDR,de_status\ng,3,NA,ok"),
        ("fit", "gene_id,logFC,FDR,de_status\ng,3,0.2,all_zero"),
        ("fit", HEADER + "a\t1\t.1\n a \t-1\t.4"),
        ("fit", HEADER + "a\t1\t.1\tnew"),
        ("fit", HEADER + "a\t1\t1.01"),
        ("fit", HEADER + "a\t1\t-1e-8"),
        ("fit", HEADER + "a\tinf\t.05"),
        ("fit", HEADER + "a\t1e400\t.01"),
        ("fit", HEADER + "a\t1\t1_2"),
        ("matrix", "gene_id\tx\ty\na\t0\t-1"),
        ("matrix", "gene_id\tx\ty\na\tNA\t0"),
        ("matrix", "gene_id\tx\na\t1"),
        ("matrix", "gene_id\ta\tA\ng\t2\t1"),
        ("family", "g\ng"),
        ("family", "gene_id"),
        ("family", "foo\tbar\na\tb"),
    ],
)
def test_invalid_data_rejected_without_partial_results(kind, text):
    with pytest.raises(ValueError):
        src(text, kind)


def test_text_encoding_compression_bare_lists_and_unnamed_r_id():
    for enc in ["utf-8-sig", "utf-16", "gb18030"]:
        raw = gzip.compress('"";logFC;FDR\n叶片;1;.01\n001;0;NA'.encode(enc))
        table = parse_source("fit", r"C:\private\a.csv.gz", raw, encoding=enc if enc == "gb18030" else "auto")
        assert list(table.frame.index) == ["叶片", "001"] and table.name == "a.csv.gz"
    ambiguous = parse_source("family", "list.txt", "叶片\n001".encode("gb18030"))
    assert ambiguous.metadata["ambiguous_encoding"] and ambiguous.metadata["encoding"] == "UTF-8"
    assert (
        parse_source("family", "list.txt", "甘蓝型油菜".encode("gb18030")).metadata["encoding"] == "GB18030"
    )
    assert list(src("PK001\nNA\n001\n001.1\n", "family").frame.index) == ["PK001", "NA", "001", "001.1"]
    with pytest.raises(ValueError):
        parse_source("family", "f.gz", b"\x1f\x8bgarbage")
    with pytest.raises(ValueError):
        parse_source("fit", "bad.xlsx", b"broken")
    with pytest.raises(ValueError):
        parse_source("fit", "empty.tsv", b"")


def test_spreadsheet_sheets_dates_formulas_and_text_ids():
    book = openpyxl.Workbook()
    sheet = book.active
    sheet.append(["gene_id", "logFC", "FDR"])
    sheet.append(["001", 2, 0.003])

    def read():
        buf = io.BytesIO()
        book.save(buf)
        return parse_source("fit", "t.xlsx", buf.getvalue())

    assert read().frame.index[0] == "001"
    book.create_sheet()
    with pytest.raises(ValueError):
        read()
    book.remove(book.worksheets[1])
    import datetime

    for bad in ["=3+2", datetime.date(2024, 1, 1), "#REF!"]:
        sheet["A2"] = bad
        with pytest.raises(ValueError):
            read()


def test_project_recomputes_unrounded_values_preserves_notes_and_escapes_public_tables(tmp_path):
    fits = src(HEADER + "=5+5\t-2\t.0008\n+5\t2\t.01\n001\t1\t.049999999999999996\n")
    st = Study(Inputs((fits,)), Settings(labels=["a <script> $x$ & b"]))
    view = View(
        filters=Subset(subset="candidates"), notes={"=5+5": "=<script>alert('x')</script>", "001": "note"}
    )
    path = export_project(st, tmp_path, view)
    with zipfile.ZipFile(path) as archive:
        assert archive.testzip() is None
        assert archive.read("Membership.pdf").startswith(b"%PDF")
        html = archive.read("report.html")
        assert b"<script>" not in html and b"&lt;script&gt;" in html
        assert b"data:image/svg+xml;base64," in html
        assert b"'=5+5" in archive.read("evidence.tsv")
        assert b"'=<script>" in archive.read("candidates.tsv")
        assert b"'=5+5" not in archive.read("inputs/fit_1.tsv")
        rows = list(
            csv.DictReader(io.StringIO(archive.read("candidates.tsv").decode("utf-8-sig")), delimiter="\t")
        )
        assert len(rows) == 2 and rows[1]["A_log2FC"] == "-2.0"
    inputs, settings, recovered = restore_project(path.read_bytes())
    restored = Study(inputs, settings)
    assert recovered == view and restored.summary["union"] == 3
    assert restored.detail("001")["A_padj"] == st.detail("001")["A_padj"]
    assert restored.detail("=5+5")["A_state"] == "down"
    assert restored.inputs.fits[0].metadata["original"] == fits.sha256
    assert len(recovered.table(restored)) == 2
    assert "candidate" not in restored.table
    with pytest.raises(ValueError):
        View(notes={"not-a-gene": "bad"}).table(st)
    with pytest.raises(ValueError):
        View(notes={"ID": "a\nb"})
    with pytest.raises(ValueError):
        View(notes={"ID": "x" * 321})
    with pytest.raises(ValueError):
        View(filters=Subset(sort="variance_rank")).table(st)


def test_demo_project_every_derived_table_and_annotated_filter_survives_round_trip(tmp_path):
    st = Study(*demonstration())
    assert (st.summary["union"], st.summary["shared"], st.summary["opposing"]) == (29, 8, 2)
    view = View(filters=Subset(subset="omitted"), notes={"DemoA01": "user mark"}, scope=True)
    payload = export_project(st, tmp_path, view).read_bytes()
    inputs, settings, recovered = restore_project(payload)
    reopened = Study(inputs, settings)
    assert reopened.summary["warnings"] == st.summary["warnings"]
    assert reopened.summary["patterns"] == st.summary["patterns"]
    assert reopened.page(**recovered.parameters(reopened))["total"] == 4
    assert table_bytes(st.table.reset_index()) == table_bytes(reopened.table.reset_index())
    with zipfile.ZipFile(io.BytesIO(payload)) as z:
        assert b"SIMULATED" in z.read("Membership.svg")
        assert {"heat_input.tsv", "heat_row_z.tsv", "summary.json", "README.txt", "SHA256SUMS.txt"} <= set(
            z.namelist()
        )
        assert json.loads(z.read("summary.json"))["retained"] == 6
        for entry in ("project.json", "workspace.json", "inputs/fit_1.tsv", "inputs/matrix.tsv"):
            bad = io.BytesIO()
            with zipfile.ZipFile(bad, "w") as f:
                for item in z.namelist():
                    f.writestr(item, z.read(item) + (b" " if item == entry else b""))
            with pytest.raises(ValueError, match="SHA-256"):
                restore_project(bad.getvalue())


def test_api_authentication_job_selection_and_literal_m2_ids(tmp_path: Path):
    app = create_app(data_dir=tmp_path, api_token="secret")
    client = TestClient(app)
    root = "/api/evidence/"
    assert client.post(root + "demo").status_code == 401
    client.headers.update({"X-PhytoFlow-Token": "secret"})
    work = tmp_path / "jobs" / "unique"
    folder = work / "results"
    folder.mkdir(parents=True)
    (folder / "deg_results.tsv").write_text(HEADER + "legacy\t1\t.01")
    selected = work / "active.tsv"
    selected.write_text(HEADER + "001\t1\t.001\nNA\t-3\t.04\n")
    (folder / "physicochemical_table.tsv").write_text(
        "gene_id\tfamily_name\tchrom\n001\tNA\t01\nNA\t001\t02\n"
    )
    config = JobConfig(job_name="run", plugin_id="plant-rnaseq", execution_mode="local", input_type="demo")
    state = JobState(
        job_id="unique",
        status="completed",
        config=config,
        local_work_dir=str(work),
        outputs={"deg_results": str(selected)},
    )
    app.state.job_manager._jobs[state.job_id] = state

    def pick(f):
        return client.post(root + "from-job", json={"job_id": "unique", "artifact": f})

    fit = pick("deg_results.tsv").json()
    family = pick("physicochemical_table.tsv").json()
    assert fit["rows"] == 2 and fit["metadata"]["demo"] and family["rows"] == 2
    assert pick("../active.tsv").status_code == 400
    job_table = client.get("/api/jobs/unique/family-table", params={"q": "001", "sort_by": "gene_id"}).json()
    assert job_table["rows"][0] == {"gene_id": "001", "family_name": "NA", "chrom": "01"}
    res = client.post(
        root + "compare",
        json={"fits": [fit["token"]], "family": family["token"], "settings": {"labels": ["A"]}},
    ).json()
    assert res["summary"]["matched"] == 2
    state.outputs["deg_results"] = str(tmp_path / "outside.tsv")
    assert pick("deg_results.tsv").status_code == 403
    state.status = "running"
    assert pick("deg_results.tsv").status_code == 404
    assert (
        client.post(root + "compare", json={"fits": ["missing"], "settings": {"labels": ["A"]}}).status_code
        == 410
    )


def test_api_data_only_project_gene_filter_download_and_overrides(tmp_path: Path):
    app = create_app(data_dir=tmp_path)
    c = TestClient(app)
    root = "/api/evidence/"
    assert c.post(root + "source/fit", content=b"").status_code == 400
    assert (
        c.post(
            root + "source/matrix", content=b"x", headers={"Content-Length": str(33 * 1024**2)}
        ).status_code
        == 413
    )
    assert c.post(root + "source/fit", content=b"wrong").status_code == 400
    assert c.post(root + "source/fit", content=(HEADER + "001\t-2\t0").encode()).json()["rows"] == 1
    assert c.post(root + "project", content=b"not zip").status_code == 400
    from legacy_evidence import demonstration
    src_demo = app.state.evidence.load(*demonstration())
    key = root + src_demo["id"] + "/"
    assert c.post(key + "rows", json={"subset": "missing"}).status_code == 400
    assert c.post(key + "gene", json={"gene_id": "absent"}).status_code == 400
    assert c.post(key + "chart", json={"chart": "radial_heatmap"}).json()["dataset"]["rows"] == 10
    req = {"filters": {"subset": "candidates"}, "notes": {"DemoA01": "candidate 1"}, "scope": True}
    out = c.post(key + "export", json={**req, "fmt": "zip"}).json()
    data = c.get(out["file"]).content
    restored = c.post(root + "project", content=data).json()
    assert restored["view"]["notes"] == req["notes"] and restored["view"]["scope"]
    assert restored["page"]["total"] == 1 and restored["page"]["rows"][0]["gene_id"] == "DemoA01"
    assert c.post("/api/charts/reopen/" + out["render_id"]).status_code == 404
    table = c.post(key + "export", json={**req, "fmt": "table"}).json()
    assert len(c.get(table["file"]).text.splitlines()) == 2
    assert c.post(key + "export", json={"fmt": "table", "notes": {"unknown": "!"}}).status_code == 400
    for _ in range(4):
        assert app.state.evidence.load(*demonstration())["id"]
    assert c.post(key + "rows", json={}).status_code == 410
    assert (
        c.post(root + "compare", json={"fits": ["a", "b"], "settings": {"labels": ["A", "a"]}}).status_code
        == 422
    )


def test_volcano_handoff_exact_case_cutoffs_unavailable_and_visual_call(tmp_path):
    import matplotlib.pyplot as plt
    from matplotlib import colors

    from phytoflow.charts.renderers_omics import render_volcano_plot

    st = example()
    frame, mapping, opts = st.for_workbench("volcano_plot", tag="A", pins=["x", "001"])
    with pytest.raises(ValueError, match="valid test"):
        st.for_workbench("volcano_plot", tag="B", pins=["x"])
    with pytest.raises(ValueError):
        st.for_workbench("volcano_plot", tag="C")
    fig, stats = render_volcano_plot(frame, mapping, opts)
    try:
        assert (stats["n_up"], stats["n_down"]) == (2, 1)
        assert stats["n_genes"] == 5
        assert stats["n_pin_missing"] == 0
        assert stats["n_pinned"] == 2
        rows = {r["gene_id"]: r for r in csv.DictReader(io.StringIO(stats["_table"]), delimiter="\t")}
        assert rows["X"]["pinned"] == "False" and rows["x"]["pinned"] == "True"
        assert rows["001"]["call"] == "other" and rows["001"]["pinned"] == "True"
        assert rows["NA"]["call"] == "up" and float(rows["NA"]["padj"]) < 0.05
        assert colors.to_hex(fig.axes[0].collections[-1].get_facecolors()[0]) == "#cbd5e1"
        assert "b" not in rows
    finally:
        plt.close(fig)

    fit = src(HEADER + "x,y\t1\t.001\n002\t-2\t0\nna\t3\tNA\n")
    st = Study(Inputs((fit,)), Settings(labels=["run"]))
    data, roles, options = st.for_workbench("volcano_plot", pins=["x,y"])
    fig, result = render_volcano_plot(data, roles, options)
    try:
        assert result["n_pinned"] == 1 and result["n_underflow_p0"] == 1
        assert result["n_na_excluded"] == 1
    finally:
        plt.close(fig)


def test_volcano_handoff_uses_the_requested_fit_and_preserves_missing_values(tmp_path):
    client = TestClient(create_app(data_dir=tmp_path))
    from legacy_evidence import demonstration
    assert client.post("/api/evidence/demo").status_code == 410
    data = client.app.state.evidence.load(*demonstration())
    resp = client.post(
        "/api/evidence/" + data["id"] + "/chart",
        json={"chart": "volcano_plot", "tag": "C", "pins": ["DemoA01"]},
    )
    assert resp.status_code == 200, resp.text
    payload = resp.json()
    assert payload["dataset"]["source_meta"]["tag"] == "C"
    assert payload["dataset"]["rows"] == 35
    payload["options"]["dpi"] = 120
    rendered = client.post(
        "/api/charts/render",
        json={
            "chart_id": "volcano_plot",
            "dataset_id": payload["dataset"]["dataset_id"],
            "options": payload["options"],
            "mapping": payload["mapping"],
        },
    ).json()
    assert rendered["stats"]["n_genes"] == data["summary"]["fits"][2]["tested"]
    assert rendered["stats"]["n_pinned"] == 1
    assert "table" in rendered["files"] and rendered["plot_data_sha256"]
    bundle = client.get(rendered["files"]["zip"]).content
    reopened = client.post("/api/charts/reopen", content=bundle).json()
    assert reopened["options"]["pin_genes"] == "DemoA01"


def test_volcano_detail_is_a_display_only_transformation():
    import matplotlib.pyplot as plt

    from phytoflow.charts.renderers_omics import render_volcano_plot

    fit = src(HEADER + "a\t1\t1e-50\nb\t-2\t0\nc\t0\t.1\nd\t-3\t1e-302\n")
    st = Study(Inputs((fit,)), Settings(labels=["fit"]))
    frame, mapping, opts = st.for_workbench("volcano_plot", pins=["b"])
    results = []
    for view in ["full", "near", "medium"]:
        fig, stats = render_volcano_plot(frame, mapping, {**opts, "view": view})
        plt.close(fig)
        assert stats["n_up"] == 1 and stats["n_down"] == 2 and stats["n_pinned"] == 1
        data = list(csv.DictReader(io.StringIO(stats["_table"]), delimiter="\t"))
        assert sum(row["clipped"] == "True" for row in data) == stats["n_clipped"]
        assert [row["call"] for row in data] == ["up", "down", "other", "down"]
        assert float(data[3]["padj"]) == 1e-302 and float(data[1]["padj"]) == 0
        results.append([float(row["neg_log10_display"]) for row in data])
    assert results[0] == pytest.approx([50, 303, 1, 302])
    assert results[1] == [10, 10, 1, 10]
    assert results[2] == [50, 50, 1, 50]
