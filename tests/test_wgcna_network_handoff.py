"""WGCNA projections, Studio semantics, and portable figure regressions."""
import csv
import io
import json
import shutil
import subprocess
import sys
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

import matplotlib.pyplot as plt
import pandas as pd
import pytest
from matplotlib.patches import ArrowStyle, FancyArrowPatch

from phytoflow.api.chart_restore import restore_chart
from phytoflow.charts.engine import ALL_RENDERERS, BioChartManager
from phytoflow.charts.renderers_basic import render_line_area
from phytoflow.charts.style import publication_rc
from phytoflow.research.expression import network
from phytoflow.research.tables import Inputs, Report


FRONTEND = Path(__file__).resolve().parents[1] / "frontend"
NETWORK = "interaction_network"


def test_disjoint_preview_and_top_200_do_not_truncate_export():
    candidates = [f"C{i:02}" for i in range(44)]
    others = [f"G{i:02}" for i in range(23)]
    nodes = ["gene_id\tmodule\tGS\tMM"] + [
        f"{g}\tblue\t{.95 if g in candidates else .8}\t-.9" for g in candidates + others
    ]
    # A dense, higher-weight clique loses to the lower-degree candidates in the preview.
    visible = [(a, candidates[(i + j) % 44], .3 + j / 100)
               for i, a in enumerate(candidates) for j in range(1, 6)]
    strongest = [(b, a, .7 + i / 1000) for i, (a, b) in enumerate(combinations(others, 2))]
    edges = ["Source\tTarget\tWeight", *(f"{a}\t{b}\t{w}" for a, b, w in visible + strongest)]
    inp = Inputs(analysis="network", primary="\n".join(nodes), secondary="\n".join(edges), module="blue")
    report = Report(export=True)
    result = network(inp, report)
    plot = result["plot"]
    assert [row[0] for row in plot["nodes"]] == candidates
    assert all(row[7:] == [1, 10] for row in plot["nodes"])
    assert plot["edges"] == [[*sorted((a, b)), w, "Undirected"]
                             for a, b, w in sorted(visible, key=lambda r: -r[2])[:180]]
    assert plot["strongest"] == [[b, a, w, "Undirected"] for a, b, w in strongest[::-1][:200]]
    with ZipFile(io.BytesIO(report.finish("network", inp, result))) as archive:
        rows = list(csv.DictReader(io.StringIO(archive.read("edges.csv").decode())))
        assert len(rows) == result["metrics"]["edges"] == 473
        assert all(r["Type"] == "Undirected" for r in rows)


@pytest.mark.parametrize("threshold,n", [(0., 2), (.5, 2), (.50001, 0), (1., 0)])
def test_module_filter_ties_isolates_and_empty_graph(threshold, n):
    nodes = ("gene_id\tmodule\tGS\tMM\nA\tblue\t0\t0\nB\tblue\t0\t0\nC\tblue\t0\t0\n"
             "D\tred\t0\t0\nE\tblue\t0\t0")
    edges = "Source\tTarget\tWeight\nA\tD\t1\nB\tC\t0.5\nA\tB\t0.5\nA\tE\t0"
    inp = Inputs(primary=nodes, secondary=edges, module="blue", weight=threshold)
    result = network(inp, Report())
    p = result["plot"]
    assert p["edges"] == p["strongest"] == [
        ["B", "C", .5, "Undirected"], ["A", "B", .5, "Undirected"]
    ][:n]
    assert result["metrics"]["isolates"] == (1 if n else 4)
    assert len(p["nodes"]) == 4
    if n:
        assert p["nodes"][0][0] == "B"  # degree tie-break within the same candidate status
    with pytest.raises(ValueError, match="duplicate"):
        network(inp.model_copy(update={"secondary": edges + "\nC\tB\t.2"}), Report())


def _render(manager, chart, data, options, mapping=None):
    return manager.render_chart(chart_id=chart, dataset_id=data["dataset_id"],
                                mapping=mapping or data["suggested_mapping"], options=options)


def _round_trip(manager, result, tmp_path):
    """Only run code from the new archive just built by this test."""
    chart = result["chart_id"]
    bundle = manager.resolve_render_file(result["render_id"], "zip")
    reopened = restore_chart(bundle.read_bytes(), manager)
    rendered = _render(manager, chart, reopened["dataset"], reopened["options"], reopened["mapping"])
    for field in ("input_sha256", "plot_data_sha256", "stats"):
        assert result[field] == rendered[field]
    folder = tmp_path / "standalone"
    with ZipFile(bundle) as z:
        assert z.testzip() is None
        assert b"<image" not in z.read(chart + ".svg")
        assert z.read(chart + ".pdf").startswith(b"%PDF")
        original = z.read(chart + ".png")
        assert original == manager.resolve_render_file(rendered["render_id"], "png").read_bytes()
        z.extractall(folder)
    subprocess.run([sys.executable, "-I", str(folder / "reproduce_chart.py")],
                   cwd=folder, check=True, timeout=120)
    assert original == (folder / "reproduced" / (chart + ".png")).read_bytes()
    return reopened


@pytest.mark.parametrize("directed", [False, True], ids=["wgcna", "tf-target"])
def test_network_semantics_themes_restore_and_offline_replay(tmp_path, directed):
    manager = BioChartManager(tmp_path)
    if directed:
        ds = manager.load_demo(NETWORK)
    else:
        ids = [f"BnaC08G{471700 + i:07d}ZS" for i in range(26)]
        source = "source\ttarget\tweight\n" + "\n".join(
            f"{a}\t{ids[(i+j) % 26]}\t{.76 - j / 1000}"
            for j in range(1, 4) for i, a in enumerate(ids) if j < 3 or i < 8
        )
        ds = manager.parse_upload(chart_id=NETWORK, content_text=source, wgcna=True)
    options = dict(dpi=120, theme="molecular_plant", directed=directed, labels=14 if directed else 26,
                   title="" if directed else "WGCNA · blue · GS hours · β 14 exploratory fallback · TOM ≥ 0.15 · Top 60")
    with publication_rc(theme=options["theme"]):
        fig, _ = ALL_RENDERERS[NETWORK](manager.get_dataset(ds["dataset_id"]).df, ds["suggested_mapping"], options)
    try:
        ax = fig.axes[0]
        patches = [p for p in ax.patches if isinstance(p, FancyArrowPatch)]
        assert patches and all(isinstance(p.get_arrowstyle(), ArrowStyle.CurveFilledB) == directed for p in patches)
        if directed:
            assert any(p.get_linestyle() == "--" for p in patches)
            assert {t.get_text() for t in fig.legends[0].texts} >= {"Activation", "Repression"}
        else:
            assert sorted(t.get_text() for t in ax.texts) == ids
            boxes = [t.get_window_extent() for t in [*ax.texts, *fig.texts, *fig.legends]]
            assert not any(a.overlaps(b) for a, b in combinations(boxes, 2))
    finally:
        plt.close(fig)
    first = _render(manager, NETWORK, ds, {**options, "theme": "nar"})
    result = _render(manager, NETWORK, ds, options)
    assert result["plot_data_sha256"] == first["plot_data_sha256"]
    assert manager.resolve_render_file(first["render_id"], "png").read_bytes() != (
        manager.resolve_render_file(result["render_id"], "png").read_bytes())
    restored = _round_trip(manager, result, tmp_path)
    assert restored["options"]["directed"] is directed
    assert restored["options"]["theme"] == "molecular_plant"
    if not directed:
        assert result["stats"]["nodes"] == 26 and result["stats"]["edges"] == 60
        assert restored["dataset"]["source_meta"]["wgcna"] is True
        for table in (ds, restored["dataset"]):
            with pytest.raises(ValueError, match="undirected"):
                _render(manager, NETWORK, table, {"directed": True})


def test_200_nonoverlapping_pairs_can_reach_studio(tmp_path):
    manager = BioChartManager(tmp_path)
    source = "source\ttarget\tweight\n" + "\n".join(f"A{i}\tB{i}\t.8" for i in range(200))
    ds = manager.parse_upload(chart_id=NETWORK, content_text=source, wgcna=True)
    res = _render(manager, NETWORK, ds, dict(view="ring", dpi=120, labels=0))
    assert (res["stats"]["nodes"], res["stats"]["edges"]) == (400, 200)
    assert not json.loads(manager.resolve_render_file(res["render_id"], "recipe").read_bytes())["options"]["directed"]


def test_nx_steps_reference_and_replay(tmp_path):
    manager = BioChartManager(tmp_path)
    ds = manager.parse_upload(chart_id="line_area", content_text="x\ty\tgroup\n1\t70\tA\n50\t35\tA\n100\t3\tA")
    opts = dict(step=True, n50=True, markers=False, xlabel="Cumulative length (%)", ylabel="Nx (Mb)", dpi=120)
    data = manager.get_dataset(ds["dataset_id"]).df
    fig, _ = render_line_area(data, ds["suggested_mapping"], opts)
    try:
        ax = fig.axes[0]
        assert ax.lines[0].get_drawstyle() == "steps-post"
        assert list(ax.lines[1].get_xdata()) == [50, 50] and ax.lines[1].get_label() == "N50"
        assert ax.get_xlabel() == opts["xlabel"] and ax.get_ylabel() == opts["ylabel"]
        assert [50, 70] in ax.collections[0].get_paths()[0].vertices.tolist()
    finally:
        plt.close(fig)
    restored = _round_trip(manager, _render(manager, "line_area", ds, opts), tmp_path)
    assert restored["options"]["step"] and restored["options"]["n50"]
    for xs in (["spring", "fall"], [1, 3]):
        with pytest.raises(ValueError, match="N50"):
            render_line_area(pd.DataFrame({"x": xs, "y": [1, 2]}), {"x": "x", "y": "y"}, opts)


def test_legacy_line_area_default_bytes(tmp_path):
    manager = BioChartManager(tmp_path)
    ds = manager.load_demo("line_area")
    legacy = _render(manager, "line_area", ds, dict(markers=True, area_fill=True, dpi=120))
    new = _render(manager, "line_area", ds, dict(markers=True, area_fill=True, step=False, n50=False, dpi=120))
    assert manager.resolve_render_file(legacy["render_id"], "png").read_bytes() == (
        manager.resolve_render_file(new["render_id"], "png").read_bytes())
    _round_trip(manager, legacy, tmp_path)


def test_frontend_handoff_contract():
    research, fit, studio = [(FRONTEND / file).read_text(encoding="utf8")
                             for file in ("research.js", "fit_explorer.js", "biocharts.js")]
    for token in ("将当前可见子网送入绘图工坊", "Visible subgraph → Studio", "Top N TOM edges → Studio",
                  "plotNetwork(d.data,p.edges,true", "p.strongest.slice(0,+count.value)", "30,60,100,150,200",
                  "Math.min(d.mode.top||60,cap)", "res.plot.strongest.slice(0,60)", "/api/research/network",
                  'openResearch("interaction_network",rows,{directed:false,wgcna:true', "step:true,n50:true"):
        assert token in research
    assert "绘制当前模块共表达网络" in fit and "Plot module co-expression network" in fit
    handler = fit.split('$("wf-network").onclick=', 1)[1].split('$("wf-svg").onclick=', 1)[0]
    assert handler.index("if(!rows())") < handler.index('transfer(fit,a.module,original()?null:s.review')
    assert "recalculate GS" in handler and "active()===a" in handler
    assert 'chartOption("directed").disabled = true' in studio and "wgcna:options.wgcna===true" in studio
    if node := shutil.which("node"):
        for file in ("research.js", "fit_explorer.js", "biocharts.js", "fit_plots.js"):
            subprocess.run([node, "--check", str(FRONTEND / file)], check=True, timeout=30)
        # Exercise the real handoff without starting a browser or modifying production exports.
        script = r"""
        const assert = require("node:assert/strict"), fs = require("node:fs"), vm = require("node:vm");
        globalThis.window = globalThis;
        globalThis.state = {lang:"en"};
        globalThis.$ = () => ({addEventListener() {}});
        globalThis.addEventListener = () => {};
        globalThis.MutationObserver = class {observe() {}};
        globalThis.BioCharts = {openResearch:(id, rows, options, demo) => ({id, rows, options, demo})};
        vm.runInThisContext(fs.readFileSync("fit_plots.js", "utf8"));
        vm.runInThisContext(fs.readFileSync("research.js", "utf8")
            .replace("return {show,languageChanged,", "return {plotNetwork,show,languageChanged,"));
        const edges = Array.from({length:180}, (_, i) => ["G"+i, "B", .9-i/1000, "Undirected"]);
        const plot = (module, trait, weight, demo) => Research.plotNetwork({module, weight,
            fit_origin:{original_trait:"hours", trait, rule:"exploratory_fallback", power:14}}, edges, true, demo);
        const visible = plot("blue", "hours", .15, false);
        assert.equal(visible.id, "interaction_network");
        assert.deepEqual(visible.rows.slice(1), edges.map(row => row.slice(0, 3)));
        assert.equal(visible.options.directed, false);
        assert.equal(visible.options.wgcna, true);
        assert.match(visible.options.title, /blue.*GS hours.*Visible 180 \(candidate \+ degree\)/);
        for (const weight of [.15, .0000012345678901234567, 1.2345678901234567e-120]) {
            const {options, demo} = plot("M".repeat(160), "T".repeat(160), weight, true);
            assert(demo && ("Synthetic · " + options.title).length <= 120);
            assert.match(options.title, /GS .*recalc\..*β 14 exploratory fallback.*Visible 180/);
            assert(options.title.includes(String(weight)));
        }
        assert.throws(() => Research.plotNetwork({}, [], false, false), /No TOM edges/);
        """
        subprocess.run([node, "-e", script], cwd=FRONTEND, check=True, timeout=30)
