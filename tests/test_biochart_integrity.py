"""Research-data integrity at the chart import, inference, render and replay boundary."""
import io

import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pytest

from phytoflow.charts import BioChartManager, CHART_SPEC_MAP, auto_map_columns, reproduce_from_bundle
from phytoflow.charts import io_parser
from phytoflow.charts.io_parser import parse_delimited_text, parse_xlsx_bytes
from phytoflow.charts.renderers_basic import render_grouped_bar
from phytoflow.charts.renderers_omics import render_gwas_manhattan, render_gwas_qq, render_volcano_plot


def mapped(kind, text):
    table = parse_delimited_text(text)
    return table, auto_map_columns(CHART_SPEC_MAP[kind], table)


def test_numerical_chromosome_is_identifier_even_with_an_allele_column():
    _, mapping = mapped("gwas_manhattan", "SNP\tCHR\tBP\tAllele\tP\nrs1\t1\t255\tA\t0.02")
    assert mapping == dict(snp="SNP", chrom="CHR", pos="BP", pval="P")


@pytest.mark.parametrize("col", ["FDR", "adj.P.Val", "padj", "MAF", "score", "nominal_log10P"])
def test_gwas_never_substitutes_another_numeric_column(col):
    _, mapping = mapped("gwas_qq", f"SNP\t{col}\nrs1\t0.12")
    assert mapping["pval"] == ""


@pytest.mark.parametrize("role,header", [("pos", "SNP\tCHR\tP"), ("chrom", "SNP\tBP\tP")])
def test_missing_gwas_coordinate_stays_unset(role, header):
    _, mapping = mapped("gwas_manhattan", header + "\nrs1\t1\t0.01")
    assert mapping[role] == "" and mapping["pval"] == "P"


@pytest.mark.parametrize("column", ["FDR", "adj.P.Val", "qvalue", "-log10(P)"])
def test_qq_refuses_adjusted_or_transformed_column(column):
    t = parse_delimited_text(column + "\n0.02\n0.05\n0.1\n0.3\n0.7")
    with pytest.raises(ValueError, match="raw|unadjusted"):
        render_gwas_qq(t.df, {"pval": column}, {})


@pytest.mark.parametrize("bad", ["0", "1.1", "-0.03", "Inf", "1e-900", "oops"])
def test_gwas_invalid_rows_are_not_silently_deleted(bad):
    t = parse_delimited_text("P\n0.02\n0.05\n0.1\n0.3\n0.7\n" + bad)
    with pytest.raises(ValueError):
        render_gwas_qq(t.df, {"pval": "P"}, {})


def test_gwas_missing_and_very_small_p():
    t, m = mapped("gwas_qq", "p_value\n1e-302\nNA\n0.02\n0.3\n0.65\n0.9")
    fig, result = render_gwas_qq(t.df, m, {})
    try:
        assert result["n_snps"] == 5 and result["n_missing"] == 1
        assert np.max(fig.axes[0].collections[-1].get_offsets()[:, 1]) == pytest.approx(302)
    finally:
        plt.close(fig)


def test_gwas_bad_coordinates_and_threshold_order():
    t, m = mapped("gwas_manhattan", "SNP\tCHR\tBP\tP\nrs1\tA01\t10\t0.01\nrs2\tA01\t13\t0.8")
    with pytest.raises(ValueError):
        render_gwas_manhattan(t.df, m, {"sug_thresh": 6, "sig_thresh": 4})
    for x, y in (("BP", "-1"), ("BP", "1.5"), ("CHR", "")):
        frame = t.df.copy()
        frame.loc[0, x] = y
        with pytest.raises(ValueError):
            render_gwas_manhattan(frame, m, {})


def test_raw_mode_rejects_fdr_column():
    t, m = mapped("volcano_plot", "gene\tlog2FoldChange\tFDR\nAT1\t2.2\t0.04")
    with pytest.raises(ValueError):
        render_volcano_plot(t.df, m, {"p_scale": "raw_p"})


def test_overlength_preview_cannot_become_partially_exported_result(tmp_path, monkeypatch):
    monkeypatch.setattr(io_parser, "MAX_ROWS", 3)
    table = parse_delimited_text("p\n0.2\n0.6\n0.01\n0.9\n0.8")
    assert table.warnings and len(table.df) == 3
    mgr = BioChartManager(tmp_path)
    key = mgr.store_dataset(table)["dataset_id"]
    with pytest.raises(ValueError, match="ncomplete|truncated"):
        mgr.render_chart(chart_id="hist_kde", dataset_id=key, mapping={"value": "p"}, options={})
    assert not list(tmp_path.rglob("*.zip"))


def test_old_truncated_recipe_is_not_replayed_as_complete(tmp_path):
    p = tmp_path / "input_data.tsv"
    p.write_text("P\n0.1\n0.2\n0.3\n0.4\n0.5", encoding="utf8")
    with pytest.raises(ValueError, match="ncomplete|truncated"):
        reproduce_from_bundle(p, dict(chart_id="gwas_qq", import_warnings=["truncated"], mapping={"pval":"P"}), tmp_path)


def test_extra_leading_field_must_not_become_an_implicit_index():
    with pytest.raises(ValueError, match="header|columns"):
        parse_delimited_text("gene\tvalue\nG1\tA\t10\nG2\tC\t20")


def test_duplicate_sample_header_not_silently_mangled():
    with pytest.raises(ValueError, match="uplicate"):
        parse_delimited_text("gene\tS1\tS1\nG1\t1\t2")


def test_blank_row_header_sane_and_quoted_paste_unchanged():
    t = parse_delimited_text('\tS1\tS2\n"Gene\tA"\t1\t2\n"Gene B"\t3\t4')
    assert t.df.shape == (2, 3)
    assert t.df.iloc[0, 0] == "Gene\tA"


def test_missing_excel_sheet_is_not_replaced_by_first_sheet():
    f = io.BytesIO()
    b = openpyxl.Workbook()
    b.active.append(["sample", "value"])
    b.active.append(["A", 1])
    b.save(f)
    with pytest.raises(ValueError, match="sheet"):
        parse_xlsx_bytes(f.getvalue(), sheet_name="not_the_first_sheet")


def test_sparse_grouped_bar_with_missing_condition():
    t = parse_delimited_text("gene\tcondition\tvalue\nA\tlow\t2\nA\tlow\t1\nA\twarm\t4\nA\twarm\t3\nB\tlow\t4")
    fig, _ = render_grouped_bar(t.df, {"x": "gene", "group": "condition", "y": "value"}, {"show_sig": True})
    try:
        assert np.isfinite(fig.axes[0].get_ylim()).all()
        assert fig.axes[0].get_ylim()[1] > 4
    finally:
        plt.close(fig)


@pytest.mark.parametrize("kind,n,mapping", [
    ("grouped_bar", 26, {"x": "x", "y": "y"}),
    ("grouped_bar", 11, {"x": "label", "y": "y", "group": "x"}),
    ("stacked_bar", 26, {"x": "x", "stack": "label", "y": "y"}),
    ("box_jitter", 15, {"x": "x", "y": "y"}),
    ("violin_box", 15, {"x": "x", "y": "y"}),
    ("raincloud", 15, {"x": "x", "y": "y"}),
    ("line_area", 11, {"x": "time", "group": "x", "y": "y"}),
    ("radar_chart", 15, {"axis": "x", "series": ["y", "time"]}),
])
def test_no_group_is_silently_dropped(kind, n, mapping):
    from phytoflow.charts.engine import ALL_RENDERERS
    text = "x\tlabel\ty\ttime\n" + "".join(f"G{i}\tA\t{i+1}\t1\n" for i in range(n))
    with pytest.raises(ValueError, match="select|limit|maximum|at most"):
        ALL_RENDERERS[kind](parse_delimited_text(text).df, mapping, {})


def test_radar_missing_is_not_a_zero():
    from phytoflow.charts.renderers_basic import render_radar_chart
    t = parse_delimited_text("stage\tvalue\nII\t0.05\nIV\tNA\nX\t0.6\nXI\t0")
    with pytest.raises(ValueError, match="missing"):
        render_radar_chart(t.df, {"axis":"stage", "series":["value"]}, {})


@pytest.mark.parametrize("kind", ["upset_plot", "venn_petal"])
def test_wide_sets_must_be_explicit(kind):
    from phytoflow.charts.engine import ALL_RENDERERS
    columns = [f"Set{i}" for i in range(9)]
    t = parse_delimited_text("\t".join(columns) + "\n" + "\t".join(["X"] * 9))
    assert auto_map_columns(CHART_SPEC_MAP[kind], t)["sets"] == []
    with pytest.raises(ValueError, match="8"):
        ALL_RENDERERS[kind](t.df, {"sets": columns}, {})


def test_dense_chromosome_map_preserves_all_ticks():
    from phytoflow.charts.renderers_omics import render_chrom_map
    t = parse_delimited_text("gene_id\tchrom\tstart\tlength\n" + "".join(
        f"BnaA01G0{i:06d}ZS\tA01\t{999900+i}\t1000000\n" for i in range(85)))
    fig, meta = render_chrom_map(t.df, {"gene":"gene_id","chrom":"chrom","start":"start","chrom_len":"length"}, {})
    try:
        assert meta["n_genes"] == 85 and meta["label_mode"] == "ticks"
        assert sum(len(c.get_segments()) for c in fig.axes[0].collections if hasattr(c, "get_segments")) == 85
        assert not any(x.get_text().startswith("Bna") for x in fig.axes[0].texts)
    finally:
        plt.close(fig)


def test_chromosome_map_rejects_conflicting_lengths():
    from phytoflow.charts.renderers_omics import render_chrom_map
    t = parse_delimited_text("gene_id\tchr\tstart\tlength\na\tC1\t1\t9\nb\tC1\t3\t8")
    with pytest.raises(ValueError, match="length"):
        render_chrom_map(t.df, {"gene":"gene_id","chrom":"chr","start":"start","chrom_len":"length"}, {})


@pytest.mark.parametrize("preset", ["none", "rowZ", "unscaled"])
def test_heatmap_does_not_guess_scaling(preset):
    from phytoflow.charts.renderers_advanced import render_cluster_heatmap
    table, _ = mapped("cluster_heatmap", "ID\ta\tb\nA\t-3\t0.1\nB\t2\t1")
    with pytest.raises(ValueError, match="preset"):
        render_cluster_heatmap(table.df, dict(row_id="ID", values=["a", "b"]), dict(preset=preset))


def test_unscaled_signed_heatmap_is_centered_at_zero():
    from phytoflow.charts.renderers_advanced import render_cluster_heatmap
    table, _ = mapped("cluster_heatmap", "ID\ta\tb\nA\t-3\t0.001\nB\t2\t1")
    fig, stats = render_cluster_heatmap(table.df, dict(row_id="ID", values=["a","b"]),
                                        dict(preset="raw_counts", show_numbers=True))
    try:
        ax = next(a for a in fig.axes if a.texts)
        assert "0.001" in [t.get_text() for t in ax.texts]
        assert list(ax.get_children())[0].get_clim() == (-3, 3)
        assert stats["preset"] == "raw_counts" and stats["clipped_colors"] == 0
    finally:
        plt.close(fig)


def test_row_z_annotations_preserve_unclipped_values():
    from phytoflow.charts.renderers_advanced import render_cluster_heatmap
    names = list("abcdefghij")
    table, _ = mapped("cluster_heatmap", "\t".join(["ID",*names])+"\nA\t8"+"\t0"*9+"\nB\t3"+"\t2"*9)
    fig, stats = render_cluster_heatmap(table.df, dict(row_id="ID", values=names),
                                        dict(preset="row_zscore", show_numbers=True))
    try:
        assert stats["clipped_colors"] == 2
        labels = [t.get_text() for a in fig.axes for t in a.texts]
        assert labels.count("3.0") == 2 and "2.5" not in labels
    finally:
        plt.close(fig)


def test_heatmap_rejects_ambiguous_labels():
    from phytoflow.charts.renderers_advanced import render_cluster_heatmap
    table, _ = mapped("cluster_heatmap", "ID\ta\tb\nA\t-3\t0.001\nA\t2\t1")
    with pytest.raises(ValueError, match="distinct"):
        render_cluster_heatmap(table.df, dict(row_id="ID", values=["a", "b"]), dict())


def test_module_colors_are_opt_in_and_checked():
    from phytoflow.charts.renderers_basic import _category_colors
    active = dict(module_colors=True)
    assert _category_colors(active, ["MEblue", "turquoise", "grey60"]) == ["#0000FF", "#40E0D0", "#999999"]
    assert _category_colors({}, ["arbitrary"])
    for names in (["white", "unknown"], ["blue", "MEblue"]):
        with pytest.raises(ValueError, match="module color"):
            _category_colors(active, names)


def test_donut_values_cannot_claim_a_zero_total_for_small_nonzero_parts():
    from phytoflow.charts.renderers_basic import render_pie_donut
    table, _ = mapped("pie_donut", "module\tgenes\nblue\t0.00003\nturquoise\t0.00001")
    fig, stats = render_pie_donut(table.df, dict(label="module", value="genes"), dict(module_colors=True))
    try:
        assert stats["total"] == pytest.approx(.00004)
        assert "4e-05" in [x.get_text() for x in fig.axes[0].texts]
        assert all(" (0," not in x.get_text() for x in fig.axes[0].get_legend().texts)
    finally:
        plt.close(fig)


@pytest.mark.parametrize("v,expected", [
    (1, "1.00"), (-1, "-1.00"), (0, "0.00"), (.995662, "0.996"),
    (-.9988, "-0.999"), (-.99997, "<−.999"), (.999971, ">.999"), (.0002, "0.0002"),
])
def test_do_not_round_correlations_to_perfect_or_zero(v, expected):
    from phytoflow.charts.style import correlation_label
    assert correlation_label(v) == expected


def test_line_reports_points_and_does_not_discard_named_harvest():
    from phytoflow.charts.renderers_basic import render_line_area
    table, _ = mapped("line_area", "x\ty\tg\n1\t2\tA\n1\t4\tA\n2\t5\tA\n3\t6\tA\n4\t7\tA\n1\t2\tB\n2\t3\tB\nDry\t8\tB")
    fig, stats = render_line_area(table.df, dict(x="x",y="y",group="g"),dict())
    try:
        assert stats == dict(n_series=2,n_points=7,n_rows=8,n_x=5,n_omitted=0)
        assert "Dry" in [t.get_text() for t in fig.axes[0].get_xticklabels()]
        np.testing.assert_allclose(fig.axes[0].lines[0].get_ydata(),[3.,5.,6.,7.])
    finally:
        plt.close(fig)


def test_volcano_decimal_display_is_context_and_order_independent(monkeypatch):
    from decimal import Decimal, Context, Inexact, localcontext
    from phytoflow.charts.renderers_omics import _volcano_ordinates, VOLCANO_LOG10
    p = np.array([1., .05, .5688139018704, np.nextafter(1., 0.), 1.e-42, np.nextafter(0., 1.), .05])
    reference = Context(prec=65)
    expected = [-float(reference.log10(Decimal.from_float(float(x)))) for x in p]
    with localcontext() as active:
        active.prec = 3
        active.traps[Inexact] = True
        # The new display path must not depend on this system's vector logarithm.
        monkeypatch.setattr(np, "log10", lambda *a, **kw: pytest.fail("unexpected platform log"))
        scores, cutoff = _volcano_ordinates(p[::-1], .05, VOLCANO_LOG10)
    assert cutoff == expected[1]
    np.testing.assert_array_equal(scores[::-1], expected)
    assert scores[-4] > 0 and np.isfinite(scores).all()


@pytest.mark.parametrize("bad", ["new", None, {}, 7, ""])
def test_unknown_volcano_display_mode_cannot_silently_change_an_archive(bad):
    from phytoflow.charts.renderers_omics import volcano_log_method
    with pytest.raises(ValueError, match="Unknown volcano"):
        volcano_log_method({"volcano_log10": bad})


def test_volcano_legacy_uses_the_original_algorithm():
    from phytoflow.charts.renderers_omics import _volcano_ordinates, volcano_log_method
    p = np.array([1., .0253, np.nextafter(.05, 0.), 1e-25])
    assert volcano_log_method({}) == "numpy-v1"
    scores, cutoff = _volcano_ordinates(p, .05, volcano_log_method({}))
    np.testing.assert_array_equal(scores, -np.log10(p))
    assert cutoff == -np.log10(.05)


def test_versioned_volcano_round_trip_old_and_new(tmp_path):
    import csv
    import json
    from zipfile import ZipFile
    from phytoflow.api.chart_restore import restore_chart
    from phytoflow.charts.renderers_omics import VOLCANO_LOG10
    table, _ = mapped("volcano_plot",
                      "gene\tlog2FoldChange\tpadj\n"
                      "gA\t1\t0.049999999999999996\n"
                      "gB\t-1\t0.05\n"
                      "gC\t0.9999999999999999\t0\n"
                      "gD\t-4\t1e-42\n"
                      "gE\t2\t1")
    mgr = BioChartManager(tmp_path)
    key = mgr.store_dataset(table)["dataset_id"]
    m = {"gene": "gene", "lfc": "log2FoldChange", "padj": "padj"}
    result = mgr.render_chart(chart_id="volcano_plot",dataset_id=key,mapping=m,
                              options={"dpi": 120,"view":"near","_volcano_log10":"numpy-v1"})
    archive = mgr.resolve_render_file(result["render_id"],"zip")
    with ZipFile(archive) as z:
        parts = {name:z.read(name) for name in z.namelist()}
    doc = json.loads(parts["recipe.json"])
    assert doc["volcano_log10"] == VOLCANO_LOG10
    assert "_volcano_log10" not in doc["options"]
    assert b"\r" not in parts["recipe.json"] and b"\r\n" in parts["input_data.tsv"]
    rows = list(csv.DictReader(io.StringIO(parts["volcano_plot_plot_data.tsv"].decode("utf-8-sig")),delimiter="\t"))
    assert [r["call"] for r in rows] == ["up","other","other","down","other"]
    assert float(rows[0]["padj"]) < .05 and float(rows[1]["padj"]) == .05
    assert float(rows[2]["log2FoldChange"]) < 1 and float(rows[2]["padj"]) == 0
    assert float(rows[3]["neg_log10_display"]) == 10
    for method in [VOLCANO_LOG10, None, "next-version"]:
        mem = io.BytesIO()
        edited = dict(doc)
        if method is not None:
            edited["volcano_log10"] = method
        else:
            edited.pop("volcano_log10")
        with ZipFile(mem,"w") as z:
            for name in ("input_data.tsv","volcano_plot_plot_data.tsv"):
                z.writestr(name, parts[name])
            z.writestr("recipe.json", json.dumps(edited))
        if method == "next-version":
            with pytest.raises(ValueError, match="Unknown volcano"):
                restore_chart(mem.getvalue(),mgr)
            continue
        loaded = restore_chart(mem.getvalue(),mgr)
        again = mgr.render_chart(chart_id="volcano_plot",dataset_id=loaded["dataset"]["dataset_id"],
                                 mapping=loaded["mapping"],options=loaded["options"])
        with ZipFile(mgr.resolve_render_file(again["render_id"],"zip")) as z:
            new = json.loads(z.read("recipe.json"))
            assert new["volcano_log10"] == (method or "numpy-v1")
            assert z.read("input_data.tsv") == parts["input_data.tsv"]
            if method:
                assert z.read("volcano_plot_plot_data.tsv") == parts["volcano_plot_plot_data.tsv"]

