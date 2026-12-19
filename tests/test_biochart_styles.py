"""Publication controls across the live render, ZIP import and standalone replay paths."""

import json
from pathlib import Path
from zipfile import ZipFile

import matplotlib.pyplot as plt
import pytest
from matplotlib.colors import to_hex

from phytoflow.api.chart_restore import _options, restore_chart
from phytoflow.charts.engine import ALL_RENDERERS, BioChartManager, reproduce_from_bundle
from phytoflow.charts.specs import CHART_SPEC_MAP, CHART_SPECS
from phytoflow.charts.studio_common import options as studio_options
from phytoflow.charts.style import STYLE_DEFAULTS, THEMES, get_cmap, get_palette, publication_rc, style_options

COLORS = "#0F766E,#D97706,#2563EB"


@pytest.mark.parametrize("bad", [
    {"theme": "missing"}, {"theme": []}, {"legend_pos": "floating"},
    {"legend_ncol": -1}, {"legend_ncol": 7}, {"legend_ncol": True}, {"legend_ncol": 1.5},
    {"x_label_angle": 10}, {"x_label_angle": False}, {"custom_colors": "#01a,red"},
    {"custom_colors": "#00FFFF,"}, {"custom_colors": "#GGHHII"}, {"custom_colors": ["#123"]},
])
def test_invalid_style_rejected_on_render_import_and_studio(bad):
    spec = CHART_SPEC_MAP["sample_map"]
    for validate in (style_options, lambda x: _options(spec, x), lambda x: studio_options(spec, x)):
        with pytest.raises(ValueError, match=next(iter(bad))):
            validate(bad)


def test_legacy_defaults_and_color_order():
    assert style_options({}) == STYLE_DEFAULTS
    restored = _options(CHART_SPEC_MAP["grouped_bar"], {"palette": "science"})
    assert style_options(restored) == STYLE_DEFAULTS
    assert get_palette(restored) == get_palette("science")
    opts = dict(restored, custom_colors=" #0F766E, #D97706, #2563EB ")
    assert get_palette(opts, 4) == COLORS.split(",") + ["#0F766E"]
    cmap = get_cmap(opts, diverging=True)
    assert [to_hex(cmap(x)) for x in (0., 1.)] == ["#0f766e", "#2563eb"]


def demo_figure(tmp_path, chart, **options):
    manager = BioChartManager(tmp_path)
    ds = manager.load_demo(chart)
    table = manager.get_dataset(ds["dataset_id"])
    with publication_rc(theme=options.get("theme", "default")):
        fig, _ = ALL_RENDERERS[chart](table.df, ds["suggested_mapping"], options)
        fig.canvas.draw()
    return fig


@pytest.mark.parametrize("pos", ["auto", "top", "bottom", "right", "none"])
def test_legend_geometry_and_manual_angle(tmp_path, pos):
    fig = demo_figure(tmp_path, "grouped_bar", theme="nature_minimal", custom_colors=COLORS,
                      x_label_angle="60", legend_pos=pos, legend_ncol=2)
    try:
        ax = fig.axes[0]
        assert all(t.get_rotation() == 60 and t.get_ha() == "right" for t in ax.get_xticklabels())
        assert [to_hex(c.patches[0].get_facecolor()).upper() for c in ax.containers
                if hasattr(c, "patches")] == COLORS.split(",")
        leg = ax.get_legend()
        if pos == "none":
            assert leg is None
            return
        assert not leg.get_frame_on()
        assert len({round(t.get_window_extent().x0) for t in leg.texts}) == 2
        box = leg.get_window_extent()
        if pos == "top":
            assert ax.bbox.y1 < box.y0 < box.y1 < ax.title.get_window_extent().y0
        elif pos == "bottom":
            assert box.y1 < ax.xaxis.label.get_window_extent().y0
        else:
            assert box.x0 > ax.bbox.x1
    finally:
        plt.close(fig)


@pytest.mark.parametrize("chart", ["violin_box", "box_jitter"])
def test_auto_angle_on_long_labels(tmp_path, chart):
    fig = demo_figure(tmp_path, chart, width=4.8, x_label_angle="auto")
    try:
        ticks = fig.axes[0].get_xticklabels()
        assert all(t.get_rotation() in (30, 45) and t.get_ha() == "right" for t in ticks)
        assert all(a.get_window_extent().x1 < b.get_window_extent().x0 for a, b in zip(ticks, ticks[1:]))
    finally:
        plt.close(fig)


@pytest.mark.parametrize("index,spec", list(enumerate(CHART_SPECS)), ids=[s.id for s in CHART_SPECS])
def test_all_styled_bundles_reopen_and_replay_pixel_identically(tmp_path, index, spec):
    manager = BioChartManager(tmp_path)
    ds = manager.load_demo(spec.id)
    options = dict(dpi=120, palette="science", theme=list(THEMES)[index % 5],
                   legend_pos=("top", "right", "bottom", "none", "auto")[index % 5],
                   legend_ncol=index % 7, x_label_angle=("auto", 0, "30", 45, 60, "90")[index % 6],
                   custom_colors=COLORS)
    result = manager.render_chart(chart_id=spec.id, dataset_id=ds["dataset_id"],
                                  mapping=ds["suggested_mapping"], options=options)
    bundle = manager.resolve_render_file(result["render_id"], "zip")
    restored = restore_chart(bundle.read_bytes(), manager)
    assert style_options(restored["options"]) == style_options(options)
    with ZipFile(bundle) as z:
        recipe = json.loads(z.read("recipe.json"))
        for key in STYLE_DEFAULTS:
            assert recipe["options"][key] == options[key]
        original = z.read(spec.id + ".png")
        # Dense scatter layers are rasterized inside the SVG. Check their
        # source artists directly instead of relying on vector colour strings.
        if spec.id in {"ma_plot", "gwas_manhattan", "gwas_qq"}:
            fig = demo_figure(tmp_path, spec.id, **options)
            try:
                assert "#0f766e" in {to_hex(c) for layer in fig.axes[0].collections
                                     if layer.get_rasterized() for c in layer.get_facecolors()}
            finally:
                plt.close(fig)
        elif spec.id not in {"module_trait", "cluster_heatmap"}:
            assert b"#0f766e" in z.read(spec.id + ".svg").lower()
    replay = reproduce_from_bundle(bundle.parent / "input_data.tsv", recipe, tmp_path / "replay")
    assert Path(replay["png"]).read_bytes() == original
    assert json.loads(Path(replay["recipe"]).read_text(encoding="utf8"))["options"] == recipe["options"]
