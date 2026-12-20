"""Physical acceptance, schema boundaries and legacy behaviour of the public chart engine."""
import io
import json
import re
import zipfile
import zlib
from xml.etree import ElementTree

import matplotlib.pyplot as plt
from PIL import Image
import pytest

from phytoflow.api.chart_restore import restore_chart
from phytoflow.charts import layouts
from phytoflow.charts.categories import CATEGORIES, check_catalog, index_categories
from phytoflow.charts.engine import BioChartManager, reproduce_from_bundle
from phytoflow.charts.legacy import LEGACY
from phytoflow.charts.style import get_cmap, get_palette, publication_rc, style_options


def test_duplicate_and_missing_charts_fail_closed():
    with pytest.raises(ValueError, match="Duplicate"):
        index_categories([*CATEGORIES, CATEGORIES[0]])
    with pytest.raises(ValueError, match="Duplicate"):
        index_categories([*CATEGORIES, type(CATEGORIES[0])("07", "", "", ("ecdf",))])
    with pytest.raises(ValueError, match="chart IDs"):
        check_catalog([key for group in CATEGORIES[:-1] for key in group.charts])


def test_historical_names_keep_their_exact_palette_and_type_rules():
    original = dict(default="#E64B35", molecular_plant="#09695B", plant_physiology="#386A3E",
                    nar="#205DAC", nature_minimal="#39739D")
    assert LEGACY.keys() == {"legacy/" + k for k in original}
    for old, first in original.items():
        opts = dict(theme=old, palette="nature")
        assert get_palette(opts)[0] == first
        assert get_palette(dict(opts, theme="legacy/"+old)) == get_palette(opts)
        with publication_rc(7, old, options=opts):
            assert plt.rcParams["legend.fontsize"] == 7.5
    assert get_palette("nature")[0] == "#E64B35"


@pytest.mark.parametrize("opts", [
    {"style_schema": None}, {"style_schema": 2.0}, {"style_schema": 3}, {"layout_preset": "cell"},
    {"style_schema": 2, "theme": "nar"}, {"style_schema": 2, "font_size": True},
    {"style_schema": 2, "width_mm": 0}, {"style_schema": 2, "axis_width": -1},
    {"style_schema": 2, "layout_preset": "unknown"}, {"style_schema": 2, "palette_mode": "nature"},
    {"style_schema": 2, "palette_mode": "custom", "custom_colors": "#f00"},
    {"style_schema": 2, "palette_mode": "custom", "custom_colors": "#112233,"},
    {"style_schema": 2, "palette_mode": "custom"}, {"style_schema": 2, "custom_colors": "#112233"},
])
def test_invalid_settings_are_never_reinterpreted(opts):
    with pytest.raises(ValueError):
        style_options(opts)


def test_palette_and_layout_are_independent():
    for theme in ("nature", "science", "cell"):
        settings = dict(style_schema=2, layout_preset=theme, palette="nature")
        assert get_palette(settings) == list(layouts.OKABE_ITO)
        assert get_palette(settings)[-1] == "#000000"
        assert get_cmap(settings, fallback="rainbow") == "viridis"
        assert get_cmap(settings, diverging=True) == "RdBu_r"
    opts = style_options(dict(style_schema=2, layout_preset="science", width_mm=121, palette_mode="custom",
                              custom_colors=" #ffffff, #feFeFE, #073C2D "))
    assert opts["layout_preset"] == "science" and opts["width_mm"] == 121
    assert get_palette(opts, 4) == ["#FFFFFF", "#FEFEFE", "#073C2D", "#FFFFFF"]
    assert len(layouts.color_warnings(get_palette(opts, 3))) == 2
    assert get_cmap(opts).name == "biochart_custom"
    with publication_rc(options={"style_schema": 2, "layout_preset": "nature"}):
        assert plt.rcParams["legend.fontsize"] == plt.rcParams["xtick.labelsize"] == 6
        assert plt.rcParams["ytick.labelsize"] == 6
        assert plt.rcParams["axes.labelsize"] == 7
        assert plt.rcParams["axes.titlesize"] == 8
        assert plt.rcParams["axes.linewidth"] == .5
        assert plt.rcParams["lines.linewidth"] == .75


def pdf_sizes(pdf):
    box = re.search(rb"/MediaBox\s*\[\s*0\s+0\s+([\d.]+)\s+([\d.]+)\s*\]", pdf)
    assert box
    sizes = set()
    for stream in re.findall(rb"\bstream\r?\n(.*?)\r?\nendstream", pdf, re.S):
        try:
            stream = zlib.decompress(stream)
        except zlib.error:
            pass
        sizes.update(map(float, re.findall(rb"/F\d+\s+([\d.]+)\s+Tf\b", stream)))
    return tuple(float(x)*25.4/72 for x in box.groups()), sizes


@pytest.mark.parametrize("layout,mm,sizes", [
    ("nature", 89, (6, 7, 8)), ("nature", 136, (6, 7, 8)), ("nature", 183, (6, 7, 8)),
    ("science", 55, (7, 8, 9)), ("science", 85, (7, 8, 9)), ("science", 114, (7, 8, 9)),
    ("science", 174, (7, 8, 9)), ("cell", 85, (7, 8, 9)), ("cell", 130, (7, 8, 9)),
    ("cell", 174, (7, 8, 9)),
])
def test_final_pdf_svg_png_and_import_keep_dimensions(tmp_path, layout, mm, sizes):
    manager = BioChartManager(tmp_path)
    data = manager.load_demo("grouped_bar")
    opts = dict(style_schema=2, layout_preset=layout, width_mm=mm, height_mm=110, dpi=120)
    result = manager.render_chart(chart_id="grouped_bar", dataset_id=data["dataset_id"],
                                  mapping=data["suggested_mapping"], options=opts)
    archive = manager.resolve_render_file(result["render_id"], "zip")
    with zipfile.ZipFile(archive) as z:
        recipe = json.loads(z.read("recipe.json"))
        assert recipe["style_schema"] == recipe["options"]["style_schema"] == 2
        assert recipe["layout"]["font_stack"]
        physical, actual = pdf_sizes(z.read("grouped_bar.pdf"))
        assert physical == pytest.approx([mm, 110], abs=.001)
        assert set(sizes) <= actual
        svg = ElementTree.fromstring(z.read("grouped_bar.svg"))
        assert float(svg.attrib["width"].removesuffix("pt"))*25.4/72 == pytest.approx(mm, abs=.001)
        assert svg.findall(".//{http://www.w3.org/2000/svg}text")
        image = Image.open(io.BytesIO(z.read("grouped_bar.png")))
        assert image.width == pytest.approx(mm*120/25.4, abs=1.01)
        assert "runtime/phytoflow/charts/legacy/__init__.py" in z.namelist()
    reopened = restore_chart(archive.read_bytes(), manager)
    assert reopened["options"]["width_mm"] == mm
    assert reopened["options"]["layout_preset"] == layout
    assert reopened["options"]["font_size"] == sizes[0]
    with pytest.raises(ValueError, match="style_schema"):
        layouts.check_recipe(dict(recipe, style_schema=1))
    with pytest.raises(ValueError, match="disagree"):
        layouts.check_recipe(dict(recipe, options=dict(recipe["options"], width=16)))
    if layout == "nature" and mm == 89:
        output = reproduce_from_bundle(archive.parent/"input_data.tsv", recipe, tmp_path/"replay")
        with open(output["png"], "rb") as replay:
            assert replay.read() == (archive.parent/"grouped_bar.png").read_bytes()
