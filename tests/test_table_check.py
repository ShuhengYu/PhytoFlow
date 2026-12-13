"""Numerical diagnostics never authorize changes to IDs, raw data or biological decisions."""

import hashlib
import io
import json
from zipfile import ZipFile

import matplotlib.pyplot as plt
import pandas as pd
import pytest

from phytoflow.api.chart_restore import restore_chart
from phytoflow.charts.engine import BioChartManager, reproduce_from_bundle
from phytoflow.charts.renderers_omics import render_ma_plot
from phytoflow.charts.studio_common import numeric
from phytoflow.charts.table_check import derived_difference, replay_recipe

VOLCANO = "gene_id\tlog2FoldChange\tpadj\tneg_log10_display\tclipped\tcall\tpinned\r\n"
ROW = "001\t2.0\t0.01\t2.0\tFalse\tup\tFalse\r\n"
HEAT = "gene\tgroup\tmeasurement\ttransform\tvalue\r\n"
VALUE = "NA\tA\tleaf\tz\t-0.21\r\n"


def sha(content):
    return hashlib.sha256(content).hexdigest()


def test_numeric_reader_preserves_small_values_and_cutoffs():
    texts = [
        "1e-17",
        "0.05000000000000001",
        "0.049999999999999996",
        "-.5",
        "2.",
        "+1e-2",
        "0.9999999999999999",
    ]
    assert numeric(pd.Series(texts), "v").tolist() == list(map(float, texts))
    for text in ["0.9999999999999999", "1_0", "0,5", "inf", "nan", "1e900", "", "5.5"]:
        with pytest.raises(ValueError, match="row 2"):
            numeric(pd.Series([text]), "position", integer=True)


def test_module_threshold_full_precision_in_call_hover_and_download(tmp_path):
    m = BioChartManager(tmp_path)
    p = ["0.05000000000000001", "0.05", "0.049999999999999996", "1e-17"]
    t = "module\ttrait\tr\tFDR\n" + "".join(
        f"m{i}\tleaf\t-.5\t{x}\n" for i, x in enumerate(p)
    )

    def draw(text, scale):
        data = m.parse_upload(chart_id="module_trait", content_text=text)
        return m.render_chart(
            chart_id="module_trait",
            dataset_id=data["dataset_id"],
            mapping={"module": "module", "trait": "trait", "r": "r", "padj": scale},
            options={"dpi": 120},
        )

    result = draw(t, "FDR")
    assert result["stats"]["significant"] == 3
    assert p[0] in str(result["inspector"]["points"])
    rows = (
        m.resolve_render_file(result["render_id"], "table")
        .read_text(encoding="utf-8-sig")
        .splitlines()[1:]
    )
    assert [row.split("\t")[4] for row in rows] == ["0", "1", "1", "1"]
    assert [float(row.split("\t")[3]) for row in rows] == list(map(float, p))
    for alias in ["unadjusted_P", "-log10(Padj)", "P_raw", "neglog10_p"]:
        with pytest.raises(ValueError, match="raw P"):
            draw(t.replace("FDR", alias), alias)


def test_ma_matches_volcano_cutoffs_and_rejects_negative_means():
    cols = {"gene": "id", "lfc": "effect", "mean_expr": "mean", "padj": "padj"}
    frame = pd.DataFrame(
        {
            "id": ["a", "b", "c", "d"],
            "effect": ["0.9999999999999999", "1", "-1", "-1"],
            "mean": ["3", "2", "0", "0.123"],
            "padj": ["0.01", "0.049999999999999996", "0.05", "0.01"],
        }
    )
    fig, stats = render_ma_plot(frame, cols, {"top_n": 0})
    plt.close(fig)
    assert stats["n_genes"] == 4 and stats["n_up"] == stats["n_down"] == 1
    frame.loc[0, "mean"] = "-0.00001"
    with pytest.raises(ValueError, match="non-negative"):
        render_ma_plot(frame, cols, {})


def encoded(s):
    return s.encode("utf-8-sig")


def test_display_field_only():
    tiny = ROW.replace("\t2.0\tFalse", "\t2.000000000000001\tFalse")
    delta = derived_difference(
        "volcano_plot", encoded(VOLCANO + ROW + ROW), VOLCANO + ROW + tiny
    )
    assert delta["column"] == "neg_log10_display"
    assert delta["rows"] == 2 and delta["cells"] == 1 and 0 < delta["max_abs"] < 1e-14
    val = derived_difference(
        "radial_heatmap",
        encoded(HEAT + VALUE),
        HEAT + VALUE.replace(".21", ".210000000000001"),
    )
    assert val["column"] == "value" and 0 < val["max_rel"] < val["rtol"]
    assert derived_difference("other", encoded(VOLCANO + ROW), VOLCANO + tiny) is None
    assert derived_difference("volcano_plot", b"\xff", VOLCANO + tiny) is None


@pytest.mark.parametrize(
    "index,changed",
    [
        (0, "1"),
        (1, "2.000000000000001"),
        (2, "0.010000000000000002"),
        (3, "2.000000001"),
        (3, "0"),
        (3, "-2.0"),
        (3, "nan"),
        (3, "inf"),
        (3, "1e400"),
        (3, ""),
        (4, "True"),
        (5, "other"),
        (6, "True"),
    ],
)
def test_no_tolerance_for_raw_statistics_or_changed_calls(index, changed):
    cols = ROW.rstrip().split("\t")
    cols[3] = "2.000000000000001"
    cols[index] = changed
    after = VOLCANO + "\t".join(cols) + "\r\n"
    assert derived_difference("volcano_plot", encoded(VOLCANO + ROW), after) is None


@pytest.mark.parametrize(
    "old,new",
    [
        ("0", "1e-15"),
        ("1e-16", "2e-16"),
        ("1e-16", "-1e-16"),
        ("0.2", "0.20000000000001\nextra"),
        ("0.2", "0.20000000000001\tcol"),
        ("0.2", " 0.20000000000001"),
    ],
)
def test_zero_sign_relative_error_and_shape_must_be_preserved(old, new):
    before = encoded(HEAT + VALUE.replace("-0.21", old))
    assert (
        derived_difference("radial_heatmap", before, HEAT + VALUE.replace("-0.21", new))
        is None
    )


def test_raw_heat_values_and_headers_are_never_tolerated():
    before = HEAT + VALUE.replace("\tz\t", "\traw\t")
    after = before.replace(".21", ".21000000000001")
    assert derived_difference("radial_heatmap", encoded(before), after) is None
    assert derived_difference("volcano_plot", encoded(before), after) is None


def test_diagnostic_cannot_override_corruption_or_reassignment(tmp_path):
    chart = "volcano_plot"
    saved = encoded(VOLCANO + ROW)
    path = tmp_path / f"{chart}_plot_data.tsv"
    path.write_bytes(saved)
    recipe = {"plot_data_sha256": sha(saved), "input_sha256": "a" * 64}
    with pytest.raises(ValueError, match="Missing plot data checksum"):
        replay_recipe(tmp_path, chart, {}, VOLCANO + ROW, True)
    with pytest.raises(ValueError, match="outside"):
        replay_recipe(tmp_path, chart, recipe, VOLCANO + ROW.replace("001", "1"), True)
    path.write_bytes(saved + b"\n")
    with pytest.raises(ValueError, match="Saved plot table SHA-256"):
        replay_recipe(tmp_path, chart, recipe, VOLCANO + ROW, True)


def test_archive_diagnostic_and_separate_reproduction(tmp_path):
    manager = BioChartManager(tmp_path, max_datasets=1)
    data = manager.load_demo("volcano_plot")
    orig = manager.render_chart(
        chart_id="volcano_plot",
        dataset_id=data["dataset_id"],
        mapping=data["suggested_mapping"],
        options={"dpi": 120},
    )
    with ZipFile(manager.resolve_render_file(orig["render_id"], "zip")) as z:
        entries = {name: z.read(name) for name in z.namelist()}
    tab = "volcano_plot_plot_data.tsv"
    raw = entries[tab].decode("utf-8-sig").splitlines()
    row = raw[1].split("\t")
    row[3] = str(float(row[3]) + 5e-15)
    raw[1] = "\t".join(row)
    entries[tab] = encoded("\r\n".join(raw) + "\r\n")
    recipe = json.loads(entries["recipe.json"])
    recipe["plot_data_sha256"] = sha(entries[tab])
    entries["recipe.json"] = json.dumps(recipe).encode()
    buf = io.BytesIO()
    with ZipFile(buf, "w") as z:
        for name, content in entries.items():
            z.writestr(name, content)
    spec = restore_chart(buf.getvalue(), manager)
    result = manager.render_chart(
        chart_id=spec["chart_id"],
        dataset_id=spec["dataset"]["dataset_id"],
        mapping=spec["mapping"],
        options=spec["options"],
    )
    assert result["input_sha256"] == orig["input_sha256"]
    assert result["plot_data_sha256"] != recipe["plot_data_sha256"]
    assert result["derived_comparison"]["cells"] == 1
    assert manager._references
    manager.load_demo("pie_donut")
    assert not manager._references
    for file in ("input_data.tsv", tab):
        (tmp_path / file).write_bytes(entries[file])
    mode = tmp_path / "output"
    src = tmp_path / "input_data.tsv"
    with pytest.raises(ValueError, match="Strict replay stopped"):
        reproduce_from_bundle(src, recipe, mode)
    assert not mode.exists()
    reproduce_from_bundle(src, recipe, mode, allow_derived_roundoff=True)
    details = json.loads((mode / "recipe.json").read_bytes())
    marker = details["derived_comparison"]
    assert (
        details["plot_data_sha256"]
        == marker["replayed_sha256"]
        == orig["plot_data_sha256"]
    )
    assert marker["saved_sha256"] == recipe["plot_data_sha256"] == sha(entries[tab])
    src.write_bytes(entries["input_data.tsv"] + b"\n")
    with pytest.raises(ValueError, match="input_data.tsv has changed"):
        reproduce_from_bundle(src, recipe, mode, allow_derived_roundoff=True)
