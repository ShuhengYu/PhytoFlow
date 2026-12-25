"""Import BioChart data and settings only. Always render using the installed application."""

from __future__ import annotations

import csv
import io
import math
import re

import pandas as pd
from fastapi import HTTPException, Request
from starlette.concurrency import run_in_threadpool

from phytoflow.api.evidence import binary_input, user_errors
from phytoflow.charts.case_library import CASE_EDITION, CASES
from phytoflow.charts.io_parser import MAX_CELLS, MAX_COLS, MAX_ROWS, ParsedTable
from phytoflow.charts.renderers_omics import volcano_log_method
from phytoflow.charts.specs import CHART_SPEC_MAP
from phytoflow.charts import layouts
from phytoflow.charts.style import JOURNAL_PALETTES, STYLE_DEFAULTS, style_options
from phytoflow.core.archive_data import DataArchive, json_object
from phytoflow.evidence.inputs import safe_name

MIB = 1024 * 1024
LIMIT = 48 * MIB


def _input(raw, shape):
    if (
        not isinstance(shape, list)
        or len(shape) != 2
        or any(type(s) is not int for s in shape)
        or not 1 <= shape[0] <= MAX_ROWS
        or not 1 <= shape[1] <= MAX_COLS
        or shape[0] * shape[1] > MAX_CELLS
    ):
        raise ValueError("输入表尺寸异常 / Unsupported input dimensions.")
    reader = csv.reader(io.StringIO(raw.decode("utf-8"), newline=""), delimiter="\t", strict=True)
    try:
        header = next(reader, [])
        if (
            len(header) != shape[1]
            or len(set(header)) != len(header)
            or any(not c or len(c) > 512 or re.search(r"[\x00-\x1f]", c) for c in header)
        ):
            raise ValueError("输入列名异常 / Invalid column names.")
        rows = []
        for row in reader:
            if (
                len(rows) >= shape[0]
                or len(row) != shape[1]
                or any("\x00" in c or len(c) > 32768 for c in row)
            ):
                raise ValueError("输入表不完整 / Invalid input record.")
            rows.append(row)
        if len(rows) != shape[0]:
            raise ValueError("数据行数不符 / Unexpected row count.")
        return pd.DataFrame(rows, columns=header, dtype=str)
    except csv.Error as exc:
        raise ValueError("无效的制表符文件 / Invalid tabular data.") from exc


def _mapping(spec, provided, columns):
    if not isinstance(provided, dict) or set(provided) - {r.key for r in spec.roles}:
        raise ValueError("列映射与当前版本不匹配 / Incompatible column mapping.")
    result = {}
    for role in spec.roles:
        value = provided.get(role.key)
        if role.kind.startswith("multi_"):
            if value is None:
                value = []
            if (
                not isinstance(value, list)
                or any(not isinstance(c, str) or c not in columns for c in value)
                or len(value) != len(set(value))
            ):
                raise ValueError("Invalid multiple-column mapping.")
        else:
            if value is None:
                value = ""
            if not isinstance(value, str) or (value and value not in columns):
                raise ValueError("Unknown mapped column.")
        if role.required and not value:
            raise ValueError(f"映射缺失 / Missing mapping: {role.key}.")
        result[role.key] = value
    return result


def _options(spec, raw):
    if not isinstance(raw, dict) or len(raw) > 128:
        raise ValueError("Invalid options.")
    result = {}
    ranges = {
        "dpi": (120, 600, 300),
        "width": (4, 16, 7.6),
        "height": (3.2, 14, 5.2),
        "font_size": (7, 18, 10),
    }
    choices = {o.key: o for o in spec.options}
    base = {"palette", "title", "xlabel", "ylabel", "style_schema", *STYLE_DEFAULTS}
    if layouts.modern(raw):
        base.update(layouts.FIELDS)
        ranges = {"dpi": ranges["dpi"]}
    unknown = set(raw) - {"width", "height", "font_size"} - set(ranges) - set(choices) - base - {"order", "focus", "_job_chrom_lengths"}
    if unknown:
        raise ValueError("参数版本不兼容 / Unsupported options: " + ", ".join(sorted(unknown))[:140])
    result.update(style_options(raw))
    for key, (lo, hi, default) in ranges.items():
        v = raw.get(key, default)
        if type(v) not in (int, float) or not lo <= v <= hi or (key == "dpi" and int(v) != v):
            raise ValueError("Invalid " + key)
        result[key] = v
    if not layouts.modern(raw):
        result["palette"] = raw.get("palette", "nature")
    if result["palette"] not in JOURNAL_PALETTES:
        raise ValueError("Unknown colour palette.")
    for key in ["title", "xlabel", "ylabel", *choices]:
        opt = choices.get(key)
        v = raw.get(key, opt.default if opt else "")
        kind = opt.input_type if opt else "text"
        if kind == "number":
            if (
                type(v) not in (int, float)
                or not math.isfinite(v)
                or (opt.min_val is not None and v < opt.min_val)
                or (opt.max_val is not None and v > opt.max_val)
                or (opt.step == 1 and int(v) != v)
            ):
                raise ValueError("Invalid number for " + key)
        elif kind == "checkbox" and type(v) is not bool:
            raise ValueError("Invalid flag for " + key)
        elif kind == "select" and v not in dict(opt.choices):
            raise ValueError("Invalid choice for " + key)
        elif kind == "text":
            if not isinstance(v, str) or len(v) > (
                30000 if key in {"genes", "pin_genes"} else 1024 if opt else 120
            ):
                raise ValueError("Invalid text for " + key)
            printable = v.translate({9: 32, 10: 32, 13: 32}) if key == "genes" else v
            if not printable.isprintable():
                raise ValueError("Invalid text for " + key)
        result[key] = v
    return result


def restore_chart(raw, manager):
    if len(raw) > LIMIT:
        raise ValueError("绘图 ZIP 超过 48 MiB / Chart ZIP exceeds 48 MiB.")
    with DataArchive(raw) as arc:
        recipe = json_object(arc.read("recipe.json", 2 * MIB))
        chart = recipe.get("chart_id")
        if not isinstance(chart, str) or chart not in CHART_SPEC_MAP:
            raise ValueError("当前版本不支持此图 / Unsupported chart type.")
        spec = CHART_SPEC_MAP[chart]
        if recipe.get("import_warnings") or not recipe.get("input_sha256"):
            raise ValueError("原始输入缺少校验值或曾被截断，请重新导入 / Restore from an intact input.")
        buf = arc.read("input_data.tsv", 64 * MIB, recipe["input_sha256"])
        expected = recipe.get("plot_data_sha256")
        reference = None
        if expected or spec.strict_mapping:
            if not expected:
                raise ValueError("缺少图中表校验值 / Missing plotted table digest.")
            reference = arc.read(chart + "_plot_data.tsv", 48 * MIB, expected)
    layouts.check_recipe(recipe)
    opts = _options(spec, recipe.get("options"))
    if chart == "corr_heatmap" and "p_adjust" not in recipe["options"]:
        # Preserve unadjusted legacy stars on explicit replay.
        opts["p_adjust"] = "raw"
    df = _input(buf, recipe.get("table_shape"))
    mapping = _mapping(spec, recipe.get("mapping"), df.columns)
    version = recipe.get("phytoflow_version")
    if not isinstance(version, str) or not re.fullmatch(r"[A-Za-z0-9.+_-]{1,40}", version):
        raise ValueError("缺少有效版本信息 / Missing software version.")
    meta = recipe.get("source_meta") or {}
    if not isinstance(meta, dict) or len(meta) > 256:
        raise ValueError("Invalid source details.")
    restored = {"restored_version": version, "restored_input": recipe["input_sha256"]}
    if chart == "interaction_network" and meta.get("wgcna") is True:
        if opts["directed"]:
            raise ValueError("WGCNA co-expression edges must be undirected.")
        restored["wgcna"] = True
    if chart == "volcano_plot":
        restored["volcano_log10"] = volcano_log_method(recipe)
    for field in ("rank_only", "self_comparison", "demo"):
        if meta.get(field) is True:
            restored[field] = True
    if recipe.get("source_kind") == "demo":
        restored["demo"] = True
    case_id = meta.get("case_id")
    if (isinstance(case_id, str) and CASES.get(case_id, {}).get("chart_id") == chart
            and meta.get("case_edition") == CASE_EDITION):
        # A supplied label is insufficient to authenticate an example. Retain
        # library links only for a byte-identical local, normalized case input.
        known = manager.case_table(case_id)
        if known.df.to_csv(sep="\t", index=False, lineterminator="\r\n").encode("utf-8") == buf:
            restored.update(known.source_meta)
    sizes = recipe["options"].get("_job_chrom_lengths")
    if sizes is not None:
        if (
            not isinstance(sizes, dict)
            or len(sizes) > 20000
            or not all(len(k) <= 256 and type(v) in (int, float) and 0 < v <= 1e13 for k, v in sizes.items())
        ):
            raise ValueError("Invalid chromosome lengths.")
        restored["chrom_lengths"] = sizes
    name = safe_name(str(recipe.get("source_filename") or "input_data.tsv"))
    table = ParsedTable(df, name, "utf-8", "\\t", source_kind="bundle", source_meta=restored)
    return {
        "chart_id": chart,
        "dataset": manager.store_dataset(table, chart, reference=reference),
        "mapping": mapping,
        "options": opts,
        "original": {
            "version": version,
            "input_sha256": recipe["input_sha256"],
            "plot_data_sha256": expected,
        },
    }


def install_restore(app, manager):
    @app.post("/api/charts/reopen")
    async def reopen(request: Request):
        raw = await binary_input(request, LIMIT)
        with user_errors():
            return await run_in_threadpool(restore_chart, raw, manager)

    @app.post("/api/charts/reopen/{render_id}")
    def recent(render_id: str):
        with manager.borrow_file(render_id, "zip") as f:
            if not f or not render_id.startswith("ch_"):
                raise HTTPException(404, "此图已过期，请打开保存的 ZIP / Open the saved ZIP instead.")
            with user_errors(), f.open("rb") as stream:
                raw = stream.read(LIMIT + 1)
        with user_errors():
            return restore_chart(raw, manager)
