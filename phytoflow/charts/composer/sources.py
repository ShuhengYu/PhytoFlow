"""Read-only source snapshots. Runtime code from chart ZIPs is never extracted."""

from __future__ import annotations

import codecs
from dataclasses import dataclass
from pathlib import Path
import re
import tempfile

from phytoflow.api.chart_restore import _input, _mapping, _options
from phytoflow.charts import engine, layouts
from phytoflow.charts.renderers_omics import volcano_log_method
from phytoflow.charts.specs import CHART_SPEC_MAP
from phytoflow.charts.studio_common import options as studio_options
from phytoflow.core.archive_data import DataArchive, digest

from . import svg
from .policy import (MIB, POLICY, PRIVATE, SHA, ComposerError, budget, canonical, check_private,
                     metadata, require)

_BAD = "单图材料不完整或不一致，请重新绘图 / Inconsistent chart files. Render the chart again."
_LIMITS = {"svg": 10*MIB, "zip": 48*MIB, "recipe": 2*MIB, "table": 48*MIB, "input": 64*MIB}
_META_FLAGS = ("wgcna", "rank_only", "self_comparison", "demo")


@dataclass(frozen=True)
class Source:
    vector: svg.Vector
    original: str
    original_size: int
    original_recipe: str | None = None
    params: bytes = b""
    inputs: bytes = b""
    table: bytes = b""
    imported: bool = False
    private: bool = False

    @property
    def size(self):
        return len(self.vector.data) + len(self.params) + len(self.inputs) + len(self.table)

    @property
    def recipe(self):
        return metadata(self.params, "recipe") if self.params else {}

    @property
    def kind(self):
        return "biochart" if self.params else "static_svg"

    @property
    def demo(self):
        if not self.params:
            return None
        recipe = self.recipe
        return recipe["source_kind"] == "demo" or recipe["source_meta"].get("demo") is True

    def bindings(self):
        result = dict(kind=self.kind, clean_sha256=self.vector.sha)
        if self.params:
            result.update(recipe_sha256=digest(self.params), input_sha256=digest(self.inputs))
        if self.table:
            result.update(plot_data_sha256=digest(self.table))
        return result

    def record(self):
        return dict(**self.bindings(), source_sha256=self.original, source_bytes=self.original_size,
                    original_recipe_sha256=self.original_recipe, view_box=list(self.vector.view_box),
                    dimensions_mm=list(self.vector.dimensions), policy_version=POLICY,
                    demo=self.demo, chart_id=self.recipe.get("chart_id"),
                    capabilities={"rerender": bool(self.params)}, style=self.style())

    def style(self):
        recipe = self.recipe
        return {"style_schema": recipe.get("style_schema", 1) if recipe else None,
                "palette": recipe.get("options", {}).get("palette"), **recipe.get("layout", {})}

    def summary(self, source_id):
        warnings = []
        if not self.params:
            warnings.append("静态 SVG 只能重组，来源未知 / Static SVG. Compose only, provenance unknown.")
        if self.imported:
            warnings.append("外部配方的来源未经认证 / Imported claims are unverified.")
        if self.demo:
            warnings.append("含演示数据 / Contains demonstration data.")
        if self.private:
            warnings.append("表中含路径或地址，已停用配方 ZIP / Table contains paths or addresses. ZIP disabled.")
        return dict(source_id=source_id, warnings=warnings, imported=self.imported, **self.record())

    def members(self):
        files = {"source.svg": self.vector.data, "source.json": canonical(self.record())}
        if self.params:
            files.update({"recipe.json": self.params, "input_data.tsv": self.inputs})
        if self.table:
            files[self.recipe["chart_id"] + "_plot_data.tsv"] = self.table
        return files


def static(raw):
    return Source(svg.clean(raw), digest(raw), len(raw))


def _valid(condition, field="recipe"):
    require(condition, field, "chart", _BAD)


def chart_type(recipe):
    chart = recipe.get("chart_id")
    _valid(isinstance(chart, str) and chart in CHART_SPEC_MAP and chart in engine.ALL_RENDERERS, "chart_id")
    return chart


def _method_meta(recipe, chart, options):
    supplied = recipe.get("source_meta", {})
    _valid(isinstance(supplied, dict) and len(supplied) <= 256, "source_meta")
    meta = {}
    for name in _META_FLAGS:
        if name in supplied:
            _valid(type(supplied[name]) is bool, "source_meta")
            meta[name] = supplied[name]
    if chart == "interaction_network" and meta.get("wgcna"):
        _valid(not options.get("directed"), "directed")
    sizes = options.get("_job_chrom_lengths")
    if sizes is not None:
        _valid(isinstance(sizes, dict) and len(sizes) <= 20000 and
               all(0 < len(k) <= 256 and k.isprintable() and type(v) in (int, float)
                   and 0 < v <= 1e13 for k, v in sizes.items()), "_job_chrom_lengths")
        if "chrom_lengths" in supplied:
            _valid(supplied["chrom_lengths"] == sizes, "_job_chrom_lengths")
    return meta


def _settings(recipe, spec):
    layouts.check_recipe(recipe)
    opts = recipe["options"]
    checked = _options(spec, opts)
    for name in ("dpi", "font_size"):
        _valid(type(recipe[name]) in (int, float) and recipe[name] == opts.get(name), name)
    for name in ("order", "focus"):
        text = opts.get(name, "")
        _valid(isinstance(text, str) and len(text) <= (512 if name == "order" else 120) and
               (not text or text.isprintable()), name)
    if spec.strict_mapping:
        studio_options(spec, opts)
    if spec.id == "corr_heatmap" and "p_adjust" not in opts:
        opts = dict(opts, p_adjust="raw")
    if spec.id == "interaction_network" and recipe.get("source_meta", {}).get("wgcna"):
        _valid(checked["directed"] is False, "directed")
    # Only replay the original supported options. Inserting current defaults
    # into a legacy recipe can change how peak ties are resolved.
    return opts


def _layout(recipe, options):
    saved = recipe.get("layout")
    _valid(isinstance(saved, dict), "layout")
    approved = layouts.details(options)
    for field in ("preset", "width_mm", "height_mm", "requested_font", "font_sizes_pt", "axis_pt",
                  "line_pt", "categorical", "sequential", "diverging"):
        _valid(saved.get(field) == approved[field], "layout")
    stack = saved.get("font_stack")
    _valid(isinstance(stack, list) and 1 <= len(stack) <= 12 and
           all(isinstance(x, str) and x in svg.FONT_NAMES for x in stack), "font_stack")
    # Local font substitution is checked again when the new page is laid out.
    return dict(approved, font_stack=stack, warnings=[])


def _validated(recipe, inputs, table):
    chart = chart_type(recipe)
    spec = CHART_SPEC_MAP[chart]
    _valid(not recipe.get("import_warnings") and digest(inputs) == recipe.get("input_sha256"), "input_data.tsv")
    _valid(not recipe.get("missing_glyphs"), "missing_glyphs")
    _valid(type(recipe.get("phytoflow_version")) is str and
           re.fullmatch(r"[0-9]+\.[0-9]+(?:\.[0-9]+)?[A-Za-z0-9.+_-]{0,24}", recipe["phytoflow_version"]),
           "phytoflow_version")
    expected = recipe.get("plot_data_sha256")
    if expected is not None or spec.strict_mapping or table:
        _valid(table.startswith(codecs.BOM_UTF8) and len(table) > len(codecs.BOM_UTF8) and
               digest(table) == expected and b"\x00" not in table, "plot_data_sha256")
    budget(len(inputs) <= _LIMITS["input"] and len(table) <= _LIMITS["table"], "tables")
    frame = _input(inputs, recipe.get("table_shape"))
    mapping = recipe.get("mapping")
    normalized = _mapping(spec, mapping, frame.columns)
    if spec.strict_mapping:
        used = [column for item in normalized.values() for column in (item if isinstance(item, list) else [item]) if column]
        _valid(len(set(used)) == len(used), "mapping")
    options = _settings(recipe, spec)
    kind = recipe.get("source_kind", "unknown")
    _valid(isinstance(kind, str), "source_kind")
    if kind not in ("demo", "upload", "paste", "job", "bundle", "anchors"):
        kind = "unknown"
    keep = {k: recipe[k] for k in ("chart_id", "mapping", "dpi", "font_size", "input_sha256",
                                   "table_shape", "phytoflow_version")}
    keep.update(options=options, source_kind=kind, source_meta=_method_meta(recipe, chart, options),
                source_filename="input_data.tsv", import_warnings=[], style_schema=recipe.get("style_schema", 1))
    if layouts.modern(options):
        keep["layout"] = _layout(recipe, options)
    if chart == "volcano_plot":
        keep["volcano_log10"] = volcano_log_method(recipe)
    if expected:
        keep["plot_data_sha256"] = expected
    check_private(keep, "recipe")
    private = any(PRIVATE.search(item.decode("utf-8-sig")) for item in (inputs, table))
    raw = canonical(keep)
    budget(len(raw) <= _LIMITS["recipe"], "recipe")
    return raw, private


def _validate(recipe, inputs, table):
    try:
        return _validated(recipe, inputs, table)
    except ComposerError:
        raise
    except (ValueError, AttributeError, TypeError, KeyError, OverflowError, IndexError) as exc:
        raise ComposerError("chart", "recipe", _BAD) from exc


def chart_snapshot(files, expected):
    for name in ("svg", "recipe", "zip", "table"):
        data = files.get(name)
        if name != "table" or data is not None:
            _valid(isinstance(data, bytes) and data, name)
            budget(len(data) <= _LIMITS[name], name)
    recipe = metadata(files["recipe"], "recipe")
    chart = chart_type(recipe)
    _valid(recipe.get("input_sha256") == expected, "input_sha256")
    try:
        with DataArchive(files["zip"]) as arc:
            _valid(arc.read("recipe.json", _LIMITS["recipe"]) == files["recipe"], "recipe")
            _valid(arc.read(chart + ".svg", _LIMITS["svg"]) == files["svg"], "svg")
            inputs = arc.read("input_data.tsv", _LIMITS["input"], expected)
            name = chart + "_plot_data.tsv"
            table = b""
            if name in arc.zip.namelist() or files.get("table") is not None:
                table = arc.read(name, _LIMITS["table"], recipe.get("plot_data_sha256"))
                _valid(table == files.get("table"), "table")
    except ValueError as exc:
        raise ComposerError("chart_zip", "zip", _BAD) from exc
    params, private = _validate(recipe, inputs, table)
    vector = svg.clean(files["svg"], registered=True)
    return Source(vector, digest(files["svg"]), len(files["svg"]), digest(files["recipe"]),
                  params, inputs, table, private=private)


def from_members(files):
    """No declaration in a received ZIP can enable the Matplotlib XML exception."""
    data = files["source.svg"]
    vector = svg.clean(data)
    _valid(vector.data == data, "source.svg")
    record = metadata(files["source.json"], "source.json")
    raw_sha = record.get("source_sha256")
    size = record.get("source_bytes")
    _valid(isinstance(raw_sha, str) and SHA.fullmatch(raw_sha) and type(size) is int and 0 < size <= _LIMITS["svg"],
           "source.json")
    source = Source(vector, raw_sha, size, imported=True)
    if "recipe.json" in files:
        original = record.get("original_recipe_sha256")
        _valid(isinstance(original, str) and SHA.fullmatch(original), "original_recipe_sha256")
        recipe = metadata(files["recipe.json"], "recipe")
        chart = chart_type(recipe)
        table = files.get(chart + "_plot_data.tsv", b"")
        inputs = files["input_data.tsv"]
        params, private = _validate(recipe, inputs, table)
        _valid(not private and params == files["recipe.json"], "recipe")
        source = Source(vector, raw_sha, size, original, params, inputs, table, imported=True)
    _valid(files == source.members(), "source.json")
    return source


def rerender(source, parent):
    """Rebuild chart data only. No file name or code is taken from an archive."""
    recipe = source.recipe
    chart = chart_type(recipe)
    _valid(_validate(recipe, source.inputs, source.table)[0] == source.params)
    try:
        with tempfile.TemporaryDirectory(dir=parent, prefix="composer_") as temp:
            base = Path(temp)
            read = base / "inputs"
            read.mkdir(mode=0o700)
            (read / "recipe.json").write_bytes(source.params)
            (read / "input_data.tsv").write_bytes(source.inputs)
            if source.table:
                (read / (chart + "_plot_data.tsv")).write_bytes(source.table)
            # The engine takes MPL_RENDER_LOCK itself and checks both data hashes.
            files = engine.reproduce_from_bundle(read / "input_data.tsv", recipe, base / "output",
                                                 allow_derived_roundoff=False)
            fresh = {}
            for key in ("svg", "zip", "recipe", "table"):
                if key == "table" and key not in files:
                    continue
                path = Path(files[key])
                _valid(not path.is_symlink() and path.resolve().parent == (base / "output").resolve(), key)
                budget(path.stat().st_size <= _LIMITS[key], key)
                fresh[key] = path.read_bytes()
            result = chart_snapshot(fresh, digest(source.inputs))
            _valid(result.table == source.table and result.inputs == source.inputs, "table")
            return Source(result.vector, result.original, result.original_size, result.original_recipe,
                          result.params, source.inputs, source.table, source.imported, source.private)
    except ComposerError:
        raise
    except Exception as exc:
        raise ComposerError("rerender", "plot_data_sha256",
                            "严格重画失败，请核对输入、派生表和环境 / Strict redraw failed. Check data and environment.",
                            409) from exc
