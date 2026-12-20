"""Shared validation and styling for plant research charts."""

from __future__ import annotations

import csv
import io
import math
import re
from functools import wraps

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import rc_context

from .studio_catalog import STUDIO_SPECS
from .plant_catalog import NULLABLE, PLANT_IDS, PLANT_SPECS
from .style import THEMES, chart_legend, finish_figure, get_palette, publication_fonts, style_options

INK = "#203546"
MUTED = "#5C7082"
PALE = "#DFE9EB"
SPECS = {s.id: s for s in (*STUDIO_SPECS, *PLANT_SPECS)}
STUDIO_RENDERERS = {}


def label(value, n=20):
    value = str(value)
    return value if len(value) <= n else value[: n - 1] + "…"


def target_ids(text):
    if not isinstance(text, str) or len(text) > 30000:
        raise ValueError("Use up to 180 IDs.")
    keys = [part.strip() for part in re.split(r"[,，\r\n\t]+", text)]
    targets = list(dict.fromkeys(key for key in keys if key))
    if len(targets) > 180 or any(len(key) > 160 for key in targets):
        raise ValueError("Use up to 180 IDs of at most 160 characters.")
    return targets


def options(spec, raw):
    opts = dict(raw)
    opts.update(style_options(raw))
    for opt in spec.options:
        v = opts.get(opt.key, opt.default)
        if opt.input_type == "number":
            try:
                v = float(v)
            except (TypeError, ValueError):
                raise ValueError(f"Invalid number for {opt.key}") from None
            if (
                not math.isfinite(v)
                or not opt.min_val <= v <= opt.max_val
                or (opt.step == 1 and not v.is_integer())
            ):
                raise ValueError(f"{opt.key} must be within {opt.min_val}–{opt.max_val}.")
            if opt.step == 1:
                v = int(v)
        elif opt.input_type == "select" and v not in dict(opt.choices):
            raise ValueError(f"Unsupported {opt.key} for {spec.id}.")
        elif opt.input_type == "checkbox" and not isinstance(v, bool):
            raise ValueError(f"Expected true or false for {opt.key}.")
        opts[opt.key] = v
    for k in ("order", "title", "focus", "xlabel", "ylabel"):
        value = opts.get(k, "")
        if (
            not isinstance(value, str)
            or len(value) > (512 if k == "order" else 120)
            or not value.isprintable()
        ):
            raise ValueError(f"Invalid or excessively long {k}.")
        opts[k] = value.strip()
    opts.setdefault("width", 7.6)
    opts.setdefault("height", 5.2)
    opts.setdefault("palette", "nature")
    return opts


def register(name, max_rows):
    def bind(fn):
        @wraps(fn)
        def render(df, mapping, raw):
            spec = SPECS[name]
            opts = options(spec, raw)
            if not 1 <= len(df) <= max_rows:
                raise ValueError(f"{spec.name_en}: select 1–{max_rows:,} rows before plotting.")
            cols = {}
            used = set()
            for role in spec.roles:
                v = mapping.get(role.key)
                if not v:
                    if role.required:
                        raise ValueError(f"请选择对应列 / Map {role.label_en} ({role.key}).")
                    continue
                multi = role.kind.startswith("multi")
                if multi != isinstance(v, list):
                    raise ValueError(f"Invalid mapping for {role.key}.")
                for c in v if multi else [v]:
                    if not isinstance(c, str) or c not in df or c in used:
                        raise ValueError(f"Missing or reused column for {role.key}.")
                    used.add(c)
                if multi:
                    cols[role.key] = df[v]
                else:
                    col = df[v].astype(str).str.strip()
                    if role.required and role.key not in NULLABLE.get(name, ()) and (col == "").any():
                        raise ValueError(
                            f"{role.key}: empty cell in row {int(np.where(col == '')[0][0]) + 2}."
                        )
                    if col.str.len().max() > 160:
                        raise ValueError(f"{role.key}: values longer than 160 characters.")
                    cols[role.key] = col
            fonts = publication_fonts(opts)
            opts["_mapping"] = mapping
            with rc_context(
                {"font.family": fonts, "text.parse_math": False, "font.size": raw.get("font_size", 10)}
            ):
                fig, stats = fn(cols, opts)
                finish_figure(fig, opts, tight=False)
                headers, rows = stats.pop("_data")
                stats["_table"] = plot_table(headers, rows, preserve=name == "module_trait" or name in PLANT_IDS)
                if hits := stats.pop("_hits", None):
                    stats["_inspect"]["points"] = _image_points(fig, hits)
                return fig, stats

        STUDIO_RENDERERS[name] = render
        return render

    return bind


def plot_table(headers, rows, *, roundtrip=False, preserve=False):
    """Export plot-level values separately from the exact, unmodified input."""
    buf = io.StringIO(newline="")
    writer = csv.writer(buf, delimiter="\t", lineterminator="\r\n")

    def cell(value):
        if isinstance(value, str):
            # Text identifiers are never intended to execute as spreadsheet formulas.
            if len(value) > 1 and value.lstrip().startswith(("=", "+", "-", "@")):
                return "'" + value
        elif isinstance(value, (float, np.floating)):
            if roundtrip:
                return repr(float(value)) if np.isfinite(value) else ""
            if not np.isfinite(value):
                return ""
            text = format(float(value), ".15g")
            # Preserve the threshold decision even for an adjacent binary64 value.
            return repr(float(value)) if preserve and float(text) != value else text
        return value

    writer.writerow(headers)
    for row in rows:
        writer.writerow(map(cell, row))
    return buf.getvalue()


def _image_points(fig, hits):
    """Locate clickable marks in the actual, tightly cropped preview, independent of DPI."""
    fig.canvas.draw()
    bbox = (fig.bbox_inches if getattr(fig, "_physical_canvas", False) else
            fig.get_tightbbox(fig.canvas.get_renderer()).padded(plt.rcParams["savefig.pad_inches"]))
    points = []
    for ax, xy, key in hits:
        x, y = ax.transData.transform(xy) / fig.dpi
        points.append([round((x - bbox.x0) / bbox.width, 6), round((bbox.y1 - y) / bbox.height, 6), key])
    return points


_DECIMAL = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")


def numeric(s, key, lo=-1e15, hi=1e15, *, optional=False, integer=False):
    # pandas 2 can parse 0.05000000000000001 as 0.05. Round directly to
    # binary64 before evaluating a cutoff or testing integer coordinates.
    def parse(value):
        text = str(value).strip()
        return float(text) if _DECIMAL.fullmatch(text) else np.nan

    vals = np.fromiter((parse(x) for x in s), dtype=float, count=len(s))
    bad = ~np.isfinite(vals) | (vals < lo) | (vals > hi)
    if integer:
        bad |= vals != np.floor(vals)
    if optional:
        bad &= s.to_numpy() != ""
    if bad.any():
        row = int(np.flatnonzero(bad)[0]) + 2
        raise ValueError(f"{key} · row {row}: expected {'integer ' if integer else ''}in [{lo:g}, {hi:g}].")
    return vals


def unique_colors(keys, opts, limit=12):
    keys = list(dict.fromkeys(keys))
    if len(keys) > limit or "" in keys:
        raise ValueError(f"Use at most {limit} distinct, non-empty group names.")
    colors = get_palette(opts, len(keys))
    if not opts["custom_colors"] and len(set(colors)) < len(keys):
        colors = [plt.get_cmap("turbo")(float(i)) for i in np.linspace(0.07, 0.94, len(keys))]
    return dict(zip(keys, colors))


def canvas(o, title, caption=""):
    fig = plt.figure(figsize=(o["width"], o["height"]))
    fs = plt.rcParams["font.size"]
    theme = THEMES[o["theme"]]
    fig.text(0.5, 0.96, o["title"] or title, color=theme.ink, fontsize=fs + theme.title_extra,
             weight="bold", ha="center", va="top")
    if caption:
        fig.text(
            0.5,
            0.96 - (fs + 7) / (o["height"] * 72),
            caption,
            color=MUTED,
            ha="center",
            va="top",
            fontsize=fs * 0.81,
        )
    return fig


def note(fig, s):
    fig.text(0.5, 0.013, s, ha="center", va="bottom", color=MUTED, fontsize=plt.rcParams["font.size"] * 0.77)


def axis_labels(ax, o, x="", y=""):
    ax.set_xlabel(o["xlabel"] or x, weight="normal", color=INK)
    ax.set_ylabel(o["ylabel"] or y, weight="normal", color=INK)


def compact_legend(fig, colors, opts, *, y=0.032):
    from matplotlib.lines import Line2D

    handles = [
        Line2D([], [], marker="o", color=v, ms=6, linestyle="", label=label(k, 38 if len(colors) < 3 else 19))
        for k, v in colors.items()
    ]
    chart_legend(
        fig, opts,
        handles=handles,
        side="bottom" if opts["legend_ncol"] else None,
        loc="lower center",
        ncol=3 if len(handles) == 6 else min(5, len(handles)),
        frameon=False,
        labelcolor=INK,
        columnspacing=1.1,
        handletextpad=0.3,
        fontsize="small",
        bbox_to_anchor=(0.5, y),
        borderaxespad=0,
    )
