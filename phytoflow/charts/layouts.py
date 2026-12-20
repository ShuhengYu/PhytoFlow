"""Editable physical sizes and colour rules for version 2 of the chart recipe."""
from __future__ import annotations

from dataclasses import asdict, dataclass
from functools import lru_cache
import math
import re

from matplotlib import font_manager
from matplotlib.colors import to_rgb

SCHEMA = 2
OKABE_ITO = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000")
FIELDS = frozenset(("layout_preset", "palette_mode", "width_mm", "height_mm", "font_family",
                    "axis_width", "line_width", "label_size", "title_size"))
FONTS = ("Arial", "Helvetica", "Liberation Sans", "DejaVu Sans", "Noto Sans CJK SC")
CJK = ("Noto Sans CJK SC", "Noto Sans SC", "Microsoft YaHei", "PingFang SC", "SimHei",
       "Heiti SC", "WenQuanYi Zen Hei", "Noto Sans CJK JP", "DengXian", "SimSun", "Arial Unicode MS")


@dataclass(frozen=True)
class Layout:
    name: str
    widths_mm: tuple[int, ...]
    sizes_pt: tuple[int, int, int]
    font: str
    axis_pt: float
    line_pt: float
    note_zh: str
    note_en: str


LAYOUTS = {
    "nature": Layout("Nature", (89, 136, 183), (6, 7, 8), "Arial", .50, .75,
                     "印刷栏宽为 89 和 183 mm。136 mm 为中间档。常规文字建议 5–7 pt，面板字母 8 pt。",
                     "Print widths are 89 and 183 mm. 136 mm is intermediate. Check 5–7 pt text and 8 pt panel letters."),
    "science": Layout("Science", (55, 85, 114, 174), (7, 8, 9), "Helvetica", .60, .85,
                      "工程宽度可改。Science 列出的常用印刷宽度为 57、121 和 184 mm。",
                      "Editable widths. Science lists typical print widths of 57, 121 and 184 mm."),
    "cell": Layout("Cell", (85, 130, 174), (7, 8, 9), "Arial", .65, 1.,
                   "此组参数未获官方指南核实。投稿前请核对当前期刊要求。",
                   "These settings have not been verified against the current journal instructions."),
}


def catalog():
    return dict(style_schema=SCHEMA, layouts={k: asdict(v) for k, v in LAYOUTS.items()},
                categories=OKABE_ITO, sequential="viridis", diverging="RdBu_r", fonts=FONTS,
                resolved_fonts={font: font_stack(font) for font in FONTS})


def modern(raw):
    version = raw.get("style_schema", 1)
    if type(version) is not int or version not in (1, SCHEMA):
        raise ValueError("Unknown style_schema / 未支持的版式版本")
    if version == 1 and FIELDS.intersection(raw):
        raise ValueError("Physical layout fields require style_schema=2 / 新版排版须标明版本 2")
    return version == SCHEMA


def check_recipe(recipe):
    """Reject a partial version change in either direction on import and standalone replay."""
    opts = recipe.get("options", {})
    if not isinstance(opts, dict):
        raise ValueError("Invalid chart options")
    version = recipe.get("style_schema", 1)
    if type(version) is not int or version != opts.get("style_schema", 1):
        raise ValueError("Inconsistent style_schema in recipe and options")
    if modern(opts):
        checked = physical_options(opts)
        for key in ("font_size", "dpi"):
            if recipe.get(key) != opts.get(key):
                raise ValueError(f"Conflicting {key} in chart recipe")
        for key in ("width", "height"):
            if key in opts and opts[key] != checked[key]:
                raise ValueError("Millimetres and inches disagree")


def bounded(raw, key, default, low, high):
    value = raw.get(key, default)
    if type(value) not in (int, float) or not low <= value <= high:
        raise ValueError(f"{key} must be within {low}–{high}")
    return float(value)


def physical_options(raw):
    name = raw.get("layout_preset", "nature")
    if not isinstance(name, str) or name not in LAYOUTS:
        raise ValueError("Unknown layout_preset / 请选择版式")
    preset = LAYOUTS[name]
    mode = raw.get("palette_mode", "okabe_ito")
    if mode not in ("okabe_ito", "custom"):
        raise ValueError("Unknown palette_mode / 未支持的配色模式")
    if raw.get("theme", "default") != "default":
        raise ValueError("Select a layout without a legacy theme / 新版版式不可混入旧主题")
    family = raw.get("font_family", preset.font)
    if family not in FONTS:
        raise ValueError("Unknown font_family / 未支持的字体")
    colors = raw.get("custom_colors", "")
    if not isinstance(colors, str) or len(colors) > 4096:
        raise ValueError("Expected a comma-separated HEX palette")
    colors = [c.strip().upper() for c in colors.split(",")] if colors.strip() else []
    if bool(colors) != (mode == "custom") or len(colors) > 64 or any(
        not re.fullmatch(r"#[0-9A-F]{6}", c) for c in colors
    ):
        raise ValueError("Custom HEX 需 1–64 个 #RRGGBB，以英文逗号分隔 / Enter 1–64 #RRGGBB colours")
    width = bounded(raw, "width_mm", preset.widths_mm[-1], 45, 406.4)
    height = bounded(raw, "height_mm", max(78, round(width * .72, 1)), 35, 355.6)
    base = bounded(raw, "font_size", preset.sizes_pt[0], 5, 18)
    return dict(style_schema=SCHEMA, layout_preset=name, palette_mode=mode, custom_colors=",".join(colors),
                width_mm=width, height_mm=height, width=width/25.4, height=height/25.4,
                font_family=family, font_size=base,
                label_size=bounded(raw, "label_size", base+1, 5, 21),
                title_size=bounded(raw, "title_size", base+2, 5, 24),
                axis_width=bounded(raw, "axis_width", preset.axis_pt, .1, 4),
                line_width=bounded(raw, "line_width", preset.line_pt, .1, 6),
                palette="okabe_ito")


@lru_cache(maxsize=len(FONTS))
def font_stack(family):
    available = {face.name for face in font_manager.fontManager.ttflist}
    names = (family, "Arial", "Liberation Sans", "DejaVu Sans")
    primary = next((n for n in names if n in available), "DejaVu Sans")
    regular = {face.name for face in font_manager.fontManager.ttflist
               if face.style == "normal" and str(face.weight) in {"normal", "regular", "400", "500"}}
    chinese = next((n for n in CJK if n in regular), None) or next((n for n in CJK if n in available), None)
    return tuple(dict.fromkeys(n for n in (primary, chinese, "DejaVu Sans") if n))


def luminance(color):
    linear = [v/12.92 if v <= .04045 else ((v+.055)/1.055)**2.4 for v in to_rgb(color)]
    return sum(v*w for v, w in zip(linear, (.2126, .7152, .0722)))


def color_warnings(colors):
    """Screen colours on white and adjacent near-duplicates. This is a visual aid only."""
    notes = []
    bright = [c for c in colors if 1.05/(luminance(c)+.05) < 3]
    if bright:
        notes.append("白底对比度低于 3∶1 / Low contrast on white " + ", ".join(dict.fromkeys(bright)))
    if any(math.dist(to_rgb(x), to_rgb(y)) < .12 for x, y in zip(colors, colors[1:])):
        notes.append("相邻颜色过于接近 / Adjacent colours may be difficult to distinguish")
    return notes


def details(opts):
    family = opts["font_family"]
    resolved = font_stack(family)
    custom = opts["palette_mode"] == "custom"
    colors = opts["custom_colors"].split(",") if custom else list(OKABE_ITO)
    warnings = color_warnings(colors) if custom else []
    if family != resolved[0]:
        warnings.append(f"字体替代 / Font substitution {family} → {resolved[0]}")
    return dict(preset=opts["layout_preset"], width_mm=opts["width_mm"], height_mm=opts["height_mm"],
                requested_font=family, font_stack=list(resolved), font_sizes_pt=[opts[k] for k in (
                    "font_size", "label_size", "title_size")],
                axis_pt=opts["axis_width"], line_pt=opts["line_width"],
                categorical=colors, sequential="custom" if custom else "viridis",
                diverging="custom" if custom else "RdBu_r", warnings=warnings,
                status="editable_defaults")


def apply_sizes(fig, style):
    """Apply type sizes before labels and external legends are measured."""
    from matplotlib.text import Text
    fig._physical_canvas = True
    fig._layout_notes = []
    fig.set_size_inches(style["width"], style["height"], forward=False)
    base, label, title = (style[k] for k in ("font_size", "label_size", "title_size"))
    for ax in fig.axes:
        for spine in ax.spines.values():
            spine.set_linewidth(style["axis_width"])
        for axis in (ax.xaxis, ax.yaxis):
            axis.label.set_fontsize(label)
            axis.offsetText.set_fontsize(base)
            axis.set_tick_params(labelsize=base, width=style["axis_width"])
        ax.title.set_fontsize(title)
        for line in ax.lines:
            if line.get_linewidth() > 0 and line.get_linestyle() != "None":
                line.set_linewidth(style["line_width"])
        for text in ax.texts:
            if text.get_fontsize() > title:
                text.set_fontsize(title)
    for legend in [*fig.legends, *(ax.get_legend() for ax in fig.axes)]:
        if legend:
            for text in legend.get_texts():
                text.set_fontsize(base)
            legend.get_title().set_fontsize(label)
    # The plant renderers add a separate heading and descriptive footer at figure level.
    for text in fig.texts:
        if text.get_position()[1] >= .88 and text.get_weight() in ("bold", "heavy", "semibold"):
            text.set_fontsize(title)
        else:
            text.set_fontsize(min(text.get_fontsize(), label))
    for text in fig.findobj(Text):
        if text.get_visible() and text.get_text() and text.get_fontsize() < 5:
            text.set_fontsize(5)


def _fit_heading(text, renderer, budget):
    """Wrap complete labels at word boundaries without discarding the original content."""
    if not text.get_visible() or not text.get_text() or budget <= 0:
        return
    if text.get_window_extent(renderer).width <= budget:
        return
    result = []
    for line in text.get_text().split("\n"):
        words = line.split(" ") if " " in line else list(line)
        joiner = " " if " " in line else ""
        current = ""
        for word in words:
            candidate = current + joiner + word if current else word
            length = renderer.get_text_width_height_descent(candidate, text.get_fontproperties(), False)[0]
            if length > budget and current:
                result.append(current)
                current = word
            else:
                current = candidate
        result.append(current)
    text.set_text("\n".join(result))


def _figure_text(fig, renderer, margin):
    """Keep sheet headings inside the composition, preserving their alignment."""
    w, h = fig.bbox.size
    previous = None
    for text in sorted(fig.texts, key=lambda t: -t.get_position()[1]):
        if text.get_transform() is not fig.transFigure or not text.get_visible() or not text.get_text():
            continue
        x, y = text.get_position()
        _fit_heading(text, renderer, w*(.9 if y > .8 else .96))
        rect = text.get_window_extent(renderer)
        dx = max(0, margin - rect.x0) - max(0, rect.x1 + margin - w)
        dy = max(0, margin - rect.y0) - max(0, rect.y1 + margin - h)
        if y > .8 and previous is not None and rect.overlaps(previous):
            dy = min(dy, previous.y0 - rect.y1 - 1)
        text.set_position((x + dx/w, y + dy/h))
        if y > .8:
            previous = text.get_window_extent(renderer)


def fit_canvas(fig, style, legends):
    """Fit decorations *inside* a fixed physical page. Never scale the page or shrink tick text."""
    from matplotlib.transforms import Bbox
    w, h = fig.bbox.size
    margin = fig.dpi * .075
    renderer = fig.canvas.get_renderer()
    _figure_text(fig, renderer, margin)
    for ax in fig.axes:
        _fit_heading(ax.title, renderer, min(.95*w, max(.85*ax.bbox.width, .7*w)))
    fixed = [leg for leg in legends if leg.get_visible() and
             (leg.axes is None or (leg.get_gid() or "").startswith("biochart-legend-"))]
    for _ in range(7):
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        rects = [ax.get_tightbbox(renderer) for ax in fig.axes if ax.get_visible()]
        rects.extend(leg.get_window_extent(renderer) for leg in fixed)
        rects = [r for r in rects if r is not None and r.width > 0 and r.height > 0]
        if not rects:
            return
        box = Bbox.union(rects)
        left, right = max(0, margin-box.x0)/w, max(0, box.x1+margin-w)/w
        bottom, top = max(0, margin-box.y0)/h, max(0, box.y1+margin-h)/h
        if max(left, right, bottom, top) < .001:
            break
        # A long legend can exceed an entire panel. Flag it for the user below.
        if left+right > .48 or bottom+top > .5:
            break
        sx, sy = 1-left-right, 1-top-bottom
        for leg in fixed:
            bounds = leg.get_bbox_to_anchor().transformed(fig.transFigure.inverted())
            if bounds.width == 0 and bounds.height == 0:
                leg.set_bbox_to_anchor((left+bounds.x0*sx, bottom+bounds.y0*sy), transform=fig.transFigure)
        for ax in fig.axes:
            b = ax.get_position(original=True)
            ax.set_position([left+b.x0*sx, bottom+b.y0*sy, b.width*sx, b.height*sy])
    fig.canvas.draw()
    bounds = fig.get_tightbbox(fig.canvas.get_renderer())
    if (bounds.x0 < -.005 or bounds.y0 < -.005 or bounds.x1 > style["width"]+.005
            or bounds.y1 > style["height"]+.005):
        fig._layout_notes.append("部分标签可能越界，请增加画布尺寸或减少行数 / Check label overflow and increase the canvas size")
