"""Millimetre grid and canonical, handle-free panel order."""

from __future__ import annotations

import re

from phytoflow.charts import layouts
from .policy import (FORMAT, KEY, MAX_DRAW_BYTES, MAX_INSTANCES, PRIVATE, PT, budget, fmt, keys,
                     number, require)

PRESETS = {
    "single": dict(width=[85, 89], widths=[85, 87, 89], default=[89, 120], max_height=230),
    "double": dict(width=[178, 183], widths=[178, 180, 183], default=[183, 150], max_height=230),
    "custom": dict(width=[45, 406.4], widths=[], default=[180, 140], max_height=355.6),
}
TIGHT = "绘图区需至少 10 × 10 mm，请增大页面或减小间隙、角标 / Allow 10 × 10 mm below each label."
_FIELDS = {"format", "revision", "page", "grid", "labels", "panels"}


def normalize(obj):
    keys(obj, _FIELDS)
    require(obj["format"] == FORMAT, "format")
    number(obj["revision"], 0, 2**53-1, "revision", integer=True)
    page = obj["page"]
    keys(page, {"preset", "width_mm", "height_mm"}, {"max_height_mm"}, "page")
    name = page["preset"]
    require(isinstance(name, str) and name in PRESETS, "page.preset")
    preset = PRESETS[name]
    page = dict({"max_height_mm": 230}, **page)
    number(page["width_mm"], *preset["width"], "page.width_mm", mm=True)
    maximum = number(page["max_height_mm"], 35, preset["max_height"], "page.max_height_mm", mm=True)
    number(page["height_mm"], 35, maximum, "page.height_mm", mm=True)
    grid = obj["grid"]
    keys(grid, {"rows", "cols"}, {"row_weights", "col_weights", "margins_mm", "gap_x_mm", "gap_y_mm"}, "grid")
    rows = number(grid["rows"], 1, 4, "grid.rows", integer=True)
    cols = number(grid["cols"], 1, 4, "grid.cols", integer=True)
    grid = dict(dict(row_weights=[1]*rows, col_weights=[1]*cols, margins_mm=[4]*4,
                     gap_x_mm=3, gap_y_mm=3), **grid)
    for key, n in (("row_weights", rows), ("col_weights", cols), ("margins_mm", 4)):
        values = grid[key]
        require(isinstance(values, list) and len(values) == n, "grid." + key)
        for i, value in enumerate(values):
            margin = key == "margins_mm"
            number(value, 0 if margin else .1, 40 if margin else 100, f"grid.{key}[{i}]", mm=margin)
    for field in ("gap_x_mm", "gap_y_mm"):
        number(grid[field], 0, 20, "grid." + field, mm=True)
    labels = obj["labels"]
    defaults = dict(font_family="Arial", size_pt=8, weight="bold", align="left", band_mm=5)
    keys(labels, (), defaults, "labels")
    labels = dict(defaults, **labels)
    require(labels["font_family"] in layouts.FONTS, "labels.font_family")
    require(labels["weight"] == "bold", "labels.weight")
    require(labels["align"] in ("left", "center", "right"), "labels.align")
    number(labels["size_pt"], 6, 14, "labels.size_pt")
    number(labels["band_mm"], 1, 15, "labels.band_mm", mm=True)
    panels = obj["panels"]
    require(isinstance(panels, list) and 2 <= len(panels) <= 16, "panels", "count",
            "请选择 2–16 个面板 / Choose 2–16 panels.")
    cells, ids = set(), set()
    for panel in panels:
        keys(panel, {"panel_id", "row", "col", "source_id"}, field="panels")
        name = panel["panel_id"]
        require(isinstance(name, str) and KEY.fullmatch(name) and name not in ids and not PRIVATE.search(name),
                "panel_id")
        src = panel["source_id"]
        require(isinstance(src, str) and re.fullmatch(r"ps_[0-9a-f]{24}", src), "source_id", panel_id=name)
        row = number(panel["row"], 0, rows-1, "panels.row", integer=True)
        col = number(panel["col"], 0, cols-1, "panels.col", integer=True)
        require((row, col) not in cells, "panels", "overlap",
                "一个格子只能放一张图 / Place one panel per cell.", panel_id=name)
        cells.add((row, col))
        ids.add(name)
    ordered = sorted(panels, key=lambda p: (p["row"], p["col"]))
    return dict(format=FORMAT, revision=obj["revision"], page=page, grid=grid, labels=labels, panels=ordered)


def composition(layout, sources):
    panels = [dict(ref=f"p{i:02d}", row=p["row"], col=p["col"], **s.bindings())
              for i, (p, s) in enumerate(zip(layout["panels"], sources, strict=True), 1)]
    return {k: layout[k] for k in ("format", "page", "grid", "labels")} | {"panels": panels}


def _intervals(total, start, end, gap, weights):
    free = total - start - end - gap*(len(weights)-1)
    require(free > 0, "grid", "too_small", TIGHT)
    sums = sum(weights)
    prev = start
    running = 0.
    for i, w in enumerate(weights):
        running += w
        right = start + i*gap + free*running/sums if i < len(weights) - 1 else total-end
        yield prev, right - prev
        prev = right + gap


def measure(layout, fonts):
    family = layout["labels"]["font_family"]
    size = layout["labels"]["size_pt"]
    face = fonts.label_face(family)
    metrics = [face.measure(chr(65 + i), size) for i in range(len(layout["panels"]))]
    return dict(font=face.describe(), requested=family, ascent_pt=max(item[1] for item in metrics),
                descent_pt=max(0., max(item[2] for item in metrics)), width_pt=max(item[0] for item in metrics))


def geometry(layout, sources, metrics):
    """From raw boundaries, never from the previous rounded cell or SVG width."""
    budget(sum(s.vector.elements for s in sources) <= MAX_INSTANCES and
           sum(s.vector.drawn_bytes for s in sources) <= MAX_DRAW_BYTES, "instances")
    page, grid, labels = layout["page"], layout["grid"], layout["labels"]
    w, h = page["width_mm"], page["height_mm"]
    top, right, bottom, left = grid["margins_mm"]
    columns = list(_intervals(w, left, right, grid["gap_x_mm"], grid["col_weights"]))
    rows = list(_intervals(h, top, bottom, grid["gap_y_mm"], grid["row_weights"]))
    ascent, descent = metrics["ascent_pt"], metrics["descent_pt"]
    band = max(labels["band_mm"], 1 + (ascent + descent)/PT)
    baseline = (band*PT + ascent - descent)/2
    align = labels["align"]
    panels = []
    for i, (panel, source) in enumerate(zip(layout["panels"], sources, strict=True)):
        x, width = columns[panel["col"]]
        y, height = rows[panel["row"]]
        require(width >= 10 - 1e-9 and height-band >= 10 - 1e-9 and width*PT >= metrics["width_pt"] + 2*PT,
                "grid", "too_small", TIGHT, panel_id=panel["panel_id"])
        lx = {"left": x+1, "center": x+width/2, "right": x+width-1}[align]
        anchor = {"left": "start", "center": "middle", "right": "end"}[align]
        face = metrics["font"]["family"]
        caption = {"font-size": fmt(labels["size_pt"]), "font-weight": "bold", "font-family": face,
                   "text-anchor": anchor, "x": fmt(lx*PT), "y": fmt(y*PT + baseline), "fill": "#111111"}
        X, Y, A, B = x*PT, (y+band)*PT, width*PT, (height-band)*PT
        vx, vy, vw, vh = source.vector.view_box
        s = min(A/vw, B/vh)
        dx, dy = (A-s*vw)/2, (B-s*vh)/2
        panels.append(dict(ref=f"p{i+1:02d}", letter=chr(65 + i), row=panel["row"], col=panel["col"],
                           cell_mm=[x, y, width, height], band_mm=band, label=caption, baseline_pt=y*PT + baseline,
                           content_pt=[X, Y, A, B], view_box=list(source.vector.view_box), scale=s,
                           tx=X + dx - s*vx, ty=Y + dy - s*vy, padding_pt=[dy, dx, dy, dx]))
    return dict(page_mm=[w, h], page_pt=[w*PT, h*PT], css_pixels=[w*96/25.4, h*96/25.4],
                col_widths_mm=[c[1] for c in columns], row_heights_mm=[r[1] for r in rows],
                metrics=metrics, panels=panels)
