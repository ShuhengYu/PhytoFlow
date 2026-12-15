"""One-page research briefs. Same geometry for live previews, SVG and canvas PNG.

Only user-selected charts and user-written statements appear. Source labels and
synthetic flags are carried by each figure. No inferential links are invented.
"""

from __future__ import annotations

import math
import re
import string
import unicodedata
import xml.etree.ElementTree as ET

from .figure_svg import static_svg
from .tables import check


# Ink, highlight, title ink, paper, note field.
PALETTES = {
    "leaf": ("#123e36", "#117864", "#122f2b", "#eff5f1", "#c6f1d8"),
    "iris": ("#282f57", "#355ba4", "#172646", "#f1f3fa", "#c7dcfe"),
    "ink": ("#262b2f", "#535a60", "#161819", "#f5f5f5", "#e0e4e7"),
}


def _width(char):
    if unicodedata.combining(char):
        return 0
    if unicodedata.east_asian_width(char) in ("F", "W"):
        return 1.04
    if char.isspace():
        return .32
    if char in "il|!.,:;()[]/'":
        return .36
    if char in "MW@%&" or ord(char) > 0x2ff:
        return 1.05
    return .78 if char.isupper() else .63


def _wrap(value, maximum):
    """Prefer intact words. Also handle unspaced CJK and long identifiers."""
    rows = []
    line = ""
    value = " ".join(value.split())
    for word in re.findall(r"[a-zA-Z0-9_+./-]+|.", value):
        if word == " " and not line:
            continue
        if line and sum(map(_width, line+word)) > maximum:
            rows.append(line.rstrip())
            line = ""
        for char in word:
            if line and sum(map(_width, line+char)) > maximum:
                rows.append(line.rstrip())
                line = ""
            if char != " " or line:
                line += char
    if line.strip():
        rows.append(line.rstrip())
    return rows


def _grid(w, h, count, layout):
    """Non-overlapping figure slots, all in the user's chosen reading order."""
    gap = 20
    if count == 1:
        return [(0, 0, w, h)]
    if layout == "focus" and count < 4:
        lead = round((w-gap)*.59)
        height = (h-gap*(count-2))/(count-1)
        return [(0, 0, lead, h)] + [(lead+gap, i*(height+gap), w-gap-lead, height)
                                    for i in range(count-1)]
    cols = (1 if count < 4 else 2) if layout == "portrait" else min(3, count) if count != 4 else 2
    rows = math.ceil(count/cols)
    width = (w-(cols-1)*gap)/cols
    height = (h-(rows-1)*gap)/rows
    return [(i%cols*(width+gap), i//cols*(height+gap), width, height) for i in range(count)]


def draw(book, preview=False):
    spec = book.brief
    check(spec is not None, "Select a brief first / 请先选择图解")
    paper = spec.layout == "portrait"
    w, h = (1240, 1754) if paper else (1680, 945)
    dark, accent, ink, bg, mint = PALETTES[spec.palette]
    root = ET.Element("svg", xmlns="http://www.w3.org/2000/svg", width=str(w), height=str(h),
                      viewBox=f"0 0 {w} {h}",
                      **{"font-family":"Arial, 'PingFang SC', 'Microsoft YaHei', sans-serif"})
    L = book.L
    title = spec.title.strip() or book.title.strip() or L("研究图解", "Research brief")
    ET.SubElement(root, "title").text = title
    clipped, slots = [], []

    def rect(x, y, width, height, color, radius=0):
        ET.SubElement(root, "rect", x=str(x), y=str(y), width=str(width),
                      height=str(height), fill=color, rx=str(radius))

    def text(x, y, value, width, size, minimum, lines=1, color=ink, weight=600, *, right=False):
        if not value:
            return 0
        while True:
            wrapped = _wrap(value, width/size)
            if size <= minimum or len(wrapped) <= lines:
                break
            size -= 1
        if len(wrapped) > lines:
            clipped.append(True)
            wrapped = wrapped[:lines]
            last = wrapped[-1].rstrip()
            while last and sum(map(_width, last+"…"))*size > width:
                last = last[:-1]
            wrapped[-1] = last+"…"
        spacing = round(size*1.28)
        for i, run in enumerate(wrapped):
            elem = ET.SubElement(root, "text", x=str(x), y=str(y+i*spacing), fill=color,
                                 **{"font-size":str(size), "font-weight":str(weight),
                                    "text-anchor":"end" if right else "start"})
            elem.text = run
        return len(wrapped)

    margin = 40
    count = len(spec.panels)
    top = 204 if paper else 155
    footer = (165 if paper else 112) if spec.result.strip() else 30
    rect(0, 0, w, h, bg)
    rect(0, 0, w, top, dark)
    rect(margin, 32, 55, 5, mint, 2)
    text(margin+70, 42, L("研究图解", "RESEARCH BRIEF"), 450, 18, 16, color=mint)
    text(w-margin, 42, f"PHYTOFLOW    /    {count:02d} "+L("幅图","PANELS"), 440, 17, 16, color=mint, right=True)
    text(margin, 100 if paper else 94, title, w-2*margin, 44 if paper else 43, 27 if paper else 24,
         2 if paper else 1, "#ffffff", 700)
    text(margin, top-23, spec.scope, w-2*margin, 21, 16, color="#ffffff", weight=400)

    regions = _grid(w-2*margin, h-top-footer-44, count, spec.layout)
    for idx, slot in zip(spec.panels, regions):
        entry = book.items[idx]
        letter = string.ascii_uppercase[idx]
        x, y, width, height = slot
        x += margin
        y += top+22
        rect(x, y, width, height, "#ffffff", 12)
        large = height >= 400
        rect(x+18, y+16, 36, 36, dark, 8)
        text(x+28, y+42, letter, 34, 22, 20, color="#ffffff", weight=700)
        label = book.status(entry)
        flag = accent if entry.demo is False else "#9c500d"
        text(x+width-20, y+39, label, 146, 16, 13, color=flag, right=True)
        text(x+68, y+42, entry.name or entry.source, width-244, 24 if large else 22, 15, color=dark, weight=700)
        note = spec.notes[idx].strip()
        last = (76 if large else 48) if note else 12
        pos = dict(index=idx, x=x+20, y=y+62, w=width-40, h=height-62-last)
        slots.append(pos)
        if not preview:
            figure = static_svg(entry.svg, "panel_"+letter+"_")
            for key, src in (("x","x"), ("y","y"), ("width","w"), ("height","h")):
                figure.root.set(key, str(pos[src]))
            root.append(figure.root)
        if note:
            rect(x+19, y+height-last+5, width-38, 1, bg)
            text(x+23, y+height-last+34, note, width-46, 21 if large else 19, 16 if large else 15,
                 2 if large else 1, ink, 400)

    if spec.result.strip():
        y = h-footer
        rect(margin, y, w-2*margin, footer-24, mint, 12)
        text(margin+24, y+44, L("要点", "KEY POINT"), 140, 20, 16, color=dark, weight=700)
        rect(margin+160, y+22, 2, footer-68, accent, 1)
        text(margin+193, y+40, spec.result, w-2*margin-219, 24, 18, 3 if paper else 2, ink)
    svg = ET.tostring(root, encoding="utf-8", xml_declaration=True)
    if preview:
        return dict(svg=svg.decode(), width=w, height=h, slots=slots, shortened=bool(clipped))
    return svg
