"""Portable, script-free figure books, panels and annotated slide decks."""
from __future__ import annotations

import base64
from html import escape as h
import json
import re
import string
import unicodedata
import xml.etree.ElementTree as ET
from typing import Literal
from zipfile import ZIP_DEFLATED, ZipFile

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from phytoflow import __version__
from phytoflow.core.archive_data import DataArchive, digest, json_object
from .figure_svg import MAX_SVG, MIB, static_svg
from .figure_brief import draw as brief_svg
from .tables import check

MAX_BYTES = 32 * MIB
MAX_PARTS = 18
MAX_ZIP = 72 * MIB
MAX_EXPANDED = 224 * MIB
BAD = "Incomplete figure book / 图册不完整或摘要不符"
POLICY = "default-src 'none'; img-src data:; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'"


def _plain(value):
    check(not re.search(r"[\x00-\x08\x0b\x0c\x0e-\x1f\x7f]", value), BAD)
    return value


class Item(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)
    name: str = Field(max_length=180)
    source: str = Field(min_length=1, max_length=125)
    caption: str = Field(default="", max_length=1600)
    talk: str = Field(default="", max_length=320)
    method: str = Field(default="", max_length=1600)
    demo: bool | None = None
    full: bool = False
    svg: str = Field(min_length=1, max_length=MAX_SVG)

    @field_validator("name", "caption", "talk", "source", "method")
    @classmethod
    def plain(cls, value):
        return _plain(value)


class Brief(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)
    title: str = Field(default="", max_length=180)
    scope: str = Field(default="", max_length=240)
    result: str = Field(default="", max_length=300)
    panels: list[int] = Field(min_length=1, max_length=4)
    notes: list[str] = Field(min_length=1, max_length=MAX_PARTS)
    layout: Literal["focus", "compare", "portrait"] = "focus"
    palette: Literal["leaf", "iris", "ink"] = "leaf"

    @field_validator("title", "scope", "result")
    @classmethod
    def plain(cls, value):
        return _plain(value)

    @field_validator("notes")
    @classmethod
    def labels(cls, texts):
        check(all(len(t) <= 160 for t in texts), BAD)
        return [_plain(t) for t in texts]


class Book(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)
    lang: Literal["zh", "en"] = "zh"
    title: str = Field(max_length=180)
    intro: str = Field(default="", max_length=2400)
    columns: int = Field(ge=1, le=3, default=2)
    names: bool = True
    brief: Brief | None = None
    items: list[Item] = Field(min_length=1, max_length=MAX_PARTS)

    @field_validator("title", "intro")
    @classmethod
    def plain(cls, value):
        return _plain(value)

    @model_validator(mode="after")
    def selected(self):
        b = self.brief
        if b:
            check(len(b.notes) == len(self.items) and len(set(b.panels)) == len(b.panels)
                  and all(0 <= i < len(self.items) for i in b.panels), BAD)
        return self

    def L(self, a, b):
        return a if self.lang == "zh" else b

    def status(self, item):
        if item.demo is None:
            return self.L("来源待核对", "Verify origin")
        return self.L("合成示例", "Synthetic") if item.demo else self.L("导入数据", "User data")

    def figures(self):
        check(sum(len(i.svg.encode()) for i in self.items) <= MAX_BYTES, "Figures exceed 32 MiB / 请拆分图册")
        return [static_svg(i.svg) for i in self.items]


def _truncate(value, units):
    value = " ".join(value.split())
    width = 0
    for i, c in enumerate(value):
        width += 2 if unicodedata.east_asian_width(c) in ("F", "W") else 1
        if width > units:
            return value[:max(i-1, 0)] + "…"
    return value


def _stamp(root, x, y, text, size, color, **extra):
    n = ET.SubElement(root, "text", x=str(x), y=str(y), fill=color, **{"font-size": str(size), **extra})
    n.text = text


def plate(book):
    """Nested viewBoxes avoid letterboxing within panels and preserve editable glyphs."""
    cols = min(book.columns, len(book.items))
    width, margin, gap = 824*cols, 24, 14
    root = ET.Element("svg", {"xmlns": "http://www.w3.org/2000/svg", "width": str(width),
                              "font-family": "Arial, Microsoft YaHei, sans-serif"})
    ET.SubElement(root, "title").text = book.title
    ET.SubElement(root, "rect", width="100%", height="100%", fill="#fff")
    pending = []
    y = margin
    cell = (width - margin*2 - gap*(cols-1))/cols

    def row(cells, top):
        base = 0.
        for offset, (letter, idx, wide) in enumerate(cells):
            item = book.items[idx]
            fig = static_svg(item.svg, letter+"_")
            slot = width-2*margin if wide else cell
            left = margin if wide else margin+offset*(slot+gap)
            height = min(1450., slot*fig.height/fig.width)
            actual = min(slot, height*fig.width/fig.height)
            base = max(base, height)
            _stamp(root, left+2, top+29, letter, 30, "#102f2a", **{"font-weight": "700"})
            if book.names:
                _stamp(root, left+50, top+27, _truncate(item.name, int((slot-214)/16)), 21,
                       "#173931", **{"font-weight": "600"})
            if item.demo is not False:
                _stamp(root, left+slot-5, top+26, book.status(item), 16, "#9a520d", **{"text-anchor": "end"})
            fig.root.set("width", f"{actual:.3f}")
            fig.root.set("height", f"{height:.3f}")
            fig.root.set("x", f"{left+(slot-actual)/2:.3f}")
            fig.root.set("y", f"{top+44:.3f}")
            root.append(fig.root)
        return top+base+44+gap

    for idx, item in enumerate(book.items):
        letter = string.ascii_uppercase[idx]
        if item.full and pending:
            y, pending = row(pending, y), []
        pending.append((letter, idx, item.full))
        if item.full or len(pending) == cols:
            y, pending = row(pending, y), []
    if pending:
        y = row(pending, y)
    total = round(y + margin - gap)
    root.set("height", str(total))
    root.set("viewBox", f"0 0 {width} {total}")
    return ET.tostring(root, "utf-8", xml_declaration=True)


STYLE = """
*{box-sizing:border-box}html{scroll-padding-top:16px}body{margin:0;background:#edf3f1;color:#142f2b;
font:16px/1.7 system-ui,'PingFang SC','Microsoft YaHei',sans-serif;overflow-wrap:anywhere}
a{color:#126a54;text-underline-offset:4px}main{max-width:1080px;margin:auto;padding:32px}
header,section{padding:34px 42px;border:1px solid #dae6e0;background:#fff;border-radius:17px;margin-bottom:24px}
header{background:#103d34;color:white}header a{color:#f3fff7}
header>small,section>small{font-size:13px;letter-spacing:.035em;display:flex;gap:12px;align-items:center;flex-wrap:wrap}
header>small:before{content:"";width:28px;height:3px;background:#81d0aa}
small em{margin-left:auto;font:600 13px/1.4 system-ui;color:inherit}
h1,h2,p{margin:0 0 16px}h1{font-size:clamp(27px,3.5vw,43px);line-height:1.3;margin-top:23px}
p{white-space:pre-line}header p{color:#e2f2ea}
nav{display:flex;gap:24px;flex-wrap:wrap}nav a{text-decoration:none;font-weight:600}
nav a:hover,header a:hover{text-decoration:underline}
ol{list-style:none;padding:0;margin:24px 0 0;display:grid;grid-template-columns:1fr 1fr;column-gap:32px}
li{min-width:0;border-top:1px solid #ffffff47;padding:12px 0;break-inside:avoid}
li a{display:flex;align-items:flex-start;text-decoration:none;font-weight:600;line-height:1.5;gap:14px}
li a span{flex:1;min-width:0}li small{display:block;font:400 13px/1.45 system-ui;color:#c4e6d5;margin-top:5px}
h2{line-height:1.4;display:flex;gap:14px;align-items:baseline;margin-top:14px;color:#103d34}
h2 i,li i{width:1.65em;height:1.65em;flex:none;display:inline-block;background:#dbf2e6;color:#114236;
text-align:center;border-radius:.32em;font:700 1em/1.65 system-ui}
section>small{color:#497569}section b{color:#885009}section>small em{color:#54746c}
img{display:block;width:100%;object-fit:contain;max-height:78vh;margin:18px auto 24px}
.cover{border-radius:10px;max-height:55vh;background:#fff}
aside{padding:14px 18px;border-left:4px solid #397e6c;background:#f1f7f5;margin-bottom:18px;font-size:14px;white-space:pre-line}
footer{color:#5f7670;font-size:14px}
@media screen and (max-width:720px){main{padding:10px}header,section{padding:18px}h2{font-size:19px}ol{grid-template-columns:1fr}}
@media print{
@page{size:A4;margin:15mm 15mm 19mm;
@bottom-left{content:"PHYTOFLOW    /    RESEARCH";font:600 8pt system-ui;color:#376856;letter-spacing:.1em}
@bottom-right{content:counter(page)"   /   "counter(pages);font:600 9pt system-ui;color:#376856}}
html,body,main{background:white;margin:0;padding:0;font-size:11pt;line-height:1.65;print-color-adjust:exact;-webkit-print-color-adjust:exact}
header,section{background:white;color:#102f2b;border:none;border-radius:0;break-before:page;margin:0;padding:0}
header{break-before:auto}header a,header p{color:#193c34}nav,footer{display:none}
header>small,section>small{color:#366953;border-top:3px solid #184d3d;padding-top:3mm}
header>small:before{display:none}
small,small em,header>small,section>small{font-size:9pt}h1{font-size:23pt;margin:8mm 0 4mm}h2{font-size:17pt;margin:6mm 0 4mm}
header p{font-size:10.5pt;line-height:1.5}p{orphans:2;widows:2}
ol{column-gap:6mm;margin:5mm 0 0}li{padding:3mm 0;border-top:1px solid #c7dbd1}
li a{font-size:10.5pt;gap:2.8mm}li small{font-size:8.5pt;color:#486e60;margin-top:1mm}
img{max-height:146mm;break-inside:avoid;object-fit:contain;margin:0 auto 6mm}
.cover{max-height:100mm;background:#fff;margin:4mm auto;border-radius:2mm}
section p{border-top:1px solid #bdd2ca;padding-top:5mm;margin:0 0 6mm;font-size:11.5pt}
aside{font-size:9.5pt;line-height:1.55;padding:4mm 5mm;margin-bottom:0}
header>small,section>small,h1,h2{break-after:avoid}
}
"""
SLIDES = """
@media screen{html{scroll-snap-type:y proximity;scroll-padding:0}main{max-width:none;padding:0}
header,section{scroll-snap-align:start;border:0;border-radius:0;margin:0;display:flex;flex-direction:column;
min-height:100vh;justify-content:center;padding:4vh 6vw}
header p{font-size:1.15em}nav{margin-top:16px}section>small{letter-spacing:.04em}
h2{font-size:clamp(20px,2.2vw,34px)}p{font-size:clamp(15px,1.3vw,22px);margin-bottom:6px}
img{height:56vh;margin:8px auto 15px}section nav{justify-content:flex-end}
footer{display:none}aside{margin-bottom:0}}
"""


def html_book(book, images, slides=False):
    L = book.L
    title = h(book.title or L("研究报告", "Research report"))
    parts = [
        f'<!doctype html><html lang="{book.lang}"><head><meta charset="UTF-8">',
        f'<meta http-equiv="Content-Security-Policy" content="{POLICY}">',
        '<meta name="viewport" content="width=device-width,initial-scale=1">',
        f"<title>{title}</title><style>{STYLE}{SLIDES if slides else ''}</style></head><body><main>",
        f'<header id="start"><small>PHYTOFLOW　/　v{__version__}'
        + '<em>' + L("研究报告","Research report") + f'　·　{len(images)} '
        + L("幅图", "figures")+f'</em></small><h1>{title}</h1><p>{h(book.intro)}</p>',
    ]
    if slides:
        parts.append('<nav><a href="#A">'+L("开始讲解", "Start presentation")+" →</a></nav>")
    else:
        # Rebuild the cover from the same passive vectors. Avoid embedding
        # a second copy of very large panels in the portable HTML document.
        if book.brief and sum(len(book.items[i].svg.encode()) for i in book.brief.panels) <= 3*MIB:
            cover = base64.b64encode(brief_svg(book)).decode("ascii")
            alt = h(book.brief.title or book.title or L("一页图解", "Visual brief"))
            parts.append(f'<img class="cover" alt="{alt}" src="data:image/svg+xml;base64,{cover}">')
        parts.append('<ol>'+''.join(
            f'<li><a href="#{letter}"><i>{letter}</i><span>{h(item.name or item.source)}'
            f'<small>{h(item.source)} · {book.status(item)}</small></span></a></li>'
            for letter, item in zip(string.ascii_uppercase, book.items))+'</ol>')
    parts.append("</header>")
    for i, (item, image) in enumerate(zip(book.items, images)):
        letter = string.ascii_uppercase[i]
        prior = "start" if not i else string.ascii_uppercase[i-1]
        after = "start" if i+1 == len(book.items) else string.ascii_uppercase[i+1]
        img = base64.b64encode(image.xml()).decode("ascii")
        # Short presentation text never replaces the original caption in the report.
        note = (item.talk.strip() or item.caption) if slides else item.caption
        source = h(item.source)
        if image.raster:
            source += L(" · 含位图层", " · contains raster")
        parts += [
            f'<section id="{letter}"><small>{source} · <b>{book.status(item)}</b>'
            f'<em>{i+1:02d}　/　{len(images):02d}</em></small>',
            f'<h2><i>{letter}</i>{h(item.name or item.source)}</h2>',
            f'<img alt="{h(item.name)}" src="data:image/svg+xml;base64,{img}">',
            f'<p>{h(note)}</p>',
        ]
        if item.method and not slides:
            parts.append(f'<aside>{h(item.method)}</aside>')
        parts.append(f'<nav><a href="#{prior}">← {L("上一页","Previous")}</a>'
                     f'<a href="#start">{L("首页","Home")}</a>'
                     f'<a href="#{after}">{L("下一页","Next")} →</a></nav></section>')
    parts.append("<footer>"+L("图文快照不含原始矩阵。计算参数与复现数据请查阅各自的分析包。",
                              "Figure snapshots omit raw matrices. Keep the corresponding analysis archives for reproducibility.")
                 + "</footer></main></body></html>")
    return "".join(parts).encode("utf8")


def write_editable(z, book, images):
    """Write only edit state and sanitized figure data for portable and local copies."""
    data = book.model_dump()
    size = 0
    for letter, item, figure in zip(string.ascii_uppercase, data["items"], images):
        raw = figure.xml()
        size += len(raw)
        check(len(raw) <= MAX_SVG and size <= MAX_BYTES, "Split the book / 请拆分图册")
        item.pop("svg")
        if not item.get("talk"):
            item.pop("talk", None)  # Preserve the original schema for books without short notes.
        item["sha256"] = digest(raw)
        z.writestr("figures/"+letter+".svg", raw)
    project = json.dumps(data, ensure_ascii=False, indent=2).encode()
    z.writestr("figure_book.json", project)
    z.writestr("manifest.json", json.dumps(dict(schema="phytoflow-book-1", version=__version__,
                                               project_sha256=digest(project)), indent=2))


def write_book(book, folder, fmt):
    if fmt in ("svg", "brief"):
        check(sum(len(i.svg.encode()) for i in book.items) <= MAX_BYTES, BAD)
        out = folder / ("PhytoFlow_Brief.svg" if fmt == "brief" else "PhytoFlow_Figure.svg")
        out.write_bytes(brief_svg(book) if fmt == "brief" else plate(book))
    elif fmt in ("html", "slides"):
        out = folder / ("PhytoFlow_Report.html" if fmt == "html" else "PhytoFlow_Slides.html")
        out.write_bytes(html_book(book, book.figures(), fmt == "slides"))
    elif fmt == "zip":
        out = folder / "PhytoFlow_FigureBook.zip"
        images = book.figures()
        with ZipFile(out, "w", ZIP_DEFLATED, compresslevel=5) as z:
            write_editable(z, book, images)
            z.writestr("Figure.svg", plate(book))
            if book.brief:
                z.writestr("Brief.svg", brief_svg(book))
            z.writestr("Report.html", html_book(book, images))
            z.writestr("Slides.html", html_book(book, images, True))
            expanded = sum(entry.file_size for entry in z.infolist())
        # Never hand out an archive that our own importer would reject for size.
        check(out.stat().st_size <= MAX_ZIP and expanded <= MAX_EXPANDED,
              "Book archive too large. Split the figures / 图册压缩包过大，请分册导出")
    else:
        raise ValueError(BAD)
    return out


def reopen(raw):
    """Ignore any stored report markup. Rebuild from metadata and passive figures only."""
    with DataArchive(raw, max_entries=MAX_PARTS+8, max_bytes=MAX_EXPANDED) as z:
        m = json_object(z.read("manifest.json", 4096))
        check(m.get("schema") == "phytoflow-book-1" and isinstance(m.get("project_sha256"), str), BAD)
        data = json_object(z.read("figure_book.json", MIB, m["project_sha256"]))
        items = data.get("items")
        check(isinstance(items, list) and 1 <= len(items) <= MAX_PARTS, BAD)
        size = 0
        for letter, item in zip(string.ascii_uppercase, items):
            check(isinstance(item, dict) and isinstance(item.get("sha256"), str) and "svg" not in item, BAD)
            svg = z.read("figures/"+letter+".svg", MAX_SVG, item.pop("sha256"))
            size += len(svg)
            check(size <= MAX_BYTES, BAD)
            figure = static_svg(svg.decode("utf8"))
            item["svg"] = figure.xml().decode()
    return Book.model_validate(data)
