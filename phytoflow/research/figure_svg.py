"""Narrow passive SVG subset for assembling PhytoFlow's own exported figures.

Parse as XML, reconstruct fresh elements, never execute SVG markup, scripts, CSS
rules or external references. Only local clip paths and leaf glyphs can be reused.
"""

from __future__ import annotations

import base64
import io
import math
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass

from .tables import check

MIB = 1024**2
MAX_SVG = 10 * MIB
INVALID = "Unsupported or unsafe figure / 图形包含不支持的内容"
_NS = "{http://www.w3.org/2000/svg}"
_XLINK = "{http://www.w3.org/1999/xlink}"
_DOCTYPE = re.compile(r'<!DOCTYPE svg PUBLIC "-//W3C//DTD SVG 1\.1//EN"\s+"http://www\.w3\.org/Graphics/SVG/1\.1/DTD/svg11\.dtd">')
_ALLOWED = set("svg title desc defs g clipPath rect circle ellipse path polygon polyline line text tspan use image".split())
_PAINT = set(("fill stroke fill-rule clip-rule fill-opacity stroke-opacity stroke-width stroke-linejoin stroke-linecap "
              "stroke-dasharray stroke-dashoffset stroke-miterlimit opacity font-weight font-family font-style "
              "font-size font-stretch font-variant text-anchor dominant-baseline letter-spacing").split())
_ALLOWED_ATTR = _PAINT | set(("id x y dx dy r rx ry cx cy x1 x2 y1 y2 width height viewBox transform d points "
                              "preserveAspectRatio clip-path").split())
_LOCAL = re.compile(r"[a-zA-Z0-9_.:-]{1,160}")
_NUM = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?"
_LENGTH = re.compile("(" + _NUM + ")(pt|px|%)?")
_VALUE = re.compile(r"""[\w#+.,%'" :\-]+""", re.UNICODE)
MAX_ELEMENTS = 170_000


@dataclass
class Figure:
    root: ET.Element
    width: float
    height: float
    raster: bool

    def xml(self):
        return ET.tostring(self.root, encoding="utf-8")


def _length(value):
    m = _LENGTH.fullmatch(value)
    check(m is not None and m.group(2) != "%", INVALID)
    return float(m.group(1))


def _view(root):
    if root.get("viewBox"):
        parts = re.split(r"[ ,\s]+", root.get("viewBox").strip())
        check(len(parts) == 4, INVALID)
        dims = [float(x) for x in parts]
    else:
        dims = [0., 0., _length(root.get("width", "")), _length(root.get("height", ""))]
    check(all(math.isfinite(v) and abs(v) <= 150_000 for v in dims)
          and 0 < dims[2] and 0 < dims[3] and 0.015 <= dims[2]/dims[3] <= 68, INVALID)
    return dims


def _png(value):
    from PIL import Image

    header = "data:image/png;base64,"
    check(value.startswith(header), INVALID)
    try:
        buf = base64.b64decode("".join(value[len(header):].split()), validate=True)
        with Image.open(io.BytesIO(buf), formats=["PNG"]) as img:
            check(img.width*img.height <= 16_000_000, INVALID)
            img.verify()
    except (ValueError, OSError, SyntaxError, EOFError, Image.DecompressionBombError) as exc:
        raise ValueError(INVALID) from exc
    return header + base64.b64encode(buf).decode("ascii")


def _presentation(key, value):
    if key in ("fill", "stroke") and re.fullmatch(r"(?:rgb|hsl)a?\([\d\s%,.+-]+\)", value):
        return
    check(len(value) <= 2048 and _VALUE.fullmatch(value), INVALID)


def static_svg(raw: str, prefix="") -> Figure:
    """Return a portable figure. Rebase IDs to keep panels' glyphs and clips independent."""
    check(isinstance(raw, str) and 0 < len(raw.encode()) <= MAX_SVG, INVALID)
    raw = _DOCTYPE.sub("", raw, count=1)
    check("<!DOCTYPE" not in raw and "<!ENTITY" not in raw and "\0" not in raw, INVALID)
    try:
        source = ET.fromstring(raw)
    except (ET.ParseError, UnicodeError, LookupError) as exc:
        raise ValueError(INVALID) from exc
    check(source.tag in ("svg", _NS + "svg"), INVALID)
    view = _view(source)
    ids, refs, count, pixels = {}, [], 0, 0

    def clean(old, depth=0, in_clip=False):
        nonlocal count, pixels
        count += 1
        check(count <= MAX_ELEMENTS and depth <= 36, INVALID)
        tag = old.tag.removeprefix(_NS)
        if tag in ("metadata", "style"):
            return None
        check(tag in _ALLOWED and (depth == 0 or tag != "svg"), INVALID)
        check(not in_clip or tag in ("g", "path", "rect", "circle", "ellipse", "polygon", "polyline"), INVALID)
        n = ET.Element(tag)
        if tag in ("title", "text", "desc", "tspan"):
            n.text = old.text
        attrs = dict(old.attrib)
        for css in attrs.pop("style", "").split(";"):
            if not css.strip():
                continue
            prop, sep, val = css.partition(":")
            prop = prop.strip()
            check(sep and prop in _PAINT and val.strip(), INVALID)
            attrs[prop] = val.strip()
        for k, value in attrs.items():
            v = value.strip()
            if k == "id":
                check(_LOCAL.fullmatch(v) and v not in ids, INVALID)
                ids[v] = tag
                v = prefix+v
            elif k in ("href", _XLINK+"href"):
                check("xlink:href" not in n.attrib, INVALID)
                if tag == "use":
                    check(v.startswith("#") and _LOCAL.fullmatch(v[1:]), INVALID)
                    refs.append((v[1:], "glyph"))
                    v = "#"+prefix+v[1:]
                elif tag == "image":
                    pixels += 1
                    check(pixels <= 20, INVALID)
                    v = _png(v)
                else:
                    raise ValueError(INVALID)
                k = "xlink:href"
            elif k == "clip-path":
                m = re.fullmatch(r"url\(#([a-zA-Z0-9_.:-]{1,160})\)", v)
                check(m and not in_clip and tag != "clipPath", INVALID)
                refs.append((m.group(1), "clip"))
                v = "url(#"+prefix+m.group(1)+")"
            elif k in _PAINT:
                _presentation(k, v)
            elif k == "transform":
                check(len(v) <= 1024 and re.fullmatch(
                    r"(?:(?:translate|matrix|rotate|scale|skewX|skewY)\([0-9eE+.,\s-]+\)[\s,]*)+", v), INVALID)
            elif k in ("d", "points"):
                check(re.fullmatch(r"[0-9MmLlHhVvCcSsQqTtAaZzeE+.,\s-]*", v), INVALID)
            elif k not in _ALLOWED_ATTR:
                # Drop interactions, accessibility IDs, authoring metadata and namespaces.
                check(not k.lower().startswith("on"), INVALID)
                continue
            elif k == "preserveAspectRatio":
                check(re.fullmatch(r"[a-zA-Z ]{1,60}", v), INVALID)
            else:
                check(len(v) <= 2048 and re.fullmatch(r"[0-9eE+.,\s%a-z-]+", v), INVALID)
            n.set(k, v)
        if tag in ("use", "image"):
            check("xlink:href" in n.attrib, INVALID)
        for child in old:
            if tag not in ("svg", "g", "clipPath", "defs", "text", "tspan"):
                check(child.tag.removeprefix(_NS) in ("title", "desc"), INVALID)
            part = clean(child, depth+1, in_clip or tag == "clipPath")
            if part is not None:
                if tag in ("text", "tspan"):
                    part.tail = child.tail
                n.append(part)
        return n

    root = clean(source)
    for target, purpose in refs:
        check(ids.get(target) in ({"clipPath"} if purpose == "clip" else
                                  {"path", "circle", "ellipse", "rect", "polygon", "polyline"}), INVALID)
    root.set("xmlns", _NS[1:-1])
    root.set("xmlns:xlink", _XLINK[1:-1])
    root.set("viewBox", " ".join(str(v) for v in view))
    root.set("width", str(view[2]))
    root.set("height", str(view[3]))
    root.set("preserveAspectRatio", "xMidYMid meet")
    root.attrib = dict(sorted(root.attrib.items()))
    return Figure(root, view[2], view[3], bool(pixels))
