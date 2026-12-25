"""The source and master grammars are deliberately separate.

No incoming element is attached to a displayed document. All sources pass through
an XML allowlist and a reference-closure check, including installed chart output.
"""

from __future__ import annotations

from dataclasses import dataclass
import io
import re
import xml.etree.ElementTree as ET

from matplotlib.colors import CSS4_COLORS

from phytoflow.charts import layouts
from phytoflow.core.archive_data import digest
from .geometry import NUM, PATH_LIMIT, numbers, path_data, scalar, transform
from .policy import (MAX_DRAW_BYTES, MAX_INSTANCES, MAX_MASTER, MAX_SVG, PT, ComposerError,
                     budget, check_private, decimal, fmt, require)

SVG = "http://www.w3.org/2000/svg"
XLINK = "http://www.w3.org/1999/xlink"
XML = "http://www.w3.org/XML/1998/namespace"
_DC = "http://purl.org/dc/elements/1.1/"
_CC = "http://creativecommons.org/ns#"
_RDF = "http://www.w3.org/1999/02/22-rdf-syntax-ns#"
_MPL_DOC = ('<!DOCTYPE svg PUBLIC "-//W3C//DTD SVG 1.1//EN"\n'
            '  "http://www.w3.org/Graphics/SVG/1.1/DTD/svg11.dtd">')
_DECL = re.compile(r"""^<\?xml\s+version=['"]1\.0['"](?:\s+encoding=['"](?:utf-8|UTF-8)['"])?"""
                   r"""(?:\s+standalone=['"](?:no|yes)['"])?\s*\?>""")
_ID = re.compile(r"[A-Za-z_][A-Za-z0-9_.-]{0,127}")
_CLIP = re.compile(r"url\(#([A-Za-z_][A-Za-z0-9_.-]{0,127})\)")
_SHAPES = {"rect", "line", "polygon", "polyline", "circle", "ellipse", "path"}
_CHILDREN = {
    "svg": {"defs", "g", "text", "title", "desc", "use", "clipPath", *_SHAPES},
    "defs": {"g", "clipPath", *_SHAPES},
    "clipPath": _SHAPES, "text": {"tspan"}, "tspan": {"tspan"},
}
_CHILDREN["g"] = _CHILDREN["svg"]
_GEOM = {
    "svg": {"width", "height", "viewBox", "version", "preserveAspectRatio"},
    "text": {"x", "y", "dx", "dy", "xml:space"},
    "tspan": {"x", "y", "dx", "dy", "xml:space"},
    "rect": {"x", "y", "width", "height"}, "circle": {"cx", "cy", "r"},
    "ellipse": {"cx", "cy", "rx", "ry"}, "line": {"x1", "x2", "y1", "y2"},
    "polygon": {"points"}, "polyline": {"points"}, "path": {"d"},
    "use": {"href", "xlink:href", "x", "y"}, "clipPath": {"clipPathUnits"},
}
_REQUIRED = {
    "svg": {"viewBox"}, "path": {"d"}, "polygon": {"points"}, "polyline": {"points"},
    "rect": {"width", "height"}, "ellipse": {"rx", "ry"}, "circle": {"r"}, "clipPath": {"id"},
}
_ENUM = {
    "stroke-linecap": ("butt", "round", "square"), "stroke-linejoin": ("round", "miter", "bevel"),
    "font-style": ("normal", "italic", "oblique"),
    "font-weight": ("normal", "bold", "100", "200", "300", "400", "500", "600", "700", "800", "900"),
    "text-anchor": ("start", "middle", "end"), "fill-rule": ("nonzero", "evenodd"),
    "clip-rule": ("nonzero", "evenodd"),
}
_PAINT = {"fill", "stroke", "color", "stroke-width", "stroke-miterlimit", "stroke-dasharray",
          "stroke-dashoffset", "fill-opacity", "stroke-opacity", "opacity", "font-family",
          "font-size", "clip-path", *_ENUM}
FONT_NAMES = frozenset((*layouts.FONTS, *layouts.CJK, "Heiti TC", "DejaVu Serif", "DejaVu Sans Mono",
                       "Liberation Serif", "Liberation Mono", "Times New Roman", "Verdana", "Calibri",
                       "sans-serif", "serif", "monospace"))
_SVG_ERROR = "只接收带真实 viewBox 的受控静态矢量 SVG / Supply an allowed static vector SVG with a true viewBox."
_STYLE_ERROR = "改用本地字体、绝对字号和受支持的静态样式 / Use approved local fonts, absolute sizes and plain styles."
_REF_ERROR = "引用必须指向同图唯一的基本形状或裁剪 / Use unique local shape and clip references."


@dataclass(frozen=True)
class Vector:
    data: bytes
    view_box: tuple
    dimensions: tuple
    elements: int
    drawn_bytes: int

    @property
    def sha(self):
        return digest(self.data)


def _allow(ok, code="svg", field="svg", reason=_SVG_ERROR):
    require(ok, field, code, reason)


def _xml(raw, *, own=False, master=False):
    budget(len(raw) <= (MAX_MASTER if master else MAX_SVG), "svg")
    try:
        text = raw.decode("utf-8-sig").replace("\r\n", "\n")
        _allow("\0" not in text, "encoding")
        # Keep the declaration for XML's own grammar checks. No external
        # entity is ever passed to the parser, even for registered charts.
        decl = _DECL.match(text)
        start = decl.end() if decl else 0
        body = text[start:].lstrip()
        if own and body.startswith(_MPL_DOC):
            body = body[len(_MPL_DOC):]
        _allow("<?" not in body and not re.search(r"<!\s*(?:DOCTYPE|ENTITY|\[CDATA)", body, re.I),
               "declaration")
        allowed = {SVG, XLINK, XML}
        if own:
            allowed.update((_DC, _CC, _RDF))
        events = ET.iterparse(io.StringIO(text[:start] + body), events=("start", "end", "start-ns"))
        depth = count = 0
        for kind, node in events:
            if kind == "start-ns":
                _allow(node[1] in allowed, "namespace")
            elif kind == "start":
                depth += 1
                count += 1
                budget(depth <= (39 if master else 36) and count <= (MAX_INSTANCES + 64 if master else 170_000), "svg")
                budget(len(node.attrib) <= 48, "attributes")
            else:
                depth -= 1
        root = events.root
    except (UnicodeError, ET.ParseError, LookupError) as exc:
        raise ComposerError("xml", "svg", _SVG_ERROR) from exc
    _allow(root.tag in (f"{{{SVG}}}svg", "svg"), "root")
    return root


def _name(raw):
    if raw.startswith("{" + SVG + "}"):
        return raw.split("}", 1)[1]
    _allow("}" not in raw, "namespace")
    return raw


def _unit(v, field):
    match = re.fullmatch("(" + NUM + r")(mm|in|pt|px)?", v)
    _allow(match, "unit", field)
    n = scalar(match[1], field, lo=1e-9)
    unit = match[2] or "px"
    return decimal(n) + unit, n * {"mm": 1, "in": 25.4, "pt": 1/PT, "px": 25.4/96}[unit]


def _color(v):
    if v in ("none", "currentColor"):
        return v
    if v.lower() in CSS4_COLORS:
        return CSS4_COLORS[v.lower()].lower()
    if re.fullmatch("#[a-fA-F0-9]{3}", v):
        return "#" + "".join(c.lower()*2 for c in v[1:])
    if re.fullmatch("#[a-fA-F0-9]{6}", v):
        return v.lower()
    if re.fullmatch(r"rgb\(\s*\d{1,3}\s*,\s*\d{1,3}\s*,\s*\d{1,3}\s*\)", v, re.ASCII):
        rgb = [int(n) for n in v[4:-1].split(",")]
        _allow(max(rgb) <= 255, "color", "color")
        return "#" + bytes(rgb).hex()
    raise ComposerError("color", "color", _STYLE_ERROR)


def _font(v):
    names = []
    for part in v.split(","):
        name = part.strip()
        if len(name) >= 2 and name[0] == name[-1] and name[0] in ("'", '"'):
            name = name[1:-1]
        _allow(name in FONT_NAMES, "font", "font-family", _STYLE_ERROR)
        names.append(name)
    budget(len(names) <= 12, "font-family")
    return ", ".join(names)


def _paint(k, v):
    _allow(k in _PAINT and bool(v), "style", "style", _STYLE_ERROR)
    if k in _ENUM:
        _allow(v in _ENUM[k], "style", k, _STYLE_ERROR)
        return v
    if k in ("fill", "stroke", "color"):
        return _color(v)
    if k == "clip-path":
        _allow(_CLIP.fullmatch(v), "reference", k, _REF_ERROR)
        return v
    if k == "font-family":
        return _font(v)
    if k == "font-size":
        match = re.fullmatch("(" + NUM + r")(px|pt)?", v)
        _allow(match, "size", k, _STYLE_ERROR)
        size = scalar(match[1], k, 1e-6, 10_000) * (96 / 72 if match[2] == "pt" else 1)
        _allow(size <= 10_000, "size", k)
        return decimal(size)
    if k == "stroke-dasharray":
        if v == "none":
            return v
        seq = numbers(v, k)
        _allow(min(seq) >= 0 and max(seq) > 0, "dash", k)
        return " ".join(map(decimal, seq))
    if k.endswith("opacity"):
        return decimal(scalar(v, k, 0, 1))
    if k == "stroke-width":
        v = v.removesuffix("px")
    return decimal(scalar(v, k, -100_000 if k == "stroke-dashoffset" else 1 if k == "stroke-miterlimit" else 0, 100_000))


def _inline(value, own):
    out = {}
    budget(len(value) <= 8192, "style")
    for pair in value.split(";"):
        if not pair.strip():
            continue
        name, sep, v = pair.partition(":")
        name, v = name.strip(), v.strip()
        _allow(sep and name not in out, "style", "style", _STYLE_ERROR)
        if name == "font" and own:
            parts = re.fullmatch(r"(?:(normal|italic|oblique)\s+)?(?:(bold|[1-9]00)\s+)?(" +
                                 NUM + r"(?:pt|px))\s+(.+)", v)
            _allow(parts, "font", "font", _STYLE_ERROR)
            out.update({"font-style": parts[1] or "normal", "font-weight": parts[2] or "normal",
                        "font-size": _paint("font-size", parts[3]), "font-family": _font(parts[4])})
        else:
            out[name] = _paint(name, v)
    return out


def _attributes(tag, node, own):
    attrs = {}
    for key, value in node.attrib.items():
        value = value.strip()
        key = {f"{{{XLINK}}}href": "xlink:href", f"{{{XML}}}space": "xml:space"}.get(key, key)
        _allow("}" not in key and not key.lower().startswith("on"), "attribute")
        if key == "style":
            continue
        if key == "id":
            _allow(_ID.fullmatch(value), "id")
        elif key == "transform" and tag not in ("svg", "defs", "tspan", "title", "desc"):
            value = transform(value)[0]
        elif key in _PAINT:
            value = _paint(key, value)
        elif key in _GEOM.get(tag, ()):
            if key == "viewBox":
                box = numbers(value, key)
                _allow(len(box) == 4 and max(map(abs, box)) <= 150000 and min(box[2:]) > 0 and
                       .015 <= box[2]/box[3] <= 68, "viewBox", key)
                value = " ".join(map(decimal, box))
            elif tag == "svg" and key in ("width", "height"):
                value = _unit(value, key)[0]
            elif key == "preserveAspectRatio":
                _allow(value == "xMidYMid meet", "aspect", key)
            elif key == "version":
                _allow(value in ("1.0", "1.1", "2.0"), "version")
                continue
            elif key == "clipPathUnits":
                _allow(value == "userSpaceOnUse", "clip", key)
            elif key == "xml:space":
                _allow(value in ("preserve", "default"), "space", key)
            elif key in ("href", "xlink:href"):
                _allow(value.startswith("#") and _ID.fullmatch(value[1:]), "reference", "href", _REF_ERROR)
            elif key == "points":
                coords = numbers(value, key, PATH_LIMIT)
                _allow(len(coords) % 2 == 0 and len(coords) >= (6 if tag == "polygon" else 4), "points", key)
                value = " ".join(map(decimal, coords))
            elif key == "d":
                value = path_data(value)
            else:
                low = 0 if key in ("width", "height", "r", "rx", "ry") else -10_000_000
                value = decimal(scalar(value, key, low))
        else:
            raise ComposerError("attribute", "svg", _SVG_ERROR)
        attrs[key] = value
    attrs.update(_inline(node.get("style", ""), own))
    _allow(_REQUIRED.get(tag, set()) <= attrs.keys(), "required")
    if tag == "use":
        ref = attrs.get("href", attrs.get("xlink:href"))
        _allow(ref and attrs.get("xlink:href", ref) == ref, "reference", "href", _REF_ERROR)
        attrs.update({"href": ref, "xlink:href": ref})
    return dict(sorted(attrs.items()))


def _metadata(node):
    allowed = {f"{{{ns}}}{tag}" for ns, names in ((_RDF, ("RDF",)), (_CC, ("Work", "Agent")),
               (_DC, ("type", "date", "format", "creator", "title"))) for tag in names}
    _allow(not node.attrib, "metadata")
    for child in list(node.iter())[1:]:
        _allow(child.tag in allowed and (not child.attrib or
               child.attrib == {f"{{{_RDF}}}resource": "http://purl.org/dc/dcmitype/StillImage"}), "metadata")


def _copy(node, tag, own):
    result = ET.Element(tag, _attributes(tag, node, own))
    if tag in ("title", "desc", "text", "tspan"):
        check_private(node.text or "", "text")
        result.text = node.text
    else:
        _allow(not (node.text or "").strip(), "text")
    for child in node:
        child_tag = _name(child.tag)
        if child_tag.lower() == "image":
            raise ComposerError("bitmap", "image",
                                "源图含位图或图像引用。请减少密集图层后重画，或选择纯矢量 SVG。"
                                " / Raster or linked image found. Redraw with fewer marks or choose a vector-only SVG.")
        if tag not in ("text", "tspan"):
            _allow(not (child.tail or "").strip(), "text")
        if tag == "svg" and child_tag == "metadata":
            _metadata(child)
            continue
        if own and tag == "defs" and child_tag == "style":
            _allow(not len(child) and child.attrib == {"type": "text/css"} and
                   re.sub(r"\s", "", child.text or "") == "*{stroke-linejoin:round;stroke-linecap:butt}", "style")
            continue
        _allow(child_tag in _CHILDREN.get(tag, ()), "element")
        out = _copy(child, child_tag, own)
        if tag in ("text", "tspan"):
            check_private(child.tail or "", "text")
            out.tail = child.tail
        result.append(out)
    if tag == "clipPath":
        _allow(len(result) > 0 and "clip-path" not in result.attrib and
               not any("clip-path" in c.attrib for c in result), "clip")
    if tag == "svg" and own and any(e.tag in ("style", f"{{{SVG}}}style") for e in node.iter()):
        # The fixed Matplotlib wildcard sets these values on every shape.
        for child in result.iter():
            if child.tag in _SHAPES:
                child.attrib.setdefault("stroke-linejoin", "round")
                child.attrib.setdefault("stroke-linecap", "butt")
                child.attrib = dict(sorted(child.attrib.items()))
    return result


def _references(root, prefix=None):
    named = {}
    for node in root.iter():
        name = node.get("id")
        if name:
            _allow(name not in named, "duplicate_id", "id", _REF_ERROR)
            named[name] = node
    ids = {old: (f"v{i}" if prefix is None else prefix + old) for i, old in enumerate(named, 1)}
    extra, count = 0, 0
    cost = {}

    def charge(target):
        nonlocal extra, count
        if target not in cost:
            cost[target] = len(ET.tostring(target, encoding="utf-8")), sum(1 for _ in target.iter())
        size, n = cost[target]
        count += n
        extra += size
        budget(count <= MAX_INSTANCES and extra <= MAX_DRAW_BYTES, "references")

    for node in root.iter():
        count += 1
        if node.tag == "use":
            source = node.get("href")[1:]
            target = named.get(source)
            _allow(target is not None and target.tag in _SHAPES and not len(target) and
                   "clip-path" not in target.attrib, "reference", "href", _REF_ERROR)
            charge(target)
            node.set("xlink:href", "#" + ids[source])
            node.set("href", "#" + ids[source])
        clip = node.get("clip-path")
        if clip:
            name = _CLIP.fullmatch(clip)[1]
            _allow(name in named and named[name].tag == "clipPath", "reference", "clip-path", _REF_ERROR)
            charge(named[name])
            node.set("clip-path", "url(#" + ids[name] + ")")
        if node.get("id"):
            node.set("id", ids[node.get("id")])
    return count, extra


def _plain(root):
    """Read back *serialized* output without widening the upload grammar."""
    for node in root.iter():
        node.tag = _name(node.tag)
        node.attrib = {k.replace("{" + XLINK + "}", "xlink:").replace("{" + XML + "}", "xml:"): v
                       for k, v in node.attrib.items()}
    return root


def serialize(root):
    root.set("xmlns", SVG)
    if any(n.tag == "use" for n in root.iter()):
        root.set("xmlns:xlink", XLINK)
    return ET.tostring(root, encoding="utf-8")


def _clean(raw, own):
    root = _copy(_xml(raw, own=own), "svg", own)
    # Browsers choose different generic defaults. Make the agreed fallback
    # explicit for sources that supply live text without a typeface.
    if any(n.tag == "text" and "font-family" not in n.attrib for n in root.iter()):
        root.attrib.setdefault("font-family", "DejaVu Sans")
        root.attrib = dict(sorted(root.attrib.items()))
    count, extra = _references(root)
    data = serialize(root)
    budget(len(data) <= MAX_SVG and count <= MAX_INSTANCES and len(data) + extra <= MAX_DRAW_BYTES, "svg")
    vb = tuple(map(float, root.get("viewBox").split()))
    dims = tuple(_unit(root.get(k), k)[1] if root.get(k) else None for k in ("width", "height"))
    return Vector(data, vb, dims, count, len(data) + extra)


def clean(raw, *, registered=False):
    first = _clean(raw, registered)
    again = _clean(first.data, False)
    _allow(again.data == first.data, "unstable")
    return again


def _build(page, geometry, vectors):
    w, h = (page[k + "_mm"] for k in ("width", "height"))
    root = ET.Element("svg", width=fmt(w) + "mm", height=fmt(h) + "mm",
                      viewBox="0 0 " + fmt(w*PT) + " " + fmt(h*PT))
    for i, (geo, vector) in enumerate(zip(geometry["panels"], vectors, strict=True), 1):
        group = ET.SubElement(root, "g", id="panel-" + geo["letter"])
        caption = ET.SubElement(group, "text", geo["label"].copy())
        caption.text = geo["letter"]
        inner = _plain(_xml(vector.data))
        _references(inner, f"p{i:02d}_")
        inner.attrib.update(zip(("x", "y", "width", "height"), map(fmt, geo["content_pt"])))
        inner.set("preserveAspectRatio", "xMidYMid meet")
        group.append(inner)
    data = serialize(root)
    budget(len(data) <= MAX_MASTER, "master")
    return data


def master(page, geometry, vectors, *, expected=None):
    budget(sum(v.drawn_bytes for v in vectors) <= MAX_DRAW_BYTES and
           sum(v.elements for v in vectors) <= MAX_INSTANCES, "instances")
    data = _build(page, geometry, vectors)
    if expected is not None:
        _allow(expected == data, "master_mismatch", "figure.svg")
    root = _plain(_xml(data, master=True))
    _allow(len(root) == len(vectors) and serialize(root) == data, "master")
    # Only these fixed two-child groups may introduce another SVG viewport.
    for i, group in enumerate(root, 1):
        _allow(group.tag == "g" and [node.tag for node in group] == ["text", "svg"] and
               group[0].text == chr(64 + i) and group.get("id") == "panel-" + group[0].text, "master")
        inner = group[1]
        _allow(all(n.get("id", f"p{i:02d}_").startswith(f"p{i:02d}_") for n in inner.iter()), "prefix")
        _references(inner, "")
    return data, root
