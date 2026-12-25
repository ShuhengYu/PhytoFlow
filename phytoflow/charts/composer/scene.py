"""Walk only the validated master, in document order and in top-down page pt.

The same traversal computes the preflight and sends paths and live text to the
two output devices. It never draws a bitmap during preview.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import math
import re
import time

import numpy as np
from matplotlib.path import Path
from matplotlib.transforms import Affine2D, Bbox

from .geometry import checked_matrix, shape, transform
from .policy import PT, ComposerError, budget, checkpoint, require

_DEFAULT = {"font-size": "16", "font-family": "DejaVu Sans", "font-weight": "normal",
            "font-style": "normal", "text-anchor": "start", "fill": "#000000", "stroke": "none",
            "color": "#000000", "stroke-width": "1", "stroke-linecap": "butt", "stroke-linejoin": "miter",
            "stroke-miterlimit": "4", "stroke-dashoffset": "0", "stroke-dasharray": "none",
            "stroke-opacity": "1", "fill-opacity": "1", "fill-rule": "nonzero", "clip-rule": "nonzero",
            "xml:space": "default"}
_OVERFLOW = "文字或图形超出视口，请回到源图调整 / Text or geometry exceeds its viewport. Adjust the source."
_UNSUPPORTED = {
    "group_alpha": "请在源图取消整组透明度 / Remove group opacity in the source.",
    "split_alpha": "请勿在填色和描边透明度之上叠加整体透明度 / Remove nested paint and object opacity.",
    "fill_rule": "奇偶填充或裁剪 / Even-odd fill or clip",
    "multiclip": "组合裁剪 / Compound clipping",
    "stroke_transform": "非等比线宽 / Anisotropic stroke",
    "text_transform": "倾斜、镜像或非等比文字 / Skewed, mirrored or anisotropic text",
    "text_style": "带描边、局部裁剪或特殊排版的文字 / Stroked, clipped or complex text",
    "tiny_text": "字号超出后端精度 / Text size outside backend precision",
    "embedding": "字体不允许可编辑 TrueType 子集嵌入 / Editable TrueType subset unavailable",
    "variable": "可变字体字重无法核准 / Variable font weight cannot be matched",
    "miter": "自定义斜接限制 / Custom miter limit",
}


def _style(parent, node):
    return parent | {k: v for k, v in node.items() if k in _DEFAULT}


def _transform(node, parent):
    if "transform" not in node.attrib:
        return parent
    tr = (transform(node.get("transform"))[1] + parent).frozen()
    checked_matrix(tr)
    return tr


def _scales(tr):
    a, b, c, d, *_ = tr.to_values()
    # Singular values of the linear 2 x 2 part.
    u, v = math.hypot(a+d, b-c), math.hypot(a-d, b+c)
    return abs(u-v) / 2, (u+v) / 2


def _color(st, key, opacity):
    value = st[key]
    if value == "currentColor":
        value = st["color"]
        if value == "currentColor":
            value = "#000000"
    alpha = float(st[key + "-opacity"]) * opacity
    return (value, alpha) if value != "none" and alpha else None


@dataclass
class Glyphs:
    text: str
    face: object
    size: float
    x: float
    y: float
    angle: float


@dataclass
class Primitive:
    path: Path | None
    text: Glyphs | None
    fill: tuple | None
    stroke: tuple | None
    width: float
    style: dict
    clip: Path | None
    panel: str
    scale: float
    paint_alpha: float = 1.


@dataclass
class Observed:
    ref: str
    faces: dict = field(default_factory=dict)
    substitutions: set = field(default_factory=set)
    sizes: list = field(default_factory=list)
    widths: list = field(default_factory=list)
    colors: dict = field(default_factory=dict)
    reasons: dict = field(default_factory=dict)
    clipping: bool = False
    path_count: int = 0
    text_count: int = 0
    text_chars: int = 0
    letters: list = field(default_factory=list)

    def restrict(self, code, formats=("pdf", "png")):
        for fmt in formats:
            self.reasons.setdefault(fmt, _UNSUPPORTED[code])

    def colors_used(self, fill, stroke):
        for color in (fill, stroke):
            if color and len(self.colors) < 128:
                self.colors[color] = None

    def describe(self):
        return dict(ref=self.ref, fonts=list(self.faces.values()), substitutions=sorted(self.substitutions),
                    text_size_pt=[min(self.sizes), max(self.sizes)] if self.sizes else None,
                    stroke_width_pt=[min(self.widths), max(self.widths)] if self.widths else None,
                    colors=[list(c) for c in self.colors], manual_clip_check=self.clipping,
                    text_runs=self.text_count, paths=self.path_count, format_limits=self.reasons)


def _bbox_seen(bounds, viewport, text, clip):
    if clip is not None:
        clipped = Bbox.intersection(bounds, clip.get_extents())
        if clipped is None:
            require(not text, "text", "clipped_text", _OVERFLOW)
            return False
        if text:
            require(np.allclose(clipped.extents, bounds.extents, rtol=0, atol=.001), "text", "clipped_text", _OVERFLOW)
        bounds = clipped
    require(bounds.x0 >= viewport.x0 - .001 and bounds.y0 >= viewport.y0 - .001 and
            bounds.x1 <= viewport.x1 + .001 and bounds.y1 <= viewport.y1 + .001,
            "text" if text else "geometry", "overflow", _OVERFLOW)
    return True


class _Walker:
    def __init__(self, fonts, current, owner, sink, deadline):
        self.fonts, self.current, self.owner, self.sink = fonts, current, owner, sink
        self.deadline = deadline
        self.named = {}
        self.shapes = {}
        self.clips = {}
        self.nodes = 0

    def path(self, node):
        if "id" not in node.attrib:
            return shape(node)
        if node not in self.shapes:
            self.shapes[node] = shape(node)
        return self.shapes[node]

    def clip(self, node, tr, previous):
        if not node.get("clip-path"):
            return previous
        self.current.clipping = True
        target = self.named[node.get("clip-path")[5:-1]]
        key = (target, tuple(tr.to_values()))
        if previous is not None or len(target) != 1:
            self.current.restrict("multiclip")
        if key not in self.clips:
            base = _transform(target, tr)
            paths = []
            for item in target:
                if item.get("clip-rule", target.get("clip-rule")) == "evenodd":
                    self.current.restrict("fill_rule")
                paths.append(self.path(item).transformed(_transform(item, base)))
            self.clips[key] = paths[0] if len(paths) == 1 else Path.make_compound_path(*paths)
        return self.clips[key]

    def walk(self, node, tr, parent, viewport, clip=None, opacity=1., label=False):
        tag = node.tag
        if tag in ("defs", "clipPath", "title", "desc"):
            return
        self.nodes += 1
        if self.nodes % 200 == 1:
            checkpoint()
            budget(time.monotonic() <= self.deadline, "render_time")
        tr = _transform(node, tr)
        st = _style(parent, node)
        own_alpha = float(node.get("opacity", "1"))
        alpha = opacity * own_alpha
        clip = self.clip(node, tr, clip)
        if tag in ("svg", "g"):
            if own_alpha < 1:
                self.current.restrict("group_alpha")
            for child in node:
                self.walk(child, tr, st, viewport, clip, alpha)
        elif tag == "use":
            target = self.named[node.get("href")[1:]]
            shift = Affine2D().translate(float(node.get("x", 0)), float(node.get("y", 0)))
            self.walk(target, (shift + tr).frozen(), st, viewport, clip, alpha)
        elif tag == "text":
            self.text(node, tr, st, viewport, clip, alpha, label)
        else:
            self.draw(node, tr, st, viewport, clip, alpha)

    def draw(self, node, tr, st, viewport, clip, opacity):
        current = self.current
        low, scale = _scales(tr)
        fill = _color(st, "fill", opacity) if node.tag != "line" else None
        width = float(st["stroke-width"]) * scale
        stroke = _color(st, "stroke", opacity) if width else None
        if not fill and not stroke:
            return
        paint_alpha = 1.
        if fill and stroke and opacity < 1:
            # SVG applies opacity to the painted shape as a whole, so blending
            # fill and stroke independently would darken their shared edge.
            if fill[1] == stroke[1] == opacity:
                paint_alpha = opacity
            else:
                current.restrict("split_alpha")
        if fill and st["fill-rule"] == "evenodd":
            current.restrict("fill_rule")
        if stroke and not math.isclose(low, scale, rel_tol=1e-7):
            current.restrict("stroke_transform")
        if stroke and st["stroke-linejoin"] == "miter" and st["stroke-miterlimit"] != "4":
            current.restrict("miter")
        path = self.path(node).transformed(tr)
        path.should_simplify = False
        bounds = path.get_extents()
        if not stroke and (not bounds.width or not bounds.height):
            return
        if not _bbox_seen(bounds, viewport, False, clip):
            # A stroke can enter a clip even when its centreline is outside.
            # Keep it for the vector device, which applies the actual clip.
            current.clipping = True
            if not stroke or Bbox.intersection(bounds.padded(5*width), clip.get_extents()) is None:
                return
        if stroke:
            current.widths.append(width)
            if (bounds.x0 - width/2 < viewport.x0 or bounds.x1 + width/2 > viewport.x1 or
                    bounds.y0 - width/2 < viewport.y0 or bounds.y1 + width/2 > viewport.y1):
                # Existing edge strokes may be intentional. No additional crop is added.
                current.clipping = True
        current.colors_used(fill, stroke)
        current.path_count += 1
        if self.sink:
            self.sink(Primitive(path, None, fill, stroke, width, st, clip, self.owner, scale, paint_alpha))

    def _spans(self, node, st, alpha):
        """Emit ordered text fragments and explicit position resets."""
        if node.tag == "tspan":
            st = _style(st, node)
            alpha *= float(node.get("opacity", 1))
            if node.get("clip-path"):
                self.current.restrict("text_style")
        yield node, st, alpha, node.text or ""
        for child in node:
            yield from self._spans(child, st, alpha)
            if child.tail:
                yield None, st, alpha, child.tail

    def text(self, node, tr, st, viewport, clip, alpha, label):
        current = self.current
        chunks = []
        runs = []
        width = 0.
        x = y = 0.
        anchor = st["text-anchor"]
        pending_space = False
        for item, style, opacity, text in self._spans(node, st, alpha):
            if item is not None:
                if "x" in item.attrib or "y" in item.attrib:
                    if runs:
                        chunks.append((anchor, width, runs))
                    anchor, runs, width, pending_space = style["text-anchor"], [], 0., False
                    x = float(item.get("x", x))
                    y = float(item.get("y", y))
                dx, dy = float(item.get("dx", 0)), float(item.get("dy", 0))
                width += dx
                x, y = x + dx, y + dy
            if not text:
                continue
            if style["xml:space"] != "preserve":
                text = re.sub("[ \n\r\t]+", " ", text)
                pad = bool(runs) and (pending_space or text.startswith(" "))
                pending_space = text.endswith(" ")
                text = text.strip(" ")
                if pad and text:
                    text = " " + text
            else:
                text = re.sub(r"[\n\r\t]", " ", text)
            if not text:
                continue
            current.text_chars += len(text)
            budget(len(text) <= 8192 and current.text_chars <= 300_000, "text")
            names = tuple(s.strip() for s in style["font-family"].split(","))
            size = float(style["font-size"])
            for face, part in self.fonts.runs(text, names, style["font-weight"], style["font-style"]):
                advance, up, down = face.measure(part, size)
                runs.append((x, y, advance, up, down, face, part, style, opacity, names[0]))
                x += advance
                width += advance
        if runs:
            chunks.append((anchor, width, runs))
        low, scale = _scales(tr)
        a, b, c, d, *_ = tr.to_values()
        angle = -math.degrees(math.atan2(b, a))
        if not math.isclose(low, scale, rel_tol=1e-7) or a*d-b*c < 0:
            current.restrict("text_transform")
        for anchor, width, runs in chunks:
            shift = width * {"start": 0., "middle": .5, "end": 1.}[anchor]
            for x, y, advance, up, down, face, part, style, opacity, primary in runs:
                x -= shift
                corners = tr.transform([[x, y-up], [x+advance, y-up], [x, y+down], [x+advance, y+down]])
                bounds = Bbox([corners.min(axis=0), corners.max(axis=0)])
                _bbox_seen(bounds, viewport, True, clip)
                fill = _color(style, "fill", opacity)
                stroke = _color(style, "stroke", opacity)
                require(fill or stroke, "text", "hidden_text", "文字不可见 / Invisible text.")
                if stroke or clip is not None:
                    current.restrict("text_style")
                if not face.embedded:
                    current.restrict("embedding", ("pdf",))
                if face.variable and face.substituted:
                    current.restrict("variable")
                local_size = float(style["font-size"])
                if local_size*low < 1 or local_size*scale > 1200:
                    current.restrict("tiny_text")
                if not label:
                    current.sizes.extend((local_size*low, local_size*scale))
                    current.faces[face.sha] = face.describe()
                    if face.family != primary or face.substituted:
                        current.substitutions.add(primary + " → " + face.family + " " + face.font.style_name)
                    current.text_count += 1
                    current.letters.append(part)
                    current.colors_used(fill, stroke)
                if self.sink:
                    page_x, page_y = tr.transform((x, y))
                    glyphs = Glyphs(part, face, local_size*scale, float(page_x), float(page_y), angle)
                    self.sink(Primitive(None, glyphs, fill, stroke, 0., style, clip, self.owner, scale))


def visit(root, geometry, panels, fonts, sink=None, *, seconds=60):
    """Map the actual nested viewport once. Check against the full precision receipt."""
    observed = []
    deadline = time.monotonic() + seconds
    for group, geo, panel in zip(root, geometry["panels"], panels, strict=True):
        current = Observed(geo["ref"])
        owner = panel["panel_id"]
        walker = _Walker(fonts, current, owner, sink, deadline)
        try:
            x, y, width, _ = geo["cell_mm"]
            label_box = Bbox.from_bounds(x*PT, y*PT, width*PT, geo["band_mm"]*PT)
            walker.walk(group[0], Affine2D(), _DEFAULT, label_box, label=True)
            inner = group[1]
            walker.named = {n.get("id"): n for n in inner.iter() if n.get("id")}
            X, Y, A, B = [float(inner.get(k)) for k in ("x", "y", "width", "height")]
            vx, vy, vw, vh = map(float, inner.get("viewBox").split())
            scale = min(A/vw, B/vh)
            dx, dy = X + (A-vw*scale)/2, Y + (B-vh*scale)/2
            tr = Affine2D().translate(-vx, -vy).scale(scale).translate(dx, dy)
            corners = tr.transform([[vx, vy], [vx+vw, vy+vh]])
            expected = [[i*geo["scale"]+geo["tx"], j*geo["scale"]+geo["ty"]]
                        for i, j in ((vx, vy), (vx+vw, vy+vh))]
            require(np.allclose(corners, expected, rtol=0, atol=2e-6), "viewBox", "mapping")
            viewport = Bbox.from_bounds(dx, dy, vw*scale, vh*scale)
            walker.walk(inner, tr, _DEFAULT, viewport)
            budget(time.monotonic() <= deadline, "render_time")
            require(current.path_count or current.text_count, "svg", "empty",
                    "面板没有可见图元 / No visible content in the panel.")
        except ComposerError as exc:
            raise exc.at(owner)
        observed.append(current)
    return observed
