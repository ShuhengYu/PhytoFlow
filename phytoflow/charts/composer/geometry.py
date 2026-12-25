"""A small, explicit SVG geometry grammar shared by cleaning and rendering."""

from __future__ import annotations

from math import isfinite, tan, radians
import re

import numpy as np
from fontTools.svgLib.path import parse_path
from matplotlib.path import Path
from matplotlib.transforms import Affine2D

from .policy import ComposerError, budget, decimal, require

NUM = r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"
_VALUE = re.compile(NUM)
_COMMANDS = set("MmZzLlHhVvCcSsQqTtAa")
_TOKEN = re.compile(NUM + "|[MmZzLlHhVvCcSsQqTtAa]")
_TRANSFORM = re.compile(r"(matrix|rotate|translate|scale|skewX|skewY)\s*\(([^()]*)\)")
COORD_LIMIT = 10_000_000
PATH_LIMIT = 400_000
_GEOMETRY = "展开相对单位并检查路径、坐标和变换 / Expand relative units and check paths, coordinates and transforms."


def scalar(value, field="geometry", lo=-COORD_LIMIT, hi=COORD_LIMIT):
    require(len(value) <= 48 and _VALUE.fullmatch(value), field, "number", _GEOMETRY)
    n = float(value)
    require(isfinite(n) and lo <= n <= hi and (not n or abs(n) >= 1e-12), field, "number", _GEOMETRY)
    return n


def _tokens(value, field, path=False, limit=64):
    before = 0
    count = 0
    command = False
    for token in (_TOKEN if path else _VALUE).finditer(value):
        count += 1
        budget(count <= limit, field)
        s = token.group()
        sep = value[before:token.start()]
        cmd = s in _COMMANDS
        if sep.strip():
            require(before and not command and not cmd and sep.strip() == ",", field, "syntax", _GEOMETRY)
        elif not sep and before and not command and not cmd:
            require(path and s[0] in "+-.", field, "syntax", _GEOMETRY)
        before = token.end()
        command = cmd
        yield s if cmd else decimal(scalar(s, field))
    require(count and not value[before:].strip(), field, "syntax", _GEOMETRY)


def numbers(value, field, limit=64):
    return [float(t) for t in _tokens(value, field, limit=limit)]


def path_data(value):
    # Reject unparsed characters, empty segments and malformed arc flags before
    # handing normalized, separated tokens to fontTools.
    sizes = dict(M=2, L=2, C=6, H=1, V=1, Q=4, S=4, T=2, A=7, Z=0)
    result = []
    op = None
    n = 0
    for t in _tokens(value, "d", path=True, limit=PATH_LIMIT):
        if t in _COMMANDS:
            require((op is not None or t.upper() == "M") and
                    (not op or op == "Z" or n > 0 and n % sizes[op] == 0), "d", "path", _GEOMETRY)
            op, n = t.upper(), 0
        else:
            require(op and op != "Z", "d", "path", _GEOMETRY)
            if op == "A":
                if n % 7 in (0, 1):
                    require(float(t) >= 0, "d", "path", _GEOMETRY)
                if n % 7 in (3, 4):
                    require(t in ("0", "1"), "d", "path", _GEOMETRY)
            n += 1
        result.append(t)
    require(op == "Z" or op and n and n % sizes[op] == 0, "d", "path", _GEOMETRY)
    return " ".join(result)


def transform(value):
    # SVG lists multiply right to left. Matplotlib's + composes left to right.
    total = Affine2D()
    normalized = []
    before = 0
    for token in _TRANSFORM.finditer(value):
        budget(len(normalized) < 16, "transform")
        between = value[before:token.start()].strip()
        require(not between or before and between == ",", "transform", "transform", _GEOMETRY)
        before = token.end()
        op, params = token.groups()
        args = numbers(params, "transform", limit=6)
        tr = Affine2D()
        if op == "matrix" and len(args) == 6:
            tr = Affine2D.from_values(*args)
        elif op == "rotate" and len(args) in (1, 3):
            if len(args) == 3:
                tr.rotate_deg_around(args[1], args[2], args[0])
            else:
                tr.rotate_deg(args[0])
        elif op == "translate" and len(args) in (1, 2):
            tr.translate(args[0], args[1] if len(args) == 2 else 0.)
        elif op == "scale" and len(args) in (1, 2):
            tr.scale(*args)
        elif op in ("skewX", "skewY") and len(args) == 1:
            slope = tan(radians(args[0]))
            tr = Affine2D.from_values(1, slope if op == "skewY" else 0, slope if op == "skewX" else 0, 1, 0, 0)
        else:
            raise ComposerError("transform", "transform", _GEOMETRY)
        total = (tr + total).frozen()
        checked_matrix(total)
        normalized.append(op + "(" + " ".join(map(decimal, args)) + ")")
    require(normalized and not value[before:].strip(), "transform", "transform", _GEOMETRY)
    return " ".join(normalized), total


def checked_matrix(tr):
    a, b, c, d, x, y = tr.to_values()
    require(all(-1e9 <= n <= 1e9 for n in (a, b, c, d, x, y)) and abs(a*d - b*c) >= 1e-14,
            "transform", "singular", _GEOMETRY)


class _Pen:
    def __init__(self):
        self.vertices = []
        self.codes = []
        self.start = None

    def moveTo(self, xy):
        self.start = xy
        self.vertices.append(xy)
        self.codes.append(Path.MOVETO)

    def lineTo(self, xy):
        self.vertices.append(xy)
        self.codes.append(Path.LINETO)

    def qCurveTo(self, p1, p2):
        self.vertices.extend([p1, p2])
        self.codes.extend([Path.CURVE3] * 2)

    def curveTo(self, p1, p2, p3):
        self.vertices.extend([p1, p2, p3])
        self.codes.extend([Path.CURVE4] * 3)

    def closePath(self):
        self.vertices.append(self.start)
        self.codes.append(Path.CLOSEPOLY)

    def endPath(self):
        pass


def shape(node):
    def get(key):
        return float(node.get(key, "0"))
    if node.tag == "path":
        pen = _Pen()
        try:
            parse_path(node.get("d"), pen)
        except (ArithmeticError, IndexError, ValueError, TypeError) as exc:
            raise ComposerError("path", "d", _GEOMETRY) from exc
        p = Path(pen.vertices, pen.codes)
    elif node.tag == "rect":
        p = Path.unit_rectangle().transformed(Affine2D().scale(get("width"), get("height")).translate(get("x"), get("y")))
    elif node.tag in ("circle", "ellipse"):
        rx, ry = (get("r"),) * 2 if node.tag == "circle" else (get("rx"), get("ry"))
        p = Path.unit_circle().transformed(Affine2D().scale(rx, ry).translate(get("cx"), get("cy")))
    elif node.tag == "line":
        p = Path([(get("x1"), get("y1")), (get("x2"), get("y2"))])
    else:
        points = np.array(node.get("points").split(), dtype=float).reshape((-1, 2))
        p = Path(np.vstack((points, points[0])), closed=True) if node.tag == "polygon" else Path(points)
    require(len(p.vertices) and np.isfinite(p.vertices).all() and np.max(np.abs(p.vertices)) <= COORD_LIMIT,
            "geometry", "bounds", _GEOMETRY)
    p.should_simplify = False
    return p
