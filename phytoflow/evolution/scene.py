"""Small fixed-vocabulary vector scenes shared by the interactive and print editions."""

from __future__ import annotations

from dataclasses import dataclass, field
from html import escape

import numpy as np
from matplotlib import rc_context
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.patches import Circle, FancyBboxPatch, PathPatch, Rectangle
from matplotlib.path import Path

INK = "#183747"
MUTED = "#536B79"
GRID = "#DCE6E8"
PAPER = "#F4F8F9"
WHITE = "#FFFFFF"
GAIN = "#007F7A"
LOSS = "#BD512B"

PALETTES = {
    "coast": ["#087F79", "#4779BC", "#DA794A", "#855CAD", "#D04F78", "#63A398", "#DEAE3F", "#547384"],
    "orchid": ["#744C99", "#DC705D", "#2694A9", "#5265AE", "#419077", "#E8B849", "#B75C92", "#8AA2CC"],
    "accessible": ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#80703D", "#333333"],
}


def copy_label(value):
    return "1 copy" if value == 1 else f"{value:,} copies"


def short(s, n):
    return s if len(s) <= n else s[: n - 1] + "…"


def tint(color, amount=0.12):
    return "#" + "".join(f"{round(255 - (255 - int(color[i : i + 2], 16)) * amount):02x}" for i in (1, 3, 5))


def coord(value):
    return round(float(value), 3)


def fit(s, width, size=16, *, bold=False):
    """Conservative, deterministic two-script label abbreviation. Full values stay in tables."""

    def units(c):
        if c in "W@%":
            return 1.13
        if c in "Mm":
            return 1.05
        if bold:
            if c in "ilj.,! 'I":
                return 0.39
            if c in "wQOGHDU":
                return 0.96
            if ord(c) > 126:
                return 1.14
            return 0.83 if c.isupper() or not c.isalnum() else 0.72
        if ord(c) > 255:
            return 1.05
        return 0.34 if c in "ilj.,! 'I" else 0.94 if c == "w" else 0.72 if c.isupper() else 0.62

    room = width / size
    if sum(map(units, s)) <= room:
        return s
    for i, c in enumerate(s):
        room -= units(c)
        if room < 1.05:
            return s[:i] + "…"
    return s


@dataclass
class Scene:
    w: int
    h: int
    title: str
    demo: bool
    items: list = field(default_factory=list)
    targets: list = field(default_factory=list)
    footer_height: int = 0

    def caption(self, note):
        if not note:
            return
        rows = []
        while note:
            part = fit(note, self.w - 195, 14)
            if part != note:
                part = part[:-1]
                last = part.rfind(" ")
                if last > len(part) * 0.72:
                    part = part[:last]
            rows.append(part)
            note = note[len(part) :].lstrip()
        self.footer_height = 24 + len(rows) * 21
        self.rect(34, self.h + 1, self.w - 68, self.footer_height - 10, "#F3F6F9", 6)
        self.text(48, self.h + 18, "SCOPE", 12, MUTED, True)
        for i, line in enumerate(rows):
            self.text(120, self.h + 18 + i * 21, line, 14, INK)
        self.h += self.footer_height

    def target(self, kind, key, tip):
        self.targets.append([kind, key, tip])
        return len(self.targets) - 1

    def text(self, x, y, s, size=15, color=INK, bold=False, align="start", *, italic=False, angle=0, hit=-1):
        self.items.append(("t", coord(x), coord(y), str(s), size, color, bold, align, italic, angle, hit))

    def line(self, x, y, x2, y2, color=GRID, width=1.1, dashed=False, hit=-1, opacity=1):
        self.items.append(("l", coord(x), coord(y), coord(x2), coord(y2), color, width, dashed, opacity, hit))

    def rect(self, x, y, w, h, color, r=0, hit=-1, opacity=1):
        self.items.append(
            ("r", coord(x), coord(y), coord(max(0.01, w)), coord(max(0.01, h)), color, r, opacity, hit)
        )

    def point(self, x, y, r, color, hit=-1):
        self.items.append(("o", coord(x), coord(y), r, color, hit))

    def path(self, points, color, width=1, fill="none", hit=-1, *, curve=False, dashed=False, alpha=1):
        self.items.append(
            ("p", [(coord(x), coord(y)) for x, y in points], color, width, fill, curve, dashed, alpha, hit)
        )

    def dots(self, xy, color, radius, hit=-1):
        if xy:
            self.items.append(("d", [(coord(x), coord(y)) for x, y in xy], color, radius, hit))

    def heading(self, subtitle):
        self.text(35, 33, self.title, 24, INK, True)
        self.text(36, 62, subtitle, 15, MUTED)
        if self.demo:
            self.rect(self.w - 173, 17, 139, 28, "#FFF2D9", 6)
            self.text(self.w - 104, 32, "SIMULATION", 14, "#935B14", True, "middle")
        self.line(35, 84, self.w - 35, 84)

    def svg(self, interactive=False):
        """Only text nodes can contain external strings. All IDs, colors and tags are controlled."""
        out = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.w}" height="{self.h}" '
            f'viewBox="0 0 {self.w} {self.h}" data-footer="{self.footer_height}" font-family="Arial, DejaVu Sans, sans-serif">',
            f"<title>{escape(self.title)}</title>",
            '<rect width="100%" height="100%" fill="white"/>',
        ]
        for kind, *args, target in self.items:
            hit = f' data-target="{target}"' if interactive and target >= 0 else ""
            if kind == "t":
                x, y, value, size, color, bold, align, italic, angle = args
                tag = f' transform="rotate({angle} {x} {y})"' if angle else ""
                out.append(
                    f'<text x="{x}" y="{y}" dy=".34em" font-size="{size}" fill="{color}" '
                    f'font-weight="{700 if bold else 400}" text-anchor="{align}"{tag}{hit} '
                    f'font-style="{"italic" if italic else "normal"}">{escape(value)}</text>'
                )
            elif kind == "l":
                x, y, x2, y2, color, width, dashed, opacity = args
                dash = ' stroke-dasharray="6 5"' if dashed else ""
                out.append(
                    f'<line x1="{x}" y1="{y}" x2="{x2}" y2="{y2}" stroke="{color}" '
                    f'stroke-width="{width}" opacity="{opacity}"{dash}{hit}/>'
                )
            elif kind == "r":
                x, y, w, h, color, r, opacity = args
                out.append(
                    f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{color}" '
                    f'opacity="{opacity}"{hit}/>'
                )
            elif kind == "o":
                x, y, r, color = args
                out.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{color}"{hit}/>')
            elif kind == "p":
                pts, color, width, fill, curve, dashed, alpha = args
                dash = ' stroke-dasharray="7 4"' if dashed else ""
                d = f"M{pts[0][0]} {pts[0][1]}" + ("C" if curve else "L") + " ".join(f"{x} {y}" for x, y in pts[1:])
                out.append(
                    f'<path d="{d}" stroke="{color}" stroke-width="{width}" fill="{fill}" '
                    f'opacity="{alpha}" stroke-linejoin="round"{dash}{hit}/>'
                )
            elif kind == "d":
                pts, color, radius = args
                d = "".join(f"M{x} {y}h.01" for x, y in pts)
                out.append(
                    f'<path d="{d}" stroke="{color}" stroke-width="{2 * radius}" stroke-linecap="round" '
                    f'fill="none"{hit}/>'
                )
        return "".join(out) + "</svg>"

    def figure(self):
        # Coordinates use 100 design units per inch, independent of requested PNG DPI.
        # Keep large multi-tip trees below the raster backend height limit.
        scale = min(1, 5400 / self.h)
        unit = scale * 0.72
        fig = Figure(figsize=(self.w * scale / 100, self.h * scale / 100), dpi=100, facecolor="white")
        FigureCanvasAgg(fig)
        ax = fig.add_axes((0, 0, 1, 1), xlim=(0, self.w), ylim=(self.h, 0))
        ax.set_axis_off()
        for i, (kind, *args, _) in enumerate(self.items):
            z = i + 1
            if kind == "t":
                x, y, value, size, color, bold, align, italic, angle = args
                ax.text(
                    x,
                    y,
                    value,
                    ha={"start": "left", "end": "right", "middle": "center"}[align],
                    va="center",
                    color=color,
                    fontsize=size * unit,
                    weight="bold" if bold else "normal",
                    rotation=-angle,
                    fontstyle="italic" if italic else "normal",
                    parse_math=False,
                    zorder=z,
                )
            elif kind == "l":
                x, y, x2, y2, color, width, dashed, alpha = args
                ax.plot(
                    [x, x2],
                    [y, y2],
                    color=color,
                    lw=width * unit,
                    linestyle="--" if dashed else "-",
                    solid_capstyle="butt",
                    alpha=alpha,
                    zorder=z,
                )
            elif kind == "r":
                x, y, w, h, color, r, alpha = args
                style = dict(facecolor=color, linewidth=0, alpha=alpha, zorder=z)
                ax.add_patch(
                    FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", **style)
                    if r
                    else Rectangle((x, y), w, h, **style)
                )
            elif kind == "o":
                x, y, r, color = args
                ax.add_patch(Circle((x, y), r, fc=color, lw=0, zorder=z))
            elif kind == "p":
                pts, color, width, fill, curve, dashed, alpha = args
                codes = [Path.MOVETO] + [Path.CURVE4 if curve else Path.LINETO] * (len(pts) - 1)
                ax.add_patch(
                    PathPatch(
                        Path(pts, codes),
                        ec=color,
                        fc=fill,
                        lw=width * unit,
                        alpha=alpha,
                        linestyle="--" if dashed else "-",
                        joinstyle="round",
                        zorder=z,
                    )
                )
            elif kind == "d":
                pts, color, radius = args
                arr = np.asarray(pts)
                ax.scatter(arr[:, 0], arr[:, 1], s=(radius * 2 * unit) ** 2, color=color, linewidth=0, zorder=z)
        return fig


def print_style():
    return rc_context(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Microsoft YaHei", "PingFang SC", "Noto Sans CJK SC"],
            "pdf.fonttype": 42,
            "text.usetex": False,
            "axes.unicode_minus": False,
        }
    )
