"""Resolve only approved, installed faces and measure without loading user fonts."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
from itertools import groupby
from pathlib import Path

from fontTools.ttLib import TTFont
from matplotlib import font_manager
from matplotlib.ft2font import FT2Font, LoadFlags

from phytoflow.charts import layouts
from .policy import ComposerError, budget, require
from .svg import FONT_NAMES


@dataclass
class Face:
    family: str
    path: str
    font: FT2Font
    sha: str
    embedded: bool
    variable: bool
    substituted: bool

    def describe(self):
        return dict(family=self.family, face=self.font.style_name, sha256=self.sha, pdf_allowed=self.embedded,
                    variable=self.variable)

    def measure(self, text, size):
        # A stable unhinted em avoids quantizing fractional page sizes at 72 dpi.
        self.font.set_size(100, 72)
        self.font.set_text(text, 0., flags=LoadFlags.NO_HINTING)
        width, height = self.font.get_width_height()
        descent = self.font.get_descent()
        scale = size / 6400
        return width*scale, (height - descent)*scale, descent*scale


def _file_sha(filename):
    h = hashlib.sha256()
    with open(filename, "rb") as inp:
        for chunk in iter(lambda: inp.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _resolve(family, weight, style):
    p = font_manager.FontProperties(family=[family], weight=weight, style=style)
    try:
        selected = font_manager.findfont(p, fallback_to_default=False, rebuild_if_missing=False)
        # Only face 0 is supported across both the 3.10 and 3.11 PDF backends.
        if getattr(selected, "face_index", 0):
            return None
        path = str(selected)
        ft = FT2Font(path)
        if ft.family_name != family:
            return None
        with TTFont(path, fontNumber=0, lazy=True) as font:
            flags = font["OS/2"].fsType if "OS/2" in font else -1
            # Require editable or installable embedding, including subsetting.
            embeddable = "glyf" in font and flags in (0, 8)
            variable = "fvar" in font
            actual = font["OS/2"].usWeightClass if "OS/2" in font else 400
            italic = bool(font["head"].macStyle & 2)
        wanted = {"bold": 700, "normal": 400}.get(weight, weight)
        substituted = abs(actual - int(wanted)) >= 150 or italic != (style != "normal")
        return Face(family, path, ft, _file_sha(path), embeddable, variable, substituted)
    except (OSError, ValueError, RuntimeError, KeyError):
        return None


class Fonts:
    def __init__(self):
        self.available = {item.name for item in font_manager.fontManager.ttflist}
        self._faces = {}
        self._chosen = {}

    def candidates(self, names, weight, style):
        generics = {"sans-serif": "DejaVu Sans", "serif": "DejaVu Serif", "monospace": "DejaVu Sans Mono"}
        for family in dict.fromkeys((*names, "DejaVu Sans", *layouts.CJK)):
            family = generics.get(family, family)
            if family not in FONT_NAMES or family not in self.available:
                continue
            key = family, weight, style
            if key not in self._faces:
                self._faces[key] = _resolve(*key)
            face = self._faces[key]
            if face is not None:
                yield face

    def runs(self, text, names, weight="normal", style="normal"):
        def choose(char):
            key = tuple(names), weight, style, char
            if key not in self._chosen:
                budget(len(self._chosen) < 40_000, "glyphs")
                selected = None
                for face in self.candidates(names, weight, style):
                    if not face.font.get_char_index(ord(char)):
                        continue
                    # Respect explicit families. Among implicit fallbacks, prefer a
                    # measurable, embeddable face over a mismatched variable weight.
                    if face.family in names or (face.embedded and not (face.variable and face.substituted)):
                        selected = face
                        break
                    if selected is None:
                        selected = face
                if selected is None:
                    raise ComposerError("glyph", "font-family",
                                        f"本机核准字体缺字 U+{ord(char):04X} / No approved glyph U+{ord(char):04X}.")
                self._chosen[key] = selected
            return self._chosen[key]
        for face, chars in groupby(text, choose):
            yield face, "".join(chars)

    def label_face(self, family):
        label, *_ = self.runs("ABCDEFGHIJKLMNOP", layouts.font_stack(family), "bold")
        face = label[0]
        require(all(face.font.get_char_index(ord(c)) for c in "ABCDEFGHIJKLMNOP"),
                "labels.font_family", "glyph")
        return face

    def files(self):
        # Used only for local freshness checks. Never sent to JSON or the browser.
        return {face.path: face.sha for face in self._faces.values() if face is not None}


def current(files):
    return all(Path(path).is_file() and _file_sha(path) == sha for path, sha in files.items())
