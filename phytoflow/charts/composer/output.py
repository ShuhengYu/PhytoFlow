"""Terminal devices. A vector page is never created from bitmap output."""

from __future__ import annotations

from collections import Counter
from io import BytesIO
import math
import time
import unicodedata
import warnings

from matplotlib import font_manager, rc_context
from matplotlib.colors import to_rgba
from matplotlib.transforms import Affine2D, TransformedPath
import numpy as np

from phytoflow.core.mpl_lock import MPL_RENDER_LOCK
from . import scene
from .policy import MAX_PIXELS, MIB, PT, ComposerError, budget, number, require

PDF_ERROR = "PDF 文字、嵌入字体、页面或矢量复检失败 / PDF text, fonts, page or vector verification failed."
PNG_ERROR = "PNG 尺寸或编码复检失败 / PNG size or encoding check failed."
UNAVAILABLE = "此格式缺少可核验的本地后端 / Verified local backend unavailable."
MAX_OUTPUT = 64 * MIB


def available(fmt):
    try:
        if fmt == "pdf":
            from matplotlib.backends.backend_pdf import PdfFile, RendererPdf
            from pypdf import PdfReader
            from pypdf.generic import ContentStream
            return all((PdfFile, RendererPdf, PdfReader, ContentStream))
        if fmt == "png":
            from matplotlib.backends.backend_agg import RendererAgg
            from PIL import Image
            return all((RendererAgg, Image))
    except (ImportError, RuntimeError, OSError):
        return False
    return True


def pixels(geometry, dpi):
    number(dpi, 120, 600, "dpi", integer=True)
    width, height = (math.floor(mm*dpi/25.4 + .5) for mm in geometry["page_mm"])
    budget(width*height <= MAX_PIXELS, "pixels")
    return width, height


def _check(ok):
    require(ok, "pdf", "pdf_verification", PDF_ERROR, 409)


def _matrix(values):
    return Affine2D.from_values(*map(float, values))


def _inspect_resources(reader, resources, seen, depth=0):
    from pypdf.generic import ContentStream
    _check(depth <= 16)
    fonts = resources["/Font"] if "/Font" in resources else {}
    for item in fonts.values():
        font = item.get_object()
        _check(font["/Subtype"] == "/Type0" and b"begincmap" in font["/ToUnicode"].get_data())
        descendants = font["/DescendantFonts"]
        _check(len(descendants) == 1)
        cid = descendants[0].get_object()
        _check(cid["/Subtype"] == "/CIDFontType2" and len(cid["/FontDescriptor"]["/FontFile2"].get_data()) > 0)
    if "/XObject" in resources:
        for ref in resources["/XObject"].values():
            obj = ref.get_object()
            _check(obj.get("/Subtype") == "/Form")
            if id(obj) in seen:
                continue
            seen.add(id(obj))
            _check(not any(op in (b"INLINE IMAGE", b"BI") for _, op in ContentStream(obj, reader).operations))
            if "/Resources" in obj:
                _inspect_resources(reader, obj["/Resources"], seen, depth + 1)
    for key in ("/Pattern", "/ExtGState"):
        if key in resources:
            for ref in resources[key].values():
                obj = ref.get_object()
                _check("/SMask" not in obj)
                if "/Resources" in obj:
                    _inspect_resources(reader, obj["/Resources"], seen, depth + 1)


def _chars(value):
    return "".join(c for c in unicodedata.normalize("NFC", value) if not c.isspace())


def _page_operations(page, reader):
    """Only isolated, single path transparency forms may paint through Do."""
    from pypdf.generic import ContentStream
    for args, op in page.get_contents().operations:
        if op != b"Do":
            yield args, op
            continue
        obj = page["/Resources"]["/XObject"][args[0]]
        group = obj["/Group"]
        _check(obj["/Subtype"] == "/Form" and "/Matrix" not in obj and
               group["/S"] == "/Transparency" and bool(group["/I"]))
        ops = ContentStream(obj, reader).operations
        _check(ops and ops[-1][1] == b"B" and
               all(code in (b"m", b"l", b"h", b"c", b"j", b"J", b"w", b"d", b"rg", b"RG", b"M")
                   for _, code in ops[:-1]))
        yield from ops


def verify_pdf(raw, geometry, texts, paths):
    """Read back the *self-generated*, bounded PDF independently of Matplotlib."""
    from pypdf import PdfReader
    budget(len(raw) <= MAX_OUTPUT, "pdf")
    reader = PdfReader(BytesIO(raw), strict=True)
    _check(not reader.is_encrypted and len(reader.pages) == 1)
    page = reader.pages[0]
    media = list(map(float, page.mediabox))
    _check(media[:2] == [0., 0.] and all(abs(v/PT-mm) <= .01 for v, mm in zip(media[2:], geometry["page_mm"])))
    _check(list(page.cropbox) == list(page.mediabox) and not page.rotation and
           ("/Annots" not in page or not page["/Annots"]))
    resources = page["/Resources"]
    _check("/Font" in resources and len(resources["/Font"]) > 0)
    _inspect_resources(reader, resources, set())
    ops = _page_operations(page, reader)
    ctm = Affine2D()
    stack = []
    first = None
    live = []
    painted = []
    in_text = False
    for args, op in ops:
        _check(op not in (b"INLINE IMAGE", b"BI", b"Do"))
        if op == b"q":
            stack.append(ctm)
        elif op == b"Q":
            _check(stack)
            ctm = stack.pop()
        elif op == b"cm":
            ctm = (_matrix(args) + ctm).frozen()
        elif op in (b"m", b"re") and first is None:
            first = ctm.transform(list(map(float, args[:2])))
        elif op in (b"f", b"f*", b"F", b"S", b"s", b"B", b"b", b"B*", b"b*"):
            _check(first is not None)
            painted.append(first)
            first = None
        elif op == b"n":
            first = None
        elif op == b"BT":
            in_text, first_show = True, True
            tm = Affine2D()
            size = None
        elif op == b"ET":
            _check(in_text and not first_show)
            in_text = False
        elif op == b"Tf":
            size = float(args[1])
        elif op == b"Tm":
            tm = _matrix(args)
        elif op in (b"Td", b"TD"):
            tm = (Affine2D().translate(*map(float, args)) + tm).frozen()
        elif op in (b"TJ", b"Tj"):
            _check(in_text and size is not None)
            if first_show:
                matrix = (tm + ctm).frozen()
                a, b, c, d, x, y = matrix.to_values()
                live.append((x, y, a, b, c, d, size))
                first_show = False
        elif op == b"Tr":
            _check(int(args[0]) == 0)
    _check(not stack and not in_text)
    _check(len(texts) == len(live) and len(paths) == len(painted))
    for expected, actual in zip(texts, live):
        _check(np.allclose(expected[:7], actual, rtol=0, atol=.001))
    for expected, actual in zip(paths, painted):
        if expected is not None:
            _check(np.allclose(expected, actual, rtol=0, atol=.002))
    extracted = _chars(page.extract_text())
    expected = [_chars(t[-1]) for t in texts]
    _check(Counter(extracted) == Counter("".join(expected)) and all(t in extracted for t in set(expected)))
    return dict(page_mm=[v/PT for v in media[2:]], text_runs=len(live), paths=len(painted), images=0)


def _rgba(color):
    return to_rgba(*color) if color else (0., 0., 0., 0.)


class _Device:
    def __init__(self, renderer, geometry, pixels=None):
        self.renderer = renderer
        w, h = geometry["page_pt"]
        self.png = bool(pixels)
        W, H = pixels or (w, h)
        self.width = W
        self.height = H
        scale = min(W/w, H/h)
        self.transform = Affine2D().scale(scale, -scale).translate((W-w*scale)/2, (H+h*scale)/2)
        self.paths = []
        self.texts = []
        self.blended = 0

    def _alpha_path(self, gc, item):
        fill = _rgba(item.fill)
        if not self.png:
            # PDF transparency groups reset their internal alpha to one,
            # then composite once with the parent's graphics state.
            from matplotlib.backends.backend_pdf import Op
            self.renderer.check_gc(gc, fill)
            file = self.renderer.file
            file.paint_styles.append((item.width, gc.get_dashes(), fill[:3], _rgba(item.stroke)[:3]))
            form = file.pathCollectionObject(gc, item.path, self.transform, max(5*item.width, .01), True, True)
            file.output(form, Op.use_xobject)
            return
        # Draw exactly once on the terminal Agg page. Blend the changed area
        # against its previous premultiplied values in bounded row chunks.
        # There is no intermediate render of any panel or separate image layer.
        scale = self.transform.to_values()[0]
        bounds = item.path.get_extents(self.transform).padded(5*item.width*scale + 2)
        x0 = max(0, math.floor(bounds.x0))
        y0 = max(0, math.floor(self.height-bounds.y1))
        x1 = min(self.width, math.ceil(bounds.x1))
        y1 = min(self.height, math.ceil(self.height-bounds.y0))
        if x1 <= x0 or y1 <= y0:
            return
        self.blended += (x1-x0)*(y1-y0)
        budget(self.blended <= 3*MAX_PIXELS, "opacity")
        region = np.asarray(self.renderer.buffer_rgba())[y0:y1, x0:x1]
        before = region.copy()
        gc.set_foreground(_rgba(item.stroke)[:3] + (1.,), isRGBA=True)
        self.renderer.draw_path(gc, item.path, self.transform, fill[:3] + (1.,))
        alpha = item.paint_alpha
        for start in range(0, y1-y0, 32):
            dst = region[start:start+32]
            old = before[start:start+32]
            oa = old[:, :, 3:4].astype(np.float32) * (1-alpha)
            na = dst[:, :, 3:4].astype(np.float32) * alpha
            total = oa + na
            color = old[:, :, :3]*oa + dst[:, :, :3]*na
            dst[:, :, :3] = np.rint(color / np.where(total > 0, total, 1))
            dst[:, :, 3:4] = np.rint(total)

    def __call__(self, item):
        gc = self.renderer.new_gc()
        try:
            gc.set_snap(False)
            if item.clip is not None:
                gc.set_clip_path(TransformedPath(item.clip, self.transform))
            if item.text:
                glyph = item.text
                gc.set_foreground(_rgba(item.fill), isRGBA=True)
                prop = font_manager.FontProperties(fname=glyph.face.path, size=glyph.size)
                x, y = self.transform.transform((glyph.x, glyph.y))
                rad = math.radians(glyph.angle)
                a, b = math.cos(rad), math.sin(rad)
                self.texts.append((x, y, a, b, -b, a, glyph.size, glyph.text))
                # Agg accepts a downward text baseline. Paths use bottom-up units on both devices.
                self.renderer.draw_text(gc, x, self.height-y if self.png else y,
                                        glyph.text, prop, glyph.angle, ismath=False)
            else:
                gc.set_foreground(_rgba(item.stroke), isRGBA=True)
                gc.set_linewidth(item.width if item.stroke else 0.)
                style = item.style
                cap = style["stroke-linecap"]
                gc.set_capstyle("projecting" if cap == "square" else cap)
                gc.set_joinstyle(style["stroke-linejoin"])
                if style["stroke-dasharray"] != "none":
                    dash = [float(v)*item.scale for v in style["stroke-dasharray"].split()]
                    gc.set_dashes(float(style["stroke-dashoffset"])*item.scale, dash*2 if len(dash) % 2 else dash)
                first = self.transform.transform(item.path.vertices[0])
                # The PDF stroker may omit points already outside the page.
                self.paths.append(first if 0 <= first[0] <= self.width and 0 <= first[1] <= self.height else None)
                if item.paint_alpha < 1:
                    self._alpha_path(gc, item)
                else:
                    self.renderer.draw_path(gc, item.path, self.transform, _rgba(item.fill) if item.fill else None)
        finally:
            gc.restore()


class _Limited(BytesIO):
    def write(self, data):
        budget(self.tell() + len(data) <= MAX_OUTPUT, "export")
        return super().write(data)


def _pdf(root, geometry, panels, fonts):
    from matplotlib.backends.backend_pdf import Name, Op, PdfFile, RendererPdf, Verbatim

    class PageFile(PdfFile):
        writing_alpha_paths = False

        def __init__(self, target):
            super().__init__(target)
            self.paint_styles = []

        def writePathCollectionTemplates(self):
            self.writing_alpha_paths = True
            self.styles = iter(self.paint_styles)
            try:
                super().writePathCollectionTemplates()
            finally:
                self.writing_alpha_paths = False

        def beginStream(self, *args, **kwargs):
            if self.writing_alpha_paths:
                obj, length, fields = args
                group = {"S": Name("Transparency"), "I": True, "K": False}
                args = (obj, length, dict(fields, Group=group))
            result = super().beginStream(*args, **kwargs)
            if self.writing_alpha_paths:
                # Several PDF viewers reset the line width at a group boundary.
                width, (offset, dash), fill, stroke = next(self.styles)
                self.output(width, Op.setlinewidth, Verbatim(b"4 M"), dash or [], offset or 0, Op.setdash,
                            *fill, Op.setrgb_nonstroke, *stroke, Op.setrgb_stroke)
            return result

    w, h = (mm/25.4 for mm in geometry["page_mm"])
    buf = _Limited()
    file = PageFile(buf)
    try:
        file.newPage(w, h)
        file.output(Verbatim(b"4 M"))
        renderer = RendererPdf(file, 72, h, w)
        device = _Device(renderer, geometry)
        observed = scene.visit(root, geometry, panels, fonts, device)
        _check(not any("pdf" in o.reasons for o in observed))
        renderer.finalize()
        file.finalize()
    finally:
        file.close()
    raw = buf.getvalue()
    return raw, verify_pdf(raw, geometry, device.texts, device.paths)


def _png(root, geometry, panels, fonts, dpi):
    from matplotlib.backends.backend_agg import RendererAgg
    from PIL import Image
    width, height = pixels(geometry, dpi)
    w, h = geometry["page_pt"]
    renderer = RendererAgg(width, height, 72*min(width/w, height/h))
    renderer.clear()
    device = _Device(renderer, geometry, (width, height))
    observed = scene.visit(root, geometry, panels, fonts, device)
    require(not any("png" in o.reasons for o in observed), "png", "png_backend", PNG_ERROR, 409)
    buf = _Limited()
    Image.fromarray(np.asarray(renderer.buffer_rgba())).save(buf, format="PNG", dpi=(dpi, dpi))
    raw = buf.getvalue()
    with Image.open(BytesIO(raw)) as image:
        require(image.format == "PNG" and image.size == (width, height), "png", "png_verification", PNG_ERROR, 409)
        image.verify()
    return raw, dict(width=width, height=height, dpi=dpi)


def render(fmt, root, geometry, panels, fonts, dpi=300):
    require(fmt in ("pdf", "png") and available(fmt), "format", "backend", UNAVAILABLE, 409)
    try:
        with MPL_RENDER_LOCK, warnings.catch_warnings(), rc_context({
            "pdf.fonttype": 42, "pdf.use14corefonts": False, "svg.fonttype": "none",
            "path.simplify": False, "text.usetex": False, "text.hinting": "none", "savefig.bbox": None,
        }):
            warnings.filterwarnings("error", message="Glyph .* missing from font")
            start = time.monotonic()
            result = _pdf(root, geometry, panels, fonts) if fmt == "pdf" else _png(root, geometry, panels, fonts, dpi)
            budget(time.monotonic() - start <= 120, "render_time")
            return result
    except ComposerError:
        raise
    except Exception as exc:
        raise ComposerError("verification", fmt, PDF_ERROR if fmt == "pdf" else PNG_ERROR, 409) from exc
