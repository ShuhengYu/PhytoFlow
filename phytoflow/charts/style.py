"""Publication-grade styling, journal palettes, statistical brackets, and safe vector export."""

from __future__ import annotations

import contextlib
import hashlib
import json
import re
import textwrap
import warnings
import zipfile
from pathlib import Path
from typing import Dict, Iterator, List, Mapping, Optional, Sequence, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.patches import Ellipse
from matplotlib.ticker import FixedLocator
from matplotlib.transforms import Bbox
from phytoflow.charts.replay_files import DRIVER, add_runtime

from phytoflow.charts import legacy
from phytoflow.charts.legacy import CONTINUOUS_CMAPS, JOURNAL_PALETTES, THEMES, Theme
from phytoflow.charts import layouts

STYLE_DEFAULTS = dict(theme="default", legend_pos="auto", legend_ncol=0, x_label_angle="auto", custom_colors="")


def style_options(raw: Mapping) -> dict:
    """One validation path for live renders, data-only ZIP import and offline replay."""
    result = {key: raw.get(key, default) for key, default in STYLE_DEFAULTS.items()}
    if isinstance(result["theme"], str) and result["theme"] in legacy.LEGACY and not layouts.modern(raw):
        result["theme"] = result["theme"].split("/", 1)[1]
    if not isinstance(result["theme"], str) or result["theme"] not in THEMES:
        raise ValueError("Unsupported theme.")
    if result["legend_pos"] not in ("auto", "top", "bottom", "right", "none"):
        raise ValueError("Unsupported legend_pos.")
    ncol = result["legend_ncol"]
    if type(ncol) is not int or not 0 <= ncol <= 6:
        raise ValueError("legend_ncol must be an integer from 0 to 6.")
    angle = result["x_label_angle"]
    if type(angle) not in (str, int) or str(angle) not in ("auto", "0", "30", "45", "60", "90"):
        raise ValueError("Unsupported x_label_angle.")
    if layouts.modern(raw):
        result.update(layouts.physical_options(raw))
        return result
    colors = result["custom_colors"]
    if not isinstance(colors, str):
        raise ValueError("Expected a comma-separated custom_colors string.")
    parts = [c.strip() for c in colors.split(",")] if colors.strip() else []
    if any(not re.fullmatch(r"#(?:[a-fA-F0-9]{3}){1,2}", c) for c in parts):
        raise ValueError("custom_colors 请用英文逗号分隔十六进制颜色 / Use #RGB or #RRGGBB, e.g. #0F766E,#D97706.")
    result["custom_colors"] = ",".join(parts)
    return result


def contrast_ink(color):
    rgb = np.asarray(to_rgb(color))
    linear = np.where(rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055) ** 2.4)
    return "white" if float(linear @ [.2126, .7152, .0722]) < .18 else "#07101D"


def correlation_label(value: float) -> str:
    """Do not print a rounded non-perfect association as exactly ±1."""
    magnitude = abs(value)
    if 0 < magnitude < .005:
        return f"{value:.2g}"
    if .995 <= magnitude < 1 and abs(float(f"{value:.2f}")) == 1:
        if abs(float(f"{value:.3f}")) == 1:
            return "<−.999" if value < 0 else ">.999"
        return f"{value:.3f}"
    return f"{value:.2f}" if value else "0.00"


def get_palette(name: str | Mapping, n: int = 8, *, default="nature") -> List[str]:
    opts = name if isinstance(name, Mapping) else {"palette": name}
    if layouts.modern(opts):
        style = layouts.physical_options(opts)
        base = style["custom_colors"].split(",") if style["palette_mode"] == "custom" else layouts.OKABE_ITO
    elif opts.get("custom_colors"):
        base = style_options(opts)["custom_colors"].split(",")
    else:
        base = legacy.palette_for(opts.get("palette", default), opts.get("theme", "default").removeprefix("legacy/"))
    return [base[i % len(base)] for i in range(n)]


def get_cmap(name: str | Mapping, diverging: bool = False, *, fallback=None):
    if isinstance(name, Mapping):
        if layouts.modern(name):
            name = layouts.physical_options(name)
            if name["palette_mode"] != "custom":
                return "RdBu_r" if diverging else "viridis"
        if name.get("custom_colors"):
            stops = style_options(name)["custom_colors"].split(",")
            if len(stops) == 1:
                stops.insert(0, "#F7FAFC")
            elif diverging and len(stops) == 2:
                stops.insert(1, "#FAFAFA")
            return LinearSegmentedColormap.from_list("biochart_custom", stops)
        if fallback is not None:
            return fallback
        name = name.get("palette", "nature")
    if diverging:
        return {"plant_green": "BrBG", "viridis": "PuOr_r", "okabe_ito": "RdBu_r"}.get(name, "RdBu_r")
    return CONTINUOUS_CMAPS.get(name, "viridis")


def publication_fonts(options=None):
    """Use explicit families so Matplotlib can fall back per glyph, including in PDFs."""
    if options is not None and layouts.modern(options):
        return list(layouts.font_stack(layouts.physical_options(options)["font_family"]))
    installed = {face.name for face in font_manager.fontManager.ttflist}
    candidates = ("Microsoft YaHei", "PingFang SC", "Noto Sans SC", "Noto Sans CJK SC",
                  "Heiti SC", "Heiti TC", "SimHei", "WenQuanYi Zen Hei", "Noto Sans CJK JP",
                  "DengXian", "SimSun", "Arial Unicode MS")
    return ["DejaVu Sans"] + [name for name in candidates if name in installed][:1]


@contextlib.contextmanager
def publication_rc(font_size: float = 10.0, theme: str = "default", *, options=None) -> Iterator[None]:
    """Configure crisp, Illustrator-editable SVG & TrueType-embedded PDF publication styling."""
    physical = layouts.physical_options(options) if options is not None and layouts.modern(options) else None
    preset = THEMES[theme.removeprefix("legacy/")]
    if physical:
        font_size = physical["font_size"]
    tick_size = font_size if physical or (options is None and font_size < 7) else legacy.tick_size(font_size)
    rc = {
        "font.size": font_size,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "axes.edgecolor": preset.ink,
        "axes.linewidth": preset.spine,
        "axes.labelcolor": preset.ink,
        "axes.titlecolor": preset.ink,
        "axes.titlesize": font_size + preset.title_extra,
        "axes.titleweight": "bold",
        "axes.labelsize": font_size,
        "axes.labelweight": "normal" if theme in ("nature_minimal", "nar") else "bold",
        "xtick.major.pad": preset.tick_pad,
        "ytick.major.pad": preset.tick_pad,
        "xtick.labelsize": tick_size,
        "ytick.labelsize": tick_size,
        "xtick.color": "#334155",
        "ytick.color": "#334155",
        "legend.fontsize": tick_size,
        "legend.frameon": preset.legend_frame,
        "legend.fancybox": False,
        "legend.labelspacing": .32 if theme in ("molecular_plant", "nar") else .5,
        "legend.columnspacing": 1.3,
        "legend.handlelength": 1.55,
        "savefig.pad_inches": .16,
        "legend.facecolor": "white",
        "legend.edgecolor": "#E2E8F0",
        "font.family": publication_fonts(options),
        "axes.unicode_minus": False,
        "svg.fonttype": "none",  # Editable text in Adobe Illustrator / Inkscape
        "pdf.fonttype": 42,  # Embedded TrueType fonts in PDF
        "ps.fonttype": 42,
    }
    if physical:
        rc.update({
            "axes.linewidth": physical["axis_width"], "lines.linewidth": physical["line_width"],
            "xtick.major.width": physical["axis_width"], "ytick.major.width": physical["axis_width"],
            "axes.labelsize": physical["label_size"], "axes.titlesize": physical["title_size"],
            "axes.labelweight": "normal", "legend.frameon": False, "legend.labelspacing": .32,
            "legend.columnspacing": 1., "xtick.major.pad": 2., "ytick.major.pad": 2.,
            "text.parse_math": False, "savefig.bbox": None, "figure.dpi": 144, "text.hinting": "none",
        })
    with plt.rc_context(rc):
        yield


def style_axes(ax: plt.Axes, grid_axis: Optional[str] = "y") -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if grid_axis:
        ax.grid(axis=grid_axis, linestyle="--", linewidth=0.55, alpha=0.35, color="#94A3B8")
        ax.set_axisbelow(True)


def chart_legend(owner, opts, *args, side=None, **kwargs):
    """Keep native handles (including bubble sizes) and the original in-plot defaults."""
    pos = opts.get("legend_pos", "auto")
    if pos == "none":
        return
    if pos == "auto":
        pos = side
        if layouts.modern(opts) and side == "right" and opts.get("width_mm", 183) < 120:
            pos = "bottom"
    if layouts.modern(opts):
        kwargs.update(fontsize=opts.get("font_size", 6.), frameon=False)
    if not THEMES[opts.get("theme", "default")].legend_frame:
        kwargs["frameon"] = False
    manual = opts.get("legend_ncol", 0)
    if manual:
        kwargs["ncol"] = manual
    if not pos:
        return owner.legend(*args, **kwargs)
    kwargs.pop("bbox_to_anchor", None)
    kwargs.update(loc={"top": "lower center", "bottom": "upper center", "right": "center left"}[pos],
                  borderaxespad=0)
    if not manual:
        kwargs["ncol"] = 1 if pos == "right" else kwargs.get("ncol", 4)
    legend = owner.legend(*args, **kwargs)
    fig = legend.get_figure()
    if not manual and pos != "right":
        # Fit full labels, including the longest strings in each column.
        while kwargs["ncol"] > 1 and legend.get_window_extent(fig.canvas.get_renderer()).width > fig.bbox.width:
            legend.remove()
            kwargs["ncol"] -= 1
            legend = owner.legend(*args, **kwargs)
    legend.set_gid("biochart-legend-" + pos)
    legend.set_in_layout(False)  # Dock after measuring tick labels, titles and scales.
    return legend


def chart_colorbar(fig, opts, artist, **kwargs):
    """Manual placement also works on panels with a preallocated colour scale."""
    pos = opts.get("legend_pos", "auto")
    if pos == "auto":
        return fig.colorbar(artist, **kwargs)
    cax = kwargs.get("cax")
    if cax is None:
        cax = fig.add_subplot(111)
    cb = fig.colorbar(artist, cax=cax, orientation="vertical" if pos == "right" else "horizontal",
                      ticks=kwargs.get("ticks"))
    cax.set_gid("biochart-scale-" + pos)
    cax.set_visible(False)
    return cb


def _format_xlabels(ax, angle, renderer):
    if not ax.axison or ax.name != "rectilinear" or not ax.xaxis.get_visible():
        return
    labels = ax.get_xticklabels()
    if not labels:
        return
    if angle == "auto":
        if not isinstance(ax.xaxis.get_major_locator(), FixedLocator):
            return
        # Physical glyph widths account for CJK, font size, DPI and narrow axes.
        pixels = [ax.transData.transform((t.get_position()[0], 0))[0] for t in labels]
        pitch = min(np.abs(np.diff(pixels)), default=ax.bbox.width)
        widths = [renderer.get_text_width_height_descent(t.get_text(), t.get_fontproperties(), False)[0]
                  for t in labels]
        ratio = max(widths) / max(pitch, 1)
        long = max(len(t.get_text()) for t in labels) >= 12
        if ratio > 1.4 and long:
            # Wrap at word boundaries without truncating identifiers or changing the input.
            wrapped = ["\n".join(textwrap.wrap(t.get_text(), width=28, break_long_words=False,
                                             break_on_hyphens=False)) for t in labels]
            if any("\n" in value for value in wrapped):
                labels = ax.set_xticklabels(wrapped)
        angle = 45 if ratio > 1.15 else 30 if long or ratio > .84 else 0
        if pitch < 1.65 * renderer.points_to_pixels(labels[0].get_fontsize()):
            angle = 90  # densely sampled matrices
    angle = int(angle)
    ax.tick_params(axis="x", labelrotation=angle)
    for tick in labels:
        tick.set(rotation=angle, rotation_mode="anchor", ha="right" if angle else "center",
                 va="center" if angle == 90 else "top")


def finish_figure(fig, opts, *, tight=True):
    """Finalize geometry before export and before computing Studio's clickable points."""
    style = style_options(opts)
    preset = THEMES[style["theme"]]
    physical = layouts.modern(style)
    if physical:
        layouts.apply_sizes(fig, style)
    renderer = fig.canvas.get_renderer()
    scales, legends = [], list(fig.legends)
    for ax in fig.axes:
        if (ax.get_gid() or "").startswith("biochart-scale-"):
            scales.append(ax)
            continue
        if ax.get_label() == "<colorbar>":
            continue
        if ax.get_legend() is not None:
            legends.append(ax.get_legend())
        ax.title.set_color(preset.ink)
        _format_xlabels(ax, style["x_label_angle"], renderer)
        if ax.name == "rectilinear" and ax.axison:
            for axis in (ax.xaxis, ax.yaxis):
                for line in axis.get_gridlines():
                    if line.get_visible():
                        line.set_alpha(preset.grid)
                        line.set_linestyle(":" if style["theme"] == "nar" else "-")
    if tight:
        fig.tight_layout()

    for scale in scales:
        pos = style["legend_pos"]
        if pos == "none":
            continue
        bounds = fig.get_tightbbox(renderer)
        w, h = fig.get_size_inches()
        if pos == "right":
            scale.set_position([(bounds.x1 + .18) / w, .23, .14 / w, .55])
        else:
            y = bounds.y1 + .48 if pos == "top" else bounds.y0 - .27
            scale.set_position([.24, y / h, .52, .12 / h])
        scale.set_visible(True)

    for legend in legends:
        if legend.get_in_layout():
            continue
        side = legend.get_gid().removeprefix("biochart-legend-")
        bounds = fig.get_tightbbox(renderer)
        w, h = fig.get_size_inches()
        x, y = bounds.x0 + bounds.width / 2, bounds.y0 + bounds.height / 2
        if side == "right":
            x = bounds.x1 + .19
        elif side == "bottom":
            y = bounds.y0 - .16
        else:
            y = bounds.y1 + .15
            ax = legend.axes
            if ax is not None and ax.get_title() and not scales and ax.name == "rectilinear":
                # Keep the title above a horizontal key on single-panel charts.
                y = ax.bbox.y1 / fig.dpi + .09
                ax.set_title(ax.get_title(), pad=16 + 72 * legend.get_window_extent(renderer).height / fig.dpi)
        legend.set_bbox_to_anchor((x / w, y / h), transform=fig.transFigure)
        legend.set_in_layout(True)

    if physical:
        layouts.fit_canvas(fig, style, legends)
        if style["x_label_angle"] == "auto":
            before = [[t.get_rotation() for t in ax.get_xticklabels()] for ax in fig.axes]
            for ax in fig.axes:
                _format_xlabels(ax, "auto", fig.canvas.get_renderer())
            if before != [[t.get_rotation() for t in ax.get_xticklabels()] for ax in fig.axes]:
                fig._layout_notes = []
                layouts.fit_canvas(fig, style, legends)


def pval_to_stars(p: float) -> str:
    if np.isnan(p):
        return "ns"
    if p < 1e-4:
        return "****"
    if p < 1e-3:
        return "***"
    if p < 1e-2:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def draw_sig_bracket(
    ax: plt.Axes,
    x1: float,
    x2: float,
    y: float,
    h: float,
    label: str,
    fontsize: float = 8.5,
) -> None:
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], lw=0.95, c="#334155")
    ax.text(
        0.5 * (x1 + x2),
        y + h * 1.15,
        label,
        ha="center",
        va="bottom",
        fontsize=fontsize,
        fontweight="bold" if label != "ns" else "normal",
        color="#0F172A" if label != "ns" else "#64748B",
    )


def draw_confidence_ellipse(
    ax: plt.Axes,
    x: np.ndarray,
    y: np.ndarray,
    color: str,
    n_std: Optional[float] = None,
    confidence: float = 0.95,
) -> float:
    """Draw a 2D Gaussian probability ellipse; defaults to exact chi2(df=2) 95% radius (~2.4477)."""
    if len(x) < 3:
        return 0.0
    cov = np.cov(x, y)
    if not np.all(np.isfinite(cov)):
        return 0.0
    if n_std is None:
        from scipy import stats as _scipy_stats

        radius = float(np.sqrt(_scipy_stats.chi2.ppf(confidence, df=2)))
    else:
        radius = float(n_std)
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = np.maximum(vals[order], 1e-9), vecs[:, order]
    theta = float(np.degrees(np.arctan2(*vecs[:, 0][::-1])))
    w, h = 2.0 * radius * np.sqrt(vals)
    ell = Ellipse(
        xy=(float(np.mean(x)), float(np.mean(y))),
        width=float(w),
        height=float(h),
        angle=theta,
        facecolor=color,
        edgecolor=color,
        alpha=0.14,
        lw=1.3,
    )
    ax.add_patch(ell)
    ell_edge = Ellipse(
        xy=(float(np.mean(x)), float(np.mean(y))),
        width=float(w),
        height=float(h),
        angle=theta,
        facecolor="none",
        edgecolor=color,
        lw=1.15,
        ls="--",
        alpha=0.85,
    )
    ax.add_patch(ell_edge)
    return radius


def place_non_overlapping_labels(
    ax: plt.Axes,
    points: Sequence[Tuple[float, float, str, str]],
    fontsize: float = 7.8,
    max_labels: int = 16,
) -> None:
    """Fit the text box, not just its centre, to the final axes in display units."""
    if not points:
        return
    renderer = ax.figure.canvas.get_renderer()
    unit = renderer.points_to_pixels(1)
    font = font_manager.FontProperties(size=fontsize, weight="bold")
    bounds = ax.bbox.padded(-3 * unit)
    occupied = [t.get_window_extent(renderer).padded(3 * unit) for t in ax.texts]
    if ax.get_legend() is not None:
        occupied.append(ax.get_legend().get_window_extent(renderer).padded(3 * unit))
    markers = ax.transData.transform([(x, y) for x, y, *_ in points])
    for (px, py, txt, col), (x, y) in zip(points[:max_labels], markers):
        if not np.isfinite([x, y]).all():
            continue
        width, height, _ = renderer.get_text_width_height_descent(str(txt), font, False)
        half_w, half_h = width / 2 + 3 * unit, max(height, fontsize * unit) / 2 + 3 * unit
        side = 1 if x < bounds.x0 + bounds.width / 2 else -1
        candidates = [(sign * (half_w + gap * unit), dy * half_h)
                      for gap in (8, 21) for dy in (0, 1.6, -1.6, 3.2, -3.2, 5, -5)
                      for sign in (side, -side)]
        for dx, dy in candidates:
            cx, cy = x + dx, y + dy
            box = Bbox.from_extents(cx-half_w, cy-half_h, cx+half_w, cy+half_h)
            if not (bounds.contains(*box.min) and bounds.contains(*box.max)) or any(box.overlaps(b) for b in occupied):
                continue
            if box.padded(3 * unit).count_contains(markers):
                continue
            occupied.append(box)
            ax.annotate(str(txt), xy=(px, py), xytext=(dx / unit, dy / unit), textcoords="offset points",
                        fontproperties=font, color=np.asarray(to_rgb(col)) * .73, ha="center", va="center",
                        bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#E2E8F0", alpha=.93),
                        arrowprops=dict(arrowstyle="-", color="#64748B", lw=.65, shrinkA=0, shrinkB=3))
            break


@contextlib.contextmanager
def _vector_marks(fig):
    """Preserve editable scatter points and colour bars in small SVGs only."""
    from matplotlib.collections import PathCollection, QuadMesh

    marks, count = [], 0
    for ax in fig.axes:
        for artist in ax.collections:
            if not artist.get_rasterized():
                continue
            if isinstance(artist, PathCollection):
                count += max(len(artist.get_offsets()), len(artist.get_paths()))
            elif isinstance(artist, QuadMesh) and artist.get_array() is not None:
                count += artist.get_array().size
            else:
                continue
            marks.append(artist)
    if count > 5000:
        marks.clear()
    try:
        for artist in marks:
            artist.set_rasterized(False)
        yield
    finally:
        for artist in marks:
            artist.set_rasterized(True)


def save_figure_bundle(
    fig: plt.Figure,
    out_dir: Path,
    chart_id: str,
    dpi: int,
    recipe: Dict[str, object],
    data_tsv: str,
    plot_tsv: Optional[str] = None,
) -> Dict[str, Path]:
    """Export SVG, PDF, PNG, recipe.json, and a self-contained reproducible ZIP bundle."""
    out_dir.mkdir(parents=True, exist_ok=True)
    svg_path = out_dir / f"{chart_id}.svg"
    pdf_path = out_dir / f"{chart_id}.pdf"
    png_path = out_dir / f"{chart_id}.png"
    recipe_path = out_dir / "recipe.json"
    data_path = out_dir / "input_data.tsv"
    script_path = out_dir / "reproduce_chart.py"
    zip_path = out_dir / f"{chart_id}_reproducible_bundle.zip"

    try:
        with warnings.catch_warnings(record=True) as messages:
            warnings.filterwarnings("once", message="Glyph .* missing from font")
            physical = layouts.modern(recipe.get("options", {}))
            bbox = fig.bbox_inches.frozen() if physical else "tight"
            if physical:
                recipe["layout"] = layouts.details(recipe["options"])
                recipe["layout"]["warnings"].extend(getattr(fig, "_layout_notes", []))
            with _vector_marks(fig):
                fig.savefig(svg_path, format="svg", bbox_inches=bbox)
            fig.savefig(pdf_path, format="pdf", bbox_inches=bbox)
            fig.savefig(png_path, format="png", dpi=max(120, min(int(dpi), 600)), bbox_inches=bbox)
        missing = set()
        for message in messages:
            match = re.search(r"Glyph (\d+) .*missing from font", str(message.message))
            if match:
                missing.add(int(match[1]))
            else:
                warnings.warn(message.message, stacklevel=2)
        recipe.pop("missing_glyphs", None)
        if missing:
            recipe["missing_glyphs"] = [f"U+{code:04X}" for code in sorted(missing)[:16]]
            warnings.warn("Some chart labels cannot be printed with the installed fonts. Check the vector labels.",
                          stacklevel=2)
    finally:
        plt.close(fig)

    extra = {}
    if plot_tsv is not None:
        table = out_dir / f"{chart_id}_plot_data.tsv"
        content = plot_tsv.encode("utf-8-sig")
        checksum = hashlib.sha256(content).hexdigest()
        if recipe.get("plot_data_sha256", checksum) != checksum:
            raise ValueError("The plotted data differ from the original export. Check the dependency versions.")
        recipe["plot_data_sha256"] = checksum
        table.write_bytes(content)
        extra["table"] = table
    recipe_path.write_text(json.dumps(recipe, indent=2, ensure_ascii=False), encoding="utf-8", newline="")
    data_path.write_text(data_tsv, encoding="utf-8", newline="")
    script_path.write_text(DRIVER, encoding="utf-8")

    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for p in (svg_path, pdf_path, png_path, recipe_path, data_path, script_path, *extra.values()):
            zf.write(p, arcname=p.name)
        add_runtime(zf, recipe)

    return {
        "svg": svg_path,
        **extra,
        "pdf": pdf_path,
        "png": png_path,
        "recipe": recipe_path,
        "zip": zip_path,
    }
