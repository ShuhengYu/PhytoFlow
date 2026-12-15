"""Publication-grade styling, journal palettes, statistical brackets, and safe vector export."""

from __future__ import annotations

import contextlib
import hashlib
import json
import re
import warnings
import zipfile
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Sequence, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.patches import Ellipse
from phytoflow.charts.replay_files import DRIVER, add_runtime

JOURNAL_PALETTES: Dict[str, List[str]] = {
    "nature": ["#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4", "#91D1C2", "#DC0000"],
    "science": ["#3B4992", "#EE0000", "#008B45", "#631879", "#008280", "#BB0021", "#5F559B", "#A20056"],
    "plant_green": ["#0F766E", "#D97706", "#2563EB", "#DC2626", "#16A34A", "#7C3AED", "#0891B2", "#EA580C"],
    "lancet": ["#00468B", "#ED0000", "#42B540", "#0099B4", "#925E9F", "#FDAF91", "#AD002A", "#ADB6B6"],
    "okabe_ito": ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#333333"],
    "viridis": ["#440154", "#3B528B", "#21918C", "#5EC962", "#FDE725", "#2C728E", "#472D7B", "#8FD744"],
}

CONTINUOUS_CMAPS: Dict[str, str] = {
    "nature": "RdBu_r",
    "science": "coolwarm",
    "plant_green": "YlGnBu",
    "lancet": "RdYlBu_r",
    "okabe_ito": "cividis",
    "viridis": "viridis",
}


def get_palette(name: str, n: int = 8) -> List[str]:
    base = JOURNAL_PALETTES.get(name, JOURNAL_PALETTES["nature"])
    if n <= len(base):
        return base[:n]
    out: List[str] = []
    for i in range(n):
        out.append(base[i % len(base)])
    return out


def get_cmap(name: str, diverging: bool = False) -> str:
    if diverging:
        return {"plant_green": "BrBG", "viridis": "PuOr_r", "okabe_ito": "RdBu_r"}.get(name, "RdBu_r")
    return CONTINUOUS_CMAPS.get(name, "viridis")


def publication_fonts():
    """Use explicit families so Matplotlib can fall back per glyph, including in PDFs."""
    installed = {face.name for face in font_manager.fontManager.ttflist}
    candidates = ("Microsoft YaHei", "PingFang SC", "Noto Sans SC", "Noto Sans CJK SC",
                  "Heiti SC", "Heiti TC", "SimHei", "WenQuanYi Zen Hei", "Noto Sans CJK JP",
                  "DengXian", "SimSun", "Arial Unicode MS")
    return ["DejaVu Sans"] + [name for name in candidates if name in installed][:1]


@contextlib.contextmanager
def publication_rc(font_size: float = 10.0) -> Iterator[None]:
    """Configure crisp, Illustrator-editable SVG & TrueType-embedded PDF publication styling."""
    rc = {
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.9,
        "axes.labelcolor": "#0F172A",
        "axes.titlesize": font_size + 1.8,
        "axes.titleweight": "bold",
        "axes.labelsize": font_size,
        "axes.labelweight": "bold",
        "xtick.labelsize": max(7.5, font_size - 1.0),
        "ytick.labelsize": max(7.5, font_size - 1.0),
        "xtick.color": "#334155",
        "ytick.color": "#334155",
        "legend.fontsize": max(7.5, font_size - 1.0),
        "legend.frameon": True,
        "legend.facecolor": "white",
        "legend.edgecolor": "#E2E8F0",
        "font.family": publication_fonts(),
        "axes.unicode_minus": False,
        "svg.fonttype": "none",  # Editable text in Adobe Illustrator / Inkscape
        "pdf.fonttype": 42,  # Embedded TrueType fonts in PDF
        "ps.fonttype": 42,
    }
    with plt.rc_context(rc):
        yield


def style_axes(ax: plt.Axes, grid_axis: Optional[str] = "y") -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if grid_axis:
        ax.grid(axis=grid_axis, linestyle="--", linewidth=0.55, alpha=0.35, color="#94A3B8")
        ax.set_axisbelow(True)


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
    """Place scatter/volcano/manhattan text labels with simple greedy collision avoidance."""
    if not points:
        return
    xlim = ax.get_xlim()
    ylim = ax.get_ylim()
    xr = max(1e-9, xlim[1] - xlim[0])
    yr = max(1e-9, ylim[1] - ylim[0])
    placed: List[Tuple[float, float]] = []
    offsets = [
        (0.025, 0.035),
        (-0.025, 0.035),
        (0.04, 0.06),
        (-0.04, 0.06),
        (0.03, -0.045),
        (-0.03, -0.045),
        (0.06, 0.09),
        (-0.06, 0.09),
    ]
    shown = 0
    for px, py, txt, col in points:
        if shown >= max_labels:
            break
        if not (np.isfinite(px) and np.isfinite(py)):
            continue
        nx = (px - xlim[0]) / xr
        ny = (py - ylim[0]) / yr
        chosen = None
        for dx, dy in offsets:
            cx = min(0.95, max(0.05, nx + dx))
            cy = min(0.96, max(0.05, ny + dy))
            if all(abs(cx - ox) > 0.11 or abs(cy - oy) > 0.055 for ox, oy in placed):
                chosen = (cx, cy)
                break
        if chosen is None:
            continue
        placed.append(chosen)
        tx = xlim[0] + chosen[0] * xr
        ty = ylim[0] + chosen[1] * yr
        ax.annotate(
            str(txt),
            xy=(px, py),
            xytext=(tx, ty),
            fontsize=fontsize,
            fontweight="bold",
            color=col,
            ha="left" if chosen[0] >= nx else "right",
            va="center",
            bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="#E2E8F0", alpha=0.88),
            arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.7, shrinkA=0, shrinkB=2),
        )
        shown += 1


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
            fig.savefig(svg_path, format="svg", bbox_inches="tight")
            fig.savefig(pdf_path, format="pdf", bbox_inches="tight")
            fig.savefig(png_path, format="png", dpi=max(120, min(int(dpi), 600)), bbox_inches="tight")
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
    recipe_path.write_text(json.dumps(recipe, indent=2, ensure_ascii=False), encoding="utf-8")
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
