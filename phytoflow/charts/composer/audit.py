"""Detect observable issues without inferring biological meaning from chart text."""

from __future__ import annotations

from collections import defaultdict
import secrets

from matplotlib.colors import to_hex, to_rgb

from phytoflow.charts import layouts
from . import output
from .policy import MAX_EXPANDED, canonical, fingerprint


def _colors(observed):
    # Composite on white for a conservative print readability warning.
    return list(dict.fromkeys(to_hex([channel*alpha + 1-alpha for channel in to_rgb(color)])
                              for color, alpha in observed.colors if color != "#ffffff"))


def inspect(geometry, sources, observed):
    results = []
    refs = [o.ref for o in observed]
    nonce = secrets.token_hex(16)

    def add(code, selected, field, value, target, fix, unit="", severity="warning"):
        if selected:
            results.append(dict(warning_id="w_" + fingerprint([nonce, len(results), code])[:20],
                                severity=severity, code=code, panel_ids=selected, field=field,
                                observed=value, expected=target, unit=unit, remediation=fix))

    font = geometry["metrics"]
    if font["font"]["family"] != font["requested"]:
        add("label_substitution", refs, "labels.font_family", font["font"]["family"], font["requested"],
            "核对角标替代字体 / Review the substituted label face.")
    repeated = defaultdict(list)
    fonts, lines, print_sizes, palettes, mixed, light = {}, {}, {}, {}, {}, {}
    substituted = {}
    static, unknown, demos, clipped, no_text, missing_dims = [], [], [], [], [], []
    for panel, src, obs in zip(geometry["panels"], sources, observed, strict=True):
        ref = obs.ref
        style = src.style()
        repeated[src.vector.sha].append(ref)
        if not src.params:
            static.append(ref)
        if not src.params or src.imported or src.recipe.get("source_kind") == "unknown":
            unknown.append(ref)
        if src.demo:
            demos.append(ref)
        if None in src.vector.dimensions:
            missing_dims.append(ref)
        if obs.clipping:
            clipped.append(ref)
        if not obs.text_count:
            no_text.append(ref)
        if obs.substitutions:
            substituted[ref] = sorted(obs.substitutions)
        if style.get("requested_font") and style["requested_font"] != style["font_stack"][0]:
            substituted.setdefault(ref, []).append(style["requested_font"] + " → " + style["font_stack"][0])
        if obs.faces:
            fonts[ref] = sorted({face["family"] for face in obs.faces.values()})
        if obs.sizes:
            print_sizes[ref] = round(min(obs.sizes), 4)
        if obs.widths:
            lines[ref] = [round(min(obs.widths), 4), round(max(obs.widths), 4)]
        if style.get("palette"):
            palettes[ref] = [style.get(k) for k in ("palette", "categorical", "sequential", "diverging")]
        colors = _colors(obs)
        if layouts.color_warnings(colors):
            light[ref] = [c for c in colors if 1.05/(layouts.luminance(c)+.05) < 3][:8] or ["adjacent"]
        if "font_sizes_pt" in style:
            mixed[ref] = [round(n*panel["scale"], 4) for n in style["font_sizes_pt"]]

    add("static_only", static, "source", "static_svg", "compose",
        "这些面板只可重组，无法重画 / Static panels can only be composed.", severity="info")
    add("unknown_provenance", unknown, "source", "unknown", "verified",
        "核对来源与授权，归档摘要无法证明真实性 / Confirm provenance and permissions. Digests do not prove authorship.")
    add("demo_mixed" if len(demos) < len(refs) else "demo", demos, "source", "demo", "declared",
        "含演示数据，请勿作为实测证据 / Contains demonstration data. Do not present as measured evidence.")
    add("physical_unknown", missing_dims, "source", "viewBox", "mm",
        "原始绝对尺寸未知，按真实视口排版 / Original physical size unknown. Layout uses the true viewBox.", severity="info")
    add("outline_unknown", no_text, "text", "paths", "editable",
        "未检测到活字，请检查是否已转曲 / No live text found. Check for outlined lettering.")
    add("clip_review", clipped, "clip-path", "source", "review",
        "人工查看轴内裁剪、边缘描边和遮挡 / Inspect axis clipping, edge strokes and overlaps.")
    for selected in repeated.values():
        if len(selected) > 1:
            add("repeated", selected, "source", len(selected), 1,
                "请确认相同图形确需重复 / Confirm that repeated artwork is intentional.")
    add("font_fallback", list(substituted), "font-family", substituted, "requested",
        "检查替代字体和中英文覆盖 / Review substitute faces and glyph coverage.")
    if len({tuple(value) for value in fonts.values()}) > 1:
        add("font_mix", list(fonts), "font-family", fonts, "consistent",
            "检查相同角色的字体 / Compare fonts for equivalent labels.")
    small = {k: v for k, v in print_sizes.items() if v < 5}
    add("small_type", list(small), "font-size", small, 5,
        "最小印刷字号低于 5 pt，请核对原图字号 / Smallest text below 5 pt. Check type in the original.", "pt")
    if len(mixed) > 1 and any(max(seq)-min(seq) > .5 for seq in zip(*mixed.values())):
        add("role_sizes", list(mixed), "font-size", mixed, .5,
            "配方标注的同类字号差超过 0.5 pt / Compare equivalent recipe type sizes differing by more than 0.5 pt.", "pt")
    if len({tuple(v) for v in lines.values()}) > 1:
        add("stroke_variation", list(lines), "stroke-width", lines, "consistent",
            "核对不同面板中的线宽范围 / Compare final stroke widths across panels.", "pt")
    if len({fingerprint(v) for v in palettes.values()}) > 1:
        add("palette_mix", list(palettes), "palette", {k: v[0] for k, v in palettes.items()}, "consistent",
            "原图色板不同，请核对同类异色和同色异义 / Check differing palettes for conflicting colour meanings.")
    add("contrast", list(light), "color", light, "3∶1",
        "检查白底低反差或相邻近色 / Check low contrast on white or similar adjacent colours.")
    # Neither the legacy recipes nor static SVG encode an authenticated
    # category-to-colour map. Do not guess roles from labels or recolour data.
    add("legend_review", refs, "legend", "unknown", "review",
        "核对跨图颜色含义、标题和图例中的面板引用 / Check colour meanings and panel references in titles and legends.")
    return results


def capabilities(sources, observed, length):
    result = {fmt: dict(available=True, reasons=[]) for fmt in ("svg", "pdf", "png", "zip")}

    def limit(fmt, message, ref=None):
        result[fmt]["available"] = False
        result[fmt]["reasons"].append(dict(panel_id=ref, reason=message))

    estimated = length
    for src, obs in zip(sources, observed, strict=True):
        estimated += src.size + len(canonical(src.record()))
        for fmt, reason in obs.reasons.items():
            limit(fmt, reason, obs.ref)
        if src.private:
            limit("zip", "输入表含路径或地址 / Remove paths and addresses from the original data.", obs.ref)
    if estimated > MAX_EXPANDED:
        limit("zip", "展开的配方可能超过 128 MiB / Expanded recipe may exceed 128 MiB.")
    for fmt in ("pdf", "png"):
        if not output.available(fmt):
            limit(fmt, output.UNAVAILABLE)
    return result
