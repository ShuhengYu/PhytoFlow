"""Declarative ChartRegistry specifications, column roles, parameters, and SVG gallery thumbnails for all 24 BioCharts."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional


@dataclass(frozen=True)
class ColumnRole:
    key: str
    label_zh: str
    label_en: str
    kind: str  # "categorical" | "numeric" | "any" | "multi_numeric" | "multi_any"
    required: bool = True
    hints: Tuple[str, ...] = ()

    def to_dict(self) -> Dict[str, object]:
        return {
            "key": self.key,
            "label_zh": self.label_zh,
            "label_en": self.label_en,
            "kind": self.kind,
            "required": self.required,
            "hints": list(self.hints),
        }


from typing import Tuple  # noqa: E402


@dataclass(frozen=True)
class OptionSpec:
    key: str
    label_zh: str
    label_en: str
    input_type: str  # "select" | "number" | "checkbox" | "text"
    default: object
    choices: Tuple[Tuple[str, str], ...] = ()
    min_val: Optional[float] = None
    max_val: Optional[float] = None
    step: Optional[float] = None

    def to_dict(self) -> Dict[str, object]:
        return {
            "key": self.key,
            "label_zh": self.label_zh,
            "label_en": self.label_en,
            "input_type": self.input_type,
            "default": self.default,
            "choices": [{"value": v, "label": lbl} for v, lbl in self.choices],
            "min": self.min_val,
            "max": self.max_val,
            "step": self.step,
        }


@dataclass(frozen=True)
class ChartSpec:
    id: str
    category: str  # "basic" | "advanced" | "omics"
    subcategory_zh: str
    subcategory_en: str
    name_zh: str
    name_en: str
    desc_zh: str
    desc_en: str
    roles: Tuple[ColumnRole, ...]
    options: Tuple[OptionSpec, ...] = ()
    compatible_job_files: Tuple[str, ...] = ()
    tags: Tuple[str, ...] = ()
    thumbnail_svg: str = ""

    def to_dict(self) -> Dict[str, object]:
        return {
            "id": self.id,
            "category": self.category,
            "subcategory_zh": self.subcategory_zh,
            "subcategory_en": self.subcategory_en,
            "name_zh": self.name_zh,
            "name_en": self.name_en,
            "desc_zh": self.desc_zh,
            "desc_en": self.desc_en,
            "roles": [r.to_dict() for r in self.roles],
            "options": [o.to_dict() for o in self.options],
            "compatible_job_files": list(self.compatible_job_files),
            "tags": list(self.tags),
            "thumbnail_svg": self.thumbnail_svg,
        }


def _svg_wrap(inner: str) -> str:
    return (
        '<svg viewBox="0 0 160 96" xmlns="http://www.w3.org/2000/svg" class="chart-thumb-svg">'
        '<rect x="1" y="1" width="158" height="94" rx="8" fill="#FFFFFF" stroke="#E2E8F0" stroke-width="1"/>'
        f"{inner}</svg>"
    )


THUMBNAILS: Dict[str, str] = {
    "grouped_bar": _svg_wrap(
        '<line x1="22" y1="78" x2="144" y2="78" stroke="#64748B" stroke-width="1.2"/>'
        '<line x1="22" y1="18" x2="22" y2="78" stroke="#64748B" stroke-width="1.2"/>'
        '<rect x="30" y="44" width="12" height="34" rx="2" fill="#0F766E"/>'
        '<rect x="44" y="28" width="12" height="50" rx="2" fill="#E64B35"/>'
        '<rect x="72" y="52" width="12" height="26" rx="2" fill="#0F766E"/>'
        '<rect x="86" y="34" width="12" height="44" rx="2" fill="#E64B35"/>'
        '<rect x="114" y="38" width="12" height="40" rx="2" fill="#0F766E"/>'
        '<rect x="128" y="22" width="12" height="56" rx="2" fill="#E64B35"/>'
        '<path d="M36 22 V19 H50 V22" fill="none" stroke="#334155" stroke-width="1"/>'
        '<text x="43" y="17" font-size="8" text-anchor="middle" fill="#334155">**</text>'
    ),
    "stacked_bar": _svg_wrap(
        '<line x1="22" y1="78" x2="144" y2="78" stroke="#64748B" stroke-width="1.2"/>'
        '<rect x="32" y="54" width="18" height="24" fill="#3C5488"/><rect x="32" y="36" width="18" height="18" fill="#00A087"/><rect x="32" y="24" width="18" height="12" fill="#E64B35"/>'
        '<rect x="70" y="48" width="18" height="30" fill="#3C5488"/><rect x="70" y="30" width="18" height="18" fill="#00A087"/><rect x="70" y="18" width="18" height="12" fill="#E64B35"/>'
        '<rect x="108" y="42" width="18" height="36" fill="#3C5488"/><rect x="108" y="24" width="18" height="18" fill="#00A087"/><rect x="108" y="14" width="18" height="10" fill="#E64B35"/>'
    ),
    "pie_donut": _svg_wrap(
        '<circle cx="80" cy="48" r="30" fill="none" stroke="#0F766E" stroke-width="14" stroke-dasharray="72 190" stroke-dashoffset="0"/>'
        '<circle cx="80" cy="48" r="30" fill="none" stroke="#E64B35" stroke-width="14" stroke-dasharray="48 190" stroke-dashoffset="-72"/>'
        '<circle cx="80" cy="48" r="30" fill="none" stroke="#4DBBD5" stroke-width="14" stroke-dasharray="38 190" stroke-dashoffset="-120"/>'
        '<circle cx="80" cy="48" r="30" fill="none" stroke="#D97706" stroke-width="14" stroke-dasharray="32 190" stroke-dashoffset="-158"/>'
        '<circle cx="80" cy="48" r="14" fill="#FFFFFF"/>'
    ),
    "radar_chart": _svg_wrap(
        '<polygon points="80,14 112,31 112,65 80,82 48,65 48,31" fill="none" stroke="#CBD5E1" stroke-width="1"/>'
        '<polygon points="80,26 101,37 101,59 80,70 59,59 59,37" fill="none" stroke="#E2E8F0" stroke-width="1"/>'
        '<polygon points="80,18 108,36 102,64 80,76 54,58 58,34" fill="#0F766E" fill-opacity="0.22" stroke="#0F766E" stroke-width="1.6"/>'
        '<polygon points="80,30 98,38 106,60 80,68 62,62 52,32" fill="#E64B35" fill-opacity="0.20" stroke="#E64B35" stroke-width="1.6"/>'
    ),
    "hist_kde": _svg_wrap(
        '<line x1="20" y1="78" x2="144" y2="78" stroke="#64748B" stroke-width="1.2"/>'
        '<rect x="28" y="64" width="12" height="14" fill="#4DBBD5" opacity="0.65"/><rect x="42" y="48" width="12" height="30" fill="#4DBBD5" opacity="0.65"/>'
        '<rect x="56" y="30" width="12" height="48" fill="#4DBBD5" opacity="0.65"/><rect x="70" y="24" width="12" height="54" fill="#4DBBD5" opacity="0.65"/>'
        '<rect x="84" y="38" width="12" height="40" fill="#4DBBD5" opacity="0.65"/><rect x="98" y="54" width="12" height="24" fill="#4DBBD5" opacity="0.65"/>'
        '<rect x="112" y="68" width="12" height="10" fill="#4DBBD5" opacity="0.65"/>'
        '<path d="M24 76 Q52 50 74 22 T132 76" fill="none" stroke="#E64B35" stroke-width="2"/>'
    ),
    "box_jitter": _svg_wrap(
        '<line x1="20" y1="78" x2="144" y2="78" stroke="#64748B" stroke-width="1.2"/>'
        '<line x1="46" y1="34" x2="46" y2="70" stroke="#0F766E" stroke-width="1.3"/><rect x="36" y="44" width="20" height="18" rx="2" fill="#0F766E" fill-opacity="0.28" stroke="#0F766E" stroke-width="1.4"/><line x1="36" y1="53" x2="56" y2="53" stroke="#0F766E" stroke-width="2"/>'
        '<line x1="84" y1="24" x2="84" y2="62" stroke="#2563EB" stroke-width="1.3"/><rect x="74" y="32" width="20" height="20" rx="2" fill="#2563EB" fill-opacity="0.28" stroke="#2563EB" stroke-width="1.4"/><line x1="74" y1="42" x2="94" y2="42" stroke="#2563EB" stroke-width="2"/>'
        '<line x1="122" y1="18" x2="122" y2="52" stroke="#E64B35" stroke-width="1.3"/><rect x="112" y="24" width="20" height="18" rx="2" fill="#E64B35" fill-opacity="0.28" stroke="#E64B35" stroke-width="1.4"/><line x1="112" y1="33" x2="132" y2="33" stroke="#E64B35" stroke-width="2"/>'
        '<circle cx="43" cy="50" r="2" fill="#0F766E"/><circle cx="88" cy="39" r="2" fill="#2563EB"/><circle cx="119" cy="29" r="2" fill="#E64B35"/>'
    ),
    "violin_box": _svg_wrap(
        '<path d="M46 24 C58 34, 58 60, 46 74 C34 60, 34 34, 46 24 Z" fill="#0F766E" fill-opacity="0.32" stroke="#0F766E" stroke-width="1.3"/>'
        '<path d="M84 18 C98 30, 96 54, 84 68 C72 54, 70 30, 84 18 Z" fill="#4DBBD5" fill-opacity="0.35" stroke="#2563EB" stroke-width="1.3"/>'
        '<path d="M122 14 C135 28, 134 48, 122 60 C110 48, 109 28, 122 14 Z" fill="#E64B35" fill-opacity="0.32" stroke="#E64B35" stroke-width="1.3"/>'
        '<rect x="44" y="42" width="4" height="16" fill="#0F172A"/><rect x="82" y="34" width="4" height="18" fill="#0F172A"/><rect x="120" y="28" width="4" height="16" fill="#0F172A"/>'
    ),
    "raincloud": _svg_wrap(
        '<path d="M30 34 Q55 12 85 34 Z" fill="#0F766E" fill-opacity="0.45" stroke="#0F766E" stroke-width="1.2"/>'
        '<rect x="44" y="36" width="28" height="6" rx="1.5" fill="#0F766E"/>'
        '<circle cx="42" cy="48" r="2" fill="#0F766E"/><circle cx="52" cy="47" r="2" fill="#0F766E"/><circle cx="64" cy="49" r="2" fill="#0F766E"/><circle cx="72" cy="46" r="2" fill="#0F766E"/>'
        '<path d="M56 70 Q92 48 134 70 Z" fill="#E64B35" fill-opacity="0.45" stroke="#E64B35" stroke-width="1.2"/>'
        '<rect x="78" y="72" width="32" height="6" rx="1.5" fill="#E64B35"/>'
        '<circle cx="80" cy="84" r="2" fill="#E64B35"/><circle cx="94" cy="83" r="2" fill="#E64B35"/><circle cx="108" cy="85" r="2" fill="#E64B35"/>'
    ),
    "scatter_reg": _svg_wrap(
        '<line x1="22" y1="78" x2="144" y2="78" stroke="#64748B" stroke-width="1.2"/><line x1="22" y1="16" x2="22" y2="78" stroke="#64748B" stroke-width="1.2"/>'
        '<polygon points="28,70 138,28 138,16 28,60" fill="#0F766E" fill-opacity="0.16"/>'
        '<line x1="28" y1="65" x2="138" y2="22" stroke="#E64B35" stroke-width="1.8"/>'
        '<circle cx="38" cy="62" r="2.6" fill="#0F766E"/><circle cx="52" cy="54" r="2.6" fill="#0F766E"/><circle cx="68" cy="50" r="2.6" fill="#0F766E"/>'
        '<circle cx="84" cy="41" r="2.6" fill="#2563EB"/><circle cx="104" cy="36" r="2.6" fill="#2563EB"/><circle cx="126" cy="24" r="2.6" fill="#2563EB"/>'
    ),
    "line_area": _svg_wrap(
        '<line x1="20" y1="78" x2="144" y2="78" stroke="#64748B" stroke-width="1.2"/>'
        '<path d="M24 68 L52 54 L80 34 L108 26 L138 30 L138 78 L24 78 Z" fill="#0F766E" fill-opacity="0.16"/>'
        '<polyline points="24,68 52,54 80,34 108,26 138,30" fill="none" stroke="#0F766E" stroke-width="2"/>'
        '<polyline points="24,26 52,32 80,48 108,62 138,70" fill="none" stroke="#E64B35" stroke-width="2"/>'
        '<circle cx="80" cy="34" r="2.5" fill="#0F766E"/><circle cx="108" cy="26" r="2.5" fill="#0F766E"/><circle cx="80" cy="48" r="2.5" fill="#E64B35"/>'
    ),
    "pca_score": _svg_wrap(
        '<line x1="80" y1="14" x2="80" y2="82" stroke="#CBD5E1" stroke-dasharray="3,2"/><line x1="18" y1="48" x2="142" y2="48" stroke="#CBD5E1" stroke-dasharray="3,2"/>'
        '<ellipse cx="52" cy="38" rx="22" ry="14" transform="rotate(-18 52 38)" fill="#0F766E" fill-opacity="0.18" stroke="#0F766E" stroke-dasharray="3,2"/>'
        '<ellipse cx="108" cy="58" rx="22" ry="14" transform="rotate(14 108 58)" fill="#E64B35" fill-opacity="0.18" stroke="#E64B35" stroke-dasharray="3,2"/>'
        '<circle cx="46" cy="36" r="2.8" fill="#0F766E"/><circle cx="56" cy="42" r="2.8" fill="#0F766E"/><circle cx="54" cy="32" r="2.8" fill="#0F766E"/>'
        '<circle cx="102" cy="56" r="2.8" fill="#E64B35"/><circle cx="114" cy="61" r="2.8" fill="#E64B35"/><circle cx="108" cy="52" r="2.8" fill="#E64B35"/>'
    ),
    "pcoa_plot": _svg_wrap(
        '<line x1="80" y1="14" x2="80" y2="82" stroke="#CBD5E1" stroke-dasharray="3,2"/><line x1="18" y1="48" x2="142" y2="48" stroke="#CBD5E1" stroke-dasharray="3,2"/>'
        '<ellipse cx="48" cy="60" rx="19" ry="12" fill="#2563EB" fill-opacity="0.16" stroke="#2563EB"/>'
        '<ellipse cx="104" cy="34" rx="20" ry="13" fill="#D97706" fill-opacity="0.16" stroke="#D97706"/>'
        '<ellipse cx="110" cy="68" rx="16" ry="10" fill="#0F766E" fill-opacity="0.16" stroke="#0F766E"/>'
        '<circle cx="46" cy="60" r="2.6" fill="#2563EB"/><circle cx="104" cy="34" r="2.6" fill="#D97706"/><circle cx="110" cy="68" r="2.6" fill="#0F766E"/>'
    ),
    "corr_heatmap": _svg_wrap(
        '<rect x="34" y="16" width="16" height="14" fill="#B91C1C"/><rect x="52" y="16" width="16" height="14" fill="#EF4444"/><rect x="70" y="16" width="16" height="14" fill="#93C5FD"/><rect x="88" y="16" width="16" height="14" fill="#1D4ED8"/>'
        '<rect x="34" y="32" width="16" height="14" fill="#EF4444"/><rect x="52" y="32" width="16" height="14" fill="#B91C1C"/><rect x="70" y="32" width="16" height="14" fill="#FCA5A5"/><rect x="88" y="32" width="16" height="14" fill="#3B82F6"/>'
        '<rect x="34" y="48" width="16" height="14" fill="#93C5FD"/><rect x="52" y="48" width="16" height="14" fill="#FCA5A5"/><rect x="70" y="48" width="16" height="14" fill="#B91C1C"/><rect x="88" y="48" width="16" height="14" fill="#DC2626"/>'
        '<rect x="34" y="64" width="16" height="14" fill="#1D4ED8"/><rect x="52" y="64" width="16" height="14" fill="#3B82F6"/><rect x="70" y="64" width="16" height="14" fill="#DC2626"/><rect x="88" y="64" width="16" height="14" fill="#B91C1C"/>'
        '<text x="42" y="26" font-size="8" fill="#FFF" text-anchor="middle">***</text><text x="96" y="26" font-size="8" fill="#FFF" text-anchor="middle">**</text>'
    ),
    "cluster_heatmap": _svg_wrap(
        '<path d="M22 30 H14 V50 H22 M14 40 H8 V68 H22" fill="none" stroke="#334155" stroke-width="1.2"/>'
        '<path d="M44 16 V10 H72 V16 M96 16 V10 H124 V16 M58 10 V6 H110 V10" fill="none" stroke="#334155" stroke-width="1.2"/>'
        '<rect x="28" y="20" width="24" height="14" fill="#1D4ED8"/><rect x="54" y="20" width="24" height="14" fill="#93C5FD"/><rect x="80" y="20" width="24" height="14" fill="#F87171"/><rect x="106" y="20" width="24" height="14" fill="#B91C1C"/>'
        '<rect x="28" y="36" width="24" height="14" fill="#2563EB"/><rect x="54" y="36" width="24" height="14" fill="#DBEAFE"/><rect x="80" y="36" width="24" height="14" fill="#EF4444"/><rect x="106" y="36" width="24" height="14" fill="#991B1B"/>'
        '<rect x="28" y="52" width="24" height="14" fill="#DC2626"/><rect x="54" y="52" width="24" height="14" fill="#FCA5A5"/><rect x="80" y="52" width="24" height="14" fill="#60A5FA"/><rect x="106" y="52" width="24" height="14" fill="#1E40AF"/>'
        '<rect x="28" y="68" width="24" height="14" fill="#B91C1C"/><rect x="54" y="68" width="24" height="14" fill="#F87171"/><rect x="80" y="68" width="24" height="14" fill="#3B82F6"/><rect x="106" y="68" width="24" height="14" fill="#1E3A8A"/>'
    ),
    "venn_petal": _svg_wrap(
        '<circle cx="64" cy="44" r="24" fill="#0F766E" fill-opacity="0.32" stroke="#0F766E" stroke-width="1.5"/>'
        '<circle cx="96" cy="44" r="24" fill="#E64B35" fill-opacity="0.32" stroke="#E64B35" stroke-width="1.5"/>'
        '<circle cx="80" cy="62" r="24" fill="#2563EB" fill-opacity="0.30" stroke="#2563EB" stroke-width="1.5"/>'
        '<text x="80" y="52" font-size="9" font-weight="bold" text-anchor="middle" fill="#0F172A">28</text>'
    ),
    "upset_plot": _svg_wrap(
        '<rect x="56" y="18" width="12" height="32" rx="1.5" fill="#0F766E"/><rect x="74" y="26" width="12" height="24" rx="1.5" fill="#0F766E"/>'
        '<rect x="92" y="32" width="12" height="18" rx="1.5" fill="#0F766E"/><rect x="110" y="38" width="12" height="12" rx="1.5" fill="#0F766E"/>'
        '<rect x="20" y="58" width="26" height="6" fill="#4DBBD5"/><rect x="26" y="68" width="20" height="6" fill="#4DBBD5"/><rect x="30" y="78" width="16" height="6" fill="#4DBBD5"/>'
        '<line x1="62" y1="61" x2="62" y2="81" stroke="#0F172A" stroke-width="1.8"/><circle cx="62" cy="61" r="3.2" fill="#0F172A"/><circle cx="62" cy="71" r="3.2" fill="#0F172A"/><circle cx="62" cy="81" r="3.2" fill="#0F172A"/>'
        '<line x1="80" y1="61" x2="80" y2="71" stroke="#0F172A" stroke-width="1.8"/><circle cx="80" cy="61" r="3.2" fill="#0F172A"/><circle cx="80" cy="71" r="3.2" fill="#0F172A"/><circle cx="80" cy="81" r="3.2" fill="#CBD5E1"/>'
        '<circle cx="98" cy="61" r="3.2" fill="#0F172A"/><circle cx="98" cy="71" r="3.2" fill="#CBD5E1"/><circle cx="98" cy="81" r="3.2" fill="#CBD5E1"/>'
    ),
    "sankey_alluvial": _svg_wrap(
        '<rect x="20" y="16" width="10" height="28" rx="2" fill="#0F766E"/><rect x="20" y="50" width="10" height="30" rx="2" fill="#2563EB"/>'
        '<rect x="75" y="14" width="10" height="34" rx="2" fill="#E64B35"/><rect x="75" y="54" width="10" height="26" rx="2" fill="#D97706"/>'
        '<rect x="130" y="18" width="10" height="26" rx="2" fill="#00A087"/><rect x="130" y="50" width="10" height="30" rx="2" fill="#7C3AED"/>'
        '<path d="M30 24 C52 24, 52 24, 75 24 L75 38 C52 38, 52 38, 30 38 Z" fill="#0F766E" fill-opacity="0.32"/>'
        '<path d="M30 56 C52 56, 52 40, 75 40 L75 48 C52 48, 52 64, 30 64 Z" fill="#2563EB" fill-opacity="0.28"/>'
        '<path d="M85 20 C108 20, 108 24, 130 24 L130 38 C108 38, 108 34, 85 34 Z" fill="#E64B35" fill-opacity="0.30"/>'
        '<path d="M85 60 C108 60, 108 58, 130 58 L130 74 C108 74, 108 72, 85 72 Z" fill="#D97706" fill-opacity="0.30"/>'
    ),
    "volcano_plot": _svg_wrap(
        '<line x1="62" y1="14" x2="62" y2="80" stroke="#94A3B8" stroke-dasharray="3,2"/><line x1="98" y1="14" x2="98" y2="80" stroke="#94A3B8" stroke-dasharray="3,2"/>'
        '<line x1="20" y1="62" x2="142" y2="62" stroke="#94A3B8" stroke-dasharray="3,2"/>'
        '<circle cx="78" cy="70" r="2.2" fill="#94A3B8"/><circle cx="84" cy="68" r="2.2" fill="#94A3B8"/><circle cx="72" cy="72" r="2.2" fill="#94A3B8"/>'
        '<circle cx="42" cy="36" r="2.6" fill="#2563EB"/><circle cx="34" cy="26" r="2.8" fill="#2563EB"/><circle cx="50" cy="48" r="2.4" fill="#2563EB"/>'
        '<circle cx="116" cy="42" r="2.6" fill="#DC2626"/><circle cx="126" cy="28" r="2.8" fill="#DC2626"/><circle cx="134" cy="20" r="3" fill="#DC2626"/>'
    ),
    "ma_plot": _svg_wrap(
        '<line x1="20" y1="48" x2="144" y2="48" stroke="#334155" stroke-width="1"/><line x1="20" y1="32" x2="144" y2="32" stroke="#94A3B8" stroke-dasharray="3,2"/><line x1="20" y1="64" x2="144" y2="64" stroke="#94A3B8" stroke-dasharray="3,2"/>'
        '<circle cx="42" cy="47" r="2" fill="#94A3B8"/><circle cx="68" cy="50" r="2" fill="#94A3B8"/><circle cx="96" cy="46" r="2" fill="#94A3B8"/><circle cx="118" cy="49" r="2" fill="#94A3B8"/>'
        '<circle cx="86" cy="24" r="2.8" fill="#DC2626"/><circle cx="114" cy="18" r="3" fill="#DC2626"/><circle cx="128" cy="26" r="2.6" fill="#DC2626"/>'
        '<circle cx="94" cy="72" r="2.8" fill="#2563EB"/><circle cx="124" cy="76" r="3" fill="#2563EB"/>'
    ),
    "enrich_bubble": _svg_wrap(
        '<line x1="48" y1="16" x2="48" y2="80" stroke="#64748B" stroke-width="1"/><line x1="48" y1="80" x2="144" y2="80" stroke="#64748B" stroke-width="1"/>'
        '<line x1="48" y1="26" x2="128" y2="26" stroke="#E2E8F0"/><circle cx="128" cy="26" r="7" fill="#DC2626"/>'
        '<line x1="48" y1="44" x2="110" y2="44" stroke="#E2E8F0"/><circle cx="110" cy="44" r="5.5" fill="#F97316"/>'
        '<line x1="48" y1="60" x2="92" y2="60" stroke="#E2E8F0"/><circle cx="92" cy="60" r="4.5" fill="#0F766E"/>'
        '<line x1="48" y1="72" x2="76" y2="72" stroke="#E2E8F0"/><circle cx="76" cy="72" r="3.5" fill="#2563EB"/>'
        '<rect x="14" y="23" width="28" height="5" rx="2" fill="#CBD5E1"/><rect x="18" y="41" width="24" height="5" rx="2" fill="#CBD5E1"/><rect x="14" y="57" width="28" height="5" rx="2" fill="#CBD5E1"/>'
    ),
    "chrom_map": _svg_wrap(
        '<rect x="26" y="16" width="9" height="64" rx="4.5" fill="#E2E8F0" stroke="#64748B"/><line x1="26" y1="28" x2="42" y2="28" stroke="#0F766E" stroke-width="2"/><line x1="26" y1="54" x2="42" y2="54" stroke="#DC2626" stroke-width="2"/>'
        '<rect x="64" y="22" width="9" height="58" rx="4.5" fill="#E2E8F0" stroke="#64748B"/><line x1="64" y1="36" x2="80" y2="36" stroke="#0F766E" stroke-width="2"/><line x1="64" y1="62" x2="80" y2="62" stroke="#0F766E" stroke-width="2"/>'
        '<rect x="102" y="18" width="9" height="62" rx="4.5" fill="#E2E8F0" stroke="#64748B"/><line x1="102" y1="30" x2="118" y2="30" stroke="#DC2626" stroke-width="2"/><line x1="102" y1="35" x2="118" y2="35" stroke="#DC2626" stroke-width="2"/>'
    ),
    "gene_structure_track": _svg_wrap(
        '<line x1="36" y1="26" x2="142" y2="26" stroke="#64748B" stroke-width="1.5"/>'
        '<rect x="36" y="21" width="12" height="10" rx="1.5" fill="#94A3B8"/><rect x="52" y="19" width="26" height="14" rx="2" fill="#0F766E"/><rect x="92" y="19" width="32" height="14" rx="2" fill="#0F766E"/><rect x="128" y="21" width="12" height="10" rx="1.5" fill="#94A3B8"/>'
        '<line x1="36" y1="50" x2="130" y2="50" stroke="#64748B" stroke-width="1.5"/>'
        '<rect x="36" y="43" width="22" height="14" rx="2" fill="#2563EB"/><rect x="74" y="43" width="34" height="14" rx="2" fill="#2563EB"/><rect x="116" y="43" width="14" height="14" rx="2" fill="#D97706"/>'
        '<line x1="36" y1="74" x2="138" y2="74" stroke="#64748B" stroke-width="1.5"/>'
        '<rect x="36" y="67" width="30" height="14" rx="2" fill="#0F766E"/><rect x="82" y="67" width="28" height="14" rx="2" fill="#E64B35"/><rect x="120" y="67" width="18" height="14" rx="2" fill="#0F766E"/>'
    ),
    "gwas_manhattan": _svg_wrap(
        '<line x1="18" y1="34" x2="144" y2="34" stroke="#DC2626" stroke-dasharray="3,2" stroke-width="1"/>'
        '<circle cx="26" cy="70" r="2" fill="#0F766E"/><circle cx="34" cy="66" r="2" fill="#0F766E"/><circle cx="42" cy="72" r="2" fill="#0F766E"/>'
        '<circle cx="56" cy="64" r="2" fill="#2563EB"/><circle cx="62" cy="46" r="2.2" fill="#2563EB"/><circle cx="66" cy="22" r="2.8" fill="#DC2626"/><circle cx="70" cy="42" r="2.2" fill="#2563EB"/>'
        '<circle cx="86" cy="68" r="2" fill="#0F766E"/><circle cx="96" cy="72" r="2" fill="#0F766E"/>'
        '<circle cx="112" cy="66" r="2" fill="#2563EB"/><circle cx="120" cy="28" r="2.6" fill="#DC2626"/><circle cx="132" cy="70" r="2" fill="#0F766E"/>'
    ),
    "gwas_qq": _svg_wrap(
        '<line x1="24" y1="78" x2="140" y2="78" stroke="#64748B" stroke-width="1.2"/><line x1="24" y1="16" x2="24" y2="78" stroke="#64748B" stroke-width="1.2"/>'
        '<line x1="28" y1="74" x2="132" y2="22" stroke="#DC2626" stroke-dasharray="3,2" stroke-width="1.3"/>'
        '<circle cx="36" cy="70" r="2.2" fill="#2563EB"/><circle cx="48" cy="64" r="2.2" fill="#2563EB"/><circle cx="62" cy="57" r="2.2" fill="#2563EB"/><circle cx="76" cy="50" r="2.2" fill="#2563EB"/>'
        '<circle cx="92" cy="40" r="2.4" fill="#2563EB"/><circle cx="108" cy="28" r="2.6" fill="#0F766E"/><circle cx="122" cy="18" r="2.8" fill="#DC2626"/>'
    ),
}


CHART_SPECS: List[ChartSpec] = [
    # ==================== I. BASIC PLOTS (10) ====================
    ChartSpec(
        id="grouped_bar",
        category="basic",
        subcategory_zh="比较与组成",
        subcategory_en="Comparison & Composition",
        name_zh="分组柱状图",
        name_en="Grouped Bar Plot",
        desc_zh="展示多基因/多分组均值、SD/SE 误差棒及组间显著性星号。",
        desc_en="Grouped means with SD/SE error bars and optional significance brackets.",
        roles=(
            ColumnRole("x", "X 轴分类 (如基因/处理)", "X Category", "categorical", True, ("gene", "species", "category", "sample", "trait")),
            ColumnRole("y", "Y 轴数值 (如表达量)", "Y Value", "numeric", True, ("tpm", "value", "expr", "count", "mean", "height")),
            ColumnRole("group", "分组列 (可选)", "Group / Hue (Optional)", "categorical", False, ("condition", "group", "treatment", "family", "subfamily")),
        ),
        options=(
            OptionSpec("err_type", "误差棒类型", "Error Bar", "select", "sd", (("sd", "Mean ± SD"), ("se", "Mean ± SE"), ("none", "None"))),
            OptionSpec("show_points", "叠加散点", "Show Data Points", "checkbox", True),
            OptionSpec("show_sig", "组间显著性检验", "Pairwise Significance", "checkbox", True),
        ),
        compatible_job_files=("physicochemical_table.tsv",),
        tags=("bar", "error bar", "柱状图", "qPCR", "比较"),
        thumbnail_svg=THUMBNAILS["grouped_bar"],
    ),
    ChartSpec(
        id="stacked_bar",
        category="basic",
        subcategory_zh="比较与组成",
        subcategory_en="Comparison & Composition",
        name_zh="堆叠柱状 / 百分比图",
        name_en="Stacked / Percent Bar",
        desc_zh="对比多物种基因家族亚类数量或 100% 构成比例。",
        desc_en="Compare absolute counts or 100% stacked composition across groups.",
        roles=(
            ColumnRole("x", "X 轴分类 (如物种/样本)", "X Category", "categorical", True, ("species", "sample", "group", "chrom")),
            ColumnRole("stack", "堆叠子类别", "Stack Subgroup", "categorical", True, ("subfamily", "category", "type", "ontology", "class")),
            ColumnRole("y", "数值列", "Value", "numeric", True, ("count", "value", "num", "pct", "ratio")),
        ),
        options=(
            OptionSpec("normalize", "归一化为 100% 比例", "100% Stacked Percent", "checkbox", False),
            OptionSpec("horizontal", "横向条形布局", "Horizontal Bars", "checkbox", False),
            OptionSpec("show_labels", "显示区块数值", "Show Segment Labels", "checkbox", True),
        ),
        tags=("stacked", "percent", "堆叠图", "比例", "亚家族"),
        thumbnail_svg=THUMBNAILS["stacked_bar"],
    ),
    ChartSpec(
        id="pie_donut",
        category="basic",
        subcategory_zh="比较与组成",
        subcategory_en="Comparison & Composition",
        name_zh="饼图 / 圆环图",
        name_en="Pie / Donut Chart",
        desc_zh="展示基因复制类型、功能分类或变异注释占比。",
        desc_en="Display proportional shares with donut style and center totals.",
        roles=(
            ColumnRole("label", "分类名称列", "Category Label", "categorical", True, ("category", "type", "duplication", "ontology", "name")),
            ColumnRole("value", "数量 / 权重列", "Value / Count", "numeric", True, ("count", "value", "num", "pct")),
        ),
        options=(
            OptionSpec("donut", "圆环图样式 (Donut)", "Donut Style", "checkbox", True),
            OptionSpec("show_count", "标签附带绝对数值", "Show Absolute Counts", "checkbox", True),
        ),
        tags=("pie", "donut", "饼图", "圆环图", "占比"),
        thumbnail_svg=THUMBNAILS["pie_donut"],
    ),
    ChartSpec(
        id="radar_chart",
        category="basic",
        subcategory_zh="比较与组成",
        subcategory_en="Comparison & Composition",
        name_zh="多维雷达图",
        name_en="Radar / Spider Chart",
        desc_zh="对比不同株系/品系在多项逆境或农艺性状上的综合表现。",
        desc_en="Compare multi-trait plant phenotypes or stress indices across lines.",
        roles=(
            ColumnRole("axis", "雷达维度列 (性状/指标)", "Axis / Trait Column", "categorical", True, ("trait", "axis", "metric", "pathway", "term")),
            ColumnRole("series", "数值对比系列 (多选列)", "Series Columns (Numeric)", "multi_numeric", True, ()),
        ),
        options=(
            OptionSpec("fill_alpha", "填充透明度", "Fill Opacity", "number", 0.22, min_val=0.0, max_val=0.6, step=0.05),
            OptionSpec("normalize_max", "按各指标最大值归一化", "Normalize Each Axis (0-1)", "checkbox", False),
        ),
        tags=("radar", "spider", "雷达图", "农艺性状", "表型"),
        thumbnail_svg=THUMBNAILS["radar_chart"],
    ),
    ChartSpec(
        id="hist_kde",
        category="basic",
        subcategory_zh="统计分布",
        subcategory_en="Distributions",
        name_zh="直方图 + 核密度曲线",
        name_en="Histogram & KDE",
        desc_zh="查看蛋白分子量、pI、基因长度或表达分布及核密度估计。",
        desc_en="Distribution histogram overlaid with smooth Gaussian KDE curve.",
        roles=(
            ColumnRole("value", "数值分布列", "Numeric Value", "numeric", True, ("mw", "pi", "length", "tpm", "lfc", "ks", "value")),
            ColumnRole("group", "分组对比列 (可选)", "Group (Optional)", "categorical", False, ("family", "group", "species", "condition")),
        ),
        options=(
            OptionSpec("bins", "直方柱数量 (Bins)", "Histogram Bins", "number", 20, min_val=5, max_val=80, step=1),
            OptionSpec("show_kde", "叠加平滑 KDE 曲线", "Overlay KDE Curve", "checkbox", True),
            OptionSpec("show_median", "标注中位数虚线", "Show Median Line", "checkbox", True),
        ),
        compatible_job_files=("physicochemical_table.tsv", "deg_results.tsv", "kaks_pairs.tsv"),
        tags=("histogram", "kde", "density", "直方图", "密度图"),
        thumbnail_svg=THUMBNAILS["hist_kde"],
    ),
    ChartSpec(
        id="box_jitter",
        category="basic",
        subcategory_zh="统计分布",
        subcategory_en="Distributions",
        name_zh="箱线图 + 抖动散点",
        name_en="Box Plot + Jitter",
        desc_zh="多组数据箱线分布，叠加真实样本点及自动非参/t 检验显著性括号。",
        desc_en="Box plot with jittered observations and automated significance brackets.",
        roles=(
            ColumnRole("x", "分组列", "Group Column", "categorical", True, ("group", "condition", "family", "species", "treatment")),
            ColumnRole("y", "数值列", "Value Column", "numeric", True, ("tpm", "expr", "value", "mw", "pi", "gravy", "ka_ks")),
        ),
        options=(
            OptionSpec("stat_test", "组间统计检验", "Statistical Test", "select", "mannwhitney", (("mannwhitney", "Mann-Whitney U"), ("ttest", "Welch t-test"), ("none", "None"))),
            OptionSpec("show_points", "显示抖动散点", "Show Jitter Points", "checkbox", True),
        ),
        compatible_job_files=("physicochemical_table.tsv", "kaks_pairs.tsv"),
        tags=("box", "boxplot", "箱线图", "显著性"),
        thumbnail_svg=THUMBNAILS["box_jitter"],
    ),
    ChartSpec(
        id="violin_box",
        category="basic",
        subcategory_zh="统计分布",
        subcategory_en="Distributions",
        name_zh="小提琴图 + 内嵌箱线",
        name_en="Violin + Inner Box",
        desc_zh="直观展现各组密度形态、四分位距与中位数。",
        desc_en="Kernel density violins with embedded interquartile box and median.",
        roles=(
            ColumnRole("x", "分组列", "Group Column", "categorical", True, ("group", "condition", "family", "species")),
            ColumnRole("y", "数值列", "Value Column", "numeric", True, ("tpm", "expr", "value", "mw", "pi", "ka_ks")),
        ),
        options=(
            OptionSpec("stat_test", "组间统计检验", "Statistical Test", "select", "mannwhitney", (("mannwhitney", "Mann-Whitney U"), ("ttest", "Welch t-test"), ("none", "None"))),
            OptionSpec("show_inner_box", "内嵌迷你箱线图", "Embedded Box Plot", "checkbox", True),
        ),
        compatible_job_files=("physicochemical_table.tsv", "kaks_pairs.tsv"),
        tags=("violin", "小提琴图", "分布"),
        thumbnail_svg=THUMBNAILS["violin_box"],
    ),
    ChartSpec(
        id="raincloud",
        category="basic",
        subcategory_zh="统计分布",
        subcategory_en="Distributions",
        name_zh="云雨图 (Raincloud)",
        name_en="Raincloud Plot",
        desc_zh="顶刊高频三合一分布图：半小提琴密度（云）+ 箱线 + 原始散点（雨）。",
        desc_en="Publication-grade half-violin density, compact box, and jittered raw points.",
        roles=(
            ColumnRole("x", "分组列", "Group Column", "categorical", True, ("group", "condition", "family", "species")),
            ColumnRole("y", "数值列", "Value Column", "numeric", True, ("tpm", "expr", "value", "mw", "pi", "ka_ks")),
        ),
        options=(
            OptionSpec("orientation", "排布方向", "Orientation", "select", "horizontal", (("horizontal", "Horizontal (Classic)"), ("vertical", "Vertical"))),
        ),
        compatible_job_files=("physicochemical_table.tsv", "kaks_pairs.tsv"),
        tags=("raincloud", "云雨图", "分布", "顶刊"),
        thumbnail_svg=THUMBNAILS["raincloud"],
    ),
    ChartSpec(
        id="scatter_reg",
        category="basic",
        subcategory_zh="关系与趋势",
        subcategory_en="Relationships & Trends",
        name_zh="散点回归图",
        name_en="Scatter + Regression",
        desc_zh="双变量相关性散点图，自动计算 Pearson r / Spearman ρ / R² / P 值与置信带。",
        desc_en="Bivariate scatter with OLS regression line, 95% CI ribbon, r/R2/P stats.",
        roles=(
            ColumnRole("x", "X 轴数值", "X Value", "numeric", True, ("ks", "x", "control", "length", "mw")),
            ColumnRole("y", "Y 轴数值", "Y Value", "numeric", True, ("ka", "y", "treatment", "pi", "gravy")),
            ColumnRole("group", "分组着色列 (可选)", "Group Color (Optional)", "categorical", False, ("family", "group", "duplication", "selection")),
            ColumnRole("label", "点标签列 (可选)", "Point Label (Optional)", "any", False, ("gene", "pair", "sample", "name")),
        ),
        options=(
            OptionSpec("show_reg", "显示线性回归与 95% 置信带", "Regression Line & 95% CI", "checkbox", True),
            OptionSpec("show_identity", "显示 y = x 参考对角线", "Show y = x Reference", "checkbox", False),
        ),
        compatible_job_files=("kaks_pairs.tsv", "physicochemical_table.tsv", "deg_results.tsv"),
        tags=("scatter", "regression", "散点图", "回归", "相关性", "Ka/Ks"),
        thumbnail_svg=THUMBNAILS["scatter_reg"],
    ),
    ChartSpec(
        id="line_area",
        category="basic",
        subcategory_zh="关系与趋势",
        subcategory_en="Relationships & Trends",
        name_zh="折线 / 面积趋势图",
        name_en="Line / Area Trend",
        desc_zh="多基因时间序列转录表达或植物生理动态曲线（带 SD/SE 阴影误差带）。",
        desc_en="Time-series or gradient trend lines with shaded SD/SE ribbon.",
        roles=(
            ColumnRole("x", "X 轴顺序 / 时间列", "X Axis / Time", "any", True, ("time", "day", "hour", "stage", "x")),
            ColumnRole("y", "Y 轴数值", "Y Value", "numeric", True, ("expr", "tpm", "value", "mean", "height")),
            ColumnRole("group", "曲线分组 (如基因名)", "Series / Gene (Optional)", "categorical", False, ("gene", "group", "condition", "line")),
        ),
        options=(
            OptionSpec("area_fill", "填充半透明误差/面积带", "Shaded Ribbon / Area", "checkbox", True),
            OptionSpec("markers", "显示数据节点标记", "Show Markers", "checkbox", True),
        ),
        tags=("line", "area", "time series", "折线图", "时间序列"),
        thumbnail_svg=THUMBNAILS["line_area"],
    ),

    # ==================== II. ADVANCED PLOTS (7) ====================
    ChartSpec(
        id="pca_score",
        category="advanced",
        subcategory_zh="降维排序",
        subcategory_en="Ordination",
        name_zh="PCA 主成分散点图",
        name_en="PCA Score Plot",
        desc_zh="由样本×特征矩阵自动标准化执行 PCA，输出 PC1/PC2 方差贡献率与 95% 置信椭圆。",
        desc_en="Principal component ordination with variance explained and 95% group ellipses.",
        roles=(
            ColumnRole("sample", "样本 ID 列", "Sample ID", "categorical", True, ("sample", "id", "name")),
            ColumnRole("group", "样本分组列 (可选)", "Group (Optional)", "categorical", False, ("group", "condition", "treatment", "stage")),
            ColumnRole("features", "数值特征矩阵列 (多选)", "Feature Columns (Numeric)", "multi_numeric", True, ()),
        ),
        options=(
            OptionSpec("scale", "特征 Z-score 标准化", "Standardize Features", "checkbox", True),
            OptionSpec("ellipse", "绘制分组 95% 概率椭圆 (χ²₂)", "95% Data Ellipses (χ²₂)", "checkbox", True),
            OptionSpec("show_labels", "显示样本名称标签", "Label Sample Points", "checkbox", True),
        ),
        tags=("pca", "ordination", "主成分", "降维"),
        thumbnail_svg=THUMBNAILS["pca_score"],
    ),
    ChartSpec(
        id="pcoa_plot",
        category="advanced",
        subcategory_zh="降维排序",
        subcategory_en="Ordination",
        name_zh="PCoA 主坐标分析图",
        name_en="PCoA Ordination Plot",
        desc_zh="支持 Bray–Curtis / 欧氏 / 相关性距离的 PCoA 降维排序与分组椭圆。",
        desc_en="Principal Coordinates Analysis from Bray-Curtis, Euclidean, or correlation distances.",
        roles=(
            ColumnRole("sample", "样本 ID 列", "Sample ID", "categorical", True, ("sample", "id", "name")),
            ColumnRole("group", "样本分组列 (可选)", "Group (Optional)", "categorical", False, ("group", "condition", "treatment")),
            ColumnRole("features", "数值特征矩阵列 (多选)", "Feature Columns (Numeric)", "multi_numeric", True, ()),
        ),
        options=(
            OptionSpec("metric", "距离算法", "Distance Metric", "select", "braycurtis", (("braycurtis", "Bray-Curtis"), ("euclidean", "Euclidean"), ("correlation", "Correlation (1-r)"))),
            OptionSpec("ellipse", "绘制分组 95% 概率椭圆 (χ²₂)", "95% Data Ellipses (χ²₂)", "checkbox", True),
            OptionSpec("show_labels", "显示样本名称", "Label Samples", "checkbox", True),
        ),
        tags=("pcoa", "nmds", "distance", "主坐标", "微生物组", "转录组"),
        thumbnail_svg=THUMBNAILS["pcoa_plot"],
    ),
    ChartSpec(
        id="corr_heatmap",
        category="advanced",
        subcategory_zh="矩阵与聚类",
        subcategory_en="Matrices & Clustering",
        name_zh="相关性热图 (含显著性)",
        name_en="Correlation Heatmap",
        desc_zh="计算多基因/多生理指标间 Pearson 或 Spearman 相关系数矩阵并标注 * / ** / ***。",
        desc_en="Pairwise Pearson/Spearman correlation matrix with significance stars.",
        roles=(
            ColumnRole("features", "待计算相关性的数值列 (≥3列)", "Numeric Variables (≥3)", "multi_numeric", True, ()),
        ),
        options=(
            OptionSpec("method", "相关性算法", "Method", "select", "pearson", (("pearson", "Pearson r"), ("spearman", "Spearman rho"))),
            OptionSpec("triangle", "显示区域", "Matrix Layout", "select", "full", (("full", "Full Matrix"), ("lower", "Lower Triangle"), ("upper", "Upper Triangle"))),
            OptionSpec("show_stars", "标注显著性星号", "Show Significance Stars", "checkbox", True),
            OptionSpec("show_values", "格子内显示相关系数", "Show r Values", "checkbox", True),
        ),
        compatible_job_files=("tpm_matrix.tsv", "cis_elements_summary.tsv"),
        tags=("correlation", "corrplot", "相关性热图", "显著性"),
        thumbnail_svg=THUMBNAILS["corr_heatmap"],
    ),
    ChartSpec(
        id="cluster_heatmap",
        category="advanced",
        subcategory_zh="矩阵与聚类",
        subcategory_en="Matrices & Clustering",
        name_zh="双向层次聚类热图",
        name_en="Clustered Heatmap",
        desc_zh="SciPy 层次聚类树严格对齐热图，内置「表达量 Z-score」与「基因拷贝数原值」双预设。",
        desc_en="Dual-dendrogram hierarchical clustered heatmap for expression Z-scores or copy counts.",
        roles=(
            ColumnRole("row_id", "行名称列 (如基因 ID)", "Row Label (e.g. Gene ID)", "any", True, ("gene", "id", "family", "name")),
            ColumnRole("values", "数值矩阵列 (多选)", "Matrix Columns (Numeric)", "multi_numeric", True, ()),
        ),
        options=(
            OptionSpec("preset", "数据标准化预设", "Scaling Preset", "select", "row_zscore", (("row_zscore", "RNA-seq Row Z-score"), ("log2_zscore", "log2(x+1) + Row Z-score"), ("raw_counts", "Raw Counts / Copy Number"))),
            OptionSpec("cluster_rows", "对行层次聚类", "Cluster Rows", "checkbox", True),
            OptionSpec("cluster_cols", "对列层次聚类", "Cluster Columns", "checkbox", True),
            OptionSpec("show_numbers", "格内显示数值 (≤25行)", "Annotate Cell Values", "checkbox", False),
        ),
        compatible_job_files=("tpm_matrix.tsv", "counts_matrix.tsv", "cis_elements_summary.tsv"),
        tags=("heatmap", "cluster", "dendrogram", "聚类热图", "表达热图"),
        thumbnail_svg=THUMBNAILS["cluster_heatmap"],
    ),
    ChartSpec(
        id="venn_petal",
        category="advanced",
        subcategory_zh="集合与流向",
        subcategory_en="Sets & Flows",
        name_zh="韦恩图 / 花瓣图",
        name_en="Venn / Petal Diagram",
        desc_zh="每列一个基因集：2–4 集合自动绘制精确计数韦恩图，5 集合及以上自动切花瓣图。",
        desc_en="Exact-count 2–4 set Venn diagram, automatically switching to Petal diagram for 5+ sets.",
        roles=(
            ColumnRole("sets", "集合成员列 (每列为一组基因 ID)", "Set Columns (2+ columns)", "multi_any", True, ()),
        ),
        options=(
            OptionSpec("force_petal", "强制使用花瓣图样式", "Force Petal Style", "checkbox", False),
        ),
        tags=("venn", "petal", "韦恩图", "花瓣图", "交集"),
        thumbnail_svg=THUMBNAILS["venn_petal"],
    ),
    ChartSpec(
        id="upset_plot",
        category="advanced",
        subcategory_zh="集合与流向",
        subcategory_en="Sets & Flows",
        name_zh="UpSet 多集合交集图",
        name_en="UpSet Intersection Plot",
        desc_zh="突破传统韦恩图 4 集合上限，精确展示 3–8 组差异基因的所有高阶交集。",
        desc_en="Exact multi-set intersection bars and dot matrix scaling cleanly beyond 4 sets.",
        roles=(
            ColumnRole("sets", "集合成员列 (每列为一组基因 ID)", "Set Columns (2–8 columns)", "multi_any", True, ()),
        ),
        options=(
            OptionSpec("max_intersections", "最多展示交集数", "Max Intersections", "number", 15, min_val=5, max_val=30, step=1),
            OptionSpec("min_size", "最小交集元素数", "Min Intersection Size", "number", 1, min_val=1, max_val=500, step=1),
        ),
        tags=("upset", "intersection", "多集合交集", "UpSet图"),
        thumbnail_svg=THUMBNAILS["upset_plot"],
    ),
    ChartSpec(
        id="sankey_alluvial",
        category="advanced",
        subcategory_zh="集合与流向",
        subcategory_en="Sets & Flows",
        name_zh="桑基图 / 冲击图",
        name_en="Sankey / Alluvial Flow",
        desc_zh="用平滑贝塞尔流带展示「转录因子家族 → 表达变化 → 富集通路」等多级对应流向。",
        desc_en="Smooth Bezier flow ribbons mapping multi-level biological transitions (e.g., TF → DEG → GO).",
        roles=(
            ColumnRole("source", "起点节点列 (Source)", "Source Column", "categorical", True, ("source", "from", "family", "tf")),
            ColumnRole("target", "终点节点列 (Target)", "Target Column", "categorical", True, ("target", "to", "pathway", "term", "status")),
            ColumnRole("value", "流量权重列 (Value)", "Flow Weight", "numeric", True, ("value", "count", "weight", "num")),
        ),
        options=(
            OptionSpec("flow_alpha", "流带透明度", "Ribbon Opacity", "number", 0.42, min_val=0.15, max_val=0.85, step=0.05),
        ),
        tags=("sankey", "alluvial", "river", "桑基图", "冲击图", "河流图"),
        thumbnail_svg=THUMBNAILS["sankey_alluvial"],
    ),

    # ==================== III. PLANT & OMICS PLOTS (7) ====================
    ChartSpec(
        id="volcano_plot",
        category="omics",
        subcategory_zh="转录组差异表达",
        subcategory_en="Differential Expression",
        name_zh="出版级火山图",
        name_en="Volcano Plot",
        desc_zh="自动划分上调/下调/不显著基因并统计数量，支持输入固定高亮基因及标签防重叠。",
        desc_en="Publication volcano plot with Up/Down counts, thresholds, and collision-free gene labels.",
        roles=(
            ColumnRole("gene", "基因 ID 列", "Gene ID", "any", True, ("gene_id", "gene", "symbol", "id")),
            ColumnRole("lfc", "log2FoldChange 列", "log2FoldChange", "numeric", True, ("log2foldchange", "log2fc", "logfc", "lfc")),
            ColumnRole("padj", "校正 P 值 (padj / FDR)", "Adjusted P-value (FDR)", "numeric", True, ("padj", "fdr", "qvalue", "adj.p", "adj_p", "p_adj")),
        ),
        options=(
            OptionSpec("p_scale", "显著性口径", "Significance Scale", "select", "padj", (("padj", "Adjusted P / FDR (padj)"), ("raw_p", "Raw P-value (Unadjusted)"))),
            OptionSpec("lfc_cut", "|log2FC| 阈值", "|log2FC| Cutoff", "number", 1.0, min_val=0.0, max_val=10.0, step=0.1),
            OptionSpec("padj_cut", "显著性阈值 (FDR / P)", "Significance Cutoff", "number", 0.05, min_val=1e-6, max_val=0.5, step=0.01),
            OptionSpec("top_n", "自动标注 Top 基因数", "Auto-label Top N", "number", 10, min_val=0, max_val=30, step=1),
            OptionSpec("pin_genes", "强制高亮标注基因 (逗号分隔)", "Pin Gene IDs (comma-sep)", "text", ""),
        ),
        compatible_job_files=("deg_results.tsv",),
        tags=("volcano", "deg", "rna-seq", "火山图", "差异表达"),
        thumbnail_svg=THUMBNAILS["volcano_plot"],
    ),
    ChartSpec(
        id="ma_plot",
        category="omics",
        subcategory_zh="转录组差异表达",
        subcategory_en="Differential Expression",
        name_zh="MA 差异表达图",
        name_en="MA Plot",
        desc_zh="展示平均表达丰度 log10(baseMean+1) 与表达倍数 log2FC 关系，核查低表达偏差。",
        desc_en="Mean expression vs. log2 fold-change plot for expression-bias QC and DEG inspection.",
        roles=(
            ColumnRole("gene", "基因 ID 列", "Gene ID", "any", True, ("gene_id", "gene", "symbol", "id")),
            ColumnRole("mean_expr", "平均表达量列 (baseMean)", "Mean Expression", "numeric", True, ("basemean", "mean", "aveexpr", "cpm", "tpm")),
            ColumnRole("lfc", "log2FoldChange 列", "log2FoldChange", "numeric", True, ("log2foldchange", "log2fc", "logfc")),
            ColumnRole("padj", "校正 P 值列 (padj / FDR)", "Adjusted P-value (FDR)", "numeric", True, ("padj", "fdr", "qvalue", "adj.p", "adj_p", "p_adj")),
        ),
        options=(
            OptionSpec("p_scale", "显著性口径", "Significance Scale", "select", "padj", (("padj", "Adjusted P / FDR (padj)"), ("raw_p", "Raw P-value (Unadjusted)"))),
            OptionSpec("lfc_cut", "|log2FC| 阈值", "|log2FC| Cutoff", "number", 1.0, min_val=0.0, max_val=10.0, step=0.1),
            OptionSpec("padj_cut", "显著性阈值 (FDR / P)", "Significance Cutoff", "number", 0.05, min_val=1e-6, max_val=0.5, step=0.01),
            OptionSpec("top_n", "标注 Top 基因数", "Label Top N", "number", 8, min_val=0, max_val=25, step=1),
        ),
        compatible_job_files=("deg_results.tsv",),
        tags=("ma", "deg", "rna-seq", "MA图"),
        thumbnail_svg=THUMBNAILS["ma_plot"],
    ),
    ChartSpec(
        id="enrich_bubble",
        category="omics",
        subcategory_zh="功能富集",
        subcategory_en="Functional Enrichment",
        name_zh="GO / KEGG 富集气泡与条形图",
        name_en="GO / KEGG Enrichment Plot",
        desc_zh="支持气泡图与条形图一键切换，将富集因子、基因数、-log10(padj) 与本体分类同图展现。",
        desc_en="Toggleable bubble or bar enrichment chart mapping RichFactor, Count, and -log10(padj).",
        roles=(
            ColumnRole("term", "通路 / GO 条目名", "Term / Pathway Name", "categorical", True, ("term_name", "description", "pathway", "term", "name")),
            ColumnRole("ratio", "富集因子 / GeneRatio", "Rich Factor / Ratio", "numeric", True, ("rich_factor", "generatio", "ratio", "fold")),
            ColumnRole("count", "富集基因数 (Count)", "Gene Count", "numeric", True, ("count", "hits", "num", "size")),
            ColumnRole("padj", "校正 P 值 (padj / FDR)", "Adjusted P-value (FDR)", "numeric", True, ("padj", "fdr", "qvalue", "adj.p", "adj_p", "p_adj")),
            ColumnRole("ontology", "本体分类列 (可选: BP/CC/MF/KEGG)", "Ontology (Optional)", "categorical", False, ("ontology", "category", "source", "class")),
        ),
        options=(
            OptionSpec("p_scale", "显著性口径", "Significance Scale", "select", "padj", (("padj", "Adjusted P / FDR (padj)"), ("raw_p", "Raw P-value (Unadjusted)"))),
            OptionSpec("style", "展示形式", "Chart Style", "select", "bubble", (("bubble", "Bubble / Dot Plot"), ("bar", "Horizontal Bar Plot"))),
            OptionSpec("top_n", "展示最显著前 N 条", "Top N Terms", "number", 15, min_val=3, max_val=40, step=1),
        ),
        compatible_job_files=("enrichment_results.tsv",),
        tags=("go", "kegg", "enrichment", "bubble", "富集气泡图", "通路"),
        thumbnail_svg=THUMBNAILS["enrich_bubble"],
    ),
    ChartSpec(
        id="chrom_map",
        category="omics",
        subcategory_zh="基因家族与基因组",
        subcategory_en="Gene Family & Genomics",
        name_zh="染色体基因物理定位图",
        name_en="Chromosome Location Map",
        desc_zh="绘制圆角染色体骨架、Mb 标尺、右侧防重叠基因标注与串联重复簇高亮。",
        desc_en="Rounded chromosome ideograms with physical Mb scale and collision-free gene labels.",
        roles=(
            ColumnRole("gene", "基因名称列", "Gene Name", "any", True, ("family_name", "gene_id", "gene", "name")),
            ColumnRole("chrom", "染色体名称列", "Chromosome", "categorical", True, ("chrom", "chr", "chromosome", "scaffold")),
            ColumnRole("start", "起始位置 (bp)", "Start Coordinate (bp)", "numeric", True, ("start", "pos", "bp")),
            ColumnRole("chrom_len", "染色体总长 (bp, 可选)", "Chrom Length in bp (Optional)", "numeric", False, ("chrom_len", "chr_len", "chrom_length", "chr_length", "contig_len", "chromosome_length")),
            ColumnRole("group", "高亮分组列 (可选)", "Highlight Group (Optional)", "categorical", False, ("group", "duplication", "subfamily", "type")),
        ),
        options=(
            OptionSpec("max_chroms", "最多展示染色体条数", "Max Chromosomes", "number", 20, min_val=1, max_val=40, step=1),
        ),
        compatible_job_files=("family_members.tsv", "physicochemical_table.tsv"),
        tags=("chromosome", "ideogram", "gene family", "染色体定位图"),
        thumbnail_svg=THUMBNAILS["chrom_map"],
    ),
    ChartSpec(
        id="gene_structure_track",
        category="omics",
        subcategory_zh="基因家族与基因组",
        subcategory_en="Gene Family & Genomics",
        name_zh="基因外显子–内含子 / Motif 轨道图",
        name_en="Exon-Intron / Motif Track",
        desc_zh="上传坐标表（gene_id, feature, start, end），一键绘制基因 UTR/CDS 结构或蛋白 Motif/结构域轨道。",
        desc_en="Render aligned exon-intron (UTR/CDS) gene architecture or protein motif/domain tracks.",
        roles=(
            ColumnRole("gene", "基因 / 蛋白 ID 列", "Gene / Protein ID", "categorical", True, ("gene_id", "family_name", "gene", "protein", "id")),
            ColumnRole("feature", "特征类型列 (CDS/UTR/Motif)", "Feature Type", "categorical", True, ("feature", "type", "motif", "domain", "kind")),
            ColumnRole("start", "起始坐标", "Start Position", "numeric", True, ("start", "begin", "from")),
            ColumnRole("end", "终止坐标", "End Position", "numeric", True, ("end", "stop", "to")),
        ),
        options=(
            OptionSpec("max_genes", "最多展示基因数", "Max Genes", "number", 30, min_val=2, max_val=80, step=1),
            OptionSpec("unit_label", "横轴坐标单位", "Coordinate Unit", "text", "bp / aa"),
        ),
        tags=("exon", "intron", "motif", "domain", "基因结构图", "基序图"),
        thumbnail_svg=THUMBNAILS["gene_structure_track"],
    ),
    ChartSpec(
        id="gwas_manhattan",
        category="omics",
        subcategory_zh="遗传与关联分析",
        subcategory_en="Association Genetics",
        name_zh="GWAS 曼哈顿图",
        name_en="GWAS Manhattan Plot",
        desc_zh="跨染色体展示全基因组 SNP -log10(P) 信号峰，附带显著阈值线与候选位点标注。",
        desc_en="Genome-wide SNP -log10(P) Manhattan plot with significance lines and peak locus labels.",
        roles=(
            ColumnRole("snp", "SNP / 标记 ID 列", "SNP / Marker ID", "any", True, ("snp", "marker", "rs", "id", "variant")),
            ColumnRole("chrom", "染色体列 (CHR)", "Chromosome", "categorical", True, ("chr", "chrom", "chromosome")),
            ColumnRole("pos", "物理位置列 (BP)", "Position (BP)", "numeric", True, ("bp", "pos", "position", "start")),
            ColumnRole("pval", "关联 P 值列 (P)", "P-value", "numeric", True, ("p", "pval", "pvalue", "p_value")),
        ),
        options=(
            OptionSpec("sig_thresh", "严格显著阈值 (-log10 P)", "Genome-wide Line (-log10 P)", "number", 6.0, min_val=2.0, max_val=15.0, step=0.5),
            OptionSpec("sug_thresh", "建议阈值 (-log10 P)", "Suggestive Line (-log10 P)", "number", 4.5, min_val=1.5, max_val=12.0, step=0.5),
            OptionSpec("top_n", "标注最显著峰值数", "Label Top Peaks", "number", 6, min_val=0, max_val=20, step=1),
        ),
        tags=("gwas", "manhattan", "snp", "qtl", "曼哈顿图"),
        thumbnail_svg=THUMBNAILS["gwas_manhattan"],
    ),
    ChartSpec(
        id="gwas_qq",
        category="omics",
        subcategory_zh="遗传与关联分析",
        subcategory_en="Association Genetics",
        name_zh="GWAS Q–Q 图 (含 λ 膨胀因子)",
        name_en="GWAS Q–Q Plot",
        desc_zh="评估 GWAS 模型群体结构控制效果，绘制 95% Beta 置信阴影带并自动计算 λ_GC。",
        desc_en="Expected vs. observed -log10(P) Q-Q plot with 95% confidence band and genomic inflation lambda.",
        roles=(
            ColumnRole("pval", "关联 P 值列 (P)", "P-value", "numeric", True, ("p", "pval", "pvalue", "p_value")),
        ),
        options=(
            OptionSpec("show_ci", "绘制 95% 置信阴影带", "Show 95% CI Band", "checkbox", True),
        ),
        tags=("gwas", "qq", "lambda", "QQ图", "群体结构"),
        thumbnail_svg=THUMBNAILS["gwas_qq"],
    ),
]

CHART_SPEC_MAP: Dict[str, ChartSpec] = {spec.id: spec for spec in CHART_SPECS}
