"""Serializable chart, option and column definitions shared by the galleries."""

from __future__ import annotations

from dataclasses import dataclass

from .categories import CATEGORY_BY_ID


@dataclass(frozen=True)
class ColumnRole:
    key: str
    label_zh: str
    label_en: str
    kind: str  # "categorical" | "numeric" | "any" | "multi_numeric" | "multi_any"
    required: bool = True
    hints: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, object]:
        return {
            "key": self.key,
            "label_zh": self.label_zh,
            "label_en": self.label_en,
            "kind": self.kind,
            "required": self.required,
            "hints": list(self.hints),
        }


@dataclass(frozen=True)
class OptionSpec:
    key: str
    label_zh: str
    label_en: str
    input_type: str  # "select" | "number" | "checkbox" | "text"
    default: object
    choices: tuple[tuple[str, str], ...] = ()
    min_val: float | None = None
    max_val: float | None = None
    step: float | None = None

    def to_dict(self) -> dict[str, object]:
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
    strict_mapping: bool
    subcategory_zh: str
    subcategory_en: str
    name_zh: str
    name_en: str
    desc_zh: str
    desc_en: str
    roles: tuple[ColumnRole, ...]
    options: tuple[OptionSpec, ...] = ()
    compatible_job_files: tuple[str, ...] = ()
    tags: tuple[str, ...] = ()
    thumbnail_svg: str = ""
    guide_zh: str = ""
    guide_en: str = ""

    @property
    def category(self):
        return CATEGORY_BY_ID[self.id]

    def to_dict(self) -> dict[str, object]:
        return {
            "id": self.id,
            "category": self.category,
            "strict_mapping": self.strict_mapping,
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
            "guide_zh": self.guide_zh,
            "guide_en": self.guide_en,
        }


def _svg_wrap(inner: str) -> str:
    return (
        '<svg viewBox="0 0 160 96" xmlns="http://www.w3.org/2000/svg" class="chart-thumb-svg">'
        '<rect x="1" y="1" width="158" height="94" rx="8" fill="#FFFFFF" stroke="#E2E8F0" stroke-width="1"/>'
        f"{inner}</svg>"
    )
