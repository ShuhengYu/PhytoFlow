"""Frozen pre-schema gallery parameters. Do not use these for new layouts."""
from __future__ import annotations

from dataclasses import dataclass
from types import MappingProxyType
from typing import Dict, List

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


@dataclass(frozen=True)
class Theme:
    ink: str
    spine: float
    grid: float
    title_extra: float
    tick_pad: float
    legend_frame: bool
    colors: tuple[str, ...]


# The first palette slot follows the selected preset. Other named palettes
# stay independent, so e.g. the colour-blind palette works with every theme.
THEMES = {
    "default": Theme("#17293B", .9, .32, 1.8, 3.5, True, tuple(JOURNAL_PALETTES["nature"])),
    "molecular_plant": Theme("#07594F", .82, .14, 1.2, 2.8, False,
                             ("#09695B", "#E39332", "#3969A1", "#AF495D", "#58A696", "#765582", "#899F3B", "#526477")),
    "plant_physiology": Theme("#243D2A", 1.05, .34, 2.2, 4.2, True,
                              ("#386A3E", "#486AA1", "#BF6045", "#9E8232", "#76568C", "#14868A", "#8DA749", "#8D5254")),
    "nar": Theme("#183962", .72, .23, .9, 2.3, False,
                 ("#205DAC", "#C74953", "#208478", "#794E92", "#DD8A30", "#3089B2", "#976030", "#535F72")),
    "nature_minimal": Theme("#202226", .70, 0, 1.1, 3.5, False,
                            ("#39739D", "#CE6341", "#40988A", "#785C9B", "#B5882C", "#AF596E", "#62A6C4", "#4B5563")),
}

LEGACY = MappingProxyType({"legacy/" + name: item for name, item in THEMES.items()})


def palette_for(name, theme):
    if name == "nature":
        return LEGACY["legacy/" + theme].colors
    return JOURNAL_PALETTES.get(name, JOURNAL_PALETTES["nature"])


def tick_size(font_size):
    return max(7.5, font_size - 1.0)
