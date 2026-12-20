"""Read annotated chromosome segments without inferring homology from coordinates."""

from __future__ import annotations

import re
from collections import defaultdict
from dataclasses import dataclass

from matplotlib.colors import CSS4_COLORS

from .text import check, fields, integer, label, lines, taxon
from .wgdi import MAX_CHR, chrom


@dataclass(frozen=True, slots=True)
class Segment:
    start: int
    end: int
    group: str
    weight: int | None
    secondary: int | None = None


def annotations(data):
    names = {}
    if data:
        for i, raw in lines(data):
            r = fields(raw)
            if not names and r[:2] in (["id", "label"], ["species", "label"]):
                continue
            check(len(r) == 2 and r[0] not in names, f"物种表 L{i} 需要唯一 ID 和显示名 / Expected id, label.")
            names[taxon(r[0])] = label(r[1])
        check(len(set(names.values())) == len(names), "物种显示名重复 / Ambiguous species labels.")
    return names


def parse_tracks(tracks, get):
    segments = {}
    units = {}
    groups = {}
    n_total = 0
    for track in tracks:
        single = taxon(track.species) if track.species else ""
        n = 0
        for line, raw in lines(get(track.file)):
            cols = fields(raw)
            if not n and cols[0].lower() in ("chr", "species", "chromosome") and "start" in cols:
                continue
            ctx = f"Karyotype L{line}"
            if single:
                name = single
            else:
                name = taxon(cols.pop(0))
            check(len(cols) in (4, 5, 6), f"{ctx} 需要 chr, start, end, group[, class[, order]] / Check columns.")
            check(
                units.setdefault(name, track.unit) == track.unit,
                f"{ctx} 同一物种坐标类型混用 / Mixed coordinate units.",
            )
            n += 1
            n_total += 1
            check(n_total <= 24000, "核型片段过多 / Maximum 24,000 segments.")
            chromosome = chrom(cols[0])
            start = integer(cols[1], ctx, 0)
            end = integer(cols[2], ctx, max(start, 1))
            group = label(cols[3], 40)
            weight = integer(cols[4], ctx) if len(cols) >= 5 else None
            secondary = integer(cols[5], ctx) if len(cols) == 6 else None
            if group not in groups:
                color = CSS4_COLORS.get(group.lower())
                if re.fullmatch("#[0-9a-fA-F]{6}", group):
                    color = group
                groups[group] = color
            target = segments.setdefault(name, defaultdict(list))
            target[chromosome].append(Segment(start, end, group, weight, secondary))
            check(len(target) <= MAX_CHR, f"{ctx} 过多染色体 / Too many chromosomes.")
        check(n, "核型文件为空 / Empty karyotype.")
    check(len(groups) <= 64, "核型类别过多 / At most 64 groups.")
    for name, chrs in segments.items():
        for chromosome, runs in chrs.items():
            runs.sort(key=lambda r: r.start)
            for prev, cur in zip(runs, runs[1:]):
                check(
                    prev.end < cur.start,
                    f"{name} {chromosome} 第 {cur.start} 位核型片段重叠 / Overlapping inclusive segments.",
                )
    return segments, units, groups
