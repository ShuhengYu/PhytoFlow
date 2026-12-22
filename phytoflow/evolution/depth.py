"""Reference-wise block coverage. Count distinct partner chromosomes, never genome copies."""

from __future__ import annotations

from collections import Counter, defaultdict

from .scene import INK, MUTED, PALETTES, Scene, fit, tint
from .text import check


def coverage(size, spans, *, identities=False):
    """Inclusive integer intervals. Overlaps on the same partner chromosome count once."""
    changes = defaultdict(Counter)
    for left, right, c in spans:
        start, end = sorted((left, right))
        check(1 <= start <= end <= size, "覆盖范围超出参考坐标 / Block outside reference.")
        changes[start][c] += 1
        changes[end + 1][c] -= 1
    active, start = Counter(), 1
    for pos in sorted(set(changes) | {size + 1}):
        if pos > start:
            yield start, pos - 1, tuple(sorted(active)) if identities else len(active)
        for c, count in changes[pos].items():
            active[c] += count
            if active[c] == 0:
                del active[c]
        start = pos


def sweep(size, spans):
    yield from coverage(size, spans)


class Depth:
    def __init__(self, s, reference):
        self.reference = reference
        self.lens = {}
        declared = None
        bp = None
        self.rows = []
        comparisons = []
        for sample in s.samples.values():
            p = sample.pair
            if not p.self_pair and p.blocks and reference in (p.left, p.right):
                side = int(p.right == reference)
                lengths = p.lens[side]
                if p.declared[side]:
                    check(
                        declared is None or declared == lengths and bp == p.lengths_bp[side],
                        f"{reference} lens 不一致，需相同参考版本 / Inconsistent reference lengths.",
                    )
                    declared = lengths
                    bp = p.lengths_bp[side]
                for c, size in lengths.items():
                    self.lens[c] = max(size, self.lens.get(c, 0))
                comparisons.append((sample, side))
        if declared:
            check(self.lens == declared, "区块与参考不相容 / Observed positions conflict with reference lens.")
            self.lens = dict(declared)
        self.estimated = declared is None
        self.shared = declared is not None and any(not sm.pair.declared[side] for sm, side in comparisons)
        self.total = sum(self.lens.values())
        check(self.total and len(self.lens) <= 160, "参考不适用 / Invalid depth reference.")
        for sample, side in comparisons:
            pair = sample.pair
            partner = pair.left if side else pair.right
            spans = defaultdict(list)
            for b in sample.blocks.values():
                if side:
                    spans[b.c2].append((b.c, b.d, b.c1))
                else:
                    spans[b.c1].append((b.a, b.b, b.c2))
            intervals = []
            counts = Counter()
            for c, size in self.lens.items():
                for a, b, depth in sweep(size, spans[c]):
                    counts[depth] += b - a + 1
                    if intervals and intervals[-1][0] == c and intervals[-1][-1] == depth:
                        intervals[-1] = (c, intervals[-1][1], b, depth)
                    else:
                        intervals.append((c, a, b, depth))
            self.rows.append(
                dict(
                    name=pair.name,
                    target=partner,
                    blocks=len(sample.blocks),
                    extent="observed" if self.estimated else "lens" if pair.declared[side] else "shared",
                    counts=dict(counts),
                    intervals=intervals,
                    covered=self.total - counts[0],
                    multi=self.total - counts[0] - counts[1],
                    triple=self.total - counts[0] - counts[1] - counts[2],
                )
            )

        order = {k: i for i, k in enumerate(s.full_tip_order or s.study.taxa)}
        self.rows.sort(key=lambda r: order[r["target"]])

    def info(self):
        return dict(
            reference=self.reference,
            estimated=self.estimated,
            shared=self.shared,
            total=self.total,
            rows=[{k: v for k, v in row.items() if k != "intervals"} for row in self.rows],
        )

    def records(self):
        yield [
            "reference",
            "extent",
            "comparison",
            "target",
            "reference_chr",
            "from_order",
            "to_order",
            "distinct_partner_chromosomes",
        ]
        for row in self.rows:
            for c, a, b, level in row["intervals"]:
                yield [self.reference, row["extent"], row["name"], row["target"], c, a, b, level]


def depth_plot(s):
    d = s.depth
    h = max(510, 333 + len(d.rows) * 86)
    title = "Marker coverage by reference" if s.study.atlas else "Syntenic coverage by reference"
    fig = Scene(1280, h, title, s.study.demo)
    pal = PALETTES[s.view.palette]
    shades = ["#E6ECEF", tint(pal[0], 0.48), pal[0], pal[1], pal[3]]
    role = "Outgroup reference" if d.reference in s.out else "Reference"
    base = "observed span only" if d.estimated else "shared lens" if d.shared else "lens"
    ranks = "sampled marker ranks" if s.study.atlas else f"gene ranks ({base})"
    fig.heading(f"{role}   /   {fit(s.study.display(d.reference), 300)}   /   {d.total:,} {ranks}")
    start, end = 231, 965
    gap = min(5, 100 / len(d.lens))
    scale = (end - start - gap * (len(d.lens) - 1)) / d.total
    at = start
    origin = {}
    previous = -100
    for name, size in d.lens.items():
        width = size * scale
        origin[name] = at
        if at + width / 2 - previous > 34 and width > 16:
            fig.text(at + width / 2, 140, fit(name, max(30, width - 1), 14), 14, MUTED, True, "middle")
            previous = at + width / 2
        fig.rect(at, 157, width, 5, INK, 2)
        at += width + gap
    fig.text(35, 140, "COMPARISON", 14, MUTED, True)
    for j, name in enumerate(["≥ 1", "≥ 2", "≥ 3"]):
        fig.text(1020 + j * 90, 140, name, 15, MUTED, True, "middle")
    simplified = False
    for i, row in enumerate(d.rows):
        y = 213 + 86 * i
        name = row["name"]
        tag = fig.target("comparison", name, name)
        fig.text(36, y - 7, fit(name, 180, 16), 16, INK, True, hit=tag)
        fig.text(36, y + 15, f"{row['blocks']:,} blocks", 14, MUTED, hit=tag)
        for c, size in d.lens.items():
            fig.rect(origin[c], y - 19, size * scale, 38, shades[0], 0, tag)
        for c, a, b, level in row["intervals"]:
            if not level:
                continue
            width = (b - a + 1) * scale
            if width < 0.3 and len(row["intervals"]) > 3000:
                simplified = True
                continue
            hit = fig.target("comparison", name, f"{d.reference} · {c}:{a:,}–{b:,} · {row['target']} × {level}")
            fig.rect(origin[c] + (a - 1) * scale, y - 19, width, 38, shades[min(4, level)], 0, hit)
        for j, count in enumerate(("covered", "multi", "triple")):
            fig.text(1020 + j * 90, y, f"{row[count] / d.total:.1%}", 17, INK, True, "middle", hit=tag)
        fig.line(35, y + 43, 1245, y + 43)
    level_label = "DISTINCT PARTNER SEQUENCES" if s.study.atlas else "DISTINCT PARTNER CHROMOSOMES"
    fig.text(36, h - 104, level_label, 14, MUTED, True)
    for j, shade in enumerate(shades):
        x = 355 + 100 * j
        fig.rect(x, h - 114, 27, 19, shade, 3)
        fig.text(x + 36, h - 104, str(j) if j < 4 else "≥ 4", 16)
    fig.text(
        36,
        h - 62,
        "Coverage of marker runs. Overlapping runs on the same target sequence count once. Ploidy is not estimated."
        if s.study.atlas
        else "Coverage of block spans, not ploidy. Shared target chromosomes count once. All passing blocks, without Ks selection.",
        15,
        MUTED,
    )
    fig.text(
        36,
        h - 33,
        "Tiny bands hidden in the overview. Exact counts in the TSV."
        if simplified
        else "Percentages include uncovered ranks in the sampled reference markers."
        if s.study.atlas
        else "Percentages include uncovered reference ranks. Chromosome order follows the reference file.",
        14,
        MUTED,
    )
    return fig
