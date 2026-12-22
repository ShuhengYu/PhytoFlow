"""Paint target ranks by block spans against a chosen extant reference.

Preserve ambiguity instead of resolving overlapping blocks by a winner-takes-all rule.
This is neither an ancestral reconstruction nor an assignment of subgenomes.
"""

from __future__ import annotations

import colorsys
import json
import math
from collections import Counter, defaultdict
from copy import copy
from statistics import mean

from .depth import coverage
from .landmarks import Landmarks
from .scene import INK, MUTED, PALETTES, WHITE, Scene, fit, tint
from .synteny import axis_labels, suffix
from .text import check, natural_key

MIXED = "#566574"
EMPTY = "#E1E9EC"


def segments(size, spans):
    """Join adjacent intervals only when their complete source chromosome sets agree."""
    last = None
    for left, right, sources in coverage(size, spans, identities=True):
        if last is not None and last[2] == sources:
            last = (last[0], right, sources)
        else:
            if last is not None:
                yield last
            last = (left, right, sources)
    if last is not None:
        yield last


class Projection:
    def __init__(self, s):
        self.ref = s.depth.reference

        def arranged(sizes):
            if not s.view.paint_natural:
                return sizes
            return {k: sizes[k] for k in sorted(sizes, key=natural_key)}

        self.lens = arranged(s.depth.lens)
        self.selected = ""
        self.estimated = s.depth.estimated
        self.keys = s.paint_keys
        self.named = s.view.paint_mode == "groups"
        self.reference_bands = {}
        self.chains = defaultdict(list)
        if self.named:
            guide = Landmarks(s)
            for chrom, size in self.lens.items():
                spans = [(r.start, r.end, r.group) for r in guide.tracks.get(chrom, ())]
                self.reference_bands[chrom] = list(segments(size, spans))
        else:
            self.reference_bands = {c: [(1, n, (c,))] for c, n in self.lens.items()}
        self.rows = []
        self.by_species = defaultdict(list)
        for entry in s.depth.rows:
            sample = s.samples[entry["name"]]
            pair = sample.pair
            target = entry["target"]
            # The target may be on either side of the comparison.
            first = pair.left == target
            side = 0 if first else 1
            lens = arranged(pair.lens[side])
            spans = defaultdict(list)
            qc = Counter(
                dict.fromkeys(("observed", "collisions", "unmapped", "short", "retained", "runs", "no_anchors"), 0)
            )
            for b in sample.blocks.values():
                if self.named:
                    for chain in guide.project(b, first, qc):
                        self.chains[pair.name].append(chain)
                        spans[chain["chrom"]].append((chain["start"], chain["end"], chain["group"]))
                elif first:
                    spans[b.c1].append((b.a, b.b, b.c2))
                else:
                    spans[b.c2].append((b.c, b.d, b.c1))
            bands = {}
            single = ambiguous = highlight = 0
            for c, n in lens.items():
                runs = list(segments(n, spans[c]))
                bands[c] = runs
                for left, right, sources in runs:
                    count = right - left + 1
                    if len(sources) == 1:
                        single += count
                    elif len(sources) > 1:
                        ambiguous += count
                    if self.selected in sources:
                        highlight += count
            total = sum(lens.values())
            row = dict(
                name=pair.name,
                target=target,
                lens=lens,
                bands=bands,
                total=total,
                estimated=not pair.declared[side],
                single=single,
                ambiguous=ambiguous,
                uncovered=total - single - ambiguous,
                highlight=highlight,
                blocks=len(sample.blocks),
            )
            if self.named:
                row["qc"] = dict(qc)
            self.rows.append(row)
            self.by_species[target].append(row)
        order = {k: i for i, k in enumerate(s.full_tip_order or s.study.taxa)}
        self.rows.sort(key=lambda r: order[r["target"]])
        self.junctions = None

    def select(self, s):
        """Keep expensive runs immutable across page, palette and focus changes."""
        result = copy(self)
        result.selected = key = s.view.paint_chr
        if key:
            result.rows = []
            result.by_species = defaultdict(list)
            for row in self.rows:
                n = sum(b - a + 1 for runs in row["bands"].values() for a, b, names in runs if key in names)
                item = dict(row, highlight=n)
                result.rows.append(item)
                result.by_species[item["target"]].append(item)
        if self.named:
            from .junctions import Junctions

            result.junctions = Junctions(s, result, Landmarks(s))
        return result

    def info(self):
        return dict(
            reference=self.ref,
            estimated=self.estimated,
            chromosomes=list(self.lens),
            keys=self.keys,
            named=self.named,
            junctions=self.junctions.info() if self.junctions else None,
            rows=[{k: v for k, v in row.items() if k not in ("bands", "lens")} for row in self.rows],
        )

    def records(self):
        unit = "groups" if self.named else "chromosomes"
        yield [
            "reference",
            "comparison",
            "target",
            "target_extent",
            "target_chr",
            "first_rank",
            "last_rank",
            "length",
            f"distinct_reference_{unit}",
            "status",
            f"reference_{unit}_json",
        ]
        for row in self.rows:
            for c, runs in row["bands"].items():
                for a, b, names in runs:
                    status = "uncovered" if not names else "single" if len(names) == 1 else "multiple"
                    yield [
                        self.ref,
                        row["name"],
                        row["target"],
                        "observed" if row["estimated"] else "lens",
                        c,
                        a,
                        b,
                        b - a + 1,
                        len(names),
                        status,
                        json.dumps(names, ensure_ascii=False),
                    ]

    def chain_records(self):
        yield [
            "reference",
            "comparison",
            "target",
            "block",
            "group",
            "target_chr",
            "first_rank",
            "last_rank",
            "ref_chr",
            "ref_at_first",
            "ref_at_last",
            "ref_segment_start",
            "ref_segment_end",
            "relative_orientation",
            "anchors",
            "parent_block_ks",
        ]
        for row in self.rows:
            for r in self.chains[row["name"]]:
                yield [
                    self.ref,
                    row["name"],
                    row["target"],
                    r["id"],
                    r["group"],
                    r["chrom"],
                    r["start"],
                    r["end"],
                    r["ref"],
                    r["x"],
                    r["y"],
                    r["source_start"],
                    r["source_end"],
                    "reverse" if r["reverse"] else "forward",
                    r["n"],
                    r["ks"],
                ]

    def qc_records(self):
        keys = ["observed", "collisions", "unmapped", "short", "retained", "runs", "no_anchors"]
        yield ["reference", "comparison", "target", "filtered_blocks", *keys]
        for row in self.rows:
            yield [self.ref, row["name"], row["target"], row["blocks"], *(row["qc"][k] for k in keys)]

    def unique_records(self):
        """Reimportable rank annotations. Repeated comparisons deliberately stay separate."""
        yield ["species", "chr", "start", "end", "group"]
        for row in self.rows:
            if len(self.by_species[row["target"]]) > 1:
                continue
            for chrom, bands in row["bands"].items():
                for first, last, names in bands:
                    if len(names) == 1:
                        yield [row["target"], chrom, first, last, names[0]]

    def supporting(self, s, comparison, chrom, left, right, page=1):
        """Return the actual intersecting source blocks. No rank-to-base conversion."""
        row = next((entry for entry in self.rows if entry["name"] == comparison), None)
        check(row and 1 <= left <= right <= row["lens"].get(chrom, 0), "超出投影范围 / Invalid painted interval.")
        smp = s.samples[comparison]
        first = smp.pair.left == row["target"]
        records = []
        for r in self.chains.get(comparison, ()):
            overlap = min(right, r["end"]) - max(left, r["start"]) + 1
            if r["chrom"] == chrom and overlap > 0:
                records.append(dict(r, overlap=overlap))
        for b in () if self.named else smp.blocks.values():
            c, start, end, ref, x, y = (
                (b.c1, b.a, b.b, b.c2, b.c, b.d) if first else (b.c2, b.c, b.d, b.c1, b.a, b.b)
            )
            if c != chrom:
                continue
            overlap = min(right, max(start, end)) - max(left, min(start, end)) + 1
            if overlap > 0:
                records.append(
                    dict(
                        id=b.id,
                        ref=ref,
                        start=start,
                        end=end,
                        x=x,
                        y=y,
                        n=b.n,
                        ks=b.ks,
                        reverse=b.reverse,
                        overlap=overlap,
                    )
                )
        key = "group" if self.named else "ref"
        records.sort(key=lambda r: (r[key] != self.selected, -r["overlap"], -r["n"], r["id"]))
        pages = max(1, math.ceil(len(records) / 25))
        page = min(pages, max(1, page))
        return dict(
            total=len(records),
            target=row["target"],
            page=page,
            pages=pages,
            refs=sorted({r[key] for r in records}),
            named=self.named,
            rows=records[(page - 1) * 25 : page * 25],
        )


def palette(s):
    if s.view.paint_mode == "groups":
        from .figures import colors

        all_colors = colors(s)
        return {g: all_colors[g] for g in s.paint_keys}
    base = PALETTES[s.view.palette][:7] + [
        "#795037",
        "#AEC447",
        "#128FBD",
        "#B275CB",
        "#B74741",
        "#2E536C",
        "#C17F25",
        "#4F8846",
        "#A44E78",
    ]
    mapping = {}
    for i, c in enumerate(s.depth.lens):
        if i < len(base):
            mapping[c] = base[i]
        else:
            rgb = colorsys.hls_to_rgb((i * 0.618034) % 1, 0.42 + 0.09 * (i % 3), 0.57)
            mapping[c] = "#" + "".join(f"{round(x * 255):02x}" for x in rgb)
    return mapping


def topology(fig, s, positions):
    """Topology without time distances. A duplicated comparison gets its own row, never a new tip."""
    dist = {}
    ends = {}
    root = s.tree.root
    for n in reversed(list(root.walk())):
        if n.children:
            dist[n] = 1 + max(dist[x] for x in n.children)
            ends[n] = mean((ends[s.children[n][0]], ends[s.children[n][-1]]))
        else:
            dist[n] = 0
            ends[n] = positions[n.name]

    def x(n):
        return 256 - 216 * dist[n] / max(1, dist[root])

    for n in root.walk():
        if n.children:
            fig.line(x(n), ends[s.children[n][0]], x(n), ends[s.children[n][-1]], MUTED, 1.8)
        if n is not root:
            hit = fig.target("branch-link", n.key, " + ".join(n.tips))
            fig.line(x(n.parent), ends[n], x(n), ends[n], INK, 1.9, hit=hit)
            fig.line(x(n.parent), ends[n], x(n), ends[n], WHITE, 12, hit=hit, opacity=0.001)
        if not n.children:
            fig.point(x(n), ends[n], 4.8, "#8764AC" if n.name in s.out else INK, hit)


def projection_plot(s):
    p = s.projection
    colors = palette(s)
    if s.view.paint_detail:
        from .junctions import junction_plot

        return junction_plot(s, colors)
    ref = p.ref
    ref_names = axis_labels(p.lens, ref)
    entries = [(t, row) for t in (s.full_tip_order or s.study.taxa) for row in p.by_species.get(t, [None])]
    row_h = 79 if len(entries) <= 16 else 62
    width = 1420
    top = 144
    end = top + row_h * len(entries)
    title = "Reference segment projection" if p.named else "Reference chromosome painting"
    if s.study.atlas:
        title = "Reference marker projection"
    fig = Scene(width, end + 188 + math.ceil(len(colors) / 9) * 27, title, s.study.demo)
    role = "Outgroup reference" if ref in s.out else "Reference"
    method = (
        f"runs of ≥{s.view.paint_min} anchors   /   steps ≤{s.view.paint_gap} ranks"
        if p.named
        else "sampled marker spans" if s.study.atlas else "filtered block spans in gene order"
    )
    subtitle = f"{role}   /   {fit(s.study.display(ref), 335)}   /   all taxa   /   {method}"
    if p.selected:
        subtitle += "   /   focus " + fit(p.selected, 138)
    fig.heading(subtitle)
    x_name, x_start, x_end = (276, 516, 1215) if s.tree else (37, 289, 1215)
    if s.tree:
        fig.text(37, 115, "TOPOLOGY", 14, MUTED, True)
    fig.text(x_name, 115, "TAXON   /   COMPARISON", 14, MUTED, True)
    axes = "TARGET SEQUENCES" if s.study.atlas else "TARGET CHROMOSOMES"
    fig.text(x_start, 115, axes + "   /   NORMALIZED WITHIN ROW", 14, MUTED, True)
    for x, text in ((1278, "Single"), (1355, "Multi")):
        fig.text(x, 115, text, 14, MUTED, True, "middle")
    centers = defaultdict(list)
    dense = sum(len(runs) for r in p.rows for runs in r["bands"].values()) > 6500
    hidden = False
    for i, (taxon, r) in enumerate(entries):
        y = top + row_h * (i + 0.5)
        centers[taxon].append(y)
        if taxon in s.out or i % 2 == 0:
            fig.rect(33, y - row_h / 2 + 1, width - 66, row_h - 2, "#F1EFF8" if taxon in s.out else "#F5F8F9", 5)
        refrow = taxon == ref
        label = s.study.display(taxon)
        tag = fig.target("branch-link", taxon, label) if s.tree else -1
        fig.text(
            x_name,
            y - 8,
            fit(label, x_start - x_name - 12, 16),
            16,
            "#735690" if taxon in s.out else INK,
            italic=True,
            hit=tag,
        )
        if not r and not refrow:
            fig.text(x_start, y, "No comparison supplied", 14, MUTED)
            fig.text(x_name, y + 15, fit(taxon, 214, 14), 14, MUTED, hit=tag)
            continue
        lens = p.lens if refrow else r["lens"]
        aliases = ref_names if refrow else axis_labels(lens, taxon)
        described = "REFERENCE" if refrow else r["name"]
        estimated = p.estimated if refrow else r["estimated"]
        click = fig.target("depth", ref, ref) if refrow else fig.target("cross-link", r["name"], r["name"])
        fig.text(
            x_name,
            y + 15,
            fit(("* " if estimated else "") + described, x_start - x_name - 10, 13),
            13,
            MUTED,
            refrow,
            hit=click,
        )
        gap = min(5, 90 / len(lens))
        unit = (x_end - x_start - gap * (len(lens) - 1)) / sum(lens.values())
        x = x_start
        for chrom, n in lens.items():
            w = unit * n
            hit = fig.target("paint-focus", chrom, chrom) if refrow and not p.named else click
            if w > 23 and fit(aliases[chrom], w - 2, 13) == aliases[chrom]:
                fig.text(x + w / 2, y - 16, aliases[chrom], 13, MUTED, True, "middle", hit=hit)
            fig.rect(x, y - 3, w, 22, EMPTY, 2, hit)
            bands = p.reference_bands[chrom] if refrow else r["bands"][chrom]
            for a, b, names in bands:
                count = b - a + 1
                if dense and count * unit < 0.65 and not refrow:
                    hidden = True
                    continue
                if not names:
                    continue
                color = colors[names[0]] if len(names) == 1 else MIXED
                if p.selected and p.selected not in names:
                    color = tint(color, 0.17)
                tip = f"{taxon} · {chrom} · {a:,}–{b:,}   /   {ref}: " + ", ".join(names[:8])
                if len(names) > 8:
                    tip += f" … {len(names)}"
                action = (
                    fig.target("paint-focus", names[0], tip)
                    if refrow
                    else fig.target("paint-link", [r["name"], chrom, a, b], tip)
                )
                fig.rect(x + (a - 1) * unit, y - 3, count * unit, 22, color, 0, action)
                if p.selected and p.selected in names and len(names) > 1:
                    fig.rect(x + (a - 1) * unit, y + 15, count * unit, 4, colors[p.selected], 0, action)
            x += w + gap
        if not refrow:
            for x, metric in ((1278, "single"), (1355, "ambiguous")):
                fig.text(x, y + 6, f"{r[metric] / r['total']:.1%}", 15, INK, True, "middle", hit=click)
    if s.tree:
        topology(fig, s, {t: mean(rows) for t, rows in centers.items()})
    fig.line(35, end + 10, width - 35, end + 10)
    unit = "group" if p.named else "sequence" if s.study.atlas else "chromosome"
    fig.text(37, end + 36, "REFERENCE " + unit.upper(), 14, MUTED, True)
    for x, c, desc in ((430, MIXED, f"Multiple reference {unit}s"), (823, EMPTY, "Uncovered")):
        fig.rect(x, end + 28, 21, 15, c, 2)
        fig.text(x + 29, end + 36, desc, 14, MUTED)
    for i, (chrom, c) in enumerate(colors.items()):
        x = 37 + (i % 9) * 150
        y = end + 68 + (i // 9) * 27
        hit = fig.target("paint-focus", chrom, chrom)
        fig.rect(x, y - 7, 21, 14, tint(c, 0.17) if p.selected and p.selected != chrom else c, 2, hit)
        fig.text(
            x + 27,
            y,
            suffix(chrom if p.named else ref_names[chrom], 117, 14),
            14,
            INK,
            chrom == p.selected,
            hit=hit,
        )
    fig.text(
        37,
        fig.h - 86,
        f"Single and Multi count target ranks covered by spans from one or several reference {unit}s. No Ks window is applied.",
        15,
        MUTED,
    )
    fig.text(
        37,
        fig.h - 59,
        "This is an extant reference projection. It does not reconstruct ancestors, assign subgenomes or infer copy number.",
        15,
        MUTED,
    )
    note = (
        "* Observed extent only. No lens supplied for this axis."
        if any(x["estimated"] for x in p.rows) or p.estimated
        else "Sequence lengths use the number of ordered markers in this sample."
        if s.study.atlas
        else "Chromosome lengths follow the supplied gene counts."
    )
    if hidden:
        note += "  Small bands omitted from display. All intervals remain in the TSV."
    fig.text(37, fig.h - 32, note, 14, MUTED)
    return fig


def blended_runs(runs, ranks, bins, shade):
    """Coverage-weighted display bins. Retain exact endpoints to inspect the original spans."""
    bins = min(bins, ranks)
    i = 0
    for j in range(bins):
        start, end = j * ranks // bins + 1, (j + 1) * ranks // bins
        weighted = [0, 0, 0]
        n = 0
        while i < len(runs) and runs[i][0] <= end:
            a, b, names = runs[i]
            length = min(b, end) - max(a, start) + 1
            color = shade(names)
            for k in range(3):
                weighted[k] += int(color[1 + 2 * k : 3 + 2 * k], 16) * length
            n += length
            if b > end:
                break
            i += 1
        check(n == end - start + 1, "Rank coverage mismatch.")
        yield start, end, "#" + "".join(f"{round(v / n):02X}" for v in weighted)


class ProjectedTracks:
    """One extant reference at a time. No pooling of independent comparisons."""

    def __init__(self, s):
        self.p = s.projection
        self.ref = self.p.ref
        self.colors = palette(s)
        self.labels = {g: g for g in self.colors} if self.p.named else axis_labels(self.p.lens, self.ref)
        self.extra_height = 79 + math.ceil(len(self.colors) / 8) * 25
        self.approx = False
        self.estimated = self.p.estimated
        self.max_bands = max(220, 12000 // max(1, len(self.p.rows)))

    def shade(self, names):
        if not names:
            return EMPTY
        color = MIXED if len(names) > 1 else self.colors[names[0]]
        return tint(color, 0.17) if self.p.selected and self.p.selected not in names else color

    def row(self, fig, taxon, x, y, width, height):
        source = taxon == self.ref
        rows = self.p.by_species.get(taxon, ())
        if not source and not rows:
            fig.text(x + 5, y, "No comparison", 14, MUTED)
            return
        details = fig.target("tree-strips", "", f"{taxon} · {self.ref}")
        if len(rows) > 1:
            fig.text(x + 5, y, f"{len(rows)} comparisons · open all", 14, MUTED, hit=details)
            return
        row = None if source else rows[0]
        lens = self.p.lens if source else row["lens"]
        estimated = self.p.estimated if source else row["estimated"]
        self.estimated |= estimated
        fig.text(fig.w - 50, y, ("*" if estimated else "") + str(len(lens)), 15, MUTED, True, "end", hit=details)
        if len(lens) > 48:
            fig.text(x + 5, y, "Open full projection", 14, MUTED, hit=details)
            return
        step = width / len(lens)
        high = max(lens.values())
        w = min(21, step * 0.8)
        dense = not source and sum(map(len, row["bands"].values())) > self.max_bands
        self.approx |= dense
        for i, (chrom, n) in enumerate(lens.items()):
            left = x + (i + 0.5) * step - w / 2
            h = height * n / high
            top = y - h / 2
            if source and not self.p.named:
                tag = fig.target("paint-focus", chrom, f"{taxon} · {chrom} · {n:,} ranks")
                fig.rect(left, top, w, h, self.shade((chrom,)), min(w / 4, 3), tag)
                continue
            fig.rect(left, top, w, h, EMPTY, 1, details)
            runs = self.p.reference_bands[chrom] if source else row["bands"][chrom]
            if dense:
                bins = min(math.ceil(h * 3), max(1, self.max_bands // len(lens)))
                parts = blended_runs(runs, n, bins, self.shade)
            else:
                parts = ((a, b, self.shade(names)) for a, b, names in runs if names)
            for first, last, color in parts:
                if color == EMPTY:
                    continue
                tip = f"{taxon} · {chrom} · {first:,}–{last:,}"
                if source:
                    hit = details
                else:
                    hit = fig.target("paint-link", [row["name"], chrom, first, last], tip + "   /   " + row["name"])
                fig.rect(left, top + h * (first - 1) / n, w, h * (last - first + 1) / n, color, hit=hit)

    def legend(self, fig, y):
        legend = "REFERENCE GROUPS" if self.p.named else "REFERENCE SEQUENCES"
        fig.text(38, y + 13, legend + "   /   " + fit(self.ref, 220, 13), 13, MUTED, True)
        for pos, color, note in [(562, MIXED, "Multiple sources"), (763, EMPTY, "Uncovered")]:
            fig.rect(pos, y + 6, 16, 13, color, 2)
            fig.text(pos + 23, y + 13, note, 14, MUTED)
        if self.p.selected:
            fig.text(1238, y + 13, "Focus  /  " + fit(self.p.selected, 175, 14), 14, INK, True, "end")
        cell = (fig.w - 72) / 8
        for i, name in enumerate(self.colors):
            x, yy = 36 + i % 8 * cell, y + 39 + (i // 8) * 25
            tag = fig.target("paint-focus", name, f"{self.ref} · {name}")
            fig.rect(x, yy - 6, 16, 12, self.shade((name,)), 2, hit=tag)
            fig.text(x + 23, yy, suffix(self.labels[name], cell - 27, 14), 14, hit=tag)
        note = (
            "Anchor-supported groups." if self.p.named else "Block spans in gene order."
        ) + " Lengths scaled within species."
        if self.estimated:
            note += "   * Observed extent only."
        if self.approx:
            note += "   Dense colors averaged within display bins."
        fig.text(38, y + 47 + math.ceil(len(self.colors) / 8) * 25, note, 14, MUTED)
