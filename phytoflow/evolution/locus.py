"""A small multiple of matched neighborhoods, without inferring unobserved genes.

A locus is a species, a chromosome and a positive gene order. Gene identifiers
provide a cross-check, never a license to silently combine different coordinates.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass

from .scene import INK, MUTED, PALETTES, PAPER, WHITE, Scene, fit

PAGE = 7


def axes(sample, species):
    p = sample.pair
    for reverse, (left, right) in enumerate(((p.left, p.right), (p.right, p.left))):
        if species == left and p.blocks:
            yield sample, reverse, right


def oriented(block, reverse):
    if reverse:
        for a in block.anchors:
            yield a.y, a.x, a.g2, a.g1, a.ks
    else:
        for a in block.anchors:
            yield a.x, a.y, a.g1, a.g2, a.ks


def automatic(s, species, sources):
    """Pick an example by number of linked taxa, never by its Ks, p or family change."""
    if s.view.block and s.current:
        b, pair = s.current.blocks[s.view.block], s.current.pair
        if b.anchors and species in (pair.left, pair.right):
            a = b.anchors[len(b.anchors) // 2]
            return (b.c1, a.x) if species == pair.left else (b.c2, a.y)
    masks, interior = {}, Counter()
    names = {}
    for sample, side, name in sources:
        bit = 1 << names.setdefault(name, len(names))
        for b in sample.blocks.values():
            chrom = b.c2 if side else b.c1
            for i, a in enumerate(b.anchors):
                rank = a.y if side else a.x
                item = (chrom, rank)
                if len(masks) < 60_000 or item in masks:
                    masks[item] = masks.get(item, 0) | bit
                    interior[item] += min(i, len(b.anchors) - 1 - i)
    return max(masks, key=lambda k: (masks[k].bit_count(), interior[k])) if masks else ("", 0)


@dataclass(slots=True)
class Match:
    sample: object
    side: int
    species: str
    block: object
    chromosome: str
    rank: int
    gene: str
    ks: float | None

    def summary(self):
        return dict(
            comparison=self.sample.pair.name,
            block=self.block.id,
            reverse=self.block.reverse,
            chromosome=self.chromosome,
            rank=self.rank,
            gene=self.gene,
            species=self.species,
            ks=self.ks,
        )


class Neighborhood:
    def __init__(self, analysis):
        self.s = s = analysis
        q = s.view.locus
        self.radius = q.radius
        self.automatic = not (q.gene or q.rank)
        self.species = species = q.species or (
            s.current.pair.left if s.view.block and s.current else s.view.reference or s.locus_taxa[0]
        )
        if species not in s.locus_taxa and not q.species:
            self.species = species = s.locus_taxa[0]
        sources = [row for sample in s.samples.values() for row in axes(sample, species)]
        self.gene, self.chrom, self.rank = q.gene, q.chromosome, q.rank
        self.problem = ""
        self.rank_only = False
        self.rows, self.matches, self.status = [], [], []
        self.page = self.pages = 1
        if not sources:
            self.problem = "no_taxon"
            return
        if q.gene:
            addresses = set()
            for sample, side, _ in sources:
                for b in sample.pair.blocks:
                    for a in b.anchors:
                        if (a.g2 if side else a.g1) == q.gene:
                            addresses.add((b.c2, a.y) if side else (b.c1, a.x))
                            if len(addresses) > 1:
                                self.problem = "conflict"
                                return
            if not addresses:
                self.problem = "unknown_gene"
                return
            self.chrom, self.rank = addresses.pop()
        elif not q.rank:
            self.chrom, self.rank = automatic(s, species, sources)
        if not self.rank:
            self.problem = "empty"
            return

        gene_names, lengths = set(), set()
        compared, observed = set(), set()
        raw = Counter()
        participants = defaultdict(set)
        # Check identities before filtering. A filter cannot hide incompatible references.
        for sample, side, other in sources:
            pair = sample.pair
            if not any(b.anchors for b in pair.blocks):
                continue
            compared.add(other)
            lens = pair.lens[side]
            bp = pair.lengths_bp[side] or (pair.lengths_bp[1 - side] if pair.self_pair else {})
            if self.chrom in bp:
                lengths.add((lens[self.chrom], bp[self.chrom]))
            for b in pair.blocks:
                if (b.c2 if side else b.c1) != self.chrom:
                    continue
                for a in b.anchors:
                    x = a.y if side else a.x
                    if x != self.rank:
                        continue
                    name = a.g2 if side else a.g1
                    if name:
                        gene_names.add(name)
                    else:
                        self.rank_only = True
                    raw[other] += 1
                    participants[pair.name].add(self.chrom in bp)
                    if b.id not in sample.blocks:
                        continue
                    if len(self.matches) >= 40_000:
                        self.problem = "too_many"
                        self.matches.clear()
                        return
                    observed.add(other)
                    self.matches.append(
                        Match(
                            sample,
                            side,
                            other,
                            b,
                            b.c1 if side else b.c2,
                            a.x if side else a.y,
                            a.g1 if side else a.g2,
                            a.ks,
                        )
                    )
        if len(gene_names) > 1 or len(lengths) > 1:
            self.problem = "conflict"
        if self.rank_only and len(participants) > 1 and any(False in modes for modes in participants.values()):
            self.problem = "unverified"
        if gene_names:
            self.gene = sorted(gene_names)[0]
            if not q.gene:
                for sample, side, _ in sources:
                    for b in sample.pair.blocks:
                        for a in b.anchors:
                            if (a.g2 if side else a.g1) == self.gene:
                                pos = (b.c2, a.y) if side else (b.c1, a.x)
                                if pos != (self.chrom, self.rank):
                                    self.problem = "conflict"
        if self.problem:
            self.matches.clear()
            return
        if not raw:
            self.problem = "empty"
        # Collapse repeated observations only for display, retain every source in TSV.
        # Distinct gene IDs and distinct coordinates are never collapsed into one row.
        order = s.full_tip_order or s.study.taxa
        index = {t: i for i, t in enumerate(order)}
        self.matches.sort(
            key=lambda r: (
                index[r.species],
                r.chromosome,
                r.rank,
                r.gene,
                -r.block.n,
                r.sample.pair.name,
                r.block.id,
            )
        )
        unique = {}
        for row in self.matches:
            key = (row.species, row.chromosome, row.rank, row.gene)
            unique.setdefault(key, row)
        self.rows = list(unique.values())
        totals = Counter(row.species for row in self.rows)
        self.status = [
            dict(
                species=t,
                hits=totals[t],
                outgroup=t in s.out,
                state="hit"
                if t in observed
                else "filtered"
                if t in raw
                else "no_anchor"
                if t in compared
                else "no_data",
            )
            for t in order
        ]
        self.pages = max(1, (len(self.rows) + PAGE - 1) // PAGE)
        self.page = min(self.pages, q.page)

    @property
    def visible(self):
        return self.rows[(self.page - 1) * PAGE : self.page * PAGE]

    def info(self):
        return dict(
            species=self.species,
            chromosome=self.chrom,
            rank=self.rank,
            gene=self.gene,
            radius=self.radius,
            page=self.page,
            pages=self.pages,
            automatic=self.automatic,
            problem=self.problem,
            total=len(self.rows),
            raw=len(self.matches),
            rank_only=self.rank_only,
            rows=[r.summary() for r in self.visible],
            status=self.status,
        )

    def records(self):
        yield [
            "reference",
            "chr",
            "rank",
            "gene",
            "radius",
            "partner",
            "state",
            "outgroup",
            "partner_chr",
            "partner_rank",
            "partner_gene",
            "Ks",
            "method",
            "comparison",
            "block",
            "block_direction",
            "block_anchors",
        ]
        start = [self.species, self.chrom, self.rank, self.gene, self.radius]
        if self.problem:
            yield start + ["", self.problem] + [None] * 10
        for state in self.status:
            if state["state"] != "hit":
                yield start + [state["species"], state["state"], state["outgroup"]] + [None] * 9
        for r in self.matches:
            yield start + [
                r.species,
                "hit",
                r.species in self.s.out,
                r.chromosome,
                r.rank,
                r.gene,
                r.ks,
                r.sample.pair.method,
                r.sample.pair.name,
                r.block.id,
                "-" if r.block.reverse else "+",
                r.block.n,
            ]


def locus_plot(s):
    state = s.locus
    colors = PALETTES[s.view.palette]
    rows = state.visible
    title = "Local marker order  /  sampled HOGs" if s.study.atlas else "Local synteny  /  aligned neighborhoods"
    fig = Scene(1210, max(483, 260 + len(rows) * 126), title, s.study.demo)
    ref = f"{state.species}   {state.chrom} : {state.rank or '—'}"
    fig.heading(
        fit(f"{ref}    /    {state.gene or 'Gene order'}    /    ± {state.radius} rank positions", 1110, 15)
    )
    if not rows:
        error = {
            "conflict": "Conflicting focal gene IDs, positions or chromosome lengths. Check assemblies.",
            "no_taxon": "This species has no positional anchors.",
            "unknown_gene": "No matching anchor ID. BlockInfo may contain only positions.",
            "empty": "No observed anchor at the selected position.",
            "unverified": "Multiple rank-only sources require explicit chromosome lengths.",
            "too_many": "Too many matches at this position. Check the input tables.",
        }
        fig.text(605, 212, error.get(state.problem, "No links pass the current filters."), 18, INK, True, "middle")
        fig.text(605, 256, "A missing link does not establish gene loss.", 16, MUTED, False, "middle")
        return fig
    x0, x1, mid = 250, 965, 607.5
    scale = (x1 - x0) / (2 * state.radius + 1)
    size = min(13.0, 0.68 * scale)
    fig.text(35, 113, "FOCAL  /  PARTNER", 13, MUTED, True)
    fig.text(1175, 113, f"{len(state.rows)} links   ·   {state.page} / {state.pages}", 14, MUTED, True, "end")
    for off in (-state.radius, -(state.radius // 2), 0, state.radius // 2, state.radius):
        fig.text(
            mid + off * scale, 113, f"{off:+d}" if off else "0", 14, INK if not off else MUTED, not off, "middle"
        )
    for i, row in enumerate(rows):
        y = 139 + i * 126
        b = row.block
        refcolor, color = colors[0], colors[2] if b.reverse else colors[1]
        target = fig.target("locus-block", i, f"{row.sample.pair.name}  ·  #{b.id}  ·  {b.n} anchors")
        fig.rect(33, y - 7, 1144, 116, PAPER if i % 2 == 0 else WHITE, 6, hit=target)
        fig.rect(34, y + 1, 4, 100, color, 2, hit=target)
        for partner, (tax, chrom, rank, name, side, fill) in enumerate(
            (
                (state.species, state.chrom, state.rank, state.gene, row.side, refcolor),
                (row.species, row.chromosome, row.rank, row.gene, 1 - row.side, color),
            )
        ):
            yy = y + 19 + partner * 64
            is_out = tax in s.out
            tip = f"{tax}  {chrom}:{rank}  ·  {name or 'Rank only'}"
            hit = fig.target("locus-jump", [tax, chrom, rank], tip)
            fig.text(52, yy - 7, fit(tax, 129, 16), 16, fill, True, hit=hit)
            if is_out:
                fig.text(208, yy - 7, "OUT", 12, "#7053AA", True, "end", hit=hit)
            fig.text(52, yy + 12, fit(f"{chrom} : {rank}", 176, 14), 14, MUTED, hit=hit)
            limit = row.sample.pair.lens[side][chrom]
            start, end = max(1, rank - state.radius), min(limit, rank + state.radius)
            fig.line(mid + (start - rank) * scale, yy, mid + (end - rank) * scale, yy, "#B9C8CE", 1.8)
        flank = []
        for a, c, g1, g2, k in oriented(b, row.side):
            if abs(a - state.rank) <= state.radius and abs(c - row.rank) <= state.radius:
                flank.append((a, c, g1, g2, k))
        center = [t for t in flank if t[:2] == (state.rank, row.rank)]
        nearby = [t for t in flank if t[:2] != (state.rank, row.rank)]
        for a, c, g1, g2, k in nearby[:: max(1, (len(nearby) + 398) // 399)] + center[:1]:
            primary = (a, c) == (state.rank, row.rank)
            xx, zz = mid + (a - state.rank) * scale, mid + (c - row.rank) * scale
            tip = f"{g1 or a} ↔ {g2 or c}  ·  Ks {k if k is not None else '—'}"
            hit = fig.target("locus-block", i, tip)
            fig.path(
                [(xx, y + 25), (xx, y + 50), (zz, y + 51), (zz, y + 77)],
                INK if primary else color,
                3.4 if primary else 2,
                hit=hit,
                curve=True,
                alpha=1 if primary else 0.47,
            )
            for tax, chrom, rank, xx1, yy, color1 in (
                (state.species, state.chrom, a, xx, y + 19, refcolor),
                (row.species, row.chromosome, c, zz, y + 83, color),
            ):
                hit = fig.target("locus-jump", [tax, chrom, rank], tip)
                fig.rect(
                    xx1 - size / 2,
                    yy - (9 if primary else 5),
                    size,
                    18 if primary else 10,
                    INK if primary else color1,
                    min(2, size / 2),
                    hit,
                )
        fig.text(1002, y + 23, fit(f"#{b.id}", 152, 16), 16, INK, True, hit=target)
        direction = "Reverse" if b.reverse else "Forward"
        fig.text(1002, y + 51, direction + (" · sampled" if len(nearby) > 399 else ""), 15, color, True, hit=target)
        fig.text(1002, y + 79, "Ks  " + (f"{row.ks:.4g}" if row.ks is not None else "—"), 15, MUTED, hit=target)
    base = fig.h - 80
    fig.line(35, base, 1175, base)
    fig.text(
        36,
        base + 25,
        "Rank increases to the right on both axes. Dark marks locate the focal pair. Only matched anchors in the same block are drawn.",
        14,
        MUTED,
    )
    fig.text(
        36,
        base + 50,
        "OUT = outgroup. The longest block represents repeated evidence. An anchor is not proof of orthology, dosage or gene loss.",
        14,
        MUTED,
    )
    return fig
