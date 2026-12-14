"""Trace a self-synteny link back to two distinct partners of the same reference anchor.

No interpolation over spans. A reference gene can contribute to multiple species'
analyses but at most once to any column for one self/cross combination.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass

from .scene import INK, MUTED, PALETTES, PAPER, WHITE, Scene, fit, tint


def options(s):
    eligible = [a.pair for a in s.samples.values() if a.pair.blocks and all(b.anchors for b in a.pair.blocks)]
    choices = {}
    for p in eligible:
        if p.self_pair:
            rows = []
            for q in eligible:
                if q.self_pair or p.left not in (q.left, q.right):
                    continue
                # A rank-only join requires two explicit, identical focal coordinate systems.
                by_rank = (p.source == "BlockInfo", q.source == "BlockInfo")
                side = int(q.right == p.left)
                if any(by_rank) and not (all(by_rank) and any(p.declared) and q.declared[side]):
                    continue
                rows.append(dict(name=q.name, reference=q.left if side else q.right, rank_only=all(by_rank)))
            if rows:
                choices[p.name] = rows
    return choices


def address(key):
    return f"{key[0]}:{key[1]}"


class Incompatible(ValueError):
    pass


class Positions:
    """Check both directions before filtering. Labels are scoped to one species."""

    def __init__(self):
        self.genes = {}
        self.keys = {}

    def add(self, c, x, g):
        k = (c, x)
        if g and (self.genes.setdefault(k, g) != g or self.keys.setdefault(g, k) != k):
            raise Incompatible("coordinates")
        return k


@dataclass(slots=True)
class Edge:
    block: str
    ks: float | None
    hit: bool


@dataclass(slots=True)
class Row:
    key: tuple
    targets: dict
    edges: dict
    estimated: int
    hits: int
    triple: tuple
    in_window: tuple

    def counts(self):
        return dict(
            all=1,
            multi=int(len(self.targets) >= 2),
            linked=int(bool(self.edges)),
            estimated=int(bool(self.estimated)),
            hit=int(bool(self.hits)),
            triangle=int(bool(self.triple)),
            tri_hit=int(bool(self.in_window)),
        )


PROBLEMS = {
    "coordinates": "Inconsistent locus IDs or ranks. Check assemblies and gene-order files.",
    "disjoint": "The self and cross comparisons share no focal loci. Verify identifiers and assemblies.",
    "lengths": "Focal chromosome lengths disagree. Use one annotation version for this comparison.",
    "ambiguous": "The same focal pair has conflicting Ks estimates. Check self blocks.",
    "dense": "Too many links for this view. Tighten block filters or split this comparison.",
}


class Retention:
    def __init__(self, s):
        q = s.view.retention
        opts = s.retention_pairs
        name = q.own if q.own in opts else s.view.comparison if s.view.comparison in opts else next(iter(opts))
        default = next((m for m in opts[name] if m["reference"] == s.view.reference), opts[name][0])
        row = next((m for m in opts[name] if m["name"] == q.cross), default)
        self.own, self.cross = name, row["name"]
        self.ref, self.rank_only = row["reference"], row["rank_only"]
        own, cross = s.samples[self.own], s.samples[self.cross]
        self.target = own.pair.left
        self.window = s.view.window
        self.refpos, self.targetpos = Positions(), Positions()
        self.sampled = own.pair.subset
        self.method = own.pair.method
        self.problem = ""
        self.current = None
        self.total, self.counts = Counter(), {}
        self.rows, self.found = [], []
        self.cursor = 0
        self.operations = 0
        self.subset = q.subset
        if not self.window and self.subset in ("hit", "tri_hit"):
            self.subset = "linked" if self.subset == "hit" else "triangle"
        # Cache a single immutable join per study. Selecting another chromosome
        # or inspecting the next gene does not change any supporting anchors.
        key = (self.own, self.cross, s.view.min_length, s.view.max_p, self.window)
        cached = getattr(s.study, "_retention_index", None)
        if cached and cached[0] == key:
            _, self.rows, self.counts, self.total, self.refpos, self.targetpos, self.operations = cached
        else:
            try:
                self._assemble(own, cross)
            except Incompatible as err:
                self.problem = str(err)
                self.rows = []
                return
            for r in self.rows:
                counts = r.counts()
                self.total.update(counts)
                self.counts[r.key[0]].update(counts)
            if len(self.rows) <= 100000 and self.operations <= 500000:
                s.study._retention_index = (
                    key,
                    self.rows,
                    self.counts,
                    self.total,
                    self.refpos,
                    self.targetpos,
                    self.operations,
                )
        self.chromosome = q.chromosome if q.chromosome in self.counts else ""
        search = q.query.casefold()
        for r in self.rows:
            if self.chromosome and r.key[0] != self.chromosome:
                continue
            if (
                search
                and search not in address(r.key).casefold()
                and search not in self.refpos.genes.get(r.key, "").casefold()
            ):
                continue
            if r.counts()[self.subset]:
                self.found.append(r)
        if self.found:
            self.cursor = min(len(self.found), q.cursor)
            self.current = self.found[self.cursor - 1]

    def _cost(self, n):
        self.operations += n
        if self.operations > 3_000_000:
            raise Incompatible("dense")

    def _assemble(self, own, cross):
        p, q = own.pair, cross.pair
        side = int(self.target == q.right)
        if any(p.declared) and q.declared[side]:
            ps = 0 if p.declared[0] else 1
            if p.lens[ps] != q.lens[side] or p.lengths_bp[ps] != q.lengths_bp[side]:
                raise Incompatible("lengths")
        links = defaultdict(dict)
        self.counts = {c: Counter() for c in q.lens[1 - side]}
        for row in q.blocks:
            for a in row.anchors:
                left, right = (row.c1, a.x, a.g1), (row.c2, a.y, a.g2)
                if side:
                    left, right = right, left
                target = self.targetpos.add(*left)
                ref = self.refpos.add(*right)
                if row.id in cross.blocks:
                    links[ref].setdefault(target, row.id)
        cross_positions = set(self.targetpos.genes)
        shared = self.rank_only
        adj = defaultdict(dict)
        for row in p.blocks:
            for a in row.anchors:
                left = self.targetpos.add(row.c1, a.x, a.g1)
                right = self.targetpos.add(row.c2, a.y, a.g2)
                if not shared and (left in cross_positions or right in cross_positions):
                    shared = True
                if left == right or row.id not in own.blocks:
                    continue
                x, y = sorted((left, right))
                prev = adj[x].get(y)
                if prev and prev.ks is not None:
                    if a.ks is not None and a.ks != prev.ks:
                        raise Incompatible("ambiguous")
                    continue
                hit = bool(self.window and a.ks is not None and self.window[0] <= a.ks <= self.window[1])
                adj[x][y] = Edge(row.id, a.ks, hit)
        if not shared:
            raise Incompatible("disjoint")
        order = {c: i for i, c in enumerate(self.counts)}
        for key in sorted(links, key=lambda k: (order[k[0]], k[1])):
            targets = links[key]
            edges = {}
            hits = valid = 0
            if len(targets) > 1:
                for x in targets:
                    neighbors = adj.get(x, {})
                    self._cost(min(len(targets), len(neighbors)))
                    for y in neighbors if len(neighbors) < len(targets) else targets:
                        if y in targets and y in neighbors:
                            item = edges[x, y] = neighbors[y]
                            hits += int(item.hit)
                            valid += int(item.ks is not None)
            tri = self._triangle(edges) if len(edges) >= 3 else ()
            inside = self._triangle({k: e for k, e in edges.items() if e.hit}) if hits >= 3 else ()
            self.rows.append(Row(key, targets, edges, valid, hits, tri, inside))

    def _triangle(self, edges):
        forward = defaultdict(set)
        for a, b in sorted(edges):
            forward[a].add(b)
        for a, bs in forward.items():
            for b in sorted(bs):
                cs = forward.get(b)
                if cs:
                    self._cost(min(len(bs), len(cs)))
                    match = bs & cs
                    if match:
                        return a, b, min(match)
        return ()

    @staticmethod
    def _site(pos, k):
        return dict(gene=pos.genes.get(k, ""), chromosome=k[0], rank=k[1])

    def detail(self):
        r = self.current
        if not r:
            return None
        # Always include a complete triangle when one exists. The TSV retains every target.
        pairs = sorted(r.edges, key=lambda k: (not r.edges[k].hit, r.edges[k].ks is None, k))
        ordered = dict.fromkeys(r.in_window or r.triple)
        for k in pairs:
            if len(ordered) >= 8:
                break
            ordered.update(dict.fromkeys(k))
        ordered.update(dict.fromkeys(sorted(r.targets)))
        shown = list(ordered)[:8]
        slots = [dict(**self._site(self.targetpos, x), block=r.targets[x]) for x in shown]
        edges = [
            dict(a=shown.index(x), b=shown.index(y), block=e.block, ks=e.ks, hit=e.hit)
            for x, y in pairs
            if x in shown and y in shown
            for e in [r.edges[x, y]]
        ]
        return dict(
            **self._site(self.refpos, r.key),
            count=len(r.targets),
            loci=slots,
            edges=edges,
            linked=len(r.edges),
            estimated=r.estimated,
            hits=r.hits,
            triangle=bool(r.triple),
            tri_hit=bool(r.in_window),
        )

    def info(self):
        return dict(
            own=self.own,
            cross=self.cross,
            reference=self.ref,
            target=self.target,
            method=self.method,
            problem=self.problem,
            rank_only=self.rank_only,
            subset=self.subset,
            sampled=self.sampled,
            chromosome=getattr(self, "chromosome", ""),
            chromosomes=list(self.counts),
            total=dict(self.total),
            count=len(self.found),
            cursor=self.cursor,
            detail=self.detail(),
        )

    def records(self):
        header = [
            "reference",
            "focal",
            "between_species",
            "within_species",
            "join",
            "reference_chr",
            "reference_rank",
            "reference_gene",
            "distinct_focal_loci",
            "focal_chromosomes",
            "self_pairs",
            "pairs_with_Ks",
            "Ks_method",
            "Ks_low",
            "Ks_high",
            "pairs_in_window",
            "three_mutual_links",
            "three_in_window",
            "focal_loci_json",
            "self_links_json",
            "status",
        ]
        yield header
        if self.problem:
            yield [self.ref, self.target, self.cross, self.own, *([None] * (len(header) - 5)), self.problem]
            return
        import json

        def encode(values):
            return json.dumps(values, ensure_ascii=False, separators=(",", ":"))

        for r in self.rows:
            loci = sorted(r.targets)
            ix = {k: i for i, k in enumerate(loci, 1)}
            yield [
                self.ref,
                self.target,
                self.cross,
                self.own,
                "rank" if self.rank_only else "id_and_rank",
                *r.key,
                self.refpos.genes.get(r.key, ""),
                len(loci),
                len({k[0] for k in loci}),
                len(r.edges),
                r.estimated,
                self.method,
                *(self.window or [None, None]),
                r.hits if self.window else None,
                int(bool(r.triple)),
                int(bool(r.in_window)) if self.window else None,
                encode([[*k, self.targetpos.genes.get(k, ""), r.targets[k]] for k in loci]),
                encode(
                    [
                        [ix[x], ix[y], e.block, e.ks, e.hit if self.window else None]
                        for (x, y), e in sorted(r.edges.items())
                    ]
                ),
                "ok",
            ]


def retention_plot(s):
    d = s.retention
    palette = PALETTES[s.view.palette]
    main, blue, orange, purple = palette[:4]
    groups = list(d.counts)
    height = max(756, 390 + 36 * len(groups))
    fig = Scene(1320, height, "Shared reference anchors", s.study.demo)
    unit = "Rank only" if d.rank_only else "Gene ID + rank"
    note = f"Self-pair Ks {d.window[0]:.4g}–{d.window[1]:.4g}" if d.window else "All self links"
    fig.heading(
        f"Reference  {fit(d.ref, 138)}    /    Focal  {fit(d.target, 138)}    /    {unit}    /    {note}    /    {d.method}"
    )
    if d.problem:
        fig.text(36, 160, PROBLEMS[d.problem], 17, INK, True)
        return fig
    keys = ["all", "multi", "linked", "estimated", "hit", "tri_hit" if d.window else "triangle"]
    colors = [MUTED, blue, main, purple, orange, INK]
    titles = [
        "Anchored",
        "2+ partners",
        "Self link",
        "With Ks",
        "In window",
        "3 in window" if d.window else "3 linked",
    ]
    for i, (k, title, c) in enumerate(zip(keys, titles, colors)):
        x = 35 + 211 * i
        visible = d.window or k != "hit"
        active = d.subset == k
        tip = fig.target("ret-filter", k, title + " · " + f"{d.total[k]:,}") if visible else -1
        fig.rect(x, 101, 197, 79, tint(c, 0.14 if active else 0.055), 9, tip)
        fig.text(x + 15, 122, title, 14, c, True, hit=tip)
        fig.text(x + 15, 156, f"{d.total[k]:,}" if visible else "—", 25, INK, True, hit=tip)
        if active:
            fig.rect(x + 13, 175, 169, 3, c, 1)
    fig.text(36, 211, "REF. SEQUENCE", 13, MUTED, True)
    for i, title in enumerate(titles):
        fig.text(242 + i * 98, 211, title, 13, MUTED, True, "middle")
    for j, chrom in enumerate(groups):
        counts = d.counts[chrom]
        cy = 246 + j * 36
        baseline = counts["all"]
        selected = d.current and d.current.key[0] == chrom
        mark = fig.target("ret-chr", chrom, chrom + f" · {baseline:,} anchored")
        if selected or j % 2 == 0:
            fig.rect(32, cy - 16, 753, 33, tint(main, 0.10) if selected else PAPER, 5, mark)
        fig.text(45, cy, fit(chrom, 137), 15, main if selected else INK, True, hit=mark)
        for i, (k, c) in enumerate(zip(keys, colors)):
            x = 242 + i * 98
            value = counts[k]
            if (k == "hit" and not d.window) or not baseline and i:
                fig.text(x, cy, "—", 14, MUTED, False, "middle", hit=mark)
                continue
            if i and baseline:
                fig.rect(x - 44, cy - 14, 88, 28, tint(c, 0.055 + 0.30 * (value / baseline) ** 0.5), 5, mark)
            fig.text(x, cy, f"{value:,}", 15, INK, not i, "middle", hit=mark)
    if not groups:
        fig.text(45, 280, "No reference sequences", 16, MUTED)
    if len(groups) > 0:
        fig.text(
            35,
            255 + len(groups) * 36,
            "Cell shading shows the fraction of anchored reference positions on that sequence.",
            14,
            MUTED,
        )
    bottom = height - 100
    fig.rect(811, 202, 472, bottom - 211, PAPER, 12)
    fig.text(835, 228, "SELECTED REFERENCE POSITION", 13, MUTED, True)
    detail = d.detail()
    if not detail:
        fig.text(835, 273, "No matches for the current filters.", 17, INK, True)
    else:
        jump = fig.target("locus-jump", [d.ref, detail["chromosome"], detail["rank"]], "Reference neighborhood")
        ident = detail["gene"] or address(d.current.key)
        fig.text(835, 260, fit(ident, 325, 18), 18, INK, True, hit=jump)
        fig.text(1260, 260, f"{d.cursor:,} / {len(d.found):,}", 14, MUTED, False, "end")
        label = address(d.current.key)
        fig.text(
            835,
            285,
            fit(f"{label}    ·    partners  {detail['count']}    /    self links  {detail['linked']}", 420, 14),
            14,
            MUTED,
            hit=jump,
        )
        locs = detail["loci"]
        cy = 431
        x0 = 854
        x1 = 927

        def target_y(i):
            return cy + (i - (len(locs) - 1) * 0.5) * min(65, 226 / max(1, len(locs) - 1))

        for idx, t in enumerate(locs):
            y = target_y(idx)
            hit = fig.target("ret-block", [d.cross, t["block"]], f"{d.cross} · {t['block']}")
            fig.path([(x0, cy), (x0 + 36, cy), (x1 - 36, y), (x1, y)], blue, 2, hit=hit, curve=True, alpha=0.68)
            go = fig.target(
                "locus-jump", [d.target, t["chromosome"], t["rank"]], t["gene"] or f"{t['chromosome']}:{t['rank']}"
            )
            fig.rect(x1, y - 13, 214, 26, WHITE, 6, go)
            fig.point(x1, y, 5, blue, go)
            txt = t["gene"] or f"{t['chromosome']}:{t['rank']}"
            fig.text(x1 + 13, y, fit(txt, 190, 15), 15, INK, True, hit=go)
            fig.point(1141, y, 4, MUTED, go)
        fig.point(x0, cy, 8, INK, jump)
        for e in detail["edges"]:
            a, b = target_y(e["a"]), target_y(e["b"])
            ks = f"{e['ks']:.4g}" if e["ks"] is not None else "missing"
            hit = fig.target("ret-block", [d.own, e["block"]], f"{d.own} · block {e['block']} · Ks {ks}")
            right = 1141 + min(141, 35 + abs(a - b) * 0.48)
            color = orange if e["hit"] else MUTED if e["ks"] is None else main
            fig.path(
                [(1141, a), (right, a), (right, b), (1141, b)],
                color,
                3.2 if e["hit"] else 2.1,
                hit=hit,
                curve=True,
                dashed=e["ks"] is None,
                alpha=0.92,
            )
        fig.text(
            835,
            575,
            f"Loci shown  {len(locs)} / {detail['count']}    ·    Self pairs with Ks  {detail['estimated']}",
            14,
            INK,
            True,
        )
        fig.text(835, 602, "Cross link", 14, blue, True)
        fig.text(936, 602, "Self link", 14, main, True)
        fig.text(1021, 602, "In window", 14, orange, True)
        fig.text(1119, 602, "Dashed: no Ks", 14, MUTED, True)
    fig.line(35, bottom, 1284, bottom)
    fig.text(
        35,
        bottom + 22,
        "Each reference position counts once per column. Three linked loci require all three mutual self anchors.",
        15,
        INK,
        True,
    )
    ks_note = "Only selected blocks have Ks. " if d.sampled else ""
    fig.text(
        35,
        bottom + 46,
        ks_note
        + "Ks uses individual self anchors, regardless of the density unit. No ploidy or event date is inferred.",
        14,
        MUTED,
    )
    fig.text(
        35,
        bottom + 70,
        "Matching by rank alone requires the same gene order in both inputs."
        if d.rank_only
        else "Only positions represented by between-species anchors enter the denominator. A missing link does not establish gene loss.",
        14,
        MUTED,
    )
    return fig
