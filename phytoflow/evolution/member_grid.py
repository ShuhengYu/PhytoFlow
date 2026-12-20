"""Direct named anchors among members of one root HOG, including its outgroups.

Each matrix tile is bounded. The axes have stable, one-based indices in input
column and member order. Never infer an edge from a spanning block or a Ks row.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import chain
from math import ceil

from .assignments import Assignments, participants
from .scene import GRID, INK, LOSS, MUTED, PALETTES, PAPER, WHITE, Scene, fit, tint

SIDE = 12
MISSING = ("unavailable", "context", "apart", "filtered", "direct", "conflict")


def ordered(i, j):
    return (i, j) if i < j else (j, i)


@dataclass(slots=True)
class Link:
    raw: int = 0
    kept: int = 0
    eligible: int = 0
    block: object = None
    ks: float | None = None
    priority: tuple = ()
    conflict: bool = False

    def add(self, b, anchor, retained, targeted):
        self.raw += 1
        if not retained:
            return
        self.kept += 1
        self.eligible += int(targeted)
        ks = anchor.ks if targeted else None
        if ks is not None and self.ks is not None and ks != self.ks:
            self.conflict = True
        rank = (ks is None, not targeted, -b.n, b.id)
        if self.block is None or rank < self.priority:
            self.block, self.ks, self.priority = b, ks, rank


class Run:
    """Keep each eligible comparison separate, even when both directions are supplied."""

    def __init__(self, pair, has_ks):
        self.pair = pair
        self.has_ks = has_ks
        self.links = defaultdict(Link)
        self.present = set()

    def detail(self, ids, conflict):
        p = self.pair
        i, j = ids
        r = self.links.get(ids, Link())
        b = r.block
        reason = ""
        if conflict:
            state = "conflict"
        elif b is not None:
            state = "direct"
            if r.conflict:
                reason = "discordant"
            elif r.ks is not None:
                reason = "valid"
            elif not self.has_ks:
                reason = "not_supplied"
            elif not r.eligible:
                reason = "not_sampled"
            else:
                reason = "unscored"
        elif r.raw:
            state = "filtered"
        elif i in self.present and j in self.present:
            state = "apart"
        else:
            state = "context"
        return dict(
            comparison=p.name,
            state=state,
            raw=r.raw,
            kept=r.kept,
            covered=sum(n in self.present for n in ids),
            block=b.id if b and not conflict else "",
            n=b.n if b and not conflict else None,
            p=b.filter_p if b and not conflict else None,
            method=p.method,
            ks_status=reason,
            ks=r.ks if reason == "valid" else None,
            sampled=p.subset,
        )


class Tile:
    """Two displayed pages plus the complete small sets used in matching checks."""

    def __init__(self, s, genes, tests):
        wanted = defaultdict(dict)
        for pos, (species, gene) in genes.items():
            wanted[species][gene] = pos
        pos_by_id = self.positions = {}
        bad = self.bad = set()
        self.runs = defaultdict(list)
        ks_files = {inp.name for inp in s.study.project.pairs if inp.ks}
        scans = []
        for sample in s.samples.values():
            p = sample.pair
            if p.source not in ("collinearity", "MCScanX") or not (p.left in wanted or p.right in wanted):
                continue
            left, right = wanted.get(p.left, {}), wanted.get(p.right, {})
            scans.append(p)
            run = Run(p, p.name in ks_files)
            self.runs[ordered(p.left, p.right)].append(run)
            for b in p.blocks:
                kept = b.id in sample.blocks
                targeted = p.sampled is None or b.id in p.sampled
                seen = set()
                for a in b.anchors:
                    i, j = left.get(a.g1), right.get(a.g2)
                    if not (i or j):
                        continue
                    for idx, chrom, rank in ((i, b.c1, a.x), (j, b.c2, a.y)):
                        if not idx:
                            continue
                        loc = (chrom, rank)
                        if pos_by_id.setdefault(idx, loc) != loc:
                            bad.add(idx)
                        if kept:
                            run.present.add(idx)
                    if not i or not j or i == j:
                        continue
                    pair = ordered(i, j)
                    if pair in seen:
                        continue
                    seen.add(pair)
                    run.links[pair].add(b, a, kept, targeted)
        # The inverse check must include IDs outside the visible tile. Otherwise
        # two different genes at a single coordinate could change state on paging.
        locs = defaultdict(dict)
        for i, loc in pos_by_id.items():
            species = genes[i][0]
            prev = locs[species].setdefault(loc, i)
            if prev != i:
                bad.update((prev, i))
        for p in scans:
            la, lb = locs.get(p.left, {}), locs.get(p.right, {})
            for b in p.blocks:
                for a in b.anchors:
                    i, j = la.get((b.c1, a.x)), lb.get((b.c2, a.y))
                    if i and genes[i][1] != a.g1:
                        bad.add(i)
                    if j and genes[j][1] != a.g2:
                        bad.add(j)
        self.genes = genes
        self.assignments = Assignments(self, tests)

    def cell(self, i, j):
        ids = ordered(i, j)
        a, b = self.genes[i][0], self.genes[j][0]
        runs = self.runs.get(ordered(a, b), ())
        conflict = i in self.bad or j in self.bad
        details = [r.detail(ids, conflict) for r in runs]
        state = max((d["state"] for d in details), key=MISSING.index, default="unavailable")
        # Never pool Ks estimates over different comparisons or methods.
        ks = details[0]["ks"] if len(details) == 1 else None
        return dict(state=state, ks=ks, evidence=details)


def tile_start(index):
    return (index - 1) // SIDE * SIDE + 1


class MemberGrid:
    def __init__(self, s):
        self.s = s
        self.family = s.view.copies.family
        q = self.q = s.view.member_grid
        cp = s.copies
        offset = 0
        self.ranges = []
        for species in cp.data.names:
            count = len(cp.members[species])
            if count:
                self.ranges.append((species, offset + 1, offset + count))
                offset += count
        self.total = offset
        if (q.family and q.family != self.family) or max(q.row, q.column) > offset:
            q.row = q.column = 0
        q.family = self.family
        q.row = q.row or next((i for t, i, _ in self.ranges if t not in s.out), 1)
        q.column = q.column or next((i for t, i, _ in self.ranges if t in s.out and i != q.row), 0)
        if not q.column or q.column == q.row:
            q.column = 2 if q.row == 1 else 1
        self.rows, self.cols = (
            range(tile_start(v), min(tile_start(v) + SIDE, offset + 1)) for v in (q.row, q.column)
        )
        wanted = set(chain(self.rows, self.cols))
        tests = participants(s.samples, self.ranges)
        for left, right in tests.values():
            wanted.update(left, right)
        ids = {i: (t, cp.members[t][i - lo]) for t, lo, hi in self.ranges for i in wanted if lo <= i <= hi}
        key = (s.block_key, self.family, ordered(self.rows.start, self.cols.start))
        self.tile = s.study.reuse("member_grid", key, lambda: Tile(s, ids, tests))
        self.assignments = self.tile.assignments
        self.matchings = self.assignments.view(ordered(q.row, q.column))
        self.cells = {}
        for i in self.rows:
            for j in self.cols:
                pair = ordered(i, j)
                if i != j and pair not in self.cells:
                    self.cells[pair] = self.tile.cell(i, j)
        self.stats = Counter(v["state"] for v in self.cells.values())
        self.scored = sum(v["ks"] is not None for v in self.cells.values())
        self.current = self.cells[ordered(q.row, q.column)]

    def member(self, i):
        t, g = self.tile.genes[i]
        bad = i in self.tile.bad
        c, r = self.tile.positions[i] if not bad and i in self.tile.positions else ("", None)
        return dict(
            index=i,
            taxon=t,
            gene=g,
            chromosome=c,
            rank=r,
            outgroup=t in self.s.out,
            conflict=bad,
        )

    def info(self):
        q = self.q
        return dict(
            total=self.total,
            side=SIDE,
            pages=ceil(self.total / SIDE),
            ranges=self.ranges,
            row=self.member(q.row),
            column=self.member(q.column),
            rows=[self.member(i) for i in self.rows],
            columns=[self.member(i) for i in self.cols],
            selected=self.current,
            matchings=self.matchings,
            column_links=[
                dict(**self.member(i), state=self.cells[ordered(i, q.column)]["state"])
                for i in self.rows
                if i != q.column
            ],
        )

    def records(self):
        yield [
            "family",
            "a",
            "b",
            "taxon_a",
            "gene_a",
            "out_a",
            "taxon_b",
            "gene_b",
            "out_b",
            "tile_state",
            "tile_Ks",
            "comparison",
            "state",
            "members_in_retained_blocks",
            "raw_blocks",
            "kept_blocks",
            "block",
            "block_anchors",
            "block_filter_p",
            "method",
            "sampled_comparison",
            "ks_status",
            "ks",
            "min_length",
            "max_p",
            "selected",
            "raw_complete_assignments",
            "retained_complete_assignments",
            "assignments_using_pair",
        ]
        q = self.q
        for (i, j), item in sorted(self.cells.items()):
            t, u = self.tile.genes[i]
            v, w = self.tile.genes[j]
            for d in item["evidence"] or [{"state": "unavailable"}]:
                name = d.get("comparison")
                matching = self.assignments.results.get(name, {})
                yield [
                    self.family,
                    i,
                    j,
                    t,
                    u,
                    int(t in self.s.out),
                    v,
                    w,
                    int(v in self.s.out),
                    item["state"],
                    item["ks"],
                    d.get("comparison", ""),
                    d["state"],
                    d.get("covered"),
                    d.get("raw"),
                    d.get("kept"),
                    d.get("block", ""),
                    d.get("n"),
                    d.get("p"),
                    d.get("method", ""),
                    int(d["sampled"]) if "sampled" in d else None,
                    d.get("ks_status", ""),
                    d.get("ks"),
                    self.s.view.min_length,
                    self.s.view.max_p,
                    int((i, j) == ordered(q.row, q.column)),
                    matching.get("before"),
                    matching.get("after"),
                    self.assignments.occupancy.get(name, {}).get((i, j)),
                ]


def grid_plot(s):
    g = s.member_grid
    q = g.q
    v = s.view
    accent, _, _, out, *_ = PALETTES[v.palette]
    n = len(g.cells)
    left, top, w, dy = 352, 182, 1140, 40
    dx = (w - left - 36) / len(g.cols)
    end = top + dy * len(g.rows)
    extra = 0 if g.rows == g.cols else 29 * ceil(len(g.cols) / 2) + 22
    f = Scene(
        w,
        end + extra + 183 + (65 if g.matchings else 0),
        "Family anchor matrix",
        s.study.demo,
    )
    gate = "off" if v.max_p == 1 else f"{v.max_p:g}"
    f.heading(
        fit(
            f"{g.family}    /    {g.total:,} genes    /    Min. anchors {v.min_length}    /    P filter {gate}    /    OUT = project outgroup",
            1035,
            15,
        )
    )
    f.text(36, 108, f"{n} distinct pairs on tile", 16, INK, True)
    f.text(366, 108, f"{g.stats['direct']} direct links", 16, accent, True)
    f.text(604, 108, f"{g.scored} with one Ks readout", 16, INK, True)
    f.text(w - 36, 108, f"Focus   {q.row} × {q.column}", 16, INK, True, "end")
    f.text(36, 157, "N0 ORDER", 12, MUTED, True)
    f.text(145, 157, "MEMBER", 12, MUTED, True)
    for k, j in enumerate(g.cols):
        m = g.member(j)
        x = left + (k + 0.5) * dx
        chosen = j == q.column
        shade = out if m["outgroup"] else INK
        if chosen:
            f.rect(x - dx / 2 + 1, 130, dx - 2, 47, tint(shade, 0.12), 4)
        f.text(x, 144, str(j), 12, shade, True, "middle")
        f.text(x, 164, fit(m["taxon"], dx - 10, 13, bold=True), 13, shade, True, "middle")
    for k, i in enumerate(g.rows):
        y = top + dy * (k + 0.5)
        m = g.member(i)
        shade = out if m["outgroup"] else INK
        if i == q.row:
            f.rect(30, y - 18, left - 34, 36, tint(shade, 0.1), 4)
        f.text(36, y, str(i), 13, shade, True)
        f.text(95, y, fit(m["taxon"], 55, 13, bold=True), 13, shade, True)
        f.text(154, y, fit(m["gene"], 153, 13.5, bold=True), 13.5, shade)
        if m["outgroup"]:
            f.text(left - 7, y, "OUT", 11, out, True, "end")
        for col, j in enumerate(g.cols):
            x = left + dx * col
            if i == j:
                f.rect(x + 1, y - 19, dx - 2, 38, "#F8FAFB", 3)
                f.line(x + 8, y - 12, x + dx - 8, y + 12, GRID)
                continue
            cell = g.cells[ordered(i, j)]
            kx = cell["ks"]
            value, fill, ink = {
                "direct": ("link", tint(accent, 0.22), INK),
                "apart": ("sep", "#DFE9EF", INK),
                "context": ("?", PAPER, MUTED),
                "unavailable": ("—", "#F9FAFA", MUTED),
                "conflict": ("!", "#FBE1D9", LOSS),
                "filtered": ("F", "#FCEFD8", "#925115"),
            }[cell["state"]]
            if kx is not None:
                value = "0" if kx == 0 else "<.001" if kx < 0.001 else f"{kx:.3f}" if kx < 100 else "≥100"
                fill, ink = accent, WHITE
            elif cell["state"] == "direct" and len(cell["evidence"]) > 1:
                value = "multi"
            one, two = g.tile.genes[i], g.tile.genes[j]
            tip = " · ".join(
                [
                    " ".join(one),
                    " ".join(two),
                    cell["state"],
                    "Ks " + str(kx) if kx is not None else value,
                ]
            )
            hit = f.target("grid-pair", [i, j], tip)
            focus = (i, j) == (q.row, q.column)
            if focus:
                f.rect(x + 0.5, y - 19.5, dx - 1, 39, INK, 4, hit)
                f.rect(x + 3, y - 17, dx - 6, 34, WHITE, 3, hit)
            margin = 5 if focus else 1.2
            f.rect(
                x + margin,
                y - 20 + margin,
                dx - 2 * margin,
                40 - 2 * margin,
                fill,
                3,
                hit,
            )
            f.text(
                x + dx / 2,
                y,
                value,
                11 if len(value) > 5 else 13,
                ink,
                True,
                "middle",
                hit=hit,
            )
    if extra:
        f.text(36, end + 20, "COLUMNS    /    member key", 13, MUTED, True)
        for j, id_ in enumerate(g.cols):
            m = g.member(id_)
            detail = f"{id_}    {m['taxon']}    {m['gene']}" + ("    OUT" if m["outgroup"] else "")
            f.text(
                36 + (j % 2) * 542,
                end + 46 + 29 * (j // 2),
                fit(detail, 522, 14, bold=True),
                14,
                out if m["outgroup"] else INK,
            )
    yy = end + extra
    f.line(36, yy + 12, w - 36, yy + 12)
    for index, t in enumerate((q.row, q.column)):
        m = g.member(t)
        full = f"{t}    {m['taxon']}    {m['gene']}"
        if m["rank"]:
            full += f"    /    {m['chromosome']}:{m['rank']}"
        f.text(
            36 + index * 546,
            yy + 38,
            fit(full, 525, 14, bold=True),
            14,
            out if m["outgroup"] else INK,
            True,
        )
    if g.matchings:
        m = next(
            (item for item in g.matchings if item["through"] is not None),
            g.matchings[0],
        )
        f.rect(36, yy + 60, w - 72, 55, tint(accent, 0.08), 6)
        f.text(48, yy + 77, fit(m["comparison"], 286, 15, bold=True), 15, INK, True)
        f.text(
            48,
            yy + 99,
            f"All {m['n']} × {m['n']} pairs  /  {m['edges']} links",
            13,
            MUTED,
        )
        if m["conflict"]:
            f.text(
                362,
                yy + 88,
                "Check ID conflicts before comparing assignments.",
                15,
                LOSS,
                True,
            )
        else:
            f.text(350, yy + 77, "One-to-one assignments", 14, MUTED)
            f.text(
                350,
                yy + 99,
                f"{m['after']:,} of {m['possible']:,} possible",
                15,
                INK,
                True,
            )
            f.text(604, yy + 77, "Before block filters", 14, MUTED)
            f.text(604, yy + 99, f"{m['before']:,}", 15, INK, True)
            f.text(814, yy + 77, "Pairs shared by all assignments", 14, MUTED)
            f.text(814, yy + 99, str(m["forced"]) if m["after"] else "—", 15, INK, True)
        yy += 65
    key = [
        ("Ks", "Direct pair", accent, WHITE),
        ("link", "No usable Ks", tint(accent, 0.22), INK),
        ("multi", "Several inputs", tint(accent, 0.22), INK),
        ("F", "Filtered", "#FCEFD8", INK),
        ("sep", "Both seen, apart", "#DFE9EF", INK),
        ("?", "Missing context", PAPER, INK),
        ("—", "No ID data", PAPER, INK),
        ("!", "ID conflict", "#FBE1D9", LOSS),
    ]
    for n_, (val, description, bg, fg) in enumerate(key):
        x = 36 + (n_ % 4) * 270
        y = yy + 74 + (n_ // 4) * 32
        f.rect(x, y - 13, 58, 26, bg, 3)
        f.text(x + 29, y, val, 13, fg, True, "middle")
        f.text(x + 70, y, description, 14, INK)
    f.text(
        36,
        yy + 142,
        "Exact IDs in retained blocks. Each pair counts once per tile. A link need not be an ortholog. Ks values are unadjusted.",
        14,
        MUTED,
    )
    f.text(
        36,
        yy + 165,
        "Missing links alone cannot establish loss. Multiple inputs for a species pair are reported separately in the table.",
        14,
        MUTED,
    )
    return f
