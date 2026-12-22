"""Connect a CAFE5 branch to extant root-HOG members at checked gene ranks.

A change belongs to a family on an edge. It is never assigned to a particular
gene copy. Mapped loci, distinct families and unmapped loci have separate counts.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from hashlib import sha256

import numpy as np

from .text import check, natural_key
from .wgdi import MAX_ANCHORS, MAX_CHR, gene_ranks

PAGE = 10
SEQUENCES = 12
COLUMNS = 152


def _coordinates(study, taxon):
    """Use supplied ranks or explicit anchors. Only the fingerprinted atlas has a known ordinal convention."""
    axes = []
    lengths = {}
    supplied = {}
    tables = {}
    for spec in study.project.pairs:
        pair = study.pairs[spec.name]
        for side, (tip, token) in enumerate(((spec.left, spec.gff1), (spec.right, spec.gff2))):
            if tip != taxon:
                continue
            axes.append((pair, side))
            if token:
                tables[study.sources[token].data] = None
            if pair.declared[side]:
                check(not supplied or pair.lens[side] == supplied, "lens")
                supplied = pair.lens[side]
            for c, n in pair.lens[side].items():
                lengths[c] = max(n, lengths.get(c, 0))
    if not axes:
        return None
    ix = None
    for raw in tables:
        table = gene_ranks(raw)
        check(table and (ix is None or table == ix), "coordinates")
        ix = table
    atlas = getattr(study, "atlas", False)
    if atlas:
        # The complete sampled rank order also includes paralogous members.
        # A pairwise single-copy anchor subset cannot represent such families.
        from .reference import atlas_ranks
        ix = atlas_ranks(study.observed, taxon)
        totals = {}
        for c, _ in ix.values():
            totals[c] = totals.get(c, 0) + 1
        check(totals == supplied, "lens")
    use_table = bool(ix)
    if ix is None:
        ix = {}
    else:
        # Prefer declared lens order, then annotation order. The first block
        # encountered need not be on the first chromosome in the annotation.
        if not supplied:
            lengths = {**dict.fromkeys((c for c, _ in ix.values()), 0), **lengths}
        for c, n in ix.values():
            lengths[c] = max(n, lengths.get(c, 0))
    for pair, side in axes:
        for block in pair.blocks:
            c = block.c2 if side else block.c1
            for a in block.anchors:
                name = a.g2 if side else a.g1
                if not name:
                    continue
                location = (c, a.y if side else a.x)
                if use_table:
                    check(ix.get(name) == location, "anchor")
                else:
                    check(ix.setdefault(name, location) == location, "anchor")
    if not ix:
        return None
    check(len(ix) <= MAX_ANCHORS and len(lengths) <= MAX_CHR, "size")
    check(len(set(ix.values())) == len(ix), "collision")
    if supplied:
        check(all(n <= supplied.get(c, 0) for c, n in lengths.items()), "lens")
        lengths = supplied
    origin = "marker_order" if atlas else ("coordinates" if use_table else "anchors")
    return lengths, ix, origin, bool(supplied)


@dataclass(slots=True)
class Axis:
    lengths: dict
    origin: str
    declared: bool
    n: int
    coordinates: list
    families: np.ndarray


class GenomeIndex:
    """One entry per (taxon, member). Never multiply a member by its number of links."""

    def __init__(self, study, *, progress=None):
        self.axes = {}
        self.problems = {}
        d = study.observed
        m = study.matrix
        self.linked = np.array([i for i, fid in enumerate(m.ids) if fid in d.linked], dtype=np.intp)
        self.observed = np.array([d.lookup[m.ids[i]] for i in self.linked], dtype=np.intp)
        for idx, name in enumerate(d.names, 1):
            if progress:
                progress("locations", idx, len(d.names))
            try:
                source = _coordinates(study, name)
            except ValueError as e:
                code = str(e)
                self.problems[name] = code if code in ("lens", "size", "anchor", "collision") else "coordinates"
                continue
            if not source:
                self.problems[name] = "missing"
                continue
            lengths, ix, origin, declared = source
            seq_order = {c: i for i, c in enumerate(lengths)}
            col = d.index[name]
            hits = []
            for i, j in zip(self.linked, self.observed):
                if not d.values[j, col]:
                    continue
                cell = d.cells[j].split("\t")[col]
                for g in cell.split(","):
                    gene = g.strip()
                    if gene in ix:
                        c, rank = ix[gene]
                        hits.append((seq_order[c], rank, gene, i))
            if not hits:
                self.problems[name] = "unmatched"
                continue
            hits.sort()
            chrom = list(lengths)
            coordinates = [(chrom[j], r, g) for j, r, g, _ in hits]
            indices = np.fromiter((k for _, _, _, k in hits), np.intp)
            self.axes[name] = Axis(lengths, origin, declared, len(ix), coordinates, indices)


def auto_width(n):
    """At most COLUMNS equally sized bins per sequence, including an incomplete tail."""
    minimum = max(1, math.ceil(n / COLUMNS))
    power = 10 ** (len(str(minimum)) - 1)
    return next(k * power for k in (1, 2, 5, 10) if k * power >= minimum)


def role(s, branch, taxon):
    if taxon in s.tree.bykey[branch].tips:
        return "descendant"
    if taxon in s.tree.bykey[branch].parent.tips:
        return "sister"
    return "other"


def normalize(s):
    """Reset stale filters after replacing one layer of a project."""
    q = s.view.locations
    data = s.study
    axes = data.genome_index.axes
    if q.branch not in data.matrix.columns:
        event = next((k.branch for k in s.view.events if k.branch in data.matrix.columns), None)
        q.branch = event or max(data.matrix.columns, key=lambda k: sum(data.cafe[k]))
    if (q.gate == "bh" and not data.matrix.adjusted) or (
        q.gate == "paired" and (not data.refit or q.branch not in data.refit.rows)
    ):
        q.gate = "all"
        q.page = 1
    if q.species not in axes:
        focal = s.tree.bykey[q.branch].tips
        q.species = next((t for t in s.tree.tips if t in axes and t in focal), next(iter(axes)))
        q.chromosome = ""
        q.page = 1
    lengths = axes[q.species].lengths
    if q.chromosome not in lengths:
        q.chromosome = ""
        q.start = 0
    elif q.start:
        width = max(q.size, auto_width(max(lengths.values())))
        q.start = (q.start - 1) // width * width + 1 if q.start <= lengths[q.chromosome] else 0
    if q.page > 1 and s.view.chart != "locations":
        q.page = min(q.page, max(1, math.ceil(len(axes[q.species].coordinates) / PAGE)))


class Locations:
    def __init__(self, s):
        self.s = s
        d = s.study
        obs = d.observed
        idx = d.genome_index
        m = d.matrix
        q = self.q = s.view.locations
        refit = d.refit
        self.paired = bool(refit and q.branch in refit.rows)
        self.delta = np.asarray(m.columns[q.branch])
        mask = np.zeros(len(m.ids), dtype=bool)
        mask[idx.linked] = True
        self.eligible = mask
        if q.gate == "bh":
            mask &= np.asarray(m.adjusted) <= 0.05
        if q.gate == "paired":
            mask &= np.fromiter((k in refit.b.lookup for k in m.ids), bool)
        linked = mask[idx.linked]
        self.family_total = int(mask.sum())
        self.family_gain = int(np.count_nonzero(self.delta[mask] > 0))
        self.family_loss = int(np.count_nonzero(self.delta[mask] < 0))
        self.taxa = {}
        self.slice = {}
        for name in s.full_tip_order:
            axis = idx.axes.get(name)
            got = int(obs.values[idx.observed[linked], obs.index[name]].sum())
            entry = self.taxa[name] = dict(
                taxon=name,
                scope=role(s, q.branch, name),
                out=name in s.out,
                fitted=name in m.counts,
                problem=idx.problems.get(name),
                origin=axis.origin if axis else None,
                declared=axis.declared if axis else None,
                genes=axis.n if axis else None,
                expected=got,
                placed=None,
                unplaced=None,
                gain=None,
                loss=None,
                families=None,
            )
            if not axis:
                continue
            selected = self.slice[name] = np.flatnonzero(mask[axis.families])
            families = axis.families[selected]
            x = self.delta[families]
            entry.update(
                placed=len(selected),
                unplaced=got - len(selected),
                gain=int(np.count_nonzero(x > 0)),
                loss=int(np.count_nonzero(x < 0)),
                families=int(np.unique(families).size),
            )
        self.axis = idx.axes[q.species]
        self.longest = max(self.axis.lengths.values())
        self.minimum = auto_width(self.longest)
        self.width = max(q.size, self.minimum)
        self.chroms = list(self.axis.lengths)
        if q.natural:
            self.chroms.sort(key=natural_key)
        self.bins = {
            k: np.zeros((math.ceil(self.axis.lengths[k] / self.width), 3), dtype=np.int64) for k in self.chroms
        }
        if q.natural and self.chroms != list(self.axis.lengths):
            order = {c: i for i, c in enumerate(self.chroms)}
            selected = self.slice[q.species]
            indices = np.fromiter((order[self.axis.coordinates[i][0]] for i in selected), dtype=np.intp)
            self.slice[q.species] = selected[np.argsort(indices, kind="stable")]
        self.detail = []
        gene_query = q.query.casefold()
        for j in self.slice[q.species]:
            c, rank, gene = self.axis.coordinates[j]
            index = self.axis.families[j]
            value = self.delta[index]
            col = (rank - 1) // self.width
            self.bins[c][col, 0 if value > 0 else 1 if value < 0 else 2] += 1
            if q.chromosome and q.chromosome != c:
                continue
            if q.start and col != (q.start - 1) // self.width:
                continue
            if q.direction != "all" and (
                value == 0 or (value > 0 and q.direction == "loss") or (value < 0 and q.direction == "gain")
            ):
                continue
            if gene_query and gene_query not in gene.casefold() and gene_query not in m.ids[index].casefold():
                continue
            self.detail.append(j)
        if s.view.chart == "locations":
            q.page = min(q.page, self.pages)
        self.scale_up, self.scale_down = (
            max(1, max(int(v[:, k].max()) for v in self.bins.values())) for k in (0, 1)
        )
        self.scale = max(self.scale_up, self.scale_down)
        if not q.separate:
            self.scale_up = self.scale_down = self.scale
        self.seq_page = self.chroms.index(q.chromosome) // SEQUENCES if q.chromosome else 0
        self.visible = self.chroms[self.seq_page * SEQUENCES : (self.seq_page + 1) * SEQUENCES]

    @property
    def pages(self):
        return max(1, math.ceil(len(self.detail) / PAGE))

    def record(self, j):
        d = self.s.study
        branch = self.q.branch
        c, rank, name = self.axis.coordinates[j]
        index = int(self.axis.families[j])
        row = d.matrix.row(index, branch)
        row.update(gene=name, chromosome=c, rank=rank)
        if self.paired and row["family"] in d.refit.b.lookup:
            b = d.refit.b
            row.update(secondary=int(b.columns[branch][b.lookup[row["family"]]]))
        return row

    def info(self):
        from .observed import MEMBERS, anchored
        from .observed import PAGE as FAMILY_PAGE

        q = self.q
        offset = PAGE * (q.page - 1)
        end = min(q.start + self.width - 1, self.axis.lengths[q.chromosome]) if q.start else None
        rows = [self.record(j) for j in self.detail[offset : offset + PAGE]]
        obs = self.s.study.observed
        hits = anchored(self.s.study, q.species, [r["gene"] for r in rows])
        for r in rows:
            i = obs.lookup[r["family"]]
            r["anchored"] = r["gene"] in hits
            r["copies"] = dict(
                family=r["family"],
                page=i // FAMILY_PAGE + 1,
                species=q.species,
                members_page=obs.members(i)[q.species].index(r["gene"]) // MEMBERS + 1,
            )
        return dict(
            taxa=list(self.taxa.values()),
            family_total=self.family_total,
            family_gain=self.family_gain,
            family_loss=self.family_loss,
            paired=self.paired,
            chromosomes=self.chroms,
            visible=self.visible,
            seq_page=self.seq_page + 1,
            seq_pages=math.ceil(len(self.chroms) / SEQUENCES),
            width=self.width,
            minimum=self.minimum,
            scale=self.scale,
            scale_up=self.scale_up,
            scale_down=self.scale_down,
            end=end,
            sequence_pages=[self.chroms[j] for j in range(0, len(self.chroms), SEQUENCES)],
            total=len(self.detail),
            pages=self.pages,
            rows=rows,
        )

    def coverage(self):
        yield ["branch", "branch_key", "gate", *next(iter(self.taxa.values()))]
        for row in self.taxa.values():
            yield [self.q.branch, self.key, self.q.gate, *row.values()]

    @property
    def key(self):
        # Avoid multiplying a large descendant set by every member of a genome.
        b = self.q.branch.encode()
        return self.q.branch if len(b) <= 90 else "sha256:" + sha256(b).hexdigest()

    def records(self, selection=False):
        q = self.q
        yield [
            "branch_key",
            "gate",
            "species",
            "role",
            "outgroup",
            "coordinate_source",
            "chr",
            "rank",
            "gene",
            "family",
            "parent",
            "child",
            "change",
            "family_q",
            "change_B",
        ]
        key = self.key
        for j in self.detail if selection else self.slice[q.species]:
            row = self.record(j)
            yield [
                key,
                q.gate,
                q.species,
                self.taxa[q.species]["scope"],
                q.species in self.s.out,
                self.axis.origin,
                row["chromosome"],
                row["rank"],
                row["gene"],
                row["family"],
                row.get("parent"),
                row.get("child"),
                row["change"],
                row.get("adjusted"),
                row.get("secondary"),
            ]

    def windows(self):
        q = self.q
        yield [
            "branch_key",
            "gate",
            "species",
            "chr",
            "rank_first",
            "rank_last",
            "mapped",
            "gain_members",
            "loss_members",
            "unchanged_members",
        ]
        key = self.key
        for c, rows in self.bins.items():
            for i, (up, down, zero) in enumerate(rows):
                yield [
                    key,
                    q.gate,
                    q.species,
                    c,
                    1 + i * self.width,
                    min((i + 1) * self.width, self.axis.lengths[c]),
                    int(up + down + zero),
                    int(up),
                    int(down),
                    int(zero),
                ]


def location_plot(s):
    from .figures import ticks
    from .scene import GRID, INK, MUTED, PALETTES, PAPER, Scene, fit, tint

    m = s.locations
    q = m.q
    stat = m.taxa[q.species]
    palette = PALETTES[s.view.palette]
    gain = palette[0]
    loss = palette[2] if s.view.palette == "coast" else palette[1]
    step = 60
    y0 = 250
    end = y0 + len(m.visible) * step
    zero = q.gate == "bh" and s.study.matrix.test_info["reported_zero"]
    marker_order = m.axis.origin == "marker_order"
    title = "Distribution of family members by marker order" if marker_order else "Chromosomal distribution of family members"
    fig = Scene(1270, end + (176 if zero else 150), title, s.study.demo)
    node = s.tree.bykey[q.branch]
    tip = ", ".join(node.tips)
    gate = {
        "all": "All matched families",
        "bh": "Family BH-adjusted P ≤ 0.05",
        "paired": "Reconstructed in A and B",
    }[q.gate]
    branch = fig.target("branch-link", q.branch, "Branch to " + tip)
    fig.heading(
        f"CAFE5  /  {gate}  /  {m.family_total:,} families    ·    {m.family_gain:,} expanded    ·    {m.family_loss:,} contracted"
    )
    fig.text(36, 113, "BRANCH TO", 13, MUTED, True)
    fig.text(36, 142, fit(tip, 322, 19), 19, INK, True, hit=branch)
    fig.text(
        381,
        113,
        "EXTANT TAXON   /   " + stat["scope"].upper() + ("   ·   OUT" if stat["out"] else ""),
        13,
        MUTED,
        True,
    )
    fig.text(381, 142, fit(s.study.display(q.species), 325, 19), 19, INK, True, italic=True)
    fig.text(759, 113, "PLACED   /   OBSERVED", 13, MUTED, True)
    fig.text(759, 142, f"{stat['placed']:,}  /  {stat['expected']:,}", 19, INK, True)
    fig.text(1039, 113, "MAPPED MEMBERS", 13, MUTED, True)
    fig.text(1039, 142, f"{stat['gain']:,}", 19, gain, True)
    fig.text(1145, 142, f"{stat['loss']:,}", 19, loss, True)
    fig.line(35, 170, 1235, 170)
    x0, x1 = 205, 990
    xscale = (x1 - x0) / m.longest
    page = f"{m.seq_page + 1} / {math.ceil(len(m.chroms) / SEQUENCES)}"
    fig.text(36, 198, "SEQUENCE   " + page, 13, MUTED, True)
    limits = (
        f"Independent scales    ↑ 0–{m.scale_up:,}    ↓ 0–{m.scale_down:,}"
        if q.separate
        else f"Shared scale    0–{m.scale:,} members"
    )
    label = "Marker order" if marker_order else "Gene order"
    fig.text(x0, 198, f"{label}    /    {m.width:,} ranks per bin    /    {limits}", 14, MUTED, True)
    for x, color, label in ((1028, gain, "EXP."), (1110, loss, "CON."), (1191, INK, "ALL")):
        fig.text(x, 198, label, 13, color, True, "middle")
    marks = sorted({int(k) for k in ticks(m.longest) if k >= 2} | {1})
    for k in marks:
        x = x0 + (k - 1) * xscale
        fig.line(x, y0 - 5, x, end, GRID, 1, True)
        fig.text(x, 224, f"{k:,}", 13, MUTED, False, "middle")
    for j, c in enumerate(m.visible):
        y = y0 + (j + 0.5) * step
        selected = q.chromosome == c
        idx = m.seq_page * SEQUENCES + j
        unit = " marker ranks" if marker_order else " gene ranks"
        seq = fig.target("loc-chr", idx, c + "   /   " + str(m.axis.lengths[c]) + unit)
        if selected:
            fig.rect(29, y - step / 2, 1210, step, tint(gain, 0.06), 4, hit=seq)
        fig.text(36, y, fit(c, 155, 15), 15, gain if selected else INK, True, hit=seq)
        seq_len = m.axis.lengths[c]
        bins = m.bins[c]
        for i, (up, down, zero) in enumerate(bins):
            begin = i * m.width + 1
            last = min((i + 1) * m.width, seq_len)
            x = x0 + xscale * (begin - 1)
            w = xscale * (last - begin + 1)
            total = up + down + zero
            active = selected and q.start == begin
            tag = fig.target(
                "loc-interval",
                f"{idx}:{begin}",
                f"{c}   /   {begin:,}–{last:,}   /   {up:,} exp.   {down:,} con.   {total:,} placed",
            )
            fig.rect(x, y - 24, w, 48, "#FADE9C" if active else PAPER if total else "#E1E7EB", hit=tag)
            for height, direction, color in ((up, -1, gain), (down, 1, loss)):
                if not height:
                    continue
                bar = 22 * int(height) / (m.scale_up if direction < 0 else m.scale_down)
                fig.rect(x + w * 0.045, y - 1 - bar if direction < 0 else y + 1, w * 0.91, bar, color, hit=tag)
            if active:
                fig.line(x, y - 24, x + w, y - 24, INK, 2, hit=tag)
        fig.line(x0, y, x0 + xscale * seq_len, y, "#9FB1B8", 0.8)
        u, v, n = bins.sum(axis=0)
        for x, color, value in ((1028, gain, u), (1110, loss, v), (1191, INK, u + v + n)):
            fig.text(x, y, f"{value:,}", 15, color, True, "middle", hit=seq)
    fig.line(35, end + 14, 1235, end + 14)
    for x, label, color in (
        (36, "Expanded family", gain),
        (270, "Contracted family", loss),
        (530, "No placed members", "#D4DDE2"),
    ):
        fig.rect(x, end + 36, 16, 12, color, 2)
        fig.text(x + 25, end + 43, label, 14, INK, True)
    fig.text(
        1234,
        end + 43,
        "Sampled marker order" if marker_order else ("Anchor IDs only" if m.axis.origin == "anchors" else "Supplied coordinates"),
        14,
        INK,
        True,
        "end",
    )
    fig.text(
        36,
        end + 77,
        "Bars count present-day members of families changing on the selected branch. ALL includes members of unchanged families.",
        14,
        MUTED,
    )
    fig.text(
        36,
        end + 101,
        "The locations cannot identify the original duplicated or lost copies. Empty bins can reflect incomplete mapping.",
        14,
        MUTED,
    )
    note = "Full rank spans from lens." if m.axis.declared else "Rank spans inferred from available records."
    if marker_order:
        note = "Ranks from sampled marker IDs, not bp."
    note += " Counts ignore block and Ks filters. "
    note += (
        "Bar heights are not comparable across directions."
        if q.separate
        else "The same scale applies to both directions within this taxon."
    )
    fig.text(36, end + 125, note, 14, MUTED)
    if zero:
        fig.text(
            36,
            end + 149,
            f"Fit A contains {zero:,} reported zero P values. Check simulation resolution and repeatability before interpreting this screen.",
            14,
            "#935B14",
            True,
        )
    return fig
