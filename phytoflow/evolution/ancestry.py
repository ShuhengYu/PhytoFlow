"""Explicit chromosome-order hypotheses, checked against extant rank tracks.

The tracks are observations or projected intervals. Neither adjacency of two
labels nor a gap between them implies a rearrangement or an ancestral state.
This is an unordered group-neighborhood test, not an orientation test.
"""

from __future__ import annotations

import math
from collections import defaultdict
from typing import NamedTuple

from .text import check, natural_key

PAGE = 8


def bind(s):
    """Resolve exact descendant sets on the full topology, even in ingroup view."""
    v = s.view
    bound = {}
    labels = set()
    for model in v.arrangements:
        check(
            s.tree and model.clade in s.tree.bykey and s.tree.bykey[model.clade].children,
            f"{model.name} 的后代组合不是主树内部节点 / Recheck model clade against the full tree.",
        )
        check(
            model.name not in labels and model.clade not in bound,
            "模型名和绑定节点应分别唯一 / Use a unique name and one model per node.",
        )
        groups = {g for chrom in model.chromosomes for g in chrom.groups}
        missing = groups - s.study.groups.keys()
        check(
            not missing, f"{model.name} 未登记的区块组 / Unknown segment group: {', '.join(sorted(missing))[:128]}"
        )
        bound[model.clade] = model
        labels.add(model.name)
    if bound:
        check(
            "order" in s.study.units.values(),
            "需要基因序号分段 / Add a gene-order track before testing an arrangement.",
        )
        if v.ancestry.selected not in labels:
            v.ancestry.selected = v.arrangements[0].name
            v.ancestry.edge = v.ancestry.row = v.ancestry.page = 1
        s.available.append("ancestry")
    return bound


def candidates(model):
    if model.coverage:
        columns = defaultdict(list)
        for c in model.chromosomes:
            for g in dict.fromkeys(c.groups):
                columns[g].append(c.name)
        return [dict(chrom=" + ".join(names), left=g, right="") for g, names in columns.items()]
    return [dict(chrom=c.name, left=x, right=y) for c in model.chromosomes for x, y in zip(c.groups, c.groups[1:])]


def key(left, right):
    return (left, right) if left < right else (right, left)


class Link(NamedTuple):
    chrom: str
    left: str
    a: int
    b: int
    right: str
    c: int | None
    d: int | None

    @property
    def gap(self):
        return self.c - self.b - 1 if self.right else 0


def unambiguous(bands):
    """Only merge touching intervals bearing exactly the same single label."""
    pending = None
    for start, end, groups in bands:
        group = groups[0] if len(groups) == 1 else None
        if not groups:  # explicitly uncovered
            continue
        if pending:
            if pending[2] and pending[2] == group and start == pending[1] + 1:
                pending = (pending[0], end, group)
                continue
            yield pending
        pending = (start, end, group)
    if pending:
        yield pending


def scan(chromosomes, wanted, minimum, maximum):
    present = set()
    hits = defaultdict(list)
    for chrom in sorted(chromosomes, key=natural_key):
        last = None
        for start, end, group in unambiguous(chromosomes[chrom]):
            # Even an excluded one-rank label or a conflict breaks the chain.
            if not group or end - start + 1 < minimum or start < 1:
                last = None
                continue
            present.add(group)
            if ("", group) in wanted:
                hits["", group].append(Link(chrom, group, start, end, "", None, None))
            if last and 0 <= start - last[2] - 1 <= maximum:
                pair = key(last[0], group)
                if pair in wanted:
                    hits[pair].append(Link(chrom, *last, group, start, end))
            last = (group, start, end)
    return present, hits


def sources(s, projected):
    p = s.projection if projected else None
    for t in s.full_tip_order:
        if not p:
            if t not in s.study.tracks:
                yield t, "", "missing", {}
            elif s.study.units[t] != "order":
                yield t, "", "bp", {}
            elif any(seq[0].start < 1 for seq in s.study.tracks[t].values()):
                yield t, "", "zero", {}
            else:
                yield (
                    t,
                    "",
                    "input",
                    {
                        c: [(r.start, r.end, (r.group,)) for r in records]
                        for c, records in s.study.tracks[t].items()
                    },
                )
        elif t == p.ref:
            yield t, "", "reference", p.reference_bands
        elif p.by_species.get(t):
            for entry in p.by_species[t]:
                yield t, entry["name"], "projection", entry["bands"]
        else:
            yield t, "", "missing", {}


def state(edge, present, links):
    if not edge["right"]:
        return "detected" if links else "insufficient"
    if links:
        return "touching" if any(x.gap == 0 for x in links) else "gap"
    if edge["left"] in present and edge["right"] in present:
        return "apart"
    return "insufficient"


class OrderTest:
    def __init__(self, s):
        self.query = q = s.view.ancestry
        self.models = s.view.arrangements
        self.model = next(m for m in self.models if m.name == q.selected)
        self.edges = candidates(self.model)
        self.projected = s.paint_layer("karyotype") == "reference" and s.view.paint_mode == "groups"
        self.ref = s.view.reference if self.projected else ""
        wanted = {key(e["left"], e["right"]) for m in self.models for e in candidates(m)}
        self.rows = []
        self.members = {m.name: set(s.tree.bykey[m.clade].tips) for m in self.models}
        for taxon, pair, origin, tracks in sources(s, self.projected):
            present, hits = scan(tracks, wanted, q.min_span, q.max_gap)
            self.rows.append(
                dict(
                    taxon=taxon,
                    available=len(tracks),
                    pair=pair,
                    origin=origin,
                    present=present,
                    hits=hits,
                    outgroup=taxon in s.out,
                    descendant=taxon in self.members[self.model.name],
                )
            )
        self._select()

    def _select(self):
        q = self.query
        self.edge = min(len(self.edges), q.edge)
        self.row = min(len(self.rows), q.row)
        e = self.edges[self.edge - 1]
        self.focus = key(e["left"], e["right"])
        self.hits = self.rows[self.row - 1]["hits"].get(self.focus, ())
        self.pages = max(1, math.ceil(len(self.hits) / PAGE))
        self.page = min(self.pages, q.page)

    def info(self):
        rows = []
        e = self.edges[self.edge - 1]
        for row in self.rows:
            hits = row["hits"].get(self.focus, ())
            rows.append(
                {
                    **{k: row[k] for k in ("taxon", "pair", "origin", "outgroup", "descendant")},
                    "sequences": len({h.chrom for h in hits}),
                    "total": len(hits),
                    "ranks": sum(h.b - h.a + 1 for h in hits) if self.model.coverage else None,
                    "touching": None if self.model.coverage else sum(h.gap == 0 for h in hits),
                    "state": state(e, row["present"], hits),
                }
            )
        links = [dict(h._asdict(), gap=h.gap) for h in self.hits[(self.page - 1) * PAGE : self.page * PAGE]]
        return dict(
            model=self.model.name,
            coverage=self.model.coverage,
            edge=self.edge,
            row=self.row,
            edges=self.edges,
            reference=self.ref,
            rows=rows,
            page=self.page,
            pages=self.pages,
            hits=links,
        )

    def counts(self, row):
        for e in self.edges:
            links = row["hits"].get(key(e["left"], e["right"]), ())
            yield "–" if state(e, row["present"], links) == "insufficient" else len({h.chrom for h in links})

    def model_table(self):
        yield ["model", "clade", "source", "test", "chromosome", "position", "group", "start", "end"]
        for model in self.models:
            for c in model.chromosomes:
                for i, g in enumerate(c.groups, 1):
                    yield [
                        model.name,
                        model.clade if i == 1 and c is model.chromosomes[0] else "",
                        model.source if i == 1 and c is model.chromosomes[0] else "",
                        "coverage" if model.coverage else "neighbors",
                        c.name,
                        i,
                        g,
                        *(c.intervals[i - 1] if c.intervals else ["", ""]),
                    ]

    def table(self, coverage=None):
        if coverage is None:
            coverage = self.model.coverage
        if coverage:
            yield from self.coverage_table()
            return
        yield [
            "model",
            "chromosome",
            "left_group",
            "right_group",
            "species",
            "descendant",
            "outgroup",
            "origin",
            "reference",
            "comparison",
            "minimum_span",
            "maximum_unlabeled",
            "left_detected",
            "right_detected",
            "state",
            "distinct_sequences",
            "touching_links",
            "gap_links",
        ]
        for model in self.models:
            if model.coverage:
                continue
            for edge in candidates(model):
                left, right = edge["left"], edge["right"]
                for r in self.rows:
                    present = r["present"]
                    links = r["hits"].get(key(left, right), ())
                    direct = sum(h.gap == 0 for h in links)
                    yield [
                        model.name,
                        edge["chrom"],
                        left,
                        right,
                        r["taxon"],
                        int(r["taxon"] in self.members[model.name]),
                        int(r["outgroup"]),
                        r["origin"],
                        self.ref,
                        r["pair"],
                        self.query.min_span,
                        self.query.max_gap,
                        int(left in present),
                        int(right in present),
                        state(edge, present, links),
                        len({h.chrom for h in links}),
                        direct,
                        len(links) - direct,
                    ]

    def coverage_table(self):
        yield [
            "model",
            "group",
            "species",
            "descendant",
            "outgroup",
            "origin",
            "reference",
            "comparison",
            "minimum_span",
            "state",
            "distinct_sequences",
            "intervals",
            "covered_ranks",
        ]
        for model in self.models:
            if not model.coverage:
                continue
            for edge in candidates(model):
                for r in self.rows:
                    links = r["hits"].get(("", edge["left"]), ())
                    yield [
                        model.name,
                        edge["left"],
                        r["taxon"],
                        int(r["taxon"] in self.members[model.name]),
                        int(r["outgroup"]),
                        r["origin"],
                        self.ref,
                        r["pair"],
                        self.query.min_span,
                        state(edge, r["present"], links),
                        len({h.chrom for h in links}),
                        len(links),
                        sum(h.b - h.a + 1 for h in links),
                    ]

    def links(self, coverage=False):
        # Emit each observed link once even when shared across multiple hypotheses.
        prefix = ["species", "comparison", "origin", "reference", "sequence"]
        yield prefix + (
            ["group", "start", "end"]
            if coverage
            else ["first_group", "start1", "end1", "second_group", "start2", "end2", "unlabeled_ranks"]
        )
        for r in self.rows:
            for group in sorted(r["hits"]):
                if (not group[0]) != coverage:
                    continue
                for h in r["hits"][group]:
                    yield [r["taxon"], r["pair"], r["origin"], self.ref, *(h[:4] if coverage else (*h, h.gap))]


def row_strip(fig, model, x, y, palette):
    """One symbolic model in the node's own row, away from inferred ages."""
    from .scene import INK, fit

    action = fig.target("model-show", model.name, f"{model.name} ? · {model.source}")
    fig.rect(x, y - 17, 297, 34, "#F2EEE6", 5, action)
    fig.text(x + 7, y, fit("? " + model.name, 83, 14), 14, INK, True, hit=action)
    n = len(model.chromosomes)
    step = 166 / n

    def extent(c):
        return c.intervals[-1][1] if c.intervals else len(c.groups)

    unit = 28 / max(extent(c) for c in model.chromosomes)
    for i, c in enumerate(model.chromosomes):
        top = y - extent(c) * unit / 2
        w = min(19, step * 0.78)
        cx = x + 96 + (i + 0.5) * step
        if c.intervals:
            fig.rect(cx - w / 2, top, w, extent(c) * unit, "#DDE5E7", 0, action)
        for j, g in enumerate(c.groups):
            a, b = c.intervals[j] if c.intervals else (j + 1, j + 1)
            position = f"{a:,}–{b:,}" if c.intervals else str(j + 1)
            hit = fig.target("model-show", model.name, f"{model.name} ? · {c.name} · {position} · {g}")
            fig.rect(cx - w / 2, top + (a - 1) * unit, w, (b - a + 1) * unit, palette[g], 0, hit)
    fig.text(x + 289, y, str(n), 15, INK, True, "end", hit=action)


def order_plot(s):
    """Position each adjacency column at the physical join between model tiles."""
    from .scene import GAIN, GRID, INK, MUTED, PAPER, WHITE, Scene, fit, tint
    from .figures import colors

    p = s.ancestry
    m = p.model
    palette = colors(s)
    left, pad = 318, 10
    coverage = m.coverage
    total = len(p.edges) if coverage else sum(len(c.groups) for c in m.chromosomes)
    sep = pad * ((total if coverage else len(m.chromosomes)) - 1)
    width = max(1260, left + 40 + total * (78 if coverage else 52) + sep)
    step = min(165, (width - left - 40 - sep) / total)
    origin = left + (width - left - 40 - total * step - sep) / 2
    height = 46 if len(p.rows) < 15 else 36
    top = 254
    bottom = top + height * len(p.rows)
    fig = Scene(
        width,
        bottom + 151,
        "Ancestral colors  /  track coverage" if coverage else "Ancestral order  /  hypothesis check",
        s.study.demo,
    )
    source = "Projected from " + p.ref if p.projected else "Input rank tracks"
    gap = "" if coverage else f"   /   at most {p.query.max_gap:,} unlabeled ranks"
    fig.heading(
        fit(f"{m.name}   /   {source}   /   all taxa   /   minimum span {p.query.min_span:,}" + gap, width - 77, 15)
    )
    hit = fig.target("model-edit", m.name, m.source)
    fig.text(36, 109, "HYPOTHESIS", 13, MUTED, True, hit=hit)
    fig.text(161, 109, fit(m.source, width - 200, 15), 15, INK, hit=hit)
    fig.text(36, 146, fit(m.name + " ?", 254, 19), 19, INK, True, hit=hit)
    fig.text(36, 173, fit("Clade   " + m.clade.replace("|", " + "), 254, 14), 14, MUTED, hit=hit)
    fig.text(36, 200, f"{len(m.chromosomes)} model chromosomes   /   {total} groups", 14, MUTED)
    fig.text(36, 232, "TAXON   /   SOURCE", 13, MUTED, True)
    fig.text(225, 232, "CLADE", 13, MUTED, True, "middle")
    fig.text(284, 232, "OUT", 13, MUTED, True, "middle")
    fig.line(35, top - 4, width - 35, top - 4, GRID)
    pos = origin
    centers = []
    if coverage:
        for i, e in enumerate(p.edges, 1):
            cx = pos + step / 2
            centers.append(cx)
            g = e["left"]
            action = fig.target("order-edge", i, e["chrom"] + " · " + g)
            fig.rect(pos + 1, 132, step - 2, 24, PAPER, 4, action)
            fig.text(cx, 144, fit(e["chrom"], step - 7, 14), 14, MUTED, True, "middle", hit=action)
            fig.rect(pos + 1, 160, step - 2, 9, palette[g], 2, action)
            fig.text(cx, 187, fit(g, step - 3, 14), 14, INK, True, "middle", hit=action)
            fig.point(cx, 222, 13, INK if i == p.edge else PAPER, action)
            fig.text(cx, 222, str(i), 14, WHITE if i == p.edge else INK, True, "middle", hit=action)
            pos += step + pad
    for c in [] if coverage else m.chromosomes:
        w = step * len(c.groups)
        link = fig.target("model-edit", m.name, f"{c.name} · " + ", ".join(c.groups))
        fig.rect(pos + 1, 132, w - 2, 24, PAPER, 4, link)
        fig.text(pos + w / 2, 144, fit(c.name, w - 7, 14), 14, MUTED, True, "middle", hit=link)
        for j, group in enumerate(c.groups):
            k = pos + j * step
            fig.rect(k + 1, 160, step - 2, 9, palette[group], 2, link)
            fig.text(k + step / 2, 185, fit(group, step - 4, 15), 15, INK, True, "middle", hit=link)
            if j:
                centers.append(k)
                i = len(centers)
                action = fig.target("order-edge", i, f"{c.name} · {c.groups[j - 1]} / {group}")
                col = INK if i == p.edge else MUTED
                fig.line(k, 196, k, 215, col, 1.75, hit=action)
                fig.point(k, 230, 13, col if i == p.edge else PAPER, action)
                fig.text(k, 230, str(i), 14, WHITE if i == p.edge else INK, True, "middle", hit=action)
        pos += w + pad
    gold = "#995A14"
    scale = ("#E3F2F0", "#AFDED7", "#6FBEB4", "#137C78", "#084C52")
    for ri, r in enumerate(p.rows, 1):
        y = top + (ri - 0.5) * height
        name = r["taxon"]
        shade = (
            "#F3F0FB" if r["outgroup"] else "#E8F4F3" if r["origin"] == "reference" else PAPER if ri % 2 else WHITE
        )
        fig.rect(34, y - height / 2 + 1, width - 68, height - 2, shade, 4)
        source = (
            r["pair"]
            or {
                "input": f"{r['available']} input seq.",
                "zero": "Rank 0 · excluded",
                "bp": "bp · excluded",
                "missing": "No track",
                "reference": "Reference",
            }[r["origin"]]
        )
        if not r["pair"] and name.replace("_", " ") != s.study.display(name):
            source = name + " · " + source
        rowhit = fig.target("order-cell", [p.edge, ri], f"{name} · {source}")
        display = s.study.display(name)
        if fit(display, 154, 15) != display and len(display.split()) == 2:
            display = display[0] + ". " + display.split()[1]
        fig.text(42, y - 7, fit(display, 154, 15), 15, INK, True, hit=rowhit)
        fig.text(42, y + 9, fit(source, 155, 12), 12, MUTED, hit=rowhit)
        fig.text(
            225,
            y,
            "IN" if r["descendant"] else "–",
            13,
            INK if r["descendant"] else MUTED,
            True,
            "middle",
            hit=rowhit,
        )
        if r["outgroup"]:
            fig.text(284, y, "OUT", 13, "#674E90", True, "middle", hit=rowhit)
        for i, (cx, e) in enumerate(zip(centers, p.edges), 1):
            links = r["hits"].get(key(e["left"], e["right"]), ())
            n = len({h.chrom for h in links})
            status = state(e, r["present"], links)
            value = str(n) if n else "0" if status == "apart" else "–"
            hue = GAIN if status in ("touching", "detected") else gold if n else MUTED
            ink = WHITE if n else hue
            if coverage and n:
                hue = scale[min(n, len(scale)) - 1]
                ink = INK if n <= 3 else WHITE
            tip = (
                f"{name} · {e['left']} · {n} seq. · {len(links)} spans · {status}"
                if coverage
                else f"{name} · {e['left']} / {e['right']} · {n} seq. · {len(links)} links · {status}"
            )
            action = fig.target("order-cell", [i, ri], tip)
            w = min(72, step - 5)
            h = min(height - 6, 32)
            if i == p.edge and ri == p.row:
                fig.rect(cx - w / 2 - 2, y - h / 2 - 2, w + 4, h + 4, INK, 6, action)
            fig.rect(
                cx - w / 2,
                y - h / 2,
                w,
                h,
                hue if n else tint(MUTED, 0.14) if status == "apart" else WHITE,
                5,
                action,
            )
            fig.text(cx, y, value, 16, ink, True, "middle", hit=action)
            if status == "gap":
                fig.line(cx - w / 2 + 6, y + h / 2 - 4, cx + w / 2 - 6, y + h / 2 - 4, WHITE, 1.4, True, action)
    fig.line(35, bottom + 12, width - 35, bottom + 12, GRID)
    if coverage:
        for i, hue in enumerate(scale, 1):
            cx = 56 + (i - 1) * 46
            fig.rect(cx - 20, bottom + 23, 40, 25, hue, 4)
            fig.text(
                cx, bottom + 36, str(i) if i < len(scale) else "5+", 14, INK if i <= 3 else WHITE, True, "middle"
            )
        fig.text(275, bottom + 36, "Number of distinct target sequences with the label", 15, INK, True)
        fig.text(775, bottom + 36, "–   No qualifying span or missing data", 15, MUTED, True)
        fig.text(
            36,
            bottom + 64,
            "Columns show groups in the supplied model. IN marks descendants. OUT marks study outgroups. The reference is shown for context.",
            15,
            INK,
        )
        fig.text(
            36,
            bottom + 90,
            "Per comparison, count each target sequence once per label. Multiple disconnected intervals may share a label.",
            15,
            MUTED,
        )
        fig.text(
            36,
            bottom + 116,
            "Groups reflect the supplied mapping. Coverage alone cannot establish copy number, fusion or an ancestral arrangement.",
            15,
            MUTED,
        )
        return fig
    for x, hue, text in (
        (36, GAIN, "Touching"),
        (185, gold, "Gaps only"),
        (340, tint(MUTED, 0.14), "0   Both detected, no link"),
    ):
        fig.rect(x, bottom + 29, 15, 15, hue, 3)
        if hue == gold:
            fig.line(x + 2, bottom + 40, x + 13, bottom + 40, WHITE, 1.4, True)
        fig.text(x + 24, bottom + 36, text, 15, INK, True)
    fig.text(605, bottom + 36, "–   One or both undetected, or missing data", 15, MUTED, True)
    fig.text(
        36,
        bottom + 64,
        "Cells count distinct sequences per comparison. IN marks descendants. OUT marks study outgroups. Labels are unordered.",
        15,
        INK,
    )
    fig.text(
        36,
        bottom + 90,
        "A short or ambiguous intervening label interrupts a link. Only empty ranks may be bridged. Reference rows are contextual.",
        15,
        MUTED,
    )
    fig.text(
        36,
        bottom + 116,
        "Track neighborhoods alone cannot establish orientation, ancestral state, fusion or rearrangement.",
        15,
        MUTED,
    )
    return fig
