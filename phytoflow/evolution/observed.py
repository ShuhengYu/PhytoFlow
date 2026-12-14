"""Observed taxon counts, root HOG membership and links to syntenic anchors.

Counts belong to leaves. A missing member in a submitted family is a
recorded zero, not an inference of gene loss. The displayed topology is
independent of any dating and does not provide reconstructed node values.
"""

from __future__ import annotations

import io
import math
from array import array
from functools import cached_property

import numpy as np

from .scene import GRID, INK, MUTED, PALETTES, PAPER, WHITE, Scene, copy_label, fit, tint
from .text import check, label, taxon, text
from .worker import family_counts

PAGE = 12
MEMBERS = 40
TITLES = {
    "all": "All families",
    "single": "One copy per taxon",
    "single_in": "One per ingroup taxon",
    "single_diff": "One per ingroup taxon, exceptions in outgroups",
    "shared": "Present in all taxa",
    "in_only": "Only detected in the ingroup",
    "out_only": "Only detected in outgroups",
    "multiple": "At least one multicopy taxon",
}
ORDERS = {"file": "table order", "total": "total", "range": "range", "coverage": "taxa with copies"}
ROLES = ("single_in", "single_diff", "in_only", "out_only")


class Observed:
    """Compact matrix. Split the full gene lists only for a selected row."""

    def __init__(self, raw, tips, matrix):
        self.ids, self.names, self.parent, self.cells = [], [], [], []
        if raw is not None:
            packed = array("I")

            def record(style, names, fid, counts, row):
                if not self.names:
                    self.names = [taxon(n) for n in names]
                    check(
                        not tips or set(self.names) == set(tips),
                        "家族表必须恰好覆盖全部树叶 / Taxa in the copy table must match all tips.",
                    )
                check(
                    len(self.ids) < 300000 and (len(self.ids) + 1) * len(names) <= 12_000_000,
                    "拷贝数矩阵超过上限 / Use at most 300,000 families and 12 million cells.",
                )
                self.ids.append(label(fid, 160))
                packed.extend(map(int, counts))
                if style == "N0":
                    self.parent.append(label(row[1], 160) if row[1] else "")
                    self.cells.append("\t".join(row[3:]))

            self.kind = family_counts(io.StringIO(text(raw)), None, observe=record)
            self.values = np.frombuffer(packed, dtype=np.uint32).reshape(len(self.ids), len(self.names))
        else:
            self.kind = "CAFE5 counts"
            self.names = list(tips)
            self.ids = list(matrix.ids)
            self.values = np.column_stack([matrix.counts[t] for t in tips])
        self.lookup = {name: i for i, name in enumerate(self.ids)}
        self.index = {name: i for i, name in enumerate(self.names)}
        self.linked = set()
        # Never link by ID alone. CAFE can have a strict subset of rows or tips.
        if matrix.counts:
            overlap = [(self.index[t], matrix.counts[t]) for t in self.names if t in matrix.counts]
            for i, fid in enumerate(self.ids):
                if fid in matrix.lookup and overlap:
                    k = matrix.lookup[fid]
                    check(
                        all(int(self.values[i, j]) == col[k] for j, col in overlap),
                        f"{fid} 在家族表与 CAFE5 末端计数不符 / Conflicting observed and CAFE5 tip counts.",
                    )
                    self.linked.add(fid)

    def members(self, index):
        if not self.cells:
            return {}
        return {
            t: [s.strip() for s in row.split(",")] if row.strip() else []
            for t, row in zip(self.names, self.cells[index].split("\t"))
        }

    def locate(self, name, gene):
        """Reverse lookup without retaining a second, large dictionary of gene IDs."""
        if not gene or name not in self.index:
            return None
        for i, row in enumerate(self.cells):
            if gene in row:
                genes = self.members(i)[name]
                if gene in genes:
                    return dict(
                        family=self.ids[i],
                        page=i // PAGE + 1,
                        species=name,
                        members_page=genes.index(gene) // MEMBERS + 1,
                    )
        return None


def anchored(study, species, genes):
    """Return the subset with exact taxon and member IDs in structural anchors."""
    pending = set(genes)
    if not pending:
        return set()
    for pair in study.pairs.values():
        a, b = pair.left == species, pair.right == species
        if not (a or b):
            continue
        for block in pair.blocks:
            for anchor in block.anchors:
                if a:
                    pending.discard(anchor.g1)
                if b:
                    pending.discard(anchor.g2)
            if not pending:
                break
        if not pending:
            break
    return set(genes) - pending


class Copies:
    def __init__(self, s):
        self.s = s
        self.data = d = s.study.observed
        q = s.view.copies
        self.taxa = [t for t in (s.tip_order or s.study.taxa) if t in d.index]
        self.out = [i for t, i in d.index.items() if t in s.out]
        self.inside = [i for t, i in d.index.items() if t not in s.out]
        values = d.values
        low, high = values.min(axis=1), values.max(axis=1)
        masks = {
            "all": np.ones(len(values), dtype=bool),
            "single": (low == 1) & (high == 1),
            "shared": low > 0,
            "multiple": high > 1,
        }
        if self.inside and self.out:
            inner = values[:, self.inside]
            has_in = inner.any(axis=1)
            has_out = values[:, self.out].any(axis=1)
            masks.update(single_in=(inner == 1).all(axis=1), in_only=has_in & ~has_out, out_only=has_out & ~has_in)
        elif q.subset in ROLES:
            q.subset, q.page, q.family = "all", 1, ""
        self.stats = {k: int(v.sum()) for k, v in masks.items()}
        # The two totals in the original ZIP already determine this mask's
        # size. Keep the /1 replay checks identical for older saved studies.
        self.exceptions = None
        if "single_in" in masks:
            masks["single_diff"] = masks["single_in"] & ~masks["single"]
            self.exceptions = self.stats["single_in"] - self.stats["single"]
        selected = masks[q.subset].copy()
        restrictions = []
        for name, (lo, hi) in sorted(q.limits.items()):
            check(name in d.index, f"{name} · 拷贝数筛选物种不在表内 / Taxon absent from the copy matrix.")
            counts = values[:, d.index[name]]
            if lo is not None:
                selected &= counts >= lo
            if hi is not None:
                selected &= counts <= hi
            text_value = str(lo) if lo == hi else f"{lo if lo is not None else 0}–{hi if hi is not None else '∞'}"
            restrictions.append(f"{name} {text_value}")
        self.criteria = " · ".join(restrictions)
        self.profile_size = int(selected.sum())
        matches = np.flatnonzero(selected)
        if q.query:
            target = label(q.query, 160).casefold()
            matches = np.array(
                [
                    i
                    for i in matches
                    if target in d.ids[i].casefold()
                    or (d.cells and (target in d.parent[i].casefold() or target in d.cells[i].casefold()))
                ],
                dtype=np.intp,
            )
        # Sort and filter against the full matrix even when outgroups are hidden.
        if q.order != "file":
            if q.order == "range":
                score = high - low
            elif q.order == "total":
                score = values.sum(axis=1)
            else:
                score = np.count_nonzero(values, axis=1)
            matches = matches[np.argsort(-score[matches].astype(np.int64), kind="stable")]
        self.matches = matches
        self.pages = max(1, math.ceil(len(matches) / PAGE))
        self.selected = d.lookup.get(q.family, -1)
        # An explicit family survives a filter change even when its page changes.
        # Page navigation clears the family and selects the first result on that page.
        if self.selected >= 0:
            found = np.flatnonzero(matches == self.selected)
            if len(found):
                q.page = int(found[0]) // PAGE + 1
        q.page = min(q.page, self.pages)
        self.rows = [int(i) for i in matches[(q.page - 1) * PAGE : q.page * PAGE]]
        self.members = {}
        self.member_pages = 1
        if not self.rows:
            q.family = q.species = ""
            q.members_page = 1
            self.selected = -1
            return
        fresh = self.selected not in self.rows
        if fresh:
            self.selected = self.rows[0]
            q.family = d.ids[self.selected]
            q.members_page = 1
        self.members = d.members(self.selected)
        if fresh or q.species not in self.taxa:
            q.species = max(self.taxa, key=lambda t: self.value(t, self.selected))
            q.members_page = 1
            if q.query and self.members:
                target = q.query.casefold()
                hit = next(
                    ((t, j) for t in self.taxa for j, g in enumerate(self.members[t]) if target in g.casefold()),
                    None,
                )
                if hit:
                    q.species, j = hit
                    q.members_page = j // MEMBERS + 1
        self.member_pages = max(1, math.ceil(len(self.members.get(q.species, [])) / MEMBERS))
        q.members_page = min(self.member_pages, q.members_page)

    def value(self, taxon, i):
        return int(self.data.values[i, self.data.index[taxon]])

    def page_for(self, family):
        return self.data.lookup[family] // PAGE + 1

    @property
    def has_grid(self):
        return sum(map(len, self.members.values())) >= 2 and any(
            p.source in ("collinearity", "MCScanX") for p in self.s.study.pairs.values()
        )

    @cached_property
    def genes(self):
        """Only exact gene IDs in a matching species have a link to a local view."""
        q = self.s.view.copies
        genes = self.members.get(q.species, [])[(q.members_page - 1) * MEMBERS : q.members_page * MEMBERS]
        if not genes:
            return []
        found = anchored(self.s.study, q.species, genes)
        return [dict(id=g, linked=g in found) for g in genes]

    def info(self):
        d = self.data
        q = self.s.view.copies
        i = self.selected
        return dict(
            kind=d.kind,
            stats={**self.stats, "single_diff": self.exceptions} if self.exceptions is not None else self.stats,
            matched=len(self.matches),
            pages=self.pages,
            ids=[d.ids[k] for k in self.rows],
            taxa=self.taxa,
            all_taxa=d.names,
            all_counts=d.values[i].tolist() if i >= 0 else [],
            criteria=self.criteria,
            profile_size=self.profile_size,
            members=bool(d.cells),
            has_grid=self.has_grid,
            member_pages=self.member_pages,
            genes=self.genes if self.s.view.chart == "copies" else [],
            trace=q.family in d.linked,
            parent=d.parent[i] if d.parent and i >= 0 else "",
            counts=[self.value(t, i) for t in self.taxa] if i >= 0 else [],
        )

    def criteria_table(self):
        yield ["taxon", "outgroup", "min_copies", "max_copies"]
        for name in self.data.names:
            limits = self.s.view.copies.limits.get(name, (None, None))
            yield [name, name in self.s.out, *limits]

    def records(self):
        """All matching families and all input taxa. This is not the visible page."""
        d = self.data
        yield ["family", "parent_OG", *d.names]
        for i in self.matches:
            yield [d.ids[i], d.parent[i] if d.parent else "", *d.values[i].tolist()]


def copy_plot(s):
    cp = s.copies
    d, q = cp.data, s.view.copies
    taxa, rows = cp.taxa, cp.rows
    if rows and q.focus:
        rows = [cp.selected]
    height = 42 if len(taxa) <= 14 else 35 if len(taxa) <= 32 else 30
    bottom = 167 + height * len(taxa)
    cols = 4
    lines = math.ceil(len(rows) / cols)
    color, other, _, outer = PALETTES[s.view.palette][:4]
    fig = Scene(1280, bottom + 130 + max(lines, 1) * 27, "Gene family copy numbers", s.study.demo)
    coverage = f"{len(taxa)} of {len(d.names)} taxa" if s.view.ingroup_only else f"{len(taxa)} taxa"
    if q.focus:
        coverage += " / single-family view"
    query = " / search: " + q.query if q.query else ""
    fig.heading(
        fit(
            f"{d.kind} / {coverage} / {TITLES[q.subset]} / {len(cp.matches):,} of {len(d.ids):,} families"
            f" / {ORDERS[q.order]} / page {q.page} of {cp.pages}{query}",
            1190,
            15,
        )
    )
    if not rows:
        fig.text(38, 119, "No families match this search and selection.", 18, INK, True)
        return fig

    levels = [PAPER, tint(color, 0.20), tint(color, 0.47), color, other]
    text_colors = [MUTED, INK, INK, WHITE, WHITE]
    fig.text(36, 111, "LEAF COUNTS", 14, MUTED, True)
    if cp.criteria:
        fig.text(1242, 111, fit("Copy filter   /   " + cp.criteria, 619, 14), 14, INK, True, "end")
    for i, t in enumerate(("0", "1", "2", "3–5", "6+")):
        x = 169 + 63 * i
        fig.rect(x, 101, 21, 19, levels[i], 3)
        fig.text(x + 27, 111, t, 14, INK, True)
    fig.text(36, 148, "TOPOLOGY" if s.tree else "TABLE ORDER", 13, MUTED, True)
    fig.text(293, 148, "TAXON", 13, MUTED, True)
    if s.out and not s.view.ingroup_only:
        fig.point(530, 111, 4.5, outer)
        fig.text(541, 111, "OUT", 13, outer, True)
    left = 514
    gap = min(106, (1244 - left) / len(rows))
    detail_x = left + gap * len(rows) + 18
    detail_w = 1242 - detail_x
    if detail_w >= 270:
        limit = max(cp.value(t, cp.selected) for t in taxa)
        info = "MEMBERS" if d.cells else f"COPIES  /  0 – {limit:,}"
        fig.text(detail_x, 148, fit(f"{info}   ·   {q.family}", detail_w, 14), 14, MUTED, True)
    ys = {t: 167 + (i + 0.5) * height for i, t in enumerate(taxa)}
    for k, t in enumerate(taxa):
        y = ys[t]
        if t in s.out or t == q.species or k % 2 == 0:
            fig.rect(
                34,
                y - height / 2 + 1,
                1212,
                height - 2,
                tint(outer, 0.09) if t in s.out else tint(color, 0.08) if t == q.species else "#F8FAFB",
                5,
            )
        if t == q.species:
            fig.rect(34, y - height / 2 + 2, 4, height - 4, color, 2)
        if not s.tree:
            fig.text(51, y, str(k + 1), 14, MUTED)
        fig.point(278, y, 4, outer if t in s.out else color)
        fig.text(
            293,
            y,
            fit(s.study.display(t), 203, 15),
            15,
            outer if t in s.out else INK,
            t == q.species,
            italic=t in s.study.labels,
        )
    if s.tree:
        # Cladogram only. Avoid substitution-length or time implications here.
        heights = {}
        for n in reversed(list(s.root.walk())):
            heights[n.key] = 1 + max(heights[c.key] for c in n.children) if n.children else 0

        def visit(n):
            if not n.children:
                return 275, ys[n.name]
            tips = [visit(c) for c in s.children[n]]
            x = 275 - 223 * heights[n.key] / heights[s.root.key]
            low, high = min(p[1] for p in tips), max(p[1] for p in tips)
            fig.line(x, low, x, high, INK, 1.45)
            for cx, cy in tips:
                fig.line(x, cy, cx, cy, INK, 1.45)
            return x, (low + high) / 2

        visit(s.root)
    for j, i in enumerate(rows):
        x = left + gap * j
        fid = d.ids[i]
        active = i == cp.selected
        slot = cp.rows.index(i)
        tag = fig.target("copy-column", slot, fid)
        fig.rect(x + 2, 132, gap - 5, 28, INK if active else tint(other, 0.11), 5, tag)
        fig.text(x + gap / 2, 146, f"{j + 1:02d}", 15, WHITE if active else INK, True, "middle", hit=tag)
        for k, t in enumerate(taxa):
            y = ys[t]
            v = cp.value(t, i)
            level = v if v <= 2 else 3 if v <= 5 else 4
            tag = fig.target("copy-cell", [slot, k], f"{fid} · {t} · {copy_label(v)}")
            if active and t == q.species:
                fig.rect(x, y - height / 2 + 1, gap - 1, height - 2, INK, 5, tag)
            fig.rect(x + 2, y - height / 2 + 3, gap - 5, height - 6, levels[level], 4, tag)
            size = min(16, int((gap - 11) / max(1, 0.64 * len(str(v)))))
            fig.text(x + gap / 2, y, str(v), size, text_colors[level], v > 0, "middle", hit=tag)
            if detail_w >= 270 and active:
                if d.cells:
                    genes = cp.members[t]
                    title = ", ".join(genes[:10]) if genes else "—"
                    if len(genes) > 10:
                        title += f"  +{len(genes) - 10}"
                    fig.text(
                        detail_x, y, fit(title, detail_w, 15), 15, INK if genes else MUTED, t == q.species, hit=tag
                    )
                else:
                    fig.rect(detail_x, y - 5, detail_w, 10, GRID, 3, tag)
                    if v:
                        fig.rect(detail_x, y - 5, detail_w * v / limit, 10, outer if t in s.out else color, 3, tag)
        a, b = 38 + 302 * (j % cols), bottom + 58 + 27 * (j // cols)
        fig.text(a, b, f"{j + 1:02d}", 14, color, True)
        fig.text(a + 32, b, fit(fid, 252, 15), 15, INK, active, hit=fig.target("copy-column", slot, fid))
    fig.line(35, bottom + 10, 1245, bottom + 10, GRID)
    fig.text(38, bottom + 31, "FAMILY KEY", 13, MUTED, True)
    fig.text(
        37,
        fig.h - 51,
        fit(
            f"Selected   {q.family}   /   {q.species}   /   {copy_label(cp.value(q.species, cp.selected))}",
            1190,
            15,
        ),
        15,
        INK,
        True,
    )
    scope = "Reconstructed families only." if d.kind == "CAFE5 counts" else "Input families."
    fig.text(
        37,
        fig.h - 23,
        f"{scope} Filters use the full table. Zeros do not establish losses. No ancestral counts are inferred here.",
        14,
        MUTED,
    )
    return fig
