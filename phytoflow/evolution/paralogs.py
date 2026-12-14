"""Trace within-HOG self anchors across a focal clade and its controls.

The unit is an unordered pair of different member IDs in one species. A
shared numerical window is only a selection. Neither a similar Ks nor a
reconstructed count change assigns a pair to an ancestral duplication.
"""

from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import dataclass

import numpy as np

from .scene import INK, MUTED, PALETTES, PAPER, WHITE, Scene, copy_label, fit, tint
from .text import label

ROWS = 12
COLS = 9
DETAIL = 5


def named(pair):
    return pair.self_pair and pair.source in ("collinearity", "MCScanX") and any(b.anchors for b in pair.blocks)


def available(s):
    return bool(
        s.contrast
        and s.study.observed
        and s.study.observed.cells
        and named(s.samples[s.contrast.event["source"]].pair)
    )


def plan(s, q):
    """Pin the event source. Require a choice between compatible alternatives."""
    src = s.samples[s.contrast.event["source"]].pair
    choices = defaultdict(list)
    present = set()
    for sample in s.samples.values():
        p = sample.pair
        if named(p):
            present.add(p.left)
            if p.method == src.method:
                choices[p.left].append(p.name)
    q.sources = {t: k for t, k in q.sources.items() if k in choices.get(t, ()) and t != src.left}
    result = {}
    for t in s.full_tip_order:
        eligible = choices[t]
        pick = src.name if t == src.left else eligible[0] if len(eligible) == 1 else q.sources.get(t, "")
        reason = "" if pick else "choose" if eligible else "method" if t in present else "missing"
        result[t] = dict(name=pick, options=eligible, reason=reason, source=t == src.left)
    return src, result


@dataclass(slots=True)
class Link:
    block: object
    anchor: object
    sampled: bool
    overlap: int = 1

    @property
    def ks(self):
        return self.anchor.ks if self.sampled else None

    def detail(self, lo, hi):
        b, a = self.block, self.anchor
        state = (
            "unsampled"
            if not self.sampled
            else "unestimated"
            if self.ks is None
            else "hit"
            if lo <= self.ks <= hi
            else "outside"
        )
        return dict(
            gene1=a.g1,
            chr1=b.c1,
            rank1=a.x,
            gene2=a.g2,
            chr2=b.c2,
            rank2=a.y,
            ks=self.ks,
            state=state,
            block=b.id,
            block_p=b.filter_p,
            blocks=self.overlap,
        )


def trace(d, sample):
    """Return unique same-family links and an accounting of excluded pairs."""
    p = sample.pair
    ids, locations = {}, {}
    pairs = {}
    diagonal = duplicates = 0
    for b in sample.blocks.values():
        sampled = p.sampled is None or b.id in p.sampled
        for a in b.anchors:
            for name, pos in [(a.g1, (b.c1, a.x)), (a.g2, (b.c2, a.y))]:
                if ids.setdefault(name, pos) != pos or locations.setdefault(pos, name) != name:
                    return {}, dict(reason="coordinates")
            if a.g1 == a.g2:
                diagonal += 1
                continue
            key = (a.g1, a.g2) if a.g1 < a.g2 else (a.g2, a.g1)
            if key in pairs:
                prev = pairs[key]
                duplicates += 1
                prev.overlap += 1
                if sampled and not prev.sampled:
                    # Retain a selected block if an incidental overlap in an
                    # unselected block was encountered first.
                    prev.block, prev.anchor, prev.sampled = b, a, True
                continue
            pairs[key] = Link(b, a, sampled)
    del locations
    column = d.index[p.left]
    by_gene = {}
    for i, row in enumerate(d.cells):
        if d.values[i, column]:
            for member in row.split("\t")[column].split(","):
                g = member.strip()
                if g in ids:
                    by_gene[g] = i
    groups = defaultdict(list)
    absent = disjoint = within = 0
    for (a, b), link in pairs.items():
        i, j = by_gene.get(a), by_gene.get(b)
        if i is None or j is None:
            absent += 1
        elif i != j:
            disjoint += 1
        else:
            groups[i].append(link)
            within += 1
    return dict(groups), dict(
        blocks=len(sample.blocks),
        anchors=sample.anchors,
        subset=p.subset,
        diagonal=diagonal,
        duplicates=duplicates,
        unique=len(pairs),
        members=len(ids),
        matched=len(by_gene),
        unmatched=absent,
        different=disjoint,
        within=within,
        families=len(groups),
    )


def inventory(s, choices):
    return {k: trace(s.study.observed, s.samples[k]) for t, item in sorted(choices.items()) if (k := item["name"])}


def status(hits, scored, unsampled, n):
    if hits:
        return "hit"
    if not n:
        return "no_pair"
    if not scored:
        return "unsampled" if unsampled == n else "unestimated"
    return "outside" if scored == n else "partial"


def family_cell(pairs, low, high):
    n = len(pairs)
    unsampled = sum(not r.sampled for r in pairs)
    valid = sum(r.ks is not None for r in pairs)
    hits = sum(r.ks is not None and low <= r.ks <= high for r in pairs)
    return dict(
        state=status(hits, valid, unsampled, n),
        pairs=n,
        hits=hits,
        scored=valid,
        unsampled=unsampled,
        unestimated=n - valid - unsampled,
    )


class ParalogIndex:
    """Compact totals with sparse lists of within-family pairs. No branch assignment."""

    def __init__(self, s, choices, raw):
        event = s.contrast.event
        low, high = event["interval"]
        d = s.study.observed
        self.entries = {}
        self.details = {}
        self.meta = {}
        self.inside = set(s.tree.bykey[event["branch"]].tips)
        shape = len(d.ids)
        self.desc = np.zeros(shape, dtype=np.int16)
        self.other = np.zeros_like(self.desc)
        self.pairs = np.zeros(shape, dtype=np.int32)
        self.total = np.zeros_like(self.pairs)
        self.scored = np.zeros_like(self.pairs)
        self.unsampled = np.zeros_like(self.pairs)
        for t, item in choices.items():
            if not item["name"]:
                continue
            groups, meta = raw[item["name"]]
            self.entries[t] = groups
            self.meta[t] = dict(meta)
            if "reason" in meta:
                continue
            cells = self.details[t] = {}
            tally = self.desc if t in self.inside else self.other
            valid = hits = unsampled = families = 0
            for i, links in groups.items():
                cell = cells[i] = family_cell(links, low, high)
                found = bool(cell["hits"])
                tally[i] += int(found)
                families += found
                valid += cell["scored"]
                hits += cell["hits"]
                unsampled += cell["unsampled"]
                self.total[i] += cell["hits"]
                self.pairs[i] += cell["pairs"]
                self.scored[i] += cell["scored"]
                self.unsampled[i] += cell["unsampled"]
            self.meta[t].update(
                scored=valid,
                hits=hits,
                hit_families=families,
                unsampled=unsampled,
                unestimated=meta["within"] - valid - unsampled,
            )
        a, b = self.desc, self.other
        self.filters = {
            "descendant": a > 0,
            "shared": a >= 2,
            "all_descendants": a == len(self.inside),
            "controls": b > 0,
            "paired": self.pairs > 0,
            "all": np.ones(shape, dtype=bool),
        }
        self.sizes = {key: int(mask.sum()) for key, mask in self.filters.items()}
        m = s.study.matrix
        self.changes = {}
        self.edge = event["branch"]
        if self.edge in m.columns:
            for fid in d.linked:
                self.changes[d.lookup[fid]] = m.columns[self.edge][m.lookup[fid]]
        self.paired_hits = sum(int(self.desc[i]) > 0 for i in self.changes)
        self.rises = sum(int(self.desc[i]) > 0 and v > 0 for i, v in self.changes.items())


CONTROL_CLASSES = ("hit", "complete", "incomplete", "some", "none", "few", "unavailable")
CONTROL_TEXT = {
    "hit": "At least one hit",
    "complete": "All tips, full scores",
    "incomplete": "All tips, partial scores",
    "some": "Some taxa scored",
    "none": "No scores, ≥ 2 copies",
    "few": "All < 2 copies",
}
CONTROL_SCOPE = {
    "outside": "All non-descendants",
    "outgroups": "Project outgroups outside clade",
    "sisters": "Sister tips",
    "custom": "Selected non-descendants",
}


def control_species(s, index, q):
    """Controls never include descendants, including when a focal clade is itself outside the ingroup."""
    tips = set(s.full_tip_order) - index.inside
    sisters = set(s.tree.bykey[index.edge].parent.tips) - index.inside
    selected = {"outside": tips, "outgroups": tips & s.out, "sisters": sisters, "custom": set(q.selected_controls)}[
        q.controls
    ]
    missing = sorted(selected - tips)
    # An old selection can become invalid after editing a branch. Never silently shrink the denominator.
    return ([] if missing else [t for t in s.full_tip_order if t in selected]), missing, sisters


class ControlCounts:
    """One value per family and tip, independent of the visible taxa, sorting and page."""

    def __init__(self, d, index, taxa):
        n = len(taxa)
        self.n = n
        self.multi, self.anchored, self.scored, self.complete, self.hits = np.zeros((5, len(d.ids)), dtype=np.int16)
        for t in taxa:
            self.multi += d.values[:, d.index[t]] >= 2
            for i, c in index.details.get(t, {}).items():
                self.anchored[i] += 1
                self.scored[i] += int(c["scored"] > 0)
                self.complete[i] += int(c["pairs"] == c["scored"])
                self.hits[i] += int(c["hits"] > 0)
        self.codes = np.full(len(d.ids), CONTROL_CLASSES.index("unavailable"), dtype=np.uint8)
        if n:
            for key, mask in (
                ("few", self.multi == 0),
                ("none", self.multi > 0),
                ("some", self.scored > 0),
                ("incomplete", self.scored == n),
                ("complete", self.complete == n),
                ("hit", self.hits > 0),
            ):
                self.codes[mask] = CONTROL_CLASSES.index(key)

    def distribution(self, indices):
        parts = np.bincount(self.codes[indices], minlength=len(CONTROL_CLASSES))
        return dict(zip(CONTROL_CLASSES, parts.tolist(), strict=True))

    def row(self, i):
        return dict(
            control_n=self.n,
            control_multicopy=int(self.multi[i]),
            control_anchored=int(self.anchored[i]),
            control_scored=int(self.scored[i]),
            control_complete=int(self.complete[i]),
            control_hits=int(self.hits[i]),
            control_class=CONTROL_CLASSES[self.codes[i]],
        )


class Paralogs:
    def __init__(self, s):
        self.s = s
        self.d = d = s.study.observed
        self.event = event = s.contrast.event
        self.q = q = s.view.paralogs if s.view.chart == "paralogs" else s.view.paralogs.model_copy()
        self.src, choices = plan(s, q)
        self.taxa = list(choices)
        self.lo, self.hi = event["interval"]
        names = tuple(sorted(r["name"] for r in choices.values() if r["name"]))
        key = (s.block_key, names)
        raw = s.study.reuse("self_family_inventory", key, lambda: inventory(s, choices))
        self.index = a = s.study.reuse(
            "self_family_window", (key, event["branch"], self.lo, self.hi), lambda: ParalogIndex(s, choices, raw)
        )
        roles = {r["taxon"]: r["role"] for r in s.contrast.rows}
        self.meta = {t: dict(taxon=t, role=roles[t], outgroup=t in s.out, **item) for t, item in choices.items()}
        for t, meta in a.meta.items():
            self.meta[t].update(meta)
        self.controls, self.missing, sisters = control_species(s, a, q)
        for t, m in self.meta.items():
            m.update(control=t in self.controls, sister=t in sisters)
        self.audit = s.study.reuse(
            "self_family_controls",
            (key, event["branch"], self.lo, self.hi, tuple(sorted(self.controls))),
            lambda: ControlCounts(d, a, self.controls),
        )
        if not a.changes:
            q.change = "all"
        mask = a.filters[q.subset]
        phrase = label(q.query, 160).casefold() if q.query else ""

        def keep(i):
            v = a.changes.get(i)
            return (
                q.change == "all"
                or q.change == ("unlinked" if v is None else "gain" if v > 0 else "loss" if v < 0 else "flat")
            ) and (not phrase or phrase in d.ids[i].casefold())

        found = np.flatnonzero(mask)
        if q.change != "all" or phrase:
            found = np.asarray([i for i in found if keep(i)], dtype=np.intp)
        self.before = len(found)
        self.distribution = self.audit.distribution(found)
        self.all_hits = self.audit.distribution(a.filters["all_descendants"])
        if q.control_state != "all":
            found = found[self.audit.codes[found] == CONTROL_CLASSES.index(q.control_state)]
        self.retained = np.zeros(len(d.ids), dtype=bool)
        self.retained[found] = True
        # Stable import order after descendant breadth and unique pair hits.
        self.matches = found[np.lexsort((-a.total[found], -a.desc[found]))]
        self.pages = max(1, math.ceil(len(self.matches) / ROWS))
        self.seq_pages = math.ceil(len(choices) / COLS)
        if q.seq_page > self.seq_pages:
            q.seq_page = 1
        if q.page > self.pages:
            q.page = 1
        self.visible = self.taxa[(q.seq_page - 1) * COLS : q.seq_page * COLS]
        self.shown = self.matches[(q.page - 1) * ROWS : q.page * ROWS].tolist()
        i = d.lookup.get(q.family)
        if i not in self.shown:
            i = self.shown[0] if self.shown else None
            q.family = d.ids[i] if i is not None else ""
            q.pair_page = 1
        self.selected = i
        if q.species not in self.visible:
            q.species = self.src.left if self.src.left in self.visible else self.visible[0]
            q.pair_page = 1
        pairs = a.entries.get(q.species, {}).get(i, ())
        self.pair_pages = max(1, math.ceil(len(pairs) / DETAIL))
        if q.pair_page > self.pair_pages:
            q.pair_page = 1
        self.details = [
            r.detail(self.lo, self.hi)
            for r in sorted(
                pairs,
                key=lambda r: (
                    not (r.ks is not None and self.lo <= r.ks <= self.hi),
                    r.ks is None,
                    not r.sampled,
                    r.anchor.g1,
                    r.anchor.g2,
                ),
            )[(q.pair_page - 1) * DETAIL : q.pair_page * DETAIL]
        ]
        self.anchored = a.sizes["paired"]
        self.paired_hits = a.paired_hits
        self.rises = a.rises

    def cell(self, i, t):
        copies = int(self.d.values[i, self.d.index[t]])
        cell = self.index.details.get(t, {}).get(i)
        if cell:
            return dict(taxon=t, copies=copies, **cell)
        state = "unavailable" if self.meta[t]["reason"] else "single" if copies < 2 else "no_pair"
        value = None if state == "unavailable" else 0
        return dict(
            taxon=t,
            copies=copies,
            state=state,
            pairs=value,
            hits=value,
            scored=value,
            unsampled=value,
            unestimated=value,
        )

    def row(self, i):
        a = self.index
        return dict(
            family=self.d.ids[i],
            descendants=int(a.desc[i]),
            controls=int(a.other[i]),
            change=a.changes.get(i),
            pairs=int(a.pairs[i]),
            hits=int(a.total[i]),
            scored=int(a.scored[i]),
            unsampled=int(a.unsampled[i]),
            unestimated=int(a.pairs[i] - a.scored[i] - a.unsampled[i]),
            **self.audit.row(i),
            retained=bool(self.retained[i]),
        )

    def info(self):
        s, q = self.s, self.q
        row = None
        if self.selected is not None:
            i = self.selected
            row = dict(
                **self.row(i),
                cell=self.cell(i, q.species),
                details=self.details,
                copies_page=s.copies.page_for(q.family),
            )
            if row["change"] is not None:
                m = s.study.matrix
                row["fit"] = m.row(m.lookup[q.family], self.event["branch"])
            b = s.study.refit
            if b and row["change"] is not None and self.event["branch"] in b.rows and q.family in b.b.lookup:
                row["refit"] = b.b.row(b.b.lookup[q.family], self.event["branch"])
        return dict(
            name=self.event["name"],
            branch=self.event["branch"],
            interval=self.event["interval"],
            source=self.src.name,
            method=self.src.method,
            descendants=len(self.index.inside),
            sizes=self.index.sizes,
            linked=len(self.index.changes),
            linked_hits=int(self.paired_hits),
            gains=int(self.rises),
            taxa=list(self.meta.values()),
            visible=self.visible,
            total=len(self.matches),
            pages=self.pages,
            seq_pages=self.seq_pages,
            page_size=COLS,
            pair_pages=self.pair_pages,
            audit=dict(
                controls=self.controls,
                invalid=self.missing,
                before=self.before,
                counts=self.distribution,
                all_descendants=self.all_hits,
            ),
            selected=row,
        )

    def coverage(self):
        fields = (
            "taxon",
            "role",
            "outgroup",
            "name",
            "source",
            "reason",
            "subset",
            "blocks",
            "anchors",
            "diagonal",
            "duplicates",
            "unique",
            "members",
            "matched",
            "unmatched",
            "different",
            "within",
            "families",
            "unsampled",
            "unestimated",
            "scored",
            "hits",
            "hit_families",
        )
        yield ["event", "branch", "ks_min", "ks_max", "ks_method", *fields, "sister", "selected_control"]
        for m in self.meta.values():
            yield [
                self.event["name"],
                self.event["branch"],
                self.lo,
                self.hi,
                self.src.method,
                *(m.get(k) for k in fields),
                m["sister"],
                m["control"],
            ]

    def control_table(self):
        yield [
            "event",
            "branch",
            "controls",
            "control_n",
            "control_class",
            "all_descendants_hit",
            "after_scope_change_search",
            "retained",
            "active_filter",
        ]
        for name in CONTROL_CLASSES:
            n = self.distribution[name]
            yield [
                self.event["name"],
                self.event["branch"],
                self.q.controls,
                len(self.controls),
                name,
                self.all_hits[name],
                n,
                n if self.q.control_state in ("all", name) else 0,
                self.q.control_state,
            ]

    def families(self, selected=False):
        yield [
            "family",
            "hit_descendants",
            "hit_controls",
            "CAFE_change",
            "pairs",
            "hits",
            "scored",
            "unsampled",
            "unestimated",
            "control_n",
            "control_multicopy",
            "control_anchored",
            "control_scored",
            "control_complete",
            "control_hits",
            "control_class",
            "retained",
        ]
        for i in self.matches if selected else range(len(self.d.ids)):
            yield list(self.row(i).values())

    def records(self, selected=False):
        """Every unordered within-HOG pair, once, including unknown Ks."""
        yield [
            "family",
            "taxon",
            "comparison",
            "gene1",
            "chr1",
            "rank1",
            "gene2",
            "chr2",
            "rank2",
            "ks",
            "state",
            "representative_block",
            "block_filter_p",
            "supporting_blocks",
            "CAFE_change",
        ]
        for t, m in self.meta.items():
            groups = self.index.entries.get(t, {})
            for i in self.matches if selected else sorted(groups):
                for link in groups.get(i, ()):
                    yield [
                        self.d.ids[i],
                        t,
                        m["name"],
                        *link.detail(self.lo, self.hi).values(),
                        self.index.changes.get(i),
                    ]


def control_strip(canvas, p, hue, blue, orange):
    q = p.q
    if not p.controls:
        title = "Review the control set after editing the clade." if p.missing else "No control taxa in this set."
        canvas.rect(34, 177, 1280, 74, PAPER, 6)
        canvas.text(48, 203, title, 17, INK, True)
        canvas.text(
            48,
            231,
            "No family is classified as a negative control. Select other taxa or use all non-descendants.",
            15,
            MUTED,
        )
        return
    hit = p.distribution["hit"]
    title = f"{CONTROL_SCOPE[q.controls]}   /   {len(p.controls)} taxa   /   {p.before:,} families before control filter"
    canvas.text(38, 180, title, 15, INK, True)
    canvas.text(
        1312, 180, f"No control hit: {p.before - hit:,}   ·   Includes missing data", 14, MUTED, False, "end"
    )
    for i, (state, title) in enumerate(CONTROL_TEXT.items()):
        n = p.distribution[state]
        x = 34 + 215 * i
        active = q.control_state == state
        c = hue if state == "hit" else blue if state == "complete" else MUTED
        target = canvas.target("pal-grade", state, f"{title} · {n:,}")
        canvas.rect(x, 197, 206, 63, tint(c, 0.13) if active else PAPER, 6, hit=target)
        canvas.rect(x + 9, 208, 4, 39, orange if active else c, 2, hit=target)
        canvas.text(x + 23, 214, title, 14, INK, active, hit=target)
        canvas.text(x + 23, 240, f"{n:,}", 19, c, True, hit=target)
        if p.before:
            value = f"{100 * n / p.before:.1f}%"
            if 0 < n < p.before:
                value = {"0.0%": "<0.1%", "100.0%": ">99.9%"}.get(value, value)
            canvas.text(x + 195, 240, value, 13, MUTED, False, "end", hit=target)
    canvas.text(
        37,
        278,
        "Control classes are exclusive. Only the first includes hits. Full scores require ≥ 1 measured pair per selected taxon and no missing retained Ks.",
        14,
        MUTED,
    )


def paralogs_plot(s):
    p = s.paralogs
    q = p.q
    a = p.index
    hue, blue, orange = PALETTES[s.view.palette][:3]
    w = 1350
    n = max(4, len(p.shown))
    h = 534 + 41 * n
    canvas = Scene(w, h, "Within-family collinear pairs", s.study.demo)
    scope = fit(p.event["name"], 208, 15)
    branch = fit(p.event["branch"].replace("|", " · "), 239, 15)
    canvas.heading(
        f"{scope}   /   {branch}     ·     anchor {p.src.method}   {p.lo:g} – {p.hi:g}     "
        f"  /   {len(p.matches):,} matches   ·   page {q.page} of {p.pages}   ·   tips {q.seq_page} of {p.seq_pages}"
    )
    stats = [
        ("HOGs in N0", len(p.d.ids)),
        ("With pairs", p.anchored),
        ("Hit in clade", a.sizes["descendant"]),
        ("Hit in ≥ 2 descendants", a.sizes["shared"]),
        ("Clade hits with CAFE", int(p.paired_hits) if a.changes else None),
        ("Of these, increased", int(p.rises) if a.changes else None),
    ]
    for i, (title, number) in enumerate(stats):
        x = 34 + i * 215
        canvas.rect(x, 90, 206, 64, PAPER, 6)
        canvas.text(x + 12, 108, title, 14, MUTED)
        canvas.text(x + 12, 135, "–" if number is None else f"{number:,}", 21, hue if i == 2 else INK, True)
    control_strip(canvas, p, hue, blue, orange)
    canvas.text(38, 330, "ROOT HOG", 14, MUTED, True)
    canvas.text(253, 330, "Δ", 16, MUTED, True, "middle")
    canvas.text(330, 330, "TIPS", 14, MUTED, True, "middle")
    x0 = 379
    pitch = (w - x0 - 33) / len(p.visible)
    for j, t in enumerate(p.visible):
        x = x0 + (j + 0.5) * pitch
        row = p.meta[t]
        inside = t in a.inside
        sub = {"descendant": "IN CLADE", "sister": "SISTER", "outgroup": "OUTGROUP", "other": "OTHER"}[row["role"]]
        if inside and row["outgroup"]:
            sub = "CLADE · OUT"
        if row["control"]:
            sub = "+ " + sub
        if row.get("subset"):
            sub += " *"
        c = hue if inside else blue if row["outgroup"] else MUTED
        canvas.text(x, 317, fit(t, pitch - 6, 15), 15, c, True, "middle")
        canvas.text(x, 340, sub, 11, c, True, "middle")
    canvas.line(33, 355, w - 33, 355)
    for i, index in enumerate(p.shown):
        r = p.row(index)
        y = 378 + 41 * i
        active = index == p.selected
        family = r["family"]
        target = canvas.target("paralog-focus", [family, q.species], family)
        canvas.rect(32, y - 19, w - 64, 38, tint(hue, 0.08) if active else PAPER if i % 2 else WHITE, 5, hit=target)
        if active:
            canvas.rect(32, y - 17, 4, 34, hue, 2)
        canvas.text(44, y, fit(family, 176, 15), 15, hue if active else INK, active, hit=target)
        value = r["change"]
        canvas.text(
            253,
            y,
            "–" if value is None else f"{value:+,}" if value else "0",
            15,
            hue if value and value > 0 else orange if value else MUTED,
            bool(value),
            "middle",
            hit=target,
        )
        canvas.text(330, y, f"{r['descendants']}/{len(a.inside)}", 15, INK, False, "middle", hit=target)
        for j, t in enumerate(p.visible):
            c = p.cell(index, t)
            x = x0 + (j + 0.5) * pitch
            on = active and t == q.species
            info = f"{family} · {t} · {copy_label(c['copies'])}"
            if c["pairs"] is not None:
                info += f" · {c['hits']}/{c['scored']} in interval · {c['pairs']} within-HOG pairs"
            hit = canvas.target("paralog-focus", [family, t], info)
            state = c["state"]
            if state in ("hit", "outside", "partial"):
                text = f"{c['hits']}/{c['scored']}" + ("+" if c["scored"] < c["pairs"] else "")
            else:
                text = {"single": "·", "no_pair": "–", "unestimated": "?", "unsampled": "NS", "unavailable": "NA"}[
                    state
                ]
            pos = bool(c["hits"])
            shade = hue if t in a.inside else blue
            fill = (
                shade
                if pos
                else tint(orange, 0.12)
                if state in ("unestimated", "unsampled", "partial")
                else "#EBEFF3"
            )
            canvas.rect(x - pitch / 2 + 3, y - 16, pitch - 6, 32, fill, 5, hit=hit)
            if on:
                canvas.rect(x - pitch / 2 + 3, y - 16, 4, 32, orange, 2, hit=hit)
            canvas.text(
                x,
                y,
                fit(text, pitch - 13, 15),
                15,
                WHITE if pos else INK if c["scored"] else MUTED,
                pos,
                "middle",
                hit=hit,
            )
    if not p.shown:
        canvas.text(
            w / 2, 424, "No matching families. Check the source, member IDs and filters.", 19, MUTED, True, "middle"
        )
    y = 376 + 41 * n
    canvas.line(33, y - 9, w - 33, y - 9)
    for j, note in enumerate(
        [
            "Cells show in-window / scored pairs.  +  incomplete scores     ·  fewer than two members     –  no within-family pair     ?  no valid Ks",
            "NS  none sampled     NA  no compatible run selected or inconsistent ranks     *  hash-sampled run     TIPS  descendants with hits / all descendants",
            "Δ  fitted change on the selected branch.  + before a role  selected control. First row totals precede filters. Each pair counts once per tip.",
            "The same raw interval is applied to all tips. Rate differences, family size, missing genes and sampling can affect the counts.",
            "These links trace extant gene pairs. They do not identify the cause, branch or age of a duplication.",
        ]
    ):
        canvas.text(36, y + 16 + j * 26, note, 14, INK if j in (0, 4) else MUTED, j == 4)
    return canvas
