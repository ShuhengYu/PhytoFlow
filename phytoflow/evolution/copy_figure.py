"""Mirrored multi-copy gene trees. Only the order of siblings and folded context vary."""

from __future__ import annotations

from .scene import Scene, fit, tint, INK, MUTED, PAPER, WHITE, PALETTES


WHY = {
    "partial": "Some members of this N0 family are absent from the tree.",
    "missing_target": "A target species has no member in this family.",
    "no_outside": "No member of this family is available outside the target clade.",
    "no_branch": "Select an internal clade below the species-tree root.",
    "too_few": "Too few other tips for a non-trivial split.",
}
WIDTH = 1620
TOP = 246
STEP = 34


class Pane:
    """Coordinates for one topology, keeping the original parent-child edges."""

    def __init__(self, rec, order, folds):
        self.rec = rec
        self.labels = {}
        self.below = {}
        self.depth = {}
        self.y = {}
        self.rows = {}
        self.children = {}
        self.node_of = {}

        def walk(n, d):
            self.depth[n] = d
            members = frozenset(self.rec.mapped[name] for name in n.tips)
            self.below[n] = members
            if not n.children or members in folds:
                g = folds[members] if n.children else rec.mapped[n.name]
                self.labels[n] = g
                self.node_of[g] = n
                return
            self.children[n] = n.children
            for child in n.children:
                walk(child, d + 1)

        walk(rec.tree.root, 0)
        self.rows = {g: TOP + STEP * i for i, g in enumerate(g for g in order if g in self.node_of)}
        self.max_depth = max(self.depth.values())

        def locate(n):
            if n in self.labels:
                y = self.rows[self.labels[n]]
            else:
                ys = [locate(c) for c in self.children[n]]
                y = (min(ys) + max(ys)) / 2
            self.y[n] = y
            return y

        locate(rec.tree.root)


def panes(p):
    folds = p.folds if p.q.fold else {}
    return [Pane(rec, order, folds) for rec, order in zip(p.trees, (p.genes, p.second), strict=False)]


def number(x):
    return "–" if x is None else f"{x:,}"


def tree_plot(s):
    p = s.copytree
    q = p.q
    hue, blue, orange, purple = PALETTES[s.view.palette][:4]
    colors = {"a": orange, "b": blue, "shared": hue}
    paired = len(p.trees) == 2
    total = p.result.sizes
    if not p.row:
        fig = Scene(WIDTH, 266, "Multi-copy gene trees", s.study.demo)
        fig.heading(f"{total['all']:,} HOGs     /     {total['tested']:,} assessed     /     no match")
        fig.text(38, 141, "Choose another subset or clear the family search.", 18, INK, True)
        fig.text(
            38,
            181,
            "A group requires exactly one copy per target species on one side of an internal split.",
            16,
            MUTED,
        )
        return fig
    row = p.row
    displays = panes(p)
    groups = p.groups
    n = len(displays[0].rows)
    start = ((q.group - 1) // 6) * 6 if groups else 0
    shown = list(enumerate(groups, 1))[start : start + 6]
    extra = 48 if len(shown) > 3 else 0
    last = TOP + STEP * n
    fig = Scene(WIDTH, last + 264 + extra + (34 if q.support_method else 0), "Multi-copy gene trees", s.study.demo)
    title = fit(q.family, 416, 17) + "   /   " + fit(row["og"], 319, 17)
    fig.text(1540 if not s.study.demo else 1406, 34, title, 17, INK, True, "end")
    target = fit(" + ".join(sorted(p.result.target)) or "no clade", 550, 15)
    fig.heading(
        f"Target   {target}     /     HOG {q.cursor:,} of {len(p.matches):,} matched     /     {total['tested']:,} of {total['all']:,} assessed across the panel"
    )
    stats = [
        ("Genes in this OG tree", row["tips"]),
        ("Focal HOG   /   in tree · total", f"{row['observed']} / {row['expected']}"),
        ("A   /   one per species", number(row["groups_a"])),
        ("B   /   one per species", number(row["groups_b"])),
        ("Same genes in both", number(row["shared"])),
        ("Fully linked among these" if paired else "Fully linked in A", number(row["anchored"])),
    ]
    for i, (label, value) in enumerate(stats):
        x = 36 + i * 259
        fig.rect(x, 99, 251, 64, PAPER, 6)
        fig.text(x + 14, 117, label, 14, MUTED)
        fig.text(x + 14, 144, str(value), 21, hue if i == 5 else INK, True)
    for j, rec in enumerate(p.trees):
        fig.text(
            39 if not j else WIDTH - 39,
            197,
            ("A    /    " if not j else "B    /    ") + fit(rec.method, 476, 17),
            17,
            INK,
            True,
            "start" if not j else "end",
        )
    if not paired:
        fig.text(825, 197, "N0 FAMILY", 14, MUTED, True)
        fig.text(1109, 197, "ROLE", 14, MUTED, True)
        rank_title = "SEQ.   /   MARKER RANK" if s.study.atlas else "SEQ.   /   GENE RANK"
        fig.text(1331, 197, rank_title, 14, MUTED, True)
    else:
        fig.text(WIDTH / 2, 197, "SAME MEMBER", 14, MUTED, True, "middle")
    fig.line(36, 217, WIDTH - 36, 217)
    active = p.genes[q.member - 1]
    chosen = groups[q.group - 1] if groups else None

    def shade(g):
        if g.family != q.family:
            return "#9AABB5"
        if g.species in s.out:
            return purple
        if g.species not in p.result.target:
            return MUTED
        return hue

    def mark(g, side):
        k = p.by_tip.get(g, {}).get(side)
        return k, (colors[groups[k - 1].state] if paired else hue) if k else shade(g)

    def focus(g):
        return g == active or (chosen is not None and g in chosen.genes)

    def tip(g):
        return f"{g.species}   ·   {g.gene}   /   {g.family}"

    # A curve means identical gene IDs, not sequence similarity.
    if paired:
        left, right = displays
        for g, y in sorted(left.rows.items(), key=lambda item: focus(item[0])):
            other = right.rows[g]
            a, ca = mark(g, "a")
            b, cb = mark(g, "b")
            c = ca if a and a == b else cb if b else ca
            folded = bool(left.node_of[g].children)
            hit = (
                fig.target("ct-expand", "", f"Expand {len(left.below[left.node_of[g]])} genes")
                if folded
                else fig.target("ct-member", p.positions[g], tip(g))
            )
            fig.path(
                [(665, y), (775, y), (845, other), (955, other)],
                c,
                3.3 if focus(g) else 1.7,
                curve=True,
                dashed=a != b,
                alpha=0.98 if focus(g) else 0.68,
                hit=hit,
            )

    for i, layout in enumerate(displays):
        side = "b" if i else "a"

        def xat(x, i=i):
            return WIDTH - x if i else x

        align = "end" if i else "start"

        def box(x, y, w, h, c, r=4, hit=-1, i=i):
            fig.rect(WIDTH - x - w if i else x, y, w, h, c, r, hit=hit)

        def nx(n, layout=layout, xat=xat):
            return xat(276 if n in layout.labels else 40 + 225 * layout.depth[n] / layout.max_depth)

        for node, kids in layout.children.items():
            ys = [layout.y[m] for m in kids]
            fig.line(nx(node), min(ys), nx(node), max(ys), "#90A6B1", 1.45)
            for child in kids:
                genes = layout.below[child]
                highlight = chosen is not None and genes <= set(chosen.genes)
                c = hue if highlight else "#B1C2C9" if all(g.family != q.family for g in genes) else "#607C8B"
                fig.line(
                    nx(node),
                    layout.y[child],
                    nx(child),
                    layout.y[child],
                    c,
                    2.4 if highlight else 1.55,
                    dashed=bool(child.children and child.length == 0),
                )
        for g, y in layout.rows.items():
            node = layout.node_of[g]
            if node.children:
                count = len(layout.below[node])
                hit = fig.target("ct-expand", "", f"Show all {count} other members")
                box(288, y - 13, 377, 26, PAPER, 5, hit)
                fig.text(xat(304), y, f"+ {count} genes from other HOGs", 14, MUTED, True, align, hit=hit)
                fig.path([(nx(node), y), (xat(286), y - 9), (xat(286), y + 9), (nx(node), y)], MUTED, 1, PAPER, hit)
                continue
            k, c = mark(g, side)
            color = shade(g)
            out = g.species in s.out
            hit = fig.target("ct-member", p.positions[g], tip(g))
            bg = tint(c, 0.14) if focus(g) else tint(color, 0.07) if out or g.family != q.family else WHITE
            box(286, y - 14, 379, 28, bg, 5, hit)
            fig.point(nx(node), y, 4.2, color, hit)
            if g == active:
                box(286, y - 13, 4, 26, orange, 1, hit)
            species = ("OUT  " if out else "") + g.species
            fig.text(xat(300), y, fit(species, 100, 13), 13, color, True, align, hit=hit)
            fig.text(
                xat(408),
                y,
                fit(g.gene, 196, 15),
                15,
                INK if g.family == q.family else MUTED,
                g == active,
                align,
                hit=hit,
            )
            if k:
                target = fig.target("ct-group", k, f"Group {k}   /   {tip(g)}")
                box(622, y - 11, 43, 22, c, 5, target)
                fig.text(xat(643), y, str(k), 14, WHITE, True, "middle", hit=target)
            elif g.family != q.family:
                fig.text(xat(643), y, "·", 19, MUTED, True, "middle", hit=hit)
            if not paired:
                item = p.member(g)
                role = {"other_hog": "Other HOG", "target": "Target", "outside": "Outside"}[item["role"]]
                tag = (
                    "Check ranks"
                    if item["conflict"]
                    else f"{item['chromosome']}   /   {item['rank']:,}"
                    if item["rank"]
                    else "–"
                )
                fig.text(825, y, fit(g.family, 265, 15), 15, color, False, hit=hit)
                fig.text(1109, y, role, 15, color, True, hit=hit)
                fig.text(1331, y, fit(tag, 238, 15), 15, INK, False, hit=hit)

    fig.line(36, last - 5, WIDTH - 36, last - 5)
    failed = row["status"] != "tested"
    if not shown:
        msg = WHY.get(
            row["status"],
            "No qualifying split found. Inspect missing data, unresolved splits and retained anchors.",
        )
        fig.text(42, last + 28, msg, 17, MUTED, True)
    else:
        for i, (k, g) in enumerate(shown):
            x = 36 + 518 * (i % 3)
            y = last + 24 + 48 * (i // 3)
            c = colors[g.state] if paired else hue
            state = {"shared": "Both", "a": "Only A" if paired else "A", "b": "Only B"}[g.state]
            k_size = len(g.genes)
            pairs = k_size * (k_size - 1) // 2
            text = "  ·  ".join(m.gene for m in g.genes)
            support = p.support.groups.get((q.family, k))
            if support and support["eligible"]:
                side = support["side"]
                raw = getattr(g, side) if side else None
                mark_value = raw[0] if support["values"] else "?"
                value = f"{side.upper()}   {mark_value}    {support['status']}".strip()
                text = value + "   /   " + text
            hit = fig.target("ct-group", k, f"Group {k}   /   {fit(text, 654, 14)}")
            fig.rect(x, y - 17, 510, 40, tint(c, 0.14) if k == q.group else PAPER, 6, hit=hit)
            fig.rect(x + 9, y - 10, 34, 26, c, 4, hit=hit)
            fig.text(x + 26, y + 3, str(k), 15, WHITE, True, "middle", hit=hit)
            fig.text(x + 56, y + 3, state, 15, INK, True, hit=hit)
            if support:
                info = f"{g.links['linked']:,}/{pairs:,} pairs linked"
                if support["eligible"]:
                    color = {"pass": hue, "below": orange, "unknown": MUTED}[support["status"]]
                    fig.text(x + 230, y + 3, fit(value, 193, 14), 14, color, True, "middle", hit=hit)
                else:
                    fig.text(x + 230, y + 3, "Not eligible", 14, MUTED, False, "middle", hit=hit)
            else:
                info = f"{g.links['linked']:,} of {pairs:,} cross-species pairs linked"
            fig.text(x + 491, y + 3, info, 14, INK, k == q.group, "end", hit=hit)
    y = last + extra + 75
    spread = (
        f"Groups {start + 1}–{start + len(shown)} of {len(groups)}"
        if groups
        else "Not assessed"
        if failed
        else "No groups"
    )
    count = (row["excluded_zero_a"] or 0) + (row["excluded_zero_b"] or 0)
    context = f"   /   {n} rows after folding" if n < len(p.genes) else ""
    fig.text(37, y, spread + f"   /   {count} excluded zero-length group edges" + context, 15, INK, True)
    fig.text(
        WIDTH - 36, y, "OUT   Project outgroup     ·   Other HOG     /     Topology only", 14, purple, True, "end"
    )
    notes = [
        "A group is one side of an internal split with one member of this HOG from each target species and no other genes. Explicit zero-length splits are excluded.",
        (
            "Center lines match gene IDs. Dashes in the center indicate different groups. Topology counts use no support threshold."
            if paired
            else "Positions use retained gene ranks. A missing rank can reflect a missing comparison or an unmapped ID."
        ),
        (
            "Fully linked requires a shared group and direct collinear anchors for every member pair. Cross-species links do not require Ks."
            if paired
            else "Fully linked requires direct collinear anchors for every member pair. Cross-species links do not require Ks."
        ),
        "Topology and synteny alone cannot establish orthology or assign the cause and date of duplication. Reconciliation may depend on the species tree.",
    ]
    if s.study.atlas:
        if not paired:
            notes[1] = "Ranks use the sampled markers. Missing anchor support or an unresolved ID can leave a blank position."
        notes[2] = notes[2].replace("collinear anchors", "ordered marker pairs")
        notes[3] = "Marker order and topology alone cannot establish orthology, the cause of duplication or its date."
    for j, line in enumerate(notes):
        fig.text(37, y + 30 + j * 26, line, 15, MUTED if j < 3 else INK, j == 3)
    filt = p.cohort.filtered
    which = "copy selection" if q.use_copies else "all HOGs"
    gate = {"all": "off", "every": "each taxon", "complete": "each pair"}[q.self_ks]
    summary = (
        f"Cohort before search   {filt['all']:,} {'HOG' if filt['all'] == 1 else 'HOGs'}   /   {which}   /   self Ks filter   {gate}"
        f"     ·     At least {q.minimum} groups     A   {filt['multiple']:,}     shared   {filt['shared']:,}     fully linked   {filt['anchored']:,}"
    )
    fig.text(37, y + 141, fit(summary, 1526, 15), 15, hue, True, hit=fig.target("ct-gates", "", summary))
    if q.support_method:
        tally = p.support.counts
        row_support = p.support.families[q.family]
        rule = (
            f"SH-aLRT ≥ {q.alrt:g}%   /   UFBoot ≥ {q.ufboot:g}%     {fit(q.support_method, 299, 14)}"
            f"   ·   Selected   {row_support['passing']}/{row_support['eligible']} linked groups passing"
            f"   ·   HOGs   {tally['pass']} pass   {tally['below']} below   {tally['unknown']} unclear   {tally['ineligible']} ineligible"
        )
        fig.text(37, y + 171, fit(rule, 1526, 14), 14, purple, True, hit=fig.target("ct-gates", "", rule))
    return fig
