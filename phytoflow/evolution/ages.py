"""Compare two calibrated trees at exactly matched clades, on one Ma scale."""

from __future__ import annotations

from .scene import GRID, INK, MUTED, PALETTES, PAPER, WHITE, Scene, fit, tint

PAGE = 12


def _diagnostics(study):
    d = study.diagnostics
    if not d:
        return None
    return dict(
        samples=d.n,
        count=len(d.rows),
        flags=d.flags,
        identical=d.same,
        prior_flags=study.prior.flags if study.prior else None,
        prior_same=study.prior.same if study.prior else None,
    )


def _times(node):
    if node is None:
        return None
    return dict(age=node.age, bounds=node.bounds, ci=node.interval, parent=node.parent.key if node.parent else "")


class AgeComparison:
    def __init__(self, analysis):
        s = analysis
        other = s.study.reference_clock
        a, b = s.tree, other.tree
        self.name = other.name
        self.monophyletic = s.ingroup.key in b.bykey
        self.quality = [_diagnostics(s.study), _diagnostics(other)]
        self.rows = []
        self.events = []
        self.scales = [a.scale, b.scale]
        # Keep full descendant sets. Pruning would fabricate same-key clades.
        keys = dict.fromkeys(n.key for t in (a, b) for n in t.nodes if n.children)
        for i, k in enumerate(keys):
            left, right = _times(a.bykey.get(k)), _times(b.bykey.get(k))
            delta = overlap = None
            if left and right:
                delta = right["age"] - left["age"]
                if left["bounds"] and right["bounds"]:
                    lo, hi = left["bounds"], right["bounds"]
                    overlap = max(lo[0], hi[0]) <= min(lo[1], hi[1]) + 1e-10
            row = dict(
                id=i + 1,
                clade=k,
                role=s.role(a.bykey.get(k) or b.bykey[k]),
                left=left,
                right=right,
                delta=delta,
                overlap=overlap,
            )
            self.rows.append(row)
        self.matched = sum(x["delta"] is not None for x in self.rows)
        self.separate = sum(x["overlap"] is False for x in self.rows)
        self.testable = sum(x["overlap"] is not None for x in self.rows)
        self.pages = (len(self.rows) + PAGE - 1) // PAGE
        self.focus = next((i for i, r in enumerate(self.rows) if r["clade"] == s.view.age_focus), 0)
        s.view.age_focus = self.rows[self.focus]["clade"]
        self.page = self.focus // PAGE
        self.visible = self.rows[self.page * PAGE : self.page * PAGE + PAGE]
        for ev in s.events:
            k, age = ev["branch"], ev["age"]
            node = a.bykey[k]
            alt = b.bykey.get(k)
            same = alt and alt.parent and node.parent.key == alt.parent.key
            bounds = (node.age, node.parent.age)
            candidate = (alt.age, alt.parent.age) if same else None
            if not same:
                state = "different_edge"
            elif age is None:
                state = "branch_only"
            elif candidate[0] - 1e-10 <= age <= candidate[1] + 1e-10:
                state = "inside"
            else:
                state = "outside"
            self.events.append(
                dict(
                    name=ev["name"],
                    clade=k,
                    age=age,
                    state=state,
                    parent=node.parent.key,
                    left=bounds,
                    right=candidate,
                )
            )

    def info(self):
        return dict(
            name=self.name,
            quality=self.quality,
            monophyletic=self.monophyletic,
            matched=self.matched,
            separate=self.separate,
            testable=self.testable,
            scales=self.scales,
            rows=self.rows,
            events=self.events,
            focus=self.focus,
            page=self.page,
            pages=self.pages,
            page_size=PAGE,
        )

    def records(self):
        yield [
            "id",
            "clade",
            "role",
            "A_Ma",
            "A_type",
            "A_lower95",
            "A_upper95",
            "A_parent",
            "B_Ma",
            "B_type",
            "B_lower95",
            "B_upper95",
            "B_parent",
            "B_minus_A_Ma",
            "overlap95",
        ]
        for row in self.rows:
            parts = [row["id"], row["clade"], row["role"]]
            for side in ("left", "right"):
                pt = row[side]
                if pt:
                    parts.extend((pt["age"], pt["ci"], *(pt["bounds"] or (None, None)), pt["parent"]))
                else:
                    parts.extend([None] * 5)
            yield [*parts, row["delta"], row["overlap"]]

    def event_records(self):
        yield [
            "event",
            "clade",
            "parent",
            "age_Ma",
            "A_child_Ma",
            "A_parent_Ma",
            "B_child_Ma",
            "B_parent_Ma",
            "state",
        ]
        for e in self.events:
            yield [
                e["name"],
                e["clade"],
                e["parent"],
                e["age"],
                *e["left"],
                *(e["right"] or (None, None)),
                e["state"],
            ]


def age_plot(s):
    from .figures import ticks

    c = s.ages
    rows = c.visible
    pal = PALETTES[s.view.palette]
    colors = [pal[0], pal[2] if s.view.palette != "accessible" else pal[1]]
    bottom = 183 + len(rows) * 66
    fig = Scene(1270, bottom + 120, "Sensitivity of divergence times", s.study.demo)
    fig.heading(
        f"All taxa   /   {c.matched} shared clades   /   {c.separate} of {c.testable} interval pairs disjoint"
        f"   /   page {c.page + 1} of {c.pages}"
    )
    x0, x1 = 335, 898
    max_age = max(
        max(p["age"], p["bounds"][1] if p["bounds"] else 0) for r in c.rows for p in (r["left"], r["right"]) if p
    )

    def x(age):
        return x1 - age * (x1 - x0) / max_age

    for col, lab in (
        (34, "CLADE   /   FULL DESCENDANT SET"),
        (x0, "TIME BEFORE PRESENT  /  Ma"),
        (956, "A"),
        (1046, "B"),
        (1139, "B − A"),
        (1205, "95%"),
    ):
        fig.text(col, 110, lab, 13, MUTED, True, "middle" if col > x1 else "start")
    fig.point(42, 150, 5, colors[0])
    fig.text(57, 150, "A   Primary", 14, INK, True)
    fig.rect(158, 145, 10, 10, colors[1])
    fig.text(175, 150, "B   " + fit(c.name, 128, 14), 14, INK, True)
    for ix, r in enumerate(rows):
        y = 216 + ix * 66
        if r["clade"] == s.view.age_focus:
            fig.rect(31, y - 32, 1208, 64, tint(colors[0], 0.08), 7)
        elif ix % 2 == 1:
            fig.rect(31, y - 32, 1208, 64, PAPER, 7)
    for age in ticks(max_age, 6):
        xpos = x(age)
        fig.line(xpos, 170, xpos, bottom, GRID, 1, True)
        fig.text(xpos, 151, f"{age:.4g}", 13, MUTED, False, "middle")
    for ix, r in enumerate(rows):
        y = 216 + ix * 66
        act = fig.target("age-clade", r["clade"], r["clade"].replace("|", " + "))
        fig.rect(32, y - 31, 1203, 63, WHITE, 1, act, 0.001)
        fig.text(44, y, f"{r['id']:02d}", 14, MUTED, True, hit=act)
        names = r["clade"].split("|")
        label = " + ".join(names)
        fig.text(83, y - 8, fit(label, 225, 16), 16, INK, True, hit=act)
        desc = f"{len(names)} tips"
        if r["delta"] is None:
            desc += "   /   " + ("A" if r["left"] else "B") + " only"
        elif r["left"]["parent"] != r["right"]["parent"]:
            desc += "   /   parent differs"
        elif not r["left"]["parent"]:
            desc += "   /   root"
        fig.text(83, y + 13, desc, 13, MUTED, hit=act)
        if r["delta"] is not None:
            fig.line(x(r["left"]["age"]), y - 10, x(r["right"]["age"]), y + 10, MUTED, 1.4, hit=act)
        for i, pt in enumerate([r["left"], r["right"]]):
            col = colors[i]
            yy = y - 10 + i * 20
            if pt and s.view.show_ci and pt["bounds"]:
                a, b = pt["bounds"]
                fig.line(x(a), yy, x(b), yy, col, 3, hit=act)
                for p in (a, b):
                    fig.line(x(p), yy - 5, x(p), yy + 5, col, 1.3, hit=act)
            if pt:
                p = x(pt["age"])
                if i:
                    fig.rect(p - 5.3, yy - 5.3, 10.6, 10.6, col, 1, act)
                else:
                    fig.point(p, yy, 6, col, act)
            fig.text(956 + i * 90, y, f"{pt['age']:.4g}" if pt else "—", 15, col, True, "middle", hit=act)
        shift = "—" if r["delta"] is None else f"{r['delta']:+.3g}"
        fig.text(1139, y, shift, 15, INK, True, "middle", hit=act)
        status = "—" if r["overlap"] is None else "share" if r["overlap"] else "apart"
        fig.text(1205, y, status, 13, MUTED, False, "middle", hit=act)
    fig.line(34, bottom + 5, 1235, bottom + 5)
    fig.text(
        35,
        bottom + 29,
        "Each row aligns a clade by exact tip IDs. Ages refer to nodes. Branches and fossil constraints are separate.",
        14,
        INK,
    )
    fig.text(
        35,
        bottom + 53,
        "95% compares reported intervals where both exist. Overlap and shifts are descriptive. Check calibration and chain diagnostics.",
        14,
        MUTED,
    )

    def qc(d):
        if d is None:
            return "no raw chains"
        return (
            "identical time matrices" if d["identical"] else f"{d['flags']} of {d['count']} time parameters flagged"
        )

    fig.text(
        35,
        bottom + 83,
        f"Posterior checks    A   /   {qc(c.quality[0])}       B   /   {qc(c.quality[1])}",
        14,
        INK,
        True,
    )
    return fig
