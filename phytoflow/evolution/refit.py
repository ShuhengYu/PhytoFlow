"""Pair two CAFE5 reconstructions on the same family IDs and unchanged edges."""

from __future__ import annotations

import math

import numpy as np

from .models import Project
from .scene import GRID, INK, MUTED, PALETTES, PAPER, WHITE, Scene, fit, tint
from .text import check, label
from .tree import FamilyMatrix, read_cafe

EDGE_PAGE = 12
FAMILY_PAGE = 10
SIGNS = ("gain", "flat", "loss")


def _take(column, indices):
    return np.frombuffer(column, dtype=np.intc)[indices]


def _sign(values):
    # 0, 1 and 2 stand for an increase, no change and a decrease, respectively.
    return 1 - np.sign(values)


def _cross(x, y):
    table = np.bincount(3 * _sign(x) + _sign(y), minlength=9).reshape(3, 3)
    return dict(
        a_up=int(table[0].sum()),
        a_down=int(table[2].sum()),
        b_up=int(table[:, 0].sum()),
        b_down=int(table[:, 2].sum()),
        reverse=int(table[0, 2] + table[2, 0]),
        switch=int(table[0, 1] + table[1, 0] + table[2, 1] + table[1, 2]),
        magnitude=int(np.sum((x != y) & (_sign(x) == _sign(y)))),
        equal=int(np.sum(x == y)),
        cells=table.tolist(),
    )


class Refit:
    """Fit A spans the main tree. B can be that tree or a complete rooted subtree."""

    def __init__(self, study, get):
        spec = study.project.family_reference
        self.name = spec.label
        tree = study.tree
        a = self.a = study.matrix
        b = self.b = FamilyMatrix()
        check(
            tree
            and tree.dated
            and a.counts
            and set(a.counts) == set(tree.bykey)
            and "cafe_unchecked" not in study.notices,
            "家族重拟合需要全树 A 的 CAFE5 报告、分支表、变化和拷贝表 / "
            "Fit A needs a full dated tree, CAFE report, clade, change and count tables.",
        )
        self.receipt = spec.receipt
        if spec.receipt:
            candidate = Project(**spec.sources(), receipts=[spec.receipt])
            check(study._matched_receipts(candidate, get), "重拟合 B 记录与结果不符 / Mismatched fit B receipt.")
        a_hashes = {r.matrix_sha256 for r in study.receipts if r.engine == "cafe" and r.matrix_sha256}
        self.same_source = False
        if spec.receipt and spec.receipt.matrix_sha256 and a_hashes:
            check(
                a_hashes == {spec.receipt.matrix_sha256},
                "两次 CAFE5 使用的原始家族表摘要不同 / Use the same original family table before pruning.",
            )
            self.same_source = True
        elif not study.demo:
            study.notices.append("refit_source")
        self.clock = spec.clock
        matching = tree
        if spec.clock == "comparison":
            check(
                study.reference_clock and study.reference_clock.tree.dated,
                "重拟合 B 需要配套的时间树 B / Supply clock B for this refit.",
            )
            matching = study.reference_clock.tree
            check(
                set(tree.bykey) == set(matching.bykey),
                "对照 CAFE5 要求两棵时间树的有根拓扑相同 / Both clocks need the same rooted topology.",
            )
        notes = []
        totals = read_cafe(
            matching,
            get(spec.cafe),
            get(spec.report),
            notes,
            get(spec.changes),
            b,
            get(spec.counts),
            get(spec.tests),
        )
        check("cafe_unchecked" not in notes, "需要 B 的实际拟合树长 / Fit B needs a CAFE report with fitted times.")
        if spec.receipt and any("lambda near" in n.lower() for n in spec.receipt.notes):
            study.notices.append("refit_boundary")
        if "cafe_rescaled" in notes:
            study.notices.append("refit_rescaled")
        self.omitted = [t for t in tree.tips if t not in b.counts]
        self.tips = [t for t in tree.tips if t in b.counts]
        self.a_count = len(a.ids)
        self.b_count = len(b.ids)
        self.ia = np.array([i for i, f in enumerate(a.ids) if f in b.lookup], dtype=np.intp)
        self.ib = np.array([b.lookup[a.ids[i]] for i in self.ia], dtype=np.intp)
        self.common = len(self.ia)
        check(self.common, "两份结果没有共同重建的家族 / No shared reconstructed families.")
        self.screen = None
        if "cafe_p_zero" in notes and "cafe_p_zero" not in study.notices:
            study.notices.append("cafe_p_zero")
        if a.pvalues and b.pvalues:
            xa, xb = np.array(a.pvalues)[self.ia], np.array(b.pvalues)[self.ib]
            qa, qb = np.array(a.adjusted)[self.ia], np.array(b.adjusted)[self.ib]
            self.bh_a, self.bh_b = qa <= 0.05, qb <= 0.05
            self.bh_switch = self.bh_a != self.bh_b
            self.screen = dict(
                changed=int(np.sum(xa != xb)),
                zero_changed=int(np.sum((xa == 0) != (xb == 0))),
                raw_changed=int(np.sum((xa <= 0.05) != (xb <= 0.05))),
                bh_changed=int(np.sum(self.bh_switch)),
                both=int(np.sum((qa <= 0.05) & (qb <= 0.05))),
                a_only=int(np.sum((qa <= 0.05) & (qb > 0.05))),
                b_only=int(np.sum((qa > 0.05) & (qb <= 0.05))),
            )
        self.single_a = np.array([i for i, f in enumerate(a.ids) if f not in b.lookup], dtype=np.intp)
        self.single_b = np.array([i for i, f in enumerate(b.ids) if f not in a.lookup], dtype=np.intp)
        for t in self.tips:
            diff = np.flatnonzero(_take(a.counts[t], self.ia) != _take(b.counts[t], self.ib))
            if len(diff):
                fid = a.ids[self.ia[diff[0]]]
                check(False, f"{fid} · {t} 末端计数不一致 / Different observed counts between CAFE fits.")
        # Also verify B-only families against a supplied original table if present.
        d = study.observed
        if study.project.orthogroups:
            overlap = [(d.lookup[f], i) for i, f in enumerate(b.ids) if f in d.lookup]
            if overlap:
                u, v = np.asarray(overlap, dtype=np.intp).T
                for t in self.tips:
                    diff = np.flatnonzero(d.values[u, d.index[t]] != _take(b.counts[t], v))
                    if len(diff):
                        fid = b.ids[v[diff[0]]]
                        check(False, f"{fid} · {t} 家族表与 B 冲突 / Conflicting observed and fit B tip counts.")
        self.rows = {}
        for node in tree.nodes:
            k = node.key
            # read_cafe rejects a non-monophyletic projection and the root of B
            # has no incoming edge. Consequently both endpoints are identical.
            if k not in b.columns:
                continue
            assert node.parent.key in b.counts
            check(
                matching.bykey[k].parent.key == node.parent.key,
                "配对分支两端必须相同 / Refit edge endpoints differ.",
            )
            stats = _cross(*self.values(k))
            self.rows[k] = dict(
                branch=k,
                parent=node.parent.key,
                all_a=list(study.cafe[k]),
                all_b=list(totals[k]),
                length_a_ma=node.length * tree.scale if tree.scale else None,
                length_b_ma=matching.bykey[k].length * matching.scale if matching.scale else None,
                **stats,
            )
        self.branches = list(self.rows)
        self.pages = math.ceil(len(self.branches) / EDGE_PAGE)
        self.default = max(self.branches, key=lambda k: self.common - self.rows[k]["equal"])
        self.metrics = dict(
            families_a=self.a_count,
            families_b=self.b_count,
            shared=self.common,
            only_a=len(self.single_a),
            only_b=len(self.single_b),
            omitted=self.omitted,
            same_source=self.same_source,
            shared_edges=len(self.rows),
            different=sum(self.common - r["equal"] for r in self.rows.values()),
        )

    def values(self, branch):
        return _take(self.a.columns[branch], self.ia), _take(self.b.columns[branch], self.ib)

    def edges(self, branch):
        start = self.branches.index(branch) // EDGE_PAGE * EDGE_PAGE
        return [self.rows[k] for k in self.branches[start : start + EDGE_PAGE]]

    def _indices(self, branch, subset):
        if subset in ("common", "all"):
            matched = range(self.common)
        elif subset in ("only_a", "only_b"):
            matched = ()
        elif subset.startswith("bh_"):
            x, y = self.bh_a, self.bh_b
            matched = np.flatnonzero(
                {
                    "bh_switch": lambda: self.bh_switch,
                    "bh_both": lambda: x & y,
                    "bh_neither": lambda: ~x & ~y,
                    "bh_only_a": lambda: x & ~y,
                    "bh_only_b": lambda: y & ~x,
                }[subset]()
            )
        else:
            x, y = self.values(branch)
            mask = {
                "equal": lambda: x == y,
                "different": lambda: x != y,
                "switch": lambda: (x == 0) != (y == 0),
                "reverse": lambda: _sign(x) + _sign(y) == 2,
                "magnitude": lambda: (_sign(x) == _sign(y)) & (x != y),
            }[subset]()
            if subset == "reverse":
                mask &= x != 0
            matched = np.flatnonzero(mask)
        for i in matched:
            yield self.ia[i], self.ib[i]
        if subset in ("only_a", "all"):
            for i in self.single_a:
                yield i, None
        if subset in ("only_b", "all"):
            for i in self.single_b:
                yield None, i

    def family_record(self, branch, i, j):
        a = self.a.row(i, branch) if i is not None else None
        b = self.b.row(j, branch) if j is not None else None
        name = (a or b)["family"]
        if not b:
            kind = "only_a"
        elif not a:
            kind = "only_b"
        else:
            x, y = a["change"], b["change"]
            kind = "equal" if x == y else "switch" if x == 0 or y == 0 else "reverse" if x * y < 0 else "magnitude"
        return dict(family=name, kind=kind, a=a, b=b)

    def info(self, q, show):
        brief = dict(
            **self.metrics,
            name=self.name,
            clock=self.clock,
            tips=self.tips,
            branches=self.branches,
            pages=self.pages,
            edge=self.rows[q.branch],
            screen=self.screen,
            tests_b=self.b.test_info,
        )
        if show:
            phrase = label(q.query, 160).casefold() if q.query else ""
            # Keep at most one page of indices even for a 300,000-row table.
            total = 0
            chunk = []
            for i, j in self._indices(q.branch, q.subset):
                if phrase and phrase not in (self.a.ids[i] if i is not None else self.b.ids[j]).casefold():
                    continue
                if total // FAMILY_PAGE == q.page - 1:
                    chunk.append(self.family_record(q.branch, i, j))
                total += 1
            pages = max(1, math.ceil(total / FAMILY_PAGE))
            if q.page > pages:
                q.page = 1
                return self.info(q, show)
            brief.update(family_rows=chunk, total=total, family_pages=pages)
        return brief

    def records(self):
        cols = ("a_up", "a_down", "b_up", "b_down", "equal", "switch", "reverse", "magnitude")
        yield [
            "branch",
            "parent",
            "all_A",
            "all_B",
            "shared",
            "all_A_up",
            "all_A_down",
            "all_B_up",
            "all_B_down",
            *("paired_" + k for k in cols),
            *(f"A_{x}_B_{y}" for x in SIGNS for y in SIGNS),
            "fit_B_clock",
            "reference_duration_A_Ma",
            "reference_duration_B_Ma",
        ]
        for k, row in self.rows.items():
            yield [
                k,
                row["parent"],
                self.a_count,
                self.b_count,
                self.common,
                *row["all_a"],
                *row["all_b"],
                *(row[c] for c in cols),
                *(n for r in row["cells"] for n in r),
                self.clock,
                row["length_a_ma"],
                row["length_b_ma"],
            ]

    def test_records(self):
        yield ["family", "p_A", "BH_A", "p_B", "BH_B", "zero_A", "zero_B", "BH_status_changed"]
        for k, (i, j) in enumerate(zip(self.ia, self.ib)):
            yield [
                self.a.ids[i],
                self.a.pvalues[i],
                self.a.adjusted[i],
                self.b.pvalues[j],
                self.b.adjusted[j],
                int(self.a.pvalues[i] == 0),
                int(self.b.pvalues[j] == 0),
                int(self.bh_switch[k]),
            ]

    def family_records(self, branch):
        cols = ("parent", "child", "change", "p", "adjusted")
        yield ["branch", "family", "relation", *(f"{side}_{c}" for side in ("A", "B") for c in cols)]
        for i, j in self._indices(branch, "all"):
            f = self.family_record(branch, i, j)
            yield [branch, f["family"], f["kind"], *((f[side] or {}).get(c) for side in ("a", "b") for c in cols)]


def refit_plot(s):
    d = s.study.refit
    key = s.view.refit.branch
    page = d.branches.index(key) // EDGE_PAGE + 1
    rows = d.edges(key)
    chosen = d.rows[key]
    hue, blue, orange = PALETTES[s.view.palette][:3]
    w, h = 1336, 506 + 41 * len(rows) + (108 if d.screen else 0)
    canvas = Scene(w, h, "Family changes across two CAFE5 fits", s.study.demo)
    canvas.heading(
        f"A   /   {len(s.tree.tips)} taxa    ·    {d.a_count:,} families       "
        f"B   /   {len(d.tips)} taxa    ·    {d.b_count:,} families       "
        f"{fit(d.name, 300)}      /      page {page} of {d.pages}"
    )
    canvas.text(36, 110, f"{d.common:,} paired families", 21, INK, True)
    canvas.text(369, 110, f"A only   {len(d.single_a):,}        B only   {len(d.single_b):,}", 16, MUTED, True)
    config = "Fit B uses clock " + ("B" if d.clock == "comparison" else "A")
    if d.omitted:
        config += "   /   excludes " + fit(", ".join(d.omitted), 214)
    canvas.text(w - 36, 110, config, 16, MUTED, False, "end")
    max_value = max(1, max(r[k] for r in d.rows.values() for k in ("a_up", "a_down", "b_up", "b_down")))
    canvas.line(35, 137, w - 35, 137)
    canvas.text(36, 163, "EDGE TO", 14, MUTED, True)
    for left, name in [(302, "EXPANSIONS"), (660, "CONTRACTIONS")]:
        canvas.text(left, 163, name, 14, MUTED, True)
        canvas.text(left + 193, 163, f"0 – {max_value:,}", 13, MUTED, False, "end")
        for offset, c, title in [(252, hue, "A"), (325, blue, "B")]:
            canvas.text(left + offset, 163, title, 14, c, True, "end")
    for k, title in enumerate(("ON / OFF", "REVERSED", "SIZE ONLY")):
        canvas.text(1092 + k * 102, 163, title, 13, MUTED, True, "end")
    for i, r in enumerate(rows):
        y = 199 + 41 * i
        active = key == r["branch"]
        tag = canvas.target("refit-edge", r["branch"], r["branch"] + " · A / B")
        canvas.rect(31, y - 18, w - 62, 36, tint(hue, 0.09) if active else PAPER if i % 2 else WHITE, 6, hit=tag)
        if active:
            canvas.rect(31, y - 15, 4, 30, hue, 2)
        canvas.text(
            44, y, fit(r["branch"].replace("|", " · "), 237, 15), 15, hue if active else INK, active, hit=tag
        )
        for x, kind in [(302, "up"), (660, "down")]:
            a, b = r["a_" + kind], r["b_" + kind]
            start = x + 193 * a / max_value
            end = x + 193 * b / max_value
            canvas.line(x, y, x + 193, y, GRID, 1.6, hit=tag)
            canvas.line(start, y - 4, end, y + 4, MUTED, 1.6, hit=tag)
            canvas.point(start, y - 4, 4.7, hue, tag)
            canvas.rect(end - 4.2, y - 0.2, 8.4, 8.4, blue, 1, hit=tag)
            canvas.text(x + 252, y, f"{a:,}", 15, hue, True, "end", hit=tag)
            canvas.text(x + 325, y, f"{b:,}", 15, blue, True, "end", hit=tag)
        for j, c in enumerate(("switch", "reverse", "magnitude")):
            canvas.text(
                1092 + 102 * j,
                y,
                f"{r[c]:,}",
                15,
                orange if c == "reverse" and r[c] else INK,
                bool(c == "reverse" and r[c]),
                "end",
                hit=tag,
            )
    y = 192 + 41 * len(rows)
    canvas.line(35, y, w - 35, y)
    canvas.text(38, y + 33, "Paired states    /    " + fit(key.replace("|", " · "), 380, 17), 17, INK, True)
    canvas.text(38, y + 66, "A   ↓       B   →", 14, MUTED, True)
    for j, name in enumerate(("Increase", "No change", "Decrease")):
        canvas.text(261 + j * 139, y + 66, name, 14, MUTED, True, "middle")
        canvas.text(38, y + 103 + j * 39, name, 15, INK, True)
    peak = max(max(r) for r in chosen["cells"]) or 1
    for i, line in enumerate(chosen["cells"]):
        for j, count in enumerate(line):
            x, z = 261 + j * 139, y + 103 + i * 39
            c = hue if i == j else orange if abs(i - j) == 2 else blue
            canvas.rect(x - 68, z - 17, 136, 34, tint(c, 0.05 + 0.27 * math.sqrt(count / peak)), 4)
            canvas.text(x, z, f"{count:,}", 16, INK, True, "middle")
    canvas.text(653, y + 44, f"Same signed change    {chosen['equal']:,} of {d.common:,}", 18, hue, True)
    for i, (title, legend) in enumerate(
        [
            ("ON / OFF", "One fit reports no change."),
            ("REVERSED", "Increase in one fit and decrease in the other."),
            ("SIZE ONLY", "Same direction, different number of copies."),
        ]
    ):
        z = y + 85 + i * 34
        canvas.text(653, z, title, 13, MUTED, True)
        canvas.text(788, z, legend, 16, INK)
    canvas.text(653, y + 193, "Shared tips have identical observed counts for paired families.", 15, INK)
    if d.screen:
        # Different testing universes may have contributed to the BH decisions.
        # Pair IDs after adjusting separately within each full set of reported tests.
        a, b = d.screen["a_only"], d.screen["b_only"]
        both = d.screen["both"]
        canvas.line(35, y + 224, w - 35, y + 224)
        canvas.text(36, y + 253, "Family screens", 17, INK, True)
        canvas.text(36, y + 278, "BH-adjusted P ≤ 0.05", 15, MUTED)
        for i, (code, name, n, color) in enumerate(
            [
                ("both", "Both", both, hue),
                ("only_a", "A only", a, blue),
                ("only_b", "B only", b, blue),
                ("neither", "Neither", d.common - both - a - b, MUTED),
                ("switch", "Changed", a + b, orange),
            ]
        ):
            x = 246 + i * 213
            k = "bh_" + code
            tag = canvas.target("refit-screen", k, name + f" · {n:,}")
            canvas.rect(x, y + 242, 201, 43, tint(color, 0.13 if k == s.view.refit.subset else 0.06), 6, hit=tag)
            if k == s.view.refit.subset:
                canvas.rect(x, y + 242, 4, 43, color, 2, hit=tag)
            canvas.text(x + 13, y + 264, name, 15, INK, hit=tag)
            canvas.text(x + 187, y + 264, f"{n:,}", 16, color, True, "end", hit=tag)
        warning = (
            "Reported zeros require simulation checks."
            if d.a.test_info["reported_zero"] or d.b.test_info["reported_zero"]
            else "The threshold is descriptive."
        )
        canvas.text(
            36,
            y + 310,
            "BH applied within each full fit. These are family tests. Changed = A only + B only. " + warning,
            14,
            MUTED,
        )
    canvas.line(35, h - 87, w - 35, h - 87)
    canvas.text(
        36,
        h - 58,
        "The panels use only families reconstructed in both fits. Unpaired families have no change estimate in the other fit.",
        15,
        INK,
        True,
    )
    canvas.text(
        36,
        h - 31,
        (
            "Matching input-table digests. "
            if d.same_source
            else "Verify that both fits used the same family definitions. "
        )
        + "Differences can reflect dating, taxon sampling, model parameters and family selection.",
        14,
        MUTED,
    )
    return canvas
