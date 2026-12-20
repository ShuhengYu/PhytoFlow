"""Optional SH-aLRT/UFBoot sensitivity screen, explicitly bound to a method label."""

from __future__ import annotations

from collections import Counter
import re

from .text import check


def scores(labels):
    """Missing, repeated or nonstandard labels are never zero support."""
    if not labels or len(labels) != 1:
        return None
    pair = re.fullmatch(r"(\d{1,3}(?:\.\d+)?)/(\d{1,3}(?:\.\d+)?)", labels[0], re.ASCII)
    if not pair:
        return None
    values = tuple(float(x) for x in pair.groups())
    return values if max(values) <= 100 else None


class CopySupport:
    def __init__(self, forest, raw, cohort, q):
        methods = {tree.method for records in forest.ogs.values() for tree in records}
        self.options = sorted(
            {
                tree.method
                for records in forest.ogs.values()
                for tree in records
                if any(n.children and n.parent and scores([n.raw]) for n in tree.tree.nodes)
            }
        )
        check(
            not q.support_method or q.support_method in methods,
            "指定的支持度方法不在树集中 / Unknown gene tree support method.",
        )
        check(
            q.subset != "joint" or q.support_method, "请先声明支持度格式 / Select an SH-aLRT/UFBoot method first."
        )
        self.q = q
        self.counts = Counter()
        self.families = {}
        self.groups = {}
        self.passed = set()
        if not q.support_method:
            return
        if q.support_method not in self.options:
            self.options.append(q.support_method)
        for fid, items in raw.groups.items():
            r = raw.scores[fid]
            side = "a" if r["method_a"] == q.support_method else "b" if r["method_b"] == q.support_method else ""
            tally = Counter()
            for i, g in enumerate(items, 1):
                candidate = g.full and (not r["method_b"] or g.state == "shared")
                labels = getattr(g, side) if side else None
                vals = scores(labels)
                status = (
                    "unknown" if not vals else ("pass" if vals[0] >= q.alrt and vals[1] >= q.ufboot else "below")
                )
                self.groups[fid, i] = dict(eligible=candidate, side=side, values=vals, status=status)
                if candidate:
                    tally[status] += 1
            # Count eligible groups only. A missing label can change a decision
            # only when treating it as passing would reach the specified minimum.
            n = tally.total()
            state = (
                "ineligible"
                if n < q.minimum
                else "pass"
                if tally["pass"] >= q.minimum
                else "unknown"
                if tally["pass"] + tally["unknown"] >= q.minimum
                else "below"
            )
            self.families[fid] = dict(
                eligible=n, passing=tally["pass"], unknown=tally["unknown"], below=tally["below"], state=state
            )
            if fid in cohort.kept:
                self.counts[state] += 1
                if state == "pass":
                    self.passed.add(fid)

    def info(self, fid):
        return dict(
            options=self.options,
            counts={k: self.counts[k] for k in ("pass", "below", "unknown", "ineligible")},
            selected=self.families.get(fid),
        )

    def table(self):
        q = self.q
        yield [
            "branch",
            "family",
            "group",
            "method",
            "side",
            "eligible",
            "SH_aLRT",
            "UFBoot",
            "min_SH_aLRT",
            "min_UFBoot",
            "label_status",
            "group_minimum",
            "HOG_eligible",
            "HOG_pass",
            "HOG_unknown",
            "HOG_below",
            "HOG_status",
        ]
        for (fid, i), g in self.groups.items():
            r = self.families[fid]
            yield [
                q.branch,
                fid,
                i,
                q.support_method,
                g["side"].upper(),
                g["eligible"],
                *(g["values"] or (None, None)),
                q.alrt,
                q.ufboot,
                g["status"],
                q.minimum,
                r["eligible"],
                r["passing"],
                r["unknown"],
                r["below"],
                r["state"],
            ]
