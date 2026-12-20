"""Display one self-comparison per tip next to a nominated event and chromosome tracks."""

from __future__ import annotations

import json
from collections import defaultdict

from .contrast import Contrast
from .scene import GRID, INK, MUTED, PALETTES, WHITE, fit

WIDTH = 362


class Profiles:
    def __init__(self, s, event):
        self.s = s
        self.event = event
        c = s.contrast if s.contrast.event["name"] == event["name"] else Contrast(s, event)
        self.lo, self.hi, self.axis = c.start, c.end, c.axis
        src = s.samples[event["source"]]
        self.method = src.pair.method
        self.mode = src.mode
        self.focal = src.pair.left
        by_taxon = defaultdict(list)
        for r in c.rows:
            if r["source"]:
                by_taxon[r["taxon"]].append(r)
        self.rows = {}
        self.bins = {}
        explicit = {}
        saved = s.view.tree_ks_sources
        for t in s.full_tip_order:
            runs = by_taxon[t]
            compatible = {r["source"]: r for r in runs if r["mode"] == self.mode and r["method"] == self.method}
            if t == self.focal:
                pick = event["source"]
            elif len(compatible) == 1:
                pick = next(iter(compatible))
            elif saved.get(t) in compatible:
                pick = explicit[t] = saved[t]
            else:
                pick = ""
            info = compatible.get(pick)
            row = dict(
                taxon=t,
                visible=t in s.tip_order,
                outgroup=t in s.out,
                descendant=t in s.tree.bykey[event["branch"]].tips,
                focal=t == self.focal,
                series=pick,
                choices=list(compatible),
            )
            if info:
                layer = s.samples[pick]
                self.bins[t] = info["bins"]
                n = info["n"]
                status = "empty" if not n else "off_axis" if not sum(self.bins[t]) else "ok"
                row.update(
                    status=status,
                    hits=info["hits"],
                    valid=n,
                    missing=layer.missing,
                    on_axis=sum(self.bins[t]),
                    median=info["median"],
                    sampled=layer.pair.subset,
                )
            else:
                row.update(status="choose" if compatible else "incompatible" if runs else "absent")
            self.rows[t] = row
        s.view.tree_ks_sources = explicit

    def info(self):
        return dict(
            name=self.event["name"],
            interval=[self.lo, self.hi],
            axis=self.axis,
            method=self.method,
            unit=self.mode,
            focal=self.focal,
            rows=list(self.rows.values()),
        )

    def records(self):
        cols = (
            "taxon",
            "visible",
            "outgroup",
            "descendant",
            "focal",
            "series",
            "status",
            "hits",
            "valid",
            "missing",
            "on_axis",
            "median",
            "sampled",
        )
        yield [
            "event",
            "branch",
            "Ks_min",
            "Ks_max",
            "axis_max",
            "unit",
            "method",
            *cols,
            "source_options",
            "histogram_96_bins",
        ]
        for t, row in self.rows.items():
            yield [
                self.event["name"],
                self.event["branch"],
                self.lo,
                self.hi,
                self.axis,
                self.mode,
                self.method,
                *(row.get(k) for k in cols),
                json.dumps(row["choices"], ensure_ascii=False),
                json.dumps(self.bins[t], separators=(",", ":")) if t in self.bins else "",
            ]

    def header(self, fig, x):
        fig.text(x, 111, "SELF Ks", 14, MUTED, True)
        fig.text(x + 192, 111, f"0–{self.axis:g}", 14, MUTED, True, "end")
        fig.text(x + 337, 111, "HITS / VALID", 13, MUTED, True, "end")

    def plot(self, fig, t, x, y, h):
        r = self.rows[t]
        label = r["series"]
        if r["status"] not in ("ok", "off_axis"):
            reason = {
                "absent": "No self run",
                "empty": "No valid Ks",
                "choose": "Select a run",
                "incompatible": "Other method or unit",
            }[r["status"]]
            target = fig.target("tree-sources", "", t + " · " + reason)
            fig.line(x, y, x + 151, y, GRID, 1, True, hit=target)
            fig.text(x + 165, y, reason, 14, MUTED, hit=target)
            return
        total = r["valid"]
        n = r["hits"]
        desc = f"{label} · {self.method} · {n:,} / {total:,} {self.mode} · {r['missing']:,} NA"
        hit = fig.target("tree-profile", label, desc)
        palette = PALETTES[self.s.view.palette]
        color = palette[0] if r["descendant"] else "#715991" if r["outgroup"] else "#577588"
        fig.rect(x, y - h / 2, 194, h, WHITE, 3, hit)
        fig.rect(
            x + self.lo * 194 / self.axis,
            y - h / 2,
            max(0.8, (self.hi - self.lo) * 194 / self.axis),
            h,
            "#FADFAE",
            0,
            hit,
        )
        hist = self.bins[t]
        peak = max(hist)
        step = 194 / len(hist)
        for i, a in enumerate(hist):
            if a:
                height = max(0.7, (h - 2) * a / peak)
                fig.rect(x + i * step, y + h / 2 - height, step - 0.12, height, color, 0, hit)
        fig.line(x, y + h / 2, x + 194, y + h / 2, GRID, 1, hit=hit)
        if not peak:
            fig.text(x + 97, y, "Outside axis", 13, MUTED, False, "middle", hit=hit)
        digits = f"{n:,} / {total:,}"
        fig.text(x + 337, y - 8, digits, min(15, 135 / (0.68 * len(digits))), INK, True, "end", hit=hit)
        suffix = " *" if r["sampled"] else ""
        prefix = "Source   " if r["focal"] else ""
        fig.text(x + 337, y + 10, prefix + f"{n / total:.1%}" + suffix, 13, color, True, "end", hit=hit)

    def legend(self, fig, y):
        hit = fig.target("contrast", self.event["name"], self.event["name"])
        fig.rect(38, y, 18, 19, "#FADFAE", 3, hit)
        fig.text(
            66,
            y + 10,
            fit(
                f"SELF Ks    /    {self.event['name']}    /    {self.lo:g}–{self.hi:g}"
                f"    /    {self.method}    /    {self.mode}",
                fig.w - 130,
                15,
            ),
            15,
            INK,
            True,
            hit=hit,
        )
        fig.text(
            38,
            y + 36,
            "Peaks scaled within rows. Hits use all valid values. * Sampled blocks. "
            "Uncorrected Ks windows cannot establish shared events.",
            14,
            MUTED,
        )
