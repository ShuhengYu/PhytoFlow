"""Leave one sequence out of a self comparison, keeping the chosen Ks window fixed."""

from __future__ import annotations

import math
from collections import Counter

import numpy as np

from .density import density
from .scene import GRID, INK, MUTED, PALETTES, PAPER, Scene, fit, tint


class Omission:
    size = 12

    def __init__(self, s):
        a = s.current
        self.series = a.pair.name
        self.unit = a.mode
        self.method = a.pair.method
        self.low, self.high = s.view.window
        self.xmax = s.view.x_max
        self.h = s.view.bandwidth
        self.pages = math.ceil(len(a.pair.lens[0]) / self.size)
        self.view = s.view
        self.total = a.fit["n"]
        self.missing = a.missing
        self.left = max(0, self.low - max(self.h * 1.5, (self.high - self.low) / 2))
        self.right = min(self.xmax, self.high + max(self.h * 1.5, (self.high - self.low) / 2))
        # The index of a valid observation in a.values can occur at most twice,
        # once for each endpoint chromosome. Same-chromosome pairs occur once.
        by_chr = {c: [] for c in a.pair.lens[0]}
        dropped = Counter()
        index = 0
        for block, _, _, value in a.samples:
            data = a.blocks[block]
            for chrom in {data.c1, data.c2}:
                if value is not None:
                    by_chr[chrom].append(index)
                else:
                    dropped[chrom] += 1
            if value is not None:
                index += 1
        self.curves = {}
        self.primary = self._one(None, a.values, a.fit, 0)
        self.trials = []
        keep = np.ones(self.total, dtype=bool)
        for c, omit in by_chr.items():
            if omit:
                keep[omit] = False
                values = a.values[keep]
                keep[omit] = True
                fit = density(values, self.xmax, self.h)
                row = self._one(c, values, fit, dropped[c])
            else:
                row = dict(
                    self.primary,
                    chromosome=c,
                    removed_missing=dropped[c],
                    state="unrepresented",
                    missing=self.missing - dropped[c],
                    position=None,
                    persistent=None,
                )
                self.curves[c] = []
            self.trials.append(row)
        self.evaluated = sum(r["state"] in ("mode", "absent") for r in self.trials)
        self.detected = sum(r["state"] == "mode" for r in self.trials)
        self.sensitive = sum(r["persistent"] is False for r in self.trials)
        self.sparse = sum(r["state"] == "insufficient" for r in self.trials)
        self.unrepresented = sum(r["state"] == "unrepresented" for r in self.trials)

    def _one(self, c, values, fit, removed_missing):
        valid = fit["n"]
        hits = int(((values >= self.low) & (values <= self.high)).sum())
        n_axis = valid - fit["over"]
        enough = n_axis >= 8 and np.ptp(values[values <= self.xmax]) > 0
        choice = (
            next((peak for peak in fit["peaks"] if self.low <= peak["ks"] <= self.high), None) if enough else None
        )
        self.curves[c] = [(x, y) for x, y in fit["curve"] if self.left <= x <= self.right]
        return dict(
            chromosome=c,
            removed=self.total - valid,
            removed_missing=removed_missing,
            valid=valid,
            missing=self.missing - removed_missing,
            axis=n_axis,
            hits=hits,
            fraction=hits / valid if valid else None,
            position=choice["ks"] if choice else None,
            persistent=choice["persistent"] if choice else None,
            state="insufficient" if not enough else "mode" if choice else "absent",
        )

    def current(self, page=None):
        start = ((page or self.view.ks_omit_page) - 1) * self.size
        return self.trials[start : start + self.size]

    def info(self):
        return dict(
            baseline=self.primary,
            rows=self.current(),
            pages=self.pages,
            evaluated=self.evaluated,
            detected=self.detected,
            sensitive=self.sensitive,
            insufficient=self.sparse,
            unrepresented=self.unrepresented,
            total=len(self.trials),
        )

    def records(self):
        names = list(self.primary)
        yield ["comparison", "method", "unit", "low", "high", "axis_max", "bandwidth", "scope", *names]
        for r in [self.primary, *self.trials]:
            yield [
                self.series,
                self.method,
                self.unit,
                self.low,
                self.high,
                self.xmax,
                self.h,
                "all" if r is self.primary else "omit",
                *[r[k] for k in names],
            ]


def omission_plot(s):
    d = s.omission
    hue, blue, orange = PALETTES[s.view.palette][:3]
    rows = [d.primary, *d.current(s.view.ks_omit_page)]
    w = 1270
    h = max(477, 307 + 40 * len(rows))
    fig = Scene(w, h, "Ks sensitivity to chromosome omission", s.study.demo)
    unit = "block medians" if d.unit == "blocks" else "unique self anchors"
    fig.heading(
        f"{fit(d.series, 280)}    /    {unit}    /    bandwidth {d.h:.4g}    /    window {d.low:.4g}–{d.high:.4g}    /    page {s.view.ks_omit_page} of {d.pages}"
    )
    fig.text(36, 110, f"Mode in window    {d.detected} / {d.evaluated} informative omissions", 17, hue, True)
    fig.text(
        w - 39,
        110,
        f"No valid data removed    {d.unrepresented}       Insufficient after omission    {d.sparse}",
        15,
        MUTED,
        False,
        "end",
    )
    left, right, top = 546, 969, 185
    ymax = max((y for pts in d.curves.values() for _, y in pts), default=1) or 1

    def x(t):
        return left + (t - d.left) / (d.right - d.left) * (right - left)

    for pos, title, align in [
        (37, "OMIT", "start"),
        (215, "REMOVED", "end"),
        (311, "VALID", "end"),
        (402, "IN RANGE", "end"),
        (506, "SHARE", "end"),
        (1056, "MODE", "end"),
        (1088, "DETECTION", "start"),
    ]:
        fig.text(pos, 151, title, 13, MUTED, True, align)
    fig.text(left, 151, f"{d.left:.3g}", 13, MUTED)
    fig.text((left + right) / 2, 151, "LOCAL DENSITY   /   Ks", 13, MUTED, True, "middle")
    fig.text(right, 151, f"{d.right:.3g}", 13, MUTED, False, "end")
    for i, r in enumerate(rows):
        y = top + i * 40
        if not i or i % 2 == 0:
            fig.rect(32, y - 18, w - 64, 36, tint(hue, 0.08) if not i else PAPER, 5)
        fig.rect(x(d.low), y - 18, x(d.high) - x(d.low), 36, "#FCEED5")
        mode = r["position"]
        state = r["state"]
        color = (hue if r["persistent"] else blue) if mode is not None else orange if state == "absent" else MUTED
        c = r["chromosome"]
        label = "All" if c is None else c
        name = {
            "mode": "3 bandwidths" if r["persistent"] else "Sensitive",
            "absent": "No mode",
            "insufficient": "Insufficient",
            "unrepresented": "No data removed",
        }[state]
        tag = fig.target("omit-row", i, f"{label} · {name} · {r['valid']:,} valid")
        fig.text(37, y, fit(label, 92, 15), 15, INK, True, hit=tag)
        for j, k in enumerate(("removed", "valid", "hits")):
            fig.text((215, 311, 402)[j], y, f"{r[k]:,}" if i or j else "—", 15, INK, not i, "end", hit=tag)
        share = r["fraction"]
        fig.text(506, y, f"{share:.1%}" if share is not None else "—", 15, INK, False, "end", hit=tag)
        base = y + 14
        fig.line(left, base, right, base, GRID)
        pts = [(x(t), base - z * 29 / ymax) for t, z in d.curves[c]]
        if len(pts) > 1:
            fig.path(pts, color, 1.9, hit=tag)
            if mode is not None:
                px = x(mode)
                py = min(pts, key=lambda p: abs(p[0] - px))[1]
                fig.point(px, py, 4, color, tag)
        fig.text(1056, y, f"{mode:.4g}" if mode is not None else "—", 15, color, True, "end", hit=tag)
        fig.text(1088, y, name, 14, color, True, hit=tag)
    fig.line(35, h - 105, w - 35, h - 105)
    fig.text(
        35,
        h - 80,
        "Each omission drops both orientations touching that sequence. Shares use retained valid values, including values beyond the axis.",
        14,
        INK,
        True,
    )
    fig.text(
        35,
        h - 56,
        "The tallest reported mode in the fixed window is marked. The three-bandwidth check looks for nearby modes within one bandwidth.",
        14,
        MUTED,
    )
    fig.text(
        35,
        h - 32,
        "The subsets overlap. Frequencies are descriptive, not confidence levels or independent replication.",
        14,
        MUTED,
    )
    return fig
