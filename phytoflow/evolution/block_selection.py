"""Compare long-block selection to the same number of blocks in a fixed hash order."""

from __future__ import annotations

import hashlib
import json
import math
from statistics import median

from .scene import GRID, INK, MUTED, PALETTES, PAPER, WHITE, Scene, fit, tint


def fallback(pair, b):
    """A stable, Ks-blind priority for imports without sample metadata."""
    fields = [pair.left, pair.right, b.id, b.c1, b.a, b.b, b.c2, b.c, b.d]
    return hashlib.sha256(json.dumps(fields, ensure_ascii=False, separators=(",", ":")).encode()).hexdigest()


def levels(n, k):
    # The points are actual subsets. Use no more than 40 geometric steps, plus
    # the selected value and the 48-block pilot when it exists.
    return sorted({1, n, k, min(n, 48)} | {round(n ** (i / 40)) for i in range(1, 40)})


def cut_range(ordered, hit, k):
    """Exact range over any choice within the tied anchor count at position k.

    Missing medians occupy a selection slot. For each possible number of
    selected missing values, the denominator is fixed and the fewest or most
    possible hits give the two extreme ratios. A zero denominator stays undefined.
    """
    size = ordered[k - 1].n
    fixed = [r for r in ordered if r.n > size]
    tied = [r for r in ordered if r.n == size]
    take = k - len(fixed)
    hits = sum(hit(b) for b in fixed)
    valid = sum(b.ks is not None for b in fixed)
    yes = sum(hit(b) for b in tied)
    unknown = sum(b.ks is None for b in tied)
    no = len(tied) - yes - unknown
    lo, hi, empty = None, None, False
    for avail in range(max(0, take - unknown), min(yes + no, take) + 1):
        denom = valid + avail
        if not denom:
            empty = True
            continue
        lower = (hits + max(0, avail - no)) / denom
        upper = (hits + min(yes, avail)) / denom
        lo = lower if lo is None else min(lo, lower)
        hi = upper if hi is None else max(hi, upper)
    return dict(
        anchors=size, size=len(tied), take=take, through=len(fixed) + len(tied), min=lo, max=hi, can_empty=empty
    )


class Selection:
    """Operate only on the active, already filtered block observations."""

    def __init__(self, s):
        a, v = s.current, s.view
        p = a.pair
        self.series, self.role, self.method = p.name, a.role, p.method
        self.low, self.high = v.window
        self.k = v.ks_prefix
        self.length, self.p = v.min_length, v.max_p
        self.retained = len(a.blocks)
        pool = [a.blocks[b] for b, _, _, _ in a.samples]
        self.n = len(pool)
        self.scheme = "verified sample" if p.block_order is not None else "coordinate hash"
        self.hashes = {b.id: p.block_order[b.id] if p.block_order is not None else fallback(p, b) for b in pool}
        self.by_hash = sorted(pool, key=lambda b: (self.hashes[b.id], b.id))
        self.by_size = sorted(self.by_hash, key=lambda b: -b.n)
        self.ties = cut_range(self.by_size, self.hit, self.k)
        self.summary = [self.stats(pool), self.stats(self.by_size[: self.k]), self.stats(self.by_hash[: self.k])]
        first = {b.id for b in self.by_size[: self.k]}
        self.shared = sum(b.id in first for b in self.by_hash[: self.k])
        self.sizes = levels(self.n, self.k)
        self.trials = [list(self.series_stats(rows)) for rows in (self.by_size, self.by_hash)]

    def hit(self, b):
        return b.ks is not None and self.low <= b.ks <= self.high

    def stats(self, blocks):
        values = [b.ks for b in blocks if b.ks is not None]
        hits = sum(self.hit(b) for b in blocks)
        return dict(
            k=len(blocks),
            valid=len(values),
            missing=len(blocks) - len(values),
            hits=hits,
            fraction=hits / len(values) if values else None,
            median=median(values) if values else None,
        )

    def series_stats(self, blocks):
        valid = hits = 0
        steps = set(self.sizes)
        for n, b in enumerate(blocks, 1):
            valid += b.ks is not None
            hits += self.hit(b)
            if n in steps:
                yield dict(
                    k=n,
                    valid=valid,
                    missing=n - valid,
                    hits=hits,
                    fraction=hits / valid if valid else None,
                    block=b.id,
                    anchors=b.n,
                )

    def info(self):
        return dict(
            name=self.series,
            n=self.n,
            k=self.k,
            retained=self.retained,
            scheme=self.scheme,
            summary=self.summary,
            shared=self.shared,
            ties=self.ties,
            cutoffs=[r[self.k - 1].id for r in (self.by_size, self.by_hash)],
        )

    def records(self):
        yield [
            "comparison",
            "role",
            "estimator",
            "min_anchors",
            "max_p",
            "Ks_min",
            "Ks_max",
            "retained",
            "pool",
            "hash_source",
            "order",
            "k",
            "focused",
            "valid",
            "missing",
            "hits",
            "fraction",
            "median_at_focus",
            "last_block",
            "last_anchor_count",
            "shared_at_focus",
            "tied_at_focus",
            "take_tied",
            "include_all_k",
            "tie_min",
            "tie_max",
            "tie_can_be_empty",
        ]
        for i, (mode, rows) in enumerate(zip(("anchor_count", "hash"), self.trials)):
            for row in rows:
                focus = row["k"] == self.k
                tied = [self.ties[t] for t in ("size", "take", "through", "min", "max", "can_empty")]
                yield [
                    self.series,
                    self.role,
                    self.method,
                    self.length,
                    self.p,
                    self.low,
                    self.high,
                    self.retained,
                    self.n,
                    self.scheme,
                    mode,
                    row["k"],
                    int(focus),
                    row["valid"],
                    row["missing"],
                    row["hits"],
                    row["fraction"],
                    self.summary[i + 1]["median"] if focus else None,
                    row["block"],
                    row["anchors"],
                    self.shared if focus else None,
                    *(tied if focus and not i else [None] * len(tied)),
                ]

    def members(self):
        yield [
            "comparison",
            "block",
            "anchors",
            "median_Ks",
            "in_window",
            "hash_sha256",
            "hash_rank",
            "size_rank",
            "k",
            "in_hash_prefix",
            "in_size_prefix",
        ]
        ranks = {b.id: i for i, b in enumerate(self.by_size, 1)}
        for i, b in enumerate(self.by_hash, 1):
            r = ranks[b.id]
            yield [
                self.series,
                b.id,
                b.n,
                b.ks,
                None if b.ks is None else int(self.hit(b)),
                self.hashes[b.id],
                i,
                r,
                self.k,
                int(i <= self.k),
                int(r <= self.k),
            ]


def label_pct(v):
    return "NA" if v is None else f"{v:.1%}"


def selection_plot(s):
    d = s.block_selection
    primary, second, third = PALETTES[s.view.palette][:3]
    size, fixed = primary, "#B85426" if s.view.palette == "coast" else third
    w = 1264
    fig = Scene(w, 832, "Ks window sensitivity to block selection", s.study.demo)
    fig.heading(
        f"{fit(d.series, 286)}    /    window {d.low:g}–{d.high:g}    /    {d.n:,} in pool of "
        f"{d.retained:,} retained blocks    /    {d.scheme}"
    )
    colors = (INK, size, fixed)
    labels = ("All in pool", "Most anchors", "Hash order")
    for i, (a, cl, name) in enumerate(zip(d.summary, colors, labels)):
        x = 36 + 404 * i
        fig.rect(x, 103, 384, 116, PAPER if not i else tint(cl, 0.085), 8)
        fig.text(x + 16, 128, f"{name}   /   k = {a['k']:,}", 16, cl, True)
        fig.text(x + 16, 162, label_pct(a["fraction"]), 24, cl, True)
        fig.text(x + 145, 163, f"{a['hits']:,} / {a['valid']:,} valid", 16, INK)
        m = "NA" if a["median"] is None else f"{a['median']:.4g}"
        fig.text(x + 16, 195, f"Median Ks  {m}     ·     Missing  {a['missing']:,}", 15, MUTED)
    fig.text(36, 258, "Window hits among valid block medians", 18, INK, True)
    for j, (name, c) in enumerate(zip(labels[1:], colors[1:])):
        x = 683 + j * 237
        fig.line(x, 258, x + 52, 258, c, 3, dashed=bool(j))
        fig.text(x + 65, 258, name, 15, c, True)
    left, right = 105, w - 64

    def px(n):
        return left + (right - left) * math.log(n) / math.log(d.n)

    def py(frac):
        return 566 - 260 * frac

    for i in range(5):
        y = py(i / 4)
        fig.line(left, y, right, y, GRID)
        fig.text(left - 14, y, f"{i * 25}%", 14, MUTED, False, "end")
    xx = px(d.k)
    fig.line(xx, 284, xx, 566, second, 1.7, True)
    if d.ties["min"] is not None and d.ties["max"] > d.ties["min"]:
        fig.line(xx, py(d.ties["min"]), xx, py(d.ties["max"]), tint(size, 0.36), 9)
    # Always show the full pool, with well-separated, logarithmic integer labels.
    last = None
    for k in sorted({1, d.n, *[m * 10**i for m in (1, 2, 5) for i in range(5) if m * 10**i < d.n]}):
        x = px(k)
        if k != d.n and (right - x < 76 or (last is not None and x - last < 74)):
            continue
        fig.line(x, 566, x, 573, MUTED)
        fig.text(x, 591, f"{k:,}", 14, MUTED, False, "middle")
        last = x
    for j, rows in enumerate(d.trials):
        c = colors[j + 1]
        before = None
        for r in rows:
            if r["fraction"] is None:
                before = None
                continue
            x, y = px(r["k"]), py(r["fraction"])
            if before:
                fig.line(*before, x, y, c, 2.5, dashed=bool(j))
            before = (x, y)
            detail = f"k = {r['k']:,}   ·   {labels[j + 1]}   {r['hits']:,} / {r['valid']:,}   ·   missing {r['missing']:,}"
            target = fig.target("prefix-size", r["k"], detail)
            rad = (7 if r["k"] == d.k else 4) + (1 if not j else 0)
            fig.point(x, y, rad, c, hit=target)
            if j:
                fig.point(x, y, rad * 0.5, WHITE, hit=target)
    fig.text(w / 2, 623, "Number of blocks kept (k)    ·    logarithmic scale", 16, INK, True, "middle")
    fig.rect(36, 650, w - 72, 89, tint(second, 0.07), 7)
    t = d.ties
    fig.text(
        52,
        676,
        f"k = {d.k:,}     /     Shared blocks   {d.shared:,}     /     "
        f"At cutoff   {t['take']:,} of {t['size']:,}     /     Anchor count   {t['anchors']:,}",
        16,
        INK,
        True,
    )
    bounds = "no valid median" if t["min"] is None else f"{label_pct(t['min'])} to {label_pct(t['max'])}"
    if t["min"] is not None and t["min"] == t["max"]:
        bounds = label_pct(t["min"]) + "   (fixed)"
    empty = "   ·   An empty denominator is possible." if t["can_empty"] else ""
    fig.text(52, 712, f"Possible hit fraction across cutoff ties    {bounds}{empty}", 15, INK)
    fig.text(
        36,
        767,
        "The fixed hash resolves equal anchor counts. Missing medians use a slot and are excluded from the denominator.",
        15,
        MUTED,
    )
    note = "Only sampled blocks enter this comparison. " if d.retained != d.n else "The two subsets can overlap. "
    fig.text(
        36,
        799,
        note + "Fractions include off-axis values. No inference of orthology or duplication time.",
        15,
        MUTED,
    )
    return fig
