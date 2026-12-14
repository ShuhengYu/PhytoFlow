"""Descriptive, nonparametric Ks summaries. Never use a mode as an event call."""

from __future__ import annotations

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks

from .text import check
from .wgdi import oriented_id

# View permits horizontal limits through 20. Coordinate estimation and ranking
# must not depend on how much of a distribution the user chooses to display.
KS_DOMAIN = 20.0


def density(values, xmax, bandwidth):
    """Zero-reflected Gaussian estimate. Detect modes before cropping the plot."""
    arr = np.asarray(values, dtype=float)
    n = len(arr)
    hist, bounds = np.histogram(arr, bins=50, range=(0, xmax))
    result = dict(
        n=n,
        over=int((arr > xmax).sum()),
        hist=hist.tolist(),
        bins=bounds.tolist(),
        median=float(np.median(arr)) if n else None,
        peaks=[],
        curve=[],
        bandwidth=bandwidth,
    )
    if not n or np.ptp(arr) == 0:
        return result
    # Anchor the grid at the 0–3 reference resolution, with 8–48 bins per
    # bandwidth. Padding covers the 1.25 h sensitivity kernel (truncated at 4σ).
    step = max(min(3.0 / 512, bandwidth / 8), bandwidth / 48)
    stop = int(np.ceil((KS_DOMAIN + 6 * bandwidth) / step)) + 1
    grid = (np.arange(stop) + 0.5) * step
    domain = grid <= KS_DOMAIN
    visible = int(np.searchsorted(grid, xmax, side="right"))
    freq, _ = np.histogram(arr, bins=stop, range=(0, stop * step))

    def smooth(factor):
        vals = gaussian_filter1d(freq.astype(float), bandwidth * factor / step, mode="reflect")
        ys = vals[domain] / (n * step)
        idx, _ = find_peaks(ys, prominence=ys.max() * 0.04, distance=max(1, bandwidth / step))
        return ys, idx

    ys, idx = smooth(1)
    # A regular stride can skip a narrow mode on a wide plot. Retain the
    # envelope in each horizontal bin and both edges, in coordinate order.
    if visible > 1440:
        width = (visible + 719) // 720
        aligned = visible // width * width
        bins = ys[:aligned].reshape(-1, width)
        starts = np.arange(0, aligned, width)
        parts = [starts + bins.argmin(axis=1), starts + bins.argmax(axis=1), [0, visible - 1]]
        if aligned < visible:
            tail = ys[aligned:visible]
            parts.append([aligned + int(tail.argmin()), aligned + int(tail.argmax())])
        take = np.unique(np.concatenate(parts))
    else:
        take = slice(visible)
    result["curve"] = np.column_stack([grid[take], ys[take]]).round(8).tolist()
    if n - result["over"] < 8 or np.ptp(arr[arr <= xmax]) == 0:
        return result
    ranked = sorted(idx, key=lambda j: -ys[j])[:8]
    shown = [i for i in ranked if i < visible]
    if not shown:
        return result
    neighbours = [grid[smooth(factor)[1]] for factor in (0.75, 1.25)]
    for i in shown:
        mode = float(grid[i])
        start, end = max(0, mode - bandwidth), min(xmax, mode + bandwidth)
        near = int(((arr >= start) & (arr <= end)).sum())
        if near < 3:
            continue
        match = []
        for locations in neighbours:
            k = min(locations, key=lambda v: abs(mode - v), default=None)
            match.append(float(k) if k is not None and abs(k - mode) <= bandwidth else None)
        result["peaks"].append(
            dict(
                ks=mode,
                height=float(ys[i]),
                interval=[start, end],
                count=near,
                neighbours=match,
                persistent=all(v is not None for v in match),
            )
        )
    return result


class Sample:
    def __init__(self, pair, view, outgroups):
        self.pair = pair
        self.role = (
            ("out_self" if pair.left in outgroups else "self")
            if pair.self_pair
            else ("out_cross" if {pair.left, pair.right} & outgroups else "cross")
        )
        self.blocks = {
            b.id: b
            for b in pair.blocks
            if b.n >= view.min_length and (view.max_p == 1 or (b.filter_p is not None and b.filter_p <= view.max_p))
        }
        self.omitted_p = sum(view.max_p < 1 and b.filter_p is None for b in pair.blocks)
        self.mode = view.mode if pair.blocks else "pairs"
        self.values = []
        self.samples = []
        self.missing = self.repeats = 0
        measured = (
            self.blocks.values()
            if pair.sampled is None
            else [b for b in self.blocks.values() if b.id in pair.sampled]
        )
        self.in_sample = len(measured) if pair.sampled is not None else None
        if self.mode == "pairs":
            self.samples = [(None, None, k, v) for k, v in pair.pairs.items()]
        elif self.mode == "blocks":
            self.samples = [(b.id, None, (), b.ks) for b in measured]
        else:
            seen = {}
            for b in measured:
                for a in b.anchors:
                    one, two = oriented_id(b, a)
                    ident = tuple(sorted((one, two))) if pair.self_pair else (one, two)
                    if pair.self_pair and one == two:
                        self.repeats += 1
                        continue
                    if ident in seen:
                        check(seen[ident] == a.ks, f"{pair.name} 区块间同一基因对 Ks 冲突 / Conflicting anchor Ks.")
                        self.repeats += 1
                        continue
                    seen[ident] = a.ks
                    self.samples.append((b.id, a, (), a.ks))
        self.values = np.array([k for _, _, _, k in self.samples if k is not None], dtype=np.float64)
        self.missing = len(self.samples) - len(self.values)
        self.fit = density(self.values, view.x_max, view.bandwidth)
        self.hit = self.in_range(view.window)
        self.anchors = sum(b.n for b in self.blocks.values())

    def in_range(self, window):
        if not window:
            return set(self.blocks)
        lo, hi = window
        if self.mode == "anchors":
            return {
                x.id
                for x in self.blocks.values()
                if any(
                    a.ks is not None
                    and lo <= a.ks <= hi
                    and not (self.pair.self_pair and (x.c1, a.x) == (x.c2, a.y))
                    for a in x.anchors
                )
            }
        return {x.id for x in self.blocks.values() if x.ks is not None and lo <= x.ks <= hi}

    def evidence(self, window):
        lo, hi = window
        selected = self.in_range(window)
        return dict(
            total=len(self.values),
            hits=int(((self.values >= lo) & (self.values <= hi)).sum()),
            blocks=len(selected),
            chromosomes=len({self.blocks[i].c1 for i in selected} | {self.blocks[i].c2 for i in selected}),
        )

    def info(self):
        pair = self.pair
        return dict(
            name=pair.name,
            left=pair.left,
            right=pair.right,
            source=pair.source,
            method=pair.method,
            role=self.role,
            mode=self.mode,
            blocks=len(self.blocks),
            raw=len(pair.blocks),
            lens=[len(c) for c in pair.lens],
            hit=len(self.hit),
            anchors=self.anchors,
            omitted_p=self.omitted_p,
            warnings=pair.warnings,
            missing=self.missing,
            sampled=len(pair.sampled) if pair.sampled is not None else None,
            in_sample=self.in_sample,
            ks_subset=pair.subset,
            dual_ks=pair.dual_ks,
            extension=pair.extension,
            repeats=self.repeats,
            duplicates=pair.duplicates,
            **self.fit,
        )
