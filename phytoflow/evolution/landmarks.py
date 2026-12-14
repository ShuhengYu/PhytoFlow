"""Transfer labels from rank intervals through observed, collinear anchor runs.

No interpolation beyond the outer anchors, random gap filling, guessing from
block endpoints, or conversion from physical to ordinal coordinates.
"""

from __future__ import annotations

from bisect import bisect_right
from collections import Counter


def reference_issue(s):
    ref = s.view.reference
    if not s.depth or ref not in s.study.tracks:
        return "no_track"
    if s.study.units[ref] != "order":
        return "unit"
    if s.depth.estimated:
        return "lens"
    for chrom, rows in s.study.tracks[ref].items():
        if rows[0].start < 1 or rows[-1].end > s.depth.lens.get(chrom, 0):
            return "extent"
    return ""


class Landmarks:
    def __init__(self, s):
        self.minimum = s.view.paint_min
        self.gap = s.view.paint_gap
        self.tracks = s.study.tracks[s.view.reference]
        self.starts = {c: [r.start for r in rows] for c, rows in self.tracks.items()}

    def lookup(self, chrom, rank):
        i = bisect_right(self.starts.get(chrom, ()), rank) - 1
        if i >= 0:
            feature = self.tracks[chrom][i]
            if rank <= feature.end:
                return feature
        return None

    def project(self, block, first, counts):
        """Target on the left if first. Preserve each input interval, even for identical labels."""
        if not block.anchors or len(block.anchors) != block.n:
            counts["no_anchors"] += 1
            return
        chrom, ref = (block.c1, block.c2) if first else (block.c2, block.c1)
        points = sorted((a.x, a.y) if first else (a.y, a.x) for a in block.anchors)
        ts = Counter(t for t, _ in points)
        rs = Counter(r for _, r in points)
        counts["observed"] += len(points)
        sign = -1 if block.reverse else 1
        feature = None
        start = end = x = y = n = 0
        for i, (t, r) in enumerate(points):
            current = self.lookup(ref, r)
            if ts[t] > 1 or rs[r] > 1:
                counts["collisions"] += 1
                current = None
            elif current is None:
                counts["unmapped"] += 1
            if n and (current is not feature or t - end > self.gap or not 0 < sign * (r - y) <= self.gap):
                yield from self.finish(block, chrom, ref, feature, start, end, x, y, n, i, counts)
                n = 0
            if current is not None:
                if not n:
                    feature, start, x = current, t, r
                end, y = t, r
                n += 1
        if n:
            yield from self.finish(block, chrom, ref, feature, start, end, x, y, n, len(points), counts)

    def finish(self, block, chrom, ref, feature, start, end, x, y, n, stop, counts):
        if n < self.minimum:
            counts["short"] += n
            return
        counts["retained"] += n
        counts["runs"] += 1
        yield dict(
            id=block.id,
            chrom=chrom,
            start=start,
            end=end,
            ref=ref,
            x=x,
            y=y,
            n=n,
            ks=block.ks,
            reverse=block.reverse,
            group=feature.group,
            source_start=feature.start,
            source_end=feature.end,
            first_index=stop - n,
            past_index=stop,
        )
