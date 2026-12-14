"""Conservative checks of annotated segment boundaries on one extant reference.

A direct crossing is two immediately consecutive runs from a single retained
block, one on each side of a reference boundary. Flanks separated exclusively
by unlabeled anchors in the gap are logged independently.
"""

from __future__ import annotations

import math
from bisect import bisect_left
from collections import Counter, defaultdict

from .scene import GRID, INK, MUTED, PAPER, WHITE, Scene, fit, tint
from .text import natural_key

PAGE = 12
OPTIONS = 32


def gap_points(a, b, parent, target_left, cache):
    """A nonempty gap is admissible only at *unlabeled* reference ranks.

    Do not bridge a filtered short run, repeated rank, inversion, or an
    arbitrary unmapped region. Do not assign those anchors to either side.
    """
    if a["past_index"] == b["first_index"]:
        return ()
    if parent.id not in cache:
        cache.clear()
        points = sorted((v.x, v.y) if target_left else (v.y, v.x) for v in parent.anchors)
        ts, rs = (Counter(axis) for axis in zip(*points))
        cache[parent.id] = (points, ts, rs)
    points, ts, rs = cache[parent.id]
    first = a["past_index"]
    stop = b["first_index"]
    middle = points[first:stop]
    left, right = (b, a) if a["reverse"] else (a, b)
    if not all(ts[x] == rs[y] == 1 and left["source_end"] < y < right["source_start"] for x, y in middle):
        return None
    sign = -1 if a["reverse"] else 1
    if any(sign * (points[i][1] - points[i - 1][1]) <= 0 for i in range(first, stop + 1)):
        return None
    return tuple(middle)


class Junctions:
    def __init__(self, s, projection, guide):
        self.ref = projection.ref
        self.edges = []
        index = {}
        # Number in supplied track order. Changing the chromosome display
        # order must not silently select a different reference boundary.
        for c, segments in guide.tracks.items():
            for a, b in zip(segments, segments[1:]):
                if a.group == b.group:
                    continue
                n = len(self.edges) + 1
                index[c, a.start, b.start] = n
                self.edges.append(
                    dict(
                        id=n,
                        chrom=c,
                        left=a.group,
                        right=b.group,
                        x=a.end,
                        y=b.start,
                        eligible=b.start - a.end <= guide.gap,
                        count=0,
                        gaps=0,
                    )
                )
        self.matches = defaultdict(list)
        self.gaps = defaultdict(list)
        if not self.edges:
            return
        selected = s.view.paint_boundary
        self.edge = self.edges[selected - 1]
        self.rows = []
        names = s.full_tip_order or s.study.taxa
        for target in names:
            if target == self.ref:
                continue
            if not projection.by_species.get(target):
                self.rows.append(dict(target=target, name="", state="absent"))
                continue
            for row in projection.by_species[target]:
                name = row["name"]
                runs = projection.chains.get(name, ())
                cache = {}
                hits = []
                for a, b in zip(runs, runs[1:]):
                    if a["id"] != b["id"] or a["group"] == b["group"]:
                        continue
                    # The two nearest target anchors must straddle exactly
                    # one registered boundary, in the parent block's direction.
                    if not 0 < b["start"] - a["end"] <= guide.gap:
                        continue
                    reverse = a["reverse"]
                    if not 0 < (b["x"] - a["y"]) * (-1 if reverse else 1) <= guide.gap:
                        continue
                    left, right = (b, a) if reverse else (a, b)
                    key = index.get((a["ref"], left["source_start"], right["source_start"]))
                    if not key:
                        continue
                    sample = s.samples[name]
                    parent = sample.blocks[a["id"]]
                    middle = gap_points(a, b, parent, sample.pair.left == target, cache)
                    if middle is None:
                        continue
                    record = dict(
                        state="gap" if middle else "span",
                        name=name,
                        target=target,
                        gap=len(middle),
                        chrom=a["chrom"],
                        block=a["id"],
                        before=a["group"],
                        after=b["group"],
                        start=a["end"],
                        end=b["start"],
                        reverse=reverse,
                        x=a["y"],
                        y=b["x"],
                        n1=a["n"],
                        n2=b["n"],
                        p=parent.filter_p,
                    )
                    if middle:
                        self.gaps[key].append((record, middle))
                        self.edges[key - 1]["gaps"] += 1
                    else:
                        self.matches[key].append(record)
                        self.edges[key - 1]["count"] += 1
                    if key == selected:
                        hits.append(record)
                if hits:
                    self.rows.extend(sorted(hits, key=lambda r: (natural_key(r["chrom"]), r["start"], r["block"])))
                else:
                    state = (
                        "wide"
                        if not self.edge["eligible"]
                        else "empty"
                        if not row["blocks"]
                        else "unresolved"
                        if row["qc"]["no_anchors"] == row["blocks"]
                        else "none"
                    )
                    self.rows.append(dict(target=target, name=name, state=state))
        self.pages = max(1, math.ceil(len(self.rows) / PAGE))
        self.page = min(s.view.paint_page, self.pages)
        self.visible = self.rows[(self.page - 1) * PAGE : self.page * PAGE]

    def info(self):
        if not self.edges:
            return None
        start = (self.edge["id"] - 1) // OPTIONS * OPTIONS
        return dict(
            selected=self.edge,
            total=len(self.edges),
            edges=self.edges[start : start + OPTIONS],
            previous=start,
            next=start + OPTIONS + 1 if start + OPTIONS < len(self.edges) else 0,
            page=self.page,
            pages=self.pages,
            rows=self.visible,
        )

    def records(self):
        yield [
            "reference",
            "boundary",
            "ref_chr",
            "left_group",
            "right_group",
            "left_end",
            "right_start",
            "within_step_limit",
            "spanning_blocks",
            "target",
            "comparison",
            "target_chr",
            "block",
            "relative_orientation",
            "group_before",
            "group_after",
            "target_before",
            "target_after",
            "ref_before",
            "ref_after",
            "n_before",
            "n_after",
            "parent_p_max",
        ]
        for edge in self.edges:
            base = [
                self.ref,
                edge["id"],
                edge["chrom"],
                edge["left"],
                edge["right"],
                edge["x"],
                edge["y"],
                edge["eligible"],
                edge["count"],
            ]
            if not edge["count"]:
                yield base + [""] * 14
            for hit in self.matches.get(edge["id"], ()):
                yield base + [
                    hit["target"],
                    hit["name"],
                    hit["chrom"],
                    hit["block"],
                    "reverse" if hit["reverse"] else "forward",
                    hit["before"],
                    hit["after"],
                    hit["start"],
                    hit["end"],
                    hit["x"],
                    hit["y"],
                    hit["n1"],
                    hit["n2"],
                    hit["p"],
                ]

    def gap_records(self):
        yield [
            "reference",
            "boundary",
            "ref_chr",
            "left_group",
            "right_group",
            "target",
            "comparison",
            "target_chr",
            "block",
            "relative_orientation",
            "group_before",
            "group_after",
            "target_before",
            "target_after",
            "ref_before",
            "ref_after",
            "n_before",
            "n_after",
            "parent_p_max",
            "gap_count",
            "gap_target_ranks",
            "gap_ref_ranks",
        ]
        for key in sorted(self.gaps):
            q = self.edges[key - 1]
            for h, mid in self.gaps[key]:
                yield [
                    self.ref,
                    key,
                    q["chrom"],
                    q["left"],
                    q["right"],
                    h["target"],
                    h["name"],
                    h["chrom"],
                    h["block"],
                    "reverse" if h["reverse"] else "forward",
                    h["before"],
                    h["after"],
                    h["start"],
                    h["end"],
                    h["x"],
                    h["y"],
                    h["n1"],
                    h["n2"],
                    h["p"],
                    len(mid),
                    ",".join(str(x) for x, y in mid),
                    ",".join(str(y) for x, y in mid),
                ]

    def combined(self):
        direct = self.records()
        gaps = self.gap_records()
        yield ["evidence", *next(direct), *next(gaps)[-3:]]
        for row in direct:
            yield ["direct" if row[12] else "no_direct", *row, 0, "", ""]
        for row in gaps:
            q = self.edges[row[1] - 1]
            yield ["gap", *row[:5], q["x"], q["y"], q["eligible"], q["count"], *row[5:]]


STATUS = {
    "absent": "No comparison supplied",
    "empty": "No blocks pass current filters",
    "unresolved": "Block endpoints only, no paired anchors",
    "wide": "Reference interval exceeds the rank-step limit",
    "none": "No qualifying crossing in the supplied blocks",
}


def junction_plot(s, colors):
    data = s.projection.junctions
    q = data.edge
    width = 1400
    y0 = 222
    height = 72
    bottom = y0 + height * len(data.visible)
    extra = q["gaps"] > 0
    canvas = Scene(width, bottom + 133, "Reference boundary support", s.study.demo)
    canvas.heading(
        f"{fit(s.study.display(data.ref), 290)}   /   {fit(q['chrom'], 126)}   /   "
        f"boundary {q['id']} of {len(data.edges)}   /   {q['count']} direct   /   {q['gaps']} with gap"
        f"   /   page {data.page} of {data.pages}"
    )
    low, mid, high = 373, 658, 943
    canvas.text(36, 122, "REFERENCE GROUPS", 14, MUTED, True)
    canvas.text(36, 150, "in reference order", 15, INK)
    for field, a, b, rank in (("left", low, mid - 4, q["x"]), ("right", mid + 4, high, q["y"])):
        name = q[field]
        hit = canvas.target("boundary-group", name, name)
        canvas.rect(a, 105, b - a, 55, tint(colors[name], 0.13), 6, hit)
        canvas.rect(a, 105, b - a, 6, colors[name], 2, hit)
        canvas.text(a + 14, 135, fit(name, 135, 18), 18, INK, True, hit=hit)
        canvas.text(b - 13, 135, f"{rank:,}", 15, MUTED, False, "end", hit=hit)
    canvas.text(985, 122, f"≥ {s.view.paint_min} anchors on each side", 16, INK, True)
    canvas.text(985, 150, f"Steps ≤ {s.view.paint_gap:,} ranks on both axes", 15, MUTED)
    span = max((r["end"] - r["start"] for r in data.rows if r["state"] in ("span", "gap")), default=0)
    radius = max(60, 2 * span)
    unit = (high - low) / 2 / radius
    for x, t in (
        (36, "TAXON   /   COMPARISON"),
        (266, "SEQUENCE"),
        (low, "TARGET ORDER"),
        (980, "FLANK RANKS"),
        (1149, "ANCHORS"),
        (1261, "BLOCK   /   P"),
    ):
        canvas.text(x, 196, t, 13, MUTED, True)
    canvas.text(high, 196, f"± {radius:,} ranks", 13, MUTED, True, "end")
    canvas.line(35, y0 - 5, width - 35, y0 - 5)
    for i, r in enumerate(data.visible):
        y = y0 + (i + 0.5) * height
        out = r["target"] in s.out
        if out or i % 2 == 0:
            canvas.rect(34, y - height / 2 + 1, width - 68, height - 2, "#F1EFF8" if out else PAPER, 6)
        name = r["name"]
        key = r["target"]
        ink = "#735690" if out else INK
        target = canvas.target("cross-link", name, name) if name else -1
        canvas.text(44, y - 9, fit(s.study.display(key), 200, 16), 16, ink, italic=True, hit=target)
        canvas.text(44, y + 14, fit(name or key, 200, 13), 13, MUTED, hit=target)
        if r["state"] not in ("span", "gap"):
            canvas.text(low, y, STATUS[r["state"]], 15, MUTED, hit=target)
            continue
        tip = (
            f"{name} · #{r['block']} · {r['chrom']}:{r['start']}–{r['end']}  /  "
            f"{data.ref} · {q['chrom']}:{r['x']} → {r['y']}"
        )
        hit = canvas.target("boundary-block", [name, r["block"]], tip)
        canvas.rect(258, y - 32, 1105, 64, WHITE, 0, hit, 0.001)
        canvas.text(267, y - 9, fit(r["chrom"], 92, 16), 16, INK, True, hit=hit)
        canvas.text(267, y + 14, "Reverse" if r["reverse"] else "Forward", 13, MUTED, hit=hit)
        center = (r["start"] + r["end"]) * 0.5

        def coord(rank, center=center):
            return mid + (rank - center) * unit

        canvas.line(low, y + 9, high, y + 9, GRID, 1.6, hit=hit)
        canvas.line(mid, y - 3 if r["gap"] else y - 17, mid, y + 24, MUTED, 1.15, True, hit)
        sample = s.samples[name]
        block = sample.blocks[r["block"]]
        left = sample.pair.left == key
        # Only anchors belonging to the two qualifying runs. Do not paint
        # neighboring anchors from the remainder of the parent block.
        points = sorted(a.x if left else a.y for a in block.anchors)
        cut = bisect_left(points, r["end"])
        end_left = cut - r["gap"]
        if r["gap"]:
            canvas.text(mid, y - 12, f"Gap × {r['gap']}", 13, "#995E11", True, "middle", hit=hit)
            canvas.dots([(coord(v), y + 9) for v in points[end_left:cut]], "#BA731B", 2.7, hit)
        for group, values, pos in (
            (r["before"], points[end_left - r["n1"] : end_left], (low + mid) / 2),
            (r["after"], points[cut : cut + r["n2"]], (mid + high) / 2),
        ):
            canvas.text(pos, y - 12, fit(group, 174, 15), 15, INK, True, "middle", hit=hit)
            seen = [v for v in values if abs(v - center) <= radius]
            a, b = coord(seen[0]), coord(seen[-1])
            canvas.rect(a - 2, y + 1, b - a + 4, 16, tint(colors[group], 0.26), 1, hit)
            canvas.dots([(coord(v), y + 9) for v in seen], colors[group], 2.5, hit)
        canvas.text(980, y - 9, fit(f"{r['start']:,} – {r['end']:,}", 153, 15), 15, INK, True, hit=hit)
        canvas.text(980, y + 14, fit(f"ref  {r['x']:,} → {r['y']:,}", 155, 13), 13, MUTED, hit=hit)
        canvas.text(1149, y, fit(f"{r['n1']:,} / {r['n2']:,}", 103, 15), 15, INK, True, hit=hit)
        canvas.text(1261, y - 9, fit("#" + r["block"], 98, 15), 15, INK, True, hit=hit)
        canvas.text(1261, y + 14, "NA" if r["p"] is None else f"{r['p']:.3g}", 13, MUTED, hit=hit)
    canvas.line(35, bottom + 8, width - 35, bottom + 8)
    canvas.text(
        36,
        bottom + 34,
        "Dots are target anchors. Windows center on the two nearest crossing anchors. Counts include both full runs.",
        15,
        MUTED,
    )
    line = (
        "Amber dots are unlabeled gap anchors. These rows are listed separately and excluded from direct counts."
        if extra
        else "Each row shows one block or the reason for a blank. Reverse means decreasing reference ranks along the target."
    )
    canvas.text(36, bottom + 61, line, 15, MUTED)
    canvas.text(
        36,
        bottom + 88,
        "Block P values are unadjusted. Crossings are local observations. No support here does not establish a rearrangement.",
        15,
        MUTED,
    )
    return canvas
