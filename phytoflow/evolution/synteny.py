"""Dot plots use actual anchors. Circles use block spans; no invented intermediate genes."""

from __future__ import annotations

import math

from .figures import TITLES
from .scene import INK, MUTED, PALETTES, PAPER, Scene, fit, short


class Axis:
    def __init__(self, lens, start, length, gap=0):
        self.start = start
        self.items = {}
        step = (length - gap * len(lens)) / sum(lens.values())
        pos = start
        for name, n in lens.items():
            self.items[name] = (pos, pos + n * step)
            pos += n * step + gap
        self.step = step

    def coord(self, chrom, i):
        return self.items[chrom][0] + self.step * (i - 0.5)


def target(fig, b):
    val = f"{b.ks:.4g}" if b.ks is not None else "NA"
    return fig.target("block", b.id, f"#{b.id} · {b.c1}:{b.a}–{b.b} ↔ {b.c2}:{b.c}–{b.d} · n={b.n} · Ks {val}")


def axis_labels(names, species):
    """Remove only a shared, literal species prefix. Never strip chromosome numbers."""
    for sep in ("_", ".", "-"):
        key = species + sep
        if all(c.startswith(key) and len(c) > len(key) for c in names):
            return {c: c[len(key) :] for c in names}
    return {c: c for c in names}


def suffix(label, width, size):
    return fit(label[::-1], width, size)[::-1]


def prepare(s, chart):
    smp = s.current
    pair = smp.pair
    title, source = TITLES[chart], pair.source
    if s.study.atlas:
        title = "Single-copy marker pairs" if chart == "dots" else "Runs of ordered markers"
        source = "sampled HOGs"
    fig = Scene(1190, 782, title, s.study.demo)
    fig.heading(
        f"{short(pair.name, 44)}    /    {len(smp.blocks):,} blocks    /    {smp.anchors:,} anchors    /    {source}"
    )
    palette = PALETTES[s.view.palette]
    return smp, pair, fig, palette


def block_color(s, b, palette):
    if s.view.block == b.id:
        return "#BD325F"
    if s.view.window and b.id not in s.current.hit:
        return "#CBD7DE"
    return palette[2] if b.reverse else palette[0]


def info(s, fig, smp, palette, note):
    v, pair = s.view, smp.pair
    x = 862
    fig.line(825, 115, 825, 724)
    fig.text(x, 144, "COMPARISON", 13, MUTED, True)
    fig.text(x, 182, fit(pair.left + "  ×  " + pair.right, 297, 21), 21, INK, True)
    unit = "sequence groups" if s.study.atlas else "chromosomes"
    fig.text(x, 219, f"{len(pair.lens[0])} × {len(pair.lens[1])} {unit}", 16, MUTED)
    extent = "Observed span only" if "inferred_extent" in pair.warnings else "Lengths from lens"
    scale = "Ranks within sampled markers" if s.study.atlas else extent + "   /   gene order"
    fig.text(x, 247, scale, 14, MUTED)
    for k, (color, name) in enumerate(
        [(palette[0], "Forward"), (palette[2], "Reverse"), ("#BD325F", "Selected block")]
    ):
        fig.line(x, 293 + k * 29, x + 23, 293 + k * 29, color, 4)
        fig.text(x + 36, 293 + k * 29, name, 15)
    if v.window:
        fig.text(x, 413, f"Ks  {v.window[0]:.4g} – {v.window[1]:.4g}", 18, INK, True)
        by = "block median" if v.mode == "blocks" else "any valid anchor"
        fig.text(x, 440, f"{len(smp.hit):,} blocks   /   {by}", 15, MUTED)
        fig.text(x, 465, "Gray = outside range or missing Ks", 14, MUTED)
    fig.rect(x - 6, 507, 300, 177, PAPER, 9)
    if v.block:
        b = smp.blocks[v.block]
        ks = f"{b.ks:.5g}" if b.ks is not None else "NA"
        fig.text(x + 11, 537, fit("Block  " + b.id, 265, 18), 18, INK, True)
        fig.text(x + 11, 573, fit(f"{b.c1}    {b.a:,} – {b.b:,}", 263), 16)
        fig.text(x + 11, 601, fit(f"{b.c2}    {b.c:,} – {b.d:,}", 263), 16)
        fig.text(x + 11, 648, f"n = {b.n:,}    /    Ks = {ks}", 16, MUTED)
    else:
        fig.text(x + 11, 536, "LARGEST BLOCKS", 13, MUTED, True)
        first, second = (axis_labels(axis, species) for axis, species in zip(pair.lens, (pair.left, pair.right)))
        for j, b in enumerate(sorted(smp.blocks.values(), key=lambda b: -b.n)[:4]):
            action = target(fig, b)
            y = 568 + j * 30
            fig.text(x + 11, y, fit("#" + b.id, 72, 14), 14, INK, True, hit=action)
            fig.text(
                x + 92, y, suffix(first[b.c1], 56, 14) + " / " + suffix(second[b.c2], 56, 14), 14, MUTED, hit=action
            )
            fig.text(x + 271, y, f"{b.n:,}", 14, INK, True, "end", hit=action)
    fig.text(38, 755, note, 14, MUTED)


def axis_targets(fig, smp, selected, *, shared=False):
    """Walk filtered blocks on a sequence, longest first, with a separate index per side."""
    groups = {}
    for block in sorted(smp.blocks.values(), key=lambda b: -b.n):
        groups.setdefault((0, block.c1), []).append(block)
        if not shared or block.c1 != block.c2:
            groups.setdefault((0 if shared else 1, block.c2), []).append(block)

    def link(side, name):
        label = (smp.pair.left, smp.pair.right)[side] + " · " + name
        rows = groups.get((side, name))
        if not rows:
            return fig.target("axis", name, label + " · no matching blocks")
        current = next((i for i, row in enumerate(rows) if row.id == selected), -1)
        rank = (current + 1) % len(rows)
        row = rows[rank]
        tip = f"{label} · #{row.id} · {rank+1}/{len(rows)} · n={row.n}"
        return fig.target("block", row.id, tip)

    return link


def dotplot(s):
    smp, pair, fig, palette = prepare(s, "dots")
    link = axis_targets(fig, smp, s.view.block)
    x0, y0, w, height = 115, 148, 630, 530
    xaxis, yaxis = Axis(pair.lens[1], x0, w), Axis(pair.lens[0], y0, height)
    horizontal = axis_labels(xaxis.items, pair.right)
    vertical = axis_labels(yaxis.items, pair.left)
    last = -100
    for c, (a, b) in xaxis.items.items():
        fig.line(a, y0, a, y0 + height)
        if (a + b) / 2 - last >= 31:
            last = (a + b) / 2
            tag = link(1, c)
            label = horizontal[c]
            rotate = fit(label, max(30, b - a - 2), 14) != label
            fig.text(
                last,
                y0 + height + 19,
                suffix(label, 53 if rotate else max(30, b - a - 2), 14),
                14,
                MUTED,
                False,
                "end" if rotate else "middle",
                angle=-45 if rotate else 0,
                hit=tag,
            )
    last = -100
    for c, (a, b) in yaxis.items.items():
        fig.line(x0, a, x0 + w, a)
        if (a + b) / 2 - last >= 17:
            last = (a + b) / 2
            tag = link(0, c)
            fig.text(x0 - 9, last, suffix(vertical[c], 69, 14), 14, MUTED, False, "end", hit=tag)
    fig.line(x0 + w, y0, x0 + w, y0 + height)
    fig.line(x0, y0 + height, x0 + w, y0 + height)
    fig.text(x0 + w / 2, 116, fit(s.study.display(pair.right), 610, 18), 18, INK, True, "middle", italic=True)
    fig.text(
        24,
        y0 + height / 2,
        fit(s.study.display(pair.left), 510, 18),
        18,
        INK,
        True,
        "middle",
        angle=-90,
        italic=True,
    )
    stride = max(1, math.ceil(smp.anchors / 100000))
    sampling = stride > 1
    blocks = sorted(smp.blocks.values(), key=lambda b: (b.id == s.view.block, b.id in smp.hit))
    # Cap the number of paths, not the numerical result or exported TSV.
    if len(blocks) > 3200:
        blocks = sorted(blocks, key=lambda b: (b.id == s.view.block, b.id in smp.hit, b.n))[-3200:]
        sampling = True
    for b in blocks:
        tag = target(fig, b)
        c = block_color(s, b, palette)
        chosen = b.id == s.view.block
        if not b.anchors:
            fig.line(
                xaxis.coord(b.c2, b.c),
                yaxis.coord(b.c1, b.a),
                xaxis.coord(b.c2, b.d),
                yaxis.coord(b.c1, b.b),
                c,
                3 if chosen else 1.55,
                True,
                tag,
            )
            continue
        step = max(1, math.ceil(len(b.anchors) / 14000)) if chosen else stride
        xy = [(xaxis.coord(b.c2, a.y), yaxis.coord(b.c1, a.x)) for a in b.anchors[::step]]
        fig.dots(xy, c, 3.4 if chosen else 1.1 if smp.anchors > 32000 else 1.65, tag)
    note = "Rows = first species. Columns = second. Dashed spans have no individual anchor positions."
    if sampling:
        note = f"Overview sampled · {len(blocks):,} blocks drawn, anchor stride {stride}. Unabridged data in project tables."
    info(s, fig, smp, palette, note)
    return fig


def circle(s):
    smp, pair, fig, palette = prepare(s, "circle")
    link = axis_targets(fig, smp, s.view.block, shared=pair.self_pair)
    cx, cy, radius = 420, 421, 261
    number = len(pair.lens[0]) + (0 if pair.self_pair else len(pair.lens[1]))
    gap = min(0.033, 1.05 / number)
    start = -math.pi / 2 + gap / 2
    if pair.self_pair:
        one = two = Axis(pair.lens[0], start, 2 * math.pi, gap)
        sides = [one]
    else:
        one = Axis(pair.lens[0], start + 0.03, math.pi - 0.06, gap)
        two = Axis(pair.lens[1], start + math.pi + 0.03, math.pi - 0.06, gap)
        sides = [one, two]

    def pt(a, r):
        return (cx + math.cos(a) * r, cy + math.sin(a) * r)

    for side, axis in enumerate(sides):
        last = -100
        labels = axis_labels(axis.items, (pair.left, pair.right)[side])
        for i, (name, (a, b)) in enumerate(axis.items.items()):
            color = palette[(1 if side == 0 else 3) if not pair.self_pair else i % len(palette)]
            count = max(3, round((b - a) * 62))
            arc = [pt(a + (b - a) * k / count, radius) for k in range(count + 1)]
            tag = link(side, name)
            fig.path(arc, color, 17, hit=tag)
            for j in range(1, int((b - a) / 0.06)):
                ang = a + j * 0.06
                fig.line(*pt(ang, radius + 10), *pt(ang, radius + 13), color, 1)
            mid = (a + b) / 2
            if mid - last > 0.099 and b - a >= 0.07:
                last = mid
                angle = math.degrees(mid)
                rotate = angle + 90 if math.sin(mid) <= 0 else angle - 90
                fig.text(
                    *pt(mid, radius + 28),
                    suffix(labels[name], max(25, (b - a) * 275), 14),
                    14,
                    INK,
                    True,
                    "middle",
                    angle=rotate,
                    hit=tag,
                )
    ranked = sorted(smp.blocks.values(), key=lambda b: (b.id == s.view.block, b.id in smp.hit, b.n))
    links = ranked[-420:]
    for b in links:
        t = one.coord(b.c1, (b.a + b.b) / 2)
        z = two.coord(b.c2, (b.c + b.d) / 2)
        rr = radius - 13
        cr = rr * (0.24 + 0.68 * (1 - abs(math.sin((z - t) / 2))))
        if abs(z - t) < 0.02:
            cr *= 0.7
        pts = [pt(t, rr), pt(t, cr), pt(z, cr), pt(z, rr)]
        chosen = s.view.block == b.id
        width = 5 if chosen else max(0.9, min(6, math.sqrt(b.n) * 0.33))
        alpha = 1 if chosen else 0.13 if s.view.block else max(0.16, min(0.63, 48 / (len(links) + 1)))
        c = block_color(s, b, palette)
        fig.path(pts, c, width, hit=target(fig, b), curve=True, alpha=alpha)
    if not pair.self_pair:
        for i, name in enumerate([pair.right, pair.left]):
            fig.rect(56 + i * 390, 721, 15, 13, palette[3 if i == 0 else 1], 2)
            fig.text(80 + i * 390, 728, fit(name, 290, 15), 15, INK, True)
    note = f"{len(links):,} of {len(ranked):,} blocks · links join midpoints. Width scales with √n."
    if len(links) < len(ranked):
        note += " Selected, in-window and longer blocks first."
    info(s, fig, smp, palette, note)
    return fig
