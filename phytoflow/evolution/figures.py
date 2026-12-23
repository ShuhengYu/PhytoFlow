"""Dated tree, branch changes and chromosome paint, with stable clade identities."""

from __future__ import annotations

import colorsys
import math

from . import branch_rows
from .scene import GAIN, GRID, INK, LOSS, MUTED, PALETTES, WHITE, Scene, fit, short, tint
from .text import check

TITLES = {
    "atlas": "Genome evolution",
    "families": "Gene family evolution",
    "karyotype": "Karyotype evolution",
    "ks": "Synonymous divergence",
    "dots": "Syntenic anchors",
    "circle": "Collinear blocks",
    "chromosomes": "Chromosome painting",
}


def colors(s):
    palette = PALETTES[s.view.palette]
    groups = {}
    for i, (name, value) in enumerate(s.study.groups.items()):
        if value:
            groups[name] = value
        elif i < len(palette):
            groups[name] = palette[i]
        else:
            rgb = colorsys.hls_to_rgb((i * 0.618034) % 1, 0.42 + 0.09 * (i % 3), 0.52)
            groups[name] = "#" + "".join(f"{int(c * 255):02x}" for c in rgb)
    return groups


def ticks(upper, count=6):
    rough = max(upper / count, 1e-12)
    power = 10 ** math.floor(math.log10(rough))
    step = next(i * power for i in (1, 2, 2.5, 5, 10) if i * power >= rough)
    return [step * i for i in range(int(upper / step + 1e-8) + 1)]


def swatches(fig, values, y, cols=8):
    cell = (fig.w - 72) / cols
    for i, (name, c) in enumerate(values.items()):
        x = 36 + i % cols * cell
        yy = y + (i // cols) * 25
        tag = fig.target("group", name, name)
        fig.rect(x, yy - 6, 16, 12, c, 2, hit=tag)
        fig.text(x + 23, yy, fit(name, cell - 27, 14), 14, hit=tag)


def marker_lengths(s, name):
    """Use the complete sampled order, including unpainted ends."""
    if s.study.atlas:
        for pair in s.study.pairs.values():
            for side, taxon in enumerate((pair.left, pair.right)):
                if name == taxon:
                    return pair.lens[side]
    return {c: rows[-1].end for c, rows in s.study.tracks[name].items()}


def marker_summary(rows, limit, width):
    """Only display an unambiguous majority of ALL ranks within a thumbnail bin."""
    from collections import Counter

    groups = {}
    for row in rows:
        for i in range(row.start, row.end + 1):
            groups[i] = row.group
    for start in range(1, limit + 1, width):
        end = min(limit, start + width - 1)
        counts = Counter(groups.get(i) for i in range(start, end + 1))
        group, n = counts.most_common(1)[0]
        if group and n * 2 > end - start + 1:
            yield start, end, group, n


def painted(fig, s, name, x, y, w, h, palette, stacked=False):
    """Draw a per-species, maximum-endpoint-normalized strip or full chromosome idiograms."""
    chroms = s.study.tracks.get(name)
    if not chroms:
        fig.text(x, y + h / 2, "No segments", 14, MUTED)
        return
    count = len(chroms)
    step = w / count
    width = min(55 if stacked else 21, step * 0.77)
    lengths = marker_lengths(s, name)
    high = max(lengths.values())
    for i, (chrom, rows) in enumerate(chroms.items()):
        cx = x + step * (i + 0.5)
        limit = lengths[chrom]
        top = y if stacked else y + 0.5 * (1 - limit / high) * h
        length = limit / high * h
        unit = s.study.units[name]
        detail = f"{name} · {chrom} · {limit:,} {unit}"
        if s.study.atlas and stacked:
            detail = f"{name} · {chrom} · {limit:,} sampled markers"
            tag = fig.target("marker-run", [name, chrom, 1, limit, ""], detail)
        elif stacked:
            # Track extent is only the last annotated endpoint, not assembly length.
            detail = f"{name} · {chrom} · last annotated end {limit:,} {unit}"
            tag = fig.target("track-run", [name, chrom, None, limit, "", unit, None, None], detail)
        else:
            tag = fig.target("chromosome", name, detail)
        fig.rect(cx - width / 2, top, width, length, "#E6EDEF", min(width / 4, 4), tag)
        if not stacked and s.study.atlas:
            for a, b, group, n in marker_summary(rows, limit, max(1, math.ceil(high / 12))):
                tip = f"{name} · {chrom} · {a}–{b} · {group} ({n}/{b-a+1} markers)"
                action = fig.target("chromosome", name, tip)
                fig.rect(cx - width / 2, top + (a - 1) / high * h, width,
                         (b - a + 1) / high * h, palette[group], 0.55, action)
            continue
        for run in rows:
            # Inclusive gene ranks. No painted length before the first annotated segment.
            off = max(0, run.start - 1)
            span = run.end - off
            color = palette[run.group]
            tip = f"{name} · {chrom} · {run.start:,}–{run.end:,} · {run.group}"
            if run.weight is not None:
                tip += f" · class {run.weight}"
            if run.secondary is not None:
                tip += f" · order {run.secondary}"
            if stacked and s.study.atlas:
                action = fig.target("marker-run", [name, chrom, run.start, run.end, run.group], tip)
            elif stacked:
                segment = [name, chrom, run.start, run.end, run.group, unit, run.weight, run.secondary]
                action = fig.target("track-run", segment, tip)
            else:
                action = fig.target("chromosome", name, tip)
            band = span / high * h
            fig.rect(
                cx - width / 2,
                top + off / high * h,
                width,
                max(0.15, band - min(0.65, 0.05 * band)),
                color,
                min(width * 0.15, band * 0.14, 2),
                action,
            )
            if stacked and band > 27 and width > 24 and len(run.group) <= 4:
                luminance = sum(int(color[k : k + 2], 16) * a for k, a in zip((1, 3, 5), (0.3, 0.59, 0.11)))
                fig.text(
                    cx,
                    top + (off + 0.5 * span) / high * h,
                    run.group,
                    14,
                    WHITE if luminance < 150 else INK,
                    True,
                    "middle",
                    hit=action,
                )
        if stacked:
            skips = max(1, math.ceil(23 / step))
            if i % skips == 0:
                fig.text(
                    cx,
                    y + h + 22,
                    fit(chrom, max(64, step - 4), 14),
                    14,
                    INK,
                    True,
                    "end" if step < 74 else "middle",
                    angle=-45 if step < 74 else 0,
                    hit=tag,
                )


def chromosomes(s):
    name = s.view.focus
    data = s.study.tracks[name]
    high = max(marker_lengths(s, name).values())
    title = "Ordered markers by sequence" if s.study.atlas else TITLES["chromosomes"]
    fig = Scene(1200, 680 + math.ceil(len(s.study.groups) / 8) * 25, title, s.study.demo)
    unit = "Gene order" if s.study.units[name] == "order" else "Position (bp)"
    if s.study.atlas:
        fig.heading(f"{s.study.display(name)}   /   {len(data)} sequence groups   /   Sampled marker ranks   /   At1–5")
    else:
        fig.heading(f"{short(s.study.display(name), 54)}   /   {len(data)} chromosomes   /   {unit}")
    for tick in ticks(high):
        y = 128 + tick / high * 420
        fig.text(96, y, f"{tick:,.0f}", 14, MUTED, False, "end")
        fig.line(107, y, 1160, y)
    palette = colors(s)
    painted(fig, s, name, 114, 128, 1040, 420, palette, True)
    fig.line(35, 623, 1165, 623)
    fig.text(36, 648, "SEGMENT KEY", 13, MUTED, True)
    swatches(fig, palette, 678)
    return fig


def draw_tree(s, chart):
    data, v = s.study, s.view
    show_counts = chart != "karyotype" and bool(data.cafe)
    layer = s.paint_layer(chart)
    show_tracks = bool(layer)
    projected = None
    if layer == "reference":
        from .projection import ProjectedTracks

        projected = ProjectedTracks(s)
    single = bool(show_counts and v.family)
    absolute = single and bool(s.copy_counts)

    def delta(node):
        value = s.trajectory.get(node.key)
        if value is None:
            return "—", MUTED
        return (f"{value:+,}", GAIN if value > 0 else LOSS) if value else ("0", MUTED)

    nodes = list(s.root.walk())
    internals = [n for n in nodes if n.children and n is not s.root]
    numbers = {n: s.node_codes[n.key] for n in internals}
    show_dates = s.tree.dated
    show_ages = show_dates and v.tree_ages
    ci = show_dates and v.show_ci and any(n.bounds for n in nodes)
    events = [(i, e) for i, e in enumerate(s.events) if e["visible"]]
    palette = PALETTES[v.palette]
    from .tree_profiles import WIDTH

    profiles = s.tree_profiles if chart == "atlas" else None
    extra = WIDTH if profiles else 0
    w = 1300 + (extra if show_tracks else 0)
    row = 62 if len(s.root.tips) < 14 else 48
    left = 46
    right = w - 44 - 222 - (315 if show_tracks else 0) - (155 if show_counts else 0) - extra
    profile_x = w - 44 - (315 if show_tracks else 0) - extra + 26
    count_x, karyo_x = right + 233, w - 340
    bottom = 135 + row * len(s.root.tips)
    indexed = [s.root, *internals] if show_ages else internals if show_counts else []
    expanded = v.tree_details
    if expanded:
        lanes, bottom = branch_rows.layout(s, row, ci and show_ages, events)
        indexed = [s.root, *internals]
    key_step = 54 if show_ages and (show_counts or ci) else 33
    index_height = 38 + math.ceil(len(indexed) / 5) * key_step if indexed and not expanded else 0
    event_height = math.ceil(len(events) / 3) * 47 + 16 if events else 0
    track_height = (
        projected.extra_height if projected else math.ceil(len(data.groups) / 8) * 25 + 44 if show_tracks else 0
    )
    models = s.arrangements if expanded and show_tracks and (not projected or projected.p.named) else {}
    if models and any(n.key in models for n in nodes):
        track_height += 30
    else:
        models = {}
    height = bottom + 74 + index_height + event_height + track_height + (66 if profiles else 0)
    title = "Tree and reference painting" if projected and chart == "karyotype" else TITLES[chart]
    if data.atlas and chart == "atlas":
        title = "Brassicaceae  /  1,500 sampled root HOGs"
    fig = Scene(w, height, title, data.demo)
    unit = "Ma" if s.tree.unit == "Ma" else "input units"
    scope = "Ingroup" if v.ingroup_only else "Full tree"
    time = f"Node ages ({unit})" if show_dates else "Topology only"
    if ci:
        time += "   /   95% " + " & ".join(sorted({n.interval for n in nodes if n.interval}))
    sub = f"{scope}   /   {len(s.root.tips)} taxa   /   {time}"
    if show_counts:
        source = "CAFE5" if data.project.changes else "CAFE"
        sub += (
            "   /   CAFE5   ·   " + fit(v.family, 270, 15) + "   /   copy change"
            if single
            else f"   /   {source}  increased & decreased families"
        )
    if data.atlas and show_tracks and not projected:
        sub += "   /   Marker order"
    if expanded:
        sub += "   /   R = displayed root"
    fig.heading(sub)
    concerns = []
    if "mcmc_review" in s.warnings:
        concerns.append("MCMC")
    if show_counts and "cafe_boundary" in s.warnings:
        concerns.append("CAFE")
    if concerns:
        fig.rect(w - 302, 17, 267, 29, "#FFF2D9", 5)
        fig.text(w - 168, 32, "CHECK FIT   /   " + ", ".join(concerns), 14, "#935B14", True, "middle")
    hmax = max([s.root.age] + ([n.bounds[1] for n in nodes if n.bounds] if ci else []))
    display = {}
    actions = {}
    if show_dates and hmax <= 0:
        raise ValueError("所选子树高度为零 / Zero height subtree.")
    for i, name in enumerate(s.tip_order):
        y = lanes[s.tree.bykey[name]] if expanded else 135 + row * (i + 0.5)
        display[name] = y
        if name in s.out:
            fig.rect(34, y - row / 2 + 1, w - 68, row - 2, "#F2F1F7", 5)
        elif i % 2 == 0:
            fig.rect(34, y - row / 2 + 1, w - 68, row - 2, "#F7FAFB", 5)
    xs, ys = {}, {}
    for n in nodes[::-1]:
        xs[n] = right - (right - left) * n.age / hmax
        if expanded:
            ys[n] = lanes[n]
        elif n.children:
            ys[n] = (ys[s.children[n][0]] + ys[s.children[n][-1]]) / 2
        else:
            ys[n] = display[n.name]
        tip = n.name if not n.children else " + ".join(n.tips)
        if show_dates and n.children:
            tip += f" · {n.age:.4g} {unit}"
            if n.bounds:
                tip += f" · 95% {n.interval} {n.bounds[0]:.4g}–{n.bounds[1]:.4g}"
        if show_counts and n.key in data.cafe and n is not s.root:
            pos, neg = data.cafe[n.key]
            tip += f" · {v.family} Δ {delta(n)[0]}" if single else f" · +{pos} / −{neg}"
        actions[n] = fig.target("branch", n.key, tip)

    if show_dates:
        for value in ticks(hmax):
            x = right - (right - left) * value / hmax
            fig.line(x, 135, x, bottom + 5, GRID, 0.9, True)
            fig.text(x, bottom + 23, f"{value:.4g}", 14, MUTED, False, "middle")
        fig.line(left, bottom + 4, right, bottom + 4)
    fig.text(38, 111, "TIME BEFORE PRESENT  /  " + unit if show_dates else "TOPOLOGY", 14, MUTED, True)
    if s.out and not v.ingroup_only:
        fig.rect(right - 126, 100, 14, 18, "#E7E3F2", 2)
        fig.text(right - 105, 111, "Outgroup", 14, "#665884", True)
    fig.text(right + 22, 111, "SPECIES", 14, MUTED, True)
    if single:
        fig.text(count_x + 65, 111, "COPIES     Δ" if absolute else "Δ COPIES", 14, MUTED, True, "middle")
    elif show_counts:
        fig.text(count_x + 60, 111, "+ FAMILIES", 13, GAIN, True, "end")
        fig.text(count_x + 73, 111, "− FAMILIES", 13, LOSS, True)
    if profiles:
        profiles.header(fig, profile_x)
    if show_tracks:
        fig.text(
            karyo_x, 111, "REF.  " + fit(projected.ref, 184, 14) if projected else
            ("MARKERS  /  At1–5" if data.atlas else "KARYOTYPE"), 14, MUTED, True
        )
        fig.text(w - 50, 111, "Seq." if projected or data.atlas else "Chr.", 14, MUTED, True, "end")

    if ci:
        for n in nodes:
            if n.bounds:
                lo, hi = n.bounds
                fig.rect(
                    right - (right - left) * hi / hmax,
                    ys[n] - 6,
                    (right - left) * (hi - lo) / hmax,
                    12,
                    "#96B9D3",
                    3,
                    actions[n],
                    0.46,
                )
    for n in nodes:
        x, y = xs[n], ys[n]
        if n.children:
            fig.line(x, ys[s.children[n][0]], x, ys[s.children[n][-1]], MUTED, 1.9)
        if n is s.root:
            continue
        x0 = xs[n.parent]
        branch_color = delta(n)[1] if single else ("#546577" if s.role(n) == "out" else INK)
        fig.line(x0, y, x, y, branch_color, 4 if single and s.trajectory.get(n.key) else 2.1, hit=actions[n])
        fig.line(x0, y, x, y, WHITE, 14, hit=actions[n], opacity=0.001)
        linked = [(i, e) for i, e in events if e["branch"] == n.key]
        if len(linked) > 2:
            # A badge is an index into the ledger below, not another event
            # symbol. Stacking many dated markers would obscure the next tip.
            mid = (x + x0) / 2
            fig.rect(mid - 17, y - 23, 34, 17, INK, 4, actions[n])
            fig.text(mid, y - 14.5, "×" + str(len(linked)), 12, WHITE, True, "middle", hit=actions[n])
            continue
        for rank, (i, ev) in enumerate(linked):
            color = palette[(i + 2) % len(palette)]
            hit = fig.target("event", ev["name"], f"{ev['name']} · {ev['kind']} · {ev['status']}")
            sign = -1 if rank else 1
            dy = 7 * sign
            if ev["age"] is not None:
                ex = right - (right - left) * ev["age"] / hmax
                yy = y - dy - 3 * sign
                fig.path(
                    [(ex - 7, yy), (ex, yy - 7), (ex + 7, yy), (ex, yy + 7), (ex - 7, yy)],
                    color,
                    2,
                    color if ev["status"] == "supported" else WHITE,
                    hit,
                )
            else:
                fig.line(x0, y - dy, x, y - dy, color, 4.5, ev["status"] == "candidate", hit)
                fig.line(x0, y - dy - 3, x0, y - dy + 3, color, 1.8, hit=hit)
                fig.line(x, y - dy - 3, x, y - dy + 3, color, 1.8, hit=hit)

    tracks = colors(s)
    for n in nodes:
        x, y, action = xs[n], ys[n], actions[n]
        if expanded:
            start = x + 17
            if ci and n.bounds:
                start = max(start, right - (right - left) * n.bounds[0] / hmax + 8)
            if n.children:
                branch_rows.node_info(
                    fig,
                    s,
                    n,
                    start,
                    y,
                    action,
                    ages=show_ages,
                    ci=ci,
                    unit=unit,
                    counts=show_counts,
                    single=single,
                    absolute=absolute,
                    delta=delta,
                )
            linked = [(i, e) for i, e in events if e["branch"] == n.key]
            if linked:
                if n.children:
                    gap = 35 if ci and n.bounds and show_ages else 27
                    branch_rows.event_label(fig, linked, palette, start, y + gap, w - 40 - start)
                else:
                    branch_rows.event_label(fig, linked, palette, right + 20, y + row / 2 + 3, 200)
        if n.children:
            if n.key in models:
                from .ancestry import row_strip

                row_strip(fig, models[n.key], karyo_x, y, tracks)
            if n in indexed:
                code = s.node_codes[n.key]
                fig.point(x, y, 10.5, INK, action)
                fig.text(x, y, code, 10 if len(code) > 2 else 13, WHITE, True, "middle", hit=action)
            else:
                fig.point(x, y, 4.5, INK, action)
            continue
        color = "#645287" if n.name in s.out else palette[0]
        fig.point(x, y, 4.8, color, action)
        fig.text(
            right + 20,
            y,
            data.display(n.name) if data.atlas else fit(data.display(n.name), 199, 17),
            17,
            "#645287" if n.name in s.out else INK,
            False,
            italic=True,
            hit=action,
        )
        counts = data.cafe.get(n.key)
        if single:
            value, hue = delta(n)
            if absolute:
                fig.text(count_x + 52, y, str(s.copy_counts.get(n.key, "—")), 16, INK, False, "end", hit=action)
                fig.text(count_x + 83, y, value, 16, hue, True, hit=action)
            else:
                fig.text(count_x + 65, y, value, 17, hue, True, "middle", hit=action)
        elif show_counts:
            if counts is not None:
                fig.text(count_x + 57, y, f"+{counts[0]:,}", 16, GAIN, True, "end", hit=action)
                fig.text(count_x + 75, y, f"−{counts[1]:,}", 16, LOSS, True, hit=action)
            else:
                fig.text(count_x + 65, y, "—", 16, MUTED, False, "middle", hit=action)
        if profiles:
            profiles.plot(fig, n.name, profile_x, y, row * 0.68)
        if projected:
            projected.row(fig, n.name, karyo_x, y, 238, row * 0.68)
        elif show_tracks:
            painted(fig, s, n.name, karyo_x, y - row * 0.34, 238, row * 0.68, tracks)
            if n.name in data.tracks:
                fig.text(
                    w - 50,
                    y,
                    str(len(data.tracks[n.name])),
                    16,
                    MUTED,
                    True,
                    "end",
                    hit=fig.target("chromosome", n.name, data.display(n.name)),
                )

    y = bottom + 54
    fig.line(35, y - 10, w - 35, y - 10)
    if events:
        for k, (i, ev) in enumerate(events):
            x, yy = 38 + 411 * (k % 3), y + 13 + 47 * (k // 3)
            node = s.tree.bykey[ev["branch"]]
            dest = (
                f"node {numbers[node]}"
                if node.children and node in indexed
                else (f"{node.tips[0]}…{node.tips[-1]}" if node.children else node.name)
            )
            status = "?" if ev["status"] == "candidate" else ""
            position = "branch only" if ev["age"] is None else f"{ev['age']:.5g} Ma"
            c = palette[(i + 2) % len(palette)]
            hit = fig.target("event", ev["name"], ev["evidence"] or ev["name"])
            fig.rect(x, yy - 9, 5, 31, c, 2, hit)
            fig.text(
                x + 13,
                yy,
                fit(f"{ev['name']}   {ev['kind']}{status}   →   {dest}", 372, 16),
                16,
                INK,
                True,
                hit=hit,
            )
            fig.text(x + 13, yy + 19, f"{ev['status'].capitalize()}   /   {position}", 13, MUTED, hit=hit)
        y += event_height
    if index_height:
        title = (
            "INTERNAL NODES    /    AGE (" + unit + ")    /    R = DISPLAYED ROOT"
            if show_ages
            else "INTERNAL BRANCHES"
        )
        if show_counts:
            title += "    /    " + ("Δ COPIES" if single else "FAMILY COUNTS")
        fig.text(38, y + 6, title, 13, MUTED, True)
        for i, node in enumerate(indexed):
            x, yy = 49 + 245 * (i % 5), y + 34 + key_step * (i // 5)
            target = actions[node]
            code = s.node_codes[node.key]
            fig.point(x, yy, 10, INK, target)
            fig.text(x, yy, code, 10 if len(code) > 2 else 13, WHITE, True, "middle", hit=target)
            if show_ages:
                fig.text(x + 20, yy, f"{node.age:.4g} {unit}", 16, INK, True, hit=target)
                yy += 21
                if not show_counts:
                    if ci and node.bounds:
                        interval = f"{node.interval}  {node.bounds[0]:.4g}–{node.bounds[1]:.4g}"
                        fig.text(x + 20, yy, fit(interval, 207, 14), 14, MUTED, hit=target)
                    continue
                if node is s.root:
                    fig.text(x + 20, yy, "No incoming edge", 14, MUTED, hit=target)
                    continue
            counts = data.cafe.get(node.key)
            if single:
                value, hue = delta(node)
                fig.text(x + 20, yy, value, 16, hue, True, hit=target)
                if absolute and node.key in s.copy_counts:
                    fig.text(x + 106, yy, str(s.copy_counts[node.key]) + " copies", 14, MUTED, hit=target)
            elif counts:
                fig.text(x + 19, yy, f"+{counts[0]:,}", 15, GAIN, True, hit=target)
                fig.text(x + 114, yy, f"−{counts[1]:,}", 15, LOSS, True, hit=target)
            else:
                fig.text(x + 20, yy, "—", 16, MUTED, hit=target)
        y += index_height
    if profiles:
        profiles.legend(fig, y)
        y += 66
    if models:
        fig.text(
            38,
            y + 12,
            "?   PROPOSED ANCESTRAL KARYOTYPES    /    Symbolic groups have equal length. WGDI model intervals use relative gene ranks.",
            13,
            INK,
            True,
        )
        y += 30
    if projected:
        projected.legend(fig, y)
    elif show_tracks:
        label = ("MARKER RANKS    /    MAJORITY PER BIN (>50%)    /    GRAY = NO MAJORITY    /    SCALED WITHIN SPECIES"
                 if data.atlas else "SEGMENT KEY    /    LENGTH SCALED WITHIN EACH SPECIES")
        fig.text(38, y + 13, label, 13, MUTED, True)
        swatches(fig, tracks, y + 39)
    return fig


def curves(s):
    v = s.view
    series = s.ks_series
    palette = PALETTES[v.palette]

    # Keep series identities stable under selection. Do not cycle the same swatch
    # for unrelated curves when a family project contains more than eight pairs.
    def swatch(i):
        if i < len(palette):
            return palette[i]
        rgb = colorsys.hls_to_rgb((i * 0.618034) % 1, 0.33 + 0.09 * (i % 4), 0.61)
        return "#" + "".join(f"{int(c * 255):02x}" for c in rgb)

    paints = {a: swatch(i) for i, a in enumerate(s.samples.values())}
    fig = Scene(1220, max(690, 185 + len(series) * 53), TITLES["ks"], s.study.demo)
    units = {"blocks": "block median", "anchors": "anchor", "pairs": "pair"}
    fig.heading(
        f"Gaussian density   /   bandwidth {v.bandwidth:.4g}   /   dashed = between species   /   histogram = active series"
    )
    left, right, top, bottom = 91, 848, 147, fig.h - 107
    peak_y = max((y for a in series for _, y in a.fit["curve"]), default=0)
    current = s.ks_active
    height = 1
    if current and current.fit["n"]:
        height = max(peak_y, max(current.fit["hist"]) * 50 / v.x_max / current.fit["n"])
    else:
        height = peak_y
    ymax = max(height * 1.16, 0.001)

    def xx(x):
        return left + x / v.x_max * (right - left)

    def yy(y):
        return bottom - y / ymax * (bottom - top)

    if v.window:
        a, b = (min(v.x_max, val) for val in v.window)
        if a < b:
            fig.rect(xx(a), top, xx(b) - xx(a), bottom - top, "#FCF0DF")
            fig.line(xx(a), top, xx(a), bottom, "#DDA25E", 1, True)
            fig.line(xx(b), top, xx(b), bottom, "#DDA25E", 1, True)
    for val in ticks(ymax):
        fig.line(left, yy(val), right, yy(val))
        fig.text(left - 13, yy(val), f"{val:.3g}", 15, MUTED, False, "end")
    fig.text(left, top - 28, "DENSITY", 13, MUTED, True)
    if v.window:
        fig.text(right, top - 28, f"Ks window   {v.window[0]:.4g}–{v.window[1]:.4g}", 15, "#915313", True, "end")
    if current and current.fit["n"]:
        color = paints[current]
        for i, n in enumerate(current.fit["hist"]):
            if n:
                a, b = current.fit["bins"][i : i + 2]
                y = yy(n / (b - a) / current.fit["n"])
                hit = fig.target("bin", [a, b], f"Ks {a:.4g}–{b:.4g} · {n:,}")
                fig.rect(xx(a) + 0.5, y, xx(b) - xx(a) - 1, bottom - y, color, 1, hit, 0.19)
    for val in ticks(v.x_max, 8):
        fig.line(xx(val), bottom, xx(val), bottom + 5, MUTED)
        fig.text(xx(val), bottom + 22, f"{val:.4g}", 15, MUTED, False, "middle")
    fig.line(left, bottom, right, bottom, MUTED, 1.6)
    fig.text((left + right) / 2, bottom + 52, "Synonymous substitutions per site  (Ks)", 17, INK, True, "middle")
    for j, sample in enumerate(series):
        p, f = sample.pair, sample.fit
        c = paints[sample]
        x, y = 887, 153 + j * 53
        focus = sample is current
        target = fig.target("comparison", p.name, f"{p.name} · {sample.role} · {p.method}")
        if focus:
            fig.rect(x - 12, y - 17, 316, 49, tint(c, 0.09), 6, target)
        fig.line(x, y, x + 28, y, c, 4 if focus else 2.6, not p.self_pair, target)
        fig.text(x + 40, y, fit(("* " if p.subset else "") + p.name, 247, 16), 16, INK, True, hit=target)
        group = "outgroup" if sample.role.startswith("out") else "self" if p.self_pair else "cross"
        fig.text(x + 40, y + 19, f"{group}   /   {units[sample.mode]}   /   n = {f['n']:,}", 13, MUTED, hit=target)
    for sample in sorted(series, key=lambda a: a is current):
        f, p = sample.fit, sample.pair
        if not f["curve"]:
            continue
        color = paints[sample]
        target = fig.target("comparison", p.name, p.name)
        pts = [(xx(x), yy(y)) for x, y in f["curve"]]
        fig.path(
            pts,
            color,
            3.9 if sample is current else 2.3,
            hit=target,
            dashed=not p.self_pair,
            alpha=1 if sample is current else 0.86,
        )
    if current:
        last = -1e5
        for k, peak in sorted(enumerate(current.fit["peaks"]), key=lambda z: z[1]["ks"]):
            hit = fig.target("peak", k, f"Ks {peak['ks']:.4f} · ±h: {peak['count']}")
            cx, cy = xx(peak["ks"]), yy(peak["height"])
            fig.point(cx, cy, 6, WHITE, hit)
            fig.point(cx, cy, 4, INK, hit)
            if cx - last > 65:
                fig.text(cx, cy - 17, f"{peak['ks']:.3f}", 15, INK, True, "middle", hit=hit)
                last = cx
    total = sum(bool(a.fit["n"]) for a in s.samples.values())
    fig.text(887, 114, f"COMPARISONS    {len(series)} / {total}", 13, MUTED, True)
    fig.text(
        37,
        fig.h - 23,
        "Modes are descriptive. A Ks peak is neither a duplication call nor an age in Ma.",
        14,
        MUTED,
    )
    return fig


def draw(s, chart=None):
    scene = _draw(s, chart)
    notes = [s.study.scope] if s.study.scope else []
    if any(a.pair.subset for a in s.samples.values()):
        msg = "Hash-sampled Ks (*). Structural coverage uses all retained blocks."
        kind = chart or s.view.chart
        active = s.ks_active if kind == "ks" else s.current
        if kind in ("dots", "circle", "ks") and active and active.pair.subset:
            msg += f" Current sample after filters: {active.in_sample:,} / {len(active.blocks):,} blocks."
        notes.append(msg)
    scene.caption("   ·   ".join(notes))
    return scene


def _draw(s, chart=None):
    from .synteny import circle, dotplot

    option = chart or s.view.chart
    if option == "ages":
        from .ages import age_plot

        return age_plot(s)
    check(option in s.available, "此图所需数据不完整 / Missing layers.")
    if option == "ancestry":
        from .ancestry import order_plot

        return order_plot(s)
    if option == "copytree":
        from .copy_figure import tree_plot

        return tree_plot(s)
    if option == "topology":
        from .topology import topology_plot

        return topology_plot(s)
    if option == "concordance":
        from .concordance import concordance_plot

        return concordance_plot(s)
    if option == "locus":
        from .locus import locus_plot

        return locus_plot(s)
    if option == "retention":
        from .retention import retention_plot

        return retention_plot(s)
    if option == "locations":
        from .locations import location_plot

        return location_plot(s)
    if option == "rates":
        from .rates import rates_plot

        return rates_plot(s)
    if option == "copies":
        if s.member_grid:
            from .member_grid import grid_plot

            return grid_plot(s)
        from .observed import copy_plot

        return copy_plot(s)
    if option == "refit":
        from .refit import refit_plot

        return refit_plot(s)
    if option == "depth":
        from .depth import depth_plot

        return depth_plot(s)
    if option == "outgroups":
        from .controls import controls_plot

        return controls_plot(s)
    if option == "chains":
        from .mcmc import chain_plot

        return chain_plot(s)
    if option == "projection":
        from .projection import projection_plot

        return projection_plot(s)
    if option == "contrast":
        from .contrast import contrast_plot

        return contrast_plot(s)
    if option == "paralogs":
        from .paralogs import paralogs_plot

        return paralogs_plot(s)
    if option in ("atlas", "families", "karyotype"):
        return draw_tree(s, option)
    if option == "ks":
        if s.view.ks_prefix:
            from .block_selection import selection_plot

            return selection_plot(s)
        if s.view.ks_omit:
            from .sensitivity import omission_plot

            return omission_plot(s)
        return curves(s)
    if option == "chromosomes":
        return chromosomes(s)
    return dotplot(s) if option == "dots" else circle(s)
