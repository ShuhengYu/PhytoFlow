"""Interleave every internal node with the terminal rows of its subtree.

All data labels start strictly to the right of the node and its age bar.
Child subtrees occupy disjoint lanes and ancestor stems cannot cross these
labels. Horizontal coordinates and the displayed tip order are unchanged.
"""

from __future__ import annotations

from .scene import GAIN, INK, LOSS, MUTED, WHITE, fit, tint


def ordered(s):
    def visit(n):
        children = s.children.get(n, ())
        cut = (len(children) + 1) // 2
        for c in children[:cut]:
            yield from visit(c)
        yield n
        for c in children[cut:]:
            yield from visit(c)

    return list(visit(s.root))


def layout(s, height, intervals, events):
    line = 135
    positions = {}
    extra = {ev["branch"] for _, ev in events}
    for n in ordered(s):
        step = (50 if intervals and n.bounds else 40) if n.children else height
        positions[n] = line + step / 2
        line += step + (22 if n.key in extra else 0)
    return positions, line


def number(fig, x, y, value, width, color, action):
    # Keep every digit for high-count families, including thousands separators.
    size = min(16, width / (0.74 * max(1, len(value))))
    fig.text(x, y, value, size, color, True, "middle", hit=action)


def node_info(fig, s, n, x, y, action, *, ages, ci, unit, counts, single, absolute, delta):
    """One aligned line for the branch entering n. No incoming change at the displayed root."""
    if counts and n is not s.root:
        if single:
            val, color = delta(n)
            if absolute:
                total = s.copy_counts.get(n.key)
                number(fig, x + 40, y, "—" if total is None else f"{total:,}", 78, INK, action)
                x += 84
            fig.rect(x, y - 14, 76, 28, tint(color, 0.10), 5, action)
            number(fig, x + 38, y, "Δ " + val, 72, color, action)
            x += 88
        else:
            record = s.study.cafe.get(n.key)
            if record is None:
                fig.text(x + 9, y, "—", 16, MUTED, hit=action)
                x += 38
            else:
                for value, color in ((f"+{record[0]:,}", GAIN), (f"−{record[1]:,}", LOSS)):
                    fig.rect(x, y - 14, 76, 28, tint(color, 0.09), 5, action)
                    number(fig, x + 38, y, value, 70, color, action)
                    x += 80
                x += 10
    if not ages:
        return
    width = fig.w - x - 38
    centre = y - 9 if ci and n.bounds else y
    fig.rect(x - 2, centre - 11, min(190, width), 22, WHITE, 3, action)
    text = f"{n.age:.4g} {unit}"
    fig.text(x + 2, centre, text, min(16, (width - 6) / (0.74 * len(text))), INK, True, hit=action)
    if ci and n.bounds:
        interval = f"{n.bounds[0]:.4g}–{n.bounds[1]:.4g}"
        fig.rect(x - 2, centre + 11, min(205, width), 18, WHITE, 2, action)
        fig.text(x + 2, centre + 20, interval, min(14, (width - 6) / (0.74 * len(interval))), MUTED, hit=action)


def event_label(fig, linked, palette, x, y, space):
    """Keep a direct event cue even on branches too short for text."""
    i, event = linked[0]
    color = palette[(i + 2) % len(palette)]
    extra = f"   +{len(linked) - 1}" if len(linked) > 1 else ""
    label = event["kind"] + ("?" if event["status"] == "candidate" else "") + extra
    hit = fig.target("event", event["name"], event["evidence"] or event["name"])
    fig.rect(x, y - 10, 6, 20, color, 2, hit)
    fig.text(x + 13, y, fit(label + "  ·  " + event["name"], space - 15, 15), 15, INK, True, hit=hit)
