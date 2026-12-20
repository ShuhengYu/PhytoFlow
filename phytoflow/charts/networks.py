"""Networks of memberships or supplied edges. These two semantics never share a parser."""

from __future__ import annotations

from collections import Counter, defaultdict

import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch

from .studio_common import (
    INK,
    PALE,
    canvas,
    compact_legend,
    label,
    note,
    numeric,
    register,
    unique_colors,
)
from .style import chart_legend


def memberships(c, fmt):
    long = fmt == "long" or (fmt == "auto" and "group" in c and "member" in c)
    groups = defaultdict(set)
    skipped = 0
    if long:
        if "member" not in c or "group" not in c:
            raise ValueError("Map both group and member, or select Wide format.")
        for key, value in zip(c["group"], c["member"]):
            if not key or not value:
                raise ValueError("A long table requires a group and a member on every row.")
            skipped += value in groups[key]
            groups[key].add(value)
    else:
        if "sets" not in c:
            raise ValueError("Select group columns for a wide table.")
        if not 2 <= len(c["sets"].columns) <= 8:
            raise ValueError("Select 2–8 non-empty sets.")
        for key, col in c["sets"].items():
            items = [v for v in col if v]
            if any(len(x) > 160 for x in items):
                raise ValueError("Shorten member IDs to at most 160 characters.")
            groups[key].update(items)
            skipped += len(items) - len(groups[key])
    if not 2 <= len(groups) <= 8 or not all(groups.values()):
        raise ValueError("Select 2–8 non-empty sets.")
    by_member = defaultdict(list)
    for i, values in enumerate(groups.values()):
        for gene in sorted(values):
            by_member[gene].append(i)
    patterns = defaultdict(list)
    for gene, key in sorted(by_member.items()):
        patterns[tuple(key)].append(gene)
    return groups, by_member, patterns, skipped


def _intersections(fig, groups, patterns, colors, selected):
    from matplotlib.ticker import MaxNLocator

    keys = sorted(patterns, key=lambda k: (-len(patterns[k]), k))
    if len(keys) > 40:
        raise ValueError("More than 40 distinct intersections. Subset groups for a readable figure.")
    grid = fig.add_gridspec(
        2, 1, top=0.79, left=0.23, right=0.96, bottom=0.1, hspace=0.08, height_ratios=(3, 2)
    )
    upper = fig.add_subplot(grid[0])
    lower = fig.add_subplot(grid[1], sharex=upper)
    vals = [len(patterns[k]) for k in keys]
    upper.bar(
        range(len(keys)),
        vals,
        color=["#BF5B22" if set(k) == set(selected) else "#3B7F80" for k in keys],
        width=0.7,
    )
    for j, v in enumerate(vals):
        upper.text(j, v, str(v), va="bottom", ha="center", fontsize="x-small")
    upper.set_ylim(0, max(vals) * 1.23)
    upper.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=4))
    upper.set_ylabel("Members")
    upper.spines[["top", "right"]].set_visible(False)
    lower.set(xlim=(-0.6, len(keys) - 0.4), ylim=(len(groups) - 0.45, -0.55), xticks=[])
    lower.set_yticks(range(len(groups)), [label(k) for k in groups])
    lower.tick_params(length=0)
    lower.spines[:].set_visible(False)
    for i, c in enumerate(colors.values()):
        lower.axhline(i, color=PALE, lw=0.6, zorder=0)
        lower.scatter(
            range(len(keys)), [i] * len(keys), s=31, color=[c if i in key else PALE for key in keys], zorder=3
        )
    for j, key in enumerate(keys):
        lower.plot([j, j], [min(key), max(key)], lw=1.1, c=INK, zorder=1)


def _petals(fig, groups, patterns, colors, focus, counts):
    if sum(map(len, patterns.values())) > 1200:
        raise ValueError("Use Intersections for more than 1,200 distinct members.")
    ax = fig.add_axes([0.04, 0.06, 0.92, 0.77], aspect="equal")
    ax.set(xlim=(-1.73, 1.73), ylim=(-1.48, 1.48))
    ax.axis("off")
    n = len(groups)
    angles = np.pi * 0.5 - np.arange(n) * 2 * np.pi / n if n > 2 else np.array([np.pi, 0])
    directions = np.column_stack((np.cos(angles), np.sin(angles)))
    centers = 0.71 * directions
    cols = list(colors.values())
    marked = None
    hits = []
    for key, members in patterns.items():
        indices = list(key)
        u = directions[indices].mean(axis=0)
        if len(key) == 1:
            center = u * 0.91
            size = min(0.35, 1.35 / n)
        else:
            center = u * 0.68
            size = min(0.18, 0.38 / np.sqrt(len(patterns)))
        # Deterministic sunflower placement. Separate masks with coincident centroids.
        phase = sum(2**i for i in key) * 2.39996
        center = center + np.array([np.cos(phase), np.sin(phase)]) * (0.075 if len(patterns) > 6 else 0)
        theta = np.arange(len(members)) * 2.39996 + phase
        r = size * np.sqrt((np.arange(len(members)) + 0.5) / len(members))
        xy = center + np.column_stack((np.cos(theta), np.sin(theta))) * r[:, None]
        hits.extend((ax, p, key) for p, key in zip(xy, members))
        for i in key:
            ax.add_collection(
                LineCollection([[centers[i], p] for p in xy], colors=[cols[i]], alpha=0.19, lw=0.58, zorder=0)
            )
        ax.scatter(
            *xy.T,
            s=min(19, max(2, 550 / len(members))),
            color=cols[key[0]] if len(key) == 1 else INK,
            edgecolors="white",
            lw=0.32,
            zorder=2,
        )
        if focus in members:
            marked = xy[members.index(focus)], key
    for i, (name, values) in enumerate(groups.items()):
        x, y = centers[i]
        ax.scatter([x], [y], s=140, c=[cols[i]], edgecolors="white", lw=1.4, zorder=4)
        tx, ty = directions[i] * 1.43
        ax.text(
            tx,
            ty,
            label(name, 16) + (f"  {len(values)}" if counts else ""),
            color=INK,
            ha="left" if tx > 0.4 else "right" if tx < -0.4 else "center",
            va="center",
            weight="bold",
            fontsize="small",
        )
    if marked:
        p, key = marked
        for i in key:
            ax.plot(*zip(p, centers[i]), color=INK, lw=1.1, zorder=3)
        ax.scatter(*p, s=74, facecolor="#FFCA60", edgecolor=INK, zorder=5)
    note(fig, "Large nodes = sets    /    Dark nodes = shared members    /    Lines = membership")
    return hits


@register("network_venn", 100000)
def network_venn(c, o):
    groups, by_member, patterns, skipped = memberships(c, o["format"])
    names = list(groups)
    colors = unique_colors(names, o)
    focus = o["focus"]
    if focus and focus not in by_member:
        raise ValueError("Member ID not found. Match case and leading zeros.")
    selected = by_member.get(focus, [])
    shared = sum(len(ids) > 1 for ids in by_member.values())
    caption = f"{len(names)} sets   /   {len(by_member):,} unique   /   {shared:,} shared   /   {len(by_member) - shared:,} exclusive"
    if focus:
        caption = label(focus, 20) + "    →    " + "   ·   ".join(label(names[i], 13) for i in selected)
    auto_matrix = len(by_member) > 1200 and o["view"] == "petals"
    matrix = auto_matrix or o["view"] == "matrix"
    fig = canvas(o, "Exact intersections" if matrix else "Set membership", caption)
    hits = []
    if matrix:
        _intersections(fig, groups, patterns, colors, selected)
    else:
        hits = _petals(fig, groups, patterns, colors, focus, o["counts"])
    rows = [
        [" ∩ ".join(names[i] for i in key), len(vals), ", ".join(vals[:6]) + (" …" if len(vals) > 6 else "")]
        for key, vals in sorted(patterns.items(), key=lambda item: (-len(item[1]), item[0]))
    ]
    return fig, {
        "_data": (
            ("member", "set_count", *(f"set_{i + 1}" for i in range(len(names)))),
            (
                (gene, len(ids), *(names[i] for i in ids), *([""] * (len(names) - len(ids))))
                for gene, ids in sorted(by_member.items())
            ),
        ),
        "_hits": hits,
        "members": len(by_member),
        "shared": shared,
        "exclusive": len(by_member) - shared,
        "duplicate_entries": skipped,
        "patterns": len(rows),
        "focus": focus,
        "member_sets": [names[i] for i in selected],
        "_inspect": {
            "key": "focus",
            "auto_matrix": auto_matrix,
            "values": sorted(by_member)[:1200],
            "total": len(by_member),
            "columns": ["Exact sets", "n", "IDs · first 6"],
            "rows": rows,
        },
    }


def layout(n, edges, mode):
    """Reproducible force model with bounded size and deterministic node ordering."""
    theta = np.arange(n) * (2 * np.pi / n) + np.pi / 2
    xy = np.stack([np.cos(theta), np.sin(theta)], axis=1)
    if mode == "ring":
        return xy
    a, b = edges.T
    if mode == "layers":
        layers = np.where(~np.isin(np.arange(n), b), 0, np.where(~np.isin(np.arange(n), a), 2, 1))
        for layer in np.unique(layers):
            ids = np.where(layers == layer)[0]
            xy[ids, 0] = layer - 1
            xy[ids, 1] = np.linspace(1, -1, len(ids)) if len(ids) > 1 else 0
        return xy
    xy += np.random.default_rng(48).normal(0, 0.13, xy.shape)
    k = 1.3 / np.sqrt(n)
    for t in np.linspace(0.11, 0.001, 100):
        delta = xy[:, None, :] - xy[None, :, :]
        r2 = np.maximum(np.sum(delta * delta, axis=2), 0.00001)
        forces = (delta * (k * k / r2)[:, :, None]).sum(axis=1) - xy * 0.18
        pull = delta[a, b] * (np.sqrt(r2[a, b]) / k)[:, None]
        np.add.at(forces, a, -pull)
        np.add.at(forces, b, pull)
        xy += forces * np.minimum(1, t / np.maximum(0.0001, np.linalg.norm(forces, axis=1)))[:, None]
    xy -= 0.5 * (xy.max(axis=0) + xy.min(axis=0))
    return xy / max(1e-8, np.abs(xy).max())


def _spaced(values, gap, limit):
    """Separate sorted ordinates without changing their order or exceeding the rail."""
    result = values.copy()
    for i in range(len(result)):
        result[i] = max(result[i], result[i - 1] + gap if i else -limit)
    for i in reversed(range(len(result))):
        result[i] = min(result[i], result[i + 1] - gap if i + 1 < len(result) else limit)
    return result


@register("interaction_network", 12000)
def interaction_network(c, o):
    weights = numeric(c["weight"], "weight") if "weight" in c else np.ones(len(c["source"]))
    if o["cutoff"] and "weight" not in c:
        raise ValueError("Map weights to apply a threshold.")
    directed = o["directed"]
    edges = {}
    deg = Counter()
    for a, b, w, kind in zip(c["source"], c["target"], weights, c.get("relation", ["Link"] * len(weights))):
        if abs(w) < o["cutoff"]:
            continue
        if not directed and a > b:
            a, b = b, a
        if a == b or (a, b) in edges:
            raise ValueError(f"Self-loop or duplicate edge: {a} / {b}.")
        edges[a, b] = (w, kind)
        deg.update([a, b])
    n = len(deg)
    # Up to 200 TOM edges can have 400 distinct endpoints. Keep the normal
    # bound for dense graphs and directed regulatory networks.
    limit = 400 if not directed and len(edges) <= 200 else 260
    if n < 2 or n > limit or len(edges) > 1500:
        raise ValueError(
            f"Use 2–{limit} nodes and 1–1,500 edges after filtering. Adjust |weight| or subset the table."
        )
    focus = o["focus"]
    if focus and focus not in deg:
        raise ValueError("No such node after filtering.")
    colors = unique_colors((k for w, k in edges.values()), o, limit=6)
    ids = sorted(deg)
    index = {g: i for i, g in enumerate(ids)}
    pairs = np.array([(index[a], index[b]) for a, b in sorted(edges)])
    if not directed and o["view"] == "layers":
        # Undirected edges have no "source" direction. Layer by degree instead of ID spelling.
        xy = np.zeros((n, 2))
        for k, layer in enumerate(
            np.array_split(sorted(range(n), key=lambda i: (-deg[ids[i]], ids[i])), min(n, 3))
        ):
            xy[layer, 0] = (-1, 0, 1)[k] if n > 2 else (-1, 1)[k]
            xy[layer, 1] = np.linspace(1, -1, len(layer)) if len(layer) > 1 else 0
    else:
        xy = layout(n, pairs, o["view"])
    ranked = sorted(deg, key=lambda a: (a != focus, -deg[a], a))
    sizes = {k: 32 + 185 * deg[k] / max(deg.values()) for k in ids}
    neighbors = {x for pair in edges if focus in pair for x in pair}
    peak = max(abs(w) for w, _ in edges.values()) or 1
    caption = f"{n} nodes   /   {len(edges)} edges   /   Size by degree"
    if not directed:
        caption = "Undirected   /   " + caption
    if any(w < 0 for w, _ in edges.values()):
        caption += "   /   Dashed = negative"
    if not directed and o["view"] == "layers":
        caption += "   /   Columns by degree"
    if focus:
        caption += "   /   " + label(focus)
    fig = canvas(o, "Directed network" if directed else "Interaction network", caption)
    rails = n >= 30 or any(len(k) > 12 for k in ids)
    tags = [a for a in ranked if not focus or a in neighbors][: o["labels"]]
    if rails and tags:
        fig.set_figheight(max(fig.get_figheight(), 3.5 + len(tags) * 0.08))
    top = 0.785 if rails else 0.807
    if not directed:
        # Long provenance titles must leave room for the caption at every DPI.
        title, sub = fig.texts
        width = title.get_window_extent().width
        if width > fig.bbox.width * .95:
            title.set_fontsize(max(8, title.get_fontsize() * fig.bbox.width * .95 / width))
        sub.set_y(.96 - (title.get_fontsize() + 6) / (fig.get_figheight() * 72))
        top = min(.82, sub.get_position()[1] - (sub.get_fontsize() + 10) / (fig.get_figheight() * 72))
    ax = fig.add_axes([0.19, 0.135, 0.62, top - 0.135] if rails else [0.06, 0.117, 0.88, top - 0.117])
    ax.axis("off")
    if o["view"] == "ring":
        ax.set_aspect("equal")
    ax.set(xlim=(-1.22, 1.22), ylim=(-1.13, 1.19))
    if rails and not directed and o["view"] == "force":
        # Use the available height. Keep same-side leaders clear of other
        # markers in small subnetworks, independently of focus and label count.
        xy[:, 1] /= max(1e-8, np.abs(xy[:, 1]).max())
        for right in (False, True):
            group = np.flatnonzero((xy[:, 0] >= 0) == right)
            group = group[np.argsort(xy[group, 1])]
            gap = min(2 / max(1, len(group) - 1), 12 * 2.32 / (o["height"] * 72 * .65))
            xy[group, 1] = _spaced(xy[group, 1], gap, 1)
    if not directed and len(edges) > 160:
        # Draw dense undirected networks as grouped vector strokes.
        lines = defaultdict(list)
        for (a, b), (w, kind) in edges.items():
            lines[(not focus or focus in (a, b), kind, w < 0)].append((a, b, w))
        for (active, kind, neg), rows in sorted(lines.items()):
            ax.add_collection(
                LineCollection(
                    [(xy[index[a]], xy[index[b]]) for a, b, _ in rows],
                    linewidths=[0.25 + 0.58 * abs(w) / peak for _, _, w in rows],
                    colors=[colors[kind]],
                    linestyles="dashed" if neg else "solid",
                    alpha=(0.66 if focus else 0.19) if active else 0.045,
                    zorder=2 if active else 1,
                )
            )
    for (a, b), (w, kind) in edges.items() if directed or len(edges) <= 160 else []:
        active = not focus or focus in (a, b)
        curve = 0.18 if (b, a) in edges else (0.085 if o["view"] == "ring" else 0.015)
        ax.add_patch(
            FancyArrowPatch(
                xy[index[a]],
                xy[index[b]],
                connectionstyle=f"arc3,rad={curve}",
                arrowstyle="-|>" if directed else "-",
                mutation_scale=9,
                shrinkA=sizes[a] ** 0.5 / 2,
                shrinkB=sizes[b] ** 0.5 / 2 + 1,
                lw=0.55 + 1.15 * abs(w) / peak,
                linestyle="--" if w < 0 else "-",
                color=colors[kind],
                alpha=0.8 if active else 0.09,
            )
        )
    ax.scatter(
        *xy.T,
        s=[sizes[a] for a in ids],
        c=["#F1AC45" if a == focus else INK if not focus or a in neighbors else PALE for a in ids],
        lw=1.1,
        edgecolors="white",
        zorder=3,
    )
    if rails and tags:
        # Keep labels outside the network. Sort and space the two columns independently.
        cap = max(3, int(fig.get_figheight() * 72 * 0.63 / 11))
        for side in (-1, 1):
            group = [name for name in tags if (1 if xy[index[name], 0] >= 0 else -1) == side][:cap]
            group.sort(key=lambda name: xy[index[name], 1])
            if not group:
                continue
            ys = np.array([xy[index[name], 1] for name in group])
            ys = _spaced(ys, 2.12 / cap, 1.05)
            for a, y in zip(group, ys):
                x0, y0 = xy[index[a]]
                ax.plot(
                    [x0, side * 1.09, side * 1.22],
                    [y0, y0, y],
                    lw=0.57,
                    color="#7B929D",
                    alpha=0.8,
                    zorder=2,
                    clip_on=False,
                )
                ax.text(
                    side * 1.25,
                    y,
                    label(a, 20),
                    ha="left" if side > 0 else "right",
                    va="center",
                    fontsize=7.6,
                    weight="bold" if a == focus else "normal",
                    color="#AD5609" if a == focus else INK,
                )
    for a in [] if rails else tags:
        if not focus or a in neighbors:
            side = np.sign(xy[index[a], 0]) if o["view"] == "layers" else 0
            ax.annotate(
                label(a, 16),
                xy[index[a]],
                xytext=(side * (sizes[a] ** 0.5 / 2 + 3), 0 if side else sizes[a] ** 0.5 / 2 + 2),
                textcoords="offset points",
                ha="right" if side < 0 else "left" if side > 0 else "center",
                va="center" if side else "bottom",
                color=INK,
                fontsize="x-small",
                zorder=4,
                bbox={"facecolor": "white", "alpha": 0.82, "pad": 0.25, "edgecolor": "none"},
            )
    if not directed and "weight" in c and "relation" not in c:
        weights_shown = [w for w, _ in edges.values()]
        key = Line2D([], [], lw=1.7, color=colors["Link"],
                     label=f"Edge width by |weight|   ·   Range {min(weights_shown):.4g} to {max(weights_shown):.4g}")
        chart_legend(fig, o, handles=[key], loc="lower center", bbox_to_anchor=(.5, .032),
                     borderaxespad=0, frameon=False, labelcolor=INK, fontsize="small")
    else:
        compact_legend(fig, colors, o)
    rows = [[a, b, k, f"{w:.4g}"] for (a, b), (w, k) in edges.items() if not focus or focus in (a, b)]
    return fig, {
        "_data": (
            ("source", "target", "relation", "weight", "source_degree", "target_degree", "highlighted"),
            (
                (
                    a,
                    b,
                    kind,
                    w if "weight" in c else "",
                    deg[a],
                    deg[b],
                    int(focus in (a, b)) if focus else "",
                )
                for (a, b), (w, kind) in edges.items()
            ),
        ),
        "nodes": n,
        "edges": len(edges),
        "filtered": len(weights) - len(edges),
        "focus": focus,
        "_hits": [(ax, p, k) for p, k in zip(xy, ids)],
        "_inspect": {
            "key": "focus",
            "values": ranked,
            "columns": ["Source", "Target", "Type", "Weight"],
            "rows": rows[:100],
            "nrows": len(rows),
        },
    }
