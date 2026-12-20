"""Root-aware tree comparison. Both trees retain exactly the same tips in each scope."""

from __future__ import annotations

from .scene import GRID, INK, MUTED, PALETTES, PAPER, WHITE, Scene, fit, tint
from .tree import Node, key


def _induce(node, keep, rank=None):
    """Topology only. Do not carry dates, supports, IDs or lengths to suppressed edges."""
    if not node.children:
        return Node(name=node.name, tips=node.tips, key=node.key) if node.name in keep else None
    children = [a for c in node.children if (a := _induce(c, keep, rank))]
    if not children:
        return None
    if len(children) == 1:
        return children[0]
    if rank:
        # Only rotate the comparison tree, deterministically. No inference from line crossing.
        children.sort(key=lambda a: (sum(rank[t] for t in a.tips) / len(a.tips), a.key))
    tips = tuple(t for c in children for t in c.tips)
    result = Node(children=children, tips=tips, key=key(tips))
    for c in children:
        c.parent = result
    return result


def _features(root, rooted):
    """Nontrivial clades or canonical smaller side of an undirected edge."""
    all_names = frozenset(root.tips)
    result = set()
    for node in root.walk():
        if not node.children or node is root:
            continue
        side = frozenset(node.tips)
        if not rooted:
            other = all_names - side
            if len(other) < 2:
                continue
            side = min((side, other), key=lambda x: (len(x), sorted(x)))
        result.add(side)
    return result


def _classify(first, second, taxa, rooted):
    def state(a):
        if a in second:
            return "shared"
        # Compatible missing resolutions may be refinements of a polytomy.
        if any(a & b and a - b and b - a and (rooted or taxa - a - b) for b in second):
            return "conflict"
        return "unresolved"

    return {key(a): state(a) for a in sorted(first, key=lambda x: (len(x), sorted(x)))}


class Scope:
    def __init__(self, first, second, keep):
        left = _induce(first, keep)
        right = _induce(second, keep, {t: i for i, t in enumerate(left.tips)})
        self.trees = left, right
        self.features = {}
        self.stats = {"tips": len(keep)}
        for concept in ("rooted", "unrooted"):
            rooted = concept == "rooted"
            a, b = _features(left, rooted), _features(right, rooted)
            self.features[concept] = (_classify(a, b, keep, rooted), _classify(b, a, keep, rooted))
            rf = len(a ^ b)
            total = len(a) + len(b)
            self.stats[concept] = dict(
                rf=rf,
                total=total,
                relative=rf / total if total else None,
                shared=len(a & b),
                left=len(a),
                right=len(b),
            )
        self.stats["root_only"] = bool(self.stats["rooted"]["rf"] and not self.stats["unrooted"]["rf"])


class ComparisonTrees:
    def __init__(self, s):
        other = s.study.alternative
        self.monophyletic = s.ingroup.key in other.bykey
        self.scopes = {"full": Scope(s.tree.root, other.root, s.tree.names)}
        if s.out:
            self.scopes["ingroup"] = Scope(s.tree.root, other.root, s.tree.names - s.out)
        self.name = "ingroup" if s.view.ingroup_only else "full"
        self.scope = self.scopes[self.name]
        self.metrics = {name: scope.stats for name, scope in self.scopes.items()}
        self.metrics["alternative_monophyly"] = self.monophyletic
        self.left, self.right = self.scope.features["rooted"]
        self.rows = [
            dict(key=k, left=self.left.get(k), right=self.right.get(k))
            for k in sorted(
                self.left.keys() | self.right.keys(),
                key=lambda k: (
                    0
                    if "conflict" in (self.left.get(k), self.right.get(k))
                    else 1
                    if "unresolved" in (self.left.get(k), self.right.get(k))
                    else 2,
                    k.count("|"),
                    k,
                ),
            )
        ]
        focus = s.view.topology_focus
        if focus not in self.left and focus not in self.right:
            focus = ""
        s.view.topology_focus = self.focus = focus

    def info(self):
        return dict(scope=self.name, metrics=self.metrics, rows=self.rows)

    def records(self):
        yield (
            "scope",
            "matched_tips",
            "comparison_ingroup_monophyletic_in_full_tree",
            "mode",
            "RF",
            "n_primary_plus_comparison",
            "relative_RF",
            "shared",
            "feature",
            "primary",
            "comparison",
        )
        for name, scope in self.scopes.items():
            for concept, (a, b) in scope.features.items():
                stats = scope.stats[concept]
                for k in sorted(a.keys() | b.keys()) or [""]:
                    yield (
                        name,
                        scope.stats["tips"],
                        self.monophyletic,
                        concept,
                        stats["rf"],
                        stats["total"],
                        stats["relative"],
                        stats["shared"],
                        k,
                        a.get(k, ""),
                        b.get(k, ""),
                    )


def topology_plot(s):
    t = s.topology
    a, b = t.scope.trees
    n = len(a.tips)
    row = max(30, min(68, 424 / n))
    base = 192
    height = int(base + n * row + 106)
    fig = Scene(1280, height, "Species tree comparison", s.study.demo)
    palette = PALETTES[s.view.palette]
    colors = {
        "shared": palette[0],
        "conflict": palette[1] if s.view.palette == "accessible" else "#C0522A",
        "unresolved": "#927224",
        "tip": "#8DA8AE",
    }
    outcolor = "#835B9F"
    stats = t.scope.stats
    title = "Induced ingroup" if t.name == "ingroup" else "All taxa"
    highlight = set(t.focus.split("|")) if t.focus else set()
    fig.heading(f"{title}  /  {n} taxa     •     Topology only     •     Same taxon IDs linked across trees")
    fig.rect(35, 84, 1210, 57, PAPER, 8)

    def distance(info):
        return f"{info['rf']} / {info['total']}" if info["total"] else "0  (no informative edges)"

    fig.text(54, 112, "Rooted RF     " + distance(stats["rooted"]), 17, INK, True)
    fig.text(470, 112, "Unrooted RF     " + distance(stats["unrooted"]), 17, INK, True)
    result = (
        "Root placement / resolution"
        if stats["root_only"]
        else "Identical topology"
        if not stats["rooted"]["rf"]
        else "Different internal splits"
    )
    fig.text(1226, 112, result, 16, colors["conflict" if stats["rooted"]["rf"] else "shared"], True, "end")
    fig.text(42, 168, "PRIMARY", 14, MUTED, True)
    fig.text(1238, 168, "COMPARISON", 14, MUTED, True, "end")
    for i, state in enumerate(("shared", "conflict", "unresolved")):
        x = 345 + 167 * i
        fig.line(x, 168, x + 26, 168, colors[state], 3, state == "unresolved")
        fig.text(x + 36, 168, state.capitalize(), 15, INK)
    if s.out and t.name == "full":
        fig.point(858, 168, 5, outcolor)
        fig.text(872, 168, "Outgroup", 15, INK)
    yl, yr = [{taxon: base + (i + 0.5) * row for i, taxon in enumerate(tree.tips)} for tree in (a, b)]
    for taxon in sorted(a.tips, key=lambda u: u in highlight):
        chosen = taxon in highlight
        c = outcolor if taxon in s.out else palette[0]
        fig.path(
            [(550, yl[taxon]), (620, yl[taxon]), (660, yr[taxon]), (730, yr[taxon])],
            c if chosen or taxon in s.out else "#849FAC",
            3 if chosen else 1.45,
            curve=True,
            alpha=0.97 if chosen else 0.22 if highlight else 0.60,
        )
    handles = {}

    def render(tree, direction, vertical, states):
        def span(node):
            result = 1 + max(span(c) for c in node.children) if node.children else 0
            depths[node] = result
            return result

        depths = {}
        maximum = span(tree)
        terminal = 370 if direction == 1 else 910

        def branch(node):
            x = terminal - direction * 314 * depths[node] / maximum
            if not node.children:
                y = vertical[node.name]
                color = outcolor if node.name in s.out else INK
                if node.name in highlight:
                    fig.rect(min(terminal, terminal + direction * 180), y - 13, 180, 26, tint(color, 0.13), 5)
                tag = node.name
                if fit(tag, 150, 16) != tag:
                    tag = f"{a.tips.index(tag) + 1}  {fit(tag, 109, 16)}"
                fig.text(
                    terminal + direction * 12,
                    y,
                    tag,
                    16,
                    color,
                    node.name in highlight or node.name in s.out,
                    "start" if direction == 1 else "end",
                )
                fig.point(terminal + direction * 176, y, 3.5, color if node.name in s.out else "#8DA8AE")
                return x, y
            children = [(c, *branch(c)) for c in node.children]
            y = (children[0][2] + children[-1][2]) / 2
            fig.line(x, children[0][2], x, children[-1][2], "#8AA2AA", 1.8)
            for c, cx, cy in children:
                status = states.get(c.key, "tip")
                color = colors[status]
                hit = -1
                if c.children:
                    if c.key not in handles:
                        handles[c.key] = fig.target(
                            "topo-clade", c.key, status.capitalize() + " · " + c.key.replace("|", " · ")
                        )
                    hit = handles[c.key]
                    fig.line(x, cy, cx, cy, WHITE, 12, hit=hit, opacity=0.001)
                fig.line(
                    x,
                    cy,
                    cx,
                    cy,
                    color,
                    5 if c.key == t.focus else 2.7 if c.children else 1.35,
                    status == "unresolved",
                    hit,
                )
                if c.children:
                    fig.point(cx, cy, 5 if c.key == t.focus else 3.4, color, hit)
            return x, y

        branch(tree)

    render(a, 1, yl, t.left)
    render(b, -1, yr, t.right)
    fig.line(36, height - 88, 1244, height - 88, GRID)
    fig.text(
        40,
        height - 62,
        "Branches show rooted clades. RF counts unshared features. Denominators sum informative features across both trees.",
        15,
        MUTED,
    )
    note = (
        "The comparison tree does not recover the ingroup as a clade. Pruning can hide this discrepancy."
        if not t.monophyletic
        else "Highlight  /  " + t.focus.replace("|", " · ")
        if highlight
        else "Tree orientation is fixed by the inputs. Tip order is rotated for readability. Line crossings are not a distance."
    )
    fig.text(
        40,
        height - 31,
        fit(note, 1190, 15),
        15,
        colors["conflict"] if not t.monophyletic else MUTED,
        not t.monophyletic,
    )
    return fig
