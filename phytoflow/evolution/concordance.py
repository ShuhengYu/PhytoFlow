"""Unrooted gene concordance on an explicitly rooted display tree.

Use the four groups neighbouring each resolved internal edge, never the
ingroup/outgroup boundary as a fifth split. A locus must sample all four
groups. An absent taxon does not automatically make every edge uninformative.
"""

from __future__ import annotations

import re
from collections import Counter
from hashlib import sha256

from .scene import GRID, INK, MUTED, PALETTES, PAPER, Scene, fit, tint
from .text import check, label, text
from .tree import Newick, key

CATEGORIES = ("AB", "AC", "AD", "other", "missing")
PAGE = 24


def _edges(tree):
    """Suppress a degree-two root and visit each undirected internal edge once."""
    for child in tree.nodes[1:]:
        if not child.children:
            continue
        parent = child.parent
        sides = [n.tips for n in parent.children if n is not child]
        branches = [child.key]
        if parent.parent:
            sides.append(tree.names.difference(parent.tips))
        elif len(sides) == 1:
            other = tree.bykey[key(sides[0])]
            if not other.children or child.key > other.key:
                continue
            branches.append(other.key)
            sides = [n.tips for n in other.children]
        if len(child.children) != 2 or len(sides) != 2:
            yield branches, None
            continue
        yield branches, [*sorted((n.tips for n in child.children), key=key), *sorted(sides, key=key)]


def _trees(data):
    raw = iter(line.strip() for line in text(data).splitlines() if line.strip())
    first = next(raw, "")
    labeled = first.lower() == "locus\tnewick"
    if not labeled and first:
        yield "Tree 1", first
    for i, row in enumerate(raw, 1 if labeled else 2):
        if labeled:
            cols = row.split("\t")
            check(len(cols) == 2, f"基因树表第 {i} 条格式无效 / Expected locus and Newick in record {i}.")
            yield label(cols[0], 120), cols[1].strip()
        else:
            yield f"Tree {i}", row


class Concordance:
    def __init__(self, study, get):
        tree = study.tree
        indices = {t: 1 << i for i, t in enumerate(sorted(tree.names))}

        def mask(names):
            return sum(indices[n] for n in names)

        self.rows = []
        self.skipped = 0
        masks = []
        for branches, groups in _edges(tree):
            if groups is None:
                self.skipped += 1
                continue
            self.rows.append(
                dict(id=f"E{len(self.rows) + 1}", branches=branches, groups=[key(g) for g in groups], support="")
            )
            masks.append(tuple(mask(g) for g in groups))
        check(
            self.rows,
            "物种树需至少一条两端均已解析的内部边 / Need a resolved internal edge with four incident groups.",
        )
        self.lookup = {k: i for i, r in enumerate(self.rows) for k in r["branches"]}

        # Attach raw SH-aLRT/UFBoot labels only from a verified run, by undirected split.
        # A rerooted edge cannot establish root support, even when adjacent to the new root.
        self.ml_source = ""
        for field in ("tree", "alt_tree"):
            token = getattr(study.project, field)
            if not token:
                continue
            data = get(token)
            if any(
                r.engine == "ml"
                and r.parameters.get("supports") is True
                and r.outputs["tree"] == sha256(data).hexdigest()
                for r in study.receipts
            ):
                ml = Newick(data, allow_unrooted=True)
                if ml.names != tree.names:
                    continue
                self.ml_source = field
                labels = {}
                full = mask(tree.names)
                for n in ml.nodes[1:]:
                    if n.children and re.fullmatch(r"\d+(?:\.\d+)?/\d+(?:\.\d+)?", n.name):
                        if all(float(x) <= 100 for x in n.name.split("/")):
                            side = mask(n.tips)
                            labels.setdefault(min(side, full ^ side), set()).add(n.name)
                for row, (a, b, c, d) in zip(self.rows, masks):
                    hit = labels.get(min(a | b, c | d), set())
                    row["support"] = next(iter(hit)) if len(hit) == 1 else ""
                break
        self.names = []
        self.trees = []
        self.ntips = []
        self.votes = []
        self.partial = self.unresolved = 0
        seen = set()
        for title, newick in _trees(get(study.project.gene_trees)):
            check(
                len(seen) < 10000 and (len(seen) + 1) * len(indices) <= 600000,
                "基因树过多 / Limit to 10,000 trees and 600,000 reference taxa × trees.",
            )
            check(title not in seen, f"重复位点 / Duplicate locus: {title}")
            seen.add(title)
            check(
                newick.endswith(";") and len(newick) <= 65536,
                f"{title} · 每行提供一棵分号结尾的树 / Provide a single semicolon-terminated tree per line.",
            )
            try:
                gene = Newick(newick.encode(), allow_unrooted=True)
            except ValueError as e:
                raise ValueError(f"{title} · {e}") from e
            check(
                gene.names <= tree.names,
                f"{title} · 未知物种 / Unmatched tip: {sorted(gene.names - tree.names)[:4]}",
            )
            self.names.append(title)
            self.trees.append(newick)
            self.ntips.append(len(gene.tips))
            self.partial += int(gene.names != tree.names)
            present = mask(gene.names)
            splits = set()
            for node in gene.nodes[1:]:
                if node.children:
                    side = mask(node.tips)
                    if (present ^ side).bit_count() >= 2:
                        splits.add(min(side, present ^ side))
            self.unresolved += int(len(splits) < len(gene.names) - 3)
            vote = bytearray()
            for a, b, c, d in masks:
                if not (a & present and b & present and c & present and d & present):
                    vote.append(4)
                    continue
                for i, left in enumerate((a | b, a | c, a | d)):
                    side = left & present
                    if min(side, present ^ side) in splits:
                        vote.append(i)
                        break
                else:
                    vote.append(3)
            self.votes.append(bytes(vote))
        self.n = len(self.names)
        check(self.n, "基因树为空 / No gene trees found.")
        for i, row in enumerate(self.rows):
            counts = Counter(v[i] for v in self.votes)
            n = self.n - counts[4]
            row.update(n=n, counts=[counts[j] for j in range(5)], gcf=100 * counts[0] / n if n else None)
        self.metrics = dict(
            trees=self.n,
            partial=self.partial,
            polytomies=self.unresolved,
            skipped=self.skipped,
            counts={r["id"]: r["counts"] for r in self.rows},
        )

    def select(self, v):
        if v.concordance_edge not in self.lookup:
            v.concordance_edge = self.rows[0]["branches"][0]
        v.gene_index = min(v.gene_index, self.n)

    def info(self, v):
        i = self.lookup[v.concordance_edge]
        j = v.gene_index - 1
        return dict(
            n=self.n,
            page=j // PAGE + 1,
            pages=(self.n + PAGE - 1) // PAGE,
            size=PAGE,
            partial=self.partial,
            unresolved=self.unresolved,
            skipped=self.skipped,
            ml_source=self.ml_source,
            index=i,
            row=self.rows[i],
            available=[r["branches"] for r in self.rows],
            tree=self.trees[j] if v.chart == "concordance" else "",
            name=self.names[j],
            taxa=self.ntips[j],
            vote=CATEGORIES[self.votes[j][i]],
        )

    def records(self):
        yield (
            "edge",
            "branch",
            "opposite_root_branch",
            "group_A",
            "group_B",
            "group_C",
            "group_D",
            "all_trees",
            "decisive",
            "gCF_percent",
            "AB_CD",
            "AC_BD",
            "AD_BC",
            "other",
            "missing_group",
            "SH_aLRT_UFBoot",
            "support_source",
        )
        for r in self.rows:
            yield (
                r["id"],
                r["branches"][0],
                r["branches"][1] if len(r["branches"]) == 2 else "",
                *r["groups"],
                self.n,
                r["n"],
                r["gcf"],
                *r["counts"],
                r["support"],
                self.ml_source,
            )

    def vote_rows(self):
        yield ["index", "tree", "taxa", *(r["id"] for r in self.rows)]
        for i, (name, n, vote) in enumerate(zip(self.names, self.ntips, self.votes), 1):
            yield [i, name, n, *(CATEGORIES[v] for v in vote)]


def concordance_plot(s):
    cf, view = s.study.concordance, s.view
    ix, j = cf.lookup[view.concordance_edge], view.gene_index - 1
    start = j // PAGE * PAGE
    end = min(start + PAGE, cf.n)
    p = PALETTES[view.palette]
    colors = [p[0], p[1], p[3], "#677884", "#DCE6E9"]
    step = min(59, max(35, 350 / len(cf.rows)))
    bottom = int(171 + step * len(cf.rows))
    fig = Scene(1440, bottom + 213, "Gene tree concordance", s.study.demo)
    fig.heading(
        f"Unrooted internal edges   /   all taxa   /   {cf.n:,} gene trees   /   {cf.partial:,} with missing taxa   /   {cf.unresolved:,} with polytomies"
    )
    for i, title in enumerate(("AB | CD   reference", "AC | BD", "AD | BC", "Other", "Missing group")):
        x = [38, 285, 444, 594, 726][i]
        fig.rect(x, 89, 18, 15, colors[i], 3)
        fig.text(x + 28, 97, title, 15, INK)
    fig.text(1398, 97, f"Gene trees  {start + 1}–{end}  /  {cf.n}", 15, MUTED, True, "end")
    for x, title in [
        (39, "EDGE"),
        (109, "ONE SIDE OF SPLIT"),
        (355, "ALL GENE TREES"),
        (604, "gCF"),
        (692, "gN"),
        (754, "SH / UF"),
    ]:
        fig.text(x, 144, title, 14, MUTED, True)
    x0 = 871
    cw = min(44, 525 / (end - start))
    for k in range(start, end):
        cx = x0 + (k - start + 0.5) * cw
        if k == j:
            fig.rect(cx - cw * 0.46, 130, 0.92 * cw, bottom - 125, tint(p[0], 0.18), 4)
        if k == j or (end < 100 or (k - start) % 3 == 0 and abs(j - k) > 1):
            fig.text(cx, 144, k + 1, 12 if end < 100 else 11, INK, k == j, "middle")
    for i, r in enumerate(cf.rows):
        y = 170 + (i + 0.5) * step
        a, b, c, d = r["groups"]
        main_side = r["branches"][0].split("|")
        other_side = c.split("|") + d.split("|")
        small = min((main_side, other_side), key=len)
        if i == ix or i % 2 == 0:
            fig.rect(32, y - step * 0.47, 1376, step * 0.94, tint(p[0], 0.1) if i == ix else PAPER, 6)
        if i == ix:
            fig.rect(32, y - step * 0.42, 4, step * 0.84, p[0], 2)
        tag = fig.target("gcf-edge", r["branches"][0], r["id"] + "  ·  " + a + " + " + b + "  /  " + c + " + " + d)
        fig.text(43, y, r["id"], 15, INK, True, hit=tag)
        label = " + ".join(small) if len(small) < 4 else f"{small[0]} + {small[1]} + {len(small) - 2} more"
        fig.text(108, y, fit(label, 232, 15), 15, INK, hit=tag)
        x = 355
        for n, count in enumerate(r["counts"]):
            if not count:
                continue
            w = 225 * count / cf.n
            hit = fig.target("gcf-edge", r["branches"][0], f"{r['id']} · {CATEGORIES[n]} · {count} / {cf.n}")
            fig.rect(x, y - 10, w, 20, colors[n], 0, hit)
            x += w
        fig.text(657, y, f"{r['gcf']:.1f}%" if r["n"] else "—", 15, INK, True, "end", hit=tag)
        fig.text(727, y, f"{r['n']:,}", 15, INK, False, "end", hit=tag)
        fig.text(794, y, r["support"] or "—", 14, MUTED, False, "middle", hit=tag)
        for k in range(start, end):
            cx = x0 + (k - start) * cw
            vote = cf.votes[k][i]
            hit = fig.target(
                "gcf-cell", [r["branches"][0], k + 1], f"{r['id']} · {cf.names[k]} · {CATEGORIES[vote]}"
            )
            if k == j and ix == i:
                fig.rect(cx - 1, y - 13, cw + 2, 26, INK, 4)
            fig.rect(cx + 1, y - 10, cw - 2, 20, colors[vote], 2, hit)
    fig.line(35, bottom + 18, 1404, bottom + 18, GRID)
    chosen = cf.rows[ix]
    fig.text(
        39,
        bottom + 46,
        chosen["id"] + "   /   " + fit(cf.names[j], 660, 16) + "    ·    " + CATEGORIES[cf.votes[j][ix]],
        16,
        INK,
        True,
    )
    for k, name in enumerate(chosen["groups"]):
        x, y = 38 + (k % 2) * 684, bottom + 78 + k // 2 * 29
        fig.text(x, y, "ABCD"[k], 15, p[0], True)
        fig.text(x + 28, y, fit(name.replace("|", " · "), 637, 15), 15, INK)
    fig.text(
        38,
        bottom + 145,
        "gCF = matching trees / decisive trees (gN). Each decisive tree samples all four groups. Other includes discordance and unresolved splits.",
        15,
        MUTED,
    )
    fig.text(
        38,
        bottom + 177,
        "SH / UF shows verified SH-aLRT and UFBoot on the same split. Neither measure identifies the root or dates a duplication.",
        15,
        MUTED,
    )
    return fig
