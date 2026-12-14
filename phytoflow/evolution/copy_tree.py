"""Inspect multi-copy gene trees at a species-tree branch.

The input orientation is only for display. We test both sides of internal
unrooted splits, retain off-family leaves and never reroot on a copy ID.
A partition is a topological observation, not a reconciliation or WGD call.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations
import json
from hashlib import sha256
import math
from typing import NamedTuple

from .tree import Newick
from .copy_support import CopySupport
from .text import check, label, text, MIB

MAX_TREES = 1024
MAX_MEMBERS = 24000
LINKS = 5
CATEGORIES = ("all", "tested", "multiple", "shared", "changed", "anchored", "untested")


class Gene(NamedTuple):
    species: str
    gene: str
    family: str


class CopyNewick(Newick):
    """Keep pipes in protein accessions. The species-tree parser remains stricter."""

    name_limit = 280

    @staticmethod
    def tip_name(name):
        return label(name, 280)

    @staticmethod
    def node_key(tips):
        return sha256(json.dumps(sorted(tips), ensure_ascii=False).encode()).hexdigest()


def parse_rows(raw):
    content = text(raw, 12 * MIB).strip()
    if content.startswith(("(", "[")):
        yield 1, "Input", "", content
        return
    schema = None
    for line_no, row in enumerate(content.splitlines(), 1):
        if not row.strip() or row.startswith("#"):
            continue
        fields = row.split("\t")
        if schema is None:
            schema = [x.strip().lower() for x in fields]
            check(
                schema in (["method", "og", "newick"], ["og", "newick"]),
                "请提供单棵多拷贝 Newick 或带 OG、newick 列的制表符表 / Supply Newick or [method,] OG, newick TSV.",
            )
            continue
        check(len(fields) == len(schema), f"Copy trees L{line_no} · expected {len(schema)} columns.")
        yield (
            line_no,
            label(fields[0], 72) if len(fields) == 3 else "Input",
            label(fields[-2], 160),
            fields[-1].strip(),
        )


@dataclass
class InputTree:
    line: int
    method: str
    og: str
    tree: CopyNewick
    mapped: dict[str, Gene]

    def edges(self):
        """Deduplicate the two incident root edges by their unrooted split."""
        grouped = defaultdict(list)
        all_tips = frozenset(self.mapped.values())
        for node in self.tree.nodes:
            if not node.children or not node.parent:
                continue
            left = frozenset(self.mapped[t] for t in node.tips)
            right = all_tips - left
            if min(len(left), len(right)) < 2:
                continue
            key = left if min(all_tips) in left else right
            grouped[key].append(node)
        for side, parts in grouped.items():
            # Explicit zero-length internal splits are flagged and omitted.
            # Topology-only Newick (no lengths) remains usable.
            zero = all(n.length == 0 for n in parts)
            labels = tuple(n.raw for n in parts if n.raw)
            yield (side, all_tips - side), zero, labels


def resolve_names(data, records):
    """Scan N0 once and keep only aliases occurring as tips in these trees."""
    wanted = {name for rec in records for name in rec.tree.tips}
    by_alias = defaultdict(dict)
    for i, row in enumerate(data.cells):
        for t, cell in zip(data.names, row.split("\t"), strict=True):
            if not cell:
                continue
            for token in cell.split(","):
                member = token.strip()
                for alias in (member, t + "_" + member, t + "|" + member):
                    if alias not in wanted:
                        continue
                    ref = Gene(t, member, data.ids[i])
                    aliases = by_alias[alias]
                    check(len(aliases) < 512, f"Too many ambiguous copies for {alias[:70]}.")
                    aliases[ref] = data.parent[i]
    for rec in records:
        parent = rec.og
        for name in rec.tree.tips:
            pool = by_alias.get(name, {})
            options = [g for g, og in pool.items() if not rec.og or og == rec.og]
            check(
                len(options) == 1,
                f"Copy trees L{rec.line} · {name[:122]} · 须唯一对应 N0 成员和父 OG / Expected one N0 match. Check OG and use species|gene for reused IDs.",
            )
            gene = options[0]
            if not parent:
                parent = pool[gene]
            check(
                parent and pool[gene] == parent,
                f"Copy trees L{rec.line} · 须同属一个 OG / Mixed or missing parent OG.",
            )
            rec.mapped[name] = gene
        check(
            len(set(rec.mapped.values())) == len(rec.mapped),
            f"Copy trees L{rec.line} · 多个标签指向同一成员 / Duplicate aliases for one member.",
        )
        rec.og = parent


class Forest:
    def __init__(self, d, raw):
        check(d and d.cells, "多拷贝基因树需要 N0.tsv 成员表 / Supply N0.tsv to join gene copies.")
        records = []
        self.tips = 0
        for i, method, og, content in parse_rows(raw):
            check(len(records) < MAX_TREES, "多拷贝基因树超过 1,024 棵 / Split the panel into ≤1,024 trees.")
            try:
                tree = CopyNewick(content.encode(), allow_unrooted=True)
            except ValueError as error:
                raise ValueError(f"Copy trees L{i} · {error}") from error
            self.tips += len(tree.tips)
            check(self.tips <= MAX_MEMBERS, "多拷贝树总叶数超过 24,000 / Supply up to 24,000 gene tips.")
            records.append(InputTree(i, method, og, tree, {}))
        check(records, "未读到多拷贝基因树 / Empty copy-tree input.")
        resolve_names(d, records)
        self.n = len(records)
        self.ogs = {}
        self.members = defaultdict(list)
        self.by_taxon = defaultdict(dict)
        self.expected = {}
        self.parents = {}
        for rec in records:
            entries = self.ogs.setdefault(rec.og, [])
            check(
                len(entries) < 2 and all(v.method != rec.method for v in entries),
                f"{rec.og} · 每组最多两棵树，来源标签不能重复 / Use up to two distinct method labels per OG.",
            )
            if entries:
                check(
                    set(rec.mapped.values()) == set(entries[0].mapped.values()),
                    f"{rec.og} · 两棵树的成员不同 / Paired copy trees require the same gene IDs.",
                )
            else:
                for g in rec.mapped.values():
                    self.members[g.family].append(g)
                    self.by_taxon[g.species][g.gene] = g
                    self.parents[g.family] = rec.og
                for family in {g.family for g in rec.mapped.values()}:
                    self.expected[family] = int(d.values[d.lookup[family]].sum())
            entries.append(rec)
        self.ids = [fid for fid in d.ids if fid in self.members]

    def info(self):
        return dict(
            ogs=len(self.ogs),
            trees=self.n,
            tips=self.tips,
            families=len(self.ids),
            paired=sum(len(entries) == 2 for entries in self.ogs.values()),
            partial=sum(len(self.members[f]) != self.expected[f] for f in self.ids),
        )


def order_pair(x, y):
    return (x, y) if x < y else (y, x)


class CrossIndex:
    """An anchor is linkable by exact species and ID only. Do not force an orthology assignment."""

    def __init__(self, forest, samples):
        positions = {}
        self.bad = set()
        self.runs = defaultdict(list)
        self.support = defaultdict(int)
        self.first = {}
        self.anchored = set()
        for sample in samples.values():
            p = sample.pair
            left = forest.by_taxon.get(p.left)
            right = forest.by_taxon.get(p.right)
            if not (left or right) or p.source not in ("collinearity", "MCScanX"):
                continue
            present = set()
            named = False
            for b in sample.blocks.values():
                named = named or bool(b.anchors)
                seen = set()
                for a in b.anchors:
                    if p.self_pair:
                        x = left.get(a.g1)
                        y = left.get(a.g2)
                    else:
                        x = left.get(a.g1) if left else None
                        y = right.get(a.g2) if right else None
                    for g, c, r in ((x, b.c1, a.x), (y, b.c2, a.y)):
                        if g is None:
                            continue
                        if positions.setdefault(g, (c, r)) != (c, r):
                            self.bad.add(g)
                        self.anchored.add(g)
                        present.add(g)
                    if p.self_pair or x is None or y is None or x.family != y.family:
                        continue
                    pair = order_pair(x, y)
                    if pair in seen:
                        continue
                    seen.add(pair)
                    self.support[pair] += 1
                    older = self.first.get(pair)
                    score = (-b.n, p.name, b.id)
                    if older is None or score < older:
                        self.first[pair] = score
            if named and not p.self_pair and left and right:
                self.runs[order_pair(p.left, p.right)].append(present)
        self.positions = positions

    def state(self, x, y):
        samples = self.runs.get(order_pair(x.species, y.species))
        if not samples:
            return "no_comparison"
        if x in self.bad or y in self.bad:
            return "conflict"
        if order_pair(x, y) in self.first:
            return "linked"
        if any(x in seen and y in seen for seen in samples):
            return "apart"
        return "no_context"

    def evidence(self, pair):
        x, y = pair
        state = self.state(x, y)
        count = self.support.get(pair, 0)
        linked = state == "linked"
        length, comparison, block = self.first[pair] if linked else (None, "", "")
        return dict(
            species1=x.species,
            gene1=x.gene,
            species2=y.species,
            gene2=y.gene,
            state=state,
            blocks=count if linked else None,
            comparison=comparison,
            block=block,
            block_anchors=-length if linked else None,
        )


def split_groups(record, target):
    """One copy per target species, on one full-tree edge, with no in-place pruning."""
    observed = defaultdict(dict)
    zeros = Counter()
    for sides, zero, labels in record.edges():
        for side in sides:
            if len(side) != len(target) or {g.species for g in side} != target:
                continue
            family = min(side).family
            if any(g.family != family for g in side):
                continue
            if zero:
                zeros[family] += 1
            else:
                observed[family][tuple(sorted(side))] = labels
    return observed, zeros


@dataclass
class CopyGroup:
    genes: tuple[Gene, ...]
    a: tuple[str, ...] | None
    b: tuple[str, ...] | None
    links: Counter

    @property
    def full(self):
        return self.links["linked"] == len(self.genes) * (len(self.genes) - 1) // 2

    @property
    def state(self):
        return "shared" if self.a is not None and self.b is not None else "a" if self.a is not None else "b"

    def data(self, i):
        return dict(
            group=i,
            state=self.state,
            a=self.a,
            b=self.b,
            genes=[(g.species, g.gene) for g in self.genes],
            possible=len(self.genes) * (len(self.genes) - 1) // 2,
            linked=self.links["linked"],
            apart=self.links["apart"],
            no_context=self.links["no_context"],
            no_comparison=self.links["no_comparison"],
            conflict=self.links["conflict"],
        )


class ScoredTrees:
    """Count exact groups once and distinguish testability from no complete-side split."""

    def __init__(self, forest, cross, target, minimum):
        self.target = target
        self.scores = {}
        self.groups = {}
        self.filters = defaultdict(set)
        for og, trees in forest.ogs.items():
            is_pair = len(trees) == 2
            if target:
                a, az = split_groups(trees[0], target)
                b, bz = split_groups(trees[1], target) if is_pair else ({}, Counter())
            else:
                a, az, b, bz = {}, {}, {}, {}
            for family in sorted({g.family for g in trees[0].mapped.values()}):
                members = forest.members[family]
                species = {g.species for g in members}
                reason = (
                    "no_branch"
                    if not target
                    else "partial"
                    if len(members) != forest.expected[family]
                    else "missing_target"
                    if not target <= species
                    else "no_outside"
                    if not (species - target)
                    else "too_few"
                    if len(trees[0].mapped) - len(target) < 2
                    else ""
                )
                left = a.get(family, {}) if not reason else {}
                right = b.get(family, {}) if not reason else {}
                groups = []
                for genes in sorted(set(left) | set(right)):
                    counts = Counter(cross.state(*pair) for pair in combinations(genes, 2))
                    groups.append(CopyGroup(genes, left.get(genes), right.get(genes), counts))
                shared = len(set(left) & set(right))
                supported = sum(g.full and (not is_pair or g.state == "shared") for g in groups)
                self.groups[family] = groups
                self.scores[family] = dict(
                    family=family,
                    og=og,
                    tips=len(trees[0].mapped),
                    observed=len(members),
                    expected=forest.expected[family],
                    method_a=trees[0].method,
                    method_b=trees[1].method if is_pair else "",
                    status=reason or "tested",
                    groups_a=len(left) if not reason else None,
                    groups_b=len(right) if is_pair and not reason else None,
                    shared=shared if is_pair and not reason else None,
                    anchored=supported if not reason else None,
                    excluded_zero_a=az.get(family, 0) if not reason else None,
                    excluded_zero_b=bz.get(family, 0) if is_pair and not reason else None,
                )
                self.filters["all"].add(family)
                self.filters["untested" if reason else "tested"].add(family)
                if len(left) >= minimum:
                    self.filters["multiple"].add(family)
                if shared >= minimum:
                    self.filters["shared"].add(family)
                if is_pair and left.keys() != right.keys():
                    self.filters["changed"].add(family)
                if supported >= minimum:
                    self.filters["anchored"].add(family)
        self.sizes = {k: len(self.filters[k]) for k in CATEGORIES}


def oriented(tree, preferred=None):
    """Return a drawing permutation without changing the splits or source."""

    def walk(n):
        if not n.children:
            return [tree.mapped[n.name]]
        groups = [walk(child) for child in n.children]
        if preferred:
            groups.sort(key=lambda seq: sum(preferred[g] for g in seq) / len(seq))
        return [g for group in groups for g in group]

    return walk(tree.tree.root)


def context_folds(records, family):
    """Collapse only complete non-focal clades with the same leaf set in every drawing."""
    if not records:
        return {}
    shared = None
    for rec in records:
        sets = set()
        for node in rec.tree.nodes:
            if not node.children:
                continue
            group = frozenset(rec.mapped[name] for name in node.tips)
            if all(g.family != family for g in group):
                sets.add(group)
        shared = sets if shared is None else shared & sets
    used = set()
    selected = {}
    for group in sorted(shared, key=lambda c: (-len(c), min(c))):
        if not group & used:
            selected[group] = min(group)
            used.update(group)
    return selected


def target_nodes(s):
    if not s.tree:
        return []
    return sorted(
        (n for n in s.tree.nodes if n.children and n.parent),
        key=lambda n: (bool(set(n.tips) & s.out), len(n.tips), n.key),
    )


class Cohort:
    """Intersect screens on original HOG IDs, keeping each denominator visible."""

    def __init__(self, s, forest, p, q):
        d = s.study.observed
        self.profile_size = len(s.copies.matches)
        self.profile_pages = {}
        self.trees = set(forest.ids)
        wanted = {d.lookup[f]: f for f in forest.ids}
        from .observed import PAGE

        for m, i in enumerate(s.copies.matches):
            if i in wanted:
                self.profile_pages[wanted[i]] = m // PAGE + 1
        self.base = set(self.profile_pages) if q.use_copies else self.trees
        a = s.paralogs if q.branch and s.contrast and q.branch == s.contrast.event["branch"] else None
        self.window = dict(name=a.event["name"], interval=[a.lo, a.hi], method=a.src.method) if a else None
        self.cells = {}
        matches = {"all": self.base, "every": set(), "complete": set()}
        if a:
            for fid in forest.ids:
                i = d.lookup[fid]
                cells = [a.cell(i, t) for t in sorted(p.target)]
                possible = sum(c["copies"] * (c["copies"] - 1) // 2 for c in cells)
                eligible = all(c["copies"] >= 2 for c in cells)
                available = all(c["hits"] is not None for c in cells)
                hits = sum(c["hits"] or 0 for c in cells)
                scored = sum(c["scored"] or 0 for c in cells)
                every = available and eligible and all(c["hits"] for c in cells)
                complete = every and hits == possible
                self.cells[fid] = dict(
                    eligible=eligible,
                    available=available,
                    possible=possible,
                    scored=scored if available else None,
                    hits=hits if available else None,
                    every=every if available and eligible else None,
                    complete=complete if available and eligible else None,
                )
                if fid in self.base:
                    if every:
                        matches["every"].add(fid)
                    if complete:
                        matches["complete"].add(fid)
        if not a and q.self_ks != "all":
            q.self_ks = "all"
        self.sizes = {k: len(v) for k, v in matches.items()}
        self.kept = matches[q.self_ks]
        self.filtered = {k: len(self.kept & p.filters[k]) for k in CATEGORIES}

    def info(self, fid):
        return dict(
            copy_matches=self.profile_size,
            represented=len(self.profile_pages),
            window=self.window,
            self_counts=self.sizes,
            cell=self.cells.get(fid),
        )


class CopiesOnTree:
    def __init__(self, s):
        self.s = s
        self.forest = f = s.study.forest
        q = self.q = s.view.copytree if s.view.chart == "copytree" else s.view.copytree.model_copy()
        self.nodes = target_nodes(s)
        choices = {n.key: n for n in self.nodes}
        default = s.contrast.event["branch"] if s.contrast else ""
        if q.branch not in choices:
            q.branch = default if default in choices else next(iter(choices), "")
        target = set(choices[q.branch].tips) if q.branch else set()
        self.cross = s.study.reuse("copy_links", s.block_key, lambda: CrossIndex(f, s.samples))
        self.result = p = s.study.reuse(
            "copy_groups", (q.branch, s.block_key, q.minimum), lambda: ScoredTrees(f, self.cross, target, q.minimum)
        )
        self.cohort = Cohort(s, f, p, q)
        self.support = CopySupport(f, p, self.cohort, q)
        permitted = self.support.passed if q.subset == "joint" else p.filters[q.subset]
        query = label(q.query, 160).casefold() if q.query else ""
        self.matches = [
            fid
            for fid in f.ids
            if fid in self.cohort.kept
            and fid in permitted
            and (
                not query
                or query in fid.casefold()
                or query in f.parents[fid].casefold()
                or any(query in g.gene.casefold() for g in f.members[fid])
            )
        ]
        if q.family in self.matches:
            q.cursor = self.matches.index(q.family) + 1
        elif q.cursor > len(self.matches):
            q.cursor = 1
        fid = self.matches[q.cursor - 1] if self.matches else ""
        self.genes = []
        self.groups = []
        self.trees = []
        self.positions = {}
        self.by_tip = {}
        self.selected_links = []
        self.link_pages = 1
        self.folds = {}
        self.row = None
        if fid != q.family:
            if q.family:  # An old selection was invalidated. A fresh cursor can specify its own group.
                q.member = 0
                q.group = q.pair_page = 1
            q.family = fid
        if not fid:
            q.member = 0
            q.group = q.pair_page = 1
            return
        self.row = p.scores[fid]
        self.trees = f.ogs[f.parents[fid]]
        self.folds = context_folds(self.trees, fid)
        self.groups = p.groups[fid]
        self.genes = oriented(self.trees[0])
        self.positions = {g: i for i, g in enumerate(self.genes, 1)}
        self.second = oriented(self.trees[1], self.positions if q.rotate else None) if len(self.trees) == 2 else []
        if q.group > len(self.groups):
            q.group = 1
            q.pair_page = 1
        if not q.member or q.member > len(self.genes) or self.genes[q.member - 1].family != fid:
            gene = (
                self.groups[q.group - 1].genes[0] if self.groups else next(g for g in self.genes if g.family == fid)
            )
            q.member = self.positions[gene]
        for j, group in enumerate(self.groups, 1):
            for g in group.genes:
                self.by_tip.setdefault(g, {})
                if group.a is not None:
                    self.by_tip[g]["a"] = j
                if group.b is not None:
                    self.by_tip[g]["b"] = j
        if self.groups:
            genes = self.groups[q.group - 1].genes
            self.selected_links = [self.cross.evidence(pair) for pair in combinations(genes, 2)]
            self.link_pages = math.ceil(len(self.selected_links) / LINKS)
            if q.pair_page > self.link_pages:
                q.pair_page = 1

    def role(self, g):
        if g.family != self.q.family:
            return "other_hog"
        if g.species in self.result.target:
            return "target"
        return "outside"

    def member(self, g):
        cross = self.cross
        pos = cross.positions.get(g)
        return dict(
            tip=self.positions[g],
            species=g.species,
            gene=g.gene,
            family=g.family,
            role=self.role(g),
            outgroup=g.species in self.s.out,
            conflict=g in cross.bad,
            chromosome=pos[0] if pos and g not in cross.bad else "",
            rank=pos[1] if pos and g not in cross.bad else None,
            groups=self.by_tip.get(g, {}),
            copies_page=self.s.copies.page_for(g.family),
            filtered_page=self.cohort.profile_pages.get(g.family),
        )

    def info(self):
        q = self.q
        start = (q.pair_page - 1) * LINKS
        groups = [group.data(i) for i, group in enumerate(self.groups, 1)]
        for g in groups:
            g["support"] = self.support.groups.get((q.family, g["group"]))
        return dict(
            **self.forest.info(),
            total=len(self.matches),
            sizes=self.cohort.filtered,
            cohort=self.cohort.info(q.family),
            support=self.support.info(q.family),
            foldable=sum(map(len, self.folds)),
            folds=len(self.folds),
            branches=[n.key for n in self.nodes],
            target=sorted(self.result.target),
            stats=self.row,
            members=[self.member(g) for g in self.genes],
            groups=groups,
            links=self.selected_links[start : start + LINKS],
            link_pages=self.link_pages,
            conflicts=len(self.cross.bad),
        )

    def rows(self, selected=False):
        yield [
            "branch",
            "family",
            "OG",
            "tree_tips",
            "observed_HOG",
            "expected_HOG",
            "method_A",
            "method_B",
            "status",
            "groups_A",
            "groups_B",
            "shared",
            "fully_linked",
            "zero_A",
            "zero_B",
            "target_tips",
            "outside_HOG_tips",
            "outside_HOG_outgroup_tips",
            "retained",
        ]
        retained = set(self.matches)
        for fid in self.matches if selected else self.forest.ids:
            outside = [g for g in self.forest.members[fid] if g.species not in self.result.target]
            yield [
                self.q.branch,
                *self.result.scores[fid].values(),
                len(self.result.target),
                len(outside),
                sum(g.species in self.s.out for g in outside),
                fid in retained,
            ]

    def cohort_table(self):
        c = self.cohort
        selected = set(self.matches)
        event = c.window or {}
        for_header = ["eligible", "available", "possible", "scored", "hits", "every", "complete"]
        yield [
            "branch",
            "family",
            "copy_match",
            "require_copy_match",
            "self_event",
            "self_Ks_method",
            "window_low",
            "window_high",
            *["self_" + k for k in for_header],
            "self_criterion",
            "cohort",
            "group_minimum",
            "tree_subset",
            "retained",
            *(
                ["support_eligible", "support_pass", "support_unknown", "support_below", "support_status"]
                if self.q.support_method
                else []
            ),
        ]
        for fid in self.forest.ids:
            cells = c.cells.get(fid, {})
            scores = self.support.families.get(fid)
            yield [
                self.q.branch,
                fid,
                fid in c.profile_pages,
                self.q.use_copies,
                event.get("name"),
                event.get("method"),
                *event.get("interval", (None, None)),
                *[cells.get(k) for k in for_header],
                self.q.self_ks,
                fid in c.kept,
                self.q.minimum,
                self.q.subset,
                fid in selected,
                *([scores[k] for k in ("eligible", "passing", "unknown", "below", "state")] if scores else []),
            ]

    def groups_table(self):
        yield [
            "branch",
            "family",
            "OG",
            "group",
            "method_A",
            "method_B",
            "present_A",
            "present_B",
            "labels_A_json",
            "labels_B_json",
            "members_json",
            "possible",
            "linked",
            "apart",
            "no_context",
            "no_comparison",
            "conflict",
            "fully_linked",
        ]
        for fid in self.forest.ids:
            row = self.result.scores[fid]
            for i, g in enumerate(self.result.groups[fid], 1):
                v = g.data(i)
                yield [
                    self.q.branch,
                    fid,
                    row["og"],
                    i,
                    row["method_a"],
                    row["method_b"],
                    g.a is not None,
                    g.b is not None if row["method_b"] else None,
                    json.dumps(g.a) if g.a is not None else None,
                    json.dumps(g.b) if g.b is not None else None,
                    json.dumps(v["genes"], ensure_ascii=False),
                    v["possible"],
                    v["linked"],
                    v["apart"],
                    v["no_context"],
                    v["no_comparison"],
                    v["conflict"],
                    g.full,
                ]

    def member_table(self):
        yield [
            "OG",
            "family",
            "method",
            "input_order",
            "input_tip",
            "taxon",
            "gene",
            "project_outgroup",
            "target_taxon",
            "rank_conflict",
            "chr",
            "rank",
        ]
        for og, records in self.forest.ogs.items():
            for r in records:
                for i, (k, g) in enumerate(r.mapped.items(), 1):
                    pos = self.cross.positions.get(g) if g not in self.cross.bad else None
                    yield [
                        og,
                        g.family,
                        r.method,
                        i,
                        k,
                        g.species,
                        g.gene,
                        g.species in self.s.out,
                        g.species in self.result.target,
                        g in self.cross.bad,
                        *(pos or ("", None)),
                    ]

    def pairs_table(self):
        yield [
            "branch",
            "family",
            "group",
            "species1",
            "gene1",
            "species2",
            "gene2",
            "state",
            "supporting_blocks",
            "comparison",
            "representative_block",
            "block_anchors",
        ]
        for i, group in enumerate(self.groups, 1):
            for pair in combinations(group.genes, 2):
                yield [self.q.branch, self.q.family, i, *self.cross.evidence(pair).values()]
