"""Dated Newick, MCMCTree FigTree and CAFE5. Match clades by tip set, never row order."""

from __future__ import annotations

import io
import math
import re
from array import array
from dataclasses import dataclass, field

from .text import MAX_TAXA, MIB, check, fields, integer, label, number, taxon, text

FLOAT = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
INTERVAL = re.compile(
    rf"(?:height_)?(95%?(?:HPD|CI)|(?:HPD|CI)_?95%?)\s*=\s*\{{\s*({FLOAT})\s*,\s*({FLOAT})\s*\}}",
    re.I,
)
CAFE_ID = re.compile(r"<(\d+)>$")


def key(names):
    return "|".join(sorted(names))


@dataclass(eq=False)
class Node:
    name: str = ""
    length: float | None = None
    children: list[Node] = field(default_factory=list)
    parent: Node | None = field(default=None, repr=False)
    bounds: tuple[float, float] | None = None
    interval: str = ""
    age: float = 0.0
    tips: tuple[str, ...] = ()
    key: str = ""
    raw: str = ""
    depth: float = 0.0

    def walk(self):
        yield self
        for child in self.children:
            yield from child.walk()


class Newick:
    """Parse one rooted tree. No executable NEXUS blocks and no guessed translation."""

    name_limit = 150
    tip_name = staticmethod(taxon)
    node_key = staticmethod(key)

    def __init__(self, data, cafe=False, *, allow_unrooted=False):
        s = text(data, 2 * MIB).strip()
        if s.upper().startswith("#NEXUS") or re.match(r"(?i)^begin\s+trees\s*;", s):
            check(
                not re.search(r"(?i)\btranslate\s+", s), "请先展开 NEXUS translate 名称 / Expand TRANSLATE first."
            )
            trees = re.findall(r"(?is)(?:^|;)\s*(?:tree|utree)\s+[^;=]+\s*=\s*([^;]+)(?=;)", s)
            check(len(trees) == 1, "需单棵 NEXUS 树 / Expected a single TREE declaration.")
            s = trees[0].strip()
        self.allow_unrooted = allow_unrooted
        self.s = s
        self.i = 0
        self.count = 0
        self.names = set()
        self.cafe = cafe
        self.skip()
        self.root = self.parse(0)
        check(
            bool(self.root.children) and self.s[self.i :].strip() in ("", ";"),
            "请仅提供一棵树 / Expected one tree, without trailing data.",
        )
        self.nodes = list(self.root.walk())
        self.bykey = {n.key: n for n in self.nodes}
        self.tips = list(self.root.tips)
        check(len(self.tips) <= MAX_TAXA, f"物种数超限 / At most {MAX_TAXA} tips.")

    def skip(self, node=None):
        while self.i < len(self.s):
            if self.s[self.i].isspace():
                self.i += 1
            elif self.s[self.i] == "[":
                end = self.s.find("]", self.i + 1)
                check(end != -1, "Newick 注释未闭合 / Unclosed annotation.")
                comment = self.s[self.i + 1 : end]
                check(
                    self.allow_unrooted or comment.strip().upper() != "&U",
                    "请提供已定根树，或指定外类群定根 / Supply a rooted tree or select the rooting outgroup.",
                )
                m = INTERVAL.search(comment)
                if m and node is not None:
                    check(node.bounds is None, "重复时间区间 / Multiple intervals on a node.")
                    a, b = number(m[2], "CI"), number(m[3], "CI")
                    check(a <= b, "时间区间颠倒 / Reversed age interval.")
                    node.bounds = (a, b)
                    node.interval = "HPD" if "HPD" in m[1].upper() else "CI"
                elif re.search(r"(?:HPD|95%?CI)\s*=", comment, re.I):
                    raise ValueError("无法解析时间区间 / Unsupported interval annotation.")
                self.i = end + 1
            else:
                return

    def peek(self):
        return self.s[self.i : self.i + 1]

    def read_name(self):
        if self.peek() in ("'", '"'):
            quote = self.peek()
            self.i += 1
            tokens = []
            while self.i < len(self.s):
                c = self.peek()
                self.i += 1
                if c == quote:
                    if self.peek() != quote:
                        return "".join(tokens)
                    self.i += 1
                tokens.append(c)
            raise ValueError("树标签未闭合 / Unterminated name.")
        start = self.i
        while self.i < len(self.s) and self.peek() not in ":,;()[]":
            self.i += 1
        return self.s[start : self.i].strip()

    def parse(self, depth):
        self.count += 1
        check(depth <= MAX_TAXA and self.count <= MAX_TAXA * 2, "树过大或过深 / Tree too large.")
        self.skip()
        n = Node()
        if self.peek() == "(":
            while self.peek() in ("(", ","):
                self.i += 1
                child = self.parse(depth + 1)
                child.parent = n
                n.children.append(child)
                if self.peek() != ",":
                    break
            check(len(n.children) >= 2 and self.peek() == ")", f"树分叉格式错误 / Invalid fork near {self.i}.")
            self.i += 1
            self.skip(n)
        name = self.read_name()
        if name:
            n.raw = label(name, self.name_limit)
            n.name = CAFE_ID.sub("", n.raw) if self.cafe else n.raw
        self.skip(n)
        if self.peek() == ":":
            self.i += 1
            self.skip(n)
            n.length = number(self.read_name(), "树枝长度 / Branch length")
            self.skip(n)
        if n.children:
            n.tips = tuple(t for c in n.children for t in c.tips)
        else:
            n.name = self.tip_name(n.name)
            check(n.name not in self.names, f"重复物种 / Repeated tip: {n.name}")
            self.names.add(n.name)
            n.tips = (n.name,)
        n.key = self.node_key(n.tips)
        return n


def root_topology(data, root_on):
    """Insert one root at an explicit split, suppressing the old degree-2 root.

    A group can be represented by either side of the edge. The other outgroups
    may form a grade, so an instruction to root on all outgroups is never inferred.
    """
    parsed = Newick(data, allow_unrooted=True)
    check(
        not any(n.bounds for n in parsed.nodes),
        "含节点时间区间的树不能重定根 / Cannot reroot trees with age intervals.",
    )
    outside = set(root_on)
    check(
        outside and len(root_on) == len(outside) and outside <= parsed.names and len(parsed.names - outside) >= 2,
        "请核对定根物种 ID，并保留至少两个其他物种 / Invalid rooting IDs or fewer than two other taxa.",
    )

    def orient(node, previous):
        if not node.children:
            return "'" + node.name.replace("'", "''") + "'"
        branches = [orient(n, node) for n in [*node.children, node.parent] if n and n is not previous]
        if len(branches) == 1:
            return branches[0]
        return "(" + ",".join(branches) + ")"

    for child in parsed.nodes[1:]:
        subset = set(child.tips)
        if subset == outside or subset == parsed.names - outside:
            a, b = child, child.parent
            if subset == outside:
                a, b = b, a
            return f"({orient(a, b)},{orient(b, a)});\n".encode()
    raise ValueError(
        "指定的定根物种不能由一条边分开。连续外类群请只选最远一支 / "
        "No single split separates these tips. Choose only the most distant outgroup clade."
    )


class Tree(Newick):
    def __init__(self, data, scale=None):
        super().__init__(data)
        edges = self.nodes[1:]
        self.warnings = []
        self.scale = scale
        self.dated = all(n.length is not None for n in edges)
        if self.root.length:
            raise ValueError("树根有非零枝长，需明确根位置 / Remove the nonzero root edge first.")
        if not self.dated:
            check(all(n.length is None for n in edges), "部分树枝缺少长度 / Incomplete branch lengths.")
            check(
                scale is None and not any(n.bounds for n in self.nodes),
                "拓扑树不能指定年代 / No time scale on a topology-only tree.",
            )
        if scale is not None:
            number(scale, "Ma / unit", 1e-9, 1e7)
        for n in edges:
            n.depth = n.parent.depth + (n.length if self.dated else 1)
        distances = [n.depth for n in edges if not n.children]
        height = max(distances)
        if self.dated:
            check(height > 0, "树高必须大于零 / Zero tree height.")
            spread = height - min(distances)
            check(
                spread <= max(1e-8, height * 0.0005),
                "根到叶距离不一致。请提供等时树或纯拓扑树 / Not ultrametric. Use a dated tree or omit all lengths.",
            )
            if spread > height * 1e-9:
                self.warnings.append("rounded_tree")
            if scale is None:
                self.warnings.append("unscaled")
        self.unit = "Ma" if scale is not None else "input units" if self.dated else "topology"
        for n in self.nodes:
            n.age = (height - n.depth) * (scale or 1) if n.children else 0.0
            if n.bounds:
                check(n.children, "叶节点含时间区间 / Unexpected interval on a tip.")
                n.bounds = tuple(v * (scale or 1) for v in n.bounds)
                if n.age < n.bounds[0] or n.age > n.bounds[1]:
                    self.warnings.append("age_outside_interval")

    def ingroup(self, outgroups):
        outside = set(outgroups)
        check(len(outside) == len(outgroups) and outside <= self.names, "外类群名称有误 / Check outgroup IDs.")
        inside = self.names - outside
        check(len(inside) >= 2, "请至少保留两个内群物种 / Keep at least two ingroup taxa.")
        # A grade of successive outgroups is valid. Only the ingroup has to be a clade.
        check(
            key(inside) in self.bykey,
            "外类群与当前树根不相容，内群不是单系。请检查定根与物种名 / Ingroup is not monophyletic. Check rooting.",
        )
        return self.bykey[key(inside)]


def _check_times(tree, root, record, notices):
    """CAFE5 reports may store the same tree in Myr or a scaled time unit.

    Compare every edge as a proportion of the matching clade height. An ingroup
    report has no information about the incoming edge of its root.
    """
    times = re.findall(r"(?im)^\s*Tree\s*:\s*([^\r\n]+)", record)
    check(len(times) <= 1, "CAFE 报告中有多棵树 / Multiple CAFE time trees.")
    if not times:
        notices.append("cafe_unchecked")
        return
    other = Tree(times[0].strip().encode())
    check(
        other.root.key == root.key and set(other.bykey) == {x.key for x in root.walk()},
        "CAFE 编号树与实际计算树不符 / CAFE ID tree disagrees with the fitted tree.",
    )
    if not tree.dated or not other.dated:
        notices.append("cafe_unchecked")
        return
    check(root.age > 0, "CAFE 子树高度为零 / Zero-height CAFE subtree.")
    scale = tree.scale or 1
    for node in other.nodes[1:]:
        expected = tree.bykey[node.key]
        # Permit rounding of reported lengths and PAML posterior means, not
        # arbitrary retiming of the same topology.
        a = expected.length * scale / root.age
        b = node.length / other.root.age
        check(
            math.isclose(a, b, rel_tol=1e-4, abs_tol=5e-4),
            "CAFE5 实际树长与当前时间树不符，请改用配套树或重跑 CAFE5 / "
            "CAFE5 relative branch lengths disagree. Use its matching tree or refit CAFE5.",
        )
    if not math.isclose(root.age, other.root.age, rel_tol=0.001):
        notices.append("cafe_rescaled")


class FamilyMatrix:
    """The signed change table can establish explicit zeroes absent from clade_results."""

    def __init__(self):
        self.lookup = {}
        self.ids = []
        self.columns = {}
        self.zeroes = []
        self.counts = {}
        self.pvalues = []
        self.test_info = None
        self.adjusted = []

    def bind(self, raw, resolve, head, observed):
        lines = iter(io.StringIO(text(raw)))
        header = fields(next(lines, "").strip())
        check(
            header and header[0].lower().replace("_", "").replace(" ", "") == "familyid",
            "需要 CAFE5 change.tab / Expected a CAFE5 change table.",
        )
        names = [resolve(x, "change.tab") for x in header[1:]]
        expected = {n.key for n in head.walk()} - {head.key}
        check(
            len(set(names)) == len(names) and set(names) - {head.key} == expected,
            "变化矩阵未覆盖同一棵树的全部分支 / Missing or duplicate change columns.",
        )
        columns = [array("i") for _ in names]
        totals = [[0, 0] for _ in names]
        for i, raw in enumerate(lines, 2):
            if not raw.strip():
                continue
            r = raw.rstrip("\r\n").split("\t")
            check(len(r) == len(names) + 1, f"change.tab L{i} · wrong number of columns.")
            fid = label(r[0], 160)
            check(fid not in self.lookup, f"change.tab L{i} · duplicate family {fid}.")
            check(
                len(self.ids) < 300_000 and (len(self.ids) + 1) * len(names) <= 12_000_000,
                "逐家族记录过大，请仅导入汇总表 / Use clade results only for larger matrices.",
            )
            self.lookup[fid] = len(self.ids)
            self.ids.append(fid)
            for j, raw_delta in enumerate(r[1:]):
                val = raw_delta.strip()
                check(re.fullmatch(r"[+-]?[0-9]{1,9}", val), f"change.tab L{i} · noninteger change.")
                d = int(val)
                columns[j].append(d)
                if d:
                    totals[j][int(d < 0)] += 1
        check(self.ids, "逐家族表为空 / No family changes.")
        for key, values, counts in zip(names, columns, totals):
            if key == head.key:
                check(counts == [0, 0], "根节点不应产生变化 / The root has no incoming change.")
                continue
            check(
                tuple(counts) == observed.get(key, (0, 0)),
                f"{key[:75]} 分支家族计数不一致 / CAFE clade totals and change.tab disagree.",
            )
            if key not in observed:
                self.zeroes.append(key)
                observed[key] = (0, 0)
            self.columns[key] = values

    def verify_counts(self, data, resolve, head):
        """Match by family ID and clade, including the fitted subtree root."""
        lines = io.StringIO(text(data))
        header = fields(next(lines, "").strip())
        check(
            header and header[0].lower().replace("_", "").replace(" ", "") == "familyid",
            "需要 CAFE5 count.tab / Expected a CAFE5 count table.",
        )
        names = [resolve(x, "count.tab") for x in header[1:]]
        parents = {n.key: n.parent.key for n in head.walk() if n is not head}
        check(
            len(names) == len(set(names)) and set(names) == set(parents) | {head.key},
            "拷贝数矩阵与拟合树不符 / Count columns differ from fitted nodes.",
        )
        columns = {k: array("i", [0]) * len(self.ids) for k in names}
        seen = set()
        for i, raw in enumerate(lines, 2):
            if not raw.strip():
                continue
            row = raw.rstrip("\r\n").split("\t")
            fid = label(row[0], 160)
            check(
                len(row) == len(header) and fid in self.lookup and fid not in seen,
                f"count.tab L{i} · unknown or duplicate family, or bad row.",
            )
            seen.add(fid)
            index = self.lookup[fid]
            for name, value in zip(names, row[1:]):
                check(re.fullmatch(r"[0-9]{1,9}", value), f"count.tab L{i} · expected integer copy count.")
                columns[name][index] = int(value)
            for name, parent in parents.items():
                check(
                    columns[name][index] - columns[parent][index] == self.columns[name][index],
                    f"count.tab L{i} · {fid} · {name[:56]} 拷贝数与变化冲突 / Inconsistent parent–child difference.",
                )
        check(len(seen) == len(self.ids), "拷贝数表缺家族 / Missing families in count.tab.")
        self.counts = columns

    def bind_tests(self, data):
        """Adjust the entire supplied family test set before any branch or sign filtering."""
        lines = io.StringIO(text(data))
        h = fields(next(lines, "").strip())
        check(
            len(h) >= 2
            and h[0].lower().lstrip("#").replace("_", "") == "familyid"
            and h[1].lower().replace("_", "").replace("-", "") == "pvalue",
            "需要 CAFE5 family_results.txt / Expected family-level CAFE5 tests.",
        )
        p = [None] * len(self.ids)
        for i, raw in enumerate(lines, 2):
            if not raw.strip():
                continue
            row = raw.rstrip("\r\n").split("\t")
            fid = label(row[0], 160)
            check(
                len(row) == len(h) and fid in self.lookup and p[self.lookup[fid]] is None,
                f"family_results L{i} · unknown or duplicate family, or bad row.",
            )
            p[self.lookup[fid]] = number(row[1], f"family_results L{i}", 0, 1)
        check(None not in p, "请提供全部已重建家族的原始检验 / Family tests must cover every reconstructed family.")
        order = sorted(range(len(p)), key=p.__getitem__, reverse=True)
        self.pvalues = p
        self.adjusted = [1.0] * len(p)
        running = 1.0
        for rank, i in enumerate(order):
            running = min(running, p[i] * len(p) / (len(p) - rank))
            self.adjusted[i] = running
        # Preserve the imported P values and their BH screen. In a separate
        # diagnostic, raise only reported zeros to the smallest positive
        # reported P. The sorted order is still valid, even with ties.
        smallest = min((x for x in p if x > 0), default=None)
        if smallest is not None:
            n_sensitivity = max(
                (i for i, j in enumerate(reversed(order), 1) if (p[j] or smallest) * len(p) / i <= 0.05), default=0
            )
        else:
            n_sensitivity = None
        self.test_info = dict(
            tests=len(p),
            reported_zero=p.count(0),
            positive_min=smallest,
            raw_hits=sum(x <= 0.05 for x in p),
            bh_hits=sum(x <= 0.05 for x in self.adjusted),
            bh_sensitivity=n_sensitivity,
        )

    def row(self, i, branch=None):
        out = dict(family=self.ids[i])
        if branch:
            delta = self.columns[branch][i]
            out["change"] = delta
            if self.counts:
                count = self.counts[branch][i]
                out.update(parent=count - delta, child=count)
        if self.pvalues:
            out.update(p=self.pvalues[i], adjusted=self.adjusted[i])
        return out

    def page(self, branch, query="", sign="changed", page=1, size=20, bh_only=False):
        check(branch in self.columns, "无匹配的逐家族分支 / No family data on this branch.")
        check(not bh_only or self.pvalues, "需要家族级检验结果 / Missing family-level tests.")
        column = self.columns[branch]
        q = query.casefold().strip()
        order = [
            i
            for i, v in enumerate(column)
            if (
                sign == "all"
                or (sign == "changed" and v != 0)
                or (sign == "gain" and v > 0)
                or (sign == "loss" and v < 0)
            )
            and (not q or q in self.ids[i].casefold())
            and (not bh_only or self.adjusted[i] <= 0.05)
        ]
        order.sort(key=lambda i: -abs(column[i]))
        page = max(1, min(page, (len(order) + size - 1) // size))
        return dict(
            total=len(order), page=page, rows=[self.row(i, branch) for i in order[(page - 1) * size : page * size]]
        )

    def trajectory(self, family):
        if not family:
            return {}
        check(family in self.lookup, "家族 ID 不在变化表 / Family not found in change table.")
        i = self.lookup[family]
        return {k: v[i] for k, v in self.columns.items()}


def read_cafe(tree, data, report=None, notices=None, changes=None, matrix=None, counts=None, tests=None):
    """Map CAFE5 node IDs using its ID-labelled tree. The root has no incoming branch."""
    aliases = {name: name for name in tree.tips}
    if notices is None:
        notices = []
    if not report:
        notices.append("cafe_unchecked")
    if report:
        s = text(report)
        ids = re.findall(r"(?im)^\s*#\s*IDs of nodes:\s*([^\r\n]+)", s)
        check(len(ids) <= 1, "CAFE 报告含多棵编号树 / Multiple ID trees.")
        raw_tree = ids[0].strip() if ids else s.strip()
        check(raw_tree.startswith("("), "请提供 CAFE5 report.cafe 或编号树 / Expected a CAFE ID tree.")
        ref = Newick(raw_tree.encode(), cafe=True)
        # CAFE is often run only on a monophyletic ingroup. A scattered subset
        # can collapse edges, so never project one of those counts to one edge.
        ref_root = tree.bykey.get(ref.root.key)
        check(
            ref_root is not None and set(ref.bykey) == {x.key for x in ref_root.walk()},
            "CAFE 与时间树的物种或拓扑不符 / CAFE and time tree differ in topology or taxa.",
        )
        _check_times(tree, ref_root, s, notices)
        aliases = {name: name for name in ref.tips}
        for node in ref.nodes:
            if not node.raw:
                continue
            options = [node.raw]
            marker = CAFE_ID.search(node.raw)
            if marker:
                options.append(marker.group())
            for name in options:
                check(aliases.setdefault(name, node.key) == node.key, f"CAFE 编号重复 / Duplicate ID: {name}")
    rows = [fields(line) for line in text(data).splitlines() if line.strip()]
    check((0 if changes else 1) < len(rows) <= 2 * MAX_TAXA + 1, "CAFE 分支表行数有误 / Check clade results.")
    header = [c.lower().lstrip("#") for c in rows[0]]
    check(
        header[0] in ("taxon", "taxon_id", "clade", "branch")
        and header[1:3] in (["increase", "decrease"], ["expansions", "contractions"]),
        "需要 Taxon_ID、Increase、Decrease 三列 / Expected CAFE5 clade results.",
    )

    def resolve(name, ctx):
        target = aliases.get(name)
        if target is None and "|" in name:
            target = key([t.strip() for t in name.split("|")])
        if target is None and not report and not name.startswith("<") and CAFE_ID.search(name):
            tip = CAFE_ID.sub("", name)
            if tip in tree.names:
                target = tip
        check(
            target in tree.bykey,
            f"{ctx} 未识别 {name[:60]}，请加入配套 report.cafe / Unknown branch. Supply matching CAFE IDs.",
        )
        return target

    result = {}
    for i, row in enumerate(rows[1:], 2):
        ctx = f"CAFE L{i}"
        check(len(row) == len(header), f"{ctx} 列数不符 / Wrong number of fields.")
        target = resolve(row[0], ctx)
        check(target not in result, f"{ctx} 重复分支 / Duplicate clade.")
        up, down = (integer(v, ctx) for v in row[1:3])
        if report:
            check(target in ref.bykey, f"{ctx} 分支不在 CAFE 树上 / Outside CAFE tree.")
        if target == (ref.root.key if report else tree.root.key):
            check(up == down == 0, f"{ctx} 根无亲代，不能放置变化 / Root has no parent.")
        result[target] = (up, down)
    result.pop(ref.root.key if report else tree.root.key, None)
    if changes:
        check(matrix is not None, "Missing family matrix.")
        matrix.bind(changes, resolve, ref.root if report else tree.root, result)
        if counts:
            matrix.verify_counts(counts, resolve, ref.root if report else tree.root)
        if tests:
            matrix.bind_tests(tests)
            if matrix.test_info["reported_zero"]:
                notices.append("cafe_p_zero")
        if matrix.zeroes:
            notices.append("cafe_zeroes")
    check(result, "没有可映射的 CAFE 变化 / No branch counts.")
    return result
