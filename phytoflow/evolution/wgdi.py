"""WGDI / MCScanX records. All coordinates are chromosome-local, one-based gene ranks."""

from __future__ import annotations

import csv
import io
import json
import math
import re
from dataclasses import dataclass, field
from statistics import median

from .text import MIB, check, fields, integer, label, lines, number, taxon, text

MAX_ANCHORS = 500_000
MAX_BLOCKS = 40_000
MAX_CHR = 160
SENTINELS = {"", ".", "-", "na", "nan", "n/a", "null", "none", "inf", "+inf", "-inf", "infinity", "-infinity"}
ALIGN = re.compile(r"^##?\s+Alignment\s+(\S+?):.*?\bN=(\d+)\s+([^\s&]+)&([^\s&]+)\s+(plus|minus)", re.I)
ALIGN_START = re.compile(r"^##?\s+Alignment\b", re.I)
MCSCAN_ROW = re.compile(r"^\d+\s*-\s*\d+:")
WGDI_KS = ["id1", "id2", "ka_NG86", "ks_NG86", "ka_YN00", "ks_YN00"]


def ks_value(s, context):
    val = str(s).strip()
    if val.lower() in SENTINELS:
        return None
    x = number(val, context, -1e12, 1e12)
    return x if x >= 0 else None


def chrom(s):
    return label(s, 64)


def lens(data, base_pairs=None):
    result = {}
    if data:
        order_only = False
        for line, s in lines(data, 2 * MIB):
            cols = fields(s)
            if cols == ["chr", "marker_count"] and not result and not order_only:
                order_only = True
                continue
            if order_only:
                check(len(cols) == 2 and cols[0] not in result, f"lens L{line} · chr, marker_count")
                result[chrom(cols[0])] = integer(cols[1], f"lens L{line}", 1)
                continue
            if len(cols) >= 3 and cols[0].lower() in ("chr", "chromosome") and not result and not cols[1].isdigit():
                continue
            check(
                3 <= len(cols) and cols[0] not in result,
                f"lens L{line} 需要唯一染色体名、bp、基因数 / Expected chr, bp, gene count.",
            )
            size = integer(cols[1], f"lens L{line}", 1)
            result[chrom(cols[0])] = integer(cols[2], f"lens L{line}", 1)
            if base_pairs is not None:
                base_pairs[chrom(cols[0])] = size
        check(0 < len(result) <= MAX_CHR, f"lens 需 1–{MAX_CHR} 条染色体 / Check chromosome count.")
    return result


def gene_ranks(data):
    """WGDI order, MCScanX chr–gene–start–end or UCSC BED4/5/6 sorted within chromosome."""
    index, by_chr, ranks = {}, {}, set()
    layout = None
    for i, s in lines(data):
        if s.startswith(("browser ", "track ")):
            continue
        r = fields(s)
        ctx = f"GFF L{i}"
        check(4 <= len(r) <= 8, f"{ctx} 需 WGDI GFF、BED4–6 或 MCScanX 坐标 / Unsupported format.")
        if len(r) >= 6 and r[4] in ("+", "-", ".") and r[5].isdigit():
            kind = "wgdi"
        elif len(r) <= 6 and r[1].isdigit() and r[2].isdigit():
            check(
                len(r) > 4 or not r[3].isdigit(),
                f"{ctx} 纯数字四列存在歧义 / Numeric BED4 is ambiguous. Use BED6 or WGDI GFF.",
            )
            kind = "bed"
        else:
            check(len(r) == 4, f"{ctx} 需 WGDI GFF 或 MCScanX 坐标 / Unsupported format.")
            kind = "mcscan"
        check(not layout or layout == kind, f"{ctx} 坐标表格式混合 / Mixed coordinate formats.")
        layout = kind
        bed = kind == "bed"
        c, g = chrom(r[0]), label(r[3 if bed else 1], 200)
        check(
            g not in index and len(index) < MAX_ANCHORS,
            f"{ctx} 重复 ID 或超出限制 / Duplicate ID or too many genes: {g}",
        )
        start = integer(r[1 if bed else 2], ctx, 0)
        integer(r[2 if bed else 3], ctx, start + int(bed))
        order = integer(r[5], ctx, 1) if kind == "wgdi" else None
        if order is None:
            by_chr.setdefault(c, []).append((start, i, g))
        else:
            if (c, order) in ranks:
                raise ValueError(f"{ctx} 重复的染色体序号 / Repeated gene rank.")
            ranks.add((c, order))
        index[g] = (c, order)
    for c, genes in by_chr.items():
        for rank, (_, _, g) in enumerate(sorted(genes), 1):
            index[g] = (c, rank)
    return index


@dataclass(slots=True, frozen=True)
class Anchor:
    x: int
    y: int
    ks: float | None = None
    g1: str = ""
    g2: str = ""


@dataclass(slots=True)
class Block:
    id: str
    c1: str
    c2: str
    a: int
    b: int
    c: int
    d: int
    n: int
    p: float | None
    anchors: list[Anchor]
    ks: float | None
    reported: float | None = None
    reciprocals: list[tuple[str, float | None]] = field(default_factory=list)

    @property
    def filter_p(self):
        """Every observed direction must pass. This is a gate, not a combined test."""
        if not self.reciprocals or self.p is None:
            return self.p
        values = [p for _, p in self.reciprocals]
        return None if None in values else max(self.p, *values)

    @property
    def reverse(self):
        return (self.b - self.a) * (self.d - self.c) < 0


def pair_values(data, method, is_self, warnings=None, *, columns=None):
    if not data:
        return {}, 0
    iterator = iter(lines(data))
    header = fields(next(iterator, (None, ""))[1])
    check(
        len(set(header)) == len(header) and {"id1", "id2", method} <= set(header),
        f"Ks 表缺列 / Expected id1, id2, {method}.",
    )
    if columns is not None:
        columns.update(header)
    a, b, k = map(header.index, ("id1", "id2", method))
    pairs, repeats = {}, 0
    for i, s in iterator:
        row = fields(s)
        # WGDI 0.75 writes just the two IDs when pair_kaks() returns [].
        # Do not silently tolerate truncated rows of any other shape or format.
        if len(row) == 2 and header == WGDI_KS:
            row += [""] * 4
            if warnings is not None and "ks_unestimated" not in warnings:
                warnings.append("ks_unestimated")
        check(len(row) == len(header), f"Ks L{i} 列数错误 / Wrong field count.")
        g1, g2 = label(row[a], 200), label(row[b], 200)
        if is_self and g1 == g2:
            repeats += 1
            continue
        item = tuple(sorted((g1, g2))) if is_self else (g1, g2)
        value = ks_value(row[k], f"Ks L{i}")
        if method == "ks_YN00" and value == 99 and warnings is not None and "yn00_cap" not in warnings:
            warnings.append("yn00_cap")
        if item in pairs:
            check(value == pairs[item], f"Ks L{i} 同一对基因的值冲突 / Conflicting duplicate pair.")
            repeats += 1
        pairs[item] = value
        check(len(pairs) <= MAX_ANCHORS, "Ks 文件过大 / Too many pairs.")
    check(pairs, "Ks 表无基因对 / No pairs.")
    return pairs, repeats


def collinear(data, pairs, is_self, gff1, gff2, gene_pool=None):
    index1 = index2 = None
    head = None
    anchors = []
    matched = False
    # The pool shares identical string storage, never biological identities.
    # One pool per import. No global cache of user data.
    names = gene_pool if gene_pool is not None else {}
    left, right, swapped, conflicting = set(), set(), set(), set()
    cross = bool(pairs) and not is_self

    def finish():
        name, n, c1, c2, p = head
        check(n == len(anchors), f"Block {name} 与 N 不一致 / Anchor count differs from N.")
        vals = [a.ks for a in anchors if a.ks is not None]
        return Block(
            name,
            c1,
            c2,
            anchors[0].x,
            anchors[-1].x,
            anchors[0].y,
            anchors[-1].y,
            n,
            p,
            anchors,
            median(vals) if vals else None,
        )

    for i, s in enumerate(io.StringIO(text(data)), 1):
        s = s.strip()
        if not s:
            continue
        if s.startswith("#"):
            if not ALIGN_START.match(s):
                continue
            if head:
                yield finish()
            m = ALIGN.search(s)
            check(m, f"Alignment L{i} 标头有误 / Bad alignment header.")
            p = re.search(r"\bpvalue=(\S+)", s, re.I)
            head = (
                label(m[1]),
                integer(m[2], f"N L{i}", 1, MAX_ANCHORS),
                chrom(m[3]),
                chrom(m[4]),
                number(p[1], f"pvalue L{i}", 0, 1) if p else None,
            )
            anchors = []
            continue
        if not head:
            raise ValueError(f"L{i} 缺少 Alignment 标头 / Missing alignment header.")
        if s[0].isdecimal() and MCSCAN_ROW.match(s):
            if index1 is None:
                check(gff1 and (gff2 or is_self), "MCScanX 需要两侧坐标文件 / Supply MCScanX coordinates.")
                index1 = gene_ranks(gff1)
                index2 = gene_ranks(gff2) if gff2 else index1
            r = s.split(":", 1)[1].split()
            check(len(r) >= 2 and r[0] in index1 and r[1] in index2, f"MCScanX L{i} 找不到基因 / Unknown gene.")
            g1, g2 = r[:2]
            ca, x = index1[g1]
            cb, y = index2[g2]
            check((ca, cb) == head[2:4], f"MCScanX L{i} 染色体不符 / Chromosome mismatch.")
        else:
            r = s.split()
            if len(r) < 4:
                raise ValueError(f"WGDI L{i} 需要 ID 与基因序号 / Malformed anchor.")
            g1, g2 = names.get(r[0]), names.get(r[2])
            if len(names) > MAX_ANCHORS:
                names.clear()
            if g1 is None:
                names[r[0]] = g1 = label(r[0], 200)
            if g2 is None:
                names[r[2]] = g2 = label(r[2], 200)
            ctx = f"WGDI L{i}"
            x, y = integer(r[1], ctx, 1), integer(r[3], ctx, 1)
        k = (g2, g1) if is_self and g2 < g1 else (g1, g2)
        if cross:
            left.add(g1)
            right.add(g2)
            rev = g2, g1
            if rev in pairs:
                if k not in pairs:
                    swapped.add(k)
                    k = rev
                elif pairs[k] != pairs[rev]:
                    conflicting.add(k)
        if not matched and k in pairs:
            matched = True
        anchors.append(Anchor(x, y, pairs.get(k), g1, g2))
        if len(anchors) > head[1]:
            raise ValueError(f"Block {head[0]} 锚点过多 / Too many anchors.")
    if head:
        yield finish()
    check(not pairs or matched, "Ks 与共线性表无交集，请核对 ID / No Ks pairs matched.")
    # Some Ks files swap columns. Never use B:y→A:x to fill A:y→B:x
    # when both names occur on both sides of the comparison.
    if swapped or conflicting:
        shared = left & right
        check(
            not any(g in shared and h in shared for g, h in swapped),
            "跨物种 ID 重名，反向 Ks 无法唯一归属 / Ambiguous reverse Ks. Add species prefixes to both files.",
        )
        check(
            all(g in shared and h in shared for g, h in conflicting),
            "正反向 Ks 记录冲突 / Conflicting reverse Ks. Check pair directions and IDs.",
        )


def blockinfo(data):
    rows = csv.DictReader(io.StringIO(text(data).lstrip()), skipinitialspace=True)
    required = {"id", "chr1", "chr2", "start1", "end1", "start2", "end2", "length"}
    cols = rows.fieldnames or []
    check(
        len(set(cols)) == len(cols) and required <= set(cols),
        "需要 WGDI blockinfo CSV 或 .collinearity / Expected blockinfo.csv or .collinearity.",
    )
    for line, row in enumerate(rows, 2):
        ctx = f"blockinfo L{line}"
        check(None not in row and None not in row.values(), f"{ctx} 列数错误 / Check columns.")
        bid = label(row["id"])
        n = integer(row["length"], ctx, 1, MAX_ANCHORS)
        c1, c2 = chrom(row["chr1"]), chrom(row["chr2"])
        a, b, c, d = [integer(row[k], ctx, 1) for k in ("start1", "end1", "start2", "end2")]
        p = row.get("pvalue", "").strip()
        p = None if p.lower() in SENTINELS else number(p, ctx, 0, 1)
        report = ks_value(row.get("ks_median", ""), ctx)
        anchors = []
        u, v, scores = [row.get(k, "").strip() for k in ("block1", "block2", "ks")]
        if u or v:
            xs, ys = u.split("_"), v.split("_")
            ks = scores.split("_") if scores else [""] * n
            check(
                len(xs) == len(ys) == len(ks) == n,
                f"{ctx} block1、block2、ks 与 length 不符 / Check vector lengths.",
            )
            anchors = [
                Anchor(integer(x, ctx, 1), integer(y, ctx, 1), ks_value(z, ctx)) for x, y, z in zip(xs, ys, ks)
            ]
            check(
                (a, b, c, d) == (anchors[0].x, anchors[-1].x, anchors[0].y, anchors[-1].y),
                f"{ctx} 起止序号与锚点不一致 / Endpoints do not match anchors.",
            )
        elif scores:
            check(
                len(scores.split("_")) == n and report is not None,
                f"{ctx} 缺少位置向量 / Supply block1 and block2 for pairwise Ks.",
            )
        vals = [a.ks for a in anchors if a.ks is not None]
        computed = median(vals) if vals else None
        if scores and anchors:
            check(
                (report is None)
                or (computed is not None and math.isclose(report, computed, abs_tol=5e-5, rel_tol=1e-5)),
                f"{ctx} 报告的中位数与有效 Ks 不一致 / Inconsistent median Ks.",
            )
        yield Block(bid, c1, c2, a, b, c, d, n, p, anchors, computed if computed is not None else report, report)


def oriented_id(block, a):
    return (block.c1, a.x), (block.c2, a.y)


def segment_key(block):
    """Recognize reciprocal duplicates without merging distinct overlapping blocks."""
    if block.anchors:
        return tuple(sorted(tuple(sorted(oriented_id(block, a))) for a in block.anchors))
    return (
        block.reverse,
        *sorted(
            (
                (block.c1, min(block.a, block.b), max(block.a, block.b)),
                (block.c2, min(block.c, block.d), max(block.c, block.d)),
            )
        ),
    )


def signature(block):
    # Equal medians (even identical multisets of Ks values) do not imply equal anchor assignments.
    return sorted(
        (tuple(sorted(((block.c1, a.x, a.g1), (block.c2, a.y, a.g2)))), -1 if a.ks is None else a.ks)
        for a in block.anchors
    )


def verified_sample(data, pair, raw, ks, estimates):
    """Recompute the sample from all blocks. Keep the structural denominator intact."""
    from phytoflow.core.archive_data import digest, json_object

    from .worker import block_rank

    check(len(data) <= 8 * MIB, "Sample metadata exceeds 8 MiB.")
    meta = json_object(data)
    check(
        meta.get("schema") == "phytoflow.wgdi-sample/1"
        and meta.get("source") == digest(raw)
        and meta.get("ks_sha256") == digest(ks),
        "抽样文件与完整区块或 Ks 不匹配 / Check sample.json and both SHA-256 digests.",
    )
    left, right = meta.get("left"), meta.get("right")
    check(
        (left, right) in (("", ""), (pair.left, pair.right)),
        "抽样物种与方向不符 / Check sampled species and direction.",
    )
    count = meta.get("sampled")
    check(
        all(type(meta.get(k)) is int for k in ("sampled", "population", "pairs", "raw_alignments"))
        and 0 < count <= len(pair.blocks) == meta["population"],
        "Invalid sample size or population.",
    )

    def ids(b):
        return [tuple(sorted((a.g1, a.g2))) if pair.self_pair else (a.g1, a.g2) for a in b.anchors]

    ranked = {block_rank(left, right, ids(b)): b for b in pair.blocks}
    check(len(ranked) == len(pair.blocks), "Duplicate gene lists in sampled blocks.")
    chosen = {ranked[k].id: k for k in sorted(ranked)[:count]}
    check(chosen == meta.get("selected"), "抽样区块与稳定排序不符 / Sample does not match the stable hash order.")
    selected = [b for b in pair.blocks if b.id in chosen]
    targets = {tuple(sorted(g)) for b in selected for g in ids(b)}
    supplied = {tuple(sorted(g)) for g in estimates}
    check(
        len(targets) == meta["pairs"]
        and not any(g == h for g, h in targets)
        and len(supplied) == len(estimates)
        and supplied <= targets
        and sum(1 + len(b.reciprocals) for b in selected) == meta["raw_alignments"],
        "Ks 抽样基因对或双向区块有误 / Check sampled pairs and reciprocal blocks.",
    )
    if "extension" in meta:
        ex = meta["extension"]
        check(
            isinstance(ex, dict)
            and ex.get("schema") == "phytoflow.ks-extension/1"
            and ex.get("method") == pair.method
            and supplied == targets,
            "补算记录的列名或基因对不符 / Check Ks extension method and target pairs.",
        )
        selected_before_run = {k: v for k, v in meta.items() if k not in ("ks_sha256", "extension")}
        selection = (json.dumps(selected_before_run, indent=2, ensure_ascii=False, sort_keys=True) + "\n").encode()
        size = ex.get("batch_size")
        check(
            ex.get("selection") == digest(selection)
            and type(size) is int
            and size > 0
            and ex.get("batches") == math.ceil(len(targets) / size),
            "Invalid Ks extension selection or batches.",
        )
        files = meta.get("inputs")
        tools = ex.get("tools")
        check(
            isinstance(files, dict)
            and len(files) == 2 * len({left, right})
            and isinstance(tools, dict)
            and isinstance(tools.get("version"), str)
            and all(
                isinstance(k, str) and re.fullmatch("[0-9a-f]{64}", k)
                for k in [
                    ex.get("archive"),
                    ex.get("script"),
                    *files.values(),
                    *(tools.get(t) for t in ("wgdi", "mafft", "pal2nal.pl", "yn00")),
                ]
            ),
            "Incomplete Ks extension identifiers.",
        )
        n = sum(x is not None for x in estimates.values())
        brief = ex.get("statistics")
        check(
            isinstance(brief, dict)
            and brief.get("estimated_pairs") == n
            and n > 0
            and brief.get("collinear_pairs") == len(targets)
            and brief.get("unestimated_pairs") == len(targets) - n,
            "补算记录的有效数不符 / Incorrect Ks extension totals.",
        )
        pair.extension = dict(
            archive=ex["archive"],
            batches=ex["batches"],
            wgdi=label(tools["version"], 80),
            valid=n,
            targets=len(targets),
            ks_sha256=meta["ks_sha256"],
        )
    for b in pair.blocks:
        if b.id not in chosen and b.ks is not None:
            # A gene pair can appear in multiple blocks. Do not infer a second
            # block median from an incidental overlap with a sampled block.
            b.ks = None
            b.anchors = [Anchor(a.x, a.y, None, a.g1, a.g2) for a in b.anchors]
    # Keep the verified ranks, including the names used by older sampling kits.
    # They are independent of Ks, even when the current input is a subset.
    pair.block_order = chosen
    return frozenset(chosen)


class Comparison:
    def __init__(self, spec, get, gene_pool=None):
        self.name, self.left, self.right = label(spec.name), taxon(spec.left), taxon(spec.right)
        self.self_pair = self.left == self.right
        self.method = spec.method
        self.warnings = []
        self.blocks = []
        self.duplicates = 0
        self.pairs = {}
        self.dual_ks = False
        raw = get(spec.blocks)
        pair_file = get(spec.ks)
        self.sampled = None
        self.block_order = None
        self.extension = None
        self.subset = False
        check(
            not spec.ks_sample or (raw and pair_file),
            "抽样需完整共线性与 Ks / Supply full collinearity and the sampled Ks table.",
        )
        check(raw or pair_file, f"{self.name} 需要区块或 Ks / Supply blocks or Ks.")
        self.lengths_bp = [{}, {}]
        self.lens = [lens(get(spec.lens1), self.lengths_bp[0]), lens(get(spec.lens2), self.lengths_bp[1])]
        self.declared = tuple(bool(x) for x in self.lens)
        if self.self_pair:
            if all(self.lens):
                check(
                    self.lens[0] == self.lens[1] and self.lengths_bp[0] == self.lengths_bp[1],
                    "自比对 lens 不一致 / Conflicting self lens.",
                )
            base = self.lens[0] or self.lens[1]
            self.lens = [base, base]
        is_csv = bool(
            raw and b"," in raw[:2048].lstrip().split(b"\n")[0] and not raw[:2048].lstrip().startswith(b"#")
        )
        if is_csv:
            check(
                not pair_file,
                "BlockInfo 已含 Ks。若需换列，请用 collinearity + Ks / Do not attach Ks to blockinfo.",
            )
            self.method = "blockinfo"
            self.source = "BlockInfo"
            stream = blockinfo(raw)
        else:
            self.source = "collinearity" if raw else "Ks"
            columns = set()
            pairs, self.duplicates = pair_values(
                pair_file, spec.method, self.self_pair, self.warnings, columns=columns
            )
            if not raw:
                self.pairs = pairs
                return
            self.dual_ks = spec.method in ("ks_NG86", "ks_YN00") and {"ks_NG86", "ks_YN00"} <= columns
            if b"## Alignment" in raw[:65536]:
                self.source = "MCScanX"
            stream = collinear(raw, pairs, self.self_pair, get(spec.gff1), get(spec.gff2), gene_pool)
        names, observed, previous = set(), [{}, {}], {}
        total = 0
        try:
            for b in stream:
                total += b.n
                check(
                    total <= MAX_ANCHORS and len(names) < MAX_BLOCKS, "区块或锚点超限 / Too many blocks or anchors."
                )
                check(b.id not in names, f"重复区块 ID / Duplicate block: {b.id}")
                names.add(b.id)
                for j, (chromosome, end) in enumerate(
                    (
                        (b.c1, max([b.a, b.b] + [a.x for a in b.anchors])),
                        (b.c2, max([b.c, b.d] + [a.y for a in b.anchors])),
                    )
                ):
                    if self.lens[j]:
                        check(
                            end <= self.lens[j].get(chromosome, 0),
                            f"{self.name} {chromosome}:{end} 超出 lens / Coordinate exceeds gene count.",
                        )
                    observed[j][chromosome] = max(observed[j].get(chromosome, 0), end)
                if self.self_pair:
                    # A rank mapped to itself provides no evidence for duplicated
                    # loci. Keep the structural row, but never count its Ks. A
                    # summary-only median cannot be repaired without pair values.
                    if b.c1 == b.c2 and any(a.x == a.y for a in b.anchors):
                        if "self_diagonal" not in self.warnings:
                            self.warnings.append("self_diagonal")
                        b.anchors = [Anchor(a.x, a.y, None, a.g1, a.g2) if a.x == a.y else a for a in b.anchors]
                        retained = [a.ks for a in b.anchors if a.ks is not None]
                        b.ks = median(retained) if retained else None
                    identity = segment_key(b)
                    if identity in previous:
                        other = previous[identity]
                        check(
                            b.ks == other.ks and b.n == other.n and signature(b) == signature(other),
                            f"{b.id} 镜像区块的基因或 Ks 冲突 / Conflicting reciprocal Ks or gene IDs.",
                        )
                        other.reciprocals.append((b.id, b.p))
                        if b.p != other.p and "mirror_p" not in self.warnings:
                            self.warnings.append("mirror_p")
                        self.duplicates += 1
                        continue
                    previous[identity] = b
                self.blocks.append(b)
        except csv.Error as e:
            raise ValueError("WGDI CSV 格式或列长异常 / Invalid blockinfo CSV.") from e
        check(self.blocks, f"{self.name} 无区块 / No blocks found.")
        if spec.ks_sample:
            check(self.source == "collinearity", "Only native WGDI blocks support sample.json.")
            self.sampled = verified_sample(get(spec.ks_sample), self, raw, pair_file, pairs)
            self.subset = len(self.sampled) < len(self.blocks)
            if self.subset:
                self.warnings.append("ks_sampled")
        if any(not b.anchors for b in self.blocks):
            self.warnings.append("interval_only")
        if self.self_pair:
            both = {
                c: max(observed[0].get(c, 0), observed[1].get(c, 0))
                for c in dict.fromkeys([*observed[0], *observed[1]])
            }
            observed = [both, both]
        if not all(self.lens):
            self.warnings.append("inferred_extent")
            self.lens = [given or found for given, found in zip(self.lens, observed)]
        check(max(map(len, self.lens)) <= MAX_CHR, f"超出染色体上限 / Max {MAX_CHR} chromosomes.")
