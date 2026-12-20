"""One forward pass over FASTA. Raw sequence data are never part of the report."""

from __future__ import annotations

import re
from collections import Counter
from statistics import median

from .model import (
    MAX_EXPANDED,
    MAX_FEATURES,
    MAX_SEQUENCES,
    MIB,
    Sequence,
    Study,
    identifier,
    open_binary,
    ratio,
    require,
)

INVALID = re.compile(b"[^ACGTRYSWKMBDHVNacgtryswkmbdhvn]")
NRUN = re.compile(b"N+")
AMBIGUOUS = re.compile(b"[^ACGT]+")
WHITESPACE = b" \r\n\t"


def continuity(lengths, expected=None):
    desc = sorted(lengths, reverse=True)
    total = sum(desc)
    nx, ng = [], []
    cumulative = 0
    for rank, length in enumerate(desc, 1):
        cumulative += length
        for points, span in ((nx, total), (ng, expected)):
            if span:
                while (
                    len(points) < 100 and cumulative * 100 >= (len(points) + 1) * span
                ):
                    points.append((length, rank))
    for points in (nx, ng):
        points.extend([(None, None)] * (100 - len(points)))
    return {
        "count": len(desc),
        "span_bp": total,
        "max_bp": desc[0] if desc else None,
        "min_bp": desc[-1] if desc else None,
        "median_bp": median(desc) if desc else None,
        "mean_bp": round(total / len(desc), 3) if desc else None,
        "auN_bp": round(sum(x * x for x in desc) / total, 3) if total else None,
        "ge100": sum(x >= 100 for x in desc),
        "ge2000": sum(x >= 2000 for x in desc),
        "ge1000000": sum(x >= 1_000_000 for x in desc),
        "N50": nx[49][0],
        "L50": nx[49][1],
        "N90": nx[89][0],
        "L90": nx[89][1],
        "NG50": ng[49][0],
        "LG50": ng[49][1],
        "NG90": ng[89][0],
        "LG90": ng[89][1],
        "Nx": nx,
        "NGx": ng,
    }


def ends(left: bytes, right: bytes, opts):
    """Longest exact tandem array in each non-overlapping terminal window."""
    motif = opts.motif.encode()
    reverse = motif.translate(bytes.maketrans(b"ACGT", b"TGCA"))[::-1]
    patterns = [
        re.compile(rb"(?:" + m + rb"){" + str(opts.min_units).encode() + rb",}")
        for m in dict.fromkeys((motif, reverse))
    ]
    for i, chunk in enumerate((left, right)):
        hits = (
            (m.end() - m.start(), -(len(chunk) - m.end() if i else m.start()), strand)
            for strand, pattern in enumerate(patterns)
            for m in pattern.finditer(chunk)
        )
        length, distance, strand = max(hits, default=(0, 0, 0))
        yield (
            len(chunk),
            length // len(motif),
            ("+" if not strand else "-") if length else None,
            -distance if length else None,
        )


class _Scan:
    def __init__(self, study: Study, name: str, counts: Counter):
        require(name not in study.seqs, f"Duplicate sequence / 序列名重复 {name}")
        require(
            len(study.seqs) < MAX_SEQUENCES, "Too many sequences / 超过 30 万条序列"
        )
        self.study = study
        self.opt = study.options
        self.counts = counts
        self.seq = Sequence(name, gc=0, called=0, n=0, lower=0)
        study.seqs[name] = self.seq
        if study.scratch is not None:
            self.seq.offset = study.scratch.tell()
        self.head = self.tail = self.remainder = b""
        self.cutoffs = sorted({1, 10, 100, self.opt.gap_min})
        self.pending = {}

    def close_gap(self, policy, stop, terminal=False):
        start = self.pending.pop(policy, None)
        if start is None:
            return
        size = stop - start
        for minimum in self.cutoffs:
            if size < minimum:
                break
            key = policy, minimum
            self.counts[key, "runs"] += 1
            self.counts[key, "bp"] += size
            if start == 0:
                self.counts[key, "leading"] += 1
            if terminal:
                self.counts[key, "trailing"] += 1
        if policy != "N":
            return
        if size < self.opt.gap_min:
            # Aggregate within the current piece, not per short run.
            origin = self.seq.gaps[-1][1] if self.seq.gaps else 0
            self.seq.short_ns[origin] = self.seq.short_ns.get(origin, 0) + size
            return
        self.counts["gap_count"] += 1
        require(
            self.counts["gap_count"] <= MAX_FEATURES,
            "Too many gaps / 缺口过多，请调高连续 N 阈值",
        )
        self.counts["gap_bp"] += size
        self.seq.gaps.append((start, stop))

    def scan_runs(self, upper, start, policy, pattern, present):
        # Carry runs across line, buffer and window boundaries. Only literal gaps at
        # the chosen threshold retain coordinates. Alternatives use fixed memory.
        if policy in self.pending and not pattern.match(upper, 0, 1):
            self.close_gap(policy, start)
        if present:
            for hit in pattern.finditer(upper):
                self.pending.setdefault(policy, start + hit.start())
                if hit.end() != len(upper):
                    self.close_gap(policy, start + hit.end())

    def window(self, part: bytes):
        seq = self.seq
        start = seq.length
        upper = part.upper()
        if self.study.scratch is not None:
            self.study.scratch.write(upper)
        gc = upper.count(b"C") + upper.count(b"G")
        called = gc + upper.count(b"A") + upper.count(b"T")
        lower = (
            part.count(b"a") + part.count(b"c") + part.count(b"g") + part.count(b"t")
        )
        ns = upper.count(b"N")
        seq.length += len(upper)
        seq.gc += gc
        seq.called += called
        seq.lower += lower
        seq.n += ns
        self.study.new_window(seq, start, seq.length, gc, called, ns, lower)
        self.scan_runs(upper, start, "N", NRUN, ns)
        self.scan_runs(upper, start, "non_ACGT", AMBIGUOUS, len(upper) - called)

    def feed(self, chunk: bytes):
        if not chunk:
            return
        require(
            not INVALID.search(chunk),
            f"Expected IUPAC DNA / 不是 IUPAC 核酸序列 · {self.seq.name}",
        )
        n = self.opt.end_bp
        if len(self.head) < n:
            self.head += chunk[: n - len(self.head)].upper()
        self.tail = (self.tail + chunk[-n:].upper())[-n:]
        block = self.remainder + chunk
        size = self.opt.window_bp
        stop = len(block) // size * size
        for offset in range(0, stop, size):
            self.window(block[offset : offset + size])
        self.remainder = block[stop:]

    def finish(self):
        if self.remainder:
            self.window(self.remainder)
        seq = self.seq
        require(seq.length, f"Empty sequence / 序列为空 {seq.name}")
        for policy in ("N", "non_ACGT"):
            self.close_gap(policy, seq.length, terminal=True)
        n = min(seq.length // 2, self.opt.end_bp)
        seq.ends = list(ends(self.head[:n], self.tail[-n:] if n else b"", self.opt))
        seq.pieces = sum(1 for _ in fragments(seq))


def fragments(seq):
    cursor = 0
    for start, end in seq.gaps:
        if start > cursor:
            yield cursor, start
        cursor = end
    if cursor < seq.length:
        yield cursor, seq.length


def _read_fai(study):
    for i, line in study.lines("assembly"):
        parts = line.split("\t")
        require(
            len(parts) >= 2
            and re.fullmatch(r"\d{1,12}", parts[1])
            and int(parts[1]) > 0,
            f"FASTA / FAI · invalid length / 索引长度无效 · {i}",
        )
        name, length = identifier(parts[0]), int(parts[1])
        require(name not in study.seqs, f"Duplicate sequence / 序列名重复 {name}")
        require(
            len(study.seqs) < MAX_SEQUENCES, "Too many sequences / 超过 30 万条序列"
        )
        seq = study.seqs[name] = Sequence(name, length)
        step = study.options.window_bp
        for start in range(0, length, step):
            study.new_window(seq, start, min(length, start + step))


def _read_fasta(study):
    scan = None
    counts = Counter()
    size = last = 0
    pending = bytearray()
    with open_binary(study.files["assembly"]) as f:
        for raw in iter(lambda: f.readline(MIB), b""):
            if not size:
                raw = raw.removeprefix(b"\xef\xbb\xbf")
            size += len(raw)
            require(size <= MAX_EXPANDED, "FASTA exceeds 64 GiB / FASTA 解压后过大")
            if size - last >= 8 * MIB:
                study.progress("assembly", size)
                last = size
            if raw.startswith(b">"):
                if scan is not None:
                    scan.feed(pending.translate(None, WHITESPACE))
                    scan.finish()
                    pending.clear()
                name = raw[1:].strip().split(None, 1)
                require(
                    name and len(raw) < MIB, "Invalid FASTA header / FASTA 标题无效"
                )
                scan = _Scan(study, identifier(name[0].decode("utf-8")), counts)
            elif scan is None:
                require(not raw.strip(), "Expected FASTA header / 需要 FASTA 标题")
            else:
                pending.extend(raw)
                if len(pending) >= 2 * MIB:
                    scan.feed(pending.translate(None, WHITESPACE))
                    pending.clear()
    require(scan is not None, "Empty FASTA / 序列文件为空")
    scan.feed(pending.translate(None, WHITESPACE))
    scan.finish()
    return counts


def split_sensitivity(counts, total, records, gap_min):
    """Count pieces without retaining arrays for each hypothetical splitting rule."""
    for cutoff in sorted({1, 10, 100, gap_min}):
        for policy in ("N", "non_ACGT"):
            key = policy, cutoff
            runs, bp, left, right = (
                counts[key, field] for field in ("runs", "bp", "leading", "trailing")
            )
            slots = records + runs
            # A record consisting of a single gap has two empty positions.
            yield (
                policy,
                cutoff,
                runs,
                bp,
                left,
                right,
                slots,
                slots - left - right,
                total - bp,
            )


def read_assembly(study: Study):
    with open_binary(study.files["assembly"]) as f:
        first = f.read(65536).removeprefix(b"\xef\xbb\xbf").lstrip()
    require(first, "Empty assembly / 组装文件为空")
    fasta = first.startswith(b">")
    counts = _read_fasta(study) if fasta else _read_fai(study)
    seqs = study.seqs.values()
    expected = study.options.expected_bp
    stats = {
        "format": "FASTA" if fasta else "FAI",
        "records": continuity((s.length for s in seqs), expected),
    }
    total = stats["records"]["span_bp"]
    if expected is not None:
        stats["expected_pct"] = ratio(total, expected)
        if total * 2 < expected:
            study.issue("NG50_unreached")
    if fasta:
        called, gc, ns, lower = (
            sum(getattr(s, key) for s in seqs) for key in ("called", "gc", "n", "lower")
        )
        stats.update(
            {
                "GC_pct": ratio(gc, called),
                "ACGT_bp": called,
                "N_bp": ns,
                "N_per_100kb": round(ns * 100000 / total, 4),
                "other_IUPAC_bp": total - called - ns,
                "lowercase_acgt_bp": lower,
                "gap_count": counts["gap_count"],
                "gap_bp": counts["gap_bp"],
                "gap_free_records": sum(not s.gaps for s in seqs),
                "terminal_hits": sum(bool(end[1]) for s in seqs for end in s.ends),
                "both_ends": sum(all(end[1] for end in s.ends) for s in seqs),
            }
        )
        stats["fragments"] = continuity(
            (end - start for s in seqs for start, end in fragments(s)), expected
        )
        no_ns = continuity(
            length
            for s in seqs
            for start, end in fragments(s)
            if (length := end - start - s.short_ns.get(start, 0)) > 0
        )
        stats["pieces_excluding_n"] = {
            k: no_ns[k] for k in ("count", "span_bp", "N50", "L50", "N90", "L90")
        }
        study.table(
            "split_sensitivity",
            "split_on minimum_bp runs removed_bp empty_left empty_right including_empty nonempty retained_bp",
            split_sensitivity(counts, total, len(seqs), study.options.gap_min),
        )
        if not stats["fragments"]["count"]:
            study.issue("no_fragments")
        if not called:
            study.issue("no_unambiguous_bases")
        study.table(
            "gaps",
            "sequence start_1 end_1 length_bp touches_end",
            (
                (s.name, start + 1, end, end - start, int(not start or end == s.length))
                for s in seqs
                for start, end in s.gaps
            ),
        )
        study.table(
            "fragments",
            "sequence part start_1 end_1 length_bp retained_N_bp length_excluding_N_bp",
            (
                (
                    s.name,
                    i,
                    start + 1,
                    end,
                    end - start,
                    s.short_ns.get(start, 0),
                    end - start - s.short_ns.get(start, 0),
                )
                for s in seqs
                for i, (start, end) in enumerate(fragments(s), 1)
            ),
        )
        study.table(
            "ends",
            "sequence side examined_bp max_tandem_units motif_strand distance_to_end_bp",
            (
                (s.name, side, *record)
                for s in seqs
                for side, record in zip(("left", "right"), s.ends)
            ),
        )
    fields = [k for k in stats["records"] if k not in ("Nx", "NGx")]
    series = [(k, stats[k]) for k in ("records", "fragments") if k in stats]
    study.table(
        "continuity",
        "basis " + " ".join(fields),
        ([k] + [v[key] for key in fields] for k, v in series),
    )
    study.table(
        "nx",
        "basis x Nx_bp Lx NGx_bp LGx",
        ((k, i + 1, *v["Nx"][i], *v["NGx"][i]) for k, v in series for i in range(100)),
    )
    study.data["assembly"] = stats
