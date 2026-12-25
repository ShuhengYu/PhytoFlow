"""B4.2: explicit homolog links, forward working copies and independently checked alignment coverage."""
from __future__ import annotations

from collections import Counter
from contextlib import ExitStack, contextmanager
import gzip
import hashlib
from pathlib import Path
import re
import shutil
import struct
import tempfile

if __package__:
    from . import syri_pair_events as events
    from . import pan_prep_models as models
    from .pan_prep_io import (MiB, PAIRS, Genome, Issue, database, is_gzip, number, pair_record, require,
                              rows, table)
    from .tools import hash_file, need, save
else:
    import syri_pair_events as events
    import pan_prep_models as models
    from pan_prep_io import (MiB, PAIRS, Genome, Issue, database, is_gzip, number, pair_record, require,
                             rows, table)
    from tools import hash_file, need, save

TABLES = dict(pairs="pairs.tsv", blocks="blocks.tsv", events="event_map.tsv", unmapped="unmapped.tsv",
              excluded="excluded.tsv")
OUTPUTS = {*TABLES.values(), "sequence_map.tsv", "variants.bed", "variants.vcf", "summary.json",
           "raw/syri.out", "raw/syri.vcf", "raw/syri.log"}
MAP_FIELDS = "side pair_id original_name short_name length orientation sha256 work_sha256 unknown".split()
UNMAPPED = "source side seqid start0 end0 bp".split()
SIDES = ("ref", "qry")
CIGAR = re.compile(r"([1-9][0-9]{0,9})([MIDNSHP=X])")


def original(interval, length, reverse):
    a, b = interval
    need(0 <= a <= b <= length, "Bad working coordinates")
    return (length-b, length-a) if reverse else (a, b)


def strand(direction, reverse):
    need(direction in ("+", "-"), "Bad strand")
    return ("-" if direction == "+" else "+") if reverse else direction


def pairings(path, genomes):
    require(not is_gzip(path) and path.stat().st_size <= 48*MiB, "pair_table",
            "Use uncompressed UTF-8 pairs.tsv / 请提供未压缩配对表", role="pairs")
    seen = {s: set() for s in (*SIDES, "pair_id")}
    report = dict(missing={}, extra={}, repeated=[], wrong_length=[], ratios=[], invalid_orientation=[])
    errors, checked = [], []
    for i, row in enumerate(rows(path, PAIRS), 2):
        if row["orientation"] not in ("+", "-"):
            report["invalid_orientation"].append(i)
            errors.append("orientation")
        try:
            pair_record(dict(row, orientation="+"))
        except ValueError as exc:
            raise Issue("pair_fields", "Check lengths and sequence names / 核对序列名与整数长度",
                        role="pairs", row=i) from exc
        if i > 33:
            raise Issue("pair_count", "At most 32 pairs / 最多 32 对，请转离线评估", role="pairs")
        for side in (*SIDES, "pair_id"):
            name = row[side + "_seqid" if side in SIDES else side]
            if name.casefold() in seen[side]:
                report["repeated"].append(dict(row=i, field=side, name=name))
                errors.append("duplicate")
            seen[side].add(name.casefold())
            if side in SIDES:
                actual = genomes[side].sequences.get(name)
                bp = row[side + "_bp"] = number(row[side + "_bp"], 1)
                if actual and actual["length"] != bp:
                    report["wrong_length"].append(dict(row=i, side=side, name=name, expected=actual["length"], bp=bp))
                    errors.append("length")
        ratio = min(row["ref_bp"], row["qry_bp"])/max(row["ref_bp"], row["qry_bp"])
        report["ratios"].append(dict(pair_id=row["pair_id"], orientation=row["orientation"], ratio=ratio))
        if ratio < .5:
            errors.append("ratio")
        checked.append(row)
    for side in SIDES:
        actual = genomes[side].sequences
        expected = {r[side+"_seqid"]: r[side+"_bp"] for r in checked}
        missing = sorted(actual.keys() - expected.keys())
        extra = sorted(expected.keys() - actual.keys())
        report["missing"][side] = [{"name": k, "bp": actual[k]["length"]} for k in missing]
        report["extra"][side] = [{"name": k, "bp": expected[k]} for k in extra]
        if missing or extra or not checked:
            errors.append("incomplete")
    require(not errors, "pairs", "Check one-to-one pairs, lengths, directions and ratio ≥ 0.5 / "
            "核对全量一对一配对、长度、方向和 0.5 比值下限", row=0, role="pairs", report=report)
    return {f"C{i:04d}": row for i, row in enumerate(sorted(checked, key=lambda r: r["pair_id"]), 1)}


class Pair:
    def __init__(self, paths, tmp, stack, check):
        self.genomes = {}
        self.files = {}
        for side in SIDES:
            genome = self.genomes[side] = Genome(paths[side], tmp/(side+".idx"), pair=True, check=check)
            self.files[side] = stack.enter_context(genome.index.open("rb"))
        self.data = pairings(paths["pairs"], self.genomes)
        self.stats = {s: self.genomes[s].stats for s in SIDES}
        self.check = check

    def reverse(self, side, short):
        return side == "qry" and self.data[short]["orientation"] == "-"

    def interval(self, side, short, start, end):
        return original((start, end), self.data[short][side+"_bp"], self.reverse(side, short))

    def name(self, side, short):
        return self.data[short][side+"_seqid"]

    def read(self, side, short, a, b, direction="+"):
        start, end = self.interval(side, short, a, b)
        return self.genomes[side].read(self.files[side], self.name(side, short), start, end,
                                       strand(direction, self.reverse(side, short)))

    def materialize(self, work, out):
        with table(out/"pairs.tsv", PAIRS) as write:
            for row in self.data.values():
                write(*(row[k] for k in PAIRS))
        with table(out/"sequence_map.tsv", MAP_FIELDS) as write:
            for side in SIDES:
                with (work/(side+".fa")).open("w", encoding="ascii", newline="\n") as f:
                    for short, row in self.data.items():
                        nom = self.name(side, short)
                        info = self.genomes[side].sequences[nom]
                        sha, length = hashlib.sha256(), info["length"]
                        f.write(">"+short+"\n")
                        for start in range(0, length, 1024*1000):
                            self.check()
                            data = self.read(side, short, start, min(length, start+1024*1000))
                            sha.update(data.encode("ascii"))
                            f.writelines(data[i:i+100]+"\n" for i in range(0, len(data), 100))
                        write(side, row["pair_id"], nom, short, length, "-" if self.reverse(side, short) else "+",
                              info["sha256"], sha.hexdigest(), info["unknown"])


@contextmanager
def open_pair(paths, directory, check=lambda: None):
    with tempfile.TemporaryDirectory(dir=directory) as tmp, ExitStack() as stack:
        yield Pair(paths, Path(tmp), stack, check)


def inspect(paths, scratch, check=lambda: None):
    with open_pair(paths, scratch, check) as pair:
        expanded = sum(s["expanded"] for s in pair.stats.values()) + paths["pairs"].stat().st_size
        totals = dict(U=expanded, G=sum(s["bp"] for s in pair.stats.values()), P=0, N=0, F=0, E=1024)
        info = dict(sides=pair.stats, pairs=[dict(row, short_name=short,
                    ratio=min(row["ref_bp"], row["qry_bp"])/max(row["ref_bp"], row["qry_bp"]))
                    for short, row in pair.data.items()], annotations={})
        for side in SIDES:
            if side+"_gff3" in paths:
                with tempfile.TemporaryDirectory(dir=scratch) as tmp, database(Path(tmp)/"annotation") as db:
                    stats = models.scan(paths[side+"_gff3"], pair.genomes[side], db, check, annotation=True)
                    info["annotations"][side] = stats
        return totals, info


def cigar_intervals(cigar, start, ref_len, query_len, reverse):
    """Yield aligned =/X spans only. Both query clips count against the full query."""
    r, q, end, matched = start, 0, 0, False
    for match in CIGAR.finditer(cigar):
        length, op = int(match[1]), match[2]
        need(match.start() == end and op != "M", "Extended CIGAR required / 比对须用 = 和 X 区分匹配")
        end = match.end()
        if op in "=X":
            matched = True
            a, b = original((q, q+length), query_len, reverse)
            yield (r, r+length), (a, b)
        if op in "=XDN":
            r += length
        if op in "=XISH":
            q += length
        need(0 <= r <= ref_len and 0 <= q <= query_len, "CIGAR outside FASTA / 比对越界")
    need(end == len(cigar) and matched and q == query_len, "Truncated CIGAR or query length mismatch")


def _sam_records(path, check):
    """Genome-length query fields may be hundreds of megabytes. Retain just six SAM fields."""
    with path.open("rb") as stream:
        while data := stream.readline(MiB):
            check()
            if data.startswith(b"@"):
                need(data.endswith(b"\n"), "Oversized SAM header")
                yield data.rstrip().decode().split("\t")
                continue
            prefix = bytearray()
            columns = 0
            while True:
                columns += data.count(b"\t")
                if prefix.count(b"\t") < 6:
                    prefix.extend(data)
                    need(len(prefix) <= 32*MiB, "Oversized CIGAR")
                if data.endswith(b"\n"):
                    break
                data = stream.readline(MiB)
                need(data, "Truncated alignment record")
                check()
            need(columns >= 10, "Incomplete SAM row")
            yield [field.decode("ascii") for field in prefix.split(b"\t", 6)[:6]]


def _exact(f, size):
    need(0 <= size <= 32*MiB, "Bad alignment field size")
    data = f.read(size)
    need(len(data) == size, "Truncated BAM or BAI")
    return data


def _int(f):
    return struct.unpack("<i", _exact(f, 4))[0]


def verify_bam(bam, pair, expected_count):
    """Read the BGZF stream as concatenated gzip, validating each CRC and coordinate order."""
    names, count, last = list(pair.data), 0, (-1, -1)
    with gzip.open(bam, "rb") as f:
        need(_exact(f, 4) == b"BAM\1", "Missing BAM magic")
        header = _exact(f, _int(f))
        need(b"SO:coordinate" in header and _int(f) == len(names), "BAM not coordinate sorted")
        for name, row in pair.data.items():
            need(_exact(f, _int(f)) == name.encode()+b"\0" and _int(f) == row["ref_bp"],
                 "BAM sequence dictionary mismatch")
        while raw := f.read(4):
            pair.check()
            size = struct.unpack("<i", raw)[0]
            need(32 <= size <= 2**31-1, "Bad BAM record size")
            ref, pos, attrs, flags, length = struct.unpack("<iiIIi", _exact(f, 20))
            _exact(f, 12)
            width = attrs & 255
            query = _exact(f, width).rstrip(b"\x00").decode("ascii")
            need(query in pair.data and 0 <= length <= pair.data[query]["qry_bp"], "BAM query mismatch")
            if ref != -1:
                need(0 <= ref < len(names) and 0 <= pos < pair.data[names[ref]]["ref_bp"]
                     and last <= (ref, pos), "BAM order or coordinate mismatch")
                last = (ref, pos)
            else:
                need((flags >> 16) & 4, "BAM unplaced mapped record")
                last = (len(names), 0)
            remaining = size-32-width
            need(remaining >= (flags & 65535)*4 + (length+1)//2 + length, "BAM payload too short")
            while remaining:
                pair.check()
                remaining -= len(_exact(f, min(MiB, remaining)))
            count += 1
    need(count == expected_count, "SAM/BAM record count changed")
    with Path(str(bam)+".bai").open("rb") as idx:
        need(_exact(idx, 4) == b"BAI\1" and _int(idx) == len(names), "Mismatch between BAI and BAM")
        for _ in names:
            bins = _int(idx)
            need(0 < bins <= 37451, "No indexed alignments")
            for _ in range(bins):
                key, chunks = _int(idx), _int(idx)
                need(0 <= key <= 37450 and 0 < chunks <= 1000000, "Invalid BAI index entry")
                for i in range(chunks):
                    start, end = struct.unpack("<QQ", _exact(idx, 16))
                    if key != 37450 or i == 0:
                        need(start <= end and (end >> 16) <= bam.stat().st_size, "BAI offset outside BAM")
            _exact(idx, 8*_int(idx))
        need(len(idx.read(9)) in (0, 8), "Unexpected BAI trailer")


def parse_sam(path, pair, db):
    db.executescript("""
        CREATE TABLE span(src TEXT,side TEXT,name TEXT,a INTEGER,b INTEGER);
        CREATE TABLE aligned(ref TEXT,qry TEXT,a INTEGER,b INTEGER,c INTEGER,d INTEGER,rev INTEGER);
    """)
    stats = Counter(mapped=0, unmapped=0, supplementary=0, secondary=0, records=0)
    dictionary, supported, seen = {}, set(), set()
    for fields in _sam_records(path, pair.check):
        if fields[0].startswith("@"):
            if fields[0] == "@SQ":
                values = dict(f.split(":", 1) for f in fields[1:])
                need(values["SN"] not in dictionary, "Repeated SAM contig")
                dictionary[values["SN"]] = number(values["LN"], 1)
            continue
        query, flag, ref, pos, _, cigar = fields
        flag = number(flag, 0, 65535)
        need(query in pair.data, "Unknown query name")
        seen.add(query)
        stats["records"] += 1
        if flag & 4:
            stats["unmapped"] += 1
            continue
        need(ref in pair.data and ref in dictionary, "Unknown reference")
        need("M" not in cigar and cigar != "*", "Extended CIGAR required")
        if flag & 256:
            stats["secondary"] += 1
            continue
        reverse = bool(flag & 16)
        stats["mapped"] += 1
        stats["supplementary"] += bool(flag & 2048)
        if ref == query and not reverse:
            supported.add(ref)
        for r, q in cigar_intervals(cigar, number(pos, 1)-1, dictionary[ref], pair.data[query]["qry_bp"], reverse):
            db.execute("INSERT INTO aligned VALUES(?,?,?,?,?,?,?)", (ref, query, *r, *q, int(reverse)))
            for side, name, interval in (("ref", ref, r), ("qry", query, q)):
                db.execute("INSERT INTO span VALUES('aligned',?,?,?,?)", (side, name, *pair.interval(side, name, *interval)))
    need(list(dictionary.items()) == [(k, r["ref_bp"]) for k, r in pair.data.items()] and
         seen == supported == set(pair.data), "Missing same-pair alignment support / 配对或方向缺乏比对证据")
    db.executescript("CREATE INDEX ref_span ON aligned(ref,qry,a,b); CREATE INDEX qry_span ON aligned(qry,c,d)")
    return dict(stats)


def union(intervals):
    a = b = None
    for start, end in intervals:
        need(start < end and (a is None or start >= a), "Invalid interval order")
        if a is None or start > b:
            if a is not None:
                yield a, b
            a, b = start, end
        else:
            b = max(end, b)
    if a is not None:
        yield a, b


def coverage(out, pair, db):
    db.execute("CREATE INDEX ranges ON span(src, side, name, a,b)")
    result = {}
    with table(out/"unmapped.tsv", UNMAPPED) as write:
        for side in SIDES:
            bp, aligned, reported = pair.stats[side]["bp"], 0, 0
            for name, row in pair.data.items():
                orig, length = pair.name(side, name), row[side+"_bp"]
                end = 0
                for src in ("aligned", "syri"):
                    intervals = db.execute("SELECT a,b FROM span WHERE src=? AND side=? AND name=? ORDER BY a,b",
                                           (src, side, name))
                    for a, b in union(intervals):
                        if src == "aligned":
                            if end < a:
                                write("coverage_gap", side, orig, end, a, a-end)
                            aligned += b-a
                            end = b
                        else:
                            write("syri_notal", side, orig, a, b, b-a)
                            reported += b-a
                    if src == "aligned" and end < length:
                        write("coverage_gap", side, orig, end, length, length-end)
            result[side] = dict(bp=bp, aligned=aligned, unmapped=bp-aligned, unmapped_fraction=(bp-aligned)/bp,
                                syri_notal=reported, unknown=pair.stats[side]["unknown"])
    return result


def commands(threads):
    need(2 <= threads <= 8, "Expected at least two threads")
    m = str(threads-1)
    return [("minimap2", ["-ax", "asm5", "--eqx", "-t", m, "ref.fa", "qry.fa"]),
            ("samtools", ["sort", "-@", m, "-m", "256M", "-o", "align.bam", "align.sam"]),
            ("samtools", ["quickcheck", "align.bam"]),
            ("samtools", ["index", "-@", m, "align.bam"]),
            ("syri", ["-c", "align.bam", "-r", "ref.fa", "-q", "qry.fa", "-F", "B", "--nc", "1"])]


def execute(run, work, check):
    paths = {name.split(".")[0]: run.inputs/name for name in run.settings["inputs"]}
    with open_pair(paths, work, check) as pair, database(work/"ranges.sqlite") as db:
        pair.materialize(work, run.out)
        run.notify("align")
        chain = commands(run.threads)
        sam, bam = work/"align.sam", work/"align.bam"
        run.run(*chain[0], cwd=work, output=sam, expect=("align.sam",))
        stats = parse_sam(sam, pair, db)
        run.run(*chain[1], cwd=work, expect=("align.bam",))
        run.run(*chain[2], cwd=work, expect=("align.bam",))
        run.run(*chain[3], cwd=work, expect=("align.bam.bai",))
        verify_bam(bam, pair, stats["records"])
        run.stats["alignment"] = {p.name: dict(bytes=p.stat().st_size, sha256=hash_file(p))
                                  for p in (sam, bam, work/"align.bam.bai")}
        run.notify("call")
        raw = run.out/"raw"
        raw.mkdir()
        files = ("syri.out", "syri.vcf", "syri.log")
        run.run(*chain[4], cwd=work, expect=files)
        for name in files:
            shutil.copyfile(work/name, raw/name)
        run.notify("reconcile")
        summary = events.convert(raw, run.out, pair, db, run.settings["reference"]["assembly_id"])
        summary.update(coverage=coverage(run.out, pair, db), alignments=stats)
        save(run.out/"summary.json", summary)
