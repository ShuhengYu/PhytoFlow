"""BAM depth over verified target and reference intervals. Portable, data-only inputs."""
from __future__ import annotations

from collections import defaultdict
import gzip
import math
from pathlib import Path
import re
import struct
from tempfile import TemporaryDirectory

if __package__:
    from .locus_io import clean, lines
    from .sequences import table
    from .tools import hash_file, need, save
else:
    from locus_io import clean, lines
    from sequences import table
    from tools import hash_file, need, save


FIELDS = {
    "depth_bams": "accession assembly_id bam_id index_id source".split(),
    "depth_targets_bed": "chrom start end locus_id gene_id subgenome".split(),
    "depth_reference_bed": "chrom start end".split(),
}
DEPTH_COLUMNS = ("accession locus_id gene_id subgenome source mean_depth reference_depth "
                 "depth_ratio log2_ratio").split()
ID = r"[0-9a-f]{32}"
BINARY_LIMIT = 16 * 1024**3
TABLE_LIMIT = 12 * 1024**2
MAX_WINDOWS = 100000
EXCLUDE = 3844  # UNMAP, SECONDARY, QCFAIL, DUP, SUPPLEMENTARY
POLICIES = {
    "samtools": "bedcov -j, D/N excluded, overlapping mates counted separately",
    "bedtools": "coverage -hist -split on filtered BAM, D counted, N excluded, overlapping mates counted separately",
    "mosdepth": "region mean with D/N excluded and mate-overlap correction, precision 9",
}


def parse(kind, raw):
    """Accept exact TSV headers. BED may be headerless or have a #chrom heading."""
    fields = FIELDS[kind]
    need(0 < len(raw.encode("utf-8")) <= TABLE_LIMIT, "Supply a table up to 12 MiB / 请提供 12 MiB 以内的表")
    bam = kind == "depth_bams"
    result, seen, tokens, targets = [], set(), set(), {}
    header = False
    for i, line in enumerate(raw.lstrip("\ufeff").splitlines(), 1):
        if not line.strip() or line.startswith("#") and not line.startswith("#chrom\t"):
            continue
        cells = line.removeprefix("#").split("\t")
        if not result and not header and cells == fields:
            header = True
            continue
        need((not bam or header) and len(cells) == len(fields) and
             len(result) < (200 if bam else MAX_WINDOWS), f"Check {kind} columns or row limit / 核对字段与行数 L{i}")
        row = dict(zip(fields, cells))
        if bam:
            for k in ("accession", "assembly_id", "source"):
                clean(row[k])
            for k in ("bam_id", "index_id"):
                value = row[k]
                need(re.fullmatch(ID, value) and value not in tokens, f"Check file identifiers / 文件标识重复或无效 L{i}")
                tokens.add(value)
            key = row["accession"].casefold()
            need(not result or row["assembly_id"] == result[0]["assembly_id"],
                 "All BAMs must use one reference assembly / BAM 参考版本必须一致")
        else:
            clean(row["chrom"])
            need(re.fullmatch(r"[!-~]+", row["chrom"]) and
                 all(re.fullmatch(r"[0-9]{1,10}", row[k]) for k in ("start", "end")),
                 f"Expected BED columns / BED 须有序列名和整数坐标 L{i}")
            a, b = int(row["start"]), int(row["end"])
            need(0 <= a < b <= 2_147_483_647, f"BED needs 0 ≤ start < end / BED 坐标越界 L{i}")
            row.update(start=a, end=b)
            key = row["chrom"], a, b
            if kind == "depth_targets_bed":
                target = clean(row["locus_id"]), clean(row["gene_id"])
                identity = clean(row["subgenome"]), row["chrom"]
                need(targets.setdefault(target, identity) == identity,
                     f"Conflicting subgenome or contig / 同一目标的亚基因组或序列名冲突 L{i}")
                key += target
        need(key not in seen, f"Duplicate {kind} record / 记录重复 L{i}")
        seen.add(key)
        result.append(row)
    need(result, "No data rows / 没有可用记录")
    return fields, result


def _stream_int(f):
    b = f.read(4)
    need(len(b) == 4, "Truncated binary header / 二进制文件头不完整")
    return struct.unpack("<i", b)[0]


def bam_header(path):
    """Compare BAM reference order and lengths to the textual @SQ records before transfer."""
    error = "Check coordinate-sorted BAM header / 请核对坐标排序 BAM 的文件头"
    with path.open("rb") as f:
        need(f.read(4) == b"\x1f\x8b\x08\x04", error)
    with gzip.open(path, "rb") as f:
        need(f.read(4) == b"BAM\1", error)
        n = _stream_int(f)
        need(0 < n <= 32 * 1024**2, error)
        hd, sq = [], []
        for line in f.read(n).decode("utf-8").rstrip("\0").splitlines():
            if line.startswith("@HD\t"):
                hd.append(line.split("\t")[1:])
            if line.startswith("@SQ\t"):
                tags = dict(x.split(":", 1) for x in line.split("\t")[1:] if ":" in x)
                sq.append((tags.get("SN"), tags.get("LN"), tags.get("M5", "")))
        need(len(hd) == 1 and [x for x in hd[0] if x.startswith("SO:")] == ["SO:coordinate"], error)
        count = _stream_int(f)
        need(1 <= count == len(sq) <= 500000, error)
        lengths, digests = {}, {}
        for label, ln, checksum in sq:
            size = _stream_int(f)
            need(2 <= size <= 1024, error)
            name = f.read(size)
            length = _stream_int(f)
            need(name[-1:] == b"\0" and label == name[:-1].decode("ascii") and
                 re.fullmatch(r"[!-~]+", label) and label not in lengths and str(length) == ln and length > 0, error)
            lengths[label] = length
            if checksum:
                need(re.fullmatch(r"[0-9a-fA-F]{32}", checksum), error)
                digests[label] = checksum.casefold()
    return lengths, digests


def check_index(path, count, suffix):
    message = "Index format or sequence count does not match BAM / 索引格式或序列数与 BAM 不符"
    with path.open("rb") as f:
        magic = f.read(4)
    opener = gzip.open if magic.startswith(b"\x1f\x8b") else open
    with opener(path, "rb") as f:
        need(suffix in ("bai", "csi") and f.read(4) == suffix.upper().encode() + b"\1", message)
        if suffix == "csi":
            shift, depth, aux = (_stream_int(f) for _ in range(3))
            need(0 <= shift <= 31 and 0 <= depth <= 10 and 0 <= aux <= 2**20, message)
            f.read(aux)
        need(_stream_int(f) == count, message)


def _union(intervals):
    merged = []
    for chrom, a, b in sorted(intervals):
        if merged and merged[-1][0] == chrom and a < merged[-1][2]:
            merged[-1] = (chrom, merged[-1][1], max(merged[-1][2], b))
        else:
            merged.append((chrom, a, b))
    return merged


def regions(targets, baseline, lengths):
    grouped = defaultdict(list)
    reference = []
    for r in [*targets, *baseline]:
        c, a, b = r["chrom"], r["start"], r["end"]
        need(c in lengths and b <= lengths[c], f"BED outside BAM dictionary / BED 序列缺失或越界 {c}")
        if "gene_id" in r:
            grouped[(r["locus_id"], r["gene_id"], r["subgenome"])].append((c, a, b))
        else:
            reference.append((c, a, b))
    grouped[None] = reference
    windows, merged = {}, 0
    for key, intervals in grouped.items():
        union = _union(intervals)
        merged += len(intervals) - len(union)
        for chrom, start, end in union:
            # Bound coverage histograms and preserve low positive depths in region means.
            for left in range(start, end, 1_000_000):
                need(len(windows) < MAX_WINDOWS, "Too many BED windows / 请缩小区间集合")
                windows[f"R{len(windows)+1}"] = (chrom, left, min(end, left + 1_000_000), key)
    order = {chrom: i for i, chrom in enumerate(lengths)}
    ordered = sorted(windows.items(), key=lambda item: (order[item[1][0]], item[1][1], item[1][2]))
    last = {}
    for _, (chrom, a, b, key) in ordered:
        need(last.get((chrom, key is not None), -1) <= a,
             "Reference overlaps a target / 基线区间须独立于目标")
        token = chrom, key is None
        last[token] = max(b, last.get(token, -1))
    return dict(ordered), merged


def inspect(samples, targets_text, reference_text, files):
    """Run unchanged on the desktop and the worker. No binary command is started here."""
    _, records = parse("depth_bams", samples)
    _, targets = parse("depth_targets_bed", targets_text)
    _, refs = parse("depth_reference_bed", reference_text)
    need(len(records) == len(files), "BAM list differs from file selection / BAM 列表与所选文件不一致")
    first = None
    md5s = {}
    for bam, index, suffix in files:
        lengths, hashes = bam_header(bam)
        check_index(index, len(lengths), suffix)
        if first is None:
            first = lengths
        need(lengths == first and all(md5s.setdefault(k, val) == val for k, val in hashes.items()),
             "BAM reference dictionaries disagree / BAM 参考序列名、长度或摘要冲突")
    windows, merged = regions(targets, refs, first)
    need(len(windows) * len(records) <= 120000, "Limit accession × windows to 120,000 / 材料与区间组合超限")
    return records, windows, merged


def _check_window(cells, windows, n):
    need(len(cells) == n and cells[3] in windows, "Unexpected depth row / 读深记录或区间标识错误")
    chrom, a, b, _ = windows[cells[3]]
    need(cells[:3] == [chrom, str(a), str(b)], "Depth coordinates differ from BED / 读深坐标不符")
    return cells[3], b - a


def read_depths(path, windows, engine):
    """Return total aligned read bases, never breadth or count of overlapping reads."""
    counts, observed = {}, defaultdict(int)
    histogram = engine == "bedtools"
    for line in lines(path, max_bytes=128*1024**2):
        fields = line.split("\t")
        if histogram and fields[0] == "all" and len(fields) == 5:
            continue
        key, width = _check_window(fields, windows, 8 if histogram else 5)
        if histogram:
            level, bases, reported = map(int, fields[4:7])
            need(level >= 0 and 0 < bases <= width == reported, "Invalid bedtools histogram / 深度直方图错误")
            observed[key] += bases
            counts[key] = counts.get(key, 0) + level * bases
        else:
            need(key not in counts, "Duplicate depth record / 读深记录重复")
            if engine == "mosdepth":
                value = float(fields[-1])
                need(math.isfinite(value) and 0 <= value <= 2**31,
                     "Invalid mosdepth region mean / 读深均值无效")
                counts[key] = value * width
            else:
                total = int(fields[-1])
                need(0 <= total <= width * 2**31, "Invalid samtools bedcov sum / 覆盖碱基数无效")
                counts[key] = total
    need(counts.keys() == windows.keys() and (not histogram or all(
        observed[k] == region[2] - region[1] for k, region in windows.items())),
        "Incomplete depth report / 读深记录缺失，不能补零")
    return counts


def summarize(sample, windows, counts, engine):
    sums = defaultdict(list)
    lengths = defaultdict(int)
    for name, (_, a, b, group) in windows.items():
        sums[group].append(counts[name])
        lengths[group] += b - a
    reference = math.fsum(sums.pop(None)) / lengths[None]
    need(math.isfinite(reference) and reference > 0,
         "Non-positive reference depth / 参考深度必须为正值 " + sample["accession"])
    for (locus, gene, subgenome), parts in sums.items():
        mean = math.fsum(parts) / lengths[locus, gene, subgenome]
        ratio = mean / reference
        yield dict(accession=sample["accession"], locus_id=locus, gene_id=gene, subgenome=subgenome,
                   source=sample["source"] + " · " + engine, mean_depth=mean, reference_depth=reference,
                   depth_ratio=ratio, log2_ratio=math.log2(ratio) if ratio else "NA")


def input_pairs(inputs, samples):
    result = []
    for i in range(1, len(samples) + 1):
        bam = inputs / f"S{i:04d}.bam"
        indexes = [p for p in (bam.with_suffix(".bam.bai"), bam.with_suffix(".bam.csi")) if p.is_file()]
        need(bam.is_file() and len(indexes) == 1, "Expected one BAM and one index / 需要一一对应的 BAM 与索引")
        result.append((bam, indexes[0], indexes[0].suffix[1:]))
    return result


def _verify_index(rec, bam, index, suffix, folder, bed, windows):
    """Re-index to confirm sort order. If encodings differ, check coverage with both indexes."""
    rec.run("samtools", ["quickcheck", "-v", bam], cwd=folder)
    fresh = folder / ("verified." + suffix)
    rec.run("samtools", ["index", "-" + suffix[0], bam, fresh], cwd=folder, expect=[fresh.name])
    matches = hash_file(index) == hash_file(fresh)
    counts = None
    if not matches or rec.settings["depth_engine"] == "samtools":
        raw = rec.out / (bam.stem + ".bedcov.tsv")
        args = ["bedcov", "-j", "-G", EXCLUDE]
        rec.run("samtools", [*args, bed, bam], cwd=folder, output=raw, expect=[raw])
        counts = read_depths(raw, windows, "samtools")
        if not matches:
            checked = folder / "checked.tsv"
            rec.run("samtools", [*args, "-X", bed, bam, fresh], cwd=folder, output=checked, expect=[checked])
            need(read_depths(checked, windows, "samtools") == counts,
                 "Submitted index disagrees with re-indexed coverage / 索引与重新建索引后的深度不一致")
    return counts, ("same_index_sha256" if matches else "same_window_sums_with_rebuilt_index")


def _measure(rec, engine, bam, index, suffix, windows):
    lengths, _ = bam_header(bam)
    order = {chrom: i for i, chrom in enumerate(lengths)}
    ordered = sorted(windows.items(), key=lambda item: (order[item[1][0]], item[1][1], item[1][2]))
    bed = rec.out / (bam.stem + ".windows.bed")
    with bed.open("w", encoding="utf-8", newline="\n") as f:
        for key, (chrom, a, b, _) in ordered:
            f.write(f"{chrom}\t{a}\t{b}\t{key}\n")
    with TemporaryDirectory(dir=rec.root, prefix="measure-") as tmp:
        folder = Path(tmp)
        counts, check = _verify_index(rec, bam, index, suffix, folder, bed, windows)
        if engine == "bedtools":
            dictionary = folder / "order.txt"
            dictionary.write_text("".join(f"{c}\t{n}\n" for c, n in lengths.items()),
                                  encoding="utf-8", newline="\n")
            filtered = folder / "filtered.bam"
            rec.run("samtools", ["view", "-b", "-F", EXCLUDE, "-o", filtered, bam],
                    cwd=folder, expect=[filtered])
            raw = rec.out / (bam.stem + ".coverage.tsv")
            rec.run("bedtools", ["coverage", "-a", bed, "-b", filtered, "-split", "-hist",
                                 "-sorted", "-g", dictionary], cwd=folder, output=raw, expect=[raw])
            counts = read_depths(raw, windows, engine)
        elif engine == "mosdepth":
            rec.env["MOSDEPTH_PRECISION"] = "9"
            prefix = rec.out / bam.stem
            raw = prefix.with_suffix(".regions.bed.gz")
            rec.run("mosdepth", ["-n", "-t", rec.threads - 1, "-F", EXCLUDE, "--by", bed, prefix, bam],
                    cwd=folder, expect=[raw])
            counts = read_depths(raw, windows, engine)
        else:
            need(engine == "samtools" and counts is not None, "Invalid depth engine")
    return counts, check


def extract(rec):
    """Validate again on the execution host and create dosage-compatible tables."""
    run = rec.settings
    engine = run["depth_engine"]
    need(engine in POLICIES, "Unknown depth engine / 读深引擎无效")
    source = rec.inputs / "samples.tsv"
    sample_text = source.read_text(encoding="utf-8-sig")
    _, samples = parse("depth_bams", sample_text)
    files = input_pairs(rec.inputs, samples)
    samples, windows, merged = inspect(sample_text,
                                       (rec.inputs / "targets.bed").read_text(encoding="utf-8-sig"),
                                       (rec.inputs / "reference.bed").read_text(encoding="utf-8-sig"), files)
    rec.notify("depth_measurement")
    audit, rows, detail = [], [], []
    for sample, (bam, index, suffix) in zip(samples, files, strict=True):
        need(not rec.cancelled(), "Cancelled / 已取消")
        counts, check = _measure(rec, engine, bam, index, suffix, windows)
        rows.extend(summarize(sample, windows, counts, engine))
        audit.append(dict(accession=sample["accession"], assembly_id=sample["assembly_id"],
                          bam=bam.name, bam_sha256=run["inputs"][bam.name],
                          index=index.name, index_sha256=run["inputs"][index.name], index_check=check))
        for name, (chrom, a, b, key) in windows.items():
            locus, gene, subgenome = key or ("NA", "NA", "NA")
            detail.append(dict(accession=sample["accession"], window=name, role="target" if key else "reference",
                               chrom=chrom, start=a, end=b, locus_id=locus, gene_id=gene, subgenome=subgenome,
                               bp=b-a, depth_sum=counts[name], mean_depth=counts[name] / (b-a)))
    table(rec.out / "window_depths.tsv", detail)
    table(rec.out / "samples.tsv", audit)
    table(rec.out / "depth.tsv", rows, DEPTH_COLUMNS)
    rec.stats.update(depth_engine=engine, filter_flags=EXCLUDE, policy=POLICIES[engine],
                     assembly_id=samples[0]["assembly_id"], accessions=len(samples),
                     targets=len(rows) // len(samples), records=len(rows), merged_intervals=merged,
                     windows=len(windows), zero_mean=sum(r["mean_depth"] == 0 for r in rows),
                     coordinate_system="BED zero-based half-open",
                     guidance="Length-weighted means over interval unions. A measured zero has NA log2 ratio. "
                              "No inferred copy numbers. Raw BAMs and indexes are not included in this archive.")
    save(rec.out / "summary.json", rec.stats)
