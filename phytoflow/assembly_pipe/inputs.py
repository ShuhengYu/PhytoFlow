"""Bounded input validation. The same checks serve previews and staged file uploads."""
from __future__ import annotations

import gzip
import io
import re
import zlib
from collections import Counter
from contextlib import contextmanager
from pathlib import Path

from phytoflow.comparative.tools import need
from phytoflow.genome_qc.model import MAX_SEQUENCES

MIB = 1024**2
GIB = 1024 * MIB
MAX_TRANSFER = 16 * GIB  # Raw streams have a separate budget from the worker ZIP.
MAX_SESSION = 24 * GIB
MAX_READ_BYTES = 64 * GIB  # Bound decompression independently from the on-disk transfer.
MAX_EXPANDED = 10 * GIB
MAX_LINE = 4 * MIB
MAX_ASSEMBLY_BP = 500_000_000
ROLES = ("assembly", "reads", "reference", "annotation")
FILE_ID = re.compile(r"[a-f0-9]{32}")
DIGEST = re.compile(r"[a-f0-9]{64}")
DNA = re.compile(rb"[ACGTNRYKMSWBDHV]+", re.I)
SEQ_ID = re.compile(rb"[0-9A-Za-z_][0-9A-Za-z_.:|+-]{0,240}")
MANIFEST = ["role", "file_id", "bytes", "sha256"]


def file_kind(role, name):
    need(role in ROLES and 0 < len(name) <= 255 and name.strip() == name
         and not re.search(r"[/\\:*?\"<>|\x00-\x1f\x7f]", name),
         "Choose a file by name only / 仅接受不含路径的文件名")
    ext = Path(name.lower().removesuffix(".gz")).suffix
    if role == "annotation":
        need(ext in {".gff", ".gff3"}, "Supply a reference GFF3 / 需要参考 GFF3")
        return "gff"
    if role == "reads" and ext in {".fastq", ".fq"}:
        return "fastq"
    need(ext in {".fa", ".fna", ".fasta", ".fas"}, "Expected DNA FASTA / 需要 DNA FASTA")
    return "fasta"


def check_manifest(text):
    # All values are constrained tokens, so no quoting or multiline fields.
    need(len(text) <= 4096, "Oversized file manifest / 文件清单过长")
    rows = (line.removesuffix("\r").split("\t") for line in text.lstrip("\ufeff").removesuffix("\n").split("\n"))
    need(next(rows, None) == MANIFEST, "Expected columns / 需要列 " + ", ".join(MANIFEST))
    ids, digests, roles = set(), set(), Counter()
    for i, row in enumerate(rows, 2):
        err = f"Check the file manifest / 核对文件清单 L{i}"
        need(len(row) == 4 and len(ids) < 18, err)
        role, key, size, digest = row
        need(role in ROLES and FILE_ID.fullmatch(key) and key not in ids and
             re.fullmatch(r"[1-9][0-9]{0,10}", size) and int(size) <= MAX_TRANSFER and
             DIGEST.fullmatch(digest), err)
        need(role == "reads" or not roles[role], err)
        need((role, digest) not in digests, "Duplicate input data / 输入数据重复")
        ids.add(key)
        digests.add((role, digest))
        roles[role] += 1
    need(0 < len(ids) and roles["reads"] <= 16 and bool(roles["reads"]) != bool(roles["assembly"])
         and roles["reference"] == roles["annotation"],
         "Choose reads or assembly. Pair reference and annotation / 读段与组装二选一，参考组装与注释成对提供")
    return len(ids), MANIFEST


def _lines(stream, limit):
    total, line = 0, 0
    while raw := stream.readline(MAX_LINE + 1):
        total += len(raw)
        line += 1
        need(len(raw) <= MAX_LINE and total <= limit, f"Input limit / 解压大小或行长超限 L{line}")
        yield line, raw.rstrip(b"\r\n")


def check_reads(stream, limit=MAX_READ_BYTES):
    """Four-line HiFi FASTQ. A quality string may itself begin with '@' or '+'."""
    records = bases = 0
    lines = iter(_lines(stream, limit))
    for pos, header in lines:
        err = f"Check four-line FASTQ / 核对四行格式 FASTQ L{pos}"
        need(re.fullmatch(rb"@[\x21-\x7e][\x20-\x7e]*", header) and len(header) <= 4096, err)
        try:
            (_, seq), (_, plus), (_, quality) = next(lines), next(lines), next(lines)
        except StopIteration as exc:
            raise ValueError(err) from exc
        need(DNA.fullmatch(seq) and plus in (b"+", b"+" + header[1:], b"+" + header[1:].split()[0])
             and len(quality) == len(seq) and re.fullmatch(rb"[\x21-\x7e]+", quality), err)
        records += 1
        bases += len(seq)
    need(records > 0, "Empty FASTQ / FASTQ 为空")
    return dict(records=records, bases=bases)


def _fasta_lines(stream, limit=MAX_EXPANDED):
    """Allow unwrapped chromosomes while rejecting a '>' inside a sequence line."""
    line, total, continued = 1, 0, False
    while raw := stream.readline(MAX_LINE):
        total += len(raw)
        need(total <= limit and not (continued and raw.startswith(b">")),
             f"Invalid FASTA or size limit / FASTA 格式异常或解压大小超限 L{line}")
        yield line, raw.rstrip(b"\r\n")
        continued = not raw.endswith(b"\n")
        if not continued:
            line += 1


def _fasta(stream, reads):
    lengths = {}
    name = None
    bases = records = size = 0
    for pos, raw in _fasta_lines(stream, MAX_READ_BYTES if reads else MAX_EXPANDED):
        if not raw:
            continue
        if raw.startswith(b">"):
            if name is not None:
                need(size, f"Empty FASTA record / FASTA 空序列 L{pos}")
                if not reads:
                    lengths[name] = size
            key = raw[1:].split(maxsplit=1)
            need(key and len(raw) <= 4096 and re.fullmatch(rb"[\x21-\x7e]{1,255}", key[0]),
                 f"Check FASTA identifier / 请检查 FASTA 标识 L{pos}")
            name = key[0].decode("ascii")
            records += 1
            if not reads:
                need(records <= MAX_SEQUENCES, "Over 300,000 sequences / 超过 30 万条组装序列")
                need(SEQ_ID.fullmatch(key[0]) and name not in lengths,
                     f"Invalid or duplicate assembly ID / 组装标识不合法或重复 L{pos}")
            size = 0
        else:
            need(name is not None and DNA.fullmatch(raw), f"Check DNA / 请检查 DNA 序列 L{pos}")
            bases += len(raw)
            size += len(raw)
    need(size > 0, "Empty FASTA record / FASTA 空序列")
    if not reads:
        lengths[name] = size
    return dict(records=records, bases=bases), lengths


def _gff(stream):
    spans, ids = {}, set()
    count = cds = missing_phase = 0
    for pos, raw in _lines(stream, 2 * GIB):
        need(not raw.startswith(b"##FASTA"), "Supply GFF3 without embedded FASTA / 请移除 GFF3 内嵌 FASTA")
        if not raw or raw.startswith(b"#"):
            continue
        err = f"Check GFF3 columns, coordinates and gene IDs / 核对 GFF3 列、坐标及基因 ID L{pos}"
        fields = raw.decode("utf-8").split("\t")
        need(len(fields) == 9 and SEQ_ID.fullmatch(fields[0].encode())
             and all(re.fullmatch(r"[1-9]\d{0,11}", s) for s in fields[3:5])
             and int(fields[3]) <= int(fields[4]) and fields[6] in "+-.?" and len(fields[6]) == 1
             and fields[7] in {"0", "1", "2", "."} and "\x00" not in fields[8], err)
        spans[fields[0]] = max(int(fields[4]), spans.get(fields[0], 0))
        if fields[2].lower() == "cds":
            cds += 1
            missing_phase += int(fields[7] == ".")
        if fields[2] == "gene":
            keys = re.findall(r"(?:^|;)ID=([^;]+)", fields[8])
            need(len(keys) == 1 and keys[0] not in ids and len(keys[0]) <= 300 and
                 not re.search(r"[\x00-\x20\x7f,]|\s", keys[0]), err)
            ids.add(keys[0])
        count += 1
        need(len(spans) <= MAX_SEQUENCES and count <= 5_000_000, "Too many GFF3 features / GFF3 记录超限")
    need(ids, "Liftoff requires GFF3 gene records with ID / 参考注释需包含带 ID 的 gene 行")
    return dict(records=count, genes=len(ids), cds=cds, missing_phase=missing_phase), spans


@contextmanager
def _open(path, compressed):
    with path.open("rb") as stream:
        is_gzip = stream.read(2) == b"\x1f\x8b"
        need(compressed == is_gzip, "Check .gz extension / 压缩格式与扩展名不符")
        stream.seek(0)
        try:
            if compressed:
                with gzip.GzipFile(fileobj=stream, mode="rb") as data:
                    yield data
            else:
                yield stream
        except (zlib.error, EOFError, gzip.BadGzipFile, UnicodeError) as exc:
            raise ValueError("Check gzip integrity and UTF-8 / 请检查 gzip 完整性与编码") from exc


def inspect_file(path, role, name):
    fmt = file_kind(role, name)
    with _open(path, name.lower().endswith(".gz")) as stream:
        if fmt == "fastq":
            return check_reads(stream), {}
        if fmt == "gff":
            return _gff(stream)
        return _fasta(stream, role == "reads")


def check_format(name, text):
    if name == "asm_files":
        return check_manifest(text)
    need(name == "asm_hifi_fastq", "Unknown input format")
    return check_reads(io.BytesIO(text.lstrip("\ufeff").encode()))["records"], []
