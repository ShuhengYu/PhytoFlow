"""Shared desktop/worker readers. Archive tables and upload manifests have different schemas."""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import re
import sqlite3
from contextlib import contextmanager
from pathlib import Path

if __package__:
    from .locus_io import clean
    from .sequences import NAME
    from .tools import need
else:
    from locus_io import clean
    from sequences import NAME
    from tools import need

MiB, GiB = 2**20, 2**30
MAX_LINE = 8 * MiB
HEX32 = re.compile(r"[a-f0-9]{32}")
HEX64 = re.compile(r"[a-f0-9]{64}")
SEQNAME = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]{0,79}")
RESERVED = re.compile(r"(?:CON|PRN|AUX|NUL|(?:COM|LPT)[1-9]|group_id|Orthogroup|Total)", re.I)
MATERIAL = "code accession species assembly_id annotation_id ploidy assembly_mode fasta_id gff3_id".split()
AUDIT = ("code record_no source_lines gene_id transcript_id seqid strand cds_bp protein_aa "
         "terminal_stop status reasons selected protein_id").split()
PAIRS = "pair_id ref_seqid qry_seqid ref_bp qry_bp orientation".split()
BLOCKS = "block_id ref_seqid ref_start0 ref_end0 qry_seqid qry_start0 qry_end0 strand block_type parent_id".split()
FORMATS = dict(pan_prep_materials=MATERIAL, pan_isoform_audit=AUDIT, pan_gene_counts=["group_id"],
               syri_pairs=PAIRS, syri_blocks=BLOCKS)
RC = bytes.maketrans(b"ACGTNRYKMSWBDHV", b"TGCANYRMKSWVHDB")


class Issue(ValueError):
    """Only application-authored messages may cross the API boundary."""

    def __init__(self, code, reason, *, role="", row=0, repair="Review input and recheck / 核对输入后复检",
                 report=None):
        super().__init__(reason)
        self.code, self.role, self.row, self.repair = code, role, row, repair
        self.report = report or {}

    def public(self, stage):
        return dict(code=self.code, stage=stage, role=self.role, row=self.row,
                    reason=str(self), repair=self.repair)


def require(ok, code, reason, **context):
    if not ok:
        raise Issue(code, reason, **context)


def canonical(obj):
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, allow_nan=False,
                      separators=(",", ":")).encode("utf-8")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def unique_json(data):
    def distinct(pairs):
        obj = dict(pairs)
        need(len(obj) == len(pairs), "Duplicate key / 禁止重复字段")
        return obj

    def invalid(_):
        raise ValueError("Non-finite JSON number")

    return json.loads(data, object_pairs_hook=distinct, parse_constant=invalid)


def number(s, lo=0, hi=2147483647):
    need(isinstance(s, str) and re.fullmatch(r"[0-9]{1,10}", s) and lo <= int(s) <= hi,
         "Integer out of range / 整数超出范围")
    return int(s)


def safe_code(value):
    need(isinstance(value, str) and NAME.fullmatch(value) and not RESERVED.fullmatch(value),
         "Invalid or reserved material code / 材料代码无效或为保留名")
    return clean(value)


def safe_name(value):
    need(isinstance(value, str) and SEQNAME.fullmatch(value),
         "Check sequence or assembly ID / 核对序列名或组装版本")
    return clean(value)


def validate_materials(materials):
    need(isinstance(materials, list) and 3 <= len(materials) <= 128,
         "Supply 3–128 materials / 需 3–128 份材料")
    codes, names, ids, uniform = set(), set(), set(), set()
    for i, row in enumerate(materials, 1):
        try:
            need(isinstance(row, dict) and row.keys() == set(MATERIAL), "Material fields")
            code = safe_code(row["code"]).casefold()
            for key in ("accession", "species", "assembly_id", "annotation_id"):
                need(isinstance(row[key], str), "Not text")
                clean(row[key])
            name = row["accession"].casefold()
            require(code not in codes and name not in names, "duplicate_material",
                    "Duplicate code or accession / 材料代码或名称重复", role="materials", row=i)
            codes.add(code)
            names.add(name)
            need(type(row["ploidy"]) is int and 1 <= row["ploidy"] <= 2147483647 and
                 row["assembly_mode"] in ("primary", "single_haplotype"), "Ploidy or assembly mode")
            uniform.add((row["species"], row["ploidy"], row["assembly_mode"]))
            for key in ("fasta_id", "gff3_id"):
                h = row[key]
                need(isinstance(h, str) and HEX32.fullmatch(h) and h not in ids, "Upload ID")
                ids.add(h)
        except Issue:
            raise
        except ValueError as exc:
            raise Issue("material", "Check material fields, unique names and files / 核对材料字段、重名与文件",
                        role="materials", row=i) from exc
    require(len(uniform) == 1, "mixed_materials",
            "Use one species, ploidy and assembly mode / 请按物种、倍性及组装表示方式分批", role="materials")
    return sorted(materials, key=lambda row: row["code"])


def pair_record(row):
    need(re.fullmatch(r"[A-Za-z0-9_-]{1,32}", row["pair_id"]), "Invalid pair ID / 配对编号无效")
    for side in ("ref", "qry"):
        safe_name(row[side + "_seqid"])
        number(row[side + "_bp"], 1)
    need(row["orientation"] in ("+", "-"), "Expected + or - / 方向须为正负号")


def audit_record(row):
    safe_code(row["code"])
    number(row["record_no"], 1)
    need(re.fullmatch(r"[1-9]\d*(?:-[1-9]\d*)?(?:,[1-9]\d*(?:-[1-9]\d*)?)*", row["source_lines"]),
         "Invalid audit line numbers / 来源行号无效")
    for key in ("gene_id", "transcript_id", "seqid"):
        if row[key] != "NA":
            clean(row[key])
    for key in ("cds_bp", "protein_aa"):
        if row[key] != "NA":
            number(row[key])
    status = row["status"]
    selected = status == "selected"
    reasons = row["reasons"].split(",")
    need(status in {"selected", "eligible_not_selected", "excluded"}
         and row["strand"] in {"+", "-", ".", "?", "NA"}
         and row["terminal_stop"] in {"TAA", "TAG", "TGA", "NA"}
         and row["selected"] == str(int(selected)) and len(set(reasons)) == len(reasons)
         and all(r == "NA" or re.fullmatch("[a-z][a-z0-9_]*", r) for r in reasons)
         and (re.fullmatch(r"G[0-9]{3}_[0-9]{6}", row["protein_id"]) if selected else
              row["protein_id"] == "NA"), "Inconsistent audit status / 审计状态不一致")
    if status == "excluded":
        need("NA" not in reasons, "Missing exclusion reason / 缺少排除原因")
    else:
        need(row["terminal_stop"] != "NA" and row["strand"] in "+-" and
             all(row[k] != "NA" for k in ("gene_id", "transcript_id", "seqid", "cds_bp", "protein_aa"))
             and number(row["cds_bp"]) == number(row["protein_aa"], 1, 100000) * 3 +
             (0 if "stop_separate" in reasons else 3), "Check translated lengths / 核对翻译长度")


def block_record(row):
    for k in ("block_id", "block_type", "parent_id"):
        if k != "parent_id" or row[k] != "NA":
            clean(row[k])
    need(row["strand"] in ("+", "-"), "Invalid block strand / 区块方向无效")
    for side in ("ref", "qry"):
        safe_name(row[side + "_seqid"])
        need(number(row[side + "_start0"]) < number(row[side + "_end0"]), "Empty block / 空区间")


def check_format(kind, text):
    """Small desktop format preview only. Job readers perform the cross-file checks."""
    need(kind in FORMATS and isinstance(text, str) and len(text.encode("utf-8")) <= 48*MiB, "Check B4 table")
    stream = io.StringIO(text.lstrip("\ufeff"))
    header = stream.readline().rstrip("\r\n").split("\t")
    if kind == "pan_gene_counts":
        codes = [safe_code(s).casefold() for s in header[1:]]
        need(header[0] == "group_id" and 1 <= len(codes) <= 128 and len(codes) == len(set(codes)),
             "Invalid matrix columns / 矩阵列无效")
    else:
        need(header == FORMATS[kind], "Check ordered columns / 核对字段与列序")
    seen, materials, n = set(), [], 0
    for n, line in enumerate(stream, 1):
        values = line.rstrip("\r\n").split("\t")
        need(n <= 200000 and len(values) == len(header) and all(values), "Check TSV row / 核对表格行")
        row = dict(zip(header, values))
        if kind == "pan_prep_materials":
            row["ploidy"] = number(row["ploidy"], 1)
            materials.append(row)
        elif kind == "pan_gene_counts":
            key = clean(values[0])
            for value in values[1:]:
                if value != "NA":
                    number(value)
            need(key not in seen, "Repeated group / 群编号重复")
            seen.add(key)
        elif kind == "pan_isoform_audit":
            audit_record(row)
            key = (row["code"], number(row["record_no"]))
            need(key not in seen, "Repeated audit key / 审计编号重复")
            seen.add(key)
        elif kind == "syri_pairs":
            pair_record(row)
            for col in PAIRS[:3]:
                key = (col, row[col].casefold())
                need(key not in seen, "Repeated pair or sequence / 重复配对或序列")
                seen.add(key)
            need(n <= 32, "At most 32 pairs / 最多 32 对")
        else:
            block_record(row)
            need(row["block_id"] not in seen, "Repeated block ID / 区块编号重复")
            seen.add(row["block_id"])
    need(n, "No data rows / 表格为空")
    if materials:
        validate_materials(materials)
    return n, header


def tsv_line(values):
    fields = [str(v) for v in values]
    need(all(v and not re.search(r"[\0\t\r\n]", v) for v in fields), "Unsafe TSV field")
    return "\t".join(fields) + "\n"


@contextmanager
def table(path, header):
    with path.open("w", encoding="utf-8", newline="\n") as f:
        f.write(tsv_line(header))
        yield lambda *values: f.write(tsv_line(values))


def rows(path, header=None):
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        fields = f.readline(MAX_LINE + 1).rstrip("\r\n").split("\t")
        need(fields and all(fields) and len(fields) == len(set(fields)) and
             (header is None or fields == header), "Unexpected TSV columns / 表头不符")
        while line := f.readline(32 * MiB + 1):
            values = line.rstrip("\r\n").split("\t")
            need(len(line) <= 32 * MiB and len(fields) == len(values), "Malformed TSV row / 列数不符")
            yield dict(zip(fields, values))


@contextmanager
def database(path):
    """Private rebuildable indexes, including temporary sort files. Never in a job archive."""
    db = sqlite3.connect(path)
    db.row_factory = sqlite3.Row
    try:
        db.executescript("PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF;"
                         "PRAGMA temp_store=FILE; PRAGMA cache_size=-8192;")
        yield db
    finally:
        db.close()


def is_gzip(path):
    with path.open("rb") as f:
        return f.read(2) == b"\x1f\x8b"


def checked_lines(path, limit, stats, check=lambda: None, *, fasta=False):
    """Count decompressed bytes independently of gzip metadata. Reading through EOF verifies the trailer."""
    opener = gzip.open if is_gzip(path) else open
    with opener(path, "rb") as f:
        total = 0
        continuation = False
        while raw := f.readline(MiB if fasta else MAX_LINE + 1):
            total += len(raw)
            require(len(raw) <= MAX_LINE and total <= limit, "expanded", "File or line too large / 文件或单行超限")
            if fasta:
                # Long unwrapped contigs stream normally. A chunk boundary never starts a new FASTA header.
                require(not continuation or not raw.startswith(b">"), "dna", "Unexpected FASTA header / 序列行内出现标识")
                if raw.startswith(b">"):
                    require(raw.endswith(b"\n") or len(raw) < MiB, "fasta_header", "FASTA header too long / 序列名过长")
                continuation = not raw.endswith(b"\n")
            if total // MiB != (total - len(raw)) // MiB:
                check()
            yield raw.decode("utf-8-sig" if total == len(raw) else "utf-8").rstrip("\r\n")
        stats["expanded"] = total


class Genome:
    """A single, seekable, normalized DNA file. No contig names are used as filenames."""

    def __init__(self, path, index, *, pair=False, check=lambda: None):
        self.index = Path(index)
        self.sequences, self.stats = {}, {}
        seen, sums = set(), set()
        name, info, sha = None, None, None

        def finish():
            if not info:
                return
            require(info["length"] and (not pair or info["unknown"] < info["length"]),
                    "empty_sequence", "Empty or wholly unknown sequence / 空序列或完全未知序列")
            info["sha256"] = sha.hexdigest()
            require(not pair or info["sha256"] not in sums, "duplicate_sequence", "Repeated DNA / 重复序列")
            sums.add(info["sha256"])

        with self.index.open("xb") as target:
            for i, line in enumerate(checked_lines(path, 10 * GiB, self.stats, check, fasta=True), 1):
                if not line:
                    continue
                if line.startswith(">"):
                    finish()
                    fields = line[1:].split(None, 1)
                    require(fields, "fasta_header", "Missing FASTA ID / 缺少序列名", row=i)
                    name = safe_name(fields[0]) if pair else clean(fields[0])
                    key = name.casefold() if pair else name
                    require(key not in seen and len(seen) < 500000, "duplicate_id",
                            "FASTA ID collision or too many contigs / 序列名重复或序列数超限", row=i)
                    seen.add(key)
                    self.sequences[name] = info = dict(offset=target.tell(), length=0, unknown=0)
                    sha = hashlib.sha256()
                    continue
                require(info and line.isascii() and re.fullmatch("[ACGTNRYKMSWBDHVacgtnrykmswbdhv]+", line),
                        "dna", "Expected DNA FASTA / 核对 DNA 序列", row=i)
                data = line.upper().encode("ascii")
                target.write(data)
                info["length"] += len(data)
                info["unknown"] += len(data.translate(None, b"ACGT"))
                sha.update(data)
                require(not pair or target.tell() <= 500000000, "pair_size",
                        "Over 500 million bp per assembly / 单侧超过 5 亿 bp，请离线评估")
            finish()
            require(self.sequences, "empty_fasta", "Empty FASTA / FASTA 为空")
            self.stats.update(bp=target.tell(), unknown=sum(s["unknown"] for s in self.sequences.values()))
        self.stats["normalized_sha256"] = digest(canonical(
            [(name, item["length"], item["sha256"]) for name, item in self.sequences.items()]))

    def read(self, f, name, start, end, strand="+"):
        info = self.sequences[name]
        need(0 <= start <= end <= info["length"] and strand in ("+", "-"), "Invalid sequence interval")
        f.seek(info["offset"] + start)
        data = f.read(end-start)
        need(len(data) == end-start, "Truncated sequence index")
        return (data.translate(RC)[::-1] if strand == "-" else data).decode("ascii")
