"""Contracts shared by the CLI, local API and the analysis code."""

from __future__ import annotations

import csv
import gzip
import hashlib
import math
import re
from collections import Counter
from collections.abc import Callable, Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import BinaryIO

from pydantic import BaseModel, ConfigDict, Field, field_validator

MIB = 1024**2
MAX_WINDOWS = 600_000
MAX_SEQUENCES = 300_000
MAX_FEATURES = 5_000_000
MAX_EXPANDED = 64 * 1024 * MIB
MAX_TABLE_BYTES = 1536 * MIB
# Bytes on disk, before optional decompression. Roles determine the parser, never a path.
LIMITS = {
    "assembly": 32 * 1024 * MIB,
    "annotation": 4 * 1024 * MIB,
    "functions": 1024 * MIB,
    "repeats": 2048 * MIB,
    "centromeres": 8 * MIB,
    "depth": 4096 * MIB,
    "busco_genome": 2 * MIB,
    "busco_genes": 2 * MIB,
    "busco_genome_table": 32 * MIB,
    "busco_genes_table": 32 * MIB,
    "quast": 4 * MIB,
    "merqury": 8 * MIB,
    "lai": 32 * MIB,
    "agp": 512 * MIB,
    "assembly_stats": 32 * MIB,
    "sequence_report": 128 * MIB,
}


def require(ok, message: str) -> None:
    if not ok:
        raise ValueError(message)


def identifier(value: str) -> str:
    require(
        value not in ("", ".", "?")
        and len(value) <= 300
        and not re.search(r"[\x00-\x1f\x7f]", value),
        "Invalid ID / 标识符为空、过长或含控制字符",
    )
    return value


class Options(BaseModel):
    model_config = ConfigDict(
        extra="forbid", strict=True, allow_inf_nan=False, str_strip_whitespace=True
    )
    label: str = Field(default="Genome", min_length=1, max_length=100)
    source: str = Field(default="", max_length=1024)
    boundaries: bool = True
    window_bp: int = Field(default=100_000, ge=100, le=100_000_000)
    gap_min: int = Field(default=10, ge=1, le=1_000_000)
    expected_bp: int | None = Field(default=None, ge=1, le=10**12)
    motif: str = Field(default="TTTAGGG", pattern=r"^[AaCcGgTt]{2,24}$")
    end_bp: int = Field(default=50_000, ge=20, le=1_000_000)
    min_units: int = Field(default=5, ge=2, le=1000)

    @field_validator("label", "source")
    @classmethod
    def plain(cls, value):
        require(
            not re.search(r"[\x00-\x1f\x7f]", value), "Invalid text / 请使用单行文字"
        )
        return value

    @field_validator("motif")
    @classmethod
    def normalize(cls, value):
        return value.upper()


def check_roles(roles: set[str]) -> None:
    require(roles <= LIMITS.keys(), "Unrecognized file role / 未识别的文件类型")
    require(
        roles & {"assembly", "annotation"},
        "Provide FASTA, FAI or GFF3/GTF / 至少提供组装或注释",
    )
    require(
        "functions" not in roles or "annotation" in roles,
        "Functional coverage needs gene models / 功能覆盖率需要配套结构注释",
    )
    require(
        "assembly" in roles
        or not roles
        & {
            "depth",
            "centromeres",
            "repeats",
            "agp",
            "sequence_report",
            "assembly_stats",
        },
        "Interval tracks need FASTA or FAI lengths / 区间轨迹需要组装或索引长度",
    )


def ratio(a: float, b: float) -> float | None:
    return round(100 * a / b, 6) if b else None


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(4 * MIB), b""):
            digest.update(chunk)
    return digest.hexdigest()


def open_binary(path: Path):
    with path.open("rb") as f:
        compressed = f.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rb") if compressed else path.open("rb")


def safe_cell(value):
    """Neutralize spreadsheet formula prefixes while leaving numeric values numeric."""
    if (
        isinstance(value, str)
        and value.lstrip().startswith(("=", "+", "-", "@"))
        and value not in {"-", "+"}
    ):
        return "'" + value
    return value


@dataclass(slots=True)
class Window:
    start: int
    end: int
    gc: int | None = None
    called: int | None = None
    n: int | None = None
    lower: int | None = None
    genes: int = 0
    gene_bp: int = 0
    cds_bp: int = 0
    repeats: int = 0
    covered: int = 0
    depth_sum: float = 0.0
    positive: int = 0


@dataclass(slots=True)
class Sequence:
    name: str
    length: int = 0
    gc: int | None = None
    called: int | None = None
    n: int | None = None
    lower: int | None = None
    gaps: list = field(default_factory=list)
    short_ns: dict[int, int] = field(default_factory=dict)
    ends: list = field(default_factory=list)
    windows: list[Window] = field(default_factory=list)
    pieces: int | None = None
    centromeres: list = field(default_factory=list)
    offset: int = 0
    role_group: str = ""
    genes: int = 0
    transcripts: int = 0
    gene_bp: int = 0
    cds_bp: int = 0
    repeats: int = 0
    depth_counts: list = field(default_factory=lambda: [0] * 4)


@dataclass
class Study:
    options: Options
    files: dict[str, Path]
    out: Path
    progress: Callable[[str, int], None] = field(default=lambda *args: None)
    seqs: dict[str, Sequence] = field(default_factory=dict)
    tables: dict = field(default_factory=dict)
    data: dict = field(default_factory=dict)
    issue_counts: Counter = field(default_factory=Counter)
    issues: list = field(default_factory=list)
    window_count: int = 0
    table_bytes: int = 0
    scratch: BinaryIO | None = None

    def issue(self, code: str, line: int = 0, detail: str = ""):
        self.issue_counts[code] += 1
        if self.issue_counts[code] <= 6 or len(self.issues) < 5000:
            self.issues.append((code, line or None, detail[:240]))

    def lines(self, role: str) -> Iterator[tuple[int, str]]:
        size = 0
        limit = min(MAX_EXPANDED, LIMITS[role] * 8)
        with open_binary(self.files[role]) as f:
            for i, raw in enumerate(iter(lambda: f.readline(4 * MIB + 1), b""), 1):
                size += len(raw)
                require(
                    len(raw) <= 4 * MIB and size <= limit and b"\0" not in raw,
                    f"{role} line {i} · Invalid or oversized input / 输入异常或超过限制",
                )
                if i % 25000 == 0:
                    self.progress(role, i)
                if i == 1:
                    raw = raw.removeprefix(b"\xef\xbb\xbf")
                line = raw.decode("utf-8").rstrip("\r\n")
                if line.strip():
                    yield i, line

    def table(self, name: str, columns: str, rows) -> None:
        """Stream TSVs to the scratch directory, retaining only bounded previews."""
        fields = columns.split()
        path = self.out / f"{name}.tsv"
        preview, count = [], 0
        with path.open("w", encoding="utf-8", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(fields)
            for count, row in enumerate(rows, 1):
                row = list(row)
                if len(row) != len(fields):
                    raise RuntimeError("Incorrect table shape: " + name)
                if count <= 12:
                    preview.append(row)
                writer.writerow(map(safe_cell, row))
                if count % 50000 == 0:
                    self.progress("export", count)
                    require(
                        f.tell() + self.table_bytes <= MAX_TABLE_BYTES,
                        "Report too large / 请拆分过大的数据集",
                    )
        self.table_bytes += path.stat().st_size
        require(
            self.table_bytes <= MAX_TABLE_BYTES, "Report too large / 请拆分过大的数据集"
        )
        self.tables[name] = {"columns": fields, "rows": count, "preview": preview}

    def new_window(self, seq, start, end, *values):
        self.window_count += 1
        require(
            self.window_count <= MAX_WINDOWS,
            "Too many windows / 超过 60 万窗口，请调大窗口长度",
        )
        seq.windows.append(Window(start, end, *values))

    def overlaps(self, seq: Sequence, start: int, end: int):
        step = self.options.window_bp
        for index in range(start // step, (end - 1) // step + 1):
            w = seq.windows[index]
            yield w, min(end, w.end) - max(start, w.start)


def merge(intervals):
    """Union, including book-ended intervals. All internal coordinates are half open."""
    start = end = None
    for left, right in sorted(intervals):
        if end is None or left > end:
            if end is not None:
                yield start, end
            start, end = left, right
        else:
            end = max(end, right)
    if end is not None:
        yield start, end


def aggregate(seq, intervals, study, attr: str) -> int:
    total = 0
    for start, end in merge(intervals):
        total += end - start
        if seq is not None:
            for w, span in study.overlaps(seq, start, end):
                setattr(w, attr, getattr(w, attr) + span)
    if seq is not None:
        setattr(seq, attr, total)
    return total


def finite(raw: str, high: float = 1e12) -> float:
    try:
        result = float(raw)
    except (ValueError, TypeError):
        raise ValueError("Expected a number / 需要数字") from None
    require(
        math.isfinite(result) and 0 <= result <= high,
        "Value out of range / 数值超出范围",
    )
    return result
