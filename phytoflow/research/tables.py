"""Shared contracts for the local research workspace. No user-supplied filesystem paths."""
from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import re
from zipfile import ZIP_DEFLATED, ZipFile

from pydantic import BaseModel, ConfigDict, Field

from phytoflow import __version__


class FitOrigin(BaseModel):
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False, strict=True)
    rule: str = Field(pattern="^(manual|first_eligible|exploratory_fallback)$")
    trait: str = Field(max_length=160)
    original_trait: str = Field(default="", max_length=160)
    power: int = Field(ge=1, le=30)
    policy: str = Field(default="strongest", pattern="^(coverage|strongest)$")
    passing: int = Field(ge=0)
    exported: int = Field(ge=0, le=50000)
    min_weight: float = Field(ge=0, le=1)


class PanOptions(BaseModel):
    """Explicit opt-in so older projects, binary datasets and two-sample studies retain their meaning."""
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False, strict=True)
    heaps: bool = False
    permutations: int = Field(default=80, ge=10, le=500)
    bootstrap: int = Field(default=200, ge=20, le=1000)
    seed: int = Field(default=731, ge=1, le=2_147_483_647)
    structure: bool = False
    distance: str = Field(default="jaccard", pattern="^(jaccard|bray_curtis)$")
    tree: str = Field(default="upgma", pattern="^(upgma|nj)$")
    top: int = Field(default=20, ge=1, le=100)
    features: str = ""
    terms: str = ""
    mapping: str = ""


class Inputs(BaseModel):
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False, strict=True)
    analysis: str = ""
    # The original RNA table endpoint accepts integer counts only. Historical
    # archives imply counts. Reject all explicitly supplied normalized units.
    unit: str = Field(default="", pattern="^(counts)?$")
    fit_origin: FitOrigin | None = None
    synthetic: bool = False
    public_case: str = Field(default="", max_length=32)
    primary: str = Field(min_length=1)
    secondary: str = ""
    exclude: str = ""
    subset: str = ""
    control: str = Field(default="", max_length=160)
    source: str = Field(default="reference", pattern="^(reference|denovo)$")
    matrix_type: str = Field(default="copies", pattern="^(copies|presence)$")
    pan_options: PanOptions | None = None
    soft: float = Field(default=0.95, gt=0.5, le=1)
    weight: float = Field(default=0.1, ge=0, le=1)
    hub: float = Field(default=0.8, ge=0, le=1)
    groups: str = Field(default="", max_length=500)
    module: str = Field(default="", max_length=160)
    alpha: float = Field(default=0.05, gt=0, le=1)
    effect: float = Field(default=1.0, ge=0, le=30)

    def public_source(self, kind):
        # A UI flag alone cannot attribute an arbitrary input table to an accession.
        if not self.public_case:
            return None
        from phytoflow import plant_studies

        check(plant_studies.tool_for(self.public_case) == kind and not self.synthetic and self.fit_origin is None,
              "Study mismatch / 案例类型或来源不符")
        return plant_studies.identify_tables(self.public_case, self.primary, self.secondary)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def label(s):
    check(s and len(s) <= 160 and not re.search(r"[\x00-\x1f\x7f]", s), f"Invalid ID / 标识符无效 {s[:40]!r}")
    return s


def number(s, field, lo=0, hi=10**12, *, integer=False):
    pattern = r"[0-9]+" if integer else r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?"
    check(len(s) <= 40 and re.fullmatch(pattern, s), f"{field} · Invalid value / 数值无效 {s[:36]!r}")
    x = int(s) if integer else float(s)
    check(math.isfinite(x) and lo <= x <= hi, f"{field} · Expected / 需要 {lo}–{hi}")
    return x


def table(text, required=(), *, allow_empty=False, max_rows=100_000, max_width=256, max_cells=2_000_000):
    stream = io.StringIO(text.lstrip("\ufeff").strip("\r\n"), newline="")
    sep = "\t" if "\t" in stream.readline() else ","
    stream.seek(0)
    reader = csv.reader(stream, delimiter=sep, strict=True)
    keys = [label(v.strip()) for v in next(reader, [])]
    check(0 < len(keys) <= max_width and len(set(keys)) == len(keys), "Invalid or duplicate columns / 列名无效或重复")
    check(set(required) <= set(keys), "Required columns / 需要列 " + ", ".join(required))

    def rows():
        n = 0
        for row in reader:
            if not row:
                continue
            n += 1
            check(n <= max_rows and n * len(keys) <= max_cells, "Table too large / 请按项目拆分大表")
            check(len(row) == len(keys), f"Column count / 列数不符 · {reader.line_num}")
            yield [v.strip() for v in row]
        check(allow_empty or n > 0, "No data rows / 空数据表")

    return keys, rows()


def records(text, keys, **opts):
    fields, rows = table(text, keys, **opts)
    for values in rows:
        yield dict(zip(fields, values))


def identifiers(text):
    values = [label(s.strip()) for s in text.splitlines() if s.strip()]
    check(len(set(values)) == len(values), "Duplicate selection / 选择项重复")
    return set(values)


def require_known(selection, available):
    unknown = selection.difference(available)
    check(not unknown, "Unknown IDs / 未找到 " + ", ".join(sorted(unknown)[:5]))


class Report:
    """Preview is bounded independently of the full, reproducible export."""

    def __init__(self, export=False):
        self.data = io.BytesIO()
        self.archive = ZipFile(self.data, "w", compression=ZIP_DEFLATED, compresslevel=2) if export else None
        self.size = 0

    def write(self, name, header, rows, sep="\t"):
        if not self.archive:
            return
        with self.archive.open(name, "w") as f:
            buf = io.StringIO()
            writer = csv.writer(buf, delimiter=sep, lineterminator="\n")
            for row in _with_header(header, rows):
                # Neutralise spreadsheet formulas without touching numeric fields.
                writer.writerow("'" + v if isinstance(v, str) and v.lstrip().startswith(("=", "+", "-", "@"))
                                else v for v in row)
                chunk = buf.getvalue().encode()
                self.size += len(chunk)
                check(self.size <= 96 * 1024**2, "Export exceeds 96 MiB / 请缩小输出规模")
                f.write(chunk)
                buf.seek(0)
                buf.truncate()

    def text_file(self, name, text):
        if self.archive:
            data = text.encode("utf-8")
            self.size += len(data)
            check(self.size <= 96 * 1024**2, "Export exceeds 96 MiB / 请缩小输出规模")
            self.archive.writestr(name, data)

    def finish(self, kind, inputs, preview):
        source = inputs.public_source(kind)
        if source:
            preview["study"] = source
        if not self.archive:
            return preview
        payload = inputs.model_dump_json().encode()
        meta = dict(version=__version__, analysis=kind, synthetic=inputs.synthetic, sha256=hashlib.sha256(payload).hexdigest(),
                    metrics=preview["metrics"], method=preview["method"],
                    selection=preview.get("selection", {}),
                    text_escape="Text fields beginning with = + - @ are prefixed with an apostrophe. "
                                "Original input is preserved in inputs.json.")
        if source:
            meta["study"] = source
        if inputs.pan_options is not None:
            options = inputs.pan_options
            extra = {"features", "terms", "mapping"}
            meta["pan_options"] = options.model_dump(exclude=extra)
            meta["input_sha256"] = {}
            for field in ("primary", "features", "terms", "mapping"):
                text = inputs.primary if field == "primary" else getattr(options, field)
                if text:
                    meta["input_sha256"][field] = hashlib.sha256(text.encode()).hexdigest()
                    if field != "primary":
                        self.text_file("inputs/" + field + ".tsv", text)
            meta["pan_methods"] = preview["plot"]["analyses"]["methods"]
            meta["study_scope"] = "The public study attribution, if present, covers the original matrix only."
        self.archive.writestr("manifest.json", json.dumps(meta, indent=2, ensure_ascii=False))
        self.archive.writestr("inputs.json", payload)
        for name in ("primary", "secondary", "subset", "exclude"):
            text = getattr(inputs, name)
            if text.strip():
                self.archive.writestr("inputs/" + name + ".txt", text.encode())
        self.archive.close()
        return self.data.getvalue()


def _with_header(header, rows):
    yield header
    yield from rows


def result(metrics, columns, rows, plot, method, **extra):
    return dict(metrics=metrics, columns=columns, rows=rows[:80], count=len(rows), plot=plot, method=method, **extra)
