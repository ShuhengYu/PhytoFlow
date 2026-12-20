"""Lossless, bounded imports for the gene evidence view.

Only the columns needed for comparing completed analyses are retained. No
coordinate matching, version stripping, case folding or p-value correction.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import re
import zipfile
import zlib
from dataclasses import dataclass

import numpy as np
import pandas as pd

from phytoflow.charts.io_parser import MAX_XLSX_UNCOMPRESSED_BYTES

MAX_FILE = 32 * 1024 * 1024
MAX_ROWS = 200_000
MAX_CELLS = 4_000_000
KINDS = ("fit", "family", "matrix")
GENE = ("gene_id", "geneid", "gene", "id", "locus", "locus_id", "gene id", "feature_id")
EFFECT = ("log2foldchange", "log2fc", "logfc", "log2_fold_change", "log2 fold change")
ADJUSTED = ("padj", "fdr", "adj.p.val", "adj_p_val", "qvalue", "q_value", "p.adjust", "adjusted_p_value")
NA = {"", "na", "nan", "n/a", ".", "null", "none"}
CONTROL = re.compile(r"[\x00-\x1f\x7f]")
NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?")


@dataclass(frozen=True)
class Source:
    kind: str
    name: str
    frame: pd.DataFrame
    sha256: str
    metadata: dict

    def describe(self):
        return {
            "kind": self.kind,
            "name": self.name,
            "sha256": self.sha256,
            "rows": len(self.frame),
            "columns": list(self.frame.columns),
            "sample_ids": list(self.frame.index[:2]),
            "metadata": self.metadata,
        }


def safe_name(name: str) -> str:
    return CONTROL.sub("", name.replace("\\", "/").split("/")[-1])[:160].strip() or "table.tsv"


def text_rows(raw: bytes, encoding: str, info: dict):
    # Some GB18030 text is also valid UTF-8. Never silently prefer a guessed
    # language over a specified encoding. Show decoded IDs before combining fits.
    codec = encoding
    if codec == "auto":
        codec = "utf-16" if raw.startswith((b"\xff\xfe", b"\xfe\xff")) else "utf-8-sig"
        try:
            text = raw.decode(codec)
        except UnicodeDecodeError:
            if codec == "utf-16" or raw.startswith(b"\xef\xbb\xbf"):
                raise
            codec = "gb18030"
            text = raw.decode(codec)
        if codec == "utf-8-sig" and not raw.startswith(b"\xef\xbb\xbf") and not text.isascii():
            try:
                if raw.decode("gb18030") != text:
                    info["ambiguous_encoding"] = True
            except UnicodeDecodeError:
                pass
    else:
        text = raw.decode(codec)
    info["encoding"] = {"utf-8-sig": "UTF-8", "gb18030": "GB18030", "utf-16": "UTF-16"}[codec]
    first = next((s for s in io.StringIO(text) if s.strip()), "")
    sep = "\t" if "\t" in first else ("," if "," in first else ";" if ";" in first else "\t")
    yield from csv.reader(io.StringIO(text, newline=""), delimiter=sep, strict=True)


def xlsx_rows(raw: bytes):
    import openpyxl

    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        if sum(i.file_size for i in z.infolist()) > MAX_XLSX_UNCOMPRESSED_BYTES:
            raise ValueError("工作簿解压后过大 / Workbook too large. Export a TSV.")
    book = openpyxl.load_workbook(io.BytesIO(raw), read_only=True, data_only=False, keep_links=False)
    try:
        if len(book.worksheets) != 1:
            raise ValueError("请将目标工作表另存为 TSV / Export a single worksheet as TSV.")
        ws = book.worksheets[0]
        if (ws.max_column or 0) > 128 or (ws.max_row or 0) > MAX_ROWS + 1:
            raise ValueError("工作表过大 / Worksheet exceeds row or column limit.")
        # Some writers under-report dimensions. Read actual cells and apply our own limits.
        ws.reset_dimensions()
        width = None
        for i, row in enumerate(ws.iter_rows(), 1):
            if i > MAX_ROWS + 1 or len(row) > 128:
                raise ValueError("工作表过大 / Worksheet exceeds row or column limit.")
            if any(c.data_type in ("f", "e") or c.is_date for c in row if c.value is not None):
                raise ValueError(
                    f"第 {i} 行含公式、日期或错误 / Row {i} contains a formula, date or error. Use text IDs and values."
                )
            values = [str(c.value) if c.value is not None else "" for c in row]
            while values and not values[-1].strip():
                values.pop()
            if values:
                if width is None:
                    width = len(values)
                yield values + [""] * (width - len(values))
    finally:
        book.close()


def _field(header, aliases, description, *, required=True):
    hits = [i for i, col in enumerate(header) if col.casefold() in aliases]
    if len(hits) > 1:
        raise ValueError(f"多个候选列 / Ambiguous {description}: " + ", ".join(header[i] for i in hits))
    if not hits and required:
        raise ValueError(f"缺少列 / Missing {description}. " + ", ".join(aliases[:4]))
    return hits[0] if hits else None


def _numbers(series, *, missing=False, probability=False, nonnegative=False):
    # Python float uses correct rounding even at an exactly specified cut-off.
    def read(x):
        if missing and x.casefold() in NA:
            return np.nan
        if not NUMBER.fullmatch(x):
            return np.inf
        return float(x)

    out = np.fromiter((read(x) for x in series), dtype=float, count=len(series))
    bad = np.isinf(out)
    if probability or nonnegative:
        bad |= out < 0
    if probability:
        bad |= out > 1
    if bad.any():
        g = series.index[bad.argmax()]
        target = "0–1" if probability else "≥ 0" if nonnegative else "finite"
        raise ValueError(f"数值无效 / Invalid {series.name} at {g} ({target}).")
    return out


def parse_source(
    kind: str, filename: str, raw: bytes, metadata: dict | None = None, *, encoding="auto"
) -> Source:
    if kind not in KINDS:
        raise ValueError("Unknown evidence table type.")
    if not raw or len(raw) > MAX_FILE:
        raise ValueError("文件为空或超过 32 MiB / Empty table or larger than 32 MiB.")
    if encoding not in ("auto", "utf-8-sig", "gb18030", "utf-16"):
        raise ValueError("Unsupported encoding.")
    name = safe_name(filename)
    checksum = hashlib.sha256(raw).hexdigest()
    info = dict(metadata or {})
    if kind == "matrix":
        unit = info.setdefault("unit", "unspecified")
        if unit not in ("TPM", "CPM", "unspecified"):
            raise ValueError("Select TPM, CPM or unspecified for a display matrix.")
    if raw.startswith(b"\x1f\x8b"):
        try:
            with gzip.GzipFile(fileobj=io.BytesIO(raw)) as stream:
                raw = stream.read(MAX_FILE + 1)
        except (OSError, EOFError, zlib.error) as exc:
            raise ValueError("无法读取 gzip / Invalid gzip table.") from exc
        if len(raw) > MAX_FILE:
            raise ValueError("解压后超过 32 MiB / Uncompressed table exceeds 32 MiB.")
    excel = raw.startswith(b"PK\x03\x04") or name.lower().endswith(".xlsx")
    if excel:
        info["encoding"] = "XLSX"
    rows = xlsx_rows(raw) if excel else text_rows(raw, encoding, info)
    try:
        df, mapping = _parse_rows(kind, rows)
    except (
        csv.Error,
        UnicodeError,
        zipfile.BadZipFile,
        KeyError,
        OverflowError,
        EOFError,
        zlib.error,
        RuntimeError,
        IndexError,
    ) as exc:
        raise ValueError("无法完整读取表格 / Check the encoding and export a simple UTF-8 TSV.") from exc
    finally:
        rows.close()
    info["fields"] = mapping
    return Source(kind, name, df, checksum, info)


def _parse_rows(kind, rows):
    first = next((v for v in rows if any(str(c).strip() for c in v)), [])
    header = [s.strip() for s in first]
    if not header or len(header) > 128:
        raise ValueError("缺少表头或列数超过 128 / Missing header or more than 128 columns.")
    bare = kind == "family" and len(header) == 1 and header[0].casefold() not in GENE
    if bare:
        header = ["gene_id"]
    if header[0] == "":
        header[0] = "gene_id"  # DESeq2 CSV with unlabelled row names.
    if any(not c or len(c) > 200 or CONTROL.search(c) for c in header) or len(
        {c.casefold() for c in header}
    ) != len(header):
        raise ValueError("请使用简短且不重复的列名 / Use unique nonempty column names.")
    gene = _field(header, GENE, "gene ID")
    selected = {"gene_id": gene}
    if kind == "fit":
        selected.update(
            log2FoldChange=_field(header, EFFECT, "log2 fold change"),
            padj=_field(header, ADJUSTED, "adjusted P (not raw P)"),
        )
        status = _field(header, ("de_status",), "de_status", required=False)
        if status is not None:
            selected["de_status"] = status
    elif kind == "family":
        for key, aliases in [
            ("family_name", ("family_name", "family", "symbol", "label")),
            ("chrom", ("chrom", "chromosome", "chr")),
        ]:
            # Prefer the explicit PhytoFlow column if several annotations are present.
            idx = next((i for a in aliases for i, col in enumerate(header) if col.casefold() == a), None)
            if idx is not None:
                selected[key] = idx
    else:
        if not 3 <= len(header) <= 33:
            raise ValueError("需要 2–32 个样本 / Provide 2–32 numeric sample columns.")
        selected.update({col: i for i, col in enumerate(header) if i != gene})

    columns = {k: [] for k in selected}
    seen = set()
    width = len(header)
    from itertools import chain

    for i, values in enumerate(chain([first] if bare else [], rows), 1 if bare else 2):
        if not any(v.strip() for v in values):
            continue
        if len(values) != width:
            raise ValueError(f"第 {i} 行列数不符 / Record {i} has {len(values)} fields, expected {width}.")
        key = values[gene].strip()
        if not key or CONTROL.search(key) or len(key) > 256:
            raise ValueError(f"第 {i} 行基因 ID 无效 / Missing or invalid gene ID at record {i}.")
        if key in seen:
            raise ValueError(f"基因 ID 重复 / Duplicate gene ID at record {i}: {key}")
        seen.add(key)
        if len(seen) > MAX_ROWS or len(seen) * width > MAX_CELLS:
            raise ValueError(
                "表格超过 20 万行或 400 万个单元格 / Subset this file first. No rows were discarded."
            )
        for col, index in selected.items():
            value = values[index].strip()
            if len(value) > 512 or CONTROL.search(value):
                raise ValueError(f"第 {i} 行字段无效 / Invalid {col} at record {i}.")
            columns[col].append(value)
    if not seen:
        raise ValueError("表格没有数据行 / No data rows.")
    ids = columns.pop("gene_id")
    df = pd.DataFrame(columns, index=pd.Index(ids, dtype=str, name="gene_id"))
    if kind == "fit":
        df["log2FoldChange"] = _numbers(df["log2FoldChange"], missing=True)
        df["padj"] = _numbers(df["padj"], probability=True, missing=True)
        valid = np.isfinite(df["log2FoldChange"]) & np.isfinite(df["padj"])
        if "de_status" not in df:
            df["de_status"] = np.where(valid, "ok", "untested")
        else:
            status = df["de_status"].str.lower()
            empty = status.isin(NA)
            df["de_status"] = status.where(~empty, np.where(valid, "ok", "untested"))
            mismatch = df["de_status"].eq("ok") != valid
            if mismatch.any():
                raise ValueError("检验状态与数值不符 / Inconsistent de_status: " + str(df.index[mismatch][0]))
    elif kind == "matrix":
        for c in df:
            df[c] = _numbers(df[c], nonnegative=True)
    return df, {key: header[i] for key, i in selected.items()}
