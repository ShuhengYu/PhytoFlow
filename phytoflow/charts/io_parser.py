"""Safe multi-format bioinformatics table parser (CSV/TSV/XLSX/Clipboard) with encoding & memory guardrails."""

from __future__ import annotations

import base64
import csv
import io
import zipfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

MAX_UPLOAD_BYTES = 15 * 1024 * 1024  # 15 MB hard ceiling per table
MAX_XLSX_UNCOMPRESSED_BYTES = 60 * 1024 * 1024  # 60 MB zip-bomb ceiling for .xlsx XML entries
MAX_ROWS = 200_000
MAX_COLS = 500
MAX_CELLS = 2_000_000


@dataclass
class ParsedTable:
    df: pd.DataFrame
    filename: str
    encoding: str
    delimiter: str
    sheet_name: Optional[str] = None
    available_sheets: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)
    source_kind: str = "upload"
    source_meta: Dict[str, str] = field(default_factory=dict)

    def column_profiles(self) -> List[Dict[str, object]]:
        profiles: List[Dict[str, object]] = []
        sample_df = self.df.head(500)
        for col in self.df.columns:
            s = sample_df[col].dropna().astype(str).str.strip()
            s = s[s != ""]
            n_nonempty = len(s)
            if n_nonempty == 0:
                col_type = "text"
                n_unique = 0
            else:
                num = pd.to_numeric(s, errors="coerce")
                num_ratio = float(num.notna().mean())
                n_unique = int(s.nunique())
                col_type = "numeric" if num_ratio >= 0.85 else "categorical"
            profiles.append(
                {
                    "name": str(col),
                    "type": col_type,
                    "n_unique": n_unique,
                    "sample": s.head(3).tolist(),
                }
            )
        return profiles

    def preview_records(self, limit: int = 20) -> List[Dict[str, object]]:
        sub = self.df.head(max(1, min(limit, 50))).copy()
        sub = sub.replace([np.inf, -np.inf], np.nan).astype(object)
        return sub.where(sub.notna(), "").to_dict(orient="records")

    def to_tsv(self, max_rows: Optional[int] = None) -> str:
        sub = self.df.head(max_rows) if max_rows else self.df
        return sub.to_csv(sep="\t", index=False)


def _decode_bytes(raw: bytes, encoding: str = "auto") -> Tuple[str, str]:
    if len(raw) > MAX_UPLOAD_BYTES:
        raise ValueError(f"File exceeds {MAX_UPLOAD_BYTES // (1024 * 1024)} MB safety limit.")
    if encoding and encoding.lower() != "auto":
        return raw.decode(encoding, errors="strict"), encoding
    if raw.startswith(b"\xef\xbb\xbf"):
        return raw.decode("utf-8-sig"), "utf-8-sig"
    if raw.startswith((b"\xff\xfe", b"\xfe\xff")):
        return raw.decode("utf-16"), "utf-16"
    for enc in ("utf-8", "gb18030", "latin-1"):
        try:
            return raw.decode(enc), enc
        except UnicodeDecodeError:
            continue
    return raw.decode("utf-8", errors="replace"), "utf-8-replace"


def _detect_delimiter(text: str, delimiter: str = "auto") -> str:
    if delimiter and delimiter != "auto":
        return "\t" if delimiter in ("tab", "\\t", "\t") else delimiter
    lines = [ln for ln in text.splitlines()[:20] if ln.strip() and not ln.strip().startswith("#")]
    if not lines:
        return "\t"
    sample = "\n".join(lines[:10])
    # Strong preference for tab when consistent across lines (standard TSV / Excel clipboard)
    tab_counts = [ln.count("\t") for ln in lines[:8]]
    if tab_counts[0] >= 1 and min(tab_counts) >= 1:
        return "\t"
    comma_counts = [ln.count(",") for ln in lines[:8]]
    if comma_counts[0] >= 1 and min(comma_counts) >= 1:
        return ","
    semi_counts = [ln.count(";") for ln in lines[:8]]
    if semi_counts[0] >= 1 and min(semi_counts) >= 1:
        return ";"
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters="\t,;")
        return dialect.delimiter
    except Exception:
        return "\t" if "\t" in lines[0] else ","


def _dedupe_columns(cols: List[str]) -> List[str]:
    # An unnamed index field in a pasted matrix is valid. Two samples with
    # the same ID are ambiguous and must not be silently renamed by pandas.
    out = [str(c).strip() if c is not None and str(c).strip() else f"Col_{i + 1}"
           for i, c in enumerate(cols)]
    if len(out) != len(set(out)):
        raise ValueError("Duplicate column names / 表头有重名，请先区分样本或列名。")
    return out


def parse_delimited_text(
    text: str,
    filename: str = "pasted_table.tsv",
    encoding: str = "utf-8",
    delimiter: str = "auto",
    source_kind: str = "paste",
    source_meta: Optional[Dict[str, str]] = None,
) -> ParsedTable:
    raw_bytes = text.encode("utf-8", errors="ignore")
    if len(raw_bytes) > MAX_UPLOAD_BYTES:
        raise ValueError(f"Table text exceeds {MAX_UPLOAD_BYTES // (1024 * 1024)} MB safety limit.")
    stripped = text.strip("\r\n")
    if not stripped.strip():
        raise ValueError("Input table is empty.")

    sep = _detect_delimiter(stripped, delimiter)
    if len(sep) != 1:
        raise ValueError("A single delimiter is required.")
    try:
        header = next(csv.reader(io.StringIO(stripped.lstrip("\ufeff")), delimiter=sep, strict=True))
    except (StopIteration, csv.Error) as exc:
        raise ValueError("Invalid table header.") from exc
    columns = _dedupe_columns(header[:MAX_COLS])
    # Read strictly as str so gene IDs (e.g., MARCH1, 00123, AT1G01010) are NEVER mangled
    df = pd.read_csv(
        io.StringIO(stripped),
        sep=sep,
        dtype=str,
        keep_default_na=False,
        comment=None,
        engine="python" if sep not in ("\t", ",") else "c",
        nrows=MAX_ROWS + 1,
    )
    warnings: List[str] = []
    if len(df) > MAX_ROWS:
        df = df.iloc[:MAX_ROWS].copy()
        warnings.append(f"Table truncated to {MAX_ROWS:,} rows for memory safety.")
    if df.shape[1] > MAX_COLS:
        df = df.iloc[:, :MAX_COLS].copy()
        warnings.append(f"Table truncated to {MAX_COLS} columns for memory safety.")
    if df.shape[0] * df.shape[1] > MAX_CELLS:
        cap_rows = max(1, MAX_CELLS // max(1, df.shape[1]))
        df = df.iloc[:cap_rows].copy()
        warnings.append(f"Table exceeded {MAX_CELLS:,} cells; capped to {cap_rows:,} rows.")

    if not isinstance(df.index, pd.RangeIndex) or len(columns) != len(df.columns):
        raise ValueError("Row wider than header / 数据列比表头多，请补齐列名。")
    df.columns = columns
    for col in df.columns:
        df[col] = df[col].astype(str).str.strip()
    if df.empty or df.shape[1] == 0:
        raise ValueError("Parsed table contains 0 rows or 0 columns.")

    return ParsedTable(
        df=df,
        filename=filename,
        encoding=encoding,
        delimiter="\\t" if sep == "\t" else sep,
        warnings=warnings,
        source_kind=source_kind,
        source_meta=source_meta or {},
    )


def parse_xlsx_bytes(
    raw: bytes,
    filename: str = "table.xlsx",
    sheet_name: Optional[str] = None,
    source_kind: str = "upload",
    source_meta: Optional[Dict[str, str]] = None,
) -> ParsedTable:
    if len(raw) > MAX_UPLOAD_BYTES:
        raise ValueError(f"Excel file exceeds {MAX_UPLOAD_BYTES // (1024 * 1024)} MB safety limit.")
    try:
        with zipfile.ZipFile(io.BytesIO(raw), "r") as zf:
            total_uncomp = sum(info.file_size for info in zf.infolist())
            if total_uncomp > MAX_XLSX_UNCOMPRESSED_BYTES:
                raise ValueError("Excel archive exceeds uncompressed safety ceiling.")
    except zipfile.BadZipFile as exc:
        raise ValueError("Invalid or corrupted .xlsx workbook.") from exc
    try:
        import openpyxl  # Lazy import to keep startup fast
    except ImportError as exc:
        raise RuntimeError("openpyxl is required to read .xlsx files.") from exc

    wb = openpyxl.load_workbook(
        io.BytesIO(raw),
        read_only=True,
        data_only=True,
        keep_links=False,
    )
    try:
        sheets = list(wb.sheetnames)
        if not sheets:
            raise ValueError("Excel workbook contains no worksheets.")
        if sheet_name and sheet_name not in sheets:
            raise ValueError("Unknown worksheet / 找不到所选工作表，请重新选择。")
        chosen = sheet_name or sheets[0]
        ws = wb[chosen]
        rows: List[List[str]] = []
        warnings: List[str] = []
        max_cols_seen = 0
        for r_idx, row in enumerate(ws.iter_rows(values_only=True)):
            if r_idx > MAX_ROWS:
                warnings.append(f"Worksheet truncated to {MAX_ROWS:,} rows for memory safety.")
                break
            vals = ["" if v is None else str(v).strip() for v in row[: MAX_COLS + 1]]
            if len(vals) > MAX_COLS:
                vals = vals[:MAX_COLS]
                if not any("columns" in w for w in warnings):
                    warnings.append(f"Worksheet truncated to {MAX_COLS} columns for memory safety.")
            if any(v != "" for v in vals):
                rows.append(vals)
                max_cols_seen = max(max_cols_seen, len(vals))
            if len(rows) * max(1, max_cols_seen) > MAX_CELLS:
                warnings.append(f"Worksheet exceeded {MAX_CELLS:,} cells; truncated cleanly.")
                break
    finally:
        wb.close()

    if len(rows) < 2:
        raise ValueError("Excel worksheet must contain a header row and at least one data row.")

    width = max(len(r) for r in rows)
    header = _dedupe_columns([rows[0][i] if i < len(rows[0]) else f"Col_{i + 1}" for i in range(width)])
    body = [r + [""] * (width - len(r)) for r in rows[1:]]
    df = pd.DataFrame(body, columns=header, dtype=str)

    return ParsedTable(
        df=df,
        filename=filename,
        encoding="xlsx",
        delimiter="xlsx",
        sheet_name=chosen,
        available_sheets=sheets,
        warnings=warnings,
        source_kind=source_kind,
        source_meta=source_meta or {},
    )


def parse_uploaded_payload(
    *,
    filename: str = "table.tsv",
    content_text: Optional[str] = None,
    content_b64: Optional[str] = None,
    encoding: str = "auto",
    delimiter: str = "auto",
    sheet_name: Optional[str] = None,
    source_kind: str = "upload",
    source_meta: Optional[Dict[str, str]] = None,
) -> ParsedTable:
    lower_name = (filename or "").lower()
    if content_b64:
        # Rough base64 pre-check before decode to prevent allocation spikes
        if len(content_b64) > int(MAX_UPLOAD_BYTES * 1.45):
            raise ValueError(f"Uploaded file exceeds {MAX_UPLOAD_BYTES // (1024 * 1024)} MB safety limit.")
        raw = base64.b64decode(content_b64, validate=False)
        if lower_name.endswith((".xlsx", ".xlsm")) or raw[:2] == b"PK":
            return parse_xlsx_bytes(raw, filename=filename, sheet_name=sheet_name, source_kind=source_kind, source_meta=source_meta)
        text, detected_enc = _decode_bytes(raw, encoding=encoding)
        return parse_delimited_text(
            text,
            filename=filename,
            encoding=detected_enc,
            delimiter=delimiter,
            source_kind=source_kind,
            source_meta=source_meta,
        )
    if content_text is not None:
        return parse_delimited_text(
            content_text,
            filename=filename,
            encoding=encoding if encoding != "auto" else "utf-8",
            delimiter=delimiter,
            source_kind=source_kind,
            source_meta=source_meta,
        )
    raise ValueError("Provide either file upload data or pasted table text.")


def parse_local_file(
    path: Path,
    encoding: str = "auto",
    delimiter: str = "auto",
    sheet_name: Optional[str] = None,
    source_kind: str = "job",
    source_meta: Optional[Dict[str, str]] = None,
) -> ParsedTable:
    if not path.exists() or not path.is_file():
        raise FileNotFoundError(f"Table file not found: {path.name}")
    size = path.stat().st_size
    if size > MAX_UPLOAD_BYTES:
        raise ValueError(f"File '{path.name}' ({size / 1024 / 1024:.1f} MB) exceeds {MAX_UPLOAD_BYTES // (1024 * 1024)} MB limit.")
    raw = path.read_bytes()
    if path.suffix.lower() in (".xlsx", ".xlsm"):
        return parse_xlsx_bytes(raw, filename=path.name, sheet_name=sheet_name, source_kind=source_kind, source_meta=source_meta)
    text, detected_enc = _decode_bytes(raw, encoding=encoding)
    return parse_delimited_text(
        text,
        filename=path.name,
        encoding=detected_enc,
        delimiter=delimiter,
        source_kind=source_kind,
        source_meta=source_meta,
    )


def numeric_series(df: pd.DataFrame, col: str) -> pd.Series:
    if col not in df.columns:
        raise ValueError(f"Column '{col}' not found in table.")
    return pd.to_numeric(df[col], errors="coerce")
