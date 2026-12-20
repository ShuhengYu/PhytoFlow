"""Read selected data members only. No paths, code or HTML from a ZIP are opened."""

from __future__ import annotations

import hashlib
import io
import json
import math
import re
import stat
import zlib
from pathlib import PurePosixPath
from zipfile import ZIP_DEFLATED, ZIP_STORED, BadZipFile, ZipFile


def digest(data: bytes):
    return hashlib.sha256(data).hexdigest()


def json_object(raw: bytes):
    def unique(items):
        obj = {}
        for k, v in items:
            if k in obj:
                raise ValueError("Repeated JSON field.")
            obj[k] = v
        return obj

    def valid(item, depth=0):
        if depth > 12 or isinstance(item, float) and not math.isfinite(item):
            raise ValueError("Invalid metadata.")
        if isinstance(item, str):
            item.encode("utf-8")
        if isinstance(item, (list, dict)):
            for value in item.items() if isinstance(item, dict) else enumerate(item):
                if isinstance(value[0], str):
                    value[0].encode("utf-8")
                valid(value[1], depth + 1)

    try:
        obj = json.loads(raw.decode("utf-8-sig"), object_pairs_hook=unique)
        if not isinstance(obj, dict) or len(obj) > 4096:
            raise ValueError("Expected a JSON object.")
        valid(obj)
        return obj
    except (RecursionError, ValueError) as exc:
        raise ValueError("项目描述无效 / Invalid project metadata.") from exc


class DataArchive:
    """Bound the member count, expanded sizes and names before selective reads."""

    def __init__(self, raw, max_bytes=128 * 1024 * 1024, max_entries=128):
        try:
            self.zip = ZipFile(io.BytesIO(raw))
        except (BadZipFile, UnicodeError) as exc:
            raise ValueError("请打开完整的 ZIP / Invalid or incomplete ZIP.") from exc
        infos = self.zip.infolist()
        seen = set()
        if len(infos) > max_entries or sum(i.file_size for i in infos) > max_bytes:
            self.zip.close()
            raise ValueError("压缩包超出限制 / Archive too large.")
        for item in infos:
            path = PurePosixPath(item.filename)
            if (
                not item.filename
                or item.filename != item.orig_filename
                or len(item.filename) > 320
                or path.is_absolute()
                or ".." in path.parts
                or "\\" in item.filename
                or ":" in item.filename
                or item.filename.casefold() in seen
                or item.flag_bits & 1
                or stat.S_ISLNK(item.external_attr >> 16)
                or item.compress_type not in (ZIP_STORED, ZIP_DEFLATED)
            ):
                self.zip.close()
                raise ValueError("压缩包路径或格式异常 / Invalid archive structure.")
            seen.add(item.filename.casefold())

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.zip.close()

    def read(self, name, limit, expected=None):
        try:
            item = self.zip.getinfo(name)
            if item.file_size > limit or item.is_dir():
                raise ValueError("ZIP 内文件超出限制 / Oversized archive member.")
            with self.zip.open(item) as stream:
                buf = stream.read(limit + 1)
        except (KeyError, BadZipFile, RuntimeError, zlib.error, EOFError, OSError) as exc:
            raise ValueError(f"压缩包缺少所需文件或已损坏 / Missing or corrupt {name}.") from exc
        if len(buf) != item.file_size or (
            expected is not None
            and (
                not isinstance(expected, str)
                or not re.fullmatch(r"[0-9a-f]{64}", expected)
                or digest(buf) != expected
            )
        ):
            raise ValueError(f"校验失败 / SHA-256 mismatch for {name}.")
        return buf
