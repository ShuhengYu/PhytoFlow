"""Common text, identifier and numeric rules for desktop and independent replay."""

from __future__ import annotations

import math
import re
import unicodedata
from decimal import Decimal, InvalidOperation
from pathlib import PurePosixPath

MIB = 1024 * 1024
MAX_SOURCE = 48 * MIB
MAX_TOTAL = 96 * MIB
MAX_TAXA = 128


def check(cond, msg):
    if not cond:
        raise ValueError(msg)


def text(data: bytes, limit=MAX_SOURCE):
    check(0 < len(data) <= limit, "文件为空或过大 / Empty or oversized file.")
    try:
        s = data.decode("utf-8-sig")
    except UnicodeError as e:
        raise ValueError("请使用 UTF-8 文本 / Please use UTF-8 text.") from e
    check("\0" not in s, "需要文本文件 / Expected a text file.")
    return s


def label(s, size=72):
    s = str(s).strip()
    # For ASCII, isprintable excludes exactly the category-C codepoints.
    # Non-ASCII separators are legitimate in names, so keep the Unicode rule.
    if not 0 < len(s) <= size or not (
        s.isprintable() if s.isascii() else all(unicodedata.category(c)[0] != "C" for c in s)
    ):
        raise ValueError(f"名称为空、过长或包含控制字符 / Invalid label (1–{size}).")
    return s


def natural_key(name):
    return [(1, int(p)) if p.isdecimal() else (0, p.casefold()) for p in re.split(r"(\d+)", name)]


def taxon(s):
    name = label(s)
    check(not re.search(r"[|,;:()\[\]<>]", name), f"物种 ID 含保留符号 / Invalid taxon ID: {name}")
    return name


def basename(s):
    name = PurePosixPath(str(s).replace("\\", "/")).name
    return label(name, 160)


def number(s, context, low=0, high=1e14):
    try:
        x = float(s)
    except (TypeError, ValueError, OverflowError):
        x = math.nan
    if not (math.isfinite(x) and low <= x <= high):
        raise ValueError(f"{context} 数值无效 / Invalid number: {str(s)[:35]}")
    return x


def integer(s, context, low=0, high=10**12):
    if isinstance(s, str) and len(s) <= 15 and s.isascii() and s.isdecimal():
        value = int(s)
        if low <= value <= high:
            return value
    x = number(s, context, low, high)
    if x.is_integer():
        # Do not silently turn a fractional rank into an integer via float
        # rounding or underflow; integer-valued decimal notation is allowed.
        try:
            if not isinstance(s, str) or (len(s) <= 128 and Decimal(s) == int(x)):
                return int(x)
        except InvalidOperation:
            pass
    raise ValueError(f"{context} 需要整数 / Expected integer: {str(s)[:35]}")


def lines(data, limit=MAX_SOURCE):
    for i, raw in enumerate(text(data, limit).splitlines(), 1):
        if raw.strip() and not raw.lstrip().startswith("#"):
            yield i, raw.strip("\r\n")


def fields(line):
    return [v.strip() for v in line.split("\t")] if "\t" in line else line.split()
