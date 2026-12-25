"""Limits, strict wire values and deterministic recipe bytes."""

from __future__ import annotations

import json
import math
import re
from contextvars import ContextVar
from decimal import Decimal

from phytoflow.core.archive_data import digest, json_object

MIB = 1024 * 1024
FORMAT = "phytoflow.composer/1"
POLICY = "1"
MAX_SOURCES = 24
MAX_CACHE = 128 * MIB
MAX_PREVIEWS = 2
MAX_SVG = 10 * MIB
MAX_MASTER = 48 * MIB
MAX_BUNDLE = 64 * MIB
MAX_EXPANDED = 128 * MIB
MAX_INSTANCES = 300_000
MAX_DRAW_BYTES = 40 * MIB
MAX_PIXELS = 40_000_000
PT = 72 / 25.4
KEY = re.compile(r"[a-zA-Z][a-zA-Z0-9_]{0,31}")
SHA = re.compile(r"[0-9a-f]{64}")
# Never reflect supplied text or XML into a browser error.
REPAIR = "检查所示字段或重新导出完整矢量源 / Check this field or re-export an intact vector source."
INVALID = "字段无效或不受支持 / Invalid or unsupported field."
STALE = "预览或来源已更改，请重新预览 / The preview or source has changed. Preview again."
LIMIT = "超过拼图资源限制 / Composition exceeds the resource limit."
BUSY = "拼图正在处理其他请求 / Another composition is in progress."
REQUEST_CANCELLED = ContextVar("panel_composer_cancelled", default=None)
MISSING = "本会话找不到该项 / No such item in this session."
PRIVATE = re.compile(
    r"(?:[a-z]:[\\/]|\\\\[^\\]|\b(?:https?|ftp|file|javascript|data|mailto|blob):|"
    r"(?:^|[\s\"'=])(?:~/|//|/(?:home|mnt|users|tmp|private|var|etc|root|volumes|usr|opt|api)/|"
    r"/[^\s/]+/[^\s/]+)|[?&]token=|"
    r"(?<!\w)(?:ch_[a-f\d]{16}|ev_[a-f\d]{24}|pv_[a-f\d]{24}|ps_[a-f\d]{24})\b|"
    r"(?:access[_-]?token|session[_-]?token|file[_-]?token|authorization)\s*[:=])", re.I
)


class ComposerError(ValueError):
    def __init__(self, code, field, reason=INVALID, status=422, panel_id=None, repair=REPAIR):
        super().__init__(reason)
        self.status = status
        self.detail = dict(panel_id=panel_id, field=field, code=code, reason=reason, repair=repair)

    def at(self, panel_id):
        if not self.detail["panel_id"]:
            self.detail["panel_id"] = panel_id
        return self


def require(condition, field, code="invalid", reason=INVALID, status=422, panel_id=None):
    if not condition:
        raise ComposerError(code, field, reason, status, panel_id)


def checkpoint():
    event = REQUEST_CANCELLED.get()
    require(event is None or not event.is_set(), "session", "cancelled",
            "拼图操作已取消 / Composition cancelled.", 409)


def budget(condition, field):
    require(condition, field, "limit", LIMIT, 413)


def keys(obj, required, optional=(), field="request"):
    require(isinstance(obj, dict) and set(required) <= obj.keys() <= set(required) | set(optional), field, "keys")


def number(value, low, high, field, *, integer=False, mm=False):
    ok = type(value) is int or not integer and type(value) is float and math.isfinite(value)
    observed = f"{value:.8g}" if ok and abs(value) < 1e18 else "?"
    require(ok and low <= value <= high, field, "range",
            f"实际值 {observed}，范围 {low}–{high} / Value {observed}, allowed {low}–{high}.")
    if mm:
        require(Decimal(str(value)).normalize().as_tuple().exponent >= -2,
                field, "precision", "毫米最多两位小数 / Use up to two decimal places for mm.")
    return value


def fmt(value):
    """Round only final page coordinates, never the input chart or cumulative grid."""
    return f"{value:.6f}".rstrip("0").rstrip(".") if abs(value) >= 0.0000005 else "0"


def decimal(value):
    require(type(value) in (int, float) and (type(value) is int or math.isfinite(value)), "number")
    if value == 0:
        return "0"
    result = format(Decimal(str(value)), "f")
    return result.rstrip("0").rstrip(".") if "." in result else result


def canonical(obj):
    def encode(value):
        if isinstance(value, dict):
            return "{" + ",".join(encode(k) + ":" + encode(value[k]) for k in sorted(value)) + "}"
        if isinstance(value, (tuple, list)):
            return "[" + ",".join(map(encode, value)) + "]"
        if type(value) in (int, float):
            return decimal(value)
        return json.dumps(value, ensure_ascii=False, allow_nan=False)
    return encode(obj).encode("utf-8")


def metadata(raw, field="json"):
    try:
        return json_object(raw)
    except (ValueError, OverflowError, UnicodeError) as exc:
        raise ComposerError("metadata", field, "JSON 无效或键名重复 / Invalid or duplicate JSON fields.") from exc


def check_private(value, field):
    if isinstance(value, str):
        require(not PRIVATE.search(value), field, "private",
                "材料含地址、文件路径或会话标记 / Remove addresses, local paths or session tokens.")
    elif isinstance(value, (tuple, list)):
        for item in value:
            check_private(item, field)
    elif isinstance(value, dict):
        for key, item in value.items():
            check_private(key, field)
            check_private(item, field)


def fingerprint(obj):
    return digest(canonical(obj))
