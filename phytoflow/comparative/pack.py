"""Access an optional read-only reference pack. Project uploads never acquire these source labels."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys

from .tools import hash_file, need

INDEX_SHA256 = "5f136b398493ced59817939850ea0c255060996995e305c26c51e7ba5ff737ec"


def folder():
    root = Path(__file__).resolve().parents[2]
    return (root if getattr(sys, "frozen", False) else root / "build") / "validated_studies"


def index():
    path = folder() / "index.json"
    need(path.is_file() and not path.is_symlink() and path.stat().st_size < 2**20,
         "Optional verified plant pack unavailable / 尚未安装可选的真实植物案例包")
    data = path.read_bytes()
    need(hashlib.sha256(data).hexdigest() == INDEX_SHA256, "Reference index changed / 案例清单校验失败")
    return json.loads(data)


def available():
    try:
        index()
        return True
    except (OSError, ValueError):
        return False


def asset(name, kind="inputs"):
    relative = f"{kind}/{name}"
    row = index()["files"].get(relative)
    path = folder() / relative
    need(row and path.is_file() and not path.is_symlink() and not path.parent.is_symlink()
         and path.stat().st_size == row["size"] and hash_file(path) == row["sha256"],
         f"Check plant data / 案例输入缺失或校验失败 {name}")
    return path
