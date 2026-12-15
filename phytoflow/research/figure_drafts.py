"""Explicit per-device saves. No draft is created by browsing, exporting or opening a book."""
from contextlib import closing
from io import BytesIO
from pathlib import Path
import secrets
import sqlite3
import time
from typing import Literal
from zipfile import ZIP_DEFLATED, ZipFile

from pydantic import BaseModel, ConfigDict, Field

from phytoflow.core.archive_data import digest
from . import figure_book as book
from .tables import check

CONFLICT = "草稿已在别处修改或删除。请重新打开，或将当前内容另存为副本。 / Draft changed. Reopen it or save a copy."
PAGE = 24


class Request(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)
    operation: Literal["list", "open", "save", "remove"]
    key: str | None = Field(default=None, pattern="^[0-9a-f]{32}$")
    revision: int | None = Field(default=None, ge=1, le=2**53-1)
    page: int = Field(default=0, ge=0, le=1_000_000)
    project: book.Book | None = None


def _encode(project):
    buffer = BytesIO()
    with ZipFile(buffer, "w", ZIP_DEFLATED, compresslevel=4) as z:
        book.write_editable(z, project, project.figures())
    return buffer.getvalue()


def run(root: Path, data: bytes):
    req = Request.model_validate_json(data)
    key, rev, op = req.key, req.revision, req.operation
    check((key is None) == (rev is None) and (op == "save") == (req.project is not None)
          and (key is not None if op in ("open", "remove") else key is None if op == "list" else True)
          and (op == "list" or not req.page), "核对草稿操作 / Check draft operation")
    folder = root / "report-drafts"
    database = folder / "reports.sqlite3"
    if not database.exists() and op != "save":
        check(op == "list", CONFLICT)
        return {"items": [], "total": 0, "page": 0, "size": PAGE}
    check(not folder.is_symlink() and not database.is_symlink()
          and database.resolve().parent.parent == root.resolve(), "草稿位置无效 / Invalid draft storage")
    try:
        if op == "save":
            raw = _encode(req.project)
            folder.mkdir(mode=0o700, exist_ok=True)
        with closing(sqlite3.connect(database, timeout=3)) as db:
            db.row_factory = sqlite3.Row
            db.execute("PRAGMA trusted_schema=OFF")
            db.execute("PRAGMA secure_delete=ON")
            if hasattr(db, "setlimit"):  # Python 3.11+
                db.setlimit(sqlite3.SQLITE_LIMIT_LENGTH, book.MAX_ZIP)
            with db:
                if op == "save":
                    db.execute("""CREATE TABLE IF NOT EXISTS drafts(
                               key TEXT PRIMARY KEY, revision INTEGER NOT NULL, updated INTEGER NOT NULL,
                               title TEXT NOT NULL, panels INTEGER NOT NULL, sha TEXT NOT NULL, content BLOB NOT NULL)""")
                    now = time.time_ns() // 1_000_000
                    fields = (now, req.project.title, len(req.project.items), digest(raw), raw)
                    if key is None:
                        key = secrets.token_hex(16)
                        db.execute("INSERT INTO drafts VALUES (?,1,?,?,?,?,?)", (key, *fields))
                        rev = 1
                    else:
                        updated = db.execute("""UPDATE drafts SET revision=revision+1,
                                             updated=?, title=?, panels=?, sha=?, content=?
                                             WHERE key=? AND revision=?""", (*fields, key, rev))
                        check(updated.rowcount == 1, CONFLICT)
                        rev += 1
                    return {"key": key, "revision": rev, "updated": now}
                if op == "list":
                    total = db.execute("SELECT COUNT(*) FROM drafts").fetchone()[0]
                    page = min(req.page, max(0, (total-1)//PAGE))
                    rows = db.execute("""SELECT key,revision,updated,title,panels,length(content) AS bytes
                                          FROM drafts ORDER BY updated DESC,key LIMIT ? OFFSET ?""",
                                      (PAGE, page*PAGE))
                    return {"items": [dict(r) for r in rows], "total": total, "page": page, "size": PAGE}
                if op == "remove":
                    removed = db.execute("DELETE FROM drafts WHERE key=? AND revision=?", (key, rev))
                    check(removed.rowcount == 1, CONFLICT)
                    return {"removed": True}
                row = db.execute("SELECT content,sha FROM drafts WHERE key=? AND revision=? AND length(content) <= ?", (key, rev, book.MAX_ZIP)).fetchone()
                check(row is not None, CONFLICT)
                check(digest(row["content"]) == row["sha"], book.BAD)
                return book.reopen(row["content"])
    except (sqlite3.Error, OSError) as exc:
        raise ValueError("无法读写本机草稿，请核对存储空间与权限 / Check draft storage and permissions") from exc
