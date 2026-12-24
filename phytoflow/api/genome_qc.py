"""Local streamed file transfer. Clients may specify file roles, never host paths."""

from __future__ import annotations

import csv
import re
import shutil
import tempfile
import threading
import time
import zlib
from pathlib import Path

from fastapi import HTTPException, Query, Request, Response
from fastapi.responses import FileResponse
from pydantic import BaseModel, ConfigDict, Field, ValidationError
from starlette.background import BackgroundTask
from starlette.concurrency import run_in_threadpool

from phytoflow import plant_studies
from phytoflow.core.archive_data import json_object
from phytoflow.genome_qc.engine import (
    BUNDLE,
    MAX_ZIP,
    assess,
    assess_reference,
    page,
    restore,
    write_reference_inputs,
)
from phytoflow.genome_qc.model import (
    LIMITS,
    MIB,
    Options,
    check_roles,
    identifier,
    require,
)


class Part(BaseModel):
    model_config = ConfigDict(strict=True, extra="forbid")
    role: str = Field(max_length=30)
    name: str = Field(max_length=300)
    size: int = Field(gt=0, le=32 * 1024 * MIB)


class Transfer(BaseModel):
    model_config = ConfigDict(strict=True, extra="forbid")
    files: list[Part] = Field(min_length=1, max_length=len(LIMITS))
    options: Options = Field(default_factory=Options)

    def check(self):
        roles = {item.role for item in self.files}
        require(
            len(roles) == len(self.files),
            "Duplicate file role / 同一类型只能选一个文件",
        )
        if roles != {"snapshot"}:
            check_roles(roles)
        for part in self.files:
            require(
                part.size <= LIMITS.get(part.role, MAX_ZIP),
                f"{part.role} · File too large / 文件过大",
            )
            require(
                not re.search(r"[/\\]", identifier(part.name)),
                "Use names only / 仅使用文件名",
            )


class Session:
    def __init__(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="phytoflow-eval-")
        self.out = Path(self.tmp.name)
        self.cancel = threading.Event()
        self.data = None
        self.state = ("upload", 0)
        self.reopened = False
        self.access = time.monotonic()

    def progress(self, stage, amount):
        require(not self.cancel.is_set(), "Cancelled / 评估已取消")
        self.state = stage, amount
        self.access = time.monotonic()


class Store:
    def __init__(self):
        self.jobs = {}
        self.lock = threading.Lock()

    def create(self, key):
        if not re.fullmatch("[0-9a-f]{32}", key):
            raise HTTPException(422, "Invalid run ID / 无效运行标识")
        with self.lock:
            if key in self.jobs or any(j.data is None for j in self.jobs.values()):
                raise HTTPException(
                    429, "Another assessment is running / 已有评估在运行"
                )
            # Keep at most two snapshots, so a failed replacement preserves the previous result.
            for k, j in list(self.jobs.items()):
                if time.monotonic() - j.access > 7200:
                    del self.jobs[k]
            while len(self.jobs) >= 2:
                del self.jobs[min(self.jobs, key=lambda key: self.jobs[key].access)]
            job = self.jobs[key] = Session()
            return job

    def get(self, key, ready=True):
        with self.lock:
            job = self.jobs.get(key)
            if not job or ready and job.data is None:
                raise HTTPException(404, "No active snapshot / 结果已释放，请重开 ZIP")
            job.access = time.monotonic()
            return job

    def discard(self, key):
        with self.lock:
            self.jobs.pop(key, None)


async def _transfer(request, header, tmp, job):
    """A bounded UTF-8 JSON header and consecutive binary File blobs. No base64 copies."""
    buffer = bytearray()
    plan = None
    index = left = received = 0
    output = None
    paths = {}
    try:
        async for raw in request.stream():
            if not raw:
                continue
            block = memoryview(raw)
            if plan is None:
                take = min(header - len(buffer), len(block))
                buffer.extend(block[:take])
                block = block[take:]
                if len(buffer) < header:
                    continue
                plan = Transfer.model_validate(json_object(bytes(buffer)))
                plan.check()
                total = sum(item.size for item in plan.files)
                length = request.headers.get("content-length")
                require(
                    length is None or int(length) == header + total,
                    "Transfer size mismatch / 文件大小与声明不符",
                )
                require(
                    total + 64 * MIB < shutil.disk_usage(tmp).free,
                    "Insufficient temporary space / 临时磁盘空间不足",
                )
            while block:
                if not left:
                    require(
                        index < len(plan.files),
                        "Unexpected file data / 附加数据超出声明",
                    )
                    item = plan.files[index]
                    left = item.size
                    paths[item.role] = tmp / f"input-{index}"
                    output = paths[item.role].open("xb")
                    index += 1
                n = min(left, len(block))
                await run_in_threadpool(output.write, block[:n])
                block = block[n:]
                received += n
                left -= n
                job.progress("upload", received)
                if not left:
                    output.close()
                    output = None
        require(
            plan is not None and left == 0 and index == len(plan.files),
            "Incomplete transfer / 文件传输不完整",
        )
        return plan, paths
    finally:
        if output:
            output.close()


def _error(exc):
    if isinstance(exc, ValidationError):
        row = exc.errors(include_input=False, include_url=False)[0]
        return HTTPException(422, f"{row['loc']} · {row['msg']}")
    if isinstance(exc, (EOFError, zlib.error, UnicodeError)):
        return HTTPException(
            422, "Check gzip integrity and UTF-8 / 请检查压缩文件及 UTF-8 编码"
        )
    if isinstance(exc, OSError):
        return HTTPException(422, "File I/O failed / 请核对压缩格式及临时磁盘空间")
    return HTTPException(422, str(exc)[:400])


def _hold(job):
    # FileResponse retains the temporary directory until the response finishes.
    job.access = time.monotonic()


def install_genome_qc(app, charts):
    store = Store()
    headers = {
        "Cache-Control": "no-store",
        "X-Content-Type-Options": "nosniff",
        "Content-Security-Policy": "default-src 'none'; style-src 'unsafe-inline'; sandbox",
    }

    @app.post("/api/genome-qc/{key}")
    async def calculate(
        key: str,
        request: Request,
        response: Response,
        header: int = Query(ge=2, le=32768),
    ):
        response.headers["Cache-Control"] = "no-store"
        job = store.create(key)
        done = False
        try:
            with tempfile.TemporaryDirectory(prefix="phytoflow-in-") as tmp:
                plan, paths = await _transfer(request, header, Path(tmp), job)
                if "snapshot" in paths:
                    job.reopened = True
                    data = await run_in_threadpool(
                        restore, paths["snapshot"], job.out, job.progress
                    )
                else:
                    data = await run_in_threadpool(
                        assess,
                        paths,
                        job.out,
                        plan.options,
                        names={p.role: p.name for p in plan.files},
                        progress=job.progress,
                    )
                job.progress("ready", 0)
            job.data = data
            done = True
            return {"snapshot": job.reopened, "result": data}
        except (ValueError, csv.Error, OSError, EOFError, zlib.error) as exc:
            raise _error(exc) from exc
        finally:
            if not done:
                store.discard(key)

    @app.post("/api/genome-qc/{key}/reference")
    def reference(key: str, response: Response):
        response.headers["Cache-Control"] = "no-store"
        job = store.create(key)
        try:
            data = assess_reference(job.out, job.progress)
            job.progress("ready", 0)
            job.data = data
            return {"result": data, "snapshot": False}
        except (ValueError, csv.Error, OSError, EOFError, zlib.error) as exc:
            raise _error(exc) from exc
        finally:
            if job.data is None:
                store.discard(key)

    @app.get("/api/plant-studies")
    def index():
        return {
            "available": plant_studies.available(),
            "cases": {k: v._asdict() for k, v in plant_studies.CITATIONS.items()},
        }

    @app.get("/api/plant-studies/tables/{kind}")
    def study_table(kind: str):
        try:
            return plant_studies.research_input(kind)
        except (ValueError, OSError) as exc:
            raise _error(exc) from exc

    @app.post("/api/plant-studies/assembly-inputs")
    def assembly_inputs():
        try:
            return charts.export_report("zip", write_reference_inputs)
        except (ValueError, OSError) as exc:
            raise _error(exc) from exc

    @app.get("/api/plant-studies/network")
    def study_fit():
        try:
            return FileResponse(
                plant_studies.asset("GSE277254.zip"),
                headers=headers,
                media_type="application/zip",
            )
        except (ValueError, OSError) as exc:
            raise _error(exc) from exc

    @app.get("/api/genome-qc/{key}/status")
    def status(key: str, response: Response):
        response.headers["Cache-Control"] = "no-store"
        stage, n = store.get(key, False).state
        return {"stage": stage, "amount": n}

    @app.delete("/api/genome-qc/{key}")
    def cancel(key: str):
        job = store.get(key, False)
        job.cancel.set()
        if job.data is not None:
            store.discard(key)
        return {"released": True}

    @app.get("/api/genome-qc/{key}/table/{name}")
    def table_page(
        key: str,
        name: str,
        response: Response,
        q: str = Query("", max_length=180),
        exact_id: str = Query("", max_length=257),
        sequence: str = Query("", max_length=300),
        start: int | None = Query(None, ge=1),
        end: int | None = Query(None, ge=1),
        offset: int = Query(0, ge=0, le=100_000_000),
    ):
        response.headers["Cache-Control"] = "no-store"
        job = store.get(key)
        try:
            return page(
                job.out,
                job.data,
                name,
                q,
                offset,
                exact_id=exact_id,
                sequence=sequence,
                start=start,
                end=end,
            )
        except (ValueError, csv.Error, OSError) as exc:
            raise _error(exc) from exc

    @app.get("/api/genome-qc/{key}/asset/{name}")
    def asset(key: str, name: str, native: bool = False):
        job = store.get(key)
        allowed = {k + ".tsv": "table" for k in job.data["tables"]}
        allowed.update({k + ".svg": "svg" for k in job.data["figures"]})
        if not job.reopened:
            allowed.update({BUNDLE: "zip", "report.html": "html"})
        if name not in allowed:
            raise HTTPException(404, "Unknown result / 无此结果")
        src = job.out / name
        fmt = allowed[name]
        if native:

            def writer(folder):
                return Path(shutil.copyfile(src, folder / name))

            return charts.export_report(fmt, writer)
        return FileResponse(
            src,
            filename=name,
            headers=headers,
            background=BackgroundTask(_hold, job),
            media_type={
                "svg": "image/svg+xml",
                "zip": "application/zip",
                "html": "text/html",
                "table": "text/tab-separated-values",
            }[fmt],
        )

    return store
