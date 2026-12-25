"""Explicit assembly operations under the normal desktop session middleware."""
from __future__ import annotations

import csv
import secrets
import shutil
from pathlib import Path

from fastapi import APIRouter, HTTPException, Query, Request, Response
from fastapi.responses import FileResponse
from starlette.concurrency import run_in_threadpool

from phytoflow.api.evidence import user_errors
from phytoflow.api.genome_qc import _error
from phytoflow.assembly_pipe.bundles import Bundle, generate
from phytoflow.assembly_pipe.inputs import MAX_TRANSFER
from phytoflow.assembly_pipe.jobs import Jobs
from phytoflow.assembly_pipe.models import Submission


def install_assembly_pipe(app, data_dir, genome_store):
    router = APIRouter(prefix="/api/assembly-pipe", tags=["Plant assembly and annotation"])
    jobs = Jobs(data_dir, app.state.profile_store)
    app.state.assembly_pipe = jobs

    @router.post("/inputs")
    async def upload(request: Request, role: str = Query(max_length=20), name: str = Query(max_length=255)):
        size = request.headers.get("content-length", "")
        if not size.isascii() or not size.isdecimal() or len(size) > 11 or not 0 < int(size) <= MAX_TRANSFER:
            raise HTTPException(413, "One nonempty file up to 16 GiB / 单文件不得为空或超过 16 GiB")
        with user_errors(), jobs.uploads.upload(role, name, int(size)) as (write, finish):
            async for chunk in request.stream():
                if chunk:
                    await run_in_threadpool(write, chunk)
            return await run_in_threadpool(finish)

    @router.delete("/inputs/{file_id}")
    def discard(file_id: str):
        with user_errors():
            jobs.uploads.discard(file_id)
            return {"released": True}

    @router.post("/preflight")
    def preflight(req: Submission):
        with user_errors():
            return jobs.preflight(req)

    @router.post("/jobs")
    def start(req: Submission):
        with user_errors():
            return jobs.submit(req)

    @router.get("/jobs")
    def history():
        with user_errors():
            return jobs.history()

    @router.get("/jobs/{key}")
    def status(key: str):
        with user_errors():
            return jobs.status(key)

    @router.post("/jobs/{key}/cancel")
    def cancel(key: str):
        with user_errors():
            return jobs.cancel(key)

    @router.post("/jobs/{key}/reattach")
    def reattach(key: str):
        with user_errors():
            return jobs.reattach(key)

    @router.get("/file/{key}/results.zip")
    def download(key: str):
        with user_errors():
            file = jobs.download(key)
            return FileResponse(file, media_type="application/zip", filename=key + ".zip")

    @router.post("/jobs/{key}/export-native")
    def export_native(key: str):
        # Creating a renderer entry requires the full session, never a read-only URL token.
        with user_errors():
            file = jobs.download(key)
            return app.state.chart_manager.export_report(
                "zip", lambda root: Path(shutil.copyfile(file, root / (key + ".zip"))))

    @router.post("/jobs/{key}/import-m1")
    def import_m1(key: str, run_id: str | None = Query(default=None, pattern=r"^[0-9a-f]{32}$")):
        run_id = run_id or secrets.token_hex(16)
        session = genome_store.create(run_id)
        complete = False
        try:
            result = jobs.import_m1(key, session)
            complete = True
            return dict(key=run_id, source_job=key, result=result, snapshot=False)
        except (ValueError, OSError, csv.Error) as exc:
            raise _error(exc) from exc
        finally:
            if not complete:
                genome_store.discard(run_id)

    @router.post("/bundles")
    def bundle(req: Bundle, native: bool = False):
        name = f"PhytoFlow_{req.scheduler}_scripts.zip"
        if native:
            def write(root):
                path = root / name
                path.write_bytes(generate(req))
                return path
            with user_errors():
                return app.state.chart_manager.export_report("zip", write)
        headers = {"Content-Disposition": f'attachment; filename="{name}"',
                   "Cache-Control": "no-store", "X-PhytoFlow-Status": "generated_only"}
        return Response(generate(req), media_type="application/zip", headers=headers)

    app.include_router(router)
