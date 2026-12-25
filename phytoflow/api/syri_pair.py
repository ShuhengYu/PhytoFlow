"""B4.2 endpoints. Only a confirmed preview may proceed through the ordinary SV upload API."""
from __future__ import annotations

import json
from pathlib import Path
import tempfile

from fastapi import APIRouter, Request, Response
from fastapi.responses import FileResponse
from starlette.background import BackgroundTask
from starlette.concurrency import run_in_threadpool

from phytoflow.comparative.pan_prep_jobs import SYRI
from .pan_prep import NO_STORE, body, guard, page, service, upload


def install_syri_pair(app, data_dir):
    jobs = service(app, data_dir)
    router = APIRouter(prefix="/api/comparative/syri-pair", tags=["SyRI pair"])

    @router.post("/inputs")
    async def inputs(request: Request):
        return await upload(jobs, SYRI, request)

    @router.delete("/inputs/{file_id}", status_code=204)
    def release(file_id: str):
        with guard("release"):
            jobs.release(SYRI, file_id)
            return Response(status_code=204, headers=NO_STORE)

    @router.post("/preflight")
    async def preflight(request: Request):
        with guard("preflight"):
            return await run_in_threadpool(jobs.preflight, SYRI, await body(request))

    @router.post("/jobs", status_code=202)
    async def submit(request: Request):
        with guard("validate"):
            return await run_in_threadpool(jobs.submit, SYRI, await body(request))

    @router.get("/jobs")
    def history(response: Response):
        response.headers.update(NO_STORE)
        return jobs.history(SYRI)

    @router.get("/jobs/{key}")
    def status(key: str, request: Request, response: Response, wait_seconds: int = 0):
        with guard("status"):
            response.headers.update(NO_STORE)
            if request.query_params and (len(request.query_params.multi_items()) != 1 or
                                         not request.query_params.get("wait_seconds", "").isascii() or
                                         not request.query_params.get("wait_seconds", "").isdecimal()):
                raise ValueError("Check wait_seconds")
            return jobs.status(SYRI, key, wait_seconds)

    @router.post("/jobs/{key}/cancel")
    def cancel(key: str, response: Response):
        with guard("cancel"):
            response.headers.update(NO_STORE)
            return jobs.cancel(SYRI, key)

    @router.get("/jobs/{key}/table/{kind}")
    def table(key: str, kind: str, request: Request, response: Response):
        with guard("table"):
            response.headers.update(NO_STORE)
            return page(jobs, SYRI, key, kind, request)

    @router.get("/file/{key}/results.zip")
    def download(key: str):
        with guard("download"):
            return FileResponse(jobs.download(SYRI, key), media_type="application/zip",
                                filename=key+".zip", headers=NO_STORE)

    @router.post("/jobs/{key}/sv-project")
    async def project(key: str, request: Request):
        with guard("handoff"):
            data = await body(request)
            tmp = tempfile.TemporaryDirectory(dir=jobs.root)
            try:
                archive, sha, review = await run_in_threadpool(jobs.sv_project, key, data, Path(tmp.name))
                headers = {**NO_STORE, "X-PhytoFlow-Project-SHA256": sha,
                           "X-PhytoFlow-SV-Review": json.dumps(review, ensure_ascii=True, separators=(",",":"))}
                return FileResponse(archive, filename=key+"-sv.zip", media_type="application/zip",
                                    headers=headers, background=BackgroundTask(tmp.cleanup))
            except BaseException:
                tmp.cleanup()
                raise

    app.include_router(router)
