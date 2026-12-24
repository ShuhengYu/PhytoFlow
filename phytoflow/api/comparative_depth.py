"""Read-depth upload, preflight and explicitly submitted measurements."""
from __future__ import annotations

from contextlib import contextmanager
import zlib

from fastapi import APIRouter, HTTPException, Request
from fastapi.responses import FileResponse
from starlette.concurrency import run_in_threadpool

from phytoflow.api.evidence import binary_input, user_errors
from phytoflow.comparative.depth_jobs import DepthJobs, Request as Measurement
from phytoflow.core.archive_data import json_object


@contextmanager
def depth_errors():
    with user_errors():
        try:
            yield
        except (zlib.error, EOFError) as exc:
            raise HTTPException(400, "Truncated BAM or index / BAM 或索引文件不完整") from exc


async def _read(request):
    return Measurement.model_validate(json_object(await binary_input(request, 1024**2)))


def install_depth(app, data_dir):
    router = APIRouter(prefix="/api/comparative/depth", tags=["Read depth"])
    jobs = DepthJobs(data_dir, app.state.profile_store)
    app.state.depth_jobs = jobs

    @router.post("/inputs")
    async def upload(request: Request, role: str):
        with depth_errors():
            return await jobs.uploads.receive(request, role)

    @router.post("/preflight")
    async def preflight(request: Request):
        with depth_errors():
            return await run_in_threadpool(jobs.preflight, await _read(request))

    @router.post("/jobs")
    async def submit(request: Request):
        with depth_errors():
            return await run_in_threadpool(jobs.submit, await _read(request))

    @router.get("/jobs")
    def history():
        with depth_errors():
            return jobs.history()

    @router.get("/jobs/{key}")
    def status(key: str):
        with depth_errors():
            return jobs.status(key, False)

    @router.post("/jobs/{key}/cancel")
    def cancel(key: str):
        with depth_errors():
            return jobs.cancel(key)

    @router.get("/jobs/{key}/depth-input")
    def result(key: str):
        with depth_errors():
            return jobs.depth_input(key)

    @router.get("/file/{key}/results.zip")
    def download(key: str):
        with depth_errors():
            return FileResponse(jobs.download(key), filename=key + ".zip", media_type="application/zip")

    app.include_router(router)
