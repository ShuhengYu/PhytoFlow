"""Session-protected B4.1 API and bounded shared request readers."""
from __future__ import annotations

from contextlib import contextmanager
import re

from fastapi import APIRouter, HTTPException, Request, Response
from fastapi.responses import FileResponse
from starlette.concurrency import run_in_threadpool

from phytoflow.comparative.pan_prep_io import Issue, number, unique_json
from phytoflow.comparative.pan_prep_jobs import PAN, MAX_BODY, Failure, Jobs

NO_STORE = {"Cache-Control": "no-store"}


@contextmanager
def guard(stage):
    try:
        yield
    except HTTPException:
        raise
    except Issue as exc:
        raise HTTPException(status_code=getattr(exc, "status", 422), detail=exc.public(stage),
                            headers=NO_STORE) from exc
    except Exception as exc:
        issue = Issue("invalid", "Check request fields, data and thresholds / 核对字段、数据及阈值")
        raise HTTPException(status_code=422, detail=issue.public(stage), headers=NO_STORE) from exc


async def body(request):
    if request.query_params:
        raise ValueError("Unexpected query")
    raw = bytearray()
    async for chunk in request.stream():
        if len(raw)+len(chunk) > MAX_BODY:
            raise Failure(413, "large", "Request exceeds 2 MiB / 请求体过大")
        raw.extend(chunk)
    return unique_json(raw.decode("utf-8"))


def service(app, data_dir):
    if not hasattr(app.state, "b4_jobs"):
        app.state.b4_jobs = Jobs(data_dir, app.state.profile_store)
    return app.state.b4_jobs


async def upload(jobs, task, request):
    with guard("upload"):
        sizes = request.headers.getlist("content-length")
        if len(sizes) != 1 or not re.fullmatch("[1-9][0-9]{0,19}", sizes[0]) or "transfer-encoding" in request.headers:
            raise Failure(422, "length", "Positive Content-Length required / 须明确声明文件长度")
        if len(request.query_params.multi_items()) != 1 or "role" not in request.query_params:
            raise ValueError("Expected one role")
        return await jobs.uploads.put(task, request.query_params["role"], int(sizes[0]), request.stream())


def page(jobs, task, key, kind, request):
    params = request.query_params
    if not set(params) <= {"offset", "limit"} or len(params.multi_items()) != len(params):
        raise ValueError("Unexpected pagination")
    return jobs.table(task, key, kind, number(params.get("offset","0")), number(params.get("limit","100"),1,500))


def install_pan_prep(app, data_dir):
    jobs = service(app, data_dir)
    router = APIRouter(prefix="/api/comparative/pan-prep", tags=["Pan prep"])

    @router.post("/inputs")
    async def inputs(request: Request):
        return await upload(jobs, PAN, request)

    @router.delete("/inputs/{file_id}", status_code=204)
    def release(file_id: str):
        with guard("release"):
            jobs.release(PAN, file_id)
            return Response(status_code=204, headers=NO_STORE)

    @router.post("/preflight")
    async def preflight(request: Request):
        with guard("preflight"):
            return await run_in_threadpool(jobs.preflight, PAN, await body(request))

    @router.post("/jobs", status_code=202)
    async def submit(request: Request):
        with guard("validate"):
            return await run_in_threadpool(jobs.submit, PAN, await body(request))

    @router.get("/jobs")
    def history(response: Response):
        response.headers.update(NO_STORE)
        return jobs.history(PAN)

    @router.get("/jobs/{key}")
    def status(key: str, request: Request, response: Response, wait_seconds: int = 0):
        with guard("status"):
            response.headers.update(NO_STORE)
            if request.query_params and (len(request.query_params.multi_items()) != 1 or
                                         not request.query_params.get("wait_seconds", "").isascii() or
                                         not request.query_params.get("wait_seconds", "").isdecimal()):
                raise ValueError("Check wait_seconds")
            return jobs.status(PAN, key, wait_seconds)

    @router.post("/jobs/{key}/cancel")
    def cancel(key: str, response: Response):
        with guard("cancel"):
            response.headers.update(NO_STORE)
            return jobs.cancel(PAN, key)

    @router.get("/jobs/{key}/table/{kind}")
    def table(key: str, kind: str, request: Request, response: Response):
        with guard("table"):
            response.headers.update(NO_STORE)
            return page(jobs, PAN, key, kind, request)

    @router.get("/file/{key}/results.zip")
    def download(key: str):
        with guard("download"):
            return FileResponse(jobs.download(PAN, key), media_type="application/zip",
                                filename=key+".zip", headers=NO_STORE)

    @router.post("/jobs/{key}/pan-input")
    async def pan_input(key: str, request: Request, response: Response):
        with guard("handoff"):
            response.headers.update(NO_STORE)
            return await run_in_threadpool(jobs.pan_input, key, await body(request))

    app.include_router(router)
