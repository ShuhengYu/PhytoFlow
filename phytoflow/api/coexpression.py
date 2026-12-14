"""One authenticated, cancellable local WGCNA run, without client-supplied commands."""
import base64
import csv
import secrets
import tempfile
import threading
from dataclasses import dataclass, field
from pathlib import Path

from fastapi import HTTPException, Request, Response
from pydantic import ValidationError
from starlette.concurrency import run_in_threadpool

from phytoflow.api.evidence import binary_input
from phytoflow.research import wgcna

NO_STORE = {"Cache-Control": "no-store"}


@dataclass
class Job:
    id: str = field(default_factory=lambda: secrets.token_hex(16))
    cancel: threading.Event = field(default_factory=threading.Event)
    state: str = "running"
    stage: str = "prepare"
    error: str = ""
    result: dict | None = None
    archive: bytes | None = None


def download(data):
    return Response(data, media_type="application/zip", headers=NO_STORE)


def install_fit(app, data_dir, slot, limit):
    lock = threading.Lock()
    current = None

    def generate(fit, job=None):
        with tempfile.TemporaryDirectory(prefix="fit-", dir=data_dir) as folder:
            root = Path(folder)
            meta = wgcna.prepare(fit, root)
            if not job:
                return download(wgcna.package(root, False))

            def progress(stage):
                job.stage = stage
                return job.cancel.is_set()

            if job.cancel.is_set():
                return
            wgcna.invoke(fit.engine, root, progress)
            result = wgcna.read_results(root, meta)
            result["images"] = {
                k: base64.b64encode((root / "fit" / (k + ".png")).read_bytes()).decode("ascii")
                for k in result["graphics"]
            }
            return result, wgcna.package(root, True)

    def run(fit, job):
        try:
            result = generate(fit, job)
            with lock:
                if job.cancel.is_set():
                    job.state = "cancelled"
                else:
                    job.result, job.archive = result
                    job.state = "complete"
        except Exception as exc:
            with lock:
                job.state = "cancelled" if job.cancel.is_set() else "failed"
                if job.state == "failed":
                    job.error = str(exc)[:900] if isinstance(exc, (ValueError, csv.Error)) else (
                        "Could not run R or read local files / 请检查 R 环境、磁盘与工作目录")
        finally:
            slot.release()

    def get(job_id):
        if current is None or job_id != current.id:
            raise HTTPException(404, "Expired WGCNA run / 结果已失效")
        return current

    @app.get("/api/coexpression/engines")
    def engines():
        return wgcna.engines()

    @app.post("/api/coexpression/{action}")
    async def start(action: str, request: Request):
        nonlocal current
        if action not in ("start", "kit"):
            raise HTTPException(404)
        if not slot.acquire(False):
            raise HTTPException(429, "Workspace busy / 工作台正在计算，请稍后再试")
        started = False
        try:
            fit = wgcna.Fit.model_validate_json(await binary_input(request, limit))
            if action == "kit":
                return await run_in_threadpool(generate, fit)
            job = Job()
            with lock:
                thread = threading.Thread(target=run, args=(fit, job), daemon=True)
                thread.start()
                current, started = job, True
            return {"id": job.id}
        except ValidationError as exc:
            err = exc.errors(include_input=False, include_url=False)[0]
            raise HTTPException(422, f"{err['loc']} · {err['msg']}") from exc
        except (ValueError, csv.Error) as exc:
            raise HTTPException(422, str(exc)[:350]) from exc
        except OSError as exc:
            raise HTTPException(422, "Cannot write WGCNA kit / 无法写入本地计算包") from exc
        finally:
            if not started:
                slot.release()

    @app.get("/api/coexpression/status/{job_id}")
    def status(job_id: str, response: Response):
        response.headers.update(NO_STORE)
        with lock:
            job = get(job_id)
            return dict(state=job.state, stage=job.stage, error=job.error, result=job.result)

    @app.post("/api/coexpression/cancel/{job_id}")
    def cancel(job_id: str):
        with lock:
            job = get(job_id)
            if job.state == "running":
                job.cancel.set()
            return {"state": job.state}

    @app.get("/api/coexpression/result/{job_id}")
    def result_zip(job_id: str):
        with lock:
            job = get(job_id)
            if not job.archive:
                raise HTTPException(409, "No finished result / 尚无可导出的结果")
            return download(job.archive)

    def shutdown():
        with lock:
            job = current
            if job is not None:
                job.cancel.set()
    app.router.add_event_handler("shutdown", shutdown)
