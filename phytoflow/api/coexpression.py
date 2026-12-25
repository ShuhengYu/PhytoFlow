"""Session-local WGCNA results, explicit compute placement and detached SSH receipts."""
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
from phytoflow.api.figures import register
from phytoflow.core.archive_data import json_object
from phytoflow.research import fit_explore, fit_review, fit_sensitivity, placement, wgcna
from phytoflow.research.remote_fit import RemoteFits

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
    profiles: fit_explore.GeneProfiles | None = None


def download(data):
    return Response(data, media_type="application/zip", headers=NO_STORE)


def install_fit(app, data_dir, slot, limit):
    lock = threading.Lock()
    current = None
    reviews = placement.Review(data_dir, getattr(app.state, "profile_store", None))
    remote = RemoteFits(reviews)

    def save_archive(data, native, kind):
        if native:
            return register(app.state.chart_manager, f"PhytoFlow_WGCNA_{kind}.zip", data)
        return download(data)

    def generate(fit, job=None, native=False):
        with tempfile.TemporaryDirectory(prefix="fit-", dir=data_dir) as folder:
            root = Path(folder)
            meta = wgcna.prepare(fit, root)
            if not job:
                return save_archive(wgcna.package(root, False), native, 'kit')

            def progress(stage):
                job.stage = stage
                return job.cancel.is_set()

            if job.cancel.is_set():
                return
            if fit.rscript_path is None:
                wgcna.invoke(fit.engine, root, progress)
            else:
                wgcna.invoke(fit.engine, root, progress, fit.rscript_path)
            result = fit_review.result(root, meta, fit.engine)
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

    def loaded(result, archive):
        nonlocal current
        job = Job(state="complete", stage="complete", result=result, archive=archive)
        with lock:
            current = job
        return {"id": job.id, "result": job.result}

    def restore(blob):
        with tempfile.TemporaryDirectory(prefix="review-", dir=data_dir) as folder:
            path = Path(folder)
            result = fit_review.restore(blob, path)
            return loaded(result, wgcna.package(path, True))

    async def guarded(call, request=None, maximum=limit):
        if not slot.acquire(False):
            raise HTTPException(429, "Workspace busy / 工作台正在计算，请稍后再试")
        try:
            # Reserve the single workspace before buffering any large request.
            args = (await binary_input(request, maximum),) if request is not None else ()
            return await run_in_threadpool(call, *args)
        except ValidationError as exc:
            err = exc.errors(include_input=False, include_url=False)[0]
            raise HTTPException(422, f"{err['loc']} · {err['msg']}") from exc
        except (ValueError, csv.Error) as exc:
            raise HTTPException(422, str(exc)[:350]) from exc
        except (KeyError, OSError, TypeError, IndexError) as exc:
            raise HTTPException(422, "请核查建网包或计算环境 / Check fit archive or environment") from exc
        finally:
            slot.release()

    @app.post("/api/coexpression/review/{job_id}")
    async def review(job_id: str, request: Request, response: Response):
        response.headers.update(NO_STORE)

        def check(raw):
            query = json_object(raw)
            if set(query) != {"trait"}:
                raise ValueError("Select exactly one trait / 请选择一个性状")
            with lock:
                job = get(job_id)
                if job.state != "complete" or not job.result or not job.archive:
                    raise HTTPException(409, "Wait for the fit to finish / 建网尚未完成")
            return fit_explore.review(job.archive, job.result, query["trait"])

        return await guarded(check, request, 4096)

    @app.post("/api/coexpression/sensitivity/{job_id}")
    async def sensitivity(job_id: str, request: Request, response: Response):
        response.headers.update(NO_STORE)

        def make_page(raw):
            choice = fit_sensitivity.Choice.model_validate(json_object(raw))
            with lock:
                job = get(job_id)
                if job.state != "complete" or not job.result or not job.archive:
                    raise HTTPException(409, "Wait for the fit to finish / 建网尚未完成")
            html = fit_sensitivity.export(job.archive, job.result, choice)
            return register(app.state.chart_manager, "PhytoFlow_Candidate_Cutoffs.html", html, "html")

        return await guarded(make_page, request, 4096)

    @app.post("/api/coexpression/gene/{job_id}")
    async def gene(job_id: str, request: Request, response: Response):
        response.headers.update(NO_STORE)

        def examine(raw):
            query = json_object(raw)
            if set(query) != {"gene", "trait"} or not all(isinstance(v, str) for v in query.values()):
                raise ValueError("Select a gene and a trait / 请选择一个基因和一个性状")
            with lock:
                job = get(job_id)
                if job.state != "complete" or not job.result or not job.archive:
                    raise HTTPException(409, "Wait for the fit to finish / 建网尚未完成")
            # guarded() serializes access. A new job drops the old fit and cache.
            if job.profiles is None:
                job.profiles = fit_explore.GeneProfiles(job.archive, job.result)
            return job.profiles.inspect(query["gene"], query["trait"])

        return await guarded(examine, request, 4096)

    @app.post("/api/coexpression/plan")
    async def inspect(request: Request, response: Response):
        response.headers.update(NO_STORE)
        def run_plan(raw):
            return reviews.inspect(placement.Plan.model_validate_json(raw))
        return await guarded(run_plan, request)

    @app.post("/api/coexpression/restore")
    async def recovered(request: Request, response: Response):
        response.headers.update(NO_STORE)
        return await guarded(restore, request, fit_review.LIMIT)

    @app.post("/api/coexpression/ssh/start")
    async def send(request: Request, response: Response):
        response.headers.update(NO_STORE)
        def submit(raw):
            return remote.start(placement.Confirmed.model_validate_json(raw))
        return await guarded(submit, request)

    @app.get("/api/coexpression/history")
    def history(response: Response):
        response.headers.update(NO_STORE)
        return remote.history()

    @app.post("/api/coexpression/ssh/{key}/{operation}")
    async def ssh(key: str, operation: str, response: Response):
        response.headers.update(NO_STORE)
        if operation == "open":
            return await guarded(lambda: loaded(*remote.open(key)))
        if operation not in ("refresh", "cancel"):
            raise HTTPException(404)
        try:
            return await run_in_threadpool(remote.inspect, key, operation == "cancel")
        except (ValueError, OSError, KeyError) as exc:
            raise HTTPException(422, str(exc)[:300] if isinstance(exc, ValueError) else "Invalid SSH receipt") from exc

    @app.post("/api/coexpression/{action}")
    async def start(action: str, request: Request, native: bool = False):
        nonlocal current
        if action not in ("start", "kit"):
            raise HTTPException(404)
        if not slot.acquire(False):
            raise HTTPException(429, "Workspace busy / 工作台正在计算，请稍后再试")
        started = False
        try:
            fit = wgcna.Fit.model_validate_json(await binary_input(request, limit))
            if action == "kit":
                return await run_in_threadpool(generate, fit, None, native)
            if fit.rscript_path is not None:
                await run_in_threadpool(wgcna.check_wsl_rscript, fit.rscript_path)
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
    def result_zip(job_id: str, native: bool = False):
        with lock:
            job = get(job_id)
            if not job.archive:
                raise HTTPException(409, "No finished result / 尚无可导出的结果")
            data = job.archive
        return save_archive(data, native, 'results')

    def shutdown():
        with lock:
            job = current
            if job is not None:
                job.cancel.set()
    app.router.add_event_handler("shutdown", shutdown)
