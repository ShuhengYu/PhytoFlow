"""Session-bound comparative evolution API. Never trust a file name as a local path."""

from __future__ import annotations

import csv
import errno
import io
import secrets
import shutil
import threading
import time
from collections import OrderedDict
from contextlib import contextmanager
from typing import Annotated, Literal

from fastapi import APIRouter, HTTPException, Query, Request
from starlette.concurrency import run_in_threadpool

from phytoflow.api.evidence import binary_input, user_errors
from phytoflow.core.archive_data import digest
from phytoflow.evolution import extensions, volumes
from phytoflow.evolution.figures import draw
from phytoflow.evolution.jobs import (
    MAX_RESULTS,
    FamilyPlan,
    LocalJobs,
    Task,
    annotation_preview,
    extract_result,
    family_kit,
    history,
    kit,
    prepare,
)
from phytoflow.evolution.models import Export, NewProject, Project, Receipt, View
from phytoflow.evolution.remote import RemoteJobs, Server, Submission
from phytoflow.evolution.report import MAX_PROJECT, remap, restore, save
from phytoflow.evolution.study import Source, Study
from phytoflow.evolution.text import MAX_SOURCE, MAX_TOTAL, text


ReadID = Annotated[str | None, Query(pattern="^[0-9a-f]{32}$")]


def from_pan(raw):
    """Keep the selected copy counts separate from any existing species tree."""
    from phytoflow.research.genomes import species_copies
    from phytoflow.research.tables import Inputs

    inp = Inputs.model_validate_json(raw)
    data, excluded, rows = species_copies(inp)
    scope = f"Pan-genome · {rows} {'selected' if inp.subset.strip() else 'input'} groups · source SHA-256 {digest(inp.primary.encode('utf8'))}"
    project = Project(name="Pan-genome · GeneCount", scope=scope, orthogroups="counts")
    study = Study(project, {"counts": Source("pan.GeneCount.tsv", data)}, demo=inp.synthetic)
    return study.analyse(View(chart="copies", outgroups=excluded))


def coordinate_export(charts, req, fetch):
    """Retry only transient filesystem contention, with a new private export each time."""
    for delay in (0.08, 0.24, None):
        stats = []
        try:
            file = charts.export_report("zip", lambda dst, stats=stats: annotation_preview(req, fetch, dst, stats))
        except OSError as error:
            # Keep private paths out of responses. Never re-submit an external job.
            win = getattr(error, "winerror", None)
            code = f"WinError {win}" if win is not None else errno.errorcode.get(error.errno, "I/O")
            if win in (32, 33, 145) or error.errno in (errno.EBUSY, errno.EAGAIN, errno.ENOTEMPTY):
                if delay is not None:
                    time.sleep(delay)
                    continue
                detail = "坐标预览文件暂被占用，请稍后再试 / Preview files busy. Try again shortly."
            elif win in (39, 112) or error.errno in (errno.ENOSPC, getattr(errno, "EDQUOT", -1)):
                detail = "生成坐标预览的磁盘空间或配额不足 / Insufficient storage or quota for coordinate preview."
            else:
                detail = "无法读写坐标预览，请核对本地存储 / Cannot read or write the preview. Check local storage."
            raise HTTPException(400, f"{detail} ({code})") from error
        return dict(file=file, stats=stats)


class Workspace:
    def __init__(self):
        self.work = threading.RLock()
        self.read_lock = threading.Lock()
        self.reads = {}
        self.files = OrderedDict()
        self.results = OrderedDict()
        self.indices = OrderedDict()
        self.memory = 0
        self.pending = None

    @staticmethod
    def fetch(store, key):
        if key not in store:
            raise HTTPException(410, "本次会话的输入已过期，请重新导入 / Reopen the input or saved project.")
        store.move_to_end(key)
        return store[key]

    def store(self, source):
        token = secrets.token_hex(16)
        self.files[token] = source
        self.memory += len(source.data)
        while len(self.files) > 420 or self.memory > 2 * MAX_TOTAL:
            self.memory -= len(self.files.popitem(last=False)[1].data)
        return dict(token=token, name=source.name, bytes=len(source.data), sha256=digest(source.data))

    @contextmanager
    def reading(self, token):
        """Progress is transient and contains no user paths, species or contents.

        Phase boundaries are cancellation points. The final check and the
        transition to non-cancellable presentation are atomic with respect
        to stop requests. Never evict a live project for a cancelled import.
        """
        if not token:
            yield None
            return
        with self.read_lock:
            if token in self.reads:
                raise HTTPException(409, "进度编号正在使用 / Read ID already in use.")
            status = self.reads[token] = dict(stage="queued", stopping=False, current=0, total=0)

        def tick(stage, current=0, total=0):
            with self.read_lock:
                if status["stopping"]:
                    raise HTTPException(
                        409, "已取消读取，原项目保持不变 / Read cancelled. Previous study retained."
                    )
                status.update(stage=stage, current=current, total=total)

        try:
            yield tick
        finally:
            with self.read_lock:
                del self.reads[token]

    def read_status(self, token, stop=False):
        with self.read_lock:
            status = self.reads.get(token)
            if not status:
                return {}
            if stop and status["stage"] != "commit":
                status["stopping"] = True
            return dict(status)

    def present(self, analysis, with_inputs=False, *, progress=None):
        if progress:
            progress("draw")
        scene = draw(analysis)
        key = secrets.token_hex(16)
        values = dict(id=key, summary=analysis.summary(), svg=scene.svg(True), targets=scene.targets)
        if progress:
            progress("commit")
        if with_inputs:
            study = analysis.study
            inputs = {name: self.store(value) for name, value in study.sources.items()}
            values["project"] = remap(study.project, {k: x["token"] for k, x in inputs.items()})
            values["sources"] = list(inputs.values())
        self.results[key] = analysis
        while len(self.results) > 5 or (
            len(self.results) > 1 and sum(x.study.weight for x in self.results.values()) > 1_200_000
        ):
            # Keep the last active view of each project as long as the same
            # size and weight limits allow. Otherwise one busy window can
            # evict another window's live project in just five view changes.
            newest = {id(item.study): k for k, item in self.results.items()}
            oldest = next(iter(self.results))
            stale = next((k for k, item in self.results.items() if newest[id(item.study)] != k), oldest)
            del self.results[stale]
        if self.pending and self.pending[0] not in self.results:
            self.pending = None
        return values

    def result(self, key):
        return self.fetch(self.results, key)


def install_evolution(app, charts, data_dir):
    cache = Workspace()
    tasks = LocalJobs(data_dir)
    remote = RemoteJobs(data_dir, app.state.profile_store)

    def manager(key):
        return remote if key.startswith("ssh_") else tasks

    app.state.evolution = cache
    router = APIRouter(prefix="/api/evolution", tags=["Comparative evolution"])

    def imported(raw, chain):
        with cache.work, user_errors():
            item, data = extract_result(raw, chain)
            item["receipt"] = {k: item[k] for k in ("engine", "chain", "parameters", "stats", "notes")}
            for key in ("calibrations", "matrix_sha256", "toolchain"):
                if key in item:
                    item["receipt"][key] = item[key]
            item["receipt"].update(outputs={k: digest(v.data) for k, v in data.items()}, job_sha256=digest(raw))
            Receipt.model_validate(item["receipt"])
            item["files"] = {k: cache.store(v) for k, v in data.items()}
            return item

    @router.post("/tasks/check")
    def check_tools():
        with user_errors():
            return tasks.probe()

    @router.post("/tasks/servers")
    def servers():
        with user_errors():
            return [{"id": p.id, "name": p.name} for p in app.state.profile_store.list_profiles()]

    @router.post("/tasks/history")
    def saved_tasks():
        with user_errors():
            return history(tasks.root)

    @router.post("/tasks/ssh-check")
    def ssh_check(req: Server):
        with user_errors():
            return remote.probe(req)

    @router.post("/tasks/ssh-run")
    def ssh_run(req: Submission):
        with user_errors():
            with cache.work:
                settings, inputs = prepare(req.task, lambda k: cache.fetch(cache.files, k))
            return remote.start(req, settings, inputs)

    @router.post("/tasks/prepare")
    def new_task(req: Task, run: bool = False):
        with cache.work, user_errors():
            settings, inputs = prepare(req, lambda k: cache.fetch(cache.files, k))
            if run:
                if req.template:
                    raise ValueError("Empty task template.")
                key = tasks.start(settings, inputs)
                return tasks.inspect(key)
            return charts.export_report("zip", lambda dst: kit(dst, settings, inputs))

    @router.post("/tasks/coordinates")
    def coordinates(req: Task):
        with cache.work, user_errors():
            return coordinate_export(charts, req, lambda k: cache.fetch(cache.files, k))

    @router.post("/tasks/family")
    def family(req: FamilyPlan):
        with user_errors():
            return charts.export_report("zip", lambda folder: family_kit(folder, req))

    @router.post("/tasks/{key}/status")
    def task_status(key: str, cancel: bool = False):
        with user_errors():
            return manager(key).inspect(key, cancel)

    @router.post("/tasks/{key}/download")
    def job_files(key: str):
        with user_errors():
            src = manager(key).output(key)
            return charts.export_report("zip", lambda folder: shutil.copyfile(src, folder / "results.zip"))

    @router.post("/tasks/{key}/use")
    def use_files(key: str, chain: int = Query(1, ge=1, le=2)):
        with user_errors():
            src = manager(key).output(key)
            if src.stat().st_size > MAX_RESULTS:
                raise ValueError("结果包过大，请单独导入结果文件 / Import individual results.")
            return imported(src.read_bytes(), chain)

    @router.post("/tasks/import")
    async def import_files(request: Request, chain: int = Query(1, ge=1, le=2)):
        raw = await binary_input(request, MAX_RESULTS)
        return await run_in_threadpool(imported, raw, chain)

    @router.get("/{key}/pan")
    def pan_matrix(key: str):
        """Transfer the full observed matrix, independent of active tree filters."""
        with cache.work, user_errors():
            analysis = cache.result(key)
            matrix = analysis.study.observed
            if matrix is None:
                raise HTTPException(422, "当前项目没有物种拷贝表 / No observed copy counts")
            if len(matrix.ids) > 150000 or len(matrix.names) > 200 or len(matrix.ids) * (1 + len(matrix.names)) > 2000000:
                raise HTTPException(413, "拷贝表过大 / Export a smaller set for gene content analysis")
            excluded = [n for n in matrix.names if n in analysis.out]
            if len(matrix.names) - len(excluded) < 2 or matrix.names[-1] == "Total":
                raise HTTPException(422, "请保留两个内群且末列不能名为 Total / Check ingroup and reserved Total column")
            header = "group_id"
            while header in matrix.names:
                header += "_"
            buf = io.StringIO()
            writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
            writer.writerow([header, *matrix.names])
            for gene, row in zip(matrix.ids, matrix.values):
                writer.writerow([gene, *row.tolist()])
            data = buf.getvalue()
            if len(data.encode("utf8")) > 18 * 1024**2:
                raise HTTPException(413, "拷贝表过大 / Table too large")
            return dict(primary=data, exclude="\n".join(excluded), demo=analysis.study.demo)

    @router.post("/from-pan")
    async def pan_copies(request: Request):
        raw = await binary_input(request, 24 * 1024**2)

        def prepare():
            with cache.work, user_errors():
                return cache.present(from_pan(raw), with_inputs=True)

        return await run_in_threadpool(prepare)

    @router.post("/demo", include_in_schema=False)
    def retired():
        raise HTTPException(410, "Synthetic demo retired. Use the verified /reference endpoint.")

    @router.post("/atlas")
    def atlas():
        from phytoflow.evolution.reference import atlas_bytes

        with cache.work, user_errors():
            analysis = restore(atlas_bytes())
            if not analysis.study.atlas:
                raise ValueError("请重新安装示例资源 / Unrecognized worked project.")
            return cache.present(analysis, with_inputs=True)

    @router.post("/reference")
    def reference():
        from phytoflow.plant_studies import asset
        with cache.work, user_errors():
            return cache.present(restore(asset("Brassicales.zip").read_bytes()),with_inputs=True)

    @router.post("/source")
    async def upload(request: Request, name: str = Query("input.tsv", max_length=240), annotation: bool = False):
        raw = await binary_input(request, MAX_SOURCE)

        def receive():
            with cache.work, user_errors():
                if not annotation or not raw.startswith(b"\x1f\x8b"):
                    text(raw)
                return cache.store(Source(name, raw))

        return await run_in_threadpool(receive)

    @router.post("/reads/{ticket}/status")
    async def read_status(ticket: str, stop: bool = False):
        # The worker has the project lock. Poll only the small status map.
        return cache.read_status(ticket, stop)

    @router.post("/analyse")
    def analyse(req: NewProject, read_id: ReadID = None):
        with cache.reading(read_id) as progress, cache.work, user_errors():
            inputs = {k: cache.fetch(cache.files, k) for k in req.project.references()}
            return cache.present(Study(req.project, inputs, progress=progress).analyse(req.view), progress=progress)

    @router.post("/open")
    async def open_archive(request: Request, read_id: ReadID = None):
        raw = await binary_input(request, MAX_PROJECT)

        def read():
            with cache.reading(read_id) as progress, cache.work, user_errors():
                return cache.present(restore(raw, progress=progress), with_inputs=True, progress=progress)

        return await run_in_threadpool(read)

    @router.post("/volumes")
    async def volume_index(request: Request, name: str = Query("", max_length=240)):
        raw = await binary_input(request, volumes.MAX_INDEX)
        with user_errors():
            index = volumes.Directory(raw, name)

        # A short list, independent of active projects. Keep blocking reads
        # off the event loop if another client is exporting a large study.
        def register():
            with cache.work:
                key = secrets.token_hex(16)
                cache.indices[key] = index
                while len(cache.indices) > 4:
                    cache.indices.popitem(last=False)
                return dict(id=key, **index.listing())

        return await run_in_threadpool(register)

    @router.post("/volumes/{ticket}/{row}")
    async def volume_open(ticket: str, row: int, request: Request, read_id: ReadID = None):
        raw = await binary_input(request, MAX_PROJECT)

        def read():
            with cache.reading(read_id) as progress, cache.work, user_errors():
                index = cache.fetch(cache.indices, ticket)
                return cache.present(index.open(row, raw, progress=progress), with_inputs=True, progress=progress)

        return await run_in_threadpool(read)

    @router.post("/{key}/extend")
    async def extend(key: str, request: Request, read_id: ReadID = None):
        raw = await binary_input(request, MAX_PROJECT)

        def inspect():
            with cache.reading(read_id) as progress, cache.work, user_errors():
                pending, summary = extensions.preview(cache.result(key), raw, progress=progress)
                if progress:
                    progress("commit")
                summary["ticket"] = secrets.token_hex(16)
                cache.pending = key, summary["ticket"], pending
                return summary

        return await run_in_threadpool(inspect)

    @router.post("/{key}/extend/{ticket}")
    def apply_extension(key: str, ticket: str, read_id: ReadID = None):
        with cache.reading(read_id) as progress, cache.work, user_errors():
            if not cache.pending or cache.pending[:2] != (key, ticket):
                raise HTTPException(410, "补算预览已过期，请重新选择文件 / Select the extension file again.")
            changes = cache.pending[2]
            result = cache.present(
                extensions.apply(cache.result(key), changes, progress=progress), with_inputs=True, progress=progress
            )
            cache.pending = None
            return result

    @router.post("/{key}/view")
    def view(key: str, req: View):
        with cache.work, user_errors():
            return cache.present(cache.result(key).study.analyse(req))

    @router.post("/{key}/blocks")
    def rows(
        key: str,
        query: str = Query("", max_length=200),
        page: int = Query(1, ge=1, le=50000),
        only_window: bool = False,
        sort: Literal["length", "ks", "input"] = "length",
    ):
        with cache.work, user_errors():
            return cache.result(key).block_rows(query, page, 20, only_window, sort)

    @router.post("/{key}/export")
    def export(key: str, req: Export):
        with cache.work, user_errors():
            s = cache.result(key)
            fmt = {
                "book": "pdf",
                "tree-one": "zip",
                "tree-list": "zip",
                "ks-compare": "html",
                "ks-all": "html",
            }.get(req.fmt, req.fmt)
            return charts.export_report(fmt, lambda dst: save(s, dst, req.fmt))

    @router.post("/{key}/projection")
    def supporting(
        key: str,
        comparison: str = Query(..., max_length=64),
        chrom: str = Query(..., max_length=64),
        left: int = Query(..., ge=1, le=10**12),
        right: int = Query(..., ge=1, le=10**12),
        page: int = Query(1, ge=1, le=50000),
    ):
        with cache.work, user_errors():
            s = cache.result(key)
            if not s.projection:
                raise ValueError("Missing reference comparison.")
            return s.projection.supporting(s, comparison, chrom, left, right, page)

    @router.post("/{key}/families")
    def families(
        key: str,
        branch: str = Query(..., max_length=9600),
        query: str = Query("", max_length=160),
        sign: Literal["changed", "all", "gain", "loss"] = "changed",
        page: int = Query(1, ge=1, le=15000),
        bh_only: bool = False,
    ):
        with cache.work, user_errors():
            a = cache.result(key)
            return a.study.matrix.page(branch, query, sign, page, bh_only=bh_only)

    app.include_router(router)
