"""Local, session-authenticated evidence comparison and bounded binary imports."""

from __future__ import annotations

import collections
import secrets
import threading
from contextlib import contextmanager
from pathlib import Path
from typing import Literal
from xml.etree.ElementTree import ParseError

from fastapi import APIRouter, HTTPException, Request
from pydantic import BaseModel, ConfigDict, Field, ValidationError
from starlette.concurrency import run_in_threadpool

from phytoflow.charts.io_parser import ParsedTable
from phytoflow.evidence.analysis import Inputs, Settings, Study
from phytoflow.evidence.inputs import MAX_FILE, parse_source
from phytoflow.evidence.report import (
    MAX_PROJECT,
    export_project,
    figure,
    restore_project,
    table_bytes,
)
from phytoflow.evidence.view import Gene, RowQuery, View

KINDS = {
    "fit": ("deg_results.tsv",),
    "matrix": ("tpm_matrix.tsv", "cpm_matrix.tsv"),
    "family": ("family_members.tsv", "physicochemical_table.tsv"),
}


class Compare(BaseModel):
    model_config = ConfigDict(extra="forbid")
    fits: list[str] = Field(min_length=1, max_length=3)
    matrix: str | None = None
    family: str | None = None
    settings: Settings


class FromJob(BaseModel):
    job_id: str
    artifact: str


class Export(View):
    fmt: Literal["zip", "pdf", "table", "svg"]


class Chart(BaseModel):
    chart: Literal["network_venn", "radial_heatmap", "volcano_plot"]
    common: bool = False
    tag: Literal["A", "B", "C"] = "A"
    pins: list[Gene] = Field(default_factory=list, max_length=24)


class Memory:
    """LRU snapshots. Raw file paths and user-supplied keys are never used for filesystem access."""

    def __init__(self):
        self.sources = collections.OrderedDict()
        self.studies = collections.OrderedDict()
        self.lock = threading.RLock()
        self.work = threading.BoundedSemaphore(2)

    def store(self, source):
        with self.lock:
            key = secrets.token_hex(16)
            self.sources[key] = source
            while (
                len(self.sources) > 24
                or sum(s.frame.size + len(s.frame) for s in self.sources.values()) > 13_000_000
            ):
                self.sources.popitem(last=False)
        return dict(token=key, **source.describe())

    def get(self, items, key):
        with self.lock:
            result = items.get(key)
            if result is None:
                raise HTTPException(410, "数据已过期，请重新载入 / Snapshot expired. Reload the inputs.")
            items.move_to_end(key)
            return result

    def compare(self, req, view=None):
        def source(k):
            return self.get(self.sources, k)

        if len(set(req.fits)) != len(req.fits):
            raise ValueError("请勿重复选用同一份结果 / Repeated fit.")
        inputs = Inputs(
            tuple(source(k) for k in req.fits),
            source(req.family) if req.family else None,
            source(req.matrix) if req.matrix else None,
        )
        study = Study(inputs, req.settings)
        page = study.page(view.page, **view.parameters(study)) if view else study.page()
        key = secrets.token_hex(16)
        with self.lock:
            self.studies[key] = study
            while len(self.studies) > 4 or sum(x.length for x in self.studies.values()) > 450_000:
                self.studies.popitem(last=False)
        return {"id": key, "summary": study.summary, "page": page}

    def load(self, inputs, settings, view=None):
        with self.lock:
            slots = {name: self.store(src) for name, src in inputs.sources().items()}
        req = Compare(
            fits=[slots[f"fit_{i + 1}"]["token"] for i in range(len(inputs.fits))],
            family=slots.get("family", {}).get("token"),
            matrix=slots.get("matrix", {}).get("token"),
            settings=settings,
        )
        return dict(slots=slots, view=view.model_dump() if view else None, **self.compare(req, view))

    def study(self, key):
        return self.get(self.studies, key)


@contextmanager
def user_errors():
    try:
        yield
    except ValidationError as exc:
        raise HTTPException(400, exc.errors(include_input=False)[0]["msg"]) from exc
    except (ValueError, TypeError, ParseError, OverflowError) as exc:
        raise HTTPException(400, str(exc)[:400]) from exc
    except OSError as exc:
        raise HTTPException(400, "文件读取或写入失败 / Check the file and available storage.") from exc


async def binary_input(request: Request, limit):
    size = request.headers.get("content-length")
    too_big = HTTPException(413, f"文件过大 / Limit {limit // (1024 * 1024)} MiB.")
    if size and (not size.isdecimal() or len(size) > 10 or int(size) > limit):
        raise too_big
    buf = bytearray()
    async for chunk in request.stream():
        if len(buf) + len(chunk) > limit:
            raise too_big
        buf.extend(chunk)
    if not buf:
        raise HTTPException(400, "文件为空 / File is empty.")
    return bytes(buf)


def install_evidence(app, jobs, charts, active_table, resolve_file):
    router = APIRouter(prefix="/api/evidence", tags=["Gene evidence"])
    cache = Memory()
    app.state.evidence = cache

    @router.post("/demo", include_in_schema=False)
    def retired():
        raise HTTPException(410, "Synthetic demo retired. Use the verified /reference endpoint.")

    @router.post("/reference")
    def reference():
        from phytoflow.plant_studies import evidence
        with user_errors():
            return cache.load(*evidence())

    @router.post("/source/{kind}")
    async def upload(
        kind: Literal["fit", "family", "matrix"],
        request: Request,
        name: str = "table.tsv",
        unit: Literal["TPM", "CPM", "unspecified"] = "unspecified",
        encoding: Literal["auto", "utf-8-sig", "gb18030", "utf-16"] = "auto",
    ):
        raw = await binary_input(request, MAX_FILE)

        def parse():
            with cache.work, user_errors():
                meta = {"unit": unit} if kind == "matrix" else {}
                return cache.store(parse_source(kind, name, raw, meta, encoding=encoding))

        return await run_in_threadpool(parse)

    @router.post("/project")
    async def open_project(request: Request):
        raw = await binary_input(request, MAX_PROJECT)

        def parse():
            with cache.work, user_errors():
                return cache.load(*restore_project(raw))

        return await run_in_threadpool(parse)

    @router.post("/from-job")
    def from_job(req: FromJob):
        kind = next((k for k, v in KINDS.items() if req.artifact in v), None)
        if not kind:
            raise HTTPException(400, "Unsupported result table.")
        job = jobs.get_job(req.job_id)
        if not job or job.status != "completed" or not job.local_work_dir:
            raise HTTPException(404, "Completed job not found.")
        path = resolve_file(Path(job.local_work_dir), active_table(job, req.artifact))
        config = job.config
        info = {"job_id": job.job_id, "demo": config.input_type == "demo"}
        if kind == "matrix":
            info["unit"] = "TPM" if req.artifact == "tpm_matrix.tsv" else "CPM"
        if kind == "fit":
            info.update(
                contrast=f"{config.treatment_group} / {config.control_group}",
                method=config.de_method,
                label=config.job_name[:40],
                lfc=config.log2fc_threshold,
                alpha=config.padj_threshold,
            )
        with cache.work, user_errors():
            with path.open("rb") as stream:
                raw = stream.read(MAX_FILE + 1)
            return cache.store(parse_source(kind, req.artifact, raw, info, encoding="utf-8-sig"))

    @router.post("/compare")
    def compare(req: Compare):
        with cache.work, user_errors():
            return cache.compare(req)

    @router.post("/{key}/rows")
    def page(key: str, params: RowQuery, page: int = 1, size: int = 25):
        with user_errors():
            return cache.study(key).page(page, max(1, min(100, size)), **params.model_dump())

    @router.post("/{key}/gene")
    def detail(key: str, body: dict[str, str]):
        with user_errors():
            return cache.study(key).detail(body.get("gene_id", ""))

    @router.post("/{key}/chart")
    def chart(key: str, req: Chart):
        with user_errors():
            study = cache.study(key)
            df, mapping, opts = study.for_workbench(req.chart, req.common, tag=req.tag, pins=req.pins)
            meta = {
                "settings": study.settings.model_dump(),
                "input_digests": {n: s.sha256 for n, s in study.inputs.sources().items()},
                "common": req.common if req.chart == "network_venn" else False,
                "demo": "demo" in study.summary["warnings"],
            }
            if req.chart == "volcano_plot":
                meta["tag"] = req.tag
            values = df.astype(object).where(df.notna(), "").astype(str)
            table = ParsedTable(
                values, f"evidence_{req.chart}.tsv", "utf-8", "\\t", source_kind="evidence", source_meta=meta
            )
            return {
                "chart_id": req.chart,
                "dataset": charts.store_dataset(table, req.chart),
                "mapping": mapping,
                "options": opts,
            }

    @router.post("/{key}/export")
    def export(key: str, req: Export):
        study = cache.study(key)

        def write(folder):
            if req.fmt == "table":
                dest = folder / "Evidence_selection.tsv"
                dest.write_bytes(table_bytes(req.table(study)))
                return dest
            if req.fmt in ("pdf", "svg"):
                figure(study, folder)
                return folder / ("Membership." + req.fmt)
            return export_project(study, folder, View.model_validate(req.model_dump(exclude={"fmt"})))

        with cache.work, user_errors():
            return charts.export_evidence(req.fmt, write)

    app.include_router(router)
