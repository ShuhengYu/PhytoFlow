"""Bounded local RNA calculations. Fixed scripts only. Optional local WSL Rscript paths stay out of exports."""
from __future__ import annotations

import csv
import hashlib
import json
import sys

import numpy as np
import scipy
from fastapi import APIRouter, HTTPException, Request, Response
from pydantic import ValidationError
from starlette.concurrency import run_in_threadpool

from phytoflow import __version__
from phytoflow.api.evidence import binary_input
from phytoflow.api.figures import register
from phytoflow.research import design_models, gsea
from phytoflow.research.tables import Report

TASKS = {
    "gsea": (gsea.GseaInput, gsea.analyse, ("ranks", "sets")),
    "design": (design_models.DesignInput, design_models.analyse_design, ("counts", "design")),
    "trends": (design_models.TrendInput, design_models.analyse_trends, ("counts", "design")),
}


def _finish(report, kind, inputs, preview, charts):
    report.text_file("inputs.json", inputs.model_dump_json())
    archive = report.archive
    checksums = {name: hashlib.sha256(archive.read(name)).hexdigest() for name in archive.namelist()}
    manifest = dict(format="phytoflow.rna-analysis/1", analysis=kind, version=__version__, sha256=checksums,
                    python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__,
                    **{k: preview[k] for k in ("method", "method_zh", "metrics", "parameters",
                                               "input_sha256", "warnings")},
                    missing="NA means unavailable or not tested. See status columns.",
                    text_escape="Text starting with = + - @ is prefixed with an apostrophe in TSV files. "
                                "inputs.json retains the supplied table strings. Check before sharing.")
    if "r_backend" in preview:
        manifest["r_backend"] = preview["r_backend"]
    report.text_file("manifest.json", json.dumps(manifest, indent=2, ensure_ascii=False, allow_nan=False))
    archive.close()
    data = report.data.getvalue()
    name = f"PhytoFlow_{kind}.zip"
    if charts is not None:
        return register(charts, name, data)
    return Response(data, media_type="application/zip", headers={
        "Content-Disposition": f'attachment; filename="{name}"', "Cache-Control": "no-store"
    })


def run(kind, payload, export=False, charts=None):
    model, analyse, fields = TASKS[kind]
    try:
        inputs = model.model_validate_json(payload)
    except ValidationError as exc:
        first = exc.errors(include_input=False, include_url=False)[0]
        raise HTTPException(422, f"Invalid RNA settings / 参数无效 {first['loc']} · {first['msg']}"[:300]) from exc
    report = Report(export)
    try:
        result = analyse(inputs, report)
        result["parameters"] = inputs.model_dump(exclude=set(fields))
        result["input_sha256"] = {k: hashlib.sha256(getattr(inputs, k).encode()).hexdigest() for k in fields}
        if export:
            return _finish(report, kind, inputs, result, charts)
        return result
    except (ValueError, csv.Error) as exc:
        raise HTTPException(422, str(exc)[:350]) from exc
    finally:
        if report.archive:
            report.archive.close()


def install_rna_analysis(app, slot, limit):
    router = APIRouter(prefix="/api/rna-analysis", tags=["Local RNA analysis"])

    def endpoint(kind):
        async def analyse(request: Request, response: Response, export: bool = False, native: bool = False):
            response.headers["Cache-Control"] = "no-store"
            if not slot.acquire(False):
                raise HTTPException(429, "Workspace busy / 工作台正在计算，请稍后再试")
            try:
                payload = await binary_input(request, limit)
                charts = app.state.chart_manager if native and export else None
                return await run_in_threadpool(run, kind, payload, export, charts)
            finally:
                slot.release()
        return analyse

    for kind in TASKS:
        router.add_api_route("/" + kind, endpoint(kind), methods=["POST"], name="rna_" + kind)
    app.include_router(router)
