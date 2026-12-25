"""Comparative workflow API. Jobs are explicit POST requests, never launched by importing an archive."""
from __future__ import annotations

from urllib.parse import unquote
import csv
import hashlib
import io
import json
import zipfile

from fastapi import APIRouter, Query, Request
from fastapi.responses import FileResponse, Response
from pydantic import Field
from phytoflow import __version__
from phytoflow.comparative import dosage, formats
from phytoflow.evolution.models import Model
from starlette.concurrency import run_in_threadpool
from phytoflow.api.evidence import binary_input, user_errors
from phytoflow.comparative.jobs import Jobs, Request as Submission
from phytoflow.comparative.pack import available
from phytoflow.comparative.results import inspect_results
from phytoflow.comparative.tools import INSTALL, REQUIRES, need


class Check(Model):
    text: str = Field(min_length=1, max_length=48*1024**2)
    unit: str = Field(default="", max_length=20)
    design: str = Field(default="", max_length=200000)


def export_loci(result):
    files={}
    for name,content in result["sources"].items():
        files["inputs/"+name+".tsv"]=content.encode()
    for name, rows in result["tables"].items():
        stream=io.StringIO(newline="")
        keys=list(dict.fromkeys(k for row in rows for k in row))
        w=csv.DictWriter(stream,fieldnames=keys,delimiter="\t",lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k:("NA" if v is None else json.dumps(v,ensure_ascii=False) if isinstance(v,dict) else v)
                        for k,v in row.items()})
        files["tables/"+name+".tsv"]=stream.getvalue().encode("utf-8")
    meta=dict(format="phytoflow.locus-analysis/1",version=__version__,parameters=result["parameters"],summary=result["summary"],
              sha256={name:hashlib.sha256(data).hexdigest() for name,data in files.items()})
    files["analysis.json"]=json.dumps(meta,ensure_ascii=False,indent=2,allow_nan=False).encode()
    buffer=io.BytesIO()
    with zipfile.ZipFile(buffer,"w",zipfile.ZIP_DEFLATED) as z:
        for name,data in files.items():
            z.writestr(name,data)
    return Response(buffer.getvalue(),media_type="application/zip",
                    headers={"Content-Disposition":"attachment; filename=PhytoFlow_loci.zip"})


def install_comparative(app, data_dir):
    from .comparative_depth import install_depth
    from .pan_prep import install_pan_prep
    from .syri_pair import install_syri_pair
    install_depth(app, data_dir)
    install_pan_prep(app, data_dir)
    install_syri_pair(app, data_dir)
    router = APIRouter(prefix="/api/comparative", tags=["Comparative workflows"])
    jobs = Jobs(data_dir, app.state.profile_store)
    app.state.comparative = jobs

    @router.get("/config")
    def config():
        with user_errors():
            return dict(examples=available(), tasks=REQUIRES, install=INSTALL,
                        defaults=Submission().model_dump(),
                        profiles=[dict(id=p.id, name=p.name, max_threads=p.max_threads)
                                  for p in app.state.profile_store.list_profiles()])

    @router.post("/jobs")
    def start(req: Submission):
        with user_errors():
            return jobs.submit(req)

    @router.post("/project-builder/preview")
    async def preview_project(request: Request, task: str, promoter_bp: int = 1000,
                              sv_flank_bp: int = 2000, sv_min_dp: int = 0, sv_min_gq: int = 0):
        from phytoflow.comparative.project_builder import preview
        with user_errors():
            req = Submission(source="upload", task=task, promoter_bp=promoter_bp, sv_flank_bp=sv_flank_bp,
                             sv_min_dp=sv_min_dp, sv_min_gq=sv_min_gq)
            data = await binary_input(request, 512 * 1024**2)
            return await run_in_threadpool(preview, jobs.root, req.portable(), data)

    @router.post("/upload")
    async def uploaded(request: Request):
        with user_errors():
            cfg = request.headers.get("X-PhytoFlow-Settings", "")
            need(0 < len(cfg) <= 16000, "Missing project settings")
            req = Submission.model_validate_json(unquote(cfg))
            need(req.source == "upload", "Select uploaded inputs")
            data = await binary_input(request, 512 * 1024**2)
            digest = request.headers.get("X-PhytoFlow-Preview")
            if digest is not None:
                need(digest == hashlib.sha256(data).hexdigest(),
                     "Project changed, preview again / 预览后项目有改动，请重新校验")
            return await run_in_threadpool(jobs.submit, req, data)

    @router.get("/jobs")
    def history():
        with user_errors():
            return jobs.history()

    @router.get("/jobs/{key}")
    def status(key: str, wait_seconds: int = Query(default=0, ge=0, le=120)):
        with user_errors():
            return jobs.status(key, wait_seconds=wait_seconds)

    @router.post("/jobs/{key}/cancel")
    def cancel(key: str):
        with user_errors():
            return jobs.cancel(key)

    @router.get("/jobs/{key}/table/{kind}")
    def rows(key: str, kind: str, skip: int = Query(0, ge=0), take: int = Query(100, ge=1, le=3000),
             focus: str = Query("", max_length=256)):
        with user_errors():
            need(jobs.status(key, False)["status"] == "complete", "Analysis incomplete")
            return inspect_results(jobs.path(key) / "job", kind, skip, take, focus)

    @router.get("/file/{key}/results.zip")
    def download(key: str):
        with user_errors():
            return FileResponse(jobs.download(key), media_type="application/zip", filename=key+".zip")

    @router.get("/jobs/{key}/neighborhood/{locus}")
    def neighborhood(key: str,locus: str):
        with user_errors():
            sites=json.loads(jobs.verified_locus_file(key,"micro",locus+".json"))
            return dict(sites=sites,svg=jobs.verified_locus_file(key,"micro",locus+".svg"))

    @router.get("/jobs/{key}/variation")
    def variation(key:str, item:str=Query("",max_length=12)):
        with user_errors():
            task=jobs.status(key,False)["task"]
            need(task in {"haplotype","sv"},"Select a variation project / 请选变异分析结果")
            name=item+".json" if item else "variation_index.json"
            return json.loads(jobs.verified_locus_file(key,task,name))

    @router.get("/jobs/{key}/locus-input")
    def transfer_loci(key: str):
        with user_errors():
            text=jobs.verified_locus_file(key,"absence","loci.tsv")
            dosage.analyze(dosage.Analysis(inputs={"loci":text}))
            return dict(text=text,sha256=hashlib.sha256(text.encode()).hexdigest())

    @router.get("/file/example/{example}.zip")
    def template(example: str):
        with user_errors():
            return FileResponse(jobs.template(example), media_type="application/zip",
                                filename="PhytoFlow_"+example+"_inputs.zip")

    @router.get("/formats")
    def formats_index():
        with user_errors():
            return formats.catalog()

    @router.get("/formats/{name}")
    def demo(name: str, full: bool=False):
        with user_errors():
            raw=formats.example(name).read_text(encoding="utf-8-sig")
            result=formats.check(name,raw,formats.SCHEMA[name]["unit"])
            if full:
                result["text"]=raw
            return result

    @router.get("/file/format/{name}")
    def sample(name: str):
        with user_errors():
            file=formats.example(name)
            formats.check(name,file.read_text(encoding="utf-8-sig"),formats.SCHEMA[name]["unit"])
            return FileResponse(file,media_type="application/octet-stream",filename=file.name)

    @router.post("/formats/{name}")
    def check(name: str, req: Check):
        with user_errors():
            if req.design:
                need(name=="counts","Only counts take a design")
                return formats.validate_counts(req.text,req.design,req.unit)
            return formats.check(name,req.text,req.unit)

    @router.post("/loci")
    def loci(req: dosage.Analysis, download: bool=False):
        with user_errors():
            need(sum(len(v) for v in req.inputs.values())<=48*1024**2, "Input limit 48 MiB")
            result=dosage.analyze(req)
            if download:
                return export_loci(result)
            result["sources"]={k:hashlib.sha256(text.encode()).hexdigest() for k,text in result["sources"].items()}
            return result

    app.include_router(router)
