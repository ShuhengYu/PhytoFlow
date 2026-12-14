"""Authenticated, bounded table processing for the local workbench."""
import csv
import io
import json
import threading
from pathlib import Path

from fastapi import HTTPException, Request, Response
from pydantic import BaseModel, ConfigDict, ValidationError
from starlette.concurrency import run_in_threadpool

from phytoflow.api.coexpression import install_fit
from phytoflow.api.evidence import binary_input
from phytoflow.research.expression import comparisons, network
from phytoflow.research.genomes import assembly, families, pan
from phytoflow.research.tables import Inputs, Report, label, table
from phytoflow.research.resources import snapshot

ANALYSES = {"assembly": assembly, "pan": pan, "family": families, "rna": comparisons, "network": network}
LIMIT = 24 * 1024**2


def analyse(kind, payload, export):
    try:
        inputs = Inputs.model_validate_json(payload)
    except ValidationError as exc:
        first = exc.errors(include_input=False, include_url=False)[0]
        raise HTTPException(422, f"{first['loc']} · {first['msg']}") from exc
    if inputs.analysis and inputs.analysis != kind:
        raise HTTPException(422, "Restore inputs in the matching tab / 请在对应分析页恢复输入")
    inputs.analysis = kind
    report = Report(export)
    try:
        preview = ANALYSES[kind](inputs, report)
        result = report.finish(kind, inputs, preview)
        if export:
            return Response(result, media_type="application/zip", headers={
                "Content-Disposition": f'attachment; filename="PhytoFlow_{kind}.zip"', "Cache-Control": "no-store"
            })
        return result
    except (ValueError, csv.Error) as exc:
        raise HTTPException(422, str(exc)[:350]) from exc
    finally:
        if report.archive:
            report.archive.close()


def install_research(app, manager, safe_file, data_dir):
    slot = threading.BoundedSemaphore(1)
    install_fit(app, data_dir, slot, LIMIT)

    @app.post("/api/research-transfer/evidence")
    async def evidence(request: Request):
        if not slot.acquire(False):
            raise HTTPException(429, "Workspace busy / 工作台正在计算，请稍后再试")
        try:
            payload = await binary_input(request, LIMIT)
            return await run_in_threadpool(transfer, payload)
        finally:
            slot.release()

    @app.get("/api/research/rna/{job_id}")
    def counts(job_id: str, response: Response):
        job = manager.get_job(job_id)
        if not job or job.config.plugin_id != "plant-rnaseq" or job.status != "completed":
            raise HTTPException(404, "Completed RNA job required / 需要已完成的转录组任务")
        root = Path(job.local_work_dir)
        path = safe_file(root, root / "results/counts_matrix.tsv")
        groups = safe_file(root, root / "results/sample_groups.json")
        if path.stat().st_size > 22 * 1024**2 or groups.stat().st_size > 128 * 1024:
            raise HTTPException(413, "RNA inputs too large / 请拆分计数表")
        try:
            matrix = path.read_text(encoding="utf-8-sig")
            mapping = json.loads(groups.read_text(encoding="utf-8-sig"))
            columns, _ = table(matrix, max_width=201)
            if not isinstance(mapping, dict) or set(mapping) != set(columns[1:]):
                raise ValueError("Sample mismatch")
            output = io.StringIO()
            writer = csv.writer(output, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample", "condition"])
            for name in columns[1:]:
                writer.writerow([name, label(mapping[name])])
            response.headers["Cache-Control"] = "no-store"
            return dict(primary=matrix, secondary=output.getvalue(), control=job.config.control_group,
                        demo=job.config.input_type == "demo")
        except (ValueError, TypeError, csv.Error, OSError) as exc:
            raise HTTPException(422, "Invalid count matrix or sample groups / 计数与样本表不匹配") from exc

    @app.get("/api/research/resources")
    def resources(response: Response):
        response.headers["Cache-Control"] = "no-store"
        return snapshot(data_dir)

    @app.post("/api/research/{kind}")
    async def compare(kind: str, request: Request, export: bool = False):
        if kind not in ANALYSES:
            raise HTTPException(404, "Unknown analysis")
        if not slot.acquire(False):
            raise HTTPException(429, "Workspace busy / 工作台正在计算，请稍后再试")
        try:
            body = bytearray()
            async for chunk in request.stream():
                if len(body) + len(chunk) > LIMIT:
                    raise HTTPException(413, "Maximum 24 MiB / 请按项目拆分大表")
                body.extend(chunk)
            return await run_in_threadpool(analyse, kind, body, export)
        finally:
            slot.release()

    @app.get("/api/research/family/{job_id}")
    def family_members(job_id: str, species: str):
        job = manager.get_job(job_id)
        if not job or job.config.plugin_id != "plant-gene-family" or job.status != "completed":
            raise HTTPException(404, "Completed family job required / 需要已完成的家族任务")
        root = Path(job.local_work_dir)
        path = safe_file(root, root / "results" / "physicochemical_table.tsv")
        if path.stat().st_size > 12 * 1024**2:
            raise HTTPException(413, "Table exceeds 12 MiB")
        try:
            source = path.read_text(encoding="utf-8-sig")
            species = label(species.strip())
            header, rows = table(source, ["gene_id", "length_aa"])
            fields = ["gene_id", "length_aa", "pi", "mw_kda", "chrom"]
            output = io.StringIO()
            writer = csv.writer(output, delimiter="\t", lineterminator="\n")
            if len(source.strip().splitlines()) > 1:
                for row in rows:
                    writer.writerow([species, *(row[header.index(k)] if k in header else "" for k in fields)])
            return {"rows": output.getvalue(), "demo": job.config.input_type == "demo"}
        except (ValueError, csv.Error, OSError) as exc:
            raise HTTPException(422, "Invalid family output / 成员表读取失败") from exc

class Transfer(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)
    rna: Inputs
    condition: str
    family: Inputs | None = None
    species: str = ""


def transfer(payload):
    try:
        data = Transfer.model_validate_json(payload)
        family, matched, total = None, 0, 0
        if data.family is not None:
            if data.family.synthetic != data.rna.synthetic:
                raise ValueError("Do not mix demo and real tables / 示例与实际数据不能混用")
            families(data.family, Report())
            header, records = table(data.family.primary)
            keep = ["gene_id", "length_aa", *[k for k in ("pi", "mw_kda", "chrom") if k in header]]
            indices = [header.index(k) for k in keep]
            source = [[row[i] for i in indices] for row in records if row[header.index("species")] == data.species]
            total = len(source)
            if not total:
                raise ValueError("No members in selected reference / 所选参考没有成员")
            buffer = io.StringIO()
            writer = csv.writer(buffer, delimiter="\t", lineterminator="\n")
            writer.writerow(keep)
            writer.writerows(source)
            family = buffer.getvalue()
        frame = comparisons(data.rna, Report(), data.condition)
        if family:
            matched = len(set(frame["gene_id"]) & {row[0] for row in source})
            if not matched:
                raise ValueError("Zero exact gene ID matches / 基因 ID 完全不匹配，请核对参考版本或映射表")
        return dict(fit=frame.to_csv(sep="\t", index=False, lineterminator="\n", na_rep="NA"),
                    family=family, total=total, matched=matched, count=len(frame))
    except ValidationError as exc:
        err = exc.errors(include_input=False, include_url=False)[0]
        raise HTTPException(422, f"{err['loc']} · {err['msg']}") from exc
    except (ValueError, csv.Error) as exc:
        raise HTTPException(422, str(exc)[:350]) from exc
