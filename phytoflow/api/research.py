"""Authenticated, bounded table processing for the local workbench."""
import csv
import io
import json
import threading
from pathlib import Path

from fastapi import HTTPException, Request, Response
from pydantic import BaseModel, ConfigDict, Field, ValidationError
from starlette.concurrency import run_in_threadpool

from phytoflow.api.coexpression import install_fit
from phytoflow.api.figures import register
from phytoflow.api.rna_analysis import install_rna_analysis
from phytoflow.api.evidence import binary_input
from phytoflow.core.archive_data import DataArchive, json_object
from phytoflow.research.expression import comparisons, network
from phytoflow.research.genomes import assembly, families, pan, panfamily
from phytoflow.research.tables import Inputs, Report, label, table
from phytoflow.research.resources import snapshot
from phytoflow.research.placement import server_capacity

ANALYSES = {"assembly": assembly, "pan": pan, "panfamily": panfamily, "family": families,
            "rna": comparisons, "network": network}
LIMIT = 24 * 1024**2


def chart_input(chart_id, primary):
    """Project the full validated research table, without preview truncation or unrelated columns."""
    if chart_id == "assembly_nx":
        source, target, limit = ("assembly", "sequence", "length"), ("assembly", "contig", "length_bp"), 160_000
    elif chart_id == "ecdf":
        source, target, limit = ("species", "gene_id", "length_aa"), ("group", "gene_id", "value"), 80_000
    else:
        raise ValueError("Unsupported chart projection.")
    if not primary or len(primary.encode("utf-8")) > LIMIT:
        raise ValueError("Invalid or oversized research table.")
    fields, rows = table(primary, source, max_rows=limit)
    indices = [fields.index(k) for k in source]
    out = io.StringIO(newline="")
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(target)
    writer.writerows([row[i] for i in indices] for row in rows)
    return out.getvalue()


def analyse(kind, payload, export, native_charts=None):
    try:
        inputs = Inputs.model_validate_json(payload)
    except ValidationError as exc:
        first = exc.errors(include_input=False, include_url=False)[0]
        raise HTTPException(422, f"{first['loc']} · {first['msg']}") from exc
    if inputs.analysis and inputs.analysis != kind:
        raise HTTPException(422, "Restore inputs in the matching tab / 请在对应分析页恢复输入")
    inputs.analysis = kind
    if inputs.pan_options is not None and kind != "pan":
        raise HTTPException(422, "Pan-genome settings require the pan tab / 泛基因组选项仅用于泛基因组")
    report = Report(export)
    try:
        preview = ANALYSES[kind](inputs, report)
        result = report.finish(kind, inputs, preview)
        if export:
            if native_charts is not None:
                label = '_demo' if inputs.synthetic else ''
                return register(native_charts, f"PhytoFlow_{kind}{label}.zip", result)
            return Response(result, media_type="application/zip", headers={
                "Content-Disposition": f'attachment; filename="PhytoFlow_{kind}.zip"', "Cache-Control": "no-store"
            })
        return result
    except (ValueError, csv.Error) as exc:
        raise HTTPException(422, str(exc)[:350]) from exc
    finally:
        if report.archive:
            report.archive.close()


def restore_inputs(raw):
    """Open data only. ZIP tables, scripts and metadata cannot replace computed results."""
    selected = None
    if raw[:2] == b"PK":
        with DataArchive(raw, max_bytes=160 * 1024**2, max_entries=40) as archive:
            meta = json_object(archive.read("manifest.json", 1024**2))
            selected = meta.get("analysis")
            checksum = meta.get("sha256")
            if not isinstance(selected, str) or not isinstance(checksum, str):
                raise ValueError("Invalid analysis manifest / 分析清单无效")
            raw = archive.read("inputs.json", LIMIT, checksum)
    if len(raw) > LIMIT:
        raise ValueError("Maximum 24 MiB for inputs / 输入过大")
    try:
        data = Inputs.model_validate(json_object(raw))
    except ValidationError as exc:
        raise ValueError("Invalid inputs.json / 输入结构无效") from exc
    if data.analysis not in ANALYSES or (selected is not None and (
            data.analysis != selected or meta.get("synthetic") is not data.synthetic)):
        raise ValueError("Analysis mismatch / 分析类型或示例标记不一致")
    if data.public_case:
        # Retain measured presence/absence even if a changed table loses attribution.
        if data.public_case == data.analysis == "pan":
            data.matrix_type = "presence"
        try:
            data.public_source(data.analysis)
        except ValueError:
            data.public_case = ""
    return data.model_dump()


class CapacityCheck(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)
    profile_id: str = Field(min_length=1, max_length=150)


def install_research(app, manager, safe_file, data_dir):
    probing = threading.BoundedSemaphore(1)
    slot = threading.BoundedSemaphore(1)
    install_fit(app, data_dir, slot, LIMIT)
    install_rna_analysis(app, slot, LIMIT)

    @app.post("/api/research-transfer/restore")
    async def restore(request: Request, response: Response):
        response.headers["Cache-Control"] = "no-store"
        if not slot.acquire(False):
            raise HTTPException(429, "Workspace busy / 工作台正在计算，请稍后再试")
        try:
            raw = await binary_input(request, 64 * 1024**2)
            return await run_in_threadpool(restore_inputs, raw)
        except (ValueError, KeyError, OSError, TypeError) as exc:
            raise HTTPException(422, str(exc)[:240] if isinstance(exc, ValueError)
                                else "Invalid inputs / 输入无效") from exc
        finally:
            slot.release()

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

    @app.post("/api/research-transfer/capacity")
    async def capacity(request: Request, response: Response):
        response.headers["Cache-Control"] = "no-store"
        if not probing.acquire(False):
            raise HTTPException(429, "正在检查服务器 / Check in progress")
        try:
            probe = CapacityCheck.model_validate_json(await binary_input(request, 2048))
            return await run_in_threadpool(server_capacity, getattr(app.state, "profile_store", None), probe.profile_id)
        except ValidationError as exc:
            raise HTTPException(422, "请选择已保存的服务器 / Select a saved profile") from exc
        except (ValueError, KeyError, TypeError, OSError) as exc:
            raise HTTPException(422, str(exc)[:250] if isinstance(exc, ValueError)
                                else "检查失败，请核对服务器配置 / Check server settings") from exc
        finally:
            probing.release()

    @app.get("/api/research/resources")
    def resources(response: Response):
        response.headers["Cache-Control"] = "no-store"
        return snapshot(data_dir)

    @app.post("/api/research/{kind}")
    async def compare(kind: str, request: Request, export: bool = False, native: bool = False):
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
            charts = app.state.chart_manager if native and export else None
            return await run_in_threadpool(analyse, kind, body, export, charts)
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
