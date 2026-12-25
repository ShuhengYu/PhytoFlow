"""FastAPI local REST server powering the PhytoFlow desktop shell and browser mode."""

from __future__ import annotations

import hashlib
import hmac
import os
import platform
import re
import secrets
import subprocess
import sys
from contextlib import asynccontextmanager
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd
from fastapi import FastAPI, HTTPException, Request
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel
from starlette.middleware.trustedhost import TrustedHostMiddleware

from phytoflow.core.de_table import read_de_table, significant
from phytoflow import __app_name__, __version__
from phytoflow.charts import BioChartManager, CHART_SPEC_MAP, get_demo_tsv
from phytoflow.charts.engine import JOB_ARTIFACT_CHARTS
from phytoflow.config import ProfileStore, ServerProfile, get_app_data_dir, get_bundle_root
from phytoflow.core.job_manager import JobManager
from phytoflow.core.models import (
    JobConfig,
    JobState,
    PlotCustomizeRequest,
    PluginManifest,
    PreflightReport,
    PreflightRequest,
)
from phytoflow.core.plugins import PluginRegistry
from phytoflow.core.preflight import run_preflight
from phytoflow.core.remote_ssh import probe_server
from phytoflow.api.evidence import install_evidence
from phytoflow.api.evolution import install_evolution
from phytoflow.api.comparative import install_comparative
from phytoflow.api.chart_restore import install_restore
from phytoflow.api.panel_composer import install_panel_composer
from phytoflow.api.figures import install_figures
from phytoflow.api.research import chart_input, install_research
from phytoflow.api.genome_qc import install_genome_qc
from phytoflow.api.assembly_pipe import install_assembly_pipe


def _resolve_safe_job_file(job_root: Path, candidate: Path) -> Path:
    """Resolve candidate and enforce strict descendant regular-file containment within job_root (blocks symlink escapes)."""
    resolved_root = job_root.resolve()
    resolved = candidate.resolve()
    if resolved_root not in resolved.parents:
        raise HTTPException(status_code=403, detail="Access denied outside job workspace")
    if not resolved.exists() or not resolved.is_file():
        raise HTTPException(status_code=404, detail="Output file missing on disk")
    return resolved


class ChartParseRequest(BaseModel):
    chart_id: Optional[str] = None
    filename: str = "table.tsv"
    content_text: Optional[str] = None
    content_b64: Optional[str] = None
    encoding: str = "auto"
    delimiter: str = "auto"
    sheet_name: Optional[str] = None
    source_kind: str = "upload"
    wgcna: bool = False
    research_table: bool = False


class AnchorImportRequest(BaseModel):
    format: str
    links: str
    coordinates: str


class ChartImportJobRequest(BaseModel):
    job_id: str
    artifact_name: str
    chart_id: Optional[str] = None


class ChartRenderRequest(BaseModel):
    chart_id: str
    dataset_id: str
    mapping: Dict[str, object] = {}
    options: Dict[str, object] = {}


_DOWNLOAD_PATH = re.compile(
    r"/api/(?:charts/file/[^/]+/[^/]+|jobs/[^/]+/file/[^/]+|"
    r"comparative/file/(?:example/[^/]+\.zip|format/[^/]+)|"
    r"(?:assembly-pipe|comparative(?:/depth|/pan-prep|/syri-pair)?)/file/[^/]+/results\.zip)"
)


class _ChartResponse(Response):
    """The file remains pinned until the last response byte or a client disconnect."""

    def __init__(self, manager, render_id, fmt, download):
        super().__init__()
        self.manager, self.render_id, self.fmt, self.download = manager, render_id, fmt, download

    async def __call__(self, scope, receive, send):
        with self.manager.borrow_file(self.render_id, self.fmt) as path:
            if not path:
                response = JSONResponse({"detail": "Rendered chart artifact not found"}, status_code=404)
            elif self.fmt == "html":
                from phytoflow.evolution.review import POLICY
                response = FileResponse(path, filename=path.name, headers={
                    "Content-Security-Policy": POLICY + "; sandbox; frame-ancestors 'none'",
                    "X-Content-Type-Options": "nosniff",
                })
            else:
                response = FileResponse(path, filename=path.name if self.download else None)
            await response(scope, receive, send)


def create_app(data_dir: Optional[Path] = None, api_token: Optional[str] = None) -> FastAPI:
    @asynccontextmanager
    async def lifespan(app):
        try:
            yield
        finally:
            try:
                app.state.b4_jobs.close()
            finally:
                app.state.panel_composer.close()

    app = FastAPI(title=f"{__app_name__} API", version=__version__, lifespan=lifespan)
    app.add_middleware(TrustedHostMiddleware, allowed_hosts=["127.0.0.1", "localhost", "testserver"])

    file_token = (
        hmac.new(api_token.encode("utf-8"), b"phytoflow-readonly-file", hashlib.sha256).hexdigest()[:32]
        if api_token
        else None
    )

    if api_token:
        @app.middleware("http")
        async def _require_session_token(request: Request, call_next):
            path = request.url.path
            if path.startswith("/api/") and path != "/api/health":
                hdr = request.headers.get("X-PhytoFlow-Token", "")
                ok = bool(hdr) and secrets.compare_digest(hdr, api_token)
                # Allow SameSite=Strict HttpOnly cookie OR dedicated read-only file_token (?token=)
                # ONLY for read-only artifact views (never exposes master API token in URLs)
                if not ok and request.method == "GET" and _DOWNLOAD_PATH.fullmatch(path):
                    ck = request.cookies.get("phytoflow_token", "")
                    qt = request.query_params.get("token", "")
                    ok = (
                        (bool(ck) and secrets.compare_digest(ck, api_token))
                        or (bool(qt) and file_token is not None and secrets.compare_digest(qt, file_token))
                    )
                if not ok:
                    return JSONResponse(status_code=401, content={"detail": "Missing or invalid PhytoFlow session token"})
            resp = await call_next(request)
            if "/file/" in path:
                resp.headers["Referrer-Policy"] = "no-referrer"
                resp.headers["Cache-Control"] = "no-store"
                ctype = (resp.headers.get("content-type") or "").lower()
                if "html" in ctype or "svg" in ctype:
                    # Isolate active HTML/SVG artifacts from app origin (no scripts, no same-origin)
                    resp.headers["Content-Security-Policy"] = "sandbox; default-src 'none'; img-src data:; style-src 'unsafe-inline'"
            return resp

    resolved_data = data_dir or get_app_data_dir()
    profile_store = ProfileStore(resolved_data)
    plugin_registry = PluginRegistry()
    job_manager = JobManager(
        data_dir=resolved_data,
        profile_store=profile_store,
        plugin_registry=plugin_registry,
    )
    chart_manager = BioChartManager(data_dir=resolved_data, session=True)

    # Store managers & derived read-only file token on app.state for tests
    app.state.profile_store = profile_store
    app.state.plugin_registry = plugin_registry
    app.state.job_manager = job_manager
    app.state.chart_manager = chart_manager
    app.state.file_token = file_token
    install_figures(app, chart_manager, resolved_data)

    @app.get("/api/health")
    def health() -> Dict[str, str]:
        return {
            "app": __app_name__,
            "version": __version__,
            "os": platform.platform(),
            "data_dir": str(resolved_data),
        }

    @app.get("/api/plugins", response_model=List[PluginManifest])
    def list_plugins() -> List[PluginManifest]:
        return plugin_registry.list_plugins()

    @app.get("/api/profiles", response_model=List[ServerProfile])
    def list_profiles() -> List[ServerProfile]:
        return profile_store.list_profiles()

    @app.post("/api/profiles", response_model=ServerProfile)
    def upsert_profile(profile: ServerProfile) -> ServerProfile:
        return profile_store.upsert(profile)

    @app.delete("/api/profiles/{profile_id}")
    def delete_profile(profile_id: str) -> Dict[str, bool]:
        if not profile_store.delete(profile_id):
            raise HTTPException(status_code=404, detail="Profile not found")
        return {"deleted": True}

    @app.post("/api/profiles/{profile_id}/probe")
    def probe_profile(profile_id: str) -> Dict[str, object]:
        profile = profile_store.get(profile_id)
        if not profile:
            raise HTTPException(status_code=404, detail="Profile not found")
        return probe_server(profile)

    @app.post("/api/preflight", response_model=PreflightReport)
    def preflight(req: PreflightRequest) -> PreflightReport:
        return run_preflight(req)

    @app.post("/api/demo/generate", include_in_schema=False)
    def legacy_demo():
        raise HTTPException(410, "Synthetic generator retired. See /api/comparative/formats.")

    @app.get("/api/jobs", response_model=List[JobState])
    def list_jobs() -> List[JobState]:
        return job_manager.list_jobs()

    @app.post("/api/jobs", response_model=JobState)
    def submit_job(config: JobConfig) -> JobState:
        try:
            return job_manager.submit_job(config)
        except (RuntimeError, ValueError) as exc:
            raise HTTPException(status_code=422, detail=str(exc)) from exc

    @app.get("/api/jobs/{job_id}", response_model=JobState)
    def get_job(job_id: str) -> JobState:
        state = job_manager.get_job(job_id)
        if not state:
            raise HTTPException(status_code=404, detail="Job not found")
        return state

    @app.get("/api/jobs/{job_id}/logs")
    def get_job_logs(job_id: str, tail: int = 200) -> Dict[str, str]:
        if not job_manager.get_job(job_id):
            raise HTTPException(status_code=404, detail="Job not found")
        return {"logs": job_manager.get_logs(job_id, tail_lines=tail)}

    @app.post("/api/jobs/{job_id}/cancel", response_model=JobState)
    def cancel_job(job_id: str) -> JobState:
        state = job_manager.cancel_job(job_id)
        if not state:
            raise HTTPException(status_code=404, detail="Job not found")
        return state

    @app.post("/api/jobs/{job_id}/reattach", response_model=JobState)
    def reattach_job(job_id: str) -> JobState:
        try:
            return job_manager.reattach_remote_job(job_id)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/jobs/{job_id}/replot")
    def replot(job_id: str, req: PlotCustomizeRequest) -> Dict[str, object]:
        try:
            return job_manager.replot_job(job_id, req)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.get("/api/jobs/{job_id}/deg-preview")
    def deg_preview(
        job_id: str,
        q: str = "",
        sort_by: str = "padj",
        sort_dir: str = "asc",
        only_sig: bool = False,
        lfc_min: Optional[float] = None,
        padj_max: Optional[float] = None,
        page: int = 1,
        page_size: int = 25,
        limit: Optional[int] = None,
    ) -> Dict[str, object]:
        state = job_manager.get_job(job_id)
        if not state:
            raise HTTPException(status_code=404, detail="Job not found")
        raw_deg = Path(state.local_work_dir) / "results" / "deg_results.tsv"
        if not raw_deg.exists() and not raw_deg.is_symlink():
            return {"rows": [], "total": 0, "total_all": 0, "page": 1, "page_size": page_size, "has_file": False}
        deg_file = _resolve_safe_job_file(Path(state.local_work_dir), raw_deg)
        try:
            df = read_de_table(deg_file)
        except pd.errors.EmptyDataError:
            return {"rows": [], "total": 0, "total_all": 0, "page": 1, "page_size": page_size, "has_file": True}
        except pd.errors.ParserError as exc:
            raise HTTPException(status_code=400, detail=f"Malformed DEG table: {exc}")
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
        total_all = int(len(df))
        if q.strip() and "gene_id" in df.columns:
            needle = q.strip().lower()
            df = df[df["gene_id"].astype(str).str.lower().str.contains(needle, regex=False)]
        if only_sig and {"log2FoldChange", "padj"}.issubset(df.columns):
            view = state.summary_metrics.get("view_thresholds") or {}
            if lfc_min is None:
                lfc_min = view.get("log2fc_threshold", state.config.log2fc_threshold)
            if padj_max is None:
                padj_max = view.get("padj_threshold", state.config.padj_threshold)
            df = df[significant(df, lfc_min, padj_max)]

        asc = sort_dir.lower() != "desc"
        if sort_by == "abs_lfc" and "log2FoldChange" in df.columns:
            df = df.assign(_abs_lfc=df["log2FoldChange"].abs()).sort_values("_abs_lfc", ascending=asc, na_position="last").drop(columns=["_abs_lfc"])
        elif sort_by in df.columns:
            df = df.sort_values(sort_by, ascending=asc, na_position="last")

        total = int(len(df))
        if limit is not None:
            page_df = df.head(max(1, min(limit, 500)))
            cur_page, cur_size = 1, len(page_df)
        else:
            cur_size = max(1, min(page_size, 200))
            cur_page = max(1, page)
            start = (cur_page - 1) * cur_size
            page_df = df.iloc[start : start + cur_size]

        page_df = page_df.replace([np.inf, -np.inf], np.nan).astype(object)
        records = page_df.where(page_df.notna(), None).to_dict(orient="records")
        return {
            "rows": records,
            "total": total,
            "total_all": total_all,
            "page": cur_page,
            "page_size": cur_size,
            "has_file": True,
        }

    @app.get("/api/jobs/{job_id}/family-table")
    def family_table(
        job_id: str,
        q: str = "",
        sort_by: str = "family_name",
        sort_dir: str = "asc",
        page: int = 1,
        page_size: int = 25,
    ) -> Dict[str, object]:
        state = job_manager.get_job(job_id)
        if not state:
            raise HTTPException(status_code=404, detail="Job not found")
        raw_tbl = Path(state.local_work_dir) / "results" / "physicochemical_table.tsv"
        if not raw_tbl.exists() and not raw_tbl.is_symlink():
            return {"rows": [], "total": 0, "total_all": 0, "page": 1, "page_size": page_size, "has_file": False}
        tbl_file = _resolve_safe_job_file(Path(state.local_work_dir), raw_tbl)
        try:
            # Literal IDs such as 001 and NA must agree with the evidence and chart views.
            df = pd.read_csv(tbl_file, sep="\t", keep_default_na=False,
                             dtype={key: str for key in ("gene_id", "family_name", "chrom", "transcript_id")})
        except pd.errors.EmptyDataError:
            return {"rows": [], "total": 0, "total_all": 0, "page": 1, "page_size": page_size, "has_file": True}
        except pd.errors.ParserError as exc:
            raise HTTPException(status_code=400, detail=f"Malformed family table: {exc}")
        total_all = int(len(df))
        if q.strip():
            needle = q.strip().lower()
            mask = pd.Series(False, index=df.index)
            for col in ("family_name", "gene_id", "chrom"):
                if col in df.columns:
                    mask = mask | df[col].astype(str).str.lower().str.contains(needle, regex=False)
            df = df[mask]
        asc = sort_dir.lower() != "desc"
        if sort_by in df.columns:
            df = df.sort_values(sort_by, ascending=asc, na_position="last")
        total = int(len(df))
        cur_size = max(1, min(page_size, 200))
        cur_page = max(1, page)
        start = (cur_page - 1) * cur_size
        page_df = df.iloc[start : start + cur_size].replace([np.inf, -np.inf], np.nan).astype(object)
        return {
            "rows": page_df.where(page_df.notna(), None).to_dict(orient="records"),
            "total": total,
            "total_all": total_all,
            "page": cur_page,
            "page_size": cur_size,
            "has_file": True,
        }

    @app.post("/api/jobs/{job_id}/open-folder")
    def open_job_folder(job_id: str) -> Dict[str, object]:
        state = job_manager.get_job(job_id)
        if not state:
            raise HTTPException(status_code=404, detail="Job not found")
        job_root = Path(state.local_work_dir).resolve()
        candidate = (job_root / "results").resolve() if (job_root / "results").exists() else job_root
        if candidate != job_root and job_root not in candidate.parents:
            raise HTTPException(status_code=403, detail="Access denied outside job workspace")
        if not candidate.exists() or not candidate.is_dir():
            raise HTTPException(status_code=404, detail="Job results folder not found")
        opened = False
        if not os.environ.get("PYTEST_CURRENT_TEST"):
            try:
                if sys.platform == "win32":
                    os.startfile(str(candidate))  # type: ignore[attr-defined]
                    opened = True
                elif sys.platform == "darwin":
                    subprocess.Popen(["open", str(candidate)])
                    opened = True
                else:
                    subprocess.Popen(["xdg-open", str(candidate)])
                    opened = True
            except Exception:
                opened = False
        return {"opened": opened, "path": str(candidate)}

    @app.get("/api/jobs/{job_id}/file/{output_key}")
    def get_output_file(job_id: str, output_key: str, download: int = 0):
        state = job_manager.get_job(job_id)
        if not state:
            raise HTTPException(status_code=404, detail="Job not found")
        target = state.outputs.get(output_key)
        if not target:
            raise HTTPException(status_code=404, detail=f"Output key '{output_key}' not found")
        path = _resolve_safe_job_file(Path(state.local_work_dir), Path(target))
        if download:
            return FileResponse(path, filename=path.name)
        return FileResponse(path)

    # ==================== BIOCHART GALLERY API (/api/charts/*) ====================

    @app.get("/api/charts/catalog")
    def charts_catalog() -> Dict[str, object]:
        catalog = chart_manager.get_catalog()
        folder = get_bundle_root() / "frontend" / "plant_cases"
        catalog["case_previews"] = sorted(f.stem for f in folder.glob("*.webp") if f.is_file())
        return catalog

    @app.post("/api/charts/demo/{chart_id}")
    def charts_load_demo(chart_id: str) -> Dict[str, object]:
        try:
            return chart_manager.load_demo(chart_id)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/charts/cases/{case_id}")
    def charts_load_case(case_id: str):
        try:
            return chart_manager.load_case(case_id)
        except ValueError as exc:
            raise HTTPException(status_code=404, detail=str(exc)) from exc

    @app.get("/api/charts/file/case/{case_id}")
    def charts_case_data(case_id: str):
        try:
            table = chart_manager.case_table(case_id)
        except ValueError as exc:
            raise HTTPException(status_code=404, detail=str(exc)) from exc
        return Response(
            content=table.df.to_csv(sep="\t", index=False, lineterminator="\r\n").encode("utf-8-sig"),
            media_type="text/tab-separated-values; charset=utf-8",
            headers={"Content-Disposition": f'attachment; filename="{table.filename}"'},
        )

    @app.get("/api/charts/file/study/{study}")
    def charts_study_data(study: str):
        try:
            archive = chart_manager.study_archive(study)
        except ValueError as exc:
            raise HTTPException(status_code=404, detail=str(exc)) from exc
        return Response(archive, media_type="application/zip", headers={
            "Content-Disposition": f'attachment; filename="PhytoFlow_{study}_inputs.zip"'
        })

    @app.post("/api/charts/parse")
    def charts_parse_table(req: ChartParseRequest) -> Dict[str, object]:
        try:
            if req.research_table:
                return chart_manager.parse_upload(
                    chart_id=req.chart_id,
                    filename=req.filename,
                    content_text=chart_input(req.chart_id, req.content_text),
                    delimiter="tab",
                    source_kind=req.source_kind,
                )
            return chart_manager.parse_upload(
                chart_id=req.chart_id,
                filename=req.filename,
                content_text=req.content_text,
                content_b64=req.content_b64,
                encoding=req.encoding,
                delimiter=req.delimiter,
                sheet_name=req.sheet_name,
                source_kind=req.source_kind,
                wgcna=req.wgcna,
            )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    def active_table(job, name):
        if name in ("deg_results.tsv", "enrichment_results.tsv"):
            selected = job.outputs.get(Path(name).stem)
            if selected:
                return Path(selected)
        return Path(job.local_work_dir) / "results" / name

    install_evidence(app, job_manager, chart_manager, active_table, _resolve_safe_job_file)
    install_evolution(app, chart_manager, resolved_data)
    install_comparative(app, resolved_data)
    install_restore(app, chart_manager)
    install_panel_composer(app, chart_manager)
    install_research(app, job_manager, _resolve_safe_job_file, resolved_data)
    genome_store = install_genome_qc(app, chart_manager)
    install_assembly_pipe(app, resolved_data, genome_store)

    @app.get("/api/charts/job-artifacts")
    def charts_job_artifacts() -> List[Dict[str, object]]:
        items: List[Dict[str, object]] = []
        for st in job_manager.list_jobs():
            if st.status != "completed" or not st.local_work_dir:
                continue
            job_root = Path(st.local_work_dir).resolve()
            res_dir = job_root / "results"
            if not res_dir.exists() or not res_dir.is_dir():
                continue
            artifacts: List[Dict[str, object]] = []
            for fname, rec_charts in JOB_ARTIFACT_CHARTS.items():
                cand = active_table(st, fname).resolve()
                if job_root in cand.parents and cand.exists() and cand.is_file():
                    artifacts.append({
                        "filename": fname,
                        "size_kb": round(cand.stat().st_size / 1024.0, 1),
                        "recommended_charts": rec_charts,
                    })
            if artifacts:
                items.append({
                    "job_id": st.job_id,
                    "job_name": st.config.job_name,
                    "plugin_id": st.config.plugin_id,
                    "artifacts": artifacts,
                })
        return items

    @app.post("/api/charts/import-job")
    def charts_import_job(req: ChartImportJobRequest) -> Dict[str, object]:
        st = job_manager.get_job(req.job_id)
        if not st or st.status != "completed" or not st.local_work_dir:
            raise HTTPException(status_code=404, detail="Completed job not found")
        if "/" in req.artifact_name or "\\" in req.artifact_name or ".." in req.artifact_name:
            raise HTTPException(status_code=403, detail="Invalid artifact filename")
        tree_file = req.chart_id == "annotated_tree" and req.artifact_name == "phylogeny.nwk"
        if not tree_file and not req.artifact_name.lower().endswith((".tsv", ".csv", ".txt", ".xlsx")):
            raise HTTPException(status_code=400, detail="Only tabular result files (.tsv/.csv/.txt/.xlsx) can be imported")
        raw_path = active_table(st, req.artifact_name)
        safe_path = _resolve_safe_job_file(Path(st.local_work_dir), raw_path)
        try:
            return chart_manager.import_job_file(
                job_id=st.job_id,
                job_name=st.config.job_name,
                file_path=safe_path,
                chart_id=req.chart_id,
            )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/charts/anchors")
    def charts_join_anchors(req: AnchorImportRequest):
        try:
            return chart_manager.load_anchors(req.format, req.links, req.coordinates)
        except (ValueError, TypeError) as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/charts/render")
    def charts_render(req: ChartRenderRequest) -> Dict[str, object]:
        try:
            return chart_manager.render_chart(
                chart_id=req.chart_id,
                dataset_id=req.dataset_id,
                mapping=req.mapping,
                options=req.options,
            )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.get("/api/charts/file/template/{chart_id}")
    def charts_download_template(chart_id: str):
        if chart_id not in CHART_SPEC_MAP:
            raise HTTPException(status_code=404, detail=f"Unknown chart '{chart_id}'")
        tsv = get_demo_tsv(chart_id)
        return Response(
            content=tsv.encode("utf-8-sig"),
            media_type="text/tab-separated-values; charset=utf-8",
            headers={"Content-Disposition": f'attachment; filename="{chart_id}_template.tsv"'},
        )

    @app.get("/api/charts/file/{render_id}/{fmt}")
    def charts_get_file(render_id: str, fmt: str, download: int = 0):
        if render_id.startswith("pv_"):
            data = None
            if fmt == "svg" and not download and re.fullmatch(r"pv_[0-9a-f]{24}", render_id):
                data = app.state.panel_composer.preview_bytes(render_id)
            if data is None:
                raise HTTPException(404, "Refresh the panel preview / 请刷新拼图预览")
            return Response(data, media_type="image/svg+xml", headers={
                "Cache-Control": "no-store", "Referrer-Policy": "no-referrer",
                "Content-Security-Policy": "sandbox; default-src 'none'; style-src 'unsafe-inline'",
                "X-Content-Type-Options": "nosniff",
            })
        return _ChartResponse(chart_manager, render_id, fmt, download)

    frontend_dir = get_bundle_root() / "frontend"
    if frontend_dir.exists():
        app.mount("/static", StaticFiles(directory=str(frontend_dir)), name="static")

        @app.get("/", response_class=HTMLResponse)
        def index() -> HTMLResponse:
            html_text = (frontend_dir / "index.html").read_text(encoding="utf-8")
            if api_token:
                meta_tag = (
                    f'<meta name="phytoflow-token" content="{api_token}" />\n'
                    f'<meta name="phytoflow-file-token" content="{file_token}" />\n'
                    "</head>"
                )
                html_text = html_text.replace("</head>", meta_tag, 1)
            resp = HTMLResponse(html_text)
            resp.headers["Cache-Control"] = "no-store"
            if api_token:
                resp.set_cookie(
                    key="phytoflow_token",
                    value=api_token,
                    httponly=True,
                    samesite="strict",
                    path="/",
                )
            return resp

    return app
