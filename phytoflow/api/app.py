"""FastAPI local REST server powering the PhytoFlow desktop shell and browser mode."""

from __future__ import annotations

import platform
import secrets
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd
from fastapi import FastAPI, HTTPException, Request
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse
from fastapi.staticfiles import StaticFiles
from starlette.middleware.trustedhost import TrustedHostMiddleware

from phytoflow import __app_name__, __version__
from phytoflow.config import ProfileStore, ServerProfile, get_app_data_dir, get_bundle_root
from phytoflow.core.job_manager import JobManager
from phytoflow.core.local_engine import generate_synthetic_brassicaceae_demo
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


def _resolve_safe_job_file(job_root: Path, candidate: Path) -> Path:
    """Resolve candidate and enforce strict descendant regular-file containment within job_root (blocks symlink escapes)."""
    resolved_root = job_root.resolve()
    resolved = candidate.resolve()
    if resolved_root not in resolved.parents:
        raise HTTPException(status_code=403, detail="Access denied outside job workspace")
    if not resolved.exists() or not resolved.is_file():
        raise HTTPException(status_code=404, detail="Output file missing on disk")
    return resolved


def create_app(data_dir: Optional[Path] = None, api_token: Optional[str] = None) -> FastAPI:
    app = FastAPI(title=f"{__app_name__} API", version=__version__)
    app.add_middleware(TrustedHostMiddleware, allowed_hosts=["127.0.0.1", "localhost", "testserver"])

    if api_token:
        @app.middleware("http")
        async def _require_session_token(request: Request, call_next):
            path = request.url.path
            if path.startswith("/api/") and path != "/api/health":
                hdr = request.headers.get("X-PhytoFlow-Token", "")
                ok = bool(hdr) and secrets.compare_digest(hdr, api_token)
                # Allow SameSite=Strict HttpOnly cookie OR explicit ?token= for read-only artifact links
                # (needed when pywebview opens target="_blank" HTML reports/SVGs in the external system browser)
                if not ok and request.method == "GET" and "/file/" in path:
                    ck = request.cookies.get("phytoflow_token", "")
                    qt = request.query_params.get("token", "")
                    ok = (bool(ck) and secrets.compare_digest(ck, api_token)) or (
                        bool(qt) and secrets.compare_digest(qt, api_token)
                    )
                if not ok:
                    return JSONResponse(status_code=401, content={"detail": "Missing or invalid PhytoFlow session token"})
            resp = await call_next(request)
            if "/file/" in path:
                resp.headers["Referrer-Policy"] = "no-referrer"
                resp.headers["Cache-Control"] = "no-store"
            return resp

    resolved_data = data_dir or get_app_data_dir()
    profile_store = ProfileStore(resolved_data)
    plugin_registry = PluginRegistry()
    job_manager = JobManager(
        data_dir=resolved_data,
        profile_store=profile_store,
        plugin_registry=plugin_registry,
    )

    # Store managers on app.state for tests
    app.state.profile_store = profile_store
    app.state.plugin_registry = plugin_registry
    app.state.job_manager = job_manager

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

    @app.post("/api/demo/generate")
    def generate_demo() -> Dict[str, str]:
        demo_dir = resolved_data / "demo_brassicaceae"
        return generate_synthetic_brassicaceae_demo(demo_dir)

    @app.get("/api/jobs", response_model=List[JobState])
    def list_jobs() -> List[JobState]:
        return job_manager.list_jobs()

    @app.post("/api/jobs", response_model=JobState)
    def submit_job(config: JobConfig) -> JobState:
        return job_manager.submit_job(config)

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
    def deg_preview(job_id: str, limit: int = 50) -> Dict[str, object]:
        state = job_manager.get_job(job_id)
        if not state:
            raise HTTPException(status_code=404, detail="Job not found")
        raw_deg = Path(state.local_work_dir) / "results" / "deg_results.tsv"
        if not raw_deg.exists() and not raw_deg.is_symlink():
            return {"rows": []}
        deg_file = _resolve_safe_job_file(Path(state.local_work_dir), raw_deg)
        df = pd.read_csv(deg_file, sep="\t").head(limit)
        return {"rows": df.fillna("").to_dict(orient="records")}

    @app.get("/api/jobs/{job_id}/file/{output_key}")
    def get_output_file(job_id: str, output_key: str):
        state = job_manager.get_job(job_id)
        if not state:
            raise HTTPException(status_code=404, detail="Job not found")
        target = state.outputs.get(output_key)
        if not target:
            raise HTTPException(status_code=404, detail=f"Output key '{output_key}' not found")
        path = _resolve_safe_job_file(Path(state.local_work_dir), Path(target))
        return FileResponse(path)

    frontend_dir = get_bundle_root() / "frontend"
    if frontend_dir.exists():
        app.mount("/static", StaticFiles(directory=str(frontend_dir)), name="static")

        @app.get("/", response_class=HTMLResponse)
        def index() -> HTMLResponse:
            html_text = (frontend_dir / "index.html").read_text(encoding="utf-8")
            if api_token:
                meta_tag = f'<meta name="phytoflow-token" content="{api_token}" />\n</head>'
                html_text = html_text.replace("</head>", meta_tag, 1)
            resp = HTMLResponse(html_text)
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
