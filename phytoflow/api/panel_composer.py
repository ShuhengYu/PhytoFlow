"""Protected, data-only API. Downloads use the application's existing file route."""

from __future__ import annotations

import asyncio
from contextlib import suppress
import threading

from fastapi import APIRouter, HTTPException, Request, Response
from starlette.concurrency import run_in_threadpool

from phytoflow.api.evidence import binary_input
from phytoflow.charts.composer.policy import (MAX_BUNDLE, MAX_SVG, MIB, ComposerError, LIMIT,
                                             REQUEST_CANCELLED, metadata, require)
from phytoflow.charts.composer.service import Composer, presets


async def _on_disconnect(request, event):
    # binary_input has already consumed the entire body. The next ASGI
    # message is the disconnect signal, with no timer or status polling.
    if (await request.receive())["type"] == "http.disconnect":
        event.set()


async def _protected(action, request, data):
    event = threading.Event()
    token = REQUEST_CANCELLED.set(event)
    watcher = asyncio.create_task(_on_disconnect(request, event))
    try:
        return await run_in_threadpool(action, data)
    finally:
        event.set()
        REQUEST_CANCELLED.reset(token)
        watcher.cancel()
        with suppress(asyncio.CancelledError):
            await watcher


async def _call(action, request=None, *, media="json"):
    try:
        args = []
        if isinstance(request, Request):
            content_type = request.headers.get("content-type", "").strip().lower()
            mime = content_type.partition(";")[0].strip()
            mimes, limit = {
                "json": ({"application/json"}, MIB),
                "svg": ({"image/svg+xml"}, MAX_SVG),
                "zip": ({"application/zip", "application/octet-stream", "application/x-zip-compressed"}, MAX_BUNDLE),
            }[media]
            require(mime in mimes and request.headers.get("content-encoding", "identity") == "identity" and
                    ("charset" not in content_type or request.headers.get("content-type", "").lower()
                     .replace(" ", "").endswith("charset=utf-8")), "content-type", "media")
            try:
                data = await binary_input(request, limit)
            except HTTPException as exc:
                if exc.status_code == 413:
                    raise ComposerError("limit", media, LIMIT, 413) from exc
                raise ComposerError("empty", media) from exc
            return await _protected(action, request, metadata(data) if media == "json" else data)
        elif request is not None:
            args.append(request)
        return await run_in_threadpool(action, *args)
    except ComposerError as exc:
        raise HTTPException(exc.status, exc.detail) from exc
    except (TypeError, ValueError, LookupError, ArithmeticError, RuntimeError, OSError) as exc:
        # Third-party exceptions may include a font path, raw markup or a data row.
        raise HTTPException(422, ComposerError("invalid", media).detail) from exc


def install_panel_composer(app, charts):
    router = APIRouter(prefix="/api/panel-composer", tags=["Panel composer"])
    session = Composer(charts)
    app.state.panel_composer = session

    @router.get("/presets")
    def get_presets():
        return presets()

    @router.post("/sources/chart")
    async def add_chart(request: Request):
        return await _call(session.add_chart, request)

    @router.post("/sources/svg")
    async def add_svg(request: Request):
        return await _call(session.add_svg, request, media="svg")

    @router.delete("/sources/{source_id}", status_code=204)
    async def release(source_id: str):
        await _call(session.delete, source_id)
        return Response(status_code=204)

    @router.post("/preview")
    async def preview(request: Request):
        return await _call(session.preview, request)

    @router.post("/export")
    async def export(request: Request):
        return await _call(session.export, request)

    @router.post("/reopen")
    async def reopen(request: Request):
        return await _call(session.reopen, request, media="zip")

    @router.post("/replay")
    async def replay(request: Request):
        return await _call(session.replay, request)

    app.include_router(router)
    return session
