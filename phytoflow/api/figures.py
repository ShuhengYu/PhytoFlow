"""Bounded self-contained publications and native Save As for local data views."""
from __future__ import annotations

import threading

from fastapi import HTTPException, Request, Response
from pydantic import ValidationError
from starlette.concurrency import run_in_threadpool

from phytoflow.api.evidence import binary_input
from phytoflow.core.archive_data import digest, json_object
from phytoflow.research import figure_book as book, figure_drafts
from phytoflow.research.figure_svg import MAX_SVG, MIB, static_svg
from phytoflow.research.tables import check


def register(charts, name, data, fmt="zip"):
    def write(folder):
        dest = folder / name
        dest.write_bytes(data)
        return dest
    return charts.export_report(fmt, write)


def install_figures(app, charts, data_dir):
    gate = threading.BoundedSemaphore(1)
    limits = {"drafts": 42*MIB, "layout": MIB, "brief": 42*MIB, "image": 40*MIB, "check": MAX_SVG, "single": MAX_SVG, "reopen": book.MAX_ZIP, "webm": 80*MIB, "mp4": 80*MIB,
              "table": 3*MIB, **{k: 42*MIB for k in ("html", "zip", "svg", "slides")}}

    def serve(action, data):
        if action in ("reopen", "drafts"):
            saved = book.reopen(data) if action == "reopen" else figure_drafts.run(data_dir, data)
            if isinstance(saved, dict):
                return saved
            result = saved.model_dump()
            for item in result["items"]:
                item["hash"] = digest(item["svg"].encode())
                item["raster"] = "<image " in item["svg"]
            return result
        if action in ("check", "single"):
            figure = static_svg(data.decode("utf8"))
            raw = figure.xml()
            check(len(raw) <= MAX_SVG, "Figure exceeds 10 MiB / 图形过大")
            if action == "single":
                return register(charts, "PhytoFlow_Plot.svg", raw, "svg")
            return {"svg": raw.decode(), "hash": digest(raw), "raster": figure.raster}
        if action in ("mp4", "webm"):
            check((action == "webm" and data.startswith(b"\x1aE\xdf\xa3") and b"webm" in data[:256]) or
                  (action == "mp4" and data[4:8] == b"ftyp"), "Unrecognized video / 视频格式无效")
            return register(charts, "PhytoFlow_Slides."+action, data, action)
        if action == "image":
            # PNG is drawn on the local canvas from an already validated brief.
            from PIL import Image
            from io import BytesIO
            try:
                with Image.open(BytesIO(data), formats=["PNG"]) as image:
                    check(image.size in ((3360, 1890), (2480, 3508)), "Unexpected dimensions / 图解尺寸无效")
                    image.verify()
            except (SyntaxError, OSError, EOFError, Image.DecompressionBombError) as exc:
                raise ValueError("Invalid figure / 图解文件无效") from exc
            return register(charts, "PhytoFlow_Brief.png", data, "png")
        if action == "table":
            check(b"\x00" not in data and "\t" in data.decode("utf8"), "Expect a TSV / 请提供 TSV")
            return register(charts, "PhytoFlow_Selection.tsv", data, "table")
        project = book.Book.model_validate(json_object(data))
        if action == "layout":
            return book.brief_svg(project, preview=True)
        fmt = {"slides": "html", "brief": "svg"}.get(action, action)
        return charts.export_report(fmt, lambda folder: book.write_book(project, folder, action))

    @app.post("/api/figures/{action}")
    async def publish(action: str, request: Request, response: Response):
        if action not in limits:
            raise HTTPException(404)
        if not gate.acquire(False):
            raise HTTPException(429, "Export in progress / 正在生成图册，请稍后再试")
        response.headers["Cache-Control"] = "no-store"
        try:
            raw = await binary_input(request, limits[action])
            return await run_in_threadpool(serve, action, raw)
        except ValidationError as exc:
            err = exc.errors(include_input=False, include_url=False)[0]
            raise HTTPException(422, f"{err['loc']} · {err['msg']}") from exc
        except (OSError, KeyError, TypeError, UnicodeError, OverflowError, RecursionError) as exc:
            raise HTTPException(422, "Check local storage and the figure book / 请核对图册和本机空间") from exc
        except ValueError as exc:
            raise HTTPException(422, str(exc)[:300]) from exc
        finally:
            gate.release()
