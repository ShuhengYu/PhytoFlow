"""Exercise the shared registry with the real REST, stream, export and native save boundaries."""
from __future__ import annotations

import asyncio
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import os
import threading
from types import SimpleNamespace
from zipfile import ZipFile

from fastapi.routing import APIRoute
from fastapi.testclient import TestClient
import matplotlib.pyplot as plt
import pytest

from phytoflow.api.app import _ChartResponse, create_app
from phytoflow.charts import engine, style
from phytoflow.main import _save_chart

API = "/api/panel-composer"
VECTOR = b'<svg viewBox="-5 0 100 60"><path d="M5 1 L22 33" stroke="#327166" fill="none"/></svg>'


def test_implicit_cjk_fallback_avoids_unmatched_variable_face(monkeypatch):
    from phytoflow.charts.composer.fonts import Fonts

    glyphs = SimpleNamespace(get_char_index=lambda code: int(code == ord("样")))
    thin = SimpleNamespace(family="Noto Sans SC", embedded=True, variable=True, substituted=True, font=glyphs)
    regular = SimpleNamespace(family="Microsoft YaHei", embedded=True, variable=False, substituted=False, font=glyphs)
    fonts = Fonts()
    monkeypatch.setattr(fonts, "candidates", lambda *_: iter((thin, regular)))
    assert list(fonts.runs("样", ["DejaVu Sans"])) == [(regular, "样")]
    assert list(fonts.runs("样", [thin.family])) == [(thin, "样")]
    monkeypatch.setattr(fonts, "candidates", lambda *_: iter((thin,)))
    assert list(fonts.runs("样", ["Arial"])) == [(thin, "样")]


def report(manager, data=b"sample"):
    def write(folder):
        file = folder / "report.svg"
        file.write_bytes(data)
        return file
    return manager.export_report("svg", write)["render_id"]


def demo(manager):
    dataset = manager.load_demo("rank_enrichment")
    result = manager.render_chart(chart_id="rank_enrichment", dataset_id=dataset["dataset_id"],
                                  mapping=dataset["suggested_mapping"], options={"dpi": 120})
    return {key: result[key] for key in ("render_id", "input_sha256")}


def preview(c, revision=1):
    response = c.post(API + "/sources/svg", content=VECTOR, headers={"Content-Type": "image/svg+xml"})
    assert response.status_code == 200
    src = response.json()["source_id"]
    data = dict(format="phytoflow.composer/1", revision=revision, page=dict(preset="double", width_mm=180, height_mm=140),
                grid=dict(rows=1, cols=2), labels=dict(font_family="DejaVu Sans"),
                panels=[dict(panel_id=p, source_id=src, row=0, col=i) for i, p in enumerate(("p1", "p2"))])
    res = c.post(API + "/preview", json=data)
    assert res.status_code == 200, res.text
    return res.json()


def test_combined_route_set_and_read_only_download_whitelist(tmp_path):
    app = create_app(data_dir=tmp_path, api_token="gate")

    def routes(router):
        for route in router.routes:
            if isinstance(route, APIRoute):
                for method in route.methods:
                    yield method + " " + route.path
            elif hasattr(route, "original_router"):
                yield from routes(route.original_router)

    items = list(routes(app.router))
    with TestClient(app) as c:
        assert len(items) == len(set(items)) == 174
        expected = "bf21ce11b6b6cd478bde5fb6716e9444ee43572b59be7cddafe9357173dad4db"
        assert hashlib.sha256("".join(s + "\n" for s in sorted(items)).encode()).hexdigest() == expected
        for p in (API + "/presets", API + "/sources/file", API + "/preview"):
            assert c.get(p, params={"token": app.state.file_token}).status_code == 401
        assert c.post("/api/charts/reopen", params={"token": app.state.file_token}).status_code == 401


def test_eviction_during_multi_file_read_uses_one_snapshot(tmp_path, monkeypatch):
    m = engine.BioChartManager(tmp_path)
    key = demo(m)["render_id"]
    before = m.snapshot_chart(key)
    assert set(before) == {"svg", "recipe", "zip", "table"}
    entered, finish = threading.Event(), threading.Event()
    original = engine._read_registered

    def pause(entry, limit):
        if not entered.is_set():
            assert m._lock.acquire(blocking=False)
            m._lock.release()
            entered.set()
            assert finish.wait(timeout=20)
        return original(entry, limit)

    monkeypatch.setattr(engine, "_read_registered", pause)
    with ThreadPoolExecutor(max_workers=1) as pool:
        reading = pool.submit(m.snapshot_chart, key)
        try:
            assert entered.wait(timeout=10)
            for i in range(41):
                report(m, str(i).encode())
            assert len(m._renders) == 40 and key not in m._renders
            assert (m.root / key).exists() and m.resolve_render_file(key, "svg") is None
            with pytest.raises(KeyError):
                m.snapshot_chart(key)
        finally:
            finish.set()
        assert reading.result(timeout=10) == before
    assert not (m.root / key).exists() and not m._readers
    with ZipFile(io.BytesIO(before["zip"])) as z:
        assert z.read("rank_enrichment.svg") == before["svg"]
        assert z.read("recipe.json") == before["recipe"]
        assert z.read("rank_enrichment_plot_data.tsv") == before["table"]


def test_same_length_changed_file_cannot_become_another_source(tmp_path):
    m = engine.BioChartManager(tmp_path)
    key = demo(m)["render_id"]
    file = m.resolve_render_file(key, "recipe")
    original = file.read_bytes()
    info = file.stat()
    file.write_bytes(original[:-1] + bytes([original[-1] ^ 1]))
    os.utime(file, ns=(info.st_atime_ns, info.st_mtime_ns))
    with pytest.raises(ValueError):
        m.snapshot_chart(key)
    assert not m._readers


def test_replaced_path_and_incomplete_snapshot_rejected(tmp_path):
    m = engine.BioChartManager(tmp_path)
    key = demo(m)["render_id"]
    file = m.resolve_render_file(key, "svg")
    original = file.rename(file.with_suffix(".orig"))
    if os.name != "nt":
        file.symlink_to(original)
        assert not m.resolve_render_file(key, "svg")
        with pytest.raises(ValueError):
            m.snapshot_chart(key)
        file.unlink()
    with pytest.raises(ValueError):
        m.snapshot_chart(key)
    assert not m.resolve_render_file(key, "svg") and not m._readers
    assert original.is_file()


def test_snapshot_size_cap_does_not_remove_standalone_chart(tmp_path, monkeypatch):
    m = engine.BioChartManager(tmp_path)
    key = demo(m)["render_id"]
    monkeypatch.setitem(engine._SNAPSHOT_LIMITS, "svg", 2)
    with pytest.raises(ValueError):
        m.snapshot_chart(key)
    assert not m._readers and m.resolve_render_file(key, "zip").is_file()


def test_evicted_report_remains_pinned_until_last_reader(tmp_path):
    m = engine.BioChartManager(tmp_path, max_renders=1)
    key = report(m)
    with m.borrow_file(key, "svg") as first:
        with m.borrow_file(key, "svg") as second:
            assert first == second
            report(m)
            assert m.resolve_render_file(key, "svg") is None
            assert first.read_bytes() == b"sample"
        assert first.is_file()
    assert not first.exists() and not m._retired


def test_closing_chart_session_defers_cleanup_to_reader(tmp_path):
    m = engine.BioChartManager(tmp_path, session=True)
    key = report(m)
    with m.borrow_file(key, "svg") as file:
        m.close()
        m.close()
        assert file.is_file() and not m.resolve_render_file(key, "svg")
    assert not m.root.exists()


def test_streaming_range_response_survives_eviction(tmp_path):
    m = engine.BioChartManager(tmp_path, max_renders=1)
    content = bytes(range(256))*1024
    key = report(m, content)
    sent = []

    async def send(message):
        sent.append(message)
        if message["type"] == "http.response.start":
            report(m)
        assert (m.root / key).is_dir()

    response = _ChartResponse(m, key, "svg", 1)
    scope = {"type": "http", "method": "GET", "asgi": {"spec_version": "2.4"},
             "headers": [(b"range", b"bytes=5-150000")]}
    asyncio.run(response(scope, None, send))
    assert sent[0]["status"] == 206
    assert b"attachment" in dict(sent[0]["headers"])[b"content-disposition"]
    assert b"".join(x.get("body", b"") for x in sent) == content[5:150001]
    assert not (m.root / key).exists()


def test_failed_client_send_releases_pin(tmp_path):
    m = engine.BioChartManager(tmp_path, max_renders=1)
    key = report(m)

    async def send(_):
        report(m)
        raise ConnectionResetError()

    with pytest.raises(ConnectionResetError):
        scope = {"type": "http", "method": "GET", "asgi": {"spec_version": "2.4"}, "headers": []}
        asyncio.run(_ChartResponse(m, key, "svg", 0)(scope, None, send))
    assert not (m.root / key).exists() and not m._readers


def test_native_copy_survives_eviction_in_chooser(tmp_path):
    m = engine.BioChartManager(tmp_path, max_renders=1)
    key = report(m, VECTOR)
    target = tmp_path / "chosen.svg"

    def choose(dialog, directory, save_filename):
        assert save_filename == "report.svg"
        report(m)
        assert not m.resolve_render_file(key, "svg") and (m.root / key).is_dir()
        return (str(target),)

    window = SimpleNamespace(create_file_dialog=choose)
    assert _save_chart(window, None, m, key, "svg")
    assert target.read_bytes() == VECTOR and not (m.root / key).exists()
    with pytest.raises(FileNotFoundError):
        _save_chart(window, None, m, key, "svg")


def test_preview_namespace_and_cross_session_rejection(tmp_path):
    a, b = [create_app(tmp_path, token) for token in ("one", "two")]
    with TestClient(a, headers={"X-PhytoFlow-Token": "one"}) as c, \
            TestClient(b, headers={"X-PhytoFlow-Token": "two"}) as other:
        p = preview(c)
        url = p["preview_file"]
        response = c.get(url)
        assert response.status_code == 200 and "sandbox" in response.headers["content-security-policy"]
        assert response.headers["cache-control"] == "no-store"
        assert c.get(url + "?download=1").status_code == 404
        assert other.get(url).status_code == 404
        assert c.get(url[:-3] + "png").status_code == 404
        assert c.post("/api/charts/reopen/" + p["preview_id"]).status_code == 404
        with pytest.raises(FileNotFoundError):
            _save_chart(None, None, a.state.chart_manager, p["preview_id"], "svg")
        for name in (p["preview_id"], report(a.state.chart_manager)):
            assert c.post(API + "/sources/chart", json=dict(render_id=name, input_sha256="0"*64)).status_code == 422
        src = demo(a.state.chart_manager)
        assert c.post(API + "/sources/chart", json=src).status_code == 200
        assert other.post(API + "/sources/chart", json=src).status_code == 404
    assert a.state.panel_composer.preview_bytes(p["preview_id"]) is None


def test_preview_budget_does_not_consume_shared_export_slots(tmp_path):
    app = create_app(tmp_path, "one")
    m = app.state.chart_manager
    with TestClient(app, headers={"X-PhytoFlow-Token": "one"}) as c:
        key = report(m)
        urls = [preview(c, i)["preview_file"] for i in range(3)]
        assert c.get(urls[0]).status_code == 404
        assert all(c.get(url).status_code == 200 for url in urls[1:])
        assert list(m._renders) == [key]
        assert c.get("/api/charts/file/" + key + "/svg").content == b"sample"


def test_svg_vectorizes_small_marks_and_restores_dense_settings():
    fig, ax = plt.subplots()
    try:
        small = ax.scatter([1, 2, 3], [2, 0, 1], rasterized=True)
        with style._vector_marks(fig):
            assert not small.get_rasterized()
        assert small.get_rasterized()
        dense = ax.scatter(range(5100), range(5100), rasterized=True)
        with style._vector_marks(fig):
            assert dense.get_rasterized() and small.get_rasterized()
        assert dense.get_rasterized()
    finally:
        plt.close(fig)
