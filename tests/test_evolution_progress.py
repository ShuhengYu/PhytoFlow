"""Optional, ephemeral feedback during CPU-heavy imports. No global study identifiers."""

from concurrent.futures import ThreadPoolExecutor
from threading import Event

import pytest
from fastapi import HTTPException
from fastapi.testclient import TestClient

from phytoflow.api import evolution as routes
from phytoflow.api.app import create_app
from phytoflow.evolution import report
from legacy_evolution import simulated


def test_read_cancellation_points_do_not_outlive_request():
    ws = routes.Workspace()
    assert ws.read_status("missing", True) == {}
    with ws.reading(None) as cb:
        assert cb is None
    with ws.reading("first") as tick, ws.reading("second") as other:
        tick("pairs", 3, 14)
        before = ws.read_status("first")
        assert before == dict(stage="pairs", current=3, total=14, stopping=False)
        with pytest.raises(HTTPException) as err:
            with ws.reading("first"):
                pass
        assert err.value.status_code == 409
        assert ws.read_status("first", True)["stopping"] and before["stopping"] is False
        with pytest.raises(HTTPException, match="cancelled"):
            tick("commit")
        other("commit")
        assert not ws.read_status("second", True)["stopping"]
    assert ws.reads == {}


@pytest.fixture
def archive(tmp_path):
    return report.save(simulated(), tmp_path, "zip").read_bytes()


def test_read_feedback_does_not_change_exported_analysis(archive):
    events = []
    s = report.restore(archive, progress=lambda *item: events.append(item))
    assert s.summary() == report.restore(archive).summary()
    assert [x[0] for x in events if len(x) == 1][0] == "archive"
    n = len(s.samples)
    assert [item for item in events if item[0] == "pairs"] == [("pairs", i + 1, n) for i in range(n)]
    assert events[-1] == ("derive",)


def test_cancel_while_project_lock_is_held(tmp_path, archive, monkeypatch):
    start = Event()
    resume = Event()
    real = routes.restore

    def paused(raw, *, progress):
        progress("inputs", 9, 19)
        start.set()
        assert resume.wait(timeout=30)
        return real(raw, progress=progress)

    monkeypatch.setattr(routes, "restore", paused)
    app = create_app(tmp_path / "ui", api_token="test")
    r = "/api/evolution/"
    token = "a" * 32
    poll = r + "reads/" + token + "/status"
    try:
        with TestClient(app, headers={"X-PhytoFlow-Token": "test"}) as c, ThreadPoolExecutor(max_workers=2) as pool:
            from legacy_evolution import simulated
            assert c.post(r + "demo").status_code == 410
            before = app.state.evolution.present(simulated(), with_inputs=True)
            req = pool.submit(c.post, r + "open?read_id=" + token, content=archive)
            try:
                assert start.wait(timeout=20)
                status = pool.submit(c.post, poll).result(timeout=5).json()
                assert status == dict(stage="inputs", current=9, total=19, stopping=False)
                assert pool.submit(c.post, poll + "?stop=true").result(timeout=5).json()["stopping"]
            finally:
                resume.set()
            resp = req.result(timeout=20)
            assert resp.status_code == 409 and "cancelled" in resp.json()["detail"]
            assert c.post(poll).json() == {} and list(app.state.evolution.results) == [before["id"]]
            assert c.post(r + before["id"] + "/view", json=before["summary"]["view"]).is_success
            monkeypatch.setattr(routes, "restore", real)
            assert c.post(r + "open?read_id=invalid", content=archive).status_code == 422
            assert c.post(r + "open?read_id=" + token, content=b"bad").status_code == 400
            assert c.post(poll).json() == {}
            assert c.post(r + "open?read_id=" + token, content=archive).is_success
            assert c.post(r + "open", content=archive).is_success
            assert c.post(poll).json() == {}
    finally:
        app.state.chart_manager.close()
