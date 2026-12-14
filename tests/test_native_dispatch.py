"""Exercise the native-check GTK poller without opening a window or loading GTK."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import sys
from threading import Event, Thread
from types import ModuleType, SimpleNamespace

import pytest


@pytest.fixture
def trace(monkeypatch):
    # Isolate the optional desktop dependency and avoid altering the pytest import path.
    root = Path(__file__).resolve().parents[1]
    path = root / "scripts/check_native.py"
    monkeypatch.setattr(sys, "path", sys.path[:])
    monkeypatch.setitem(sys.modules, "webview", ModuleType("webview"))
    import importlib.metadata

    version = importlib.metadata.version
    monkeypatch.setattr(
        importlib.metadata, "version", lambda k: "test" if k == "pywebview" else version(k)
    )
    spec = importlib.util.spec_from_file_location("native_check_for_tests", path)
    native = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(native)
    monkeypatch.setattr(native, "sys", SimpleNamespace(platform="linux"))

    class Panel:
        def __init__(self):
            self.calls = []

        def is_visible(self):
            return True

        def response(self, code):
            self.calls.append(code)

    panel = Panel()
    gtk = SimpleNamespace(
        Window=SimpleNamespace(list_toplevels=lambda: [panel]),
        FileChooserDialog=Panel,
        ResponseType=SimpleNamespace(CANCEL=-6, OK=-5),
    )
    glib = SimpleNamespace(PRIORITY_DEFAULT=0)
    mod = ModuleType("gi.repository")
    mod.Gtk, mod.GLib = gtk, glib
    monkeypatch.setitem(sys.modules, "gi", ModuleType("gi"))
    monkeypatch.setitem(sys.modules, "gi.repository", mod)
    return native, gtk, glib, panel


def test_a_late_gtk_poll_cannot_dismiss_the_next_dialog(trace):
    native, _, glib, panel = trace
    queue = []
    glib.idle_add = lambda call, **_: queue.append(call)
    assert not native.close_panel()
    assert len(queue) == 1
    assert not queue.pop()()
    assert panel.calls == []


def test_gtk_cancel_only_once(trace):
    native, _, glib, panel = trace
    glib.idle_add = lambda call, **_: call()
    assert native.close_panel()
    assert panel.calls == [-6]


def test_gtk_inflight_inspection_is_not_retried(trace):
    native, _, glib, panel = trace
    started = Event()
    jobs = []

    def inspect_panel():
        started.set()
        # Extend the in-flight action beyond the first poll deadline.
        Event().wait(0.03)
        panel.response(-6)
        return True

    def enqueue(callback, **kw):
        task = Thread(target=callback)
        jobs.append(task)
        task.start()
        assert started.wait(5)

    glib.idle_add = enqueue
    assert native._gtk_poll(glib, inspect_panel, timeout=0)
    for thread in jobs:
        thread.join(timeout=2)
        assert not thread.is_alive()
    assert panel.calls == [-6]


def test_callback_error_is_observable(trace):
    native, gtk, glib, _ = trace

    def fail():
        raise ValueError("cannot list panels")

    gtk.Window.list_toplevels = fail
    glib.idle_add = lambda call, **_: call()
    with pytest.raises(ValueError, match="cannot list panels"):
        native.close_panel()