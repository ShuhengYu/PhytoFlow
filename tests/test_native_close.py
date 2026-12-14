"""The native save may finish before pywebview has delivered the JS result."""

import threading
from queue import Queue

from phytoflow.main import _GtkBridgeClose


class Window:
    def __init__(self, guard):
        self.guard = guard
        self.decisions = Queue()

    def destroy(self):
        self.decisions.put(self.guard.closing(self))


def active_reply(guard):
    entered = threading.Event()
    respond = threading.Event()

    def run():
        if guard.begin():
            entered.set()
            respond.wait(10)

    thread = threading.Thread(target=run, daemon=True)
    thread.start()
    assert entered.wait(3)
    return respond, thread


def test_idle_close_is_immediate_and_declines_new_dialogs():
    guard = _GtkBridgeClose()
    win = Window(guard)
    assert guard.closing(win)
    assert not guard.begin()
    assert win.decisions.empty()


def test_does_not_join_the_main_thread():
    guard = _GtkBridgeClose()
    assert guard.begin()
    assert guard.closing(Window(guard))


def test_busy_close_is_async_and_repeated_clicks_are_coalesced():
    guard = _GtkBridgeClose()
    win = Window(guard)
    go, worker = active_reply(guard)
    try:
        assert not guard.closing(win)
        assert not guard.closing(win)
        assert win.decisions.empty() and worker.is_alive()
    finally:
        go.set()
    assert win.decisions.get(timeout=3)
    assert not worker.is_alive() and win.decisions.empty()


def test_retry_checks_for_new_workers():
    guard = _GtkBridgeClose()
    win = Window(guard)
    first, a = active_reply(guard)
    assert not guard.closing(win)
    second, b = active_reply(guard)
    try:
        first.set()
        assert not win.decisions.get(timeout=3)
        assert not a.is_alive() and b.is_alive()
    finally:
        second.set()
    assert win.decisions.get(timeout=3)
    assert not b.is_alive()


def test_finished_replies_dont_delay_close():
    guard = _GtkBridgeClose()
    replies = [active_reply(guard) for i in range(3)]
    for go, worker in replies:
        go.set()
        worker.join(timeout=3)
        assert not worker.is_alive()
    assert guard.closing(Window(guard))


def test_concurrent_replies_must_both_be_delivered():
    guard = _GtkBridgeClose()
    win = Window(guard)
    a, one = active_reply(guard)
    b, two = active_reply(guard)
    try:
        assert not guard.closing(win)
        b.set()
        two.join(timeout=3)
        assert win.decisions.empty() and one.is_alive() and not two.is_alive()
    finally:
        a.set()
    assert win.decisions.get(timeout=3)