"""Host-independent RAM tests for the desktop and the copied WGCNA worker."""
from pathlib import Path

import pytest

from phytoflow.research import compute_node as node
from phytoflow.research import resources


def linux(tmp_path, monkeypatch, text, *, limit=None, used=0):
    """Substitute only the kernel records. Disk access stays on pytest's filesystem."""
    monkeypatch.setattr(node.sys, "platform", "linux")
    mount = tmp_path / "group"
    mount.mkdir()
    proc = tmp_path / "proc"
    proc.write_text("0::/\n", encoding="ascii")
    if limit is not None:
        (mount / "memory.max").write_text(str(limit * 1024), encoding="ascii")
        (mount / "memory.current").write_text(str(used * 1024), encoding="ascii")
    original = node._cgroup_memory
    monkeypatch.setattr(node, "_cgroup_memory", lambda t, a: original(t, a, mount, proc))
    read_text = Path.read_text
    calls = []

    def read(path, *args, **kwargs):
        if path == Path("/proc/meminfo"):
            calls.append(path)
            return text
        return read_text(path, *args, **kwargs)

    monkeypatch.setattr(Path, "read_text", read)
    return calls


def test_failed_reader_does_not_consult_current_host(tmp_path, monkeypatch):
    calls = linux(tmp_path, monkeypatch, "MemTotal: 300 kB\nMemFree: 200 kB\n")

    def unavailable():
        raise OSError("unavailable")

    monkeypatch.setattr(resources, "memory", unavailable)
    info = resources.snapshot(tmp_path)
    assert info["total"] is info["available"] is None
    assert info["basis"] == "unknown" and not calls
    meta = {"genes": 130, "samples": 16, "settings": {"max_genes": 100, "edge_limit": 500}}
    plan = resources.fit_budget(meta, 1000, info)
    assert plan["verdict"] == "review" and "unknown_capacity" in plan["warnings"]
    assert plan["cap_at_headroom"] is None


@pytest.mark.parametrize("records,limit,used,expected,basis", [
    ("MemAvailable: 250 kB\nMemFree: 110 kB", None, 0, 250, "available"),
    ("MemAvailable: 0 kB\nMemFree: 110 kB", None, 0, 0, "available"),
    ("MemFree: 110 kB\nSwapFree: 998 kB", None, 0, 110, "free"),
    ("MemFree: 110 kB", 200, 10, 110, "free"),
    ("MemFree: 110 kB", 200, 140, 60, "free"),
    ("MemFree: 110 kB", 200, 230, 0, "free"),
    ("MemAvailable: 250 kB", 200, 120, 80, "available"),
    ("SwapFree: 500 kB", 200, 60, None, "unknown"),
], ids=["host", "zero-available", "wsl1", "free-below-limit", "limit-below-free",
        "exhausted", "limited-host", "no-ram-measurement"])
def test_linux_bounded_memory(tmp_path, monkeypatch, records, limit, used, expected, basis):
    linux(tmp_path, monkeypatch, "MemTotal: 300 kB\n" + records + "\n", limit=limit, used=used)
    for info in (node.capacity(tmp_path), resources.snapshot(tmp_path)):
        assert info["total"] == (limit or 300) * 1024
        assert info["available"] == (expected * 1024 if expected is not None else None)
        assert info["basis"] == basis
        if expected is not None:
            assert info["approximate"] == (basis == "free")


@pytest.mark.parametrize("text", [
    "MemTotal: 30 kB\nMemAvailable:\nMemFree: 12 kB",
    "MemTotal: 30 kB\nMemFree: -1 kB",
    "MemTotal: 30 kB\nMemFree: 36 kB",
    "MemTotal: 30 kB\nMemAvailable: 3 MB\nMemFree: 1 kB",
    "MemTotal: 30 kB\nMemAvailable: 32 kB\nMemFree: 1 kB",
    "MemFree: 9 kB",
], ids=["empty", "negative", "impossible-free", "wrong-unit", "impossible-available", "missing-total"])
def test_invalid_linux_memory_is_unknown(tmp_path, monkeypatch, text):
    linux(tmp_path, monkeypatch, text)
    info = node.capacity(tmp_path)
    assert info["available"] is None and info["basis"] == "unknown"
    assert info["disk"] is not None and info["cpus"]

