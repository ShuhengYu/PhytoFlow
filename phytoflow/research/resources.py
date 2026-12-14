"""Best-effort snapshot of the host, independent of external executables."""
import os
import shutil
import sys
from pathlib import Path


def memory():
    if sys.platform == "win32":
        import ctypes

        class Status(ctypes.Structure):
            _fields_ = [("length", ctypes.c_uint32), ("load", ctypes.c_uint32),
                        ("total", ctypes.c_uint64), ("available", ctypes.c_uint64),
                        ("other", ctypes.c_uint64 * 5)]

        status = Status()
        status.length = ctypes.sizeof(Status)
        if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
            return status.total, status.available
        return None, None
    if sys.platform.startswith("linux"):
        info = {}
        for row in Path("/proc/meminfo").read_text(encoding="ascii").splitlines():
            key, value = row.split(":", 1)
            if key in {"MemTotal", "MemAvailable"}:
                info[key] = int(value.split()[0]) * 1024
        return info.get("MemTotal"), info.get("MemAvailable")
    return os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE"), None


def snapshot(data_dir):
    try:
        total, available = memory()
    except (OSError, ValueError, AttributeError, KeyError):
        total, available = None, None
    try:
        free = shutil.disk_usage(data_dir).free
    except OSError:
        free = None
    return dict(cpus=os.cpu_count(), total=total, available=available, disk=free,
                hmmsearch=bool(shutil.which("hmmsearch")))
