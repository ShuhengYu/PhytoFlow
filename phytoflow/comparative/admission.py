"""Shared Linux SSH admission policy for application-owned workers. Standard library only."""
from __future__ import annotations

from contextlib import contextmanager
import math
import os
from pathlib import Path
import stat


def capacity_guard(ratio, threads):
    """Check immediately before computation. Do not use a cached workstation reading."""
    if not (type(threads) is int and 1 <= threads <= 8 and type(ratio) in (int, float)
            and math.isfinite(ratio) and 0.2 <= ratio <= 2):
        raise ValueError("Invalid server limits / 远端最多 8 线程，请检查负载阈值")
    cpus = os.cpu_count()
    if not cpus or threads > cpus:
        raise ValueError("Check server CPU count / 服务器可用 CPU 数量不足或未知")
    load = os.getloadavg()[0]
    ceiling = cpus * ratio
    if not (math.isfinite(load) and 0 <= load < ceiling):
        raise ValueError(f"Server busy / 服务器负载过高或未知 ({load:.2f}, limit {ceiling:.2f})")
    return dict(cpus=cpus, load_1m=load, ceiling=ceiling)


@contextmanager
def heavy(root, ratio, threads):
    """Hold one nonblocking lock until all work ends. Never remove the lock inode."""
    import fcntl
    base = Path(root)
    if not base.is_absolute() or base != base.resolve(strict=True) or base == base.parent:
        raise ValueError("Unsafe job root / 任务根目录不可为链接或文件系统根目录")
    if os.getpriority(os.PRIO_PROCESS, 0) < 10:
        raise ValueError("SSH worker needs nice -n 10 / 远端作业需降低优先级")
    fd = os.open(base / ".phytoflow-heavy.lock",
                 os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW | os.O_NONBLOCK, 0o600)
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
            raise ValueError("Unsafe server lock / 远端任务锁异常")
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError("Another remote job is running / 远端已有重任务，请稍后再试") from exc
        yield capacity_guard(ratio, threads)
    finally:
        os.close(fd)
