"""Bounded binary transport and live receipts for Linux, WSL and detached SSH jobs."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import zipfile

from phytoflow import __version__
from phytoflow.comparative.bridge import MAX_BYTES, unpack, workers
from phytoflow.comparative.tools import hash_file, need, save
from phytoflow.core.remote_ssh import _ssh_base_cmd
from phytoflow.evolution import remote
from .inputs import MAX_TRANSFER
from .models import JOB

NODE = Path(__file__).with_name("node.py")
LIMIT = 1024**2


class ConnectionLost(Exception):
    """Submission may have succeeded. Never repeat it on transport failure."""


def command(backend, profile, action, key, size=0, digest="-"):
    need(JOB.fullmatch(key) and action in {"probe", "launch", "poll", "cancel", "fetch"},
         "Invalid assembly operation / 无效组装操作")
    root = remote.validate(profile, "").remote_work_root if backend == "ssh" else "-"
    program = NODE.read_text(encoding="utf-8")
    args = ["python3", "-I", "-B", "-c", program, root, action, key, str(size), digest]
    if backend == "ssh":
        return _ssh_base_cmd(profile, connect_timeout=12) + [shlex.join(["nice", "-n", "10", *args])]
    if action in {"probe", "launch"}:
        args = ["nice", "-n", "10", *args]
    if backend == "wsl":
        need(sys.platform == "win32" and shutil.which("wsl.exe"),
             "Install Ubuntu-22.04 in WSL / 需要 Windows、WSL 和 Ubuntu-22.04")
        return ["wsl.exe", "-d", "Ubuntu-22.04", "--exec", *args]
    need(backend == "native" and sys.platform.startswith("linux") and shutil.which("python3"),
         "Native assembly requires Linux with Python 3.10+ / 本机组装需 Linux 与 Python 3.10+")
    return args


def _write_streams(pipe, envelope, files, stopped):
    """Bound memory and check the same bytes that cross the pipe, including the final block."""
    def check_stop():
        need(not stopped(), "Cancelled / 任务已取消")

    with envelope.open("rb") as src:
        while chunk := src.read(LIMIT):
            check_stop()
            pipe.write(chunk)
    for _, item in sorted(files.items()):
        check_stop()
        changed = "Staged file changed / 暂存输入已变更"
        need(item.path.is_file() and not item.path.is_symlink() and item.path.stat().st_size == item.size, changed)
        digest = hashlib.sha256()
        left = item.size
        with item.path.open("rb") as src:
            while left:
                check_stop()
                block = src.read(min(left, LIMIT))
                need(block, changed)
                digest.update(block)
                left -= len(block)
                if not left:
                    need(not src.read(1) and digest.hexdigest() == item.digest, changed)
                pipe.write(block)


def _run(cmd, folder, action, envelope, reply, *, files=None, stopped=lambda: False):
    env = dict(os.environ)
    if getattr(sys, "frozen", False):
        if env.get("LD_LIBRARY_PATH_ORIG"):
            env["LD_LIBRARY_PATH"] = env["LD_LIBRARY_PATH_ORIG"]
        else:
            env.pop("LD_LIBRARY_PATH", None)
    timeout = {"launch": 4 * 3600, "probe": 240, "fetch": 3600}.get(action, 60)
    limit = MAX_BYTES if action == "fetch" else LIMIT
    with tempfile.TemporaryFile(dir=folder) as errors:
        need(not stopped(), "Cancelled / 任务已取消")
        try:
            process = subprocess.Popen(cmd, stdin=subprocess.PIPE if envelope else subprocess.DEVNULL,
                                       stdout=reply, stderr=errors, env=env,
                                       creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        except OSError as exc:
            raise ConnectionLost("Unable to start Linux transport / 无法启动计算端连接") from exc
        problems = []
        abort = threading.Event()

        def write():
            try:
                with process.stdin as pipe:
                    _write_streams(pipe, envelope, files or {}, lambda: abort.is_set() or stopped())
            except Exception as exc:
                problems.append(exc)

        writer = None
        try:
            start = time.monotonic()
            cancelling = None
            if envelope:
                writer = threading.Thread(target=write, daemon=True, name="pf-assembly-upload")
                writer.start()
            while process.poll() is None:
                now = time.monotonic()
                if writer and writer.is_alive() and stopped():
                    # Normal EOF permits cleanup. Kill only a persistently blocked writer's peer.
                    cancelling = cancelling or now
                    if now - cancelling > 5:
                        raise ValueError("Cancelled / 任务已取消")
                if now - start > timeout:
                    raise ConnectionLost("Linux transport timed out / 连接超时")
                if os.fstat(reply.fileno()).st_size > limit or os.fstat(errors.fileno()).st_size > LIMIT:
                    raise ConnectionLost("Oversized transport response / 计算端响应超限")
                try:
                    process.wait(.2)
                except subprocess.TimeoutExpired:
                    continue
        finally:
            if process.poll() is None:
                abort.set()
                process.kill()
                process.wait()
            if writer and writer.ident is not None:
                writer.join(5)
        if writer and writer.is_alive():
            raise ConnectionLost("Input stream did not close / 输入传输未正常结束")
        if problems and isinstance(problems[0], ValueError):
            raise problems[0]
        if process.returncode:
            if process.returncode == 2:
                errors.seek(0)
                # Only surface the bounded, application-owned launcher message.
                detail = errors.read(420).decode("utf-8", "replace").strip().splitlines()
                if detail:
                    raise ValueError(detail[-1][:360])
            raise ConnectionLost("No valid response. Check the saved profile and host key / 请核对配置及主机密钥")
        if problems:
            raise ConnectionLost("Input transfer failed / 文件传输失败") from problems[0]
    size = os.fstat(reply.fileno()).st_size
    if not 0 < size <= limit:
        raise ConnectionLost("Invalid response length / 计算端返回长度异常")
    reply.seek(0)


def control(folder, backend, profile, action, *, envelope=None, dest=None, files=None, stopped=lambda: False):
    if envelope is not None:
        size = envelope.stat().st_size
        need(size <= MAX_BYTES, "Job envelope exceeds 1 GiB / 作业包过大")
        digest = hash_file(envelope)
    else:
        size, digest = 0, "-"
    cmd = command(backend, profile, action, folder.name, size, digest)
    with (dest.open("x+b") if dest else tempfile.TemporaryFile(dir=folder)) as reply:
        _run(cmd, folder, action, envelope, reply, files=files, stopped=stopped)
        if dest is not None:
            return
        try:
            response = json.loads(reply.read())
        except (UnicodeError, ValueError) as exc:
            raise ConnectionLost("Invalid response. Check Linux Python 3.10+ / 计算端返回无效") from exc
    if not isinstance(response, dict) or (action != "probe" and response.get("key") != folder.name):
        raise ConnectionLost("Unexpected task receipt / 任务回执不匹配")
    return response


def send(folder, settings, profile, files, action, stopped=lambda: False):
    need(action in {"probe", "launch"} and files and files.keys() == settings["inputs"].keys(),
         "Invalid input list / 传输清单不符")
    streams = {name: item.size for name, item in sorted(files.items())}
    need(sum(streams.values()) <= MAX_TRANSFER, "Combined inputs exceed 16 GiB / 输入合计超过 16 GiB")
    for name, item in files.items():
        meta = settings["inputs"][name]
        need(type(item.size) is int and 0 < item.size == meta["bytes"] and item.digest == meta["sha256"]
             and item.path.is_file() and not item.path.is_symlink() and item.path.stat().st_size == item.size,
             "Staged file changed / 暂存输入已变更")
    settings["input_streams"] = streams if action == "launch" else {}
    sources = workers(assembly=True)
    settings.update(workers={name: hash_file(p) for name, p in sources.items()},
                    launcher_sha256=hash_file(NODE), software_version=__version__)
    if profile is not None:
        need(settings["threads"] <= min(8, profile.max_threads), "Too many SSH threads / 超出线程限制")
        settings["load_guard_ratio"] = profile.load_guard_ratio
    config = folder / "job" / "settings.json"
    save(config, settings)
    with tempfile.TemporaryDirectory(dir=folder, prefix="transfer-") as temp:
        envelope = Path(temp) / "request.zip"
        with zipfile.ZipFile(envelope, "x", zipfile.ZIP_DEFLATED, compresslevel=2) as z:
            for name, p in sources.items():
                z.write(p, "code/" + name)
            z.write(config, "job/settings.json")
        need(not stopped(), "Cancelled / 任务已取消")
        return control(folder, settings["backend"], profile, action, envelope=envelope,
                       files=files if action == "launch" else None, stopped=stopped)


def receive(folder, settings, profile, receipt):
    with tempfile.TemporaryDirectory(dir=folder, prefix="receive-") as temp:
        archive = Path(temp) / "result.zip"
        control(folder, settings["backend"], profile, "fetch", dest=archive)
        need(0 < receipt["bytes"] == archive.stat().st_size <= MAX_BYTES
             and hash_file(archive) == receipt["sha256"], "Transfer digest mismatch / 结果回传校验失败")
        work = folder / "job"
        unpack(archive, work)
    state = json.loads((work / "run.json").read_bytes())
    need(state["key"] == folder.name and state["settings"] == settings and
         state["status"] in {"complete", "failed", "cancelled"}, "Unmatched receipt / 回执与请求不符")
    return state
