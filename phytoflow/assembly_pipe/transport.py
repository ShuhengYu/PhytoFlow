"""Bounded binary transport and live receipts for Linux, WSL and detached SSH jobs."""
from __future__ import annotations

import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile

from phytoflow import __version__
from phytoflow.comparative.bridge import MAX_BYTES, unpack, workers
from phytoflow.comparative.tools import hash_file, need, save
from phytoflow.core.remote_ssh import _ssh_base_cmd
from phytoflow.evolution import remote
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
    if backend == "wsl":
        need(sys.platform == "win32" and shutil.which("wsl.exe"),
             "Install Ubuntu-22.04 in WSL / 需要 Windows、WSL 和 Ubuntu-22.04")
        return ["wsl.exe", "-d", "Ubuntu-22.04", "--exec", *args]
    need(backend == "native" and sys.platform.startswith("linux") and shutil.which("python3"),
         "Native assembly requires Linux with Python 3.10+ / 本机组装需 Linux 与 Python 3.10+")
    return args


def _run(cmd, folder, action, src, reply):
    env = dict(os.environ)
    if getattr(sys, "frozen", False):
        if env.get("LD_LIBRARY_PATH_ORIG"):
            env["LD_LIBRARY_PATH"] = env["LD_LIBRARY_PATH_ORIG"]
        else:
            env.pop("LD_LIBRARY_PATH", None)
    timeout = {"launch": 3600, "probe": 240, "fetch": 3600}.get(action, 60)
    limit = MAX_BYTES if action == "fetch" else LIMIT
    with tempfile.TemporaryFile(dir=folder) as errors:
        try:
            process = subprocess.Popen(cmd, stdin=src or subprocess.DEVNULL, stdout=reply, stderr=errors,
                                       env=env, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        except OSError as exc:
            raise ConnectionLost("Unable to start Linux transport / 无法启动计算端连接") from exc
        try:
            start = time.monotonic()
            while process.poll() is None:
                if time.monotonic() - start > timeout:
                    raise ConnectionLost("Linux transport timed out / 连接超时")
                if os.fstat(reply.fileno()).st_size > limit or os.fstat(errors.fileno()).st_size > LIMIT:
                    raise ConnectionLost("Oversized transport response / 计算端响应超限")
                try:
                    process.wait(.2)
                except subprocess.TimeoutExpired:
                    continue
        finally:
            if process.poll() is None:
                process.kill()
                process.wait()
        if process.returncode:
            if process.returncode == 2:
                errors.seek(0)
                # Only surface the bounded, application-owned launcher message.
                detail = errors.read(420).decode("utf-8", "replace").strip().splitlines()
                if detail:
                    raise ValueError(detail[-1][:360])
            raise ConnectionLost("No valid response. Check the saved profile and host key / 请核对配置及主机密钥")
    size = os.fstat(reply.fileno()).st_size
    if not 0 < size <= limit:
        raise ConnectionLost("Invalid response length / 计算端返回长度异常")
    reply.seek(0)


def control(folder, backend, profile, action, *, envelope=None, dest=None):
    if envelope is not None:
        size = envelope.stat().st_size
        need(size <= MAX_BYTES, "Job envelope exceeds 1 GiB / 作业包过大")
        digest = hash_file(envelope)
    else:
        size, digest = 0, "-"
    cmd = command(backend, profile, action, folder.name, size, digest)
    with (dest.open("x+b") if dest else tempfile.TemporaryFile(dir=folder)) as reply:
        if envelope is None:
            _run(cmd, folder, action, None, reply)
        else:
            with envelope.open("rb") as src:
                _run(cmd, folder, action, src, reply)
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
            for name, item in files.items():
                need(not stopped(), "Cancelled / 任务已取消")
                need(item.path.is_file() and not item.path.is_symlink() and
                     item.path.stat().st_size == item.size and hash_file(item.path) == item.digest,
                     "Staged file changed / 暂存输入已变更")
                if action == "launch":
                    z.write(item.path, "job/inputs/" + name,
                            compress_type=zipfile.ZIP_STORED if name.endswith(".gz") else None)
        need(not stopped(), "Cancelled / 任务已取消")
        return control(folder, settings["backend"], profile, action, envelope=envelope)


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
