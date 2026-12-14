"""Explicit remote analysis using existing PhytoFlow server profiles and SSH host checks.

Only the application's own task kit is staged. No command or destination comes from an
imported project. A remote outage is an unknown outcome, never a reason to submit again.
"""

from __future__ import annotations

import json
import re
import secrets
import shlex
import subprocess
import tempfile
import threading
import time
from pathlib import Path, PurePosixPath

from pydantic import Field

from phytoflow.core import remote_ssh as ssh
from phytoflow.core.archive_data import digest, json_object

from .jobs import MAX_RESULTS, Task, metadata, saved, task_files, verified, write_terminal
from .models import Model
from .text import check
from .worker import STALE_SECONDS, TOOLS, requirements

PROBE = """
import json,os,shutil,sys
available = {x:bool(shutil.which(x)) for x in sys.argv[1:]}
print(json.dumps(dict(tools=available,python=list(sys.version_info[:2]),
                      cpus=os.cpu_count() or 1,load=os.getloadavg()[0])))
"""

# Keep detached status separate from the SSH session and from process IDs supplied by a client.
CREATE = """
import sys,os,pathlib
os.umask(0o077)
pathlib.Path(sys.argv[1]).mkdir(mode=0o700,parents=True,exist_ok=False)
print('{}')
"""

LAUNCH = """
import sys,pathlib,os,subprocess,json,time
os.umask(0o077)
p=pathlib.Path(sys.argv[1])
os.chdir(p)
with open("started","x") as f:
    f.write(str(time.time()))
with open("run.log","xb") as log:
    proc=subprocess.Popen([sys.executable,"-I","-u","run_analysis.py"],stdin=subprocess.DEVNULL,
             stdout=log,stderr=log,start_new_session=True)
print(json.dumps(dict(started=True)))
"""

STATUS = """
import json,sys,time,os
from pathlib import Path
folder=Path(sys.argv[1])
os.chdir(folder)
def tail(name):
    path=Path(name)
    if not path.is_file() or path.is_symlink():
        return ""
    with path.open("rb") as f:
        f.seek(max(0,path.stat().st_size-1500))
        return f.read(1500).decode("utf8","replace")
end=Path("terminal.json")
if end.is_file() and not end.is_symlink() and end.stat().st_size<262144:
    meta=json.loads(end.read_bytes())
elif Path("started").is_file():
    pulse=Path("heartbeat")
    stamp=pulse.stat().st_mtime if pulse.is_file() and not pulse.is_symlink() else Path("started").stat().st_mtime
    fresh=time.time()-stamp<=int(sys.argv[3])
    if sys.argv[2]=="stop" and fresh:
        Path("STOP").touch()
    meta={"status":("cancelling" if Path("STOP").exists() else "running") if fresh else "unknown",
          "elapsed":int(max(0,time.time()-Path("started").stat().st_mtime))}
else:
    meta={"status":"unknown"}
meta["log"]=((tail("analysis.log")+"\\n" if meta["status"]=="failed" else "")+tail("run.log"))[-2000:]
print(json.dumps(meta))
"""

DOWNLOAD = """
import sys,pathlib,shutil
f=pathlib.Path(sys.argv[1])/"results.zip"
if f.is_symlink() or not f.is_file() or f.stat().st_size!=int(sys.argv[2]):
    raise SystemExit(1)
with f.open("rb") as stream:
    shutil.copyfileobj(stream,sys.stdout.buffer,1024*1024)
"""


class Server(Model):
    profile_id: str = Field(min_length=1, max_length=150)
    bin_dir: str = Field(default="", max_length=600)


class Submission(Server):
    task: Task


def validate(profile, bin_dir):
    check(profile is not None, "找不到服务器配置 / Missing server profile.")
    if profile.ssh_alias:
        check(re.fullmatch(r"[a-zA-Z0-9_][a-zA-Z0-9_.-]*", profile.ssh_alias), "SSH 别名无效 / Invalid SSH alias.")
    else:
        check(
            re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", profile.user)
            and re.fullmatch(r"[a-zA-Z0-9:\[][a-zA-Z0-9.:%_\]-]*", profile.host)
            and 1 <= profile.port <= 65535,
            "SSH 用户名、主机或端口无效 / Check SSH user, host and port.",
        )
    for path in [profile.remote_work_root] + ([bin_dir] if bin_dir else []):
        check(
            path.startswith("/")
            and not path.startswith("//")
            and len(path) <= 1000
            and path != "/"
            and ".." not in PurePosixPath(path).parts
            and re.fullmatch(r"/[A-Za-z0-9_./+@~ -]+", path),
            "服务器目录需为绝对路径 / Expected an absolute server directory.",
        )
    return profile


def fingerprint(profile):
    fields = ("id", "host", "port", "user", "ssh_alias", "identity_file", "remote_work_root")
    return digest(json.dumps([getattr(profile, k) for k in fields], ensure_ascii=False).encode())


def command(bin_dir, program, *args):
    base = shlex.join(["python3", "-I", "-c", program, *args])
    if bin_dir:
        return "env PATH=" + shlex.quote(bin_dir) + ':"$PATH" ' + base
    return base


def call(profile, cmd, timeout=35):
    try:
        rc, out, err = ssh.run_ssh_command(profile, cmd, timeout=timeout, retries=1)
    except (OSError, subprocess.SubprocessError) as exc:
        raise ValueError("未能连接 SSH。可从历史记录重查，勿重复提交 / SSH unavailable. Recheck history.") from exc
    check(rc == 0 and out.strip(), "SSH 执行失败 / SSH job error · " + err.strip()[-220:])
    return json_object(out.strip().splitlines()[-1].encode())


class RemoteJobs:
    def __init__(self, root, store):
        self.root = Path(root) / "evolution-runs"
        self.store = store
        self.upload_lock = threading.Lock()
        self.download_lock = threading.Lock()

    def probe(self, req):
        profile = validate(self.store.get(req.profile_id), req.bin_dir)
        data = call(profile, command(req.bin_dir, PROBE, *TOOLS))
        check(tuple(data.get("python", [])) >= (3, 10), "SSH 需要 Python 3.10+ / Check server Python.")
        return dict(runtime="SSH · " + profile.name, **data)

    def start(self, req, settings, inputs):
        check(not req.task.template, "请填入服务器任务输入 / No files for SSH analysis.")
        with self.upload_lock:
            profile = validate(self.store.get(req.profile_id), req.bin_dir)
            env = self.probe(req)
            cfg = settings["parameters"]
            missing = [name for name in requirements(settings["engine"], cfg, inputs) if not env["tools"].get(name)]
            check(not missing, "服务器缺少命令 / Missing tools: " + ", ".join(missing))
            if "threads" in cfg:
                cfg["threads"] = ssh.compute_safe_threads(
                    cfg["threads"], profile, int(env["cpus"]), float(env["load"])
                )
            key = time.strftime("ssh_%Y%m%d_%H%M%S_") + secrets.token_hex(5)
            folder = self.root / key
            folder.mkdir(mode=0o700, parents=True)
            directory = str(PurePosixPath(profile.remote_work_root) / key)
            meta = dict(
                profile_id=profile.id, fingerprint=fingerprint(profile), bin_dir=req.bin_dir, remote=directory
            )
            (folder / "connection.json").write_text(json.dumps(meta), encoding="utf8")
            (folder / "task.json").write_text(json.dumps(settings), encoding="utf8")
            try:
                call(profile, command(req.bin_dir, CREATE, directory))
                with tempfile.TemporaryDirectory(dir=folder) as staging:
                    entries = {}
                    for name, content in task_files(settings, inputs):
                        path = Path(staging) / name
                        path.parent.mkdir(parents=True, exist_ok=True)
                        path.write_bytes(content)
                        entries[name] = path
                    ssh.upload_bundle(profile, directory, local_paths=entries, timeout=360)
            except (OSError, subprocess.SubprocessError, RuntimeError, ValueError) as exc:
                note = "SSH 目录创建或上传失败，未发出启动指令 / Staging failed before launch."
                result = self._pending(key, settings["engine"], directory, "failed")
                result["log"] = note
                write_terminal(folder, result)
                raise ValueError(note) from exc
            try:
                response = call(profile, command(req.bin_dir, LAUNCH, directory))
                check(response.get("started") is True, "Unconfirmed SSH launch.")
            except ValueError:
                # A lost reply is not proof of failure. The worker may already be running.
                return self._pending(key, settings["engine"], directory, "unknown")
            return self._pending(key, settings["engine"], directory, "running")

    @staticmethod
    def _pending(key, engine, remote, status):
        return dict(
            id=key,
            engine=engine,
            ssh=True,
            status=status,
            folder=remote,
            stats={},
            notes=[],
            elapsed=0,
            log="SSH · " + ("submitted" if status == "running" else "recheck status"),
        )

    def connection(self, key):
        folder, engine = saved(self.root, key)
        info = metadata(folder / "connection.json")
        req = Server(profile_id=info.get("profile_id"), bin_dir=info.get("bin_dir", ""))
        profile = validate(self.store.get(req.profile_id), req.bin_dir)
        remote = str(PurePosixPath(profile.remote_work_root) / key)
        check(
            info.get("fingerprint") == fingerprint(profile) and info.get("remote") == remote,
            "服务器配置已更改，未重新连接 / Server profile changed. Cannot resume this job.",
        )
        return profile, req.bin_dir, folder, engine, remote

    def inspect(self, key, cancel=False):
        folder, engine = saved(self.root, key)
        end = folder / "terminal.json"
        if end.is_file():
            return metadata(end)
        profile, bin_dir, folder, engine, directory = self.connection(key)
        meta = call(profile, command(bin_dir, STATUS, directory, "stop" if cancel else "read", str(STALE_SECONDS)))
        status = meta.get("status")
        check(
            status in ("completed", "failed", "cancelled", "running", "unknown", "cancelling"),
            "SSH 返回未知状态 / Unknown remote status.",
        )
        result = self._pending(key, engine, directory, status)
        check(
            type(meta.get("elapsed", 0)) is int
            and 0 <= meta.get("elapsed", 0) <= 10**11
            and isinstance(meta.get("stats", {}), dict)
            and isinstance(meta.get("notes", []), list)
            and all(isinstance(n, str) for n in meta.get("notes", [])),
            "Invalid remote status.",
        )
        result.update(
            log=str(meta.get("log", ""))[-2000:],
            stats=meta.get("stats", {}),
            notes=meta.get("notes", []),
            elapsed=int(meta.get("elapsed", 0)),
        )
        if status == "completed":
            check(
                isinstance(meta.get("bytes"), int)
                and meta["bytes"] > 0
                and re.fullmatch("[0-9a-f]{64}", str(meta.get("sha256"))),
                "Missing remote digest.",
            )
            result.update(bytes=meta["bytes"], sha256=meta["sha256"])
        if status in ("completed", "cancelled", "failed"):
            write_terminal(folder, result)
        return result

    def output(self, key):
        with self.download_lock:
            meta = self.inspect(key)
            check(meta["status"] == "completed", "任务尚未完成 / Remote job not complete.")
            dest = self.root / key / "results.zip"
            if dest.exists():
                return verified(dest, meta)
            profile, bin_dir, folder, _, remote = self.connection(key)
            check(
                meta["bytes"] <= MAX_RESULTS,
                "结果超过桌面端上限，请从服务器单独取回 / Retrieve large results on the server.",
            )
            cmd = ssh._ssh_base_cmd(profile, 15) + [command(bin_dir, DOWNLOAD, remote, str(meta["bytes"]))]
            with tempfile.TemporaryDirectory(dir=folder) as temp:
                new = Path(temp) / "results.zip"
                try:
                    with new.open("xb") as f:
                        proc = subprocess.run(
                            cmd, stdin=subprocess.DEVNULL, stdout=f, stderr=subprocess.PIPE, timeout=600
                        )
                except (OSError, subprocess.SubprocessError) as exc:
                    raise ValueError("SSH 取回失败，请重试 / Retry download.") from exc
                check(proc.returncode == 0, "未能取回远程文件 / Failed SSH download.")
                verified(new, meta).replace(dest)
            return dest
