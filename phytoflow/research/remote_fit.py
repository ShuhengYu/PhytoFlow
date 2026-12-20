"""Detached WGCNA with per-run receipts. No network activity while listing local history."""

from __future__ import annotations

import json
import os
from pathlib import Path, PurePosixPath
import re
import secrets
import subprocess
import tempfile
import threading
import time

from phytoflow.core import remote_ssh
from phytoflow.core.archive_data import DataArchive, digest, json_object
from phytoflow.evolution import remote
from . import compute_node as node, fit_review, placement, wgcna
from .tables import check

KEY = re.compile(r"wc_[0-9]{8}_[0-9]{6}_[a-f0-9]{16}")
TERMINAL = ("failed", "cancelled", "completed")
LAUNCH = """
import hashlib,json,os,pathlib,subprocess,sys
os.umask(0o077)
os.chdir(sys.argv[1])
program=pathlib.Path("node.py")
if program.is_symlink() or hashlib.sha256(program.read_bytes()).hexdigest()!=sys.argv[2]:
    raise ValueError("worker mismatch")
with open("launched","x") as flag, open("worker.log","xb") as log:
    subprocess.Popen([sys.executable,"-I","node.py","run",sys.argv[3],sys.argv[4]],
        stdin=subprocess.DEVNULL,stdout=log,stderr=log,start_new_session=True)
print(json.dumps({"started":True}))
"""
STATUS = """
import json,os,sys,time
from pathlib import Path
os.chdir(sys.argv[1])
meta={"state":"unknown"}
state=Path("state.json")
if state.is_file() and not state.is_symlink():
    # A WSL/SMB-backed workspace can briefly fail to open during atomic
    # replacement. Retry reads of this receipt only, never the launch request.
    stamp=0
    for attempt in range(3):
        try:
            with state.open("rb") as f:
                data=f.read(16385)
                stamp=os.fstat(f.fileno()).st_mtime
            if len(data)<=16384:
                record=json.loads(data)
                if isinstance(record,dict) and "state" in record:
                    meta=record
            break
        except (OSError,ValueError):
            if attempt<2:
                time.sleep(.06)
    if meta["state"]=="running":
        if time.time()-stamp>120:
            meta["state"]="unknown"
        else:
            if sys.argv[2]=="stop":
                Path("STOP").touch(exist_ok=True)
            if Path("STOP").is_file():
                meta["state"]="cancelling"
elif Path("launched").is_file() and time.time()-Path("launched").stat().st_mtime<90:
    if sys.argv[2]=="stop": Path("STOP").touch(exist_ok=True)
    meta["state"]="cancelling" if Path("STOP").is_file() else "running"
print(json.dumps(meta))
"""


def _save(path, data):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        f.write(json.dumps(data, ensure_ascii=False).encode("utf8"))
    os.replace(f.name, path)


def _read(path, limit):
    check(not path.is_symlink() and path.is_file() and path.stat().st_size <= limit,
          "本机回执缺失或超限 / Missing or oversized local record")
    return path.read_bytes()


def _receive(profile, directory, size):
    argv = remote_ssh._ssh_base_cmd(profile, 15) + [remote.command("", remote.DOWNLOAD, directory, str(size))]
    try:
        with subprocess.Popen(argv, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                              env=node.run_env(), creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)) as proc:
            timer = threading.Timer(300, proc.kill)
            timer.daemon = True
            timer.start()
            try:
                raw = proc.stdout.read(size + 1)
                if len(raw) > size:
                    proc.kill()
                code = proc.wait(timeout=15)
            finally:
                if proc.poll() is None:
                    proc.kill()
                timer.cancel()
        check(code == 0 and len(raw) == size, "传输中断，请重试取回 / Incomplete SSH transfer")
        return raw
    except (OSError, subprocess.SubprocessError) as exc:
        raise ValueError("下载中断，请重试取回 / Retry SSH download") from exc


class RemoteFits:
    def __init__(self, reviews):
        self.reviews = reviews
        self.root = reviews.base / "wgcna-runs"
        self.lock = threading.RLock()

    def _receipt(self, key):
        check(KEY.fullmatch(key) and not self.root.is_symlink() and not (self.root / key).is_symlink(),
              "任务标识无效 / Invalid run")
        rec = json_object(_read(self.root / key / "receipt.json", 16384))
        check(rec.get("id") == key, "任务记录不匹配 / Mismatched run")
        return rec

    @staticmethod
    def public(rec):
        return {k: rec[k] for k in ("id", "server", "folder", "state", "stage", "elapsed", "genes",
                "samples", "error", "created", "synthetic", "cached", "target") if k in rec}

    def history(self):
        if not self.root.is_dir() or self.root.is_symlink():
            return []
        records = []
        for p in sorted(self.root.glob("wc_*"), reverse=True):
            try:
                records.append(self.public(self._receipt(p.name)))
            except (ValueError, OSError):
                continue
        return records

    def _connection(self, rec):
        profile = placement.select_server(self.reviews.store, rec["profile"])
        expected = str(PurePosixPath(profile.remote_work_root, rec["id"]))
        check(placement.fingerprint(profile) == rec["identity"] and rec["folder"] == expected,
              "服务器配置已变更，请核对原配置 / Changed server. Connection refused.")
        return profile

    def start(self, req):
        with self.lock, tempfile.TemporaryDirectory(dir=self.reviews.base, prefix="send-") as temp:
            folder = Path(temp)
            profile, meta, rscript = self.reviews.redeem(req, folder)
            signature = placement.signature(req, profile, meta)
            for old in self.history():
                if (old.get("state") not in TERMINAL and time.time() - old.get("created", 0) < 4200
                        and self._receipt(old["id"]).get("input") == signature):
                    raise ValueError("同一任务已提交，请从历史记录查询 / Already submitted. Refresh the existing run.")
            key = time.strftime("wc_%Y%m%d_%H%M%S_") + secrets.token_hex(8)
            self.root.mkdir(mode=0o700, exist_ok=True)
            check(not self.root.is_symlink(), "Invalid local workspace")
            local = self.root / key
            local.mkdir(mode=0o700)
            kit = wgcna.package(folder, False)
            (local / "inputs.zip").write_bytes(kit)
            directory = str(PurePosixPath(profile.remote_work_root, key))
            rec = dict(id=key, server=profile.name, profile=profile.id, identity=placement.fingerprint(profile),
                       folder=directory, kit=digest(kit), input=signature, state="staging", stage="prepare", elapsed=0,
                       genes=meta["genes"], samples=meta["samples"], target=meta["settings"]["target"],
                       created=int(time.time()), synthetic=meta["synthetic"], error="", cached=False)
            _save(local / "receipt.json", rec)
            try:
                remote.call(profile, remote.command("", remote.CREATE, directory))
                worker = placement.node_source().encode()
                (folder / "node.py").write_bytes(worker)
                # Do not send design.txt, read paths, the local profile or any user-edited scripts.
                remote_ssh.upload_bundle(profile, directory,
                    local_paths={name: folder / name for name in (*node.STAGED, "node.py")}, timeout=300)
            except (ValueError, OSError, RuntimeError, subprocess.SubprocessError):
                rec.update(state="failed", error="staging")
                _save(local / "receipt.json", rec)
                return self.public(rec)
            files = {name: meta["sha256"][name] for name in node.STAGED}
            rec["state"] = "unknown"
            _save(local / "receipt.json", rec)
            try:
                reply = remote.call(profile, remote.command("", LAUNCH, directory, digest(worker),
                                                           rscript, json.dumps(files)))
                if reply.get("started") is True:
                    rec["state"] = "running"
            except ValueError:
                pass  # Never repeat a launch after a lost reply.
            _save(local / "receipt.json", rec)
            return self.public(rec)

    def inspect(self, key, stop=False):
        with self.lock:
            rec = self._receipt(key)
            if rec["state"] in TERMINAL:
                return self.public(rec)
            profile = self._connection(rec)
            try:
                info = remote.call(profile, remote.command("", STATUS, rec["folder"], "stop" if stop else "read"))
            except ValueError:
                info = dict(state="unknown")
            state = info.get("state")
            stage = info.get("stage", rec["stage"])
            elapsed = info.get("elapsed", rec["elapsed"])
            check(state in (*TERMINAL, "running", "unknown", "cancelling") and stage in node.STEPS
                  and type(elapsed) is int and 0 <= elapsed <= 10**10, "SSH 回执异常 / Invalid job status")
            if state == "completed":
                size, sha = info.get("size"), info.get("sha256")
                check(type(size) is int and 0 < size <= node.MAX_ARCHIVE and isinstance(sha, str)
                      and re.fullmatch("[a-f0-9]{64}", sha), "结果长度或校验值异常 / Invalid result digest")
                rec.update(size=size, sha256=sha)
            rec.update(state=state, stage=stage, elapsed=elapsed, error=str(info.get("error", ""))[:60])
            _save(self.root / key / "receipt.json", rec)
            return self.public(rec)

    def open(self, key):
        with self.lock:
            rec = self._receipt(key)
            check(rec.get("state") == "completed", "请先查询已完成的任务 / Refresh job status first")
            folder = self.root / key
            cached = folder / "results.zip"
            if rec["cached"]:
                raw = _read(cached, node.MAX_ARCHIVE)
            else:
                raw = _receive(self._connection(rec), rec["folder"], rec["size"])
            check(len(raw) == rec["size"] and digest(raw) == rec["sha256"], "传输校验失败 / SSH checksum mismatch")
            kit = _read(folder / "inputs.zip", node.MAX_ARCHIVE)
            check(digest(kit) == rec["kit"], "输入校验失败 / Local input checksum mismatch")
            with tempfile.TemporaryDirectory(dir=folder) as temp:
                path = Path(temp)
                with DataArchive(kit, max_bytes=node.MAX_ARCHIVE, max_entries=8) as inputs:
                    meta = fit_review.inputs(inputs, path)
                with DataArchive(raw, max_bytes=2*node.MAX_ARCHIVE,
                                 max_entries=len(node.REQUIRED) + len(node.OPTIONAL)) as output:
                    fit_review.outputs(output, path / "fit")
                result = fit_review.result(path, meta, "ssh")
                archive = wgcna.package(path, True)
            if not rec["cached"]:
                with tempfile.NamedTemporaryFile(dir=folder, delete=False) as stream:
                    stream.write(raw)
                os.replace(stream.name, cached)
                rec.update(cached=True)
                _save(folder / "receipt.json", rec)
            return result, archive
