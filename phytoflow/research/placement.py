"""Explicit placement, preflight and review for the WGCNA fit."""
from __future__ import annotations

import json
from pathlib import Path, PurePosixPath
import re
import secrets
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from phytoflow.config import get_bundle_root
from phytoflow.core.archive_data import digest, json_object
from phytoflow.evolution import remote
from . import compute_node as node, wgcna
from .resources import fit_budget
from .tables import check


class Plan(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)
    fit: wgcna.Fit
    location: Literal["native", "wsl", "ssh"] = "native"
    profile_id: str = Field(default="", max_length=150)
    environment: Literal["path", "conda"] = "path"


class Confirmed(Plan):
    ticket: str = Field(pattern="^[0-9a-f]{40}$")
    acknowledged: Literal[True]


def node_source():
    return (get_bundle_root() / "phytoflow/research/compute_node.py").read_text(encoding="utf8")


def select_server(store, key):
    check(store and key, "请选择已有 SSH 配置 / Select a saved server")
    profile = remote.validate(store.get(key), "")
    check(str(PurePosixPath(profile.remote_work_root)) != "/", "无效工作目录 / Invalid workspace")
    return profile


def fingerprint(profile):
    return digest(json.dumps([remote.fingerprint(profile), profile.conda_base, profile.r_env,
                              profile.name], ensure_ascii=False).encode())


def preferred(profile, environment):
    if environment == "path":
        return ""
    prefix = profile.conda_base
    check(bool(re.fullmatch(r"(?:~|)/[A-Za-z0-9_./+@ -]{1,500}", prefix))
          and ".." not in PurePosixPath(prefix).parts and not prefix.startswith("//")
          and re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]{0,99}", profile.r_env),
          "无效 Conda 目录或环境名 / Check server Conda settings")
    return str(PurePosixPath(prefix, "envs", profile.r_env, "bin", "Rscript"))


def validate_capacity(data):
    bad = "设备返回无效数值 / Invalid resource reading"
    clean = {}
    for key in ("total", "available", "disk", "cpus"):
        check(key in data and (data[key] is None or type(data[key]) is int and 0 <= data[key] <= 2**63),
              bad)
        clean[key] = data[key]
    if clean["available"] is not None and clean["total"] is not None:
        check(clean["available"] <= clean["total"], bad)
    check((data.get("writable") is None or type(data["writable"]) is bool)
          and type(data.get("approximate")) is bool
          and data.get("basis") in ("available", "reclaimable", "free", "unknown"), bad)
    return dict(clean, writable=data.get("writable"), approximate=data["approximate"], basis=data["basis"])


def server_capacity(store, key):
    """No job paths or data; stat the nearest existing parent without creating it."""
    profile = select_server(store, key)
    answer = remote.call(profile, remote.command("", node_source(), "capacity", profile.remote_work_root),
                         timeout=24)
    return dict(validate_capacity(answer), limit=profile.max_threads)


def probe(plan, root, profile):
    if plan.location == "native":
        data = node.probe(root)
    elif plan.location == "wsl":
        binary = shutil.which("wsl.exe")
        check(sys.platform == "win32" and binary, "WSL 不可用 / WSL unavailable")
        if plan.fit.rscript_path is not None:
            wgcna.check_wsl_rscript(plan.fit.rscript_path)
        try:
            proc = subprocess.run(
                [binary, "--cd", str(root.resolve()), "--exec", "/usr/bin/python3", "-I", "-",
                 "probe", ".", plan.fit.rscript_path or "/usr/bin/Rscript"],
                input=node_source().encode(), capture_output=True, timeout=65, env=node.run_env(),
                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        except (OSError, subprocess.SubprocessError) as exc:
            raise ValueError("无法检查默认 WSL 的 Python 和 R / WSL probe failed") from exc
        check(not proc.returncode and proc.stdout.strip(), "请检查 WSL、Python 3 和挂载目录 / Check WSL and the mount")
        data = json_object(proc.stdout.strip().splitlines()[-1])
    else:
        target = preferred(profile, plan.environment)
        data = remote.call(profile, remote.command("", node_source(), "probe", profile.remote_work_root, target),
                           timeout=70)
    data.update(validate_capacity(data))
    packages = data.get("packages")
    check(data.get("issue") in ("", "missing_r", "r_unavailable", "missing_packages")
          and data.get("writable") in (True, False, None)
          and isinstance(packages, dict) and set(packages) == set(node.PACKAGES)
          and all(isinstance(v, str) and len(v) <= 60 for v in (data.get("r"), *packages.values())),
          "设备环境信息无效 / Unexpected compute environment")
    if not data["issue"]:
        check(data["r"] and all(packages.values()), "缺少运行依赖 / Missing dependencies")
        if profile:
            binary = data.get("rscript")
            check(isinstance(binary, str) and binary.startswith("/") and PurePosixPath(binary).name == "Rscript"
                  and not any(c in binary for c in "\r\n\0") and len(binary) < 1024,
                  "远程 Rscript 路径无效 / Invalid Rscript path")
    return data


def signature(req, profile, meta):
    # Bind the validated values, not a path or a filename supplied by a browser.
    fields = [req.location, fingerprint(profile), req.environment, meta["sha256"], meta["synthetic"],
              meta["settings"], digest(node_source().encode())]
    return digest(json.dumps(fields, sort_keys=True).encode())


class Review:
    """One-time, ten-minute approval receipts. An estimate never stages data or changes the gene cap."""
    def __init__(self, data_dir, store):
        self.base = Path(data_dir)
        self.store = store
        self.pending = {}
        self.lock = threading.Lock()

    def prepare(self, req, path):
        ssh = req.location == "ssh"
        check(ssh == bool(req.profile_id) and (ssh or req.environment == "path"),
              "检查计算位置与服务器 / Check the selected computing location")
        check(req.fit.engine == ("wsl" if req.location == "wsl" else "native"), "计算位置不一致 / Conflicting engines")
        profile = select_server(self.store, req.profile_id) if ssh else None
        meta = wgcna.prepare(req.fit, path)
        if ssh:
            meta["engine"] = "ssh"
            meta["environment"] = req.environment
            (path / "manifest.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf8")
        return profile, meta

    def inspect(self, req):
        with tempfile.TemporaryDirectory(dir=self.base, prefix="plan-") as temp:
            path = Path(temp)
            profile, meta = self.prepare(req, path)
            files = {n: (path / n).stat().st_size for n in node.STAGED}
            data = probe(req, path, profile)
            budget = fit_budget(meta, sum(files.values()), data)
            # Exclude local file paths and server configuration from the client-facing view.
            result = dict(location=req.location, target=meta["settings"]["target"], groups=meta["groups"],
                          host={k: data[k] for k in ("cpus", "total", "available", "disk", "r", "packages", "approximate", "basis")},
                          budget=budget, files=files if profile else {}, ticket="",
                          synthetic=meta["synthetic"], environment=req.environment)
            if not profile:
                return result
            result.update(server=profile.name, destination=profile.ssh_alias or profile.user + "@" + profile.host,
                          worker_bytes=len(node_source().encode()))
            if budget["errors"]:
                return result
            key = secrets.token_hex(20)
            with self.lock:
                now = time.monotonic()
                self.pending = {k: x for k, x in self.pending.items() if x[0] > now}
                if len(self.pending) >= 16:
                    del self.pending[next(iter(self.pending))]
                self.pending[key] = (now + 600, signature(req, profile, meta), data["rscript"])
            return dict(result, ticket=key)

    def redeem(self, req, folder):
        check(req.location == "ssh" and req.acknowledged is True, "需要明确确认传输 / Confirm the SSH transfer")
        with self.lock:
            reviewed = self.pending.pop(req.ticket, None)
        check(reviewed is not None and reviewed[0] > time.monotonic(), "请重新检查环境 / Review expired or already used")
        profile, meta = self.prepare(req, folder)
        check(secrets.compare_digest(signature(req, profile, meta), reviewed[1]),
              "输入、参数或目标发生变化，请重新检查 / Inputs or destination changed")
        return profile, meta, reviewed[2]
