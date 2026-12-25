"""Bounded background tasks with persistent, verifiable local results."""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import re
import secrets
import shutil
import threading
import time
import traceback
from typing import Literal
import zipfile

from pydantic import Field, model_validator

from phytoflow import __version__
from phytoflow.evolution.models import Model
from .bridge import bridge
from .pack import asset
from .projects import example_files, stage
from .results import TABLES, compare_features, seal
from .tools import hash_file, need, save

KEY = re.compile(r"cmp_[0-9]{8}_[0-9]{6}_[a-f0-9]{12}")


class Request(Model):
    backend: Literal["native", "wsl", "ssh"] = "native"
    bin_dirs: list[str] = Field(default_factory=list, max_length=8)
    profile_id: str = Field(default="", max_length=150)
    python: str = Field(default="python3", max_length=500)
    threads: int = Field(default=2, ge=1, le=32)
    task: Literal["preflight", "family", "family_tree", "species", "orthology", "dating", "expansion", "absence", "micro", "haplotype", "sv"] = "preflight"
    promoter_bp: int = Field(default=1000, ge=1000, le=2000)
    sv_flank_bp: int = Field(default=2000, ge=0, le=100000)
    sv_min_size: int = Field(default=50, ge=1, le=1000000000)
    sv_allow_unfiltered: bool = Field(default=False, strict=True)
    sv_independent_targets: bool = Field(default=False, strict=True)
    sv_min_gq: int = Field(default=0, ge=0, le=100000)
    sv_min_dp: int = Field(default=0, ge=0, le=100000)
    family_mode: Literal["cross_species", "within_species"] = "cross_species"
    flank_genes: int = Field(default=7, ge=2, le=25)
    flank_support: int = Field(default=2, ge=1, le=25)
    min_coverage: float = Field(default=0.90, ge=0.5, le=1.0)
    min_identity: float = Field(default=0.85, ge=0.3, le=1.0)
    absence_backend: Literal["tblastn", "miniprot", "both"] = "tblastn"
    source: Literal["example", "upload"] = "example"
    seed: int = Field(default=731, ge=1, le=100000000)
    evalue: float = Field(default=1e-5, ge=1e-100, le=1.0)
    trim_occupancy: float | None = Field(default=0.5, ge=0.05, le=1)
    fast_tree_search: bool = False
    max_pairs: int = Field(default=500, ge=1, le=10000)
    burnin: int = Field(default=10000, ge=100, le=100000000)
    samples: int = Field(default=20000, ge=200, le=500000)
    thin: int = Field(default=10, ge=1, le=10000)
    prior_check: bool = True

    @model_validator(mode="after")
    def validate_options(self):
        need(self.absence_backend == "tblastn" or self.task == "absence",
             "Select locus review for miniprot / 仅缺失位点核查允许使用 miniprot")
        need(self.backend != "ssh" or self.threads <= 8,
             "Use at most 8 threads over SSH / SSH 作业最多 8 线程")
        need(all(0 < len(d) <= 700 and not re.search(r"[\0\r\n]",d) for d in self.bin_dirs),
             "Supply one directory per line")
        need(self.backend != "ssh" or self.profile_id, "Choose a saved SSH profile / 请选择已有 SSH 配置")
        need(self.task != "preflight" or self.source == "example", "Preflight takes no uploaded data")
        need(self.task not in {"micro","absence","haplotype","sv"} or self.source == "upload",
             "Supply the locus project ZIP / 请选择位点项目 ZIP")
        need(self.task != "micro" or self.backend == "native", "Local synteny runs on this computer / 微共线性使用本机")
        need(self.task != "sv" or self.backend == "native", "SV intersections run locally / SV 交叉解析只用本机")
        need(self.family_mode == "cross_species" or self.task in {"family","family_tree"} and self.source=="upload",
             "Within-species analysis requires a family ZIP / 种内模式需要多材料家族 ZIP")
        need(self.flank_support <= self.flank_genes, "Flank support exceeds window / 侧翼支持数超过窗口")
        return self

    def portable(self):
        return dict(self.model_dump(exclude={"profile_id", "python", "source"}), software_version=__version__)


class Jobs:
    def __init__(self, data_dir: Path, profiles):
        self.root = Path(data_dir) / "comparative"
        self.profiles = profiles
        self.pool = ThreadPoolExecutor(max_workers=1, thread_name_prefix="pf-comparative")
        self.lock = threading.RLock()
        self.active = {}
        self.finished = {}

    def path(self, key):
        need(KEY.fullmatch(key), "Invalid task ID")
        folder = self.root / key
        need(folder.is_dir() and not folder.is_symlink(), "Task unavailable")
        return folder

    def submit(self, req: Request, payload=None):
        need((payload is not None) == (req.source == "upload"), "Choose an input ZIP or a verified example")
        profile = self.profiles.get(req.profile_id) if req.backend == "ssh" else None
        if req.backend == "ssh":
            need(profile and req.threads <= profile.max_threads, "Check SSH profile and thread limit")
        with self.lock:
            need(len(self.active) < 2, "One active and one queued task allowed / 请等待现有任务完成")
            key = time.strftime("cmp_%Y%m%d_%H%M%S_") + secrets.token_hex(6)
            folder = self.root / key
            folder.mkdir(mode=0o700, parents=True)
            work = folder / "job"
            work.mkdir(mode=0o700)
            if payload is not None:
                (folder / "uploaded.zip").write_bytes(payload)
            stop = threading.Event()
            info = dict(key=key, status="queued", stage="queued", backend=req.backend,
                        task=req.task, source=req.source, started=time.time())
            if req.task == "absence":
                info["absence_backend"] = req.absence_backend
            save(folder / "state.json", info)
            self.active[key] = stop
            self.finished[key] = threading.Event()
            self.pool.submit(self._run, folder, req, profile, info.copy(), stop)
        return info

    def _run(self, folder, req, profile, info, stop):
        work = folder / "job"
        target = folder / "results.zip"
        upload = folder / "uploaded.zip" if req.source == "upload" else None
        def report(step, **kwargs):
            info.update(stage=step, **kwargs)
            tmp = folder / "state.tmp"
            with self.lock:
                save(tmp, info)
                os.replace(tmp, folder / "state.json")
        try:
            report("preparing", status="running")
            need(not stop.is_set(), "Cancelled / 任务已停止")
            stage(work, req.task, upload, family_mode=req.family_mode, promoter_bp=req.promoter_bp)
            state = bridge(work, req.portable(), profile, report, stop.is_set, req.python)
            if state["status"] == "complete" and req.task.startswith("family"):
                report("features")
                compare_features(work, state["stats"])
            if state["status"] == "complete" and req.task=="haplotype":
                from .haplotypes import analyze
                report("haplotypes")
                analyze(work,state["stats"],stop.is_set)
            if stop.is_set():
                state.update(status="cancelled", error="Cancelled / 任务已停止")
        except Exception as exc:
            state = dict(status="cancelled" if stop.is_set() else "failed", error=str(exc)[:1800],
                         settings=req.portable(), stage=info["stage"])
            (work / "desktop.log").write_text(traceback.format_exc(), encoding="utf-8")
        try:
            if upload is not None and upload.is_file():
                state["upload_sha256"] = hash_file(upload)
            state.update(source=req.source, task=req.task, key=info["key"])
            report("archiving")
            identity = seal(work, state, target)
            final = dict(status=state["status"], stats=state.get("stats", {}), error=state.get("error", ""), **identity)
            if state["status"] == "complete":
                final["tables"] = [k for k,f in TABLES.items() if (work / "outputs" / f).is_file()]
            report(state["status"], finished=time.time(), **final)
        except Exception as exc:
            report("failed", status="failed", finished=time.time(), error=f"Result archive / 导出失败 {exc}")
        finally:
            with self.lock:
                self.active.pop(info["key"], None)
                self.finished.pop(info["key"]).set()

    def status(self, key, details=True, *, wait_seconds=0):
        folder = self.path(key)
        if wait_seconds:
            with self.lock:
                event = self.finished.get(key)
            if event is not None:
                event.wait(wait_seconds)
        with self.lock:
            info = json.loads((folder / "state.json").read_bytes())
            if key not in self.active and info["status"] in ("queued", "running"):
                info.update(status="interrupted", error="Interrupted / 任务中断，请重新提交")
        report = folder / "job" / "preflight.json"
        if details and report.is_file() and info["status"] in ("complete", "failed", "cancelled"):
            info["preflight"] = json.loads(report.read_bytes())
        return info

    def cancel(self, key):
        self.path(key)
        with self.lock:
            need(key in self.active, "Task already ended / 任务已结束")
            self.active[key].set()
        return self.status(key)

    def history(self):
        items = []
        for path in sorted(self.root.glob("cmp_*"), reverse=True):
            if KEY.fullmatch(path.name) and (path / "state.json").is_file() and not path.is_symlink():
                value = self.status(path.name, False)
                items.append({k:value[k] for k in ("key", "status", "task", "backend", "started", "stage")})
                if len(items) >= 40:
                    break
        return items

    def download(self, key):
        info = self.status(key, False)
        file = self.path(key) / "results.zip"
        need(file.is_file() and not file.is_symlink() and hash_file(file) == info.get("archive_sha256"),
             "Task archive not ready or changed / 导出包未就绪或已更改")
        return file

    def verified_locus_file(self,key,task,name):
        """Only transfer the exact bytes recorded by this completed local job."""
        info=self.status(key,False)
        need(info["status"]=="complete" and info["task"]==task and
             (task=="micro" and re.fullmatch(r"L[0-9]{4}\.(?:json|svg)",name)
              or task in {"haplotype","sv"} and (name=="variation_index.json" or
                  re.fullmatch(r"H[0-9]{4}\.json" if task=="haplotype" else r"V[0-9]{5}\.json",name))
              or task=="absence" and name=="loci.tsv"),"Invalid or unfinished locus result / 位点结果无效或未完成")
        work=self.path(key)/"job"
        meta=work/"manifest.json"
        file=work/"outputs"/name
        need(not work.is_symlink() and not file.parent.is_symlink() and not file.is_symlink()
             and file.is_file() and not meta.is_symlink() and meta.is_file() and
             hash_file(meta)==info["manifest_sha256"],"Result missing or changed / 结果缺失或已更改")
        entry=json.loads(meta.read_bytes())["files"].get("outputs/"+name)
        need(entry and entry["bytes"]==file.stat().st_size<=12*1024**2 and hash_file(file)==entry["sha256"],
             "Locus output changed / 位点文件校验失败")
        return file.read_text(encoding="utf-8")

    def template(self, key):
        items = example_files(key)
        folder = self.root / "examples"
        folder.mkdir(parents=True, exist_ok=True)
        p = folder / (key + ".zip")
        with self.lock:
            f = folder / (key + ".tmp")
            with zipfile.ZipFile(f, "w", compression=zipfile.ZIP_DEFLATED) as z:
                for filename, src in items.items():
                    raw = asset(src)
                    if filename == "project.json":
                        meta = json.loads(raw.read_bytes())
                        if key == "family":
                            meta.update(profile="family.hmm")
                        z.writestr(filename, json.dumps(meta, indent=2).encode())
                    else:
                        z.write(raw, filename, compress_type=zipfile.ZIP_STORED if src.endswith(".gz") else None)
            if p.exists() and hash_file(f) == hash_file(p):
                f.unlink()
            else:
                f.replace(p)
        return p
