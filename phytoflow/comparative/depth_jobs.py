"""Session-local uploads and persistent, verified receipts for read-depth jobs."""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import re
import secrets
import shutil
from tempfile import TemporaryDirectory
import threading
import time
import traceback
from typing import Literal

from pydantic import Field, model_validator
from starlette.concurrency import run_in_threadpool

from phytoflow import __version__
from phytoflow.evolution.models import Model
from . import depth_extract as depth
from . import dosage
from .bridge import bridge
from .jobs import Jobs, Request as Settings
from .results import seal
from .tools import REQUIRES, dependency_group, hash_file, need, save


class Sample(Model):
    accession: str = Field(min_length=1, max_length=256)
    assembly_id: str = Field(min_length=1, max_length=256)
    bam_id: str = Field(pattern=r"^[0-9a-f]{32}$")
    index_id: str = Field(pattern=r"^[0-9a-f]{32}$")
    source: str = Field(min_length=1, max_length=256)


class Request(Model):
    task: Literal["depth_extract"] = "depth_extract"
    backend: Literal["native", "wsl", "ssh"] = "native"
    depth_engine: Literal["samtools", "bedtools", "mosdepth"] = "samtools"
    profile_id: str = Field(default="", max_length=150)
    bin_dirs: list[str] = Field(default_factory=list, max_length=8)
    python: str = Field(default="python3", max_length=500)
    threads: int = Field(default=2, ge=1, le=8, strict=True)
    seed: int = Field(default=731, ge=1, le=100000000, strict=True)
    samples: list[Sample] = Field(min_length=1, max_length=200)
    targets_id: str = Field(pattern=r"^[0-9a-f]{32}$")
    reference_id: str = Field(pattern=r"^[0-9a-f]{32}$")

    def sample_table(self):
        fields = depth.FIELDS["depth_bams"]
        rows = ["\t".join(fields)] + ["\t".join(getattr(s, k) for k in fields) for s in self.samples]
        return "\n".join(rows) + "\n"

    def settings(self):
        return Settings(**self.model_dump(include={"backend", "profile_id", "python", "bin_dirs", "threads", "seed"}))

    @model_validator(mode="after")
    def validate_inputs(self):
        self.settings()
        for s in self.samples:
            for v in (s.accession, s.assembly_id, s.source):
                depth.clean(v)
        depth.parse("depth_bams", self.sample_table())
        return self


@dataclass(frozen=True)
class Upload:
    role: str
    path: Path
    size: int
    sha256: str
    started: float


class Uploads:
    """Opaque IDs, no client-provided filenames. Only the serving process can resolve them."""

    def __init__(self, root):
        self.root = root
        self.entries = {}
        self.area = None
        self.lock = threading.RLock()
        self.writing = threading.BoundedSemaphore(1)

    def _allocate(self):
        self.root.mkdir(parents=True, exist_ok=True, mode=0o700)
        need(not self.root.is_symlink(), "Check the depth data directory")
        if self.area is None:
            self.area = TemporaryDirectory(dir=self.root, prefix="uploads-")
        now = time.monotonic()
        for token, record in list(self.entries.items()):
            if now - record.started > 6*3600:
                record.path.unlink(missing_ok=True)
                del self.entries[token]
        need(len(self.entries) < 804, "Upload limit reached / 本次会话暂存文件已满")
        total = sum(rec.size for rec in self.entries.values())
        token = secrets.token_hex(16)
        return token, Path(self.area.name) / token, 2*depth.BINARY_LIMIT + 4*depth.TABLE_LIMIT - total

    async def receive(self, request, role):
        need(role in {"bam", "bai", "csi", "targets", "reference"}, "Invalid input role")
        need(self.writing.acquire(blocking=False), "Finish the previous upload / 请等待当前上传完成")
        path = None
        created = False
        try:
            with self.lock:
                token, path, quota = self._allocate()
            maximum = {"targets": depth.TABLE_LIMIT, "reference": depth.TABLE_LIMIT,
                       "bam": depth.BINARY_LIMIT, "bai": 1024**3, "csi": 1024**3}[role]
            limit = min(maximum, quota, shutil.disk_usage(self.root).free - 256*1024**2)
            size = request.headers.get("content-length")
            message = "Check file size and available space / 请检查文件大小和剩余空间"
            need(size is None or re.fullmatch(r"[0-9]{1,12}", size) and 0 < int(size) <= limit, message)
            received = 0
            digest = hashlib.sha256()
            with path.open("xb") as f:
                created = True
                async for chunk in request.stream():
                    received += len(chunk)
                    need(received <= limit, message)
                    digest.update(chunk)
                    await run_in_threadpool(f.write, chunk)
            need(received and (size is None or int(size) == received), "Truncated input / 上传不完整")
            with self.lock:
                self.entries[token] = Upload(role, path, received, digest.hexdigest(), time.monotonic())
            created = False
            return dict(file_id=token, role=role, bytes=received, sha256=digest.hexdigest())
        finally:
            try:
                if created:
                    path.unlink(missing_ok=True)
            finally:
                self.writing.release()

    def get(self, token, roles):
        record = self.entries.get(token)
        need(record and record.role in roles and not record.path.is_symlink() and record.path.is_file()
             and record.path.stat().st_size == record.size,
             "Missing, expired or wrong file role / 文件标识失效或类型不符，请重新上传")
        return record

    def plan(self, req):
        selected = {}
        pairs = []
        size, largest = 0, 0
        for i, sample in enumerate(req.samples, 1):
            bam = self.get(sample.bam_id, {"bam"})
            index = self.get(sample.index_id, {"bai", "csi"})
            selected[f"S{i:04d}.bam"] = bam
            selected[f"S{i:04d}.bam." + index.role] = index
            pairs.append((bam.path, index.path, index.role))
            size += bam.size + index.size
            largest = max(largest, bam.size)
        need(size <= depth.BINARY_LIMIT, "BAM and index limit 16 GiB / BAM 与索引合计限 16 GiB")
        selected["targets.bed"] = targets = self.get(req.targets_id, {"targets"})
        selected["reference.bed"] = refs = self.get(req.reference_id, {"reference"})
        _, windows, merged = depth.inspect(req.sample_table(), targets.path.read_text(encoding="utf-8-sig"),
                                          refs.path.read_text(encoding="utf-8-sig"), pairs)
        largest_ref = max(depth.bam_header(pairs[0][0])[0].values())
        disk = 512*1024**2 + size//8 + (largest*2 if req.depth_engine == "bedtools" else 0)
        ram = 128*1024**2 + (8*largest_ref if req.depth_engine == "mosdepth" else 0)
        return selected, dict(assembly_id=req.samples[0].assembly_id, accessions=len(pairs), bam_bytes=size,
                              windows=len(windows), merged_intervals=merged, required_ram_bytes=ram,
                              required_free_bytes=disk + (size if req.backend != "native" else 0))


def _validated_text(path):
    need(path.is_file() and not path.is_symlink() and 0 < path.stat().st_size <= 48*1024**2,
         "Missing or oversized depth table / 读深表为空或超限")
    raw = path.read_text(encoding="utf-8")
    rows = dosage.tsv(raw, depth.DEPTH_COLUMNS)
    need(len(dosage.depths(rows, dosage.Analysis())) == len(rows), "Invalid depth table / 读深表校验失败")
    return raw


class DepthJobs(Jobs):
    """A separate namespace keeps depth tickets out of the comparative ZIP workflow."""

    def __init__(self, data_dir, profiles):
        super().__init__(data_dir, profiles)
        self.root = Path(data_dir).resolve() / "depth"
        self.uploads = Uploads(self.root)
        self.probing = threading.BoundedSemaphore(1)

    def path(self, key):
        need(re.fullmatch(r"depth_[a-f0-9]{24}", key), "Invalid depth job / 读深任务编号无效")
        folder = self.root / key
        need(not self.root.is_symlink() and not folder.is_symlink() and folder.is_dir(),
             "Depth job unavailable / 无此读深任务")
        return folder

    def profile(self, req):
        if req.backend != "ssh":
            return None
        profile = self.profiles.get(req.profile_id) if self.profiles else None
        need(profile and req.threads <= profile.max_threads, "Check SSH profile and threads / 请核对节点和线程数")
        return profile

    def history(self):
        fields = ("key", "status", "started", "stage", "backend", "depth_engine")
        items = []
        for folder in self.root.glob("depth_*"):
            if (not folder.is_symlink() and re.fullmatch(r"depth_[0-9a-f]{24}", folder.name)
                    and (folder / "state.json").is_file()):
                info = self.status(folder.name, False)
                items.append({k: info[k] for k in fields})
        return sorted(items, key=lambda item: item["started"], reverse=True)[:40]

    def cancel(self, key):
        with self.lock:
            state = self.status(key, False)
            need(state["stage"] != "archiving" and state["status"] in {"queued", "running"},
                 "Computation finished / 计算已结束")
            return super().cancel(key)

    def preflight(self, req):
        need(self.probing.acquire(False), "Another preflight is running / 正在预检")
        try:
            with self.uploads.lock:
                _, plan = self.uploads.plan(req)
            profile = self.profile(req)
            # No biological files or accession labels are transferred on a probe.
            with TemporaryDirectory(dir=self.root, prefix="check-") as folder:
                work = Path(folder)
                (work / "inputs").mkdir()
                try:
                    result = bridge(work, req.settings().portable(), profile, lambda *_: None, lambda: False, req.python)
                except RuntimeError as exc:
                    raise ValueError(str(exc)) from exc
                need(result["status"] == "complete", result.get("error") or "Preflight failed / 预检失败")
                info = json.loads((work / "preflight.json").read_bytes())
            group = dependency_group(req.model_dump())
            missing = info["missing"][group]
            capacity = info["capacity"]
            errors = [info["tools"][key]["repair"] for key in missing]
            if info.get("admission_error"):
                errors.append(info["admission_error"])
            if not capacity.get("writable") or (capacity.get("disk") or 0) < plan["required_free_bytes"]:
                errors.append("Insufficient writable space / 计算环境可写空间不足或未知")
            if (capacity.get("cpus") or 0) < req.threads:
                errors.append("Too few CPUs / 线程数超过可用 CPU")
            if capacity.get("available") is not None and capacity["available"] < plan["required_ram_bytes"]:
                errors.append("Insufficient memory / 可用内存不足")
            return dict(ready=not errors, missing=missing, errors=errors, plan=plan,
                        admission=info.get("admission"),
                        limits=capacity, tools={key: {k: item.get(k) for k in ("version", "sha256", "state")}
                                                for key in REQUIRES[group] if (item := info["tools"][key])},
                        policy=depth.POLICIES[req.depth_engine])
        finally:
            self.probing.release()

    def submit(self, req):
        profile = self.profile(req)
        with self.uploads.lock:
            selected, plan = self.uploads.plan(req)
            with self.lock:
                need(not self.active, "Wait for the active depth job / 请等待当前读深任务结束")
                key = "depth_" + secrets.token_hex(12)
                folder = self.root / key
                folder.mkdir(mode=0o700)
                inputs = folder / "job" / "inputs"
                inputs.mkdir(parents=True, mode=0o700)
                (inputs / "samples.tsv").write_text(req.sample_table(), encoding="utf-8", newline="\n")
                info = dict(key=key, status="queued", stage="queued", task=req.task,
                            backend=req.backend, depth_engine=req.depth_engine, started=time.time())
                save(folder / "state.json", info)
                stop = threading.Event()
                self.active[key] = stop
                try:
                    for name, record in selected.items():
                        record.path.rename(inputs / name)
                    self.pool.submit(self._depth, folder, req, profile, info.copy(), stop, selected, plan)
                except Exception:
                    self.active.pop(key, None)
                    for name, rec in selected.items():
                        if (inputs / name).is_file() and not rec.path.exists():
                            (inputs / name).rename(rec.path)
                    raise
                for rec in selected.values():
                    del self.uploads.entries[rec.path.name]
                return info

    def _depth(self, folder, req, profile, info, stop, selected, plan):
        work = folder / "job"
        def report(stage, **changes):
            info.update(stage=stage, **changes)
            with self.lock:
                save(folder / "state.tmp", info)
                os.replace(folder / "state.tmp", folder / "state.json")
        settings = dict(task=req.task, depth_engine=req.depth_engine, backend=req.backend,
                        bin_dirs=req.bin_dirs, threads=req.threads, seed=req.seed,
                        required_free_bytes=plan["required_free_bytes"], required_ram_bytes=plan["required_ram_bytes"],
                        software_version=__version__)
        try:
            try:
                report("checking_inputs", status="running")
                fingerprints = {name: record.sha256 for name, record in selected.items()}
                save(work / "upload_checksums.json", fingerprints)
                for name, digest in fingerprints.items():
                    need(not stop.is_set(), "Cancelled / 已取消")
                    file = work / "inputs" / name
                    need(not file.is_symlink() and hash_file(file) == digest, "Modified upload / 暂存文件发生改变")
                state = bridge(work, settings, profile, report, stop.is_set, req.python)
                if state["status"] == "complete":
                    need(all(settings["inputs"].get(n) == d for n, d in fingerprints.items()),
                         "Input changed after upload / 上传后文件改变")
                    _validated_text(work / "outputs" / "depth.tsv")
                if stop.is_set():
                    state.update(status="cancelled", error="Cancelled / 已取消")
            except Exception as exc:
                state = dict(status="cancelled" if stop.is_set() else "failed",
                             error=str(exc)[:1600], settings=settings, stage=info["stage"])
                (work / "desktop.log").write_text(traceback.format_exc(), encoding="utf-8")
            finally:
                # The submitted alignment data remain user's private inputs. Only
                # checksums, the window tables and evidence belong in the result ZIP.
                for name in selected:
                    if name.endswith((".bam", ".bai", ".csi")):
                        (work / "inputs" / name).unlink(missing_ok=True)
            with self.lock:
                if stop.is_set():
                    state.update(status="cancelled", error="Cancelled / 已取消")
                report("archiving")
            state.update(task=req.task, key=info["key"], plan=plan)
            meta = seal(work, state, folder / "results.zip")
            report(state["status"], status=state["status"], stats=state.get("stats", {}),
                   error=state.get("error", ""), finished=time.time(), **meta)
        except Exception as exc:
            report("failed", status="failed", error=str(exc)[:1400], finished=time.time())
        finally:
            with self.lock:
                self.active.pop(info["key"], None)

    def depth_input(self, key):
        info = self.status(key, False)
        need(info["task"] == "depth_extract" and info["status"] == "complete",
             "Depth result is not complete / 读深任务未完成")
        work = self.path(key) / "job"
        manifest = work / "manifest.json"
        file = work / "outputs" / "depth.tsv"
        need(not work.is_symlink() and not file.parent.is_symlink() and not manifest.is_symlink()
             and manifest.is_file() and hash_file(manifest) == info.get("manifest_sha256"),
             "Changed manifest / 清单校验失败")
        item = json.loads(manifest.read_bytes())["files"].get("outputs/depth.tsv")
        raw = _validated_text(file)
        digest = hashlib.sha256(raw.encode()).hexdigest()
        need(item and item["sha256"] == digest and item["bytes"] == file.stat().st_size,
             "Changed depth output / 深度表校验失败")
        return dict(text=raw, sha256=digest)
