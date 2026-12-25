"""Session-local B4 service. Original file handles and compute settings never become browser paths."""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from copy import deepcopy
import hashlib
import os
from pathlib import Path
import re
import secrets
import shutil
import sys
import tempfile
import threading
import time

from phytoflow import __version__
from . import b4_streams as wire
from . import bridge, pan_prep, pan_prep_handoff, syri_pair, syri_pair_project
from .b4_streams import PAN, SYRI, PROBE
from .pan_prep_io import (GiB, MiB, HEX32, HEX64, Issue, canonical, digest, is_gzip, require,
                          safe_code, safe_name, unique_json, validate_materials)
from .tools import capacity, hash_file, need, save

PREFIX = {PAN: "pp_", SYRI: "sp_"}
ROLES = {PAN: {"genome", "annotation"},
         SYRI: {"ref_fasta", "qry_fasta", "ref_gff3", "qry_gff3", "pairs", "sv_targets"}}
TABLES = {PAN: pan_prep.TABLES, SYRI: syri_pair.TABLES}
TERMINAL = {"failed", "complete", "cancelled", "interrupted"}
MAX_UPLOADS = 256
MAX_PENDING = 2
MAX_STAGED = 24*GiB
MAX_BODY = 2*MiB
MAX_JOB = 16*GiB
LIMITS = dict(max_files=MAX_UPLOADS, session_bytes=MAX_STAGED, stream_bytes=MAX_JOB,
              archive_bytes=GiB, max_threads=8, max_members=25000, chunk_bytes=MiB)
COMMON = {"task", "backend", "seed", "threads"}
SUBMIT = {"plan_sha256", "acknowledged", "submission_id"}
JOB_KEY = re.compile(r"(?:pp|sp)_[a-f0-9]{24}")


class Failure(Issue):
    def __init__(self, status, code, reason, **kw):
        super().__init__(code, reason, **kw)
        self.status = status


def _ensure(ok, status, code, reason, **kw):
    if not ok:
        raise Failure(status, code, reason, **kw)


def _strict_id(value):
    return isinstance(value, str) and HEX32.fullmatch(value)


def _request(task, raw, *, submit=False):
    need(isinstance(raw, dict) and raw.get("task") == task, "Task mismatch")
    expected = COMMON | (SUBMIT if submit else set())
    obj = dict(threads=2, seed=731, **({"selector": "longest_cds", "cluster_engine": "orthofinder"}
                                       if task == PAN else {}))
    obj.update(raw)
    backend = obj["backend"]
    need(backend in ("native", "wsl", "ssh") and not (task == SYRI and backend == "native"), "Unsupported backend")
    if backend == "ssh":
        expected.add("profile_id")
        need(isinstance(obj["profile_id"], str) and re.fullmatch("[a-zA-Z0-9_.-]{1,150}", obj["profile_id"]),
             "Expected saved profile")
    need(type(obj["threads"]) is int and (1 if task == PAN else 2) <= obj["threads"] <= 8 and
         type(obj["seed"]) is int and 1 <= obj["seed"] <= 100000000, "Invalid execution limits")
    if task == PAN:
        expected.update(("materials", "cluster_engine", "selector"))
        need(obj["selector"] in ("longest_cds", "longest_protein") and
             obj["cluster_engine"] in ("orthofinder", "mmseqs2"), "Invalid selection")
        obj["materials"] = validate_materials(obj["materials"])
    else:
        expected.update(("reference", "query", "pairs_id"))
        need(_strict_id(obj["pairs_id"]), "Expected pairs handle")
        ids = {obj["pairs_id"]}
        for side in ("reference", "query"):
            data = obj[side]
            need(isinstance(data, dict) and set(data) in
                 ({"code","assembly_id","fasta_id"}, {"code","assembly_id","fasta_id","gff3_id"}),
                 "Invalid side")
            safe_code(data["code"])
            safe_name(data["assembly_id"])
            for k in ("fasta_id", "gff3_id"):
                if k in data:
                    need(_strict_id(data[k]) and data[k] not in ids, "Duplicate or invalid handle")
                    ids.add(data[k])
        require(obj["reference"]["code"].casefold() != obj["query"]["code"].casefold(), "duplicate_material",
                "Use distinct reference and query codes / 参考和查询的代码须不同")
    need(set(obj) == expected, "Unexpected request fields")
    if submit:
        ack = obj["acknowledged"]
        need(_strict_id(obj["submission_id"]) and isinstance(obj["plan_sha256"], str)
             and HEX64.fullmatch(obj["plan_sha256"]) and isinstance(ack, list) and
             all(isinstance(s, str) and len(s) <= 128 for s in ack) and len(ack) == len(set(ack)),
             "Check submission, digest and warning IDs")
        obj["acknowledged"] = sorted(ack)
    return obj


def _refs(obj):
    if obj["task"] == PAN:
        return {r[k]: role for r in obj["materials"] for k,role in
                (("fasta_id","genome"), ("gff3_id","annotation"))}
    refs = {obj["pairs_id"]: "pairs"}
    for side,prefix in (("reference","ref"), ("query","qry")):
        data = obj[side]
        refs[data["fasta_id"]] = prefix+"_fasta"
        if "gff3_id" in data:
            refs[data["gff3_id"]] = prefix+"_gff3"
    return refs


class Uploads:
    def __init__(self, root):
        self.root, self.lock = root, threading.RLock()
        self.files, self.pending, self.uses = {}, {}, {}
        root.mkdir(mode=0o700, parents=True)

    def reserve(self, task, role, size):
        _ensure(role in ROLES[task] and type(size) is int and size > 0, 422, "role",
                "Expected role and positive Content-Length / 需合法角色与正整数文件长度")
        with self.lock:
            total = sum(d["bytes"] for d in self.files.values()) + sum(self.pending.values())
            _ensure(len(self.files)+len(self.pending) < MAX_UPLOADS and size <= MAX_JOB and
                    size + total <= MAX_STAGED and (role not in ("pairs","sv_targets") or size <= 48*MiB),
                    413, "quota", "Session, file or size limit / 文件、件数或会话暂存超限")
            cap = capacity(self.root)
            _ensure(cap["writable"] and (cap["disk"] or 0) > size + sum(self.pending.values()) + 4*GiB and
                    (cap["available"] or 0) >= 512*MiB + 8*MiB*(len(self.pending)+1), 413, "staging",
                    "Insufficient staging capacity / 本机暂存资源不足")
            handle = secrets.token_hex(16)
            self.pending[handle] = size
            return handle

    async def put(self, task, role, size, chunks):
        handle = self.reserve(task, role, size)
        path = self.root/handle
        sha, received = hashlib.sha256(), 0
        committed = False
        try:
            with path.open("xb") as dest:
                async for data in chunks:
                    for pos in range(0, len(data), MiB):
                        chunk = memoryview(data)[pos:pos+MiB]
                        received += len(chunk)
                        _ensure(received <= size, 413, "long_upload", "Upload larger than declared / 实收超过声明")
                        dest.write(chunk)
                        sha.update(chunk)
            _ensure(received == size, 422, "short_upload", "Incomplete body / 上传截断")
            with path.open("rb") as f:
                head = f.read(8192)
            _ensure(not head.startswith((b"MZ", b"\x7fELF", b"#!", b"PK\x03\x04")) and
                    (head.startswith(b"\x1f\x8b") and role not in {"pairs", "sv_targets"} or b"\0" not in head),
                    422, "binary", "Unexpected executable or binary format / 不接受可执行或未知二进制文件")
            receipt = dict(file_id=handle, role=role, bytes=received, sha256=sha.hexdigest())
            with self.lock:
                self.files[handle] = dict(receipt, task=task, path=path)
                self.uses[handle] = 0
                self.pending.pop(handle)
                committed = True
            return receipt
        finally:
            if not committed:
                with self.lock:
                    self.pending.pop(handle, None)
                path.unlink(missing_ok=True)

    def get(self, task, handle, role=None):
        with self.lock:
            entry = self.files.get(handle)
            _ensure(entry and entry["task"] == task, 404, "not_found", "Unknown session file / 暂存文件不存在")
            _ensure(not role or entry["role"] == role, 422, "role", "File role mismatch / 文件角色不匹配")
            return entry

    def release(self, task, handle):
        with self.lock:
            item = self.get(task, handle)
            _ensure(not self.uses[handle], 409, "in_use", "Input locked by a job / 文件正在使用")
            item["path"].unlink(missing_ok=True)
            del self.files[handle], self.uses[handle]

    def bind(self, task, refs):
        with self.lock:
            selected = {h: self.get(task, h, role) for h, role in refs.items()}
            for h in selected:
                self.uses[h] += 1
            return selected

    def unbind(self, selected):
        with self.lock:
            for h in selected:
                self.uses[h] -= 1

    @contextmanager
    def using(self, task, refs):
        selected = self.bind(task, refs)
        try:
            yield selected
        finally:
            self.unbind(selected)


def check_inputs(files):
    for item in files.values():
        p = item["path"]
        _ensure(p.is_file() and not p.is_symlink() and p.stat().st_size == item["bytes"] and
                hash_file(p) == item["sha256"], 409, "changed", "Input changed or expired / 原件已变化或过期")


def _layout(obj, selected):
    def extension(h):
        return ".gz" if is_gzip(selected[h]["path"]) else ""

    streams, supplements, materials = {}, {}, []
    if obj["task"] == PAN:
        for i, item in enumerate(obj["materials"], 1):
            row = {k: v for k,v in item.items() if k not in ("fasta_id", "gff3_id")}
            for field, suffix in (("fasta","fa"), ("gff3","gff3")):
                h = item[field+"_id"]
                name = f"M{i:04d}."+suffix+extension(h)
                row[field+"_name"] = name
                streams[name] = selected[h]
            materials.append(row)
        meta = dict(materials=materials, selector=obj["selector"], cluster_engine=obj["cluster_engine"])
    else:
        meta = {}
        streams["pairs.tsv"] = selected[obj["pairs_id"]]
        for key, prefix in (("reference", "ref"), ("query", "qry")):
            row = obj[key]
            meta[key] = dict(code=row["code"], assembly_id=row["assembly_id"])
            h = row["fasta_id"]
            streams[prefix+".fa"+extension(h)] = selected[h]
            if "gff3_id" in row:
                supplements[prefix+"_gff3"] = selected[row["gff3_id"]]
    return streams, supplements, meta


def _pair_paths(streams, supplements):
    return {**{n.split(".")[0]: v["path"] for n,v in streams.items()}, **{n: v["path"] for n,v in supplements.items()}}


def _file_records(files):
    return {name: {k: item[k] for k in ("bytes", "role", "sha256")} for name,item in files.items()}


def _warnings(obj, files, details):
    warnings = []

    def add(reason, role, i, description):
        warnings.append(dict(id=f"{role}.{i}.{reason}", code=reason, role=role, row=i, reason=description))

    if obj["task"] == PAN:
        seen = set()
        for i, (name,item) in enumerate(files.items(), 1):
            if item["sha256"] in seen:
                add("duplicate", item["role"], i, "Repeated content, verify sample identity / 内容重复，请核对材料身份")
            seen.add(item["sha256"])
        for i, row in enumerate(details, 1):
            if row["coordinate_conflicts"]:
                add("coordinates", "annotation", i, "Unmatched features need audit / 存在待审查的坐标异常")
    else:
        for i, row in enumerate(details["pairs"],1):
            if row["ratio"] < .8:
                add("ratio", "pairs", i, "Length ratio below 0.8 / 长度比低于 0.8，请复核")
        if "gff3_id" not in obj["reference"]:
            add("missing", "ref_gff3", 0, "T2.4 needs reference annotation / T2.4 需另补参考注释")
    return warnings


def _public_failure(exc, stage):
    if isinstance(exc, Issue):
        return exc.public(stage)
    return Issue("validation", "Check files, supported environment and available resources / "
                 "请核对文件、受支持环境与可用资源").public(stage)


def _validate_manifest(job, manifest):
    folder = job["folder"]/"archive"
    path = folder/"manifest.json"
    info = job["state"]
    _ensure(info.get("manifest_sha256") and info["manifest_sha256"] == manifest and path.is_file()
            and not path.is_symlink() and hash_file(path) == manifest, 409, "manifest", "Stale manifest / 清单已变化")
    data = unique_json(path.read_bytes())
    _ensure(data["job_key"] == info["key"] and data["task"] == info["task"] and
            data["plan_sha256"] == info["plan_sha256"], 409, "manifest", "Result binding mismatch / 结果归属不符")
    return data


def _verified_file(job, manifest, name):
    path = job["folder"]/"archive"/name
    entry = manifest["files"].get(name)
    _ensure(entry and path.is_file() and not path.is_symlink() and path.stat().st_size == entry["bytes"]
            and hash_file(path) == entry["sha256"], 409, "changed", "File digest mismatch / 文件摘要不符")
    return path


def _seal(job, folder, state, check):
    dest, record = job["folder"]/"archive", job["state"]
    task = record["task"]
    dest.mkdir(mode=0o700)
    files = []
    if folder is not None:
        worker = unique_json((folder/wire.WORKER_MANIFEST).read_bytes())
        for name in [*worker["files"], wire.WORKER_MANIFEST]:
            check()
            target = dest/name
            target.parent.mkdir(exist_ok=True, parents=True)
            shutil.copyfile(folder/name, target)
            files.append(name)
    save(dest/"desktop.json", dict(warnings=record["warnings"], status=state["status"], error=state.get("error")))
    files.append("desktop.json")
    manifest = dict(format="phytoflow.b4-result/1", version=__version__, task=task, job_key=record["key"],
                    importable=state["status"] == "complete", plan_sha256=record["plan_sha256"],
                    policy=wire.POLICY, inputs=job["inputs"], metadata=job["meta"],
                    coordinates=("GFF3 and CDS parts: 1-based inclusive" if task == PAN else
                        "syri.out and GFF3: 1-based inclusive. BED, blocks and event_map: 0-based half-open. "
                        "INS: cut. VCF: 1-based anchor. TRA: two reference loci."),
                    files=wire.entries(dest, files))
    save(dest/"manifest.json", manifest)
    pending = job["folder"]/"sealed.zip"
    wire.seal_zip(dest, pending, [*files, "manifest.json"], check)
    result = job["folder"]/"results.zip"
    pending.replace(result)
    return dict(manifest_sha256=hash_file(dest/"manifest.json"), archive_sha256=hash_file(result),
                files=manifest["files"], importable=manifest["importable"])


def _summary(info):
    return {k: info[k] for k in ("key", "task", "backend", "status", "stage", "submitted", "warning_count")}



class Jobs:
    def __init__(self, data_dir, profiles):
        base = Path(data_dir)/"comparative-b4"
        base.mkdir(mode=0o700, exist_ok=True, parents=True)
        self.session = tempfile.TemporaryDirectory(prefix="session-", dir=base)
        self.root = Path(self.session.name)
        self.profiles = profiles
        self.uploads = Uploads(self.root/"uploads")
        self.lock = threading.RLock()
        self.compute = ThreadPoolExecutor(max_workers=1, thread_name_prefix="pf-b4")
        self.previews = threading.BoundedSemaphore(1)
        self.jobs = {}
        self.submissions = {}
        self.closed = False

    def close(self):
        """Stop queued work, notify running workers, join and release only this session's files."""
        with self.lock:
            self.closed = True
            pending = [j for j in self.jobs.values() if not j["done"].is_set()]
            for job in pending:
                self.cancel(job["state"]["task"], job["state"]["key"])
        self.compute.shutdown(wait=True, cancel_futures=True)
        for job in pending:
            job["done"].wait()
        with self.previews:
            self.session.cleanup()

    def release(self, task, handle):
        with self.lock:
            self.uploads.release(task, handle)
            for job in self.jobs.values():
                state = job["state"]
                if handle not in job["refs"] or state["status"] != "complete":
                    continue
                state["importable"] = False
                message = "Original released. Restage inputs and rerun to transfer / 原件已释放，请重新暂存并运行后交接"
                state["errors"] = [Issue("released", message).public("handoff")]
                for section in state["handoff"].values():
                    for item in ([section] if task == SYRI else section.values()):
                        item.update(ready=False, reason=message)

    @contextmanager
    def _preview(self):
        _ensure(not self.closed, 409, "closed", "Session closed / 已关闭会话")
        _ensure(self.previews.acquire(blocking=False), 429, "busy", "Another validation in progress / 另有校验正在运行")
        try:
            yield
        finally:
            self.previews.release()

    def _environment(self, obj):
        backend, threads = obj["backend"], obj["threads"]
        profile, safe, dirs = None, {}, []
        if backend == "ssh":
            profile = self.profiles.get(obj["profile_id"])
            require(profile and threads <= min(8, profile.max_threads), "profile",
                    "Saved SSH profile or limit unavailable / 核对保存的配置与线程上限")
            safe = {k: getattr(profile, k, None) for k in
                    ("id", "host", "port", "username", "max_threads", "remote_work_root", "load_guard_ratio")}
        else:
            require(backend != "native" or sys.platform == "linux", "native",
                    "Native B4.1 requires Linux / 本机模式仅支持 Linux")
            require(backend != "wsl" or sys.platform == "win32", "wsl", "WSL requires Windows / WSL 需 Windows")
            dirs = [d for d in os.environ.get("PHYTOFLOW_B4_BIN_DIRS", "").split(":") if d]
        args = dict(b4_version=1, backend=backend, threads=threads, seed=obj["seed"],
                    bin_dirs=dirs, workers=wire.worker_hashes())
        if obj["task"] == PAN:
            args["cluster_engine"] = obj["cluster_engine"]
        if backend != "native":
            args["stream_protocol"] = wire.PROTOCOL
        if profile:
            args["load_guard_ratio"] = float(profile.load_guard_ratio)
        return args, profile, digest(canonical(safe))

    def _plan(self, obj, selected):
        task = obj["task"]
        public = dict(ready=False, plan={}, limits=LIMITS, tools={}, missing=[], errors=[], warnings=[], plan_sha256="")
        context = {}
        try:
            check_inputs(selected)
            streams, supplements, meta = _layout(obj, selected)
            size = sum(f["bytes"] for f in streams.values())
            local = sum(f["bytes"] for f in supplements.values())
            require(size <= MAX_JOB, "stream_limit", "Input streams exceed 16 GiB / 跨端输入超过 16 GiB")
            args, profile, profile_sha = self._environment(obj)
            cap = capacity(self.root)
            desk = dict(required_free_bytes=4*GiB, required_ram_bytes=520*MiB)
            wire.capacity_check(cap, desk, 1)
            with tempfile.TemporaryDirectory(dir=self.root) as tmp:
                directory = Path(tmp)

                def inspect_capacity():
                    if shutil.disk_usage(directory).free <= 4*GiB:
                        raise Issue("index_space", "Insufficient indexing space / 索引空间不足")

                if task == PAN:
                    budgets, details = pan_prep.inspect(meta["materials"], {n: e["path"] for n,e in streams.items()},
                                                       directory, inspect_capacity)
                    expanded_local = 0
                else:
                    budgets, details = syri_pair.inspect(_pair_paths(streams, supplements), directory, inspect_capacity)
                    expanded_local = sum(d["expanded"] for d in details["annotations"].values())
                budgets["S"] = size
                resources = wire.resource_plan(task, budgets, obj["threads"])
                desk["required_free_bytes"] += 2*(budgets["U"]+expanded_local)
                if obj["backend"] == "native":
                    desk["required_free_bytes"] += resources["required_free_bytes"]-size
                desk.update(staged_bytes=size+local, supplement_bytes=local, capacity=cap)
                wire.capacity_check(cap, desk, 1)
                public["plan"] = dict(task=task, backend=obj["backend"], details=details, desktop=desk, **resources)
                warnings = _warnings(obj, streams, details)
                public["warnings"] = warnings
                probe = dict(args, task=PROBE, probe_task=task, inputs={}, input_streams={}, budget=budgets)
                (directory/"inputs").mkdir()
                state = bridge.bridge(directory, probe, profile, lambda _: None, lambda: False)
                report = unique_json((directory/"received"/"preflight.json").read_bytes())
                if report:
                    public["tools"] = report["tools"]
                    public["missing"] = next(iter(report["missing"].values()))
                    public["plan"]["capacity"] = report["capacity"]
                if state["status"] != "complete":
                    public["errors"].append(state.get("error", _public_failure(None, PROBE)))
                    return public, context
                require(not public["missing"], "tools", "Required tools missing or unsupported / 工具缺失或版本不受支持",
                        repair="Check tool environment and supported versions / 请按版本清单检查计算环境")
                wire.capacity_check(report["capacity"], resources, obj["threads"])
                settings = {**args, **meta, "task": task, "budget": budgets, "tool_identity": report["tools"],
                            "inputs": {n:f["sha256"] for n,f in streams.items()},
                            "input_streams": {n:f["bytes"] for n,f in streams.items()}}
                files = _file_records({**streams, **supplements})
                plan_sha = digest(canonical(dict(settings=settings, inputs=files, details=details, warnings=warnings,
                    profile_sha256=profile_sha, policy_version=wire.POLICY, software_version=__version__)))
                public.update(ready=True, plan_sha256=plan_sha)
                context = dict(settings=settings, meta=meta, profile=profile, inputs=files, streams=streams,
                               supplements=supplements)
        except Failure:
            raise
        except Exception as exc:
            public["errors"].append(_public_failure(exc, PROBE))
            if isinstance(exc, Issue) and exc.report:
                public["plan"]["details"] = exc.report
        return public, context

    def preflight(self, task, raw):
        try:
            obj = _request(task, raw)
        except Issue as exc:
            if exc.code not in ("duplicate_material", "mixed_materials"):
                raise
            return dict(ready=False, plan={}, limits=LIMITS, tools={}, missing=[], errors=[exc.public(PROBE)],
                        warnings=[], plan_sha256="")
        with self._preview(), self.uploads.using(task, _refs(obj)) as selected:
            return self._plan(obj, selected)[0]

    def submit(self, task, raw):
        obj = _request(task, raw, submit=True)
        identity = task, obj["submission_id"]
        fingerprint = digest(canonical(obj))
        with self.lock:
            previous = self.submissions.get(identity)
            if previous:
                _ensure(previous["digest"] == fingerprint, 409, "resubmit", "Submission ID already used / 提交编号已使用")
            else:
                _ensure(sum(j["state"]["status"] not in TERMINAL for j in self.jobs.values()) < MAX_PENDING,
                        429, "queue", "One running and one waiting job allowed / 仅允许一项运行和一项排队")
                ticket = self.submissions[identity] = dict(digest=fingerprint, resolved=threading.Event())
        if previous:
            previous["resolved"].wait()
            _ensure("key" in previous, 409, "retry", "Original validation failed / 首次提交未通过")
            with self.lock:
                return _summary(self.jobs[previous["key"]]["state"])
        selected = None
        try:
            selected = self.uploads.bind(task, _refs(obj))
            with self._preview():
                view, context = self._plan(obj, selected)
            _ensure(view["ready"] and view["plan_sha256"] == obj["plan_sha256"] and
                    sorted(w["id"] for w in view["warnings"]) == obj["acknowledged"], 409, "stale_plan",
                    "Plan or warnings changed. Preflight again / 计划、环境或告警变化，请重新预检")
            key = PREFIX[task] + secrets.token_hex(12)
            folder = self.root/key
            folder.mkdir(mode=0o700)
            state = dict(key=key, task=task, backend=obj["backend"], status="queued", stage="validate",
                         submitted=time.time(), warning_count=len(view["warnings"]), warnings=view["warnings"],
                         errors=[], plan_sha256=view["plan_sha256"], transferred_bytes=0,
                         total_bytes=context["settings"]["budget"]["S"], cancel_requested=False, importable=False,
                         files={}, handoff={}, manifest_sha256="", archive_sha256="")
            job = dict(**context, state=state, folder=folder, selected=selected, refs=_refs(obj), stop=threading.Event(),
                       done=threading.Event())
            with self.lock:
                _ensure(not self.closed, 409, "closed", "Session closed / 已关闭会话")
                self.jobs[key] = job
                try:
                    job["future"] = self.compute.submit(self._run, job)
                except Exception:
                    self.jobs.pop(key)
                    raise
                ticket["key"] = key
                return _summary(state)
        finally:
            with self.lock:
                if "key" not in ticket:
                    self.submissions.pop(identity, None)
                    if selected:
                        self.uploads.unbind(selected)
                ticket["resolved"].set()

    def _run(self, job):
        state, settings = job["state"], job["settings"]
        task = state["task"]
        final = dict(status="failed", importable=False)
        stop = job["stop"]

        def check():
            if stop.is_set():
                raise wire.Cancelled()

        def notify(name):
            with self.lock:
                if name.startswith("bytes_"):
                    state["transferred_bytes"] = int(name.split("_")[1])
                elif name in ("validate", "transfer", "extract", "align", "cluster", "call", "reconcile", "seal"):
                    state["stage"] = name

        try:
            check()
            with self.lock:
                state["status"] = "running"
            check_inputs(job["selected"])
            with tempfile.TemporaryDirectory(dir=job["folder"]) as tmp:
                work = Path(tmp)
                (work/"inputs").mkdir()
                for name, item in job["streams"].items():
                    check()
                    # A same-volume, application-created private name. Never a user-supplied link.
                    try:
                        os.link(item["path"], work/"inputs"/name)
                    except OSError:
                        with item["path"].open("rb") as src, (work/"inputs"/name).open("xb") as dst:
                            while block := src.read(MiB):
                                check()
                                dst.write(block)
                receipt = bridge.bridge(work, settings, job["profile"], notify, stop.is_set)
                check()
                check_inputs(job["selected"])
                received = work/"received"
                if receipt["status"] == "complete":
                    notify("reconcile")
                    if task == PAN:
                        summary, handoff = pan_prep_handoff.verify(received/"outputs", settings, work, check)
                    else:
                        paths = _pair_paths(job["streams"], job["supplements"])
                        summary, handoff = syri_pair_project.verify(received/"outputs", settings, work, paths, check)
                    final.update(summary=summary, handoff=handoff)
                elif receipt["status"] == "cancelled":
                    raise wire.Cancelled()
                else:
                    final["errors"] = [receipt.get("error", _public_failure(None, state["stage"]))]
                notify("seal")
                final.update(_seal(job, received, receipt, check))
                check()
                final["status"] = receipt["status"]
        except wire.Cancelled:
            final = dict(status="cancelled", importable=False)
        except wire.Interrupted:
            final = dict(status="interrupted", importable=False, errors=[
                Issue("interrupted", "Node completion unconfirmed / 计算端退出未确认，请检查环境，勿自动重提").public(state["stage"])])
        except Exception as exc:
            error = _public_failure(exc, state["stage"])
            final = dict(status="failed", errors=[error], importable=False)
            if not (job["folder"]/"archive").exists():
                try:
                    final.update(_seal(job, None, dict(status="failed", error=error), lambda: None))
                except Exception:
                    pass
        finally:
            with self.lock:
                self.uploads.unbind(job["selected"])
                if stop.is_set() and final.get("status") == "complete":
                    final = dict(status="cancelled", importable=False)
                state.update(final, finished=time.time())
                if state["status"] != "complete":
                    state.update(handoff={}, importable=False)
                job["done"].set()

    def _job(self, task, key):
        with self.lock:
            job = self.jobs.get(key)
            _ensure(job and JOB_KEY.fullmatch(key) and key.startswith(PREFIX[task]) and job["state"]["task"] == task,
                    404, "not_found", "Unknown session job / 作业不存在")
            return job

    def wait(self, key, timeout=None):
        """Block on the completion event for local acceptance clients. Not an HTTP polling route."""
        return self.jobs[key]["done"].wait(timeout)

    def status(self, task, key, wait_seconds=0):
        job = self._job(task, key)
        need(type(wait_seconds) is int and 0 <= wait_seconds <= 120, "Invalid wait duration")
        if wait_seconds:
            job["done"].wait(wait_seconds)
        with self.lock:
            return deepcopy(job["state"])

    def history(self, task):
        with self.lock:
            return [_summary(j["state"]) for j in reversed(list(self.jobs.values())) if j["state"]["task"] == task][:30]

    def cancel(self, task, key):
        with self.lock:
            job = self._job(task, key)
            state = job["state"]
            if state["status"] not in TERMINAL:
                state["cancel_requested"] = True
                job["stop"].set()
                if job["future"].cancel():
                    self.uploads.unbind(job["selected"])
                    state.update(status="cancelled", finished=time.time())
                    job["done"].set()
            return deepcopy(state)

    def table(self, task, key, kind, offset, limit):
        job = self._job(task, key)
        _ensure(kind in TABLES[task], 404, "table", "Unknown table / 表格不存在")
        info = job["state"]
        _ensure(info["status"] in ("complete", "failed") and info["manifest_sha256"],
                409, "not_ready", "No verified output / 暂无核验产物")
        name = "outputs/"+TABLES[task][kind]
        manifest = _validate_manifest(job, info["manifest_sha256"])
        path = _verified_file(job, manifest, name)
        page, total = [], 0
        with path.open(encoding="utf-8") as f:
            header = f.readline().rstrip("\n").split("\t")
            for line in f:
                if offset <= total < offset+limit:
                    page.append(line.rstrip("\n").split("\t"))
                total += 1
        return dict(header=header, rows=page, offset=offset, limit=limit, total=total,
                    sha256=manifest["files"][name]["sha256"])

    def download(self, task, key):
        job = self._job(task, key)
        info = job["state"]
        path = job["folder"]/"results.zip"
        _ensure(info["status"] in ("complete", "failed") and info.get("archive_sha256") and path.is_file()
                and not path.is_symlink() and hash_file(path) == info["archive_sha256"],
                409, "archive", "No verified archive / 暂无已核验结果包")
        _validate_manifest(job, info["manifest_sha256"])
        return path

    @contextmanager
    def _handoff(self, task, key, manifest_sha, extra=None):
        job = self._job(task, key)
        state = job["state"]
        _ensure(not any(e["code"] == "released" for e in state["errors"]), 409, "released",
                "Original released. Restage and rerun / 原件已释放，请重新暂存并运行")
        _ensure(state["status"] == "complete" and state["importable"], 409, "not_ready",
                "No successful result / 作业未通过核验")
        manifest = _validate_manifest(job, manifest_sha)
        with self._preview(), self.uploads.using(task, {**job["refs"], **(extra or {})}) as selected:
            check_inputs(selected)
            for name in manifest["files"]:
                _verified_file(job, manifest, name)
            yield job, job["folder"]/"archive"/"outputs", selected

    def pan_input(self, key, data):
        need(isinstance(data, dict) and set(data) <= {"manifest_sha256", "scope", "matrix_type", "acknowledge_exclusions"}
             and data.get("matrix_type") in ("copies", "presence") and data.get("scope", "strict") in
             ("strict", "eligible_only") and type(data.get("acknowledge_exclusions", False)) is bool,
             "Invalid matrix options")
        scope, kind = data.get("scope", "strict"), data["matrix_type"]
        ack, sha = data.get("acknowledge_exclusions", False), data["manifest_sha256"]
        with self._handoff(PAN, key, sha) as (job, out, _):
            _ensure(scope == "strict" or ack, 409, "denominator", "Confirm exclusions / 请确认排除清单")
            _ensure(job["state"]["handoff"][scope][kind]["ready"], 409, "large", "T1 limit / T1 容量超限")
            n = job["state"]["summary"]["groups"] * (len(job["meta"]["materials"])+1)
            _ensure((capacity(self.root)["available"] or 0) >= 256*MiB + n*160, 409, "capacity",
                    "Not enough memory for local T1 preview / T1 预览可用内存不足")
            return pan_prep_handoff.payload(out, key, sha, kind, scope, ack, job["state"]["handoff"], self.root)

    def sv_project(self, key, data, directory):
        need(isinstance(data, dict) and set(data) <=
             {"manifest_sha256", "format", "sv_options", "reference_gff3_id", "targets_id"} and
             data.get("format") in ("bed", "vcf"), "Invalid project options")
        fmt, sha = data["format"], data["manifest_sha256"]
        opts = syri_pair_project.options(data["sv_options"])
        extra = {}
        for field, role in (("reference_gff3_id","ref_gff3"), ("targets_id","sv_targets")):
            if field in data:
                need(_strict_id(data[field]) and data[field] not in extra, "Supplement ID required")
                extra[data[field]] = role
        with self._handoff(SYRI, key, sha, extra) as (job, out, selected):
            _ensure(job["state"]["handoff"][fmt]["records"] > 0, 409, "empty",
                    "No records for this format / 此格式无记录")
            paths = _pair_paths(job["streams"], job["supplements"])
            for h, role in extra.items():
                item = selected[h]
                _ensure(role not in paths or hash_file(paths[role]) == item["sha256"], 409, "supplement",
                        "Bound reference annotation differs / 与原参考注释不一致")
                paths[role] = item["path"]
            _ensure("ref_gff3" in paths, 409, "annotation", "Supply reference GFF3 / 请补齐参考注释")
            archive, review, audit = syri_pair_project.project(out, directory, sha, job["settings"], paths, fmt, opts)
            save(job["folder"]/("review-"+review["settings_sha256"]+".json"),
                 dict(audit=audit, options=opts, receipt=review))
            return archive, audit["zip_sha256"], review
