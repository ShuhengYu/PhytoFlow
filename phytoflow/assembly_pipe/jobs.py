"""Private staging, explicit submission, detached job monitoring and verified M1 imports."""
from __future__ import annotations

from contextlib import contextmanager
import hashlib
import json
import os
import re
from pathlib import Path
import secrets
import shutil
import tempfile
import threading
import time

from phytoflow.comparative.results import seal
from phytoflow.comparative.tools import hash_file, need, save
from phytoflow.evolution.remote import fingerprint, validate
from phytoflow.genome_qc.engine import assess
from phytoflow.genome_qc.model import Options
from . import receipts, transport
from .inputs import FILE_ID, GIB, MIB, MAX_SESSION, MAX_TRANSFER, file_kind, inspect_file
from .models import JOB, Staged, plan

PENDING = {"queued", "running"}


def _load(p):
    return json.loads(p.read_bytes())


def _write(path, value):
    draft = path.with_suffix(".next")
    save(draft, value)
    os.replace(draft, path)


def _new_folder(root):
    folder = root / ("asm_" + secrets.token_hex(16))
    folder.mkdir(mode=0o700)
    (folder / "job").mkdir(mode=0o700)
    return folder


class Uploads:
    """The capabilities are session-scoped. The OS never opens a user-provided path."""

    def __init__(self, root):
        self.temp = tempfile.TemporaryDirectory(prefix="input-", dir=root)
        self.items = {}
        self.lock = threading.RLock()
        self.busy = 0
        self.receiving = False

    @contextmanager
    def upload(self, role, name, size):
        kind = file_kind(role, name)
        suffix = {"gff": ".gff3", "fastq": ".fq", "fasta": ".fa"}[kind]
        if name.lower().endswith(".gz"):
            suffix += ".gz"
        with self.lock:
            need(not self.receiving, "Finish the current upload first / 请等待当前文件上传完成")
            need(len(self.items) < 24 and type(size) is int and 0 < size <= MAX_TRANSFER
                 and sum(item.size for item in self.items.values()) + size <= MAX_SESSION,
                 "Max 16 GiB per file, 24 GiB and 24 files per session / 单文件上限 16 GiB，会话共 24 GiB、24 个文件")
            need(shutil.disk_usage(self.temp.name).free > size + 64 * MIB,
                 "Insufficient staging space / 暂存空间不足")
            self.receiving = True
        key = secrets.token_hex(16)
        path = Path(self.temp.name) / (key + suffix)
        digest = hashlib.sha256()
        opened = False
        try:
            with path.open("xb") as out:
                opened = True

                def write(chunk):
                    need(out.tell() + len(chunk) <= size, "Too many bytes / 文件超出声明长度")
                    out.write(chunk)
                    digest.update(chunk)

                def finish():
                    need(out.tell() == size, "Incomplete input / 文件传输不完整")
                    out.flush()
                    stats, lengths = inspect_file(path, role, name)
                    item = Staged(key, role, path, suffix, size, digest.hexdigest(), stats, lengths)
                    with self.lock:
                        self.items[key] = item
                    return item.receipt()

                yield write, finish
        finally:
            with self.lock:
                self.receiving = False
                if opened and key not in self.items:
                    path.unlink(missing_ok=True)

    def discard(self, key):
        with self.lock:
            need(FILE_ID.fullmatch(key) and key in self.items, "Unknown file / 暂存文件不存在")
            need(not self.busy, "Inputs in use / 输入正在使用")
            self.items[key].path.unlink(missing_ok=True)
            del self.items[key]

    @contextmanager
    def acquire(self, req):
        with self.lock:
            need(all(k in self.items for k in req.files), "Inputs expired. Select again / 暂存已释放，请重选文件")
            selected = [self.items[k] for k in req.files]
            self.busy += 1
        try:
            yield plan(req, selected)
        finally:
            with self.lock:
                self.busy -= 1


class Jobs:
    def __init__(self, root, profiles):
        self.root = Path(root) / "assembly-pipe"
        self.root.mkdir(mode=0o700, parents=True, exist_ok=True)
        need(not self.root.is_symlink(), "Linked job store / 作业目录不可为链接")
        self.profiles = profiles
        self.uploads = Uploads(self.root)
        self.active = {}
        self.lock = threading.RLock()
        self.slot = threading.BoundedSemaphore(1)

    def folder(self, key):
        path = self.root / key
        need(JOB.fullmatch(key) and path.is_dir() and not path.is_symlink(),
             "Unknown assembly job / 组装任务不存在")
        return path

    def _profile(self, req):
        if req.backend != "ssh":
            return None
        profile = validate(self.profiles.get(req.profile_id), "")
        need(req.threads <= profile.max_threads, "Too many SSH threads / 超出服务器配置线程上限")
        return profile

    def _local(self, req, params, blockers):
        budget = params["resources"]
        # Stream already-staged inputs directly. Only reserve space for the results here.
        required = 3 * GIB
        if shutil.disk_usage(self.root).free < required:
            blockers.append("Insufficient local disk space / 本机归档空间不足")
        blocked = dict(ready=False, blockers=blockers, resources=budget, tools={},
                       advice="Review estimates and move large jobs to a cluster / 请核对估算，大任务建议转集群")
        if blockers:
            return None, blocked
        try:
            return self._profile(req), None
        except ValueError as exc:
            blockers.append(str(exc))
            return None, blocked

    def preflight(self, req):
        need(self.slot.acquire(False), "Another assembly operation is active / 已有组装任务或预检")
        try:
            with self.uploads.acquire(req) as (params, files, blockers):
                profile, blocked = self._local(req, params, blockers)
                if blocked:
                    return blocked
                with tempfile.TemporaryDirectory(dir=self.root, prefix="probe-") as temp:
                    folder = _new_folder(Path(temp))
                    try:
                        return transport.send(folder, params, profile, files, "probe")
                    except (ValueError, transport.ConnectionLost) as exc:
                        return dict(ready=False, blockers=[str(exc)], resources=params["resources"], tools={})
        finally:
            self.slot.release()

    def submit(self, req):
        need(self.slot.acquire(False), "Another assembly operation is active / 已有组装任务或预检")
        try:
            with self.uploads.acquire(req) as (params, files, blockers):
                profile, blocked = self._local(req, params, blockers)
                if blocked:
                    raise ValueError(" · ".join(blocked["blockers"]))
                folder = _new_folder(self.root)
                info = dict(key=folder.name, task=req.task, backend=req.backend, status="queued",
                            stage="queued", started=time.time())
                _write(folder / "state.json", info)
                save(folder / "origin.json", dict(profile_id=req.profile_id,
                     profile=fingerprint(profile) if profile else ""))
                self._start(folder, info.copy(), params, profile, req)
                return info
        except BaseException:
            self.slot.release()
            raise

    def reattach(self, key):
        """Only poll a known job. Never regenerate a request or relaunch a computation."""
        need(self.slot.acquire(False), "Assembly busy / 已有组装任务")
        try:
            folder = self.folder(key)
            info = self.status(key)
            need(info["status"] == "interrupted" and info.get("attempted"),
                 "Only detached jobs can reconnect / 仅允许重连已提交任务")
            origin = _load(folder / "origin.json")
            profile = None
            if info["backend"] == "ssh":
                profile = validate(self.profiles.get(origin["profile_id"]), "")
                need(fingerprint(profile) == origin["profile"], "SSH profile changed / 服务器配置发生变化")
            settings = _load(folder / "job/settings.json")
            info.update(status="running", stage="reconnecting", error="")
            _write(folder / "state.json", info)
            self._start(folder, info.copy(), settings, profile, None)
            return info
        except BaseException:
            self.slot.release()
            raise

    def _start(self, folder, info, params, profile, req):
        stop = threading.Event()
        with self.lock:
            self.active[folder.name] = stop
        try:
            threading.Thread(target=self._run, args=(folder, info, params, profile, req, stop),
                             daemon=True, name="pf-assembly").start()
        except BaseException:
            with self.lock:
                self.active.pop(folder.name, None)
            raise

    def _run(self, folder, info, settings, profile, req, stop):
        key, work = folder.name, folder / "job"

        def report(stage, **values):
            info.update(stage=stage, **values)
            with self.lock:
                _write(folder / "state.json", info)

        def update():
            if stop.is_set():
                report("cancelling")
                return "cancel"
            return "poll"

        state = None
        try:
            if req is not None:
                report("preflight", status="running")
                with self.uploads.acquire(req) as (params, files, blockers):
                    need(not blockers and params == settings, "Changed inputs / 输入已修改")
                    result = transport.send(folder, settings, profile, files, "probe", stop.is_set)
                    if not result["ready"]:
                        save(work / "preflight.json", result)
                        raise ValueError(" · ".join(result["blockers"]))
                    need(not stop.is_set(), "Cancelled / 任务已取消")
                    report("transferring", attempted=True)
                    transport.send(folder, settings, profile, files, "launch", stop.is_set)
            start = time.monotonic()
            while True:
                if time.monotonic() - start > 24 * 3600:
                    raise transport.ConnectionLost("Monitoring expired / 监控超时，请重连")
                receipt = transport.control(folder, info["backend"], profile, update())
                if receipt["status"] != "running":
                    break
                report("cancelling" if stop.is_set() else receipt["stage"])
                # Cancellation remains pending until the worker confirms termination.
                time.sleep(1 if stop.is_set() else (2 if time.monotonic() - start < 60 else 6))
            if "result" not in receipt:
                raise ValueError(receipt.get("error", "Worker produced no result / 计算端未生成回执"))
            report("receiving")
            state = transport.receive(folder, settings, profile, receipt["result"])
            need(state["status"] == receipt["status"], "Unexpected final state / 完成状态不符")
            if state["status"] == "complete":
                report("verifying")
                receipts.verify(work, state)
        except transport.ConnectionLost as exc:
            if info.get("attempted"):
                report("disconnected", status="interrupted", error=str(exc))
                return
            state = dict(status="failed", error=str(exc))
        except Exception as exc:
            state = dict(status="cancelled" if stop.is_set() else "failed", error=str(exc)[:1800])
        finally:
            try:
                if state is not None:
                    state.update(key=key, task=info["task"], settings=settings)
                    report("archiving")
                    identity = seal(work, state, folder / "results.zip")
                    entries = _load(work / "manifest.json")["files"]
                    outputs = {name: item for name, item in entries.items() if name.startswith("outputs/")}
                    report(state["status"], status=state["status"], error=state.get("error", ""),
                           stats=state.get("stats", {}), outputs=outputs, warnings=state.get("warnings", []),
                           finished=time.time(), **identity)
            except Exception as exc:
                report("archive_failed", status="failed", error=str(exc)[:600])
            finally:
                with self.lock:
                    self.active.pop(key, None)
                self.slot.release()

    def status(self, key):
        folder = self.folder(key)
        with self.lock:
            state = _load(folder / "state.json")
            need(state["key"] == key, "Mismatched job / 任务记录不符")
            if key not in self.active and state["status"] in PENDING:
                state.update(status="interrupted", stage="disconnected")
            return state

    def history(self):
        items = []
        for d in self.root.iterdir():
            if JOB.fullmatch(d.name) and not d.is_symlink() and (d / "state.json").is_file():
                try:
                    items.append(self.status(d.name))
                except (OSError, ValueError, KeyError):
                    continue
        return sorted(items, key=lambda x: x["started"], reverse=True)[:30]

    def cancel(self, key):
        self.folder(key)
        with self.lock:
            need(key in self.active, "No active task / 请先重连或检查任务状态")
            self.active[key].set()
            return self.status(key)

    def download(self, key):
        state = self.status(key)
        archive = self.folder(key) / "results.zip"
        need(archive.is_file() and not archive.is_symlink() and state.get("archive_sha256") == hash_file(archive),
             "Results unavailable or changed / 结果包未就绪或摘要不符")
        return archive

    def import_m1(self, key, session):
        info = self.status(key)
        files, manifest, settings = receipts.verified_files(self.folder(key), info)
        stats = info["stats"]
        tools = ", ".join(k + " " + v for k, v in stats["versions"].items())
        note = (f"{key} · {info['backend']} · {tools} · BUSCO {settings['lineage']} · "
                f"manifest SHA-256 {info['manifest_sha256']}")
        if "liftoff" in stats:
            audit = stats["liftoff"]
            note += (f" · Liftoff mapped {audit['mapped']}, review {audit['review']}, "
                     f"unmapped {audit['unmapped']}, unreported {audit['unreported']}")
            if audit["conflict"]:
                note += (f" · Liftoff conflicts {audit['conflict']} — mapped.gff3 withheld from M1 import; "
                         "review gene_audit.tsv and low_support.tsv")
            elif not audit["reported_genes"]:
                note += " · No reported genes, mapped.gff3 withheld from M1 import"
            if "target_cds" in audit:
                note += (f" · Missing CDS phase (reference) {audit['reference_missing_phase']}/{audit['reference_cds']}"
                         f" (target) {audit['target_missing_phase']}/{audit['target_cds']}")
            if audit.get("boundary_changes") is not None:
                note += f" · Self-transfer gene coordinate or strand changes {audit['boundary_changes']}"
        options = Options(label=f"PhytoFlow · {settings['task']} · {key[-8:]}", source=note,
                          expected_bp=settings["expected_bp"])
        result = assess(files, session.out, options, progress=session.progress)
        for role, item in result["inputs"].items():
            need(item["sha256"] == manifest["outputs/" + files[role].name]["sha256"],
                 "Input changed during M1 import / 回导期间输出文件发生变化")
        session.progress("ready", 0)
        session.data = result
        return result
