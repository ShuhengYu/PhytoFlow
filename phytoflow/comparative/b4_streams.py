"""Portable b4/1 transport. Never mix comparison control framing and assembly EOF framing."""
from __future__ import annotations

from contextlib import ExitStack, contextmanager
from email.parser import BytesHeaderParser
import hashlib
import io
import os
from pathlib import Path
import re
import select
import shutil
import stat
import subprocess
import sys
import tempfile
import threading
import time
import zipfile

if __package__:
    from . import admission, pan_prep, syri_pair
    from .pan_prep_io import (GiB, HEX64, MiB, Issue, canonical, digest, require, safe_code,
                              safe_name, unique_json)
    from .tools import (REQUIRES, SPECS, Recorder, capacity, dependency_group, hash_file, inventory, need, save)
else:
    import admission
    import pan_prep
    import syri_pair
    from pan_prep_io import (GiB, HEX64, MiB, Issue, canonical, digest, require, safe_code,
                             safe_name, unique_json)
    from tools import (REQUIRES, SPECS, Recorder, capacity, dependency_group, hash_file, inventory, need, save)

MAX_STREAM = 16 * GiB
MAX_OUTPUT = GiB
MARKER = b"PF_B4_END_V1"
PROTOCOL = "b4/1"
POLICY = "phytoflow.b4/1"
PAN, SYRI = "pan_prepare", "syri_pair"
PROBE = "preflight"
MAX_FILES = 25000
MAX_IDLE = 120
LOCAL_LOAD_RATIO = 1.0
WALL = 24 * 3600
VERSIONS = {"mmseqs2": "20.ae60e", "syri": "1.8.2", "minimap2": "2.31-r1302", "samtools": "1.25",
            "orthofinder": "2.5.5", "diamond": "2.1.11", "mcl": "22-282", "fastme": "2.1.6.3"}
WORKERS = {n+".py" for n in ("tools family sequences species runtime locus_io locus_search hap_alignment "
           "miniprot_search depth_extract admission evo_worker compute_node b4_streams pan_prep pan_prep_io "
           "pan_prep_models syri_pair syri_pair_events").split()}
WORKER_MANIFEST = "outputs/worker_manifest.json"
COMMON = {"b4_version", "task", "backend", "threads", "seed", "bin_dirs", "inputs", "input_streams",
          "workers", "budget"}
THREAD_ENV = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
              "BLIS_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
              "OMP_MAX_ACTIVE_LEVELS": "1"}


class Interrupted(RuntimeError):
    """Transport failed with no verifiable remote completion."""


class Cancelled(RuntimeError):
    pass


def resource_plan(task, budget, threads):
    need(task in (PAN, SYRI) and type(threads) is int and (1 if task == PAN else 2) <= threads <= 8,
         "Invalid task or thread budget")
    need(budget.keys() == set("SUPNGFE") and all(type(n) is int and n >= 0 for n in budget.values()),
         "Unknown size or budget")
    s,u,p,n,g,f,e = (budget[k] for k in "SUPNGFE")
    require(0 < s <= MAX_STREAM and 0 < u <= 64*GiB and e < MAX_OUTPUT, "task_size",
            "Input or minimum result exceeds the direct-run budget / 输入或最少回传量超限，请离线评估")
    if task == PAN:
        need(3 <= f <= 128 and g == 0, "Check material budget")
        disk = s + 2*u + 12*p + 16*n*f + 3*GiB
        ram = 2*GiB + 4*p + 512*n + 16*n*f + threads*256*MiB
    else:
        need(0 < g <= 1000000000 and not (f or p or n), "Check genome budget")
        disk = s + 2*u + 24*g + 3*GiB
        # G counts both assemblies. Preserve the large-job floor above 50 Mb.
        if g <= 50_000_000:
            ram = 1536*MiB + 12*g + threads*256*MiB
        else:
            ram = 4*GiB + 12*g + threads*512*MiB
    return dict(required_free_bytes=max(2*s+64*MiB, disk), required_ram_bytes=ram,
                policy_version=POLICY, components=budget)


def capacity_check(cap, plan, threads, used=0):
    require(cap.get("writable") and isinstance(cap.get("disk"), int) and
            cap["disk"] > max(64*MiB, plan["required_free_bytes"]-used), "free_space",
            "Insufficient writable space / 可用空间不足或不可写", repair="Check work volume / 核对工作卷")
    require(isinstance(cap.get("available"), int) and cap["available"] >= plan["required_ram_bytes"],
            "ram", "Insufficient or unknown available memory / 可用内存不足或未知",
            repair="Check free RAM and input scope / 请核对可用内存和数据规模")
    require(isinstance(cap.get("cpus"), int) and cap["cpus"] >= threads, "cpus",
            "Requested CPUs unavailable / 可见核心不足或未知", repair="Reduce threads and recheck / 降低线程后复检")


def _task(settings):
    return settings.get("probe_task", settings["task"])


def validate_streams(settings):
    paths, sizes = settings["inputs"], settings["input_streams"]
    task, probe = _task(settings), settings["task"] == PROBE
    need(isinstance(paths, dict) and isinstance(sizes, dict) and set(paths) == set(sizes) and
         all(type(n) is int and 0 < n <= MAX_STREAM for n in sizes.values()) and
         all(isinstance(s, str) and HEX64.fullmatch(s) for s in paths.values())
         and sum(sizes.values()) <= MAX_STREAM and "depth_streams" not in settings, "Invalid B4 stream map")
    need(settings["backend"] == "native" or settings.get("stream_protocol") == PROTOCOL, "Bad stream protocol")
    if probe:
        need(not paths and task in (PAN, SYRI), "Do not transfer probe inputs")
        return
    need(sum(sizes.values()) == settings["budget"]["S"], "Input size changed")
    if task == PAN:
        materials = settings["materials"]
        need(len(materials) == settings["budget"]["F"] and len(paths) == 2*len(materials), "Incomplete material set")
        codes = []
        for i, item in enumerate(materials, 1):
            need(set(item) == set(pan_prep.MATERIAL_FILES), "Unknown material fields")
            codes.append(safe_code(item["code"]))
            for field, suffix in (("fasta_name", "fa"), ("gff3_name", "gff3")):
                base = f"M{i:04d}."+suffix
                need(item[field] in (base, base+".gz") and item[field] in paths, "Unexpected material stream")
        need(codes == sorted(codes) and len({s.casefold() for s in codes}) == len(codes), "Check material order")
    else:
        need(task == SYRI and len(paths) == 3 and "pairs.tsv" in paths and
             all(name in paths or name+".gz" in paths for name in ("ref.fa", "qry.fa")), "Expected three pair streams")
        for side in ("reference", "query"):
            row = settings[side]
            need(set(row) == {"code", "assembly_id"}, "Unknown sequence metadata")
            safe_code(row["code"])
            safe_name(row["assembly_id"])
        need(settings["reference"]["code"].casefold() != settings["query"]["code"].casefold(), "Repeated sample")


def validate(settings):
    probe, backend, task = settings["task"] == PROBE, settings["backend"], _task(settings)
    expected = set(COMMON) | ({"probe_task"} if probe else {"tool_identity"})
    if backend != "native":
        expected.add("stream_protocol")
    if backend == "ssh":
        expected.add("load_guard_ratio")
    if task == PAN:
        expected.add("cluster_engine")
        need(settings["cluster_engine"] in pan_prep.METHODS, "Unknown cluster engine")
        if not probe:
            expected.update(("selector", "materials"))
            need(settings["selector"] in ("longest_cds", "longest_protein"), "Unknown representative selector")
    elif not probe:
        expected.update(("reference", "query"))
    need(settings.keys() == expected and settings["b4_version"] == 1 and
         backend in ("native", "wsl", "ssh") and (backend != "native" or task == PAN and sys.platform == "linux")
         and type(settings["seed"]) is int and 1 <= settings["seed"] <= 100000000, "Unexpected B4 settings")
    need(settings["workers"].keys() == WORKERS and all(HEX64.fullmatch(d) for d in settings["workers"].values()),
         "Unexpected worker manifest")
    dirs = settings["bin_dirs"]
    need(isinstance(dirs, list) and len(dirs) <= 16 and all(isinstance(d, str) and d.startswith("/")
         and ".." not in d.split("/") and not re.search(r"[:\x00-\x1f\\]", d) for d in dirs), "Check binary directory")
    plan = resource_plan(task, settings["budget"], settings["threads"])
    validate_streams(settings)
    return plan


def read_exact(read, size):
    buf = bytearray()
    while len(buf) < size:
        block = read(min(MiB, size-len(buf)))
        need(block and len(block) <= size-len(buf), "Truncated stream")
        buf.extend(block)
    return bytes(buf)


def receive(read, target, settings, check):
    """Single unbuffered reader shared with the bootstrap. The marker has a fixed offset."""
    validate_streams(settings)
    if settings["task"] == PROBE:
        return
    for name, size in sorted(settings["input_streams"].items()):
        sha = hashlib.sha256()
        with (target/name).open("xb") as f:
            while size:
                check()
                data = read(min(size, MiB))
                need(data and len(data) <= size, "Incomplete input stream")
                size -= len(data)
                sha.update(data)
                f.write(data)
        need(sha.hexdigest() == settings["inputs"][name], "Input digest mismatch")
    need(read_exact(read, len(MARKER)) == MARKER, "Invalid B4 end marker")


def control(fd):
    if select.select([fd], [], [], 0)[0]:
        data = os.read(fd, 1)
        need(not data, "Unexpected trailing data after B4 marker")
        raise Cancelled("Control channel closed")
    return False


def _guard(root, settings, plan, used):
    if settings["backend"] == "ssh":
        need(os.getpriority(os.PRIO_PROCESS, 0) >= 10, "SSH worker priority")
    remote = settings["backend"] == "ssh"
    try:
        ratio = settings["load_guard_ratio"] if remote else LOCAL_LOAD_RATIO
        admission.capacity_guard(ratio, settings["threads"])
    except (OSError, ValueError, AttributeError) as exc:
        raise Issue("remote_load" if remote else "local_load",
                    "SSH load too high or unknown / 远端负载过高或未知" if remote else
                    "Local one-minute load too high or unknown / 本机一分钟负载过高或未知",
                    repair="Check CPU load before a new preflight / 请先核对 CPU 负载再重新预检") from exc
    capacity_check(capacity(root), plan, settings["threads"], used)


def _occupied(root):
    """Disk already charged to this private working tree, counting hard-linked data only once."""
    seen, total = set(), 0
    for path in root.rglob("*"):
        if path.is_symlink() or not path.is_file():
            continue
        info = path.stat()
        identity = (info.st_dev, info.st_ino)
        if info.st_ino and identity in seen:
            continue
        seen.add(identity)
        total += min(info.st_size, getattr(info, "st_blocks", (info.st_size+511)//512)*512)
    return total


def _installed_version(prefix, name):
    """Inspect metadata without importing a package or falling back to the host's environment."""
    entries = set()
    for packages in (prefix/"lib").glob("python*/site-packages"):
        entries.update(packages.glob(name+"-*.dist-info/METADATA"))
        for egg in packages.glob(name+"-*.egg-info"):
            entries.add(egg/"PKG-INFO" if egg.is_dir() else egg)
    versions = set()
    for meta in entries:
        try:
            with meta.open("rb") as stream:
                header = BytesHeaderParser().parsebytes(stream.read(65536))
        except OSError:
            return None
        values = header.get_all("Version", [])
        if (len(values) != 1 or not re.fullmatch(r"[0-9][a-zA-Z0-9.+_-]{0,63}", str(values[0]))
                or [str(x).lower() for x in header.get_all("Name", [])] != [name]):
            return None
        versions.add(str(values[0]))
    return versions.pop() if len(versions) == 1 else None


def _dependencies(info):
    """Hash a Python launcher with its actual interpreter, package code and extension modules."""
    tool = info["tool"]
    if tool not in ("orthofinder", "syri") or info["state"] != "ready":
        return
    prefix = Path(info["path"]).parent.parent
    interpreter = prefix/"bin"/"python3"
    names = ["syri"] if tool == "syri" else ["scripts_of", "orthofinder"]
    dirs = [p for name in names for p in (prefix/"lib").glob("python*/site-packages/"+name) if p.is_dir()]
    if tool == "orthofinder":
        dirs.extend(p for p in (prefix/"bin"/"scripts_of", prefix/"bin"/"orthofinder_scripts") if p.is_dir())
    files = sorted({f for p in dirs for f in p.rglob("*") if f.suffix in (".py", ".so") and f.is_file()})
    if interpreter.is_file():
        files.append(interpreter)
    if files:
        info["support_sha256"] = digest(canonical([(f.name, hash_file(f)) for f in files]))
    versions = {}
    for name in (("numpy", "pandas", "pysam") if tool == "syri" else ("numpy", "scipy")):
        version = _installed_version(prefix, name)
        if version:
            versions[name] = version
    info["support_versions"] = versions
    approved = {"numpy": "2.3.5"}
    if tool == "syri":
        approved.update(pandas="3.1.2", pysam="0.24.1")
    else:
        approved.update(scipy="1.17.1")
    if versions != approved or not interpreter.is_file():
        info["state"] = "incompatible"


def identities(report):
    keys = ("state", "version", "exit", "sha256", "binary_sha256", "support_sha256", "support_versions")
    return {k: {key: item[key] for key in keys if key in item} for k, item in report["tools"].items()}


def _probe(root, settings):
    group = dependency_group(settings)
    if settings["bin_dirs"]:
        path = os.pathsep.join(settings["bin_dirs"])
        absent = [k for k in REQUIRES[group] if not any(shutil.which(exe, path=path) for exe in SPECS[k][0])]
        if absent:
            # An explicit environment is exclusive. Never silently switch to another installed tool.
            return dict(capacity=capacity(root), platform=sys.platform, python=sys.version.split()[0],
                        missing={group: absent}, tools={k: dict(state="missing" if k in absent else "not_checked",
                        version="") for k in REQUIRES[group]})
    report = inventory(root/"probe", dict(settings, threads=1), required=REQUIRES[group])
    missing = []
    for k, item in report["tools"].items():
        if item.get("version") != VERSIONS[k] or item.get("exit") != 0:
            if item["state"] == "ready":
                item["state"] = "unsupported"
        _dependencies(item)
        if item["state"] != "ready":
            missing.append(k)
    report["missing"] = {group: missing}
    return report


def _public_report(report):
    return dict(capacity=report["capacity"], platform=report["platform"], python=report["python"],
                tools=identities(report), missing=report["missing"], expected={k: VERSIONS[k] for k in report["tools"]})


def _redact(text, root, settings):
    for path in [str(root), *settings["bin_dirs"]]:
        text = text.replace(path, "<workspace>")
    return re.sub(r"(?<![\w:])/(?:[^/\s,'\";]+/)+([^\s,'\";]*)", r"<path>/\1", text)


def _public_commands(run, root, settings):
    if run is None:
        return []
    result = []
    for row in run.commands:
        public = dict(row, argv=[Path(row["argv"][0]).name, *row["argv"][1:]])
        result.append(public)
    return result


def verify_commands(settings, commands, tools, stats):
    task = settings["task"]
    if task == PAN:
        if settings["cluster_engine"] == "orthofinder":
            chain = [("orthofinder", pan_prep.orthofinder_args(settings["threads"]))]
            trace = stats["dependency_trace"]
            need(all(type(trace.get(k)) is int and trace[k] > 0 for k in ("diamond", "fastme", "mcl")),
                 "Missing actual OrthoFinder dependency calls")
        else:
            chain = [("mmseqs2", pan_prep.mmseqs_args(settings["threads"]))]
    else:
        chain = syri_pair.commands(settings["threads"])
    for (k, args), row in zip(chain, commands, strict=True):
        need(row["tool"] == k and row["argv"][1:] == args and row["exit"] == 0 and
             row["version"] == tools[k]["version"] and row["sha256"] == tools[k]["sha256"]
             and row["seed"] is None, "Command evidence differs from selected workflow")


def _files(root, state, run, report, settings):
    files = {"commands.json", "run.json", "preflight.json"}
    outputs = set()
    if settings["task"] == PAN:
        outputs = pan_prep.output_files(settings["cluster_engine"])
    elif settings["task"] == SYRI:
        outputs = syri_pair.OUTPUTS
    for name in sorted(outputs):
        path = root/"outputs"/name
        if path.is_file():
            files.add("outputs/"+name)
        elif state["status"] == "complete":
            raise ValueError("Missing workflow output")
    logs = []
    if report:
        logs.extend("probe/"+k+".log" for k in report["tools"])
    if run:
        for row in run.commands:
            logs.extend(n for n in (row["stdout"], row["stderr"]) if n.startswith("logs/"))
        trace = run.log/"orthofinder_commands"
        if trace.is_dir():
            dest = run.log/"dependencies.jsonl"
            with dest.open("wb") as out:
                for p in sorted(trace.glob("*.json")):
                    rec = unique_json(p.read_bytes())
                    name = rec["tool"]
                    need(name in ("diamond", "mcl", "fastme") and rec["argv"][0] == report["tools"][name]["path"],
                         "Indirect dependency identity changed")
                    args = [_redact(a, root, settings) for a in rec["argv"][1:]]
                    out.write(canonical(dict(tool=name, argv=[name, *args], time=rec["time"],
                                             sha256=report["tools"][name]["sha256"]))+b"\n")
            files.add("logs/dependencies.jsonl")
    for name in logs:
        path = root/name
        if path.is_file():
            need(not path.is_symlink() and path.stat().st_size < MAX_OUTPUT, "Unexpected command log")
            cleaned = path.with_suffix(".clean")
            with path.open("r", encoding="utf-8", errors="replace") as inp, \
                    cleaned.open("w", encoding="utf-8", newline="\n") as out:
                while line := inp.readline(MiB):
                    out.write(_redact(line, root, settings))
            cleaned.replace(path)
            files.add(name)
    return sorted(files)


def entries(folder, files):
    result, total = {}, 0
    need(len(files) <= MAX_FILES and len(files) == len(set(files)), "Wrong archive member count")
    for name in sorted(files):
        path = folder/name
        need(path.is_file() and not path.is_symlink() and path.resolve().is_relative_to(folder.resolve()),
             "Invalid archive member")
        size = path.stat().st_size
        total += size
        require(total <= MAX_OUTPUT, "result_size", "Results exceed 1 GiB / 结果超过 1 GiB，请离线评估")
        result[name] = dict(bytes=size, sha256=hash_file(path))
    return result


def seal_zip(folder, path, files, check=lambda: None):
    before = entries(folder, files)
    with zipfile.ZipFile(path, "x", zipfile.ZIP_DEFLATED, compresslevel=3) as z:
        total = 0
        for name, record in before.items():
            with (folder/name).open("rb") as source, z.open(name, "w") as dest:
                sha = hashlib.sha256()
                while chunk := source.read(MiB):
                    check()
                    total += len(chunk)
                    need(total <= MAX_OUTPUT, "Output exceeds 1 GiB / 回传文件超限")
                    sha.update(chunk)
                    dest.write(chunk)
                need(sha.hexdigest() == record["sha256"], "File changed while sealing")
    need(path.stat().st_size <= MAX_OUTPUT, "Compressed result exceeds 1 GiB")
    with zipfile.ZipFile(path) as z:
        need({n.filename: n.file_size for n in z.infolist()} == {k: v["bytes"] for k, v in before.items()}
             and z.testzip() is None, "ZIP verification failed")
    return before



def execute_b4(root, settings, notify, cancelled):
    if __package__:
        from .runtime import fingerprints
    else:
        from runtime import fingerprints
    plan = validate(settings)
    status = dict(task=settings["task"], status="failed", stage="validate", settings_sha256=digest(canonical(settings)),
                  started=time.time(), stats={})
    run = report = None
    inputs = root/"inputs"
    out = root/"outputs"
    out.mkdir(exist_ok=True)
    start = time.monotonic()
    probe = settings["task"] == PROBE
    limit = 180 if probe else WALL
    consumed = 0 if probe else settings["budget"]["S"]
    last = [start]

    def check():
        if cancelled():
            raise Cancelled()
        now = time.monotonic()
        require(now - start < limit, "timeout", "Worker timed out / 作业超时")
        if now - last[0] > 5:
            cap = capacity(root)
            require(cap["writable"] and (cap["disk"] or 0) > 64*MiB and (cap["available"] or 0) >= 64*MiB,
                    "resource_guard", "Working capacity exhausted / 工作空间或内存不足")
            last[0] = now
        return False

    def stage(name):
        check()
        if name in ("extract", "align", "cluster", "call", "reconcile", "seal"):
            status["stage"] = name
            _guard(root, settings, plan, max(consumed, _occupied(root)))
        notify(name)

    try:
        check()
        need({p.name for p in inputs.iterdir()} == set(settings["inputs"])
             and fingerprints(inputs) == settings["inputs"], "Unexpected input or changed SHA-256")
        report = _probe(root, settings)
        check()
        _guard(root, settings, plan, consumed)
        if not probe:
            group = dependency_group(settings)
            require(not report["missing"][group] and identities(report) == settings["tool_identity"],
                    "tools_changed", "Tool or supported version changed / 工具缺失或版本、摘要已变化，请重检")
            run = Recorder(root, settings, report, stage, check)
            with tempfile.TemporaryDirectory(prefix="private-", dir=root) as tmp:
                work = Path(tmp)
                run.env.update(THREAD_ENV)
                run.env.update(TMPDIR=tmp, TEMP=tmp, TMP=tmp, HOME=tmp, XDG_CACHE_HOME=tmp)
                paths = {p.name: p for p in inputs.iterdir()}
                if settings["task"] == PAN:
                    actual, _ = pan_prep.inspect(settings["materials"], paths, work, check)
                else:
                    actual, _ = syri_pair.inspect({n.split(".")[0]: p for n,p in paths.items()}, work, check)
                actual["S"] = sum(p.stat().st_size for p in paths.values())
                require(actual == settings["budget"], "budget", "Node input size differs / 计算端输入规模复核失败")
                action = pan_prep.execute if settings["task"] == PAN else syri_pair.execute
                action(run, work, check)
                stage("seal")
                verify_commands(settings, run.commands, report["tools"], run.stats)
            for tool in report["tools"].values():
                _dependencies(tool)
            need(identities(report) == settings["tool_identity"] and
                     all(hash_file(Path(tool["path"])) == tool["sha256"] for tool in report["tools"].values()),
                     "Tool binary changed while running")
            need(fingerprints(inputs) == settings["inputs"], "Inputs changed while running")
        check()
        status["status"] = "complete"
    except Cancelled:
        status["status"] = "cancelled"
    except Issue as exc:
        status["error"] = exc.public(status["stage"])
    except Exception as exc:
        status["error"] = Issue("worker", "Validation or external tool failed / 校验或外部工具运行失败",
                                repair="Review the audit and tool logs / 请查看审计表和工具日志").public(status["stage"])
        # Never include raw records, paths or the process environment in an HTTP error.
        status["error_type"] = type(exc).__name__
        if isinstance(exc, ValueError) and re.fullmatch(r"[\w .,+/()=–-]{1,180}", str(exc)):
            status["diagnostic"] = _redact(str(exc), root, settings)
    status["finished"] = time.time()
    if run:
        status["stats"] = run.stats
    save(root/"commands.json", _public_commands(run, root, settings))
    save(root/"preflight.json", _public_report(report) if report else {})
    save(root/"run.json", status)
    files = _files(root, status, run, report, settings)
    try:
        index = entries(root, files)
        save(root/WORKER_MANIFEST, dict(format=PROTOCOL, task=settings["task"],
                                       settings_sha256=status["settings_sha256"], files=index))
        require(sum(item["bytes"] for item in index.values())+(root/WORKER_MANIFEST).stat().st_size <= MAX_OUTPUT,
                "result_size", "Worker manifest and results exceed 1 GiB")
    except Issue as exc:
        if exc.code != "result_size":
            raise
        status.update(status="failed", error=Issue(
            "result_size", "Output exceeds the bounded return budget / 回传结果超限，未导出业务表，请离线评估"
        ).public("seal"))
        files = ["commands.json", "preflight.json", "run.json"]
        save(root/"run.json", status)
        save(root/WORKER_MANIFEST, dict(format=PROTOCOL, task=settings["task"],
                                       settings_sha256=status["settings_sha256"], files=entries(root, files)))
    return status


def _business(settings):
    if settings["task"] == PAN:
        return {"outputs/"+p for p in pan_prep.output_files(settings["cluster_engine"])}
    if settings["task"] == SYRI:
        return {"outputs/"+p for p in syri_pair.OUTPUTS}
    return set()


def verify_worker(root, settings):
    manifest = unique_json((root/WORKER_MANIFEST).read_bytes())
    requested = digest(canonical(settings))
    files = manifest["files"]
    actual = {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()}
    need(manifest["format"] == PROTOCOL and manifest["task"] == settings["task"] and
         manifest["settings_sha256"] == requested and set(files) | {WORKER_MANIFEST} == actual and
         WORKER_MANIFEST not in files and {"run.json", "preflight.json", "commands.json"} <= files.keys(),
         "Incomplete worker manifest")
    expected = _business(settings)
    for name in files:
        need(name in expected or name in {"run.json", "preflight.json", "commands.json", "logs/dependencies.jsonl"}
             or re.fullmatch(r"probe/[A-Za-z0-9_]+\.log|logs/\d{3}_[a-z0-9_]+\.(?:stdout|stderr)", name),
             "Undeclared worker output")
    need(entries(root, files) == files, "Worker file hash mismatch / 回传文件摘要错误")
    state = unique_json((root/"run.json").read_bytes())
    need(state["task"] == settings["task"] and state["settings_sha256"] == requested
         and state["status"] in ("complete", "failed", "cancelled"), "Wrong job receipt")
    if state["status"] == "complete":
        need(expected <= files.keys(), "Missing output")
        if settings["task"] != PROBE:
            report = unique_json((root/"preflight.json").read_bytes())
            need(report["tools"] == settings["tool_identity"], "Worker tool mismatch")
            verify_commands(settings, unique_json((root/"commands.json").read_bytes()), report["tools"], state["stats"])
            if settings.get("cluster_engine") == "orthofinder":
                observed = {k: 0 for k in ("diamond", "mcl", "fastme")}
                with (root/"logs"/"dependencies.jsonl").open(encoding="utf-8") as src:
                    for line in src:
                        row = unique_json(line)
                        k = row["tool"]
                        need(k in observed and row["sha256"] == report["tools"][k]["sha256"]
                             and row["argv"][0] == k and len(row["argv"]) > 1, "Unknown dependency command")
                        observed[k] += 1
                need(observed == state["stats"]["dependency_trace"], "Incomplete dependency trace")
    return state


@contextmanager
def local_heavy():
    """One local heavy B4 worker per POSIX user, even across two desktop processes."""
    import fcntl
    root = Path("/tmp")/("phytoflow-b4-"+str(os.getuid()))
    root.mkdir(mode=0o700, exist_ok=True)
    need(root.is_dir() and root.resolve() == root and root.stat().st_uid == os.getuid()
         and root.stat().st_mode & 0o077 == 0, "Invalid local lock directory")
    fd = os.open(root/".phytoflow-heavy.lock", os.O_RDWR | os.O_CREAT | os.O_NOFOLLOW | os.O_NONBLOCK, 0o600)
    try:
        info = os.fstat(fd)
        need(stat.S_ISREG(info.st_mode) and info.st_nlink == 1, "Invalid local lock")
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield
    finally:
        os.close(fd)


def node(base, settings, workspace, args, read, fd):
    """Called only after the bootstrap has authenticated the program files."""
    import runtime
    plan = validate(settings)
    root = base/"job"
    (root/"inputs").mkdir()
    probe = settings["task"] == PROBE
    start = time.monotonic()

    def check():
        need(time.monotonic()-start < (180 if probe else WALL), "Job timed out")

    def notify(name):
        print("PF_STAGE "+name, file=sys.stderr, flush=True)

    with ExitStack() as stack:
        if workspace:
            need(settings["backend"] == "ssh" and settings["threads"] <= min(8, int(args[1])) and
                 settings["load_guard_ratio"] == float(args[2]), "SSH limits mismatch")
            if not probe:
                try:
                    stack.enter_context(admission.heavy(workspace, float(args[2]), settings["threads"]))
                except (ValueError, OSError) as exc:
                    raise Issue("ssh_admission", "Node lock, load or permission rejected / 节点锁、负载或权限未通过") from exc
        else:
            need(settings["backend"] == "wsl", "Unexpected backend")
            if not probe:
                stack.enter_context(local_heavy())
        if not probe:
            _guard(root, settings, plan, 0)
            receive(read, root/"inputs", settings, check)
            _guard(root, settings, plan, settings["budget"]["S"])
        control(fd)
        check()
        state = runtime.execute(root, settings, notify, lambda: control(fd))
        if state["status"] == "cancelled":
            raise Cancelled()
        manifest = unique_json((root/WORKER_MANIFEST).read_bytes())
        result = base/"result.zip"
        seal_zip(root, result, [*manifest["files"], WORKER_MANIFEST], lambda: control(fd))
        check()
        control(fd)
        notify("returning")
        with result.open("rb") as src:
            while chunk := src.read(MiB):
                control(fd)
                sys.stdout.buffer.write(chunk)
        sys.stdout.buffer.flush()


# Do not use sys.stdin.buffer here: read-ahead would hide a trailing byte from select().
BOOTSTRAP = r"""
import hashlib,json,os,select,sys,tempfile,time,zipfile
from pathlib import Path
if sys.version_info < (3,10): raise SystemExit("Python 3.10+ required")
os.umask(0o077)
workspace=None
if len(sys.argv)>1:
    workspace=Path(sys.argv[1])
    if len(sys.argv)!=4 or not workspace.is_absolute() or workspace==workspace.parent or workspace.resolve()!=workspace:
        raise SystemExit("Invalid workspace")
    workspace.mkdir(mode=0o700,parents=True,exist_ok=True)
    if workspace.resolve()!=workspace: raise SystemExit("Invalid workspace")
expected=__EXPECTED__
fd=sys.stdin.fileno()
def read(n):
    if not select.select([fd],[],[],120)[0]: raise SystemExit("Stream timeout")
    return os.read(fd,n)
def exact(n):
    data=bytearray()
    while len(data)<n:
        b=read(n-len(data))
        if not b: raise SystemExit("Stream truncated")
        data.extend(b)
    return bytes(data)
with tempfile.TemporaryDirectory(prefix="pf-b4-",dir=workspace) as td:
    base=Path(td)
    for key in ("TMPDIR","TEMP","TMP","HOME","XDG_CACHE_HOME","XDG_CONFIG_HOME","XDG_DATA_HOME"):
        os.environ[key]=td
    tempfile.tempdir=td
    path=base/"request.zip"
    n=int.from_bytes(exact(8),"big")
    if not 0<n<=1073741824: raise SystemExit("Invalid size")
    with path.open("xb") as f:
        while n:
            b=exact(min(n,1048576))
            f.write(b)
            n-=len(b)
    with zipfile.ZipFile(path) as z:
        if len(z.namelist())!=len(expected) or set(z.namelist())!=set(expected) or sum(i.file_size for i in z.infolist())>1073741824:
            raise SystemExit("Invalid program list")
        for info in z.infolist():
            if info.external_attr>>28 not in (0,8) or info.file_size>33554432: raise SystemExit("Unexpected type")
            data=z.read(info)
            if hashlib.sha256(data).hexdigest()!=expected[info.filename]: raise SystemExit("Program hash mismatch")
            target=base/info.filename
            target.parent.mkdir(exist_ok=True)
            with target.open("xb") as f: f.write(data)
    sys.path.insert(0,str(base/"code"))
    import b4_streams
    settings=b4_streams.unique_json((base/"job/settings.json").read_bytes())
    if {"code/"+k:v for k,v in settings["workers"].items()}!={k:v for k,v in expected.items() if k.startswith("code/")}:
        raise SystemExit("Worker mismatch")
    try:
        b4_streams.node(base,settings,workspace,sys.argv[1:],read,fd)
    except b4_streams.Cancelled:
        print("PF_STAGE cancelled",file=sys.stderr,flush=True)
    except BlockingIOError:
        print("PF_STAGE busy",file=sys.stderr,flush=True)
        raise SystemExit(2)
    except b4_streams.Issue as error:
        print("PF_STAGE rejected_"+error.code,file=sys.stderr,flush=True)
        raise SystemExit(3)
"""



def send_frame(write, request, settings, paths, check, progress):
    """write may be an unbuffered, short-writing OS pipe. No implicit EOF."""
    def emit(data):
        buf = memoryview(data)
        while buf:
            check()
            n = write(buf)
            need(n and n <= len(buf), "Short control write")
            buf = buf[n:]
            progress(0)

    validate_streams(settings)
    size = request.stat().st_size
    need(0 < size <= MAX_OUTPUT, "Invalid request size")
    emit(size.to_bytes(8, "big"))
    with request.open("rb") as f:
        while chunk := f.read(MiB):
            emit(chunk)
    if settings["task"] != PROBE:
        for name, size in sorted(settings["input_streams"].items()):
            sha = hashlib.sha256()
            path = paths/name
            need(path.is_file() and not path.is_symlink(), "Missing input")
            with path.open("rb") as f:
                while size:
                    check()
                    data = f.read(min(size, MiB))
                    need(data, "Truncated input")
                    size -= len(data)
                    sha.update(data)
                    emit(data)
                    progress(len(data))
                need(not f.read(1) and sha.hexdigest() == settings["inputs"][name], "Changed input")
        emit(MARKER)


def _process(argv, request, result, settings, inputs, notify, stopped):
    deadline = time.monotonic() + (180 if settings["task"] == PROBE else WALL)
    last = [time.monotonic()]
    sent = threading.Event()
    abort = threading.Event()
    delivered, faults, rejected = [], [], []
    transferred = [0]

    def check():
        if abort.is_set() or stopped():
            raise Cancelled()

    def progress(n):
        last[0] = time.monotonic()
        if n:
            transferred[0] += n
            notify("bytes_"+str(transferred[0]))

    with result.open("xb") as dest:
        child = subprocess.Popen(argv, stdin=subprocess.PIPE, stdout=dest, stderr=subprocess.PIPE, bufsize=0,
                                 shell=False, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))

        def send():
            try:
                send_frame(child.stdin.write, request, settings, inputs, check, progress)
                child.stdin.flush()
                sent.set()
            except Exception as exc:
                faults.append(exc)
                child.stdin.close()

        def watch():
            try:
                with io.BufferedReader(child.stderr) as stream:
                    while line := stream.readline(4096):
                        if re.fullmatch(rb"PF_STAGE [A-Za-z_0-9]+\s*", line):
                            stage = line.decode().split()[1]
                            if stage in ("cancelled", "returning"):
                                delivered.append(stage)
                            elif stage.startswith("rejected_") or stage == "busy":
                                rejected.append(stage)
                            else:
                                notify(stage)
            except OSError:
                return

        reader = threading.Thread(target=watch, daemon=True)
        writer = threading.Thread(target=send, daemon=True)
        reader.start()
        writer.start()
        cancelling, last_output = None, 0
        try:
            while True:
                try:
                    child.wait(timeout=.25)
                    break
                except subprocess.TimeoutExpired:
                    now = time.monotonic()
                    size = result.stat().st_size
                    if size != last_output:
                        last_output, last[0] = size, now
                    if now > deadline or size > MAX_OUTPUT or ((not sent.is_set() or "returning" in delivered)
                                                              and now-last[0] > MAX_IDLE):
                        raise Interrupted("Transport timeout or result too large")
                    if stopped() and not cancelling:
                        cancelling = now
                        abort.set()
                        if sent.is_set():
                            child.stdin.close()  # EOF means cancellation, never success
                        elif writer.is_alive():
                            child.terminate()
                    if cancelling and now - cancelling > 45:
                        raise Interrupted("Node termination not confirmed")
        finally:
            abort.set()
            if child.poll() is None:
                child.kill()
            child.wait()
            writer.join(10)
            reader.join(10)
            child.stdin.close()
            child.stderr.close()
        if stopped() and child.returncode == 0 and "cancelled" in delivered:
            raise Cancelled()
        if rejected:
            raise Issue(rejected[0], "Node rejected resources or lock / 计算端资源不足或重任务锁忙")
        if child.returncode or faults or not sent.is_set() or "returning" not in delivered or writer.is_alive():
            raise Interrupted("Incomplete transfer or no node receipt")


def worker_hashes():
    from .bridge import workers
    programs = workers(b4=True)
    need(set(programs) == WORKERS, "B4 worker whitelist mismatch")
    return {k: hash_file(v) for k,v in programs.items()}


def bridge_b4(work, settings, profile, notify, stopped, interpreter="python3"):
    from .bridge import command_for, unpack, workers
    from . import runtime
    plan = validate(settings)
    need(worker_hashes() == settings["workers"], "Installed worker changed after preflight")
    backend = settings["backend"]
    probe = settings["task"] == PROBE
    if stopped():
        raise Cancelled()
    if backend == "ssh":
        need(profile and settings["threads"] <= profile.max_threads and
             settings["load_guard_ratio"] == float(profile.load_guard_ratio), "SSH profile changed")
    received = work/"received"
    received.mkdir()
    result = work/"worker.zip"
    notify("transfer")
    if backend == "native":
        with ExitStack() as stack:
            if not probe:
                stack.enter_context(local_heavy())
                _guard(work, settings, plan, settings["budget"]["S"])
            state = runtime.execute(work, settings, notify, stopped)
            if state["status"] == "cancelled":
                raise Cancelled()
            meta = unique_json((work/WORKER_MANIFEST).read_bytes())
            seal_zip(work, result, [*meta["files"], WORKER_MANIFEST])
    else:
        programs = workers(b4=True)
        request = work/"request.zip"
        payload = canonical(settings)
        expected = {"code/"+k: v for k,v in settings["workers"].items()}
        expected["job/settings.json"] = digest(payload)
        script = BOOTSTRAP.replace("__EXPECTED__", repr(expected))
        argv = command_for(backend, profile, interpreter, bootstrap=script)
        with zipfile.ZipFile(request, "x", zipfile.ZIP_DEFLATED) as z:
            for name, path in programs.items():
                z.write(path, "code/"+name)
            z.writestr("job/settings.json", payload)
        _process(argv, request, result, settings, work/"inputs", notify, stopped)
    need(0 < result.stat().st_size <= MAX_OUTPUT, "Result limit")
    with zipfile.ZipFile(result) as z:
        need(all(not f.is_dir() and f.external_attr >> 28 in (0,8) for f in z.infolist()),
             "Unexpected worker archive type")
    unpack(result, received)
    return verify_worker(received, settings)
