"""Send only installed worker code and explicit task inputs. Never transfer profile files or credentials."""
from __future__ import annotations

import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import zipfile

from phytoflow.core import remote_ssh
from phytoflow.evolution import jobs, remote
from phytoflow.research import compute_node
from . import runtime
from .tools import hash_file, need, preparation_request, save

# Both processes have a byte-clean stdin. A separate progress stream keeps stderr out of the result ZIP.
# Only code packaged by PhytoFlow is placed in the import directory.
BOOTSTRAP = r"""
import hashlib,json,os,re,sys,tempfile,shutil,zipfile
from contextlib import ExitStack
from pathlib import Path
if sys.version_info < (3,10): raise SystemExit("Python 3.10+ required")
os.umask(0o077)
workspace=None
if len(sys.argv)>1:
    workspace=Path(sys.argv[1])
    if (len(sys.argv)!=4 or not workspace.is_absolute() or workspace==Path("/")
        or ".." in workspace.parts or workspace.resolve()!=workspace):
        raise SystemExit("Check the SSH workspace path")
    workspace.mkdir(mode=0o700, parents=True, exist_ok=True)
    if workspace.resolve()!=workspace: raise SystemExit("Invalid SSH workspace")
with ExitStack() as resources, tempfile.TemporaryDirectory(prefix="pf-compare-",dir=workspace) as td:
    base=Path(td)
    if workspace:
        for k in ("TMPDIR","TEMP","TMP","HOME","XDG_CACHE_HOME","XDG_CONFIG_HOME","XDG_DATA_HOME"):
            os.environ[k]=td
        tempfile.tempdir=td
    path=base/"request.zip"
    n=int.from_bytes(sys.stdin.buffer.read(8),"big")
    if not 0<n<=1073741824: raise SystemExit("Invalid request size")
    with path.open("xb") as f:
        while n:
            data=sys.stdin.buffer.read(min(1048576,n))
            if not data: raise SystemExit("Incomplete request")
            n-=len(data);f.write(data)
    (base/"job/inputs").mkdir(parents=True)
    with zipfile.ZipFile(path) as z:
        for i in z.infolist():
            dest=base/i.filename
            if dest.parent not in (base/"code",base/"job",base/"job/inputs") or dest.name in ("",".",".."):
                raise SystemExit("Bad task entry")
            dest.parent.mkdir(exist_ok=True)
            with z.open(i) as s,dest.open("xb") as f: shutil.copyfileobj(s,f)
    settings=json.loads((base/"job/settings.json").read_bytes())
    programs=settings["workers"]
    if {p.name for p in (base/"code").iterdir()} != set(programs):
        raise SystemExit("Missing worker")
    for name,sha in programs.items():
        if hashlib.sha256((base/"code"/name).read_bytes()).hexdigest()!=sha:
            raise SystemExit("Worker SHA-256 mismatch")
    sys.path.insert(0,str(base/"code"))
    if workspace:
        if settings["backend"]!="ssh" or not 1<=settings["threads"]<=min(8,int(sys.argv[2])):
            raise SystemExit("Check SSH execution settings")
        if settings["task"]!="preflight":
            import admission
            resources.enter_context(admission.heavy(workspace, float(sys.argv[3]), settings["threads"]))
    # BAM data have an independent bounded stream. No arbitrary names or remote paths.
    streams=settings.get("depth_streams",{})
    if streams:
        if (settings["task"]!="depth_extract" or len(streams)>400
            or any(not re.fullmatch(r"S[0-9]{4}\.bam(?:\.bai|\.csi)?",k) or k not in settings["inputs"]
                   or type(n)!=int or n<=0 for k,n in streams.items())
            or sum(streams.values())>16*1024**3):
            raise SystemExit("Check BAM streams")
        if shutil.disk_usage(base).free < settings["required_free_bytes"]:
            raise SystemExit("Insufficient free space for depth extraction")
        for filename,n in sorted(streams.items()):
            with (base/"job/inputs"/filename).open("xb") as target:
                while n:
                    chunk=sys.stdin.buffer.read(min(n,1048576))
                    if not chunk: raise SystemExit("Truncated BAM or index")
                    target.write(chunk)
                    n-=len(chunk)
    if workspace and settings["task"]!="preflight":
        admission.capacity_guard(float(sys.argv[3]), settings["threads"])
    os.chdir(base)
    import runtime
    runtime.transport(base/"job")
"""
RESULT_ROOTS = {"run.json", "traceback.log", "preflight.json", "commands.json", "probe", "logs", "outputs"}
MAX_BYTES = 1024**3


def workers(*, assembly=False, b4=False):
    here = Path(__file__).resolve().parent
    need(not (assembly and b4), "Choose a single worker protocol")
    if assembly:
        pipeline = here.parent / "assembly_pipe"
        return {
            "admission.py": here / "admission.py",
            "tools.py": here / "tools.py",
            "evo_worker.py": jobs.worker_path(),
            "compute_node.py": Path(compute_node.__file__).with_suffix(".py"),
            "asm_worker.py": pipeline / "asm_worker.py",
            "asm_analysis.py": pipeline / "asm_analysis.py",
        }
    files = {f"{name}.py": here / f"{name}.py" for name in
             ("tools", "family", "sequences", "species", "runtime", "locus_io", "locus_search", "hap_alignment",
              "miniprot_search", "depth_extract", "admission")}
    files["evo_worker.py"] = jobs.worker_path()
    files["compute_node.py"] = Path(compute_node.__file__).with_suffix(".py")
    if b4:
        for name in ("b4_streams", "pan_prep", "pan_prep_io", "pan_prep_models", "syri_pair", "syri_pair_events"):
            files[name + ".py"] = here / (name + ".py")
    return files


def command_for(backend, profile=None, interpreter="python3", *, bootstrap=None):
    program = BOOTSTRAP if bootstrap is None else bootstrap
    if backend == "wsl":
        need(sys.platform == "win32" and shutil.which("wsl.exe"),
             "WSL unavailable / 需要 Windows、WSL 与 Ubuntu-22.04。运行 wsl --list --verbose")
        priority = [] if bootstrap is None else ["nice", "-n", "10"]
        return ["wsl.exe", "-d", "Ubuntu-22.04", "--exec", *priority, "python3", "-I", "-B", "-c", program]
    need(backend == "ssh", "Unknown compute backend")
    remote.validate(profile, "")
    need(interpreter == "python3" or re.fullmatch(r"/[A-Za-z0-9_.+/-]+/python3(?:\.\d{1,2})?", interpreter)
         and ".." not in PurePosixPath(interpreter).parts, "Select a Python 3 interpreter on the compute node")
    cmd = remote.command("", program, profile.remote_work_root, str(profile.max_threads),
                         str(profile.load_guard_ratio)).replace("python3 -I -c", "nice -n 10 " + interpreter + " -I -B -c", 1)
    return remote_ssh._ssh_base_cmd(profile, connect_timeout=12) + [cmd]


# Check portable names even on a Unix producer. Windows strips the suffix
# and trailing spaces before matching DOS device names.
_RESERVED = re.compile(r"(?:CON|PRN|AUX|NUL|CONIN\$|CONOUT\$|(?:COM|LPT)[1-9¹²³])", re.I)


def checked_name(name):
    path = PurePosixPath(name)
    need(name and len(name) <= 520 and "\\" not in name and not path.is_absolute()
         and path.as_posix() == name and all(
            p not in (".", "..", "") and not re.search(r"[\x00-\x1f:*?<>|\"]", p)
            and not _RESERVED.fullmatch(p.partition(".")[0].rstrip(" ")) and p[-1] not in ". " for p in path.parts
         ), "Unsafe filename in task archive")
    return path


def unpack(file, folder, allowed=None):
    need(file.stat().st_size <= MAX_BYTES, "Task archive exceeds 1 GiB")
    seen = set()
    with zipfile.ZipFile(file) as z:
        need(len(z.infolist()) <= 25000 and sum(i.file_size for i in z.infolist()) <= MAX_BYTES,
             "Too many or too large task files")
        for info in z.infolist():
            if info.is_dir():
                continue
            name = checked_name(info.filename)
            valid = name.parts[0] in RESULT_ROOTS if allowed is None else len(name.parts) == 1 and allowed(info.filename)
            need(valid and info.filename.casefold() not in seen and (info.external_attr >> 28) != 10,
                 "Unexpected, duplicated or linked task file")
            seen.add(info.filename.casefold())
            path = folder / name
            path.parent.mkdir(parents=True, exist_ok=True)
            with z.open(info) as source, path.open("xb") as dest:
                shutil.copyfileobj(source, dest, length=1024**2)
    if allowed is None:
        need("run.json" in seen, "No worker receipt received")


def diagnostic(data, backend):
    # wsl.exe may write a UTF-16LE startup error to stdout before Python starts.
    if backend=="wsl" and (data.startswith(b"\xff\xfe") or b"\x00" in data):
        return data.decode("utf-16-le", "replace").lstrip("\ufeff").replace("\x00", "").strip()
    return data.decode("utf-8", "replace").replace("\x00", "").strip()


def bridge(work, settings, profile, notify, stopped, interpreter="python3"):
    if preparation_request(settings):
        from .b4_streams import bridge_b4
        return bridge_b4(work, settings, profile, notify, stopped, interpreter)
    backend = settings["backend"]
    if backend == "ssh":
        remote.validate(profile, "")
        need(1 <= settings["threads"] <= min(8, profile.max_threads), "Requested threads exceed server profile")
        settings["load_guard_ratio"] = float(profile.load_guard_ratio)
    settings["workers"] = {k:hash_file(v) for k,v in workers().items()}
    settings["inputs"] = runtime.fingerprints(work / "inputs")
    streams = {}
    if settings["task"] == "depth_extract" and backend != "native":
        streams = {name: (work / "inputs" / name).stat().st_size for name in settings["inputs"]
                   if re.fullmatch(r"S[0-9]{4}\.bam(?:\.bai|\.csi)?", name)}
        need(streams and len(streams) <= 400 and sum(streams.values()) <= 16*1024**3,
             "Supply BAMs and indexes up to 16 GiB / BAM 和索引合计限 16 GiB")
        settings["depth_streams"] = streams
    save(work / "settings.json", settings)
    if backend == "native":
        return runtime.execute(work, settings, notify, stopped)
    argv = command_for(backend, profile, interpreter)
    with tempfile.TemporaryDirectory(prefix="pf-transfer-", dir=work.parent) as td:
        request, result = Path(td) / "staged.zip", Path(td) / "result.zip"
        with zipfile.ZipFile(request, "w", zipfile.ZIP_DEFLATED, compresslevel=2) as z:
            for k, f in workers().items():
                z.write(f, "code/" + k)
            z.write(work / "settings.json", "job/settings.json")
            for name in sorted(settings["inputs"]):
                f = work / "inputs" / name
                need(f.is_file() and f.parent == work / "inputs" and not f.is_symlink(), "Bad task input")
                if name in streams:
                    continue
                z.write(f, "job/inputs/" + name, compress_type=zipfile.ZIP_STORED if name.endswith(".gz") else None)
        need(request.stat().st_size <= MAX_BYTES, "Selected inputs exceed the transfer limit")
        need(not stopped(), "Cancelled / 任务已停止")
        notify("connecting")
        log = work / "transport.log"
        with result.open("wb") as dest, log.open("wb") as err:
            child = subprocess.Popen(argv, stdin=subprocess.PIPE, stdout=dest, stderr=subprocess.PIPE,
                                     creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            def watch():
                for line in iter(child.stderr.readline, b""):
                    err.write(line)
                    err.flush()
                    if re.fullmatch(rb"PF_STAGE [a-zA-Z0-9_]+\s*", line):
                        notify(line.decode().split()[1])
            def send():
                try:
                    child.stdin.write(request.stat().st_size.to_bytes(8, "big"))
                    with request.open("rb") as source:
                        shutil.copyfileobj(source, child.stdin, length=1024**2)
                    for filename, size in sorted(streams.items()):
                        with (work / "inputs" / filename).open("rb") as source:
                            while size:
                                part = source.read(min(size, 1024**2))
                                if not part:
                                    child.stdin.close()
                                    return
                                child.stdin.write(part)
                                size -= len(part)
                    child.stdin.flush()
                except (BrokenPipeError, OSError):
                    pass
            reader = threading.Thread(target=watch, daemon=True)
            writer = threading.Thread(target=send, daemon=True)
            reader.start()
            writer.start()
            start, cancelling = time.monotonic(), None
            try:
                while child.poll() is None:
                    if stopped() and not cancelling:
                        cancelling = time.monotonic()
                        if writer.is_alive():
                            child.terminate()
                        else:
                            child.stdin.close()
                    if cancelling and time.monotonic()-cancelling > 45:
                        child.kill()
                    limit = 180 if settings["task"] == "preflight" else 24*3600
                    need(time.monotonic()-start < limit, "Compute transport timed out")
                    need(result.stat().st_size <= MAX_BYTES, "Worker response exceeds 1 GiB")
                    try:
                        child.wait(timeout=.18)
                    except subprocess.TimeoutExpired:
                        continue
            finally:
                if child.poll() is None:
                    child.kill()
                child.wait()
                writer.join(10)
                reader.join(10)
                child.stdin.close()
                child.stderr.close()
        if child.returncode or not zipfile.is_zipfile(result):
            why = diagnostic(log.read_bytes()[-1200:], backend)
            if not why:
                with result.open("rb") as stream:
                    why = diagnostic(stream.read(720), backend)
            hint = " Check wsl.exe -d Ubuntu-22.04 --exec python3 --version / 请核对 WSL 发行版及启动状态。" if backend=="wsl" else ""
            raise RuntimeError(f"{backend} bridge failed (exit {child.returncode}). Check Python 3.10+, access and tool directories.{hint} {why}")
        unpack(result, work)
    state = json.loads((work / "run.json").read_bytes())
    need(state["settings"] == settings and state["status"] in {"complete", "failed", "cancelled"},
         "Execution receipt does not match the request")
    return state
