"""Self-contained capacity check and WGCNA worker. Only uses the Python standard library.

The same code is used on the desktop and on the selected compute host. A probe has
no matrix, sample list or upload. Actual runs use a fresh private task directory.
"""

import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
from zipfile import ZIP_DEFLATED, ZipFile

MIB = 1024 * 1024
MAX_ARCHIVE = 64 * MIB
STAGED = ("expression.tsv", "traits.tsv", "settings.tsv", "fit.R")
REQUIRED = ("filter.tsv", "samples.tsv", "power.tsv", "membership.tsv", "eigengenes.tsv", "associations.tsv",
            "nodes.tsv", "edges.tsv", "summary.tsv", "sessionInfo.txt")
OPTIONAL = ("sample_tree.png", "modules.png", "trees.tsv")
STEPS = ("prepare", "loading", "read", "power", "tom", "modules", "traits", "edges", "complete")
PACKAGES = ("WGCNA", "dynamicTreeCut", "matrixStats")
R_PROBE = """
d <- path.expand("~/.local/share/phytoflow/wgcna-jammy/usr/lib/R/site-library")
if (.Platform$OS.type=="unix" && dir.exists(d)) .libPaths(c(d,.libPaths()))
cat("PF_R",as.character(getRversion()),"\\n")
for(p in c("WGCNA","dynamicTreeCut","matrixStats")){
  available <- tryCatch(requireNamespace(p,quietly=TRUE),error=function(e) FALSE)
  cat("PF_PKG",p,if(available) as.character(packageVersion(p)) else "-", "\\n")
}
"""


def _cgroup_memory(total, available, mount=Path("/sys/fs/cgroup"), proc=Path("/proc/self/cgroup")):
    """Constrain the host snapshot by readable cgroup v2 limits, including parents."""
    try:
        relative = next(x[3:] for x in proc.read_text().splitlines() if x.startswith("0::"))
        if ".." in Path(relative).parts:
            relative = "/"
    except (OSError, StopIteration, ValueError):
        relative = "/"
    leaf = mount / relative.lstrip("/")
    while leaf.is_relative_to(mount):
        try:
            cap = int((leaf / "memory.max").read_text())
            used = int((leaf / "memory.current").read_text())
            if cap > 0 and used >= 0:
                total = min(total, cap) if total is not None else cap
                left = max(0, cap - used)
                # A limit is an upper bound, never a measurement of free RAM.
                if available is not None:
                    available = min(available, left)
        except (OSError, ValueError):
            pass
        if leaf == mount:
            break
        leaf = leaf.parent
    return total, available


def _meminfo_bytes(raw, field):
    """Read one Linux RAM field. Missing fields and malformed data are distinct."""
    for row in raw.splitlines():
        key, sep, value = row.partition(":")
        if key == field and sep:
            fields = value.split()
            if len(fields) != 2 or fields[1] != "kB" or not fields[0].isdigit():
                raise ValueError("Invalid memory field: " + field)
            amount = int(fields[0]) * 1024
            if amount > 2**63 or (field == "MemTotal" and not amount):
                raise ValueError("Out-of-range memory field: " + field)
            return amount
    return None


def memory():
    if sys.platform == "win32":
        import ctypes

        class Status(ctypes.Structure):
            _fields_ = [("length", ctypes.c_uint32), ("load", ctypes.c_uint32),
                        ("total", ctypes.c_uint64), ("available", ctypes.c_uint64),
                        ("other", ctypes.c_uint64 * 5)]

        status = Status()
        status.length = ctypes.sizeof(Status)
        if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
            return status.total, status.available
        return None, None
    if sys.platform.startswith("linux"):
        raw = Path("/proc/meminfo").read_text(encoding="ascii")
        total = _meminfo_bytes(raw, "MemTotal")
        available = _meminfo_bytes(raw, "MemAvailable")
        if total is None or (available is not None and available > total):
            return None, None
        return _cgroup_memory(total, available)
    if sys.platform == "darwin":
        import re
        total = int(subprocess.check_output(["/usr/sbin/sysctl", "-n", "hw.memsize"], timeout=4))
        try:
            raw = subprocess.check_output(["/usr/bin/vm_stat"], timeout=4, text=True)
            unit = int(re.search(r"page size of (\d+) bytes", raw)[1])
            pages = [int(n) for n in re.findall(r"Pages (?:free|inactive|speculative):\s+(\d+)", raw)]
            if pages:
                return total, min(total, sum(pages) * unit)
        except (ValueError, OSError, TypeError, subprocess.SubprocessError):
            pass
        return total, None
    return os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE"), None


def capacity(work, reader=memory):
    try:
        total, available = reader()
    except (OSError, ValueError, AttributeError, KeyError, subprocess.SubprocessError):
        total, available = None, None
    root = Path(work)
    try:
        while not root.exists() and root != root.parent:
            root = root.parent
        free = shutil.disk_usage(root).free
        writable = root.is_dir() and os.access(root, os.W_OK | os.X_OK)
    except OSError:
        free, writable = None, None
    try:
        cpus = len(os.sched_getaffinity(0))
    except (OSError, AttributeError):
        cpus = os.cpu_count()
    basis = "reclaimable" if sys.platform == "darwin" else "available"
    if total is not None and available is None and sys.platform.startswith("linux"):
        # WSL1 can report MemTotal and MemFree without MemAvailable. Only use
        # this fallback after a successful probe. Do not retry a failed reader
        # against the local host or use swap/cgroup headroom in place of RAM.
        try:
            raw = Path("/proc/meminfo").read_text("ascii")
            amount = _meminfo_bytes(raw, "MemFree")
            physical = _meminfo_bytes(raw, "MemTotal")
            if "MemAvailable:" not in raw and amount is not None and physical is not None and amount <= physical:
                total, available = _cgroup_memory(total, min(total, amount))
                basis = "free"
        except (OSError, ValueError):
            pass
    return dict(cpus=cpus, total=total, available=available, disk=free, writable=writable,
                approximate=basis != "available", basis=basis if available is not None else "unknown")


def run_env():
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1", BLIS_NUM_THREADS="1")
    if getattr(sys, "frozen", False):
        for key in ("LD_LIBRARY_PATH", "DYLD_LIBRARY_PATH"):
            if key + "_ORIG" in env:
                env[key] = env[key + "_ORIG"]
            else:
                env.pop(key, None)
    return env


def probe(work, preferred=""):
    result = capacity(work)
    executable = shutil.which(os.path.expanduser(preferred)) if preferred else shutil.which("Rscript")
    result.update(rscript=executable or "", r="", packages={k: "" for k in PACKAGES}, issue="")
    if not executable:
        result["issue"] = "missing_r"
        return result
    try:
        run = subprocess.run(
            [executable, "--vanilla", "-e", R_PROBE], cwd=work if Path(work).is_dir() else None,
            env=run_env(), stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
            text=True, encoding="utf8", errors="replace", timeout=45,
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
        )
    except (OSError, subprocess.SubprocessError):
        result["issue"] = "r_unavailable"
        return result
    for row in run.stdout.splitlines():
        words = row.strip().split()
        if len(words) == 2 and words[0] == "PF_R":
            result["r"] = words[1]
        elif len(words) == 3 and words[0] == "PF_PKG" and words[1] in PACKAGES and words[2] != "-":
            result["packages"][words[1]] = words[2]
    if run.returncode or not result["r"]:
        result["issue"] = "r_unavailable"
    elif not all(result["packages"].values()):
        result["issue"] = "missing_packages"
    return result


def checksum(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(MIB), b""):
            value.update(chunk)
    return value.hexdigest()


def run(rscript, manifest, max_seconds=3600):
    """Detached Linux process. Cooperative cancellation never uses a client-supplied PID."""
    os.umask(0o077)
    start = time.monotonic()
    stage = "prepare"

    def publish(state, **extra):
        receipt = dict(state=state, elapsed=int(time.monotonic() - start), stage=stage, **extra)
        Path("state.tmp").write_text(json.dumps(receipt), encoding="utf8")
        os.replace("state.tmp", "state.json")

    def stopped():
        return Path("STOP").is_file()

    try:
        publish("running")
        if set(manifest) != set(STAGED) or any(Path(k).is_symlink() or checksum(Path(k)) != manifest[k] for k in STAGED):
            return publish("failed", error="input_mismatch")
        if stopped():
            return publish("cancelled")
        stage = "loading"
        with Path("engine.log").open("xb") as log, subprocess.Popen(
                [rscript, "--vanilla", "fit.R"], env=run_env(), stdin=subprocess.DEVNULL, stdout=log,
                stderr=subprocess.STDOUT) as proc:
            try:
                while proc.poll() is None:
                    path = Path("progress.txt")
                    if path.is_file():
                        value = path.read_text("utf8").strip()
                        if value in STEPS:
                            stage = value
                    if stopped() or time.monotonic() - start > max_seconds:
                        Path("cancel").touch()
                        proc.terminate()
                        try:
                            proc.wait(timeout=5)
                        except subprocess.TimeoutExpired:
                            proc.kill()
                            proc.wait()
                        if stopped():
                            return publish("cancelled")
                        return publish("failed", error="timeout")
                    publish("running")
                    time.sleep(1)
            finally:
                if proc.poll() is None:
                    proc.kill()
                    proc.wait()
        if stopped():
            return publish("cancelled")
        if proc.returncode or not Path("progress.txt").is_file() or Path("progress.txt").read_text().strip() != "complete":
            return publish("failed", error="r_error")
        stage = "complete"
        expanded = 0
        with ZipFile("result.tmp", "x", ZIP_DEFLATED, compresslevel=3) as archive:
            for name in REQUIRED + OPTIONAL:
                f = Path("fit", name)
                if name in OPTIONAL and not f.exists():
                    continue
                if not f.is_file() or f.is_symlink() or f.parent.is_symlink():
                    return publish("failed", error="bad_output")
                expanded += f.stat().st_size
                if expanded > 2 * MAX_ARCHIVE:
                    return publish("failed", error="too_large")
                archive.write(f, name)
        archive = Path("result.tmp")
        if archive.stat().st_size > MAX_ARCHIVE:
            return publish("failed", error="too_large")
        if stopped():
            return publish("cancelled")
        final = archive.replace("results.zip")
        publish("completed", size=final.stat().st_size, sha256=checksum(final))
    except Exception:
        publish("failed", error="worker_error")


if __name__ == "__main__":
    if sys.argv[1] == "probe":
        print(json.dumps(probe(*sys.argv[2:])))
    elif sys.argv[1] == "capacity":
        print(json.dumps(capacity(sys.argv[2])))
    elif sys.argv[1] == "run":
        run(sys.argv[2], json.loads(sys.argv[3]))
