"""Application-owned Linux launcher. Run in isolated Python mode over a binary-clean pipe."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile

GIB = 1024**3
CODE = {"tools.py", "evo_worker.py", "compute_node.py", "admission.py", "asm_worker.py", "asm_analysis.py"}
RUN = """
import sys
from pathlib import Path
base = Path.cwd()
sys.path.insert(0, str(base / 'code'))
import asm_worker
asm_worker.run(base)
"""


def check(ok, message):
    if not ok:
        raise ValueError(message)


def receive(base, mode, size, digest):
    check(0 < size <= GIB and re.fullmatch("[a-f0-9]{64}", digest), "Invalid request size or digest")
    check(shutil.disk_usage(base).free > size * 2 + 64 * 1024**2, "Insufficient disk for staging")
    checksum = hashlib.sha256()
    data = base / "request.zip"
    with data.open("xb") as out:
        remaining = size
        while remaining:
            chunk = sys.stdin.buffer.read(min(remaining, 1024**2))
            check(chunk, "Incomplete request")
            checksum.update(chunk)
            out.write(chunk)
            remaining -= len(chunk)
    check(checksum.hexdigest() == digest, "Request SHA-256 mismatch")
    (base / "code").mkdir()
    (base / "job/inputs").mkdir(parents=True)
    with zipfile.ZipFile(data) as z:
        check(len(z.infolist()) <= 30 and sum(i.file_size for i in z.infolist()) <= GIB,
              "Oversized job envelope")
        for item in z.infolist():
            name = item.filename
            program = name.startswith("code/") and name[5:] in CODE
            payload = mode == "launch" and re.fullmatch(
                r"job/inputs/(?:(?:assembly|reference|reads_\d{2})\.fa|reads_\d{2}\.fq|annotation\.gff3)(?:\.gz)?",
                name)
            check(name == "job/settings.json" or program or payload, "Unexpected job entry")
            with z.open(item) as src, (base / name).open("xb") as dest:
                shutil.copyfileobj(src, dest, 1024**2)
    data.unlink()
    meta = base / "job/settings.json"
    check(meta.stat().st_size <= 128 * 1024, "Invalid metadata")
    settings = json.loads(meta.read_bytes())
    check(set(settings["workers"]) == CODE, "Missing worker module")
    for name in CODE:
        raw = (base / "code" / name).read_bytes()
        check(hashlib.sha256(raw).hexdigest() == settings["workers"][name], "Worker changed in transit")


def handle():
    configured, action, key, amount, digest = sys.argv[1:]
    check(sys.version_info >= (3, 10) and sys.platform == "linux", "Requires Linux and Python 3.10+")
    check(action in ("probe", "launch", "poll", "cancel", "fetch") and re.fullmatch("asm_[a-f0-9]{32}", key),
          "Invalid request")
    os.umask(0o077)
    root = Path(configured) if configured != "-" else Path.home() / ".local/share/phytoflow/assembly-jobs"
    check(root.is_absolute() and root != root.parent and root.resolve() == root, "Unsafe job root")
    if action in ("probe", "launch"):
        root.mkdir(mode=0o700, parents=True, exist_ok=True)
    check(root.resolve(strict=True) == root and root.is_dir(), "Invalid job root")
    os.chdir(root)
    if action == "probe":
        with tempfile.TemporaryDirectory(dir=root, prefix="asm-probe-") as scratch:
            path = Path(scratch)
            receive(path, action, int(amount), digest)
            sys.path.insert(0, str(path / "code"))
            import asm_worker
            try:
                return asm_worker.probe(path)
            finally:
                os.chdir(root)

    base = root / key
    if action == "launch":
        base.mkdir(mode=0o700, exist_ok=False)
        receive(base, action, int(amount), digest)
        progress = dict(key=key, status="running", stage="starting", updated=time.time())
        (base / "progress.json").write_text(json.dumps(progress))
        with (base / "launcher.log").open("xb") as log:
            process = subprocess.Popen([sys.executable, "-I", "-B", "-c", RUN],
                                       cwd=base, stdin=subprocess.DEVNULL, stdout=log,
                                       stderr=subprocess.STDOUT, start_new_session=True)
        (base / "worker.pid").write_text(str(process.pid))
        return progress

    check(base.resolve(strict=True) == base and base.is_dir(), "Job unavailable or linked")
    state = base / "progress.json"
    check(state.is_file() and not state.is_symlink() and state.stat().st_size <= 65536, "No valid job receipt")
    info = json.loads(state.read_bytes())
    check(info["key"] == key, "Wrong job receipt")
    if action == "fetch":
        result = base / "result.zip"
        check("result" in info and result.is_file() and not result.is_symlink()
              and 0 < result.stat().st_size == info["result"]["bytes"] <= GIB, "Invalid result size")
        with result.open("rb") as src:
            shutil.copyfileobj(src, sys.stdout.buffer, 1024**2)
        return None
    if info["status"] == "running":
        if action == "cancel":
            flag = base / "STOP"
            if not flag.exists():
                try:
                    with flag.open("xb"):
                        pass
                except FileExistsError:
                    pass
        try:
            pid = int((base / "worker.pid").read_text())
            check(pid > 1, "Invalid worker receipt")
            os.kill(pid, 0)  # existence check only, cancellation is cooperative via STOP
        except ProcessLookupError:
            current = json.loads(state.read_bytes())
            if current["status"] == "running":
                return dict(key=key, status="interrupted", stage="lost_worker",
                            error="Worker exited unexpectedly. Inspect launcher.log in this job.")
            return current
    return info


if __name__ == "__main__":
    try:
        reply = handle()
        if reply is not None:
            print(json.dumps(reply, ensure_ascii=True, allow_nan=False))
    except Exception as exc:
        # Never echo profile paths, command text or login diagnostics.
        print(str(exc)[:360] if isinstance(exc, ValueError) else
              "Job control failed. Check Linux permissions, storage and the job receipt.",
              file=sys.stderr)
        raise SystemExit(2)
