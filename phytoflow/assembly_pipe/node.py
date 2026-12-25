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


BLOCK = 1024**2
MAX_STREAM_BYTES = 16 * GIB
INPUT_NAME = re.compile(r"(?:(?:assembly|reference)\.fa|reads_[0-9]{2}\.(?:fa|fq)|annotation\.gff3)(?:\.gz)?")


def _unique(pairs):
    result = dict(pairs)
    check(len(result) == len(pairs), "Duplicate job metadata key")
    return result


def _copy_exact(src, dest, amount, expected, label):
    checksum = hashlib.sha256()
    with dest.open("xb") as out:
        while amount:
            chunk = src.read(min(amount, BLOCK))
            check(chunk, "Incomplete " + label)
            checksum.update(chunk)
            out.write(chunk)
            amount -= len(chunk)
    check(checksum.hexdigest() == expected, label + " SHA-256 mismatch")


def _stream_plan(settings, mode):
    inputs = settings.get("inputs")
    streams = settings.get("input_streams", {})
    check(isinstance(inputs, dict) and 0 < len(inputs) <= 18 and isinstance(streams, dict),
          "Invalid stream manifest")
    check(streams.keys() == inputs.keys() if mode == "launch" else not streams,
          "Input streams do not match request")
    total = 0
    for name, meta in inputs.items():
        check(INPUT_NAME.fullmatch(name) and isinstance(meta, dict), "Invalid input name")
        role = name.split(".")[0].split("_")[0]
        amount = meta.get("bytes")
        check(meta.get("role") == role and type(amount) is int and amount > 0
              and isinstance(meta.get("sha256"), str) and re.fullmatch("[a-f0-9]{64}", meta["sha256"]),
              "Invalid input metadata")
        if mode == "launch":
            check(type(streams[name]) is int and streams[name] == amount, "Invalid stream size")
        total += amount
    check(total <= MAX_STREAM_BYTES, "Combined input exceeds 16 GiB")
    return sorted(streams.items())


def receive(base, mode, size, digest, *, src=None):
    """Publish a job only after authenticating the kit, every byte and the final EOF."""
    check(mode in {"probe", "launch"} and 0 < size <= GIB and re.fullmatch("[a-f0-9]{64}", digest),
          "Invalid request size or digest")
    check(base.is_dir() and base.resolve() == base, "Unsafe staging directory")
    check(shutil.disk_usage(base).free > size * 2 + 64 * BLOCK, "Insufficient disk for staging")
    if src is None:
        src = sys.stdin.buffer
    with tempfile.TemporaryDirectory(dir=base, prefix=".upload-") as temp:
        stage = Path(temp)
        data = stage / "request.zip"
        _copy_exact(src, data, size, digest, "request")
        (stage / "code").mkdir()
        (stage / "job/inputs").mkdir(parents=True)
        allowed = {"job/settings.json"} | {"code/" + name for name in CODE}
        with zipfile.ZipFile(data) as z:
            check(len(z.infolist()) == len(allowed) and set(z.namelist()) == allowed,
                  "Unexpected job entry")
            for item in z.infolist():
                limit = 128 * 1024 if item.filename == "job/settings.json" else 4 * BLOCK
                check(item.orig_filename == item.filename and 0 < item.file_size <= limit and
                      (item.external_attr >> 16) & 0o170000 in (0, 0o100000), "Invalid job entry")
                with z.open(item) as entry, (stage / item.filename).open("xb") as dest:
                    shutil.copyfileobj(entry, dest, BLOCK)
        settings = json.loads((stage / "job/settings.json").read_bytes(), object_pairs_hook=_unique)
        check(isinstance(settings, dict) and isinstance(settings.get("workers"), dict)
              and set(settings["workers"]) == CODE, "Missing worker module")
        for name in CODE:
            raw = (stage / "code" / name).read_bytes()
            check(hashlib.sha256(raw).hexdigest() == settings["workers"][name], "Worker changed in transit")
        plan = _stream_plan(settings, mode)
        check(shutil.disk_usage(stage).free > sum(n for _, n in plan) * 2 + 64 * BLOCK,
              "Insufficient disk for input streams")
        for name, amount in plan:
            _copy_exact(src, stage / "job/inputs" / name, amount, settings["inputs"][name]["sha256"], "input")
        check(not src.read(1), "Unexpected trailing bytes")
        for name in ("code", "job"):
            check(not os.path.lexists(base / name), "Occupied job directory")
        (stage / "code").rename(base / "code")
        (stage / "job").rename(base / "job")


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
        try:
            receive(base, action, int(amount), digest)
        except Exception:
            # Only a newly created, empty job may be removed here.
            if not any(base.iterdir()):
                base.rmdir()
            raise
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
