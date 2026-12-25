"""Test one already built archive without importing the app, installing its Python deps, or seeding profiles."""
from __future__ import annotations

import argparse
from contextlib import contextmanager
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import platform
import re
import shutil
import socket
import subprocess
import sys
import tarfile
import tempfile
import time
from urllib.request import Request, urlopen
import zipfile

HERE = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def read_json(path):
    return json.loads(path.read_bytes())


def save(path, data):
    with path.open("x", encoding="utf8") as stream:
        json.dump(data, stream, ensure_ascii=False, indent=2)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def inspect_archive(path):
    if path.suffix == ".zip":
        with zipfile.ZipFile(path) as archive:
            names = archive.namelist()
    else:
        with tarfile.open(path, "r:gz") as archive:
            names = archive.getnames()
    forbidden = {"plant_studies", "validated_studies", ".git", ".ssh", "wgcna-example.zip"}
    for name in names:
        f = PurePosixPath(name)
        require(not f.is_absolute() and ".." not in f.parts and "\\" not in name and ":" not in name,
                "Invalid archive member")
        require(not forbidden.intersection(f.parts), "Unexpected private or test content")
        require(f.name.lower() != "direct_url.json" and not f.name.lower().endswith(".egg-link"),
                "Unexpected installer origin in desktop archive")
    require(sum(n.endswith("/evolution/brassicaceae.pfatlas") for n in names) == 1,
            "Missing or duplicate offline worked project")
    if path.name.endswith("-Linux-x64.tar.gz"):
        bindings = {PurePosixPath(n).name for n in names if "/gi_typelibs/" in n}
        require({"Gtk-3.0.typelib", "WebKit2-4.1.typelib", "JavaScriptCore-4.1.typelib",
                 "Soup-3.0.typelib"} <= bindings, "Incomplete WebKitGTK 4.1 metadata")
    return len(names)


def extract(path, target):
    target.mkdir()
    if sys.platform == "darwin":
        subprocess.run(["ditto", "-x", "-k", path, target], check=True)
        bundle = target / "PhytoFlow.app"
        subprocess.run(["codesign", "--verify", "--deep", "--strict", bundle], check=True)
        exe = bundle / "Contents" / "MacOS" / "PhytoFlow"
    elif sys.platform == "linux":
        with tarfile.open(path, "r:gz") as archive:
            archive.extractall(target, filter="data")
        exe = target / "PhytoFlow" / "PhytoFlow"
    elif sys.platform == "win32":
        with zipfile.ZipFile(path) as archive:
            archive.extractall(target)
        exe = target / "PhytoFlow" / "PhytoFlow.exe"
    else:
        raise RuntimeError("No desktop target")
    require(exe.is_file() and os.access(exe, os.X_OK), "Missing application executable")
    return exe


def environment(profile):
    profile.mkdir()
    require(not any(profile.iterdir()), "Profile must be empty")
    # Do not pass credentials, development settings or checkout paths into an application.
    env = {k: v for k, v in os.environ.items()
           if not k.upper().startswith(("PHYTOFLOW_", "PYTHON", "GITHUB_", "GH_", "ACTIONS_", "CONDA", "VIRTUAL_ENV"))}
    env.update(PHYTOFLOW_DATA_DIR=str(profile), PYTHONNOUSERSITE="1", PYINSTALLER_RESET_ENVIRONMENT="1")
    return env


def native_window(exe, parent, version):
    profile = parent / "window"
    cmd = [str(exe), "--check-window"]
    if sys.platform == "linux" and not os.environ.get("DISPLAY"):
        cmd = ["xvfb-run", "-a", "-s", "-screen 0 1600x1000x24", *cmd]
    proc = subprocess.run(cmd, cwd=parent, env=environment(profile), timeout=210)
    receipt = profile / "desktop_check.json"
    require(receipt.is_file(), f"Native window did not finish (exit {proc.returncode})")
    result = read_json(receipt)
    require(proc.returncode == 0 and result["native"] and result["version"] == version
            and result["rna_modes"] == 3 and result["assembly_panel"] and result["locus_project"]
            and result["branches"] == 14 and result["branch_selected"] and result["views"] == 24
            and result["second_view"] == "dots" and result["gallery"] == 60 and result["editor"] == "pca_score"
            and result["pan_preparation"] and result["syri_pair"] and result["panel_composer"],
            f"Window test failed: {result.get('error', 'check version and renderer')}")
    return result


@contextmanager
def started(exe, profile, version):
    with socket.socket() as signal:
        signal.bind(("127.0.0.1", 0))
        signal.listen(1)
        signal.settimeout(80)
        with socket.socket() as listener:
            listener.bind(("127.0.0.1", 0))
            port = listener.getsockname()[1]
        proc = subprocess.Popen([str(exe), "--web", "--no-browser", "--port", str(port),
                                 "--ready-port", str(signal.getsockname()[1])],
                                cwd=profile.parent, env=environment(profile),
                                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        try:
            with signal.accept()[0] as client:
                client.settimeout(5)
                with client.makefile("rb") as stream:
                    require(stream.read(5) == b"ready", "Unexpected startup signal")
            require(proc.poll() is None, f"Service exited ({proc.returncode})")
            with urlopen(f"http://127.0.0.1:{port}/api/health", timeout=10) as response:
                health = json.load(response)
            require(health["version"] == version and Path(health["data_dir"]).resolve() == profile.resolve(),
                    "Not the extracted build or not a fresh profile")
            yield port
        finally:
            if proc.poll() is None:
                proc.terminate()
                try:
                    proc.wait(timeout=15)
                except subprocess.TimeoutExpired:
                    proc.kill()
                    proc.wait()


def preflight(port):
    base = f"http://127.0.0.1:{port}/"
    with urlopen(base, timeout=10) as r:
        token = re.search(rb'name="phytoflow-token" content="([^"]+)"', r.read())[1].decode("ascii")

    def request(path, data=None):
        req = Request(base + "api/comparative/jobs" + path, data=data,
                      headers={"X-PhytoFlow-Token": token, "Content-Type": "application/json"})
        with urlopen(req, timeout=135) as response:
            return json.load(response)

    row = request("", b'{"backend":"native","task":"preflight"}')
    row = request("/" + row["key"] + "?wait_seconds=120")
    require(row["status"] == "complete", "Preflight failed to return a report")
    pf = row["preflight"]
    required = {"tblastn", "miniprot", "samtools", "bedtools", "mosdepth", "quast", "busco", "liftoff",
                "minimap2", "hifiasm", "mmseqs2", "syri"}
    require(pf["backend"] == "native" and len(pf["tools"]) == 27 and required <= set(pf["tools"]),
            "Missing native tool inventory or BLAST+ review probe")
    # No paths, command lines, profiles or credentials in the portable report.
    return {"native_check_only": {k: v["state"] for k, v in pf["tools"].items()},
            "external_tools_run": False, "wsl": "not tested", "ssh": "not tested"}


def verify(args):
    src, out = args.archive.resolve(), args.results.resolve()
    out.mkdir(parents=True, exist_ok=False)
    receipt = {"version": args.version, "archive": src.name, "bytes": src.stat().st_size, "sha256": digest(src),
               "platform": sys.platform, "machine": platform.machine(), "release": platform.release(),
               "members": inspect_archive(src), "fresh_profiles": [], "suites": {}}
    print("Received", src.name, receipt["sha256"], flush=True)
    with tempfile.TemporaryDirectory(prefix="pf-new-") as folder:
        tmp = Path(folder).resolve()
        exe = extract(src, tmp / "desktop")
        receipt["executable_sha256"] = digest(exe)
        receipt["window"] = native_window(exe, tmp, args.version)
        receipt["fresh_profiles"].append("window")
        print("Native renderer passed", receipt["window"], flush=True)
        for key in ("atlas", "desks", "gallery"):
            start = time.monotonic()
            with started(exe, tmp / key, args.version) as port:
                dest = out / key
                env = dict(os.environ, PHYTOFLOW_PYTHON=sys.executable)
                env.pop("PHYTOFLOW_VALIDATE_EXPORTS", None)
                subprocess.run(["node", str(HERE / f"smoke_{key}.cjs"), str(port), str(dest)],
                               cwd=tmp, env=env, timeout=2100 if key == "gallery" else 400, check=True)
                report = read_json(dest / f"{key}.json")
                if key == "atlas":
                    require(report["views"] >= 15 and report["restored"] == "dots", "Atlas failed replay")
                    require(report.get("trackInput") is True, "Imported chromosome segments failed inspection")
                    require(report["markers"] == dict(placed=19224, expected=19687, rows=1780, linked=True),
                            "Atlas member map or marker-to-interval link failed")
                if key == "desks":
                    require(report["pan"]["selected"] == 4 and report["family"]["matched"] == 1, "Handoff failed")
                    require(report["referenceRetry"] and report["expression"] == [1, 1],
                            "Failed to recover from a mismatched reference or lost a terminal blank cell")
                    receipt["inventory"] = preflight(port)
                if key == "gallery":
                    require(len(report) == len({r["chart"] for r in report}) == 60
                            and len({r["category"] for r in report}) == 6
                            and sum("table" in r for r in report) == 37
                            and all(r["status"] == "pass" and r["reopened"] and r["rejected"] == 400
                                    and r["svg"] and r["pdf"] and r["png"] and r["zip"] for r in report),
                            "Incomplete chart matrix")
                receipt["fresh_profiles"].append(key)
                receipt["suites"][key] = {"seconds": round(time.monotonic() - start, 2), "passed": True}
    require(receipt["sha256"] == digest(src), "Input changed during verification")
    save(out / "clean.json", receipt)
    print("Fresh package passed", receipt["sha256"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("results", type=Path)
    parser.add_argument("--version", default="0.9.5a1")
    verify(parser.parse_args())
