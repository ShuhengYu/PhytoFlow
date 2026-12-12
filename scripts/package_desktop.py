"""Create a platform archive in the CI workspace and extract that exact file for smoke tests."""
from __future__ import annotations

import argparse
import hashlib
import platform
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
TARGETS = {
    ("win32", "x86_64"): ("PhytoFlow-Windows-x64", "zip"),
    ("linux", "x86_64"): ("PhytoFlow-Linux-x64", "gztar"),
    ("darwin", "arm64"): ("PhytoFlow-macOS-arm64", "zip"),
    ("darwin", "x86_64"): ("PhytoFlow-macOS-x86_64", "zip"),
}


def package(arch: str) -> None:
    machine = platform.machine().lower().replace("amd64", "x86_64")
    if machine != arch or sys.maxsize < 2**32:
        raise RuntimeError(f"Expected 64-bit {arch}, found {machine} ({sys.maxsize=})")
    name, fmt = TARGETS[sys.platform, arch]
    dist = ROOT / "dist"
    extracted = ROOT / "build" / "release-check"
    extracted.mkdir(parents=True, exist_ok=False)
    if sys.platform == "darwin":
        app = dist / "PhytoFlow.app"
        path = ROOT / (name + ".zip")
        subprocess.run(["ditto", "-c", "-k", "--sequesterRsrc", "--keepParent", app, path], check=True)
        subprocess.run(["ditto", "-x", "-k", path, extracted], check=True)
        exe = extracted / "PhytoFlow.app" / "Contents" / "MacOS" / "PhytoFlow"
        actual = subprocess.check_output(["lipo", "-archs", exe], text=True).strip()
        if arch not in actual.split():
            raise RuntimeError(f"Expected {arch} in {exe}, found {actual}")
    else:
        path = Path(shutil.make_archive(str(ROOT / name), fmt, root_dir=dist, base_dir="PhytoFlow"))
        # Only extract the archive created locally above, preserving Linux executable bits.
        shutil.unpack_archive(path, extracted)
    with path.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    print(f"Built and extracted {path.name} on {machine} ({digest})")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("arch", choices=("arm64", "x86_64"))
    package(parser.parse_args().arch)
