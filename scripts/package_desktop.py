"""Create a platform archive in the CI workspace and extract that exact file for smoke tests."""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
import plistlib
import shutil
import subprocess
import sys

if __package__:
    from .desktop_notices import target_machine
else:
    from desktop_notices import target_machine

ROOT = Path(__file__).resolve().parents[1]
TARGETS = {
    ("win32", "x86_64"): ("PhytoFlow-Windows-x64", "zip"),
    ("linux", "x86_64"): ("PhytoFlow-Linux-x64", "gztar"),
    ("darwin", "arm64"): ("PhytoFlow-macOS-arm64", "zip"),
    ("darwin", "x86_64"): ("PhytoFlow-macOS-x86_64", "zip"),
}


def package(arch: str) -> None:
    machine = target_machine().lower().replace("amd64", "x86_64")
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
        # Verify the bytes after the ditto round trip, including the .app metadata.
        sys.path.insert(0, str(ROOT))
        from phytoflow import __version__
        meta = plistlib.loads((exe.parents[1] / "Info.plist").read_bytes())
        if (meta.get("CFBundleVersion") != __version__ or
                meta.get("CFBundleIdentifier") != "org.phytoflow.workbench"):
            raise RuntimeError("macOS bundle identity or version does not match this build")
        subprocess.run(["codesign", "--verify", "--deep", "--strict", "--verbose=2",
                        str(exe.parents[2])], check=True)
        print(f"Verified macOS bundle {__version__} ({actual}) after extraction")
    else:
        path = Path(shutil.make_archive(str(ROOT / name), fmt, root_dir=dist, base_dir="PhytoFlow"))
        # Only extract the archive created locally above, preserving Linux executable bits.
        shutil.unpack_archive(path, extracted)
    checksum = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            checksum.update(chunk)
    digest = checksum.hexdigest()
    print(f"Built and extracted {path.name} on {machine} ({digest})")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("arch", choices=("arm64", "x86_64"))
    package(parser.parse_args().arch)
