"""Stage one checksum-verified v0.8 synthetic archive for compatibility tests only."""
import argparse
from hashlib import sha256
from pathlib import Path
import subprocess
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
REVISION = "8fc1c71b922532f45b623318d163e950d1f2a878"
ARCHIVE = "frontend/wgcna-example.zip"
CHECKSUM = "0be93d31aabe389352934ad3b3971df97270a2323d15144107f74934c8d21054"
TARGET = ROOT / "build/test-inputs/fit.zip"


def prepare(download=False):
    existing = TARGET if TARGET.exists() else ROOT / ARCHIVE
    if existing.is_file():
        raw = existing.read_bytes()
    else:
        try:
            raw = subprocess.check_output(
                ["git", "show", f"{REVISION}:{ARCHIVE}"], cwd=ROOT, stderr=subprocess.PIPE
            )
        except (OSError, subprocess.CalledProcessError):
            if not download:
                raise SystemExit("The historical commit is unavailable. Re-run this test setup with --download.")
            url = f"https://raw.githubusercontent.com/ShuhengYu/PhytoFlow/{REVISION}/{ARCHIVE}"
            with urlopen(url, timeout=60) as response:
                raw = response.read(1024 * 1024)
    if sha256(raw).hexdigest() != CHECKSUM:
        raise ValueError("Historical archive checksum mismatch")
    if not TARGET.exists():
        TARGET.parent.mkdir(parents=True, exist_ok=True)
        with TARGET.open("xb") as dest:
            dest.write(raw)
    print("Verified synthetic test fixture", CHECKSUM)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true", help="Allow retrieval from the pinned public source tree")
    prepare(parser.parse_args().download)
