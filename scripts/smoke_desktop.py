"""Check the installed distribution and the readiness of its local service."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import socket
import subprocess
import sys
import tempfile
import time
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from phytoflow import __version__
from phytoflow.charts.replay_files import SOURCES
from phytoflow.evolution.runtime import RUNTIME, RUNTIME_ASSETS


def verify_notices(resources):
    """Check each shipped notice body, even when the index still looks intact."""
    notices = (resources / "RUNTIME_NOTICES.txt").read_bytes()
    metadata = json.loads((resources / "RUNTIME_COMPONENTS.json").read_text(encoding="utf8"))
    packages = metadata["packages"]
    if "machine" in metadata and not metadata["machine"]:
        raise ValueError("Missing runtime architecture")
    if not packages or any(not row["texts"] for row in packages):
        raise ValueError("Incomplete runtime license index")
    expected = {item["sha256"] for row in packages for item in row["texts"]}
    chunks = re.split(rb"\n\n----- ([a-f0-9]{64}) -----\n", notices)
    if len(chunks) != 1 + 2 * len(expected):
        raise ValueError("Missing or duplicate runtime notice")
    for key, body in zip(chunks[1::2], chunks[2::2]):
        digest = key.decode("ascii")
        # The sources may have a UTF-8 BOM. The concatenated file omits it.
        if (digest not in expected or not body.strip() or not body.endswith(b"\n")
                or not any(hashlib.sha256(prefix + body[:-1]).hexdigest() == digest
                           for prefix in (b"", b"\xef\xbb\xbf"))):
            raise ValueError(f"Incorrect runtime notice body for {digest}")
        expected.remove(digest)
    if os.name == "nt" and b"Microsoft Corporation" not in notices:
        raise ValueError("WebView2 notice missing")
    if sys.platform.startswith("linux") and (resources / "share/icons").exists():
        raise ValueError("Unexpected host icon tree")
    print("Offline notice entries:", len(packages))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dist", nargs="?", type=Path, default=ROOT / "dist")
    parser.add_argument("--ui", action="store_true", help="Exercise demos and the gallery with Node.js and Playwright")
    parser.add_argument("--research", action="store_true", help="Run integrated analysis and export UI checks")
    args = parser.parse_args()
    dist = args.dist.resolve()
    packaged = dist / "PhytoFlow"
    resources = packaged / "_internal"
    exe = packaged / ("PhytoFlow.exe" if os.name == "nt" else "PhytoFlow")
    if sys.platform == "darwin":
        resources = dist / "PhytoFlow.app/Contents/Resources"
        exe = resources.parent / "MacOS/PhytoFlow"
    verify_notices(resources)
    for path in SOURCES:
        if (resources / "chart_sources" / path).read_bytes() != (ROOT / path).read_bytes():
            raise ValueError(f"Package chart runtime differs for {path}")
    print("Verified chart replay sources:", len(SOURCES), flush=True)
    for path in (*RUNTIME, "LICENSE"):
        if (resources / "evolution_sources" / path).read_bytes() != (ROOT / path).read_bytes():
            raise ValueError(f"Evolution replay differs for {path}")
    print("Verified evolution replay sources:", len(RUNTIME), flush=True)
    for path in ("LICENSE", "THIRD_PARTY_LICENSES.md", "phytoflow/core/worker_contract.py","frontend/index.html",
                 "frontend/styles.css", "frontend/app.js", "frontend/biocharts.js", "frontend/botanical.svg",
                 "phytoflow/research/fit.R", "phytoflow/research/compute_node.py", "frontend/wgcna-example.zip",
                 "frontend/compute.js", "frontend/compute.css", "frontend/fit_explorer.js", "frontend/fit_plots.js", "frontend/fit_sensitivity.js", "frontend/gene_profile.js",
                 "frontend/capacity.js", "frontend/capacity.css", "frontend/guide.js", "frontend/intake.js",
                 "frontend/workspace.js", "frontend/workspace.css", "frontend/story.js", "frontend/story.css",
                 "frontend/brief.js", "frontend/movie.js",
                 "frontend/coexpression.js", "frontend/research.js", "frontend/research.css", "frontend/research_fasta.js", "frontend/research_plots.js",
                 "frontend/evidence.css", "frontend/evidence.js", *RUNTIME_ASSETS,
                 "frontend/evolution_order.js", "frontend/evolution_copytree.js", "frontend/evolution_volumes.js",
                 "frontend/evolution.css", "frontend/evolution.js", "frontend/evolution_inputs.js",
                 "phytoflow/evolution/worker.py",
                 "phytoflow/evolution/family_cli.py",
                 "phytoflow/evolution/markers.py",
                 "plugins/plant-rnaseq/scripts/run_deseq2_enrich.R",
                 "plugins/plant-gene-family/scripts/run_genefamily_remote.py"):
        if (resources / path).read_bytes() != (ROOT/path).read_bytes():
            raise ValueError(f"Package contents differ for {path}")
    if args.ui or not args.research:
        check_session(exe, ui=args.ui)
    if args.research:
        check_session(exe, research=True)


def check_session(exe, *, ui=False, research=False):
    """Each suite starts with a pristine workspace, even when invoked together."""
    with socket.socket() as listener:
        listener.bind(("127.0.0.1",0))
        port = listener.getsockname()[1]
    with tempfile.TemporaryDirectory() as tmp:
        process = subprocess.Popen(
            [str(exe), "--web", "--no-browser", "--port", str(port)],
            cwd=tmp, env=dict(os.environ, PHYTOFLOW_DATA_DIR=tmp),
            creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
        try:
            for _ in range(120):
                if process.poll() is not None:
                    raise RuntimeError(f"Exited with code {process.returncode}")
                try:
                    with urlopen(f"http://127.0.0.1:{port}/api/health", timeout=2) as response:
                        data = json.load(response)
                except OSError:
                    time.sleep(.5)
                    continue
                if data["version"] != __version__ or Path(data["data_dir"]).resolve() != Path(tmp).resolve():
                    raise ValueError("Unexpected build or data directory")
                print("Local service ready", data["app"], data["version"], data["os"], flush=True)
                if research:
                    for script, limit in (("smoke_workspace.cjs", 160), ("smoke_book.cjs", 215),
                                          ("smoke_research.cjs", 465)):
                        subprocess.run(["node", str(ROOT / "scripts" / script), str(port)],
                                       check=True, timeout=limit)
                if ui:
                    subprocess.run(["node", str(ROOT / "scripts" / "smoke_workbench.cjs"), str(port)],
                                   check=True, timeout=480)
                return
            raise TimeoutError("Desktop service launch timed out")
        finally:
            process.terminate()
            process.wait(timeout=15)


if __name__ == "__main__":
    main()
