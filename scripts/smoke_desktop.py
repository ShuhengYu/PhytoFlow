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
from phytoflow.charts.case_library import CASES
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
    parser.add_argument("--studies", action="store_true", help="Exercise the optional public studies and assembly assessments with Playwright")
    args = parser.parse_args()
    dist = args.dist.resolve()
    packaged = dist / "PhytoFlow"
    resources = packaged / "_internal"
    exe = packaged / ("PhytoFlow.exe" if os.name == "nt" else "PhytoFlow")
    if sys.platform == "darwin":
        resources = dist / "PhytoFlow.app/Contents/Resources"
        exe = resources.parent / "MacOS/PhytoFlow"
    verify_notices(resources)
    if (resources / "frontend" / "wgcna-example.zip").exists():
        raise ValueError("Historical test data must not be in the application")
    comparison = resources / "validated_studies"
    if comparison.exists():
        from phytoflow.comparative.pack import INDEX_SHA256
        index = (comparison / "index.json").read_bytes()
        if hashlib.sha256(index).hexdigest() != INDEX_SHA256:
            raise ValueError("Unknown comparative data manifest")
        files = json.loads(index)["files"]
        if {p.relative_to(comparison).as_posix() for p in comparison.rglob("*") if p.is_file()} != set(files)|{"index.json"}:
            raise ValueError("Unexpected comparative study files")
        for name, info in files.items():
            if hashlib.sha256((comparison / name).read_bytes()).hexdigest() != info["sha256"]:
                raise ValueError("Comparative study mismatch " + name)
        print("Verified comparative study files:", len(files), flush=True)
    studies = resources / "plant_studies"
    if studies.exists() or args.studies:
        manifest = json.loads((studies / "index.json").read_bytes())
        if not {"TAIR10.1.fna.gz", "Brassicales.zip", "GSE277254.zip", "WT6_counts.tsv", "TCP_mafft.fa", "BUSCO_sources.json", "TAIR10.1_BUSCO_genome_full_table.tsv"} <= manifest.keys():
            raise ValueError("Incomplete study pack")
        if sorted(p.name for p in studies.iterdir()) != sorted([*manifest,"index.json"]):
            raise ValueError("Unexpected study files")
        for name, meta in manifest.items():
            file = studies / name
            if file.stat().st_size != meta["size"] or hashlib.sha256(file.read_bytes()).hexdigest() != meta["sha256"]:
                raise ValueError(f"Invalid public study file {name}")
        print("Verified offline study files:", len(manifest), flush=True)
    for path in SOURCES:
        if (resources / "chart_sources" / path).read_bytes() != (ROOT / path).read_bytes():
            raise ValueError(f"Package chart runtime differs for {path}")
    print("Verified chart replay sources:", len(SOURCES), flush=True)
    previews = resources / "frontend" / "plant_cases"
    if {p.stem for p in previews.glob("*.webp")} != CASES.keys():
        raise ValueError("Unexpected or missing plant case previews")
    for case in CASES:
        path = Path("frontend", "plant_cases", case + ".webp")
        if (resources / path).read_bytes() != (ROOT / path).read_bytes():
            raise ValueError(f"Package preview differs for {path}")
    print("Verified plant case previews:", len(CASES), flush=True)
    for path in (*RUNTIME, "LICENSE"):
        if (resources / "evolution_sources" / path).read_bytes() != (ROOT / path).read_bytes():
            raise ValueError(f"Evolution replay differs for {path}")
    print("Verified evolution replay sources:", len(RUNTIME), flush=True)
    for path in ("LICENSE", "THIRD_PARTY_LICENSES.md", "phytoflow/core/worker_contract.py","frontend/index.html",
                 "frontend/styles.css", "frontend/app.js", "frontend/biocharts.js", "frontend/botanical.svg",
                 "phytoflow/research/fit.R", "phytoflow/research/compute_node.py",
                 "frontend/comparative.js", "frontend/comparative.css", "frontend/comparative_results.js",
                 "frontend/comparative_ui.js", "frontend/comparative_tree.js", "frontend/loci.js",
                 "frontend/locus_views.js", "frontend/input_formats.js", "phytoflow/comparative/schema.json",
                 *(f"phytoflow/comparative/{name}.py" for name in ("family","species","runtime","sequences","tools")),
                 "frontend/compute.js", "frontend/compute.css", "frontend/fit_explorer.js", "frontend/fit_plots.js", "frontend/fit_sensitivity.js", "frontend/gene_profile.js",
                 "frontend/capacity.js", "frontend/capacity.css", "frontend/guide.js", "frontend/intake.js",
                 "frontend/workspace.js", "frontend/workspace.css", "frontend/story.js", "frontend/story.css",
                 "frontend/brief.js", "frontend/movie.js", "frontend/genome_qc.js", "frontend/genome_qc.css", "frontend/study_sources.js",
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
    if args.studies:
        check_session(exe, studies=True)
    if args.ui or not (args.research or args.studies):
        check_session(exe, ui=args.ui)
    if args.research:
        check_session(exe, research=True)


def check_session(exe, *, ui=False, research=False, studies=False):
    """Use isolated temporary workspaces. Legacy suites import explicitly named test archives."""
    with socket.socket() as listener:
        listener.bind(("127.0.0.1",0))
        port = listener.getsockname()[1]
    with tempfile.TemporaryDirectory() as tmp:
        test_env = os.environ.copy()
        if ui or research:
            subprocess.run([sys.executable, str(ROOT / "tests" / "prepare_ui_history.py"), tmp],
                           check=True, timeout=240)
            test_env["PHYTOFLOW_TEST_HISTORY"] = str(Path(tmp) / "legacy")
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
                if studies:
                    for script in ("smoke_genome_qc.cjs", "smoke_public_studies.cjs"):
                        subprocess.run(["node", str(ROOT / "scripts" / script), str(port)], check=True, timeout=900, env=test_env)
                if research:
                    for script, limit in (("smoke_layouts.cjs", 240), ("smoke_workspace.cjs", 160),
                                          ("smoke_book.cjs", 215),
                                          ("smoke_research.cjs", 465)):
                        subprocess.run(["node", str(ROOT / "scripts" / script), str(port)],
                                       check=True, timeout=limit, env=test_env)
                if ui:
                    subprocess.run(["node", str(ROOT / "scripts" / "smoke_workbench.cjs"), str(port)],
                                   check=True, timeout=480, env=test_env)
                    subprocess.run(["node", str(ROOT / "scripts" / "smoke_plant_cases.cjs"), str(port)],
                                   check=True, timeout=900, env=test_env)
                return
            raise TimeoutError("Desktop service launch timed out")
        finally:
            process.terminate()
            process.wait(timeout=15)
            if os.name == "nt":
                # Windows can retain the disposable process working directory briefly.
                time.sleep(0.5)


if __name__ == "__main__":
    main()
