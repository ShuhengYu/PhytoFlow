#!/usr/bin/env python3
"""PhytoFlow Dev & QA Automation CLI.

Unifies repeatable engineering checks across milestones:
  python scripts/dev_automate.py test          # Run full unit + local E2E pytest suite
  python scripts/dev_automate.py probe-gls     # Check gls server health, load, & isolated Conda envs
  python scripts/dev_automate.py demo-local    # Run local one-click Brassicaceae demo end-to-end
  python scripts/dev_automate.py demo-gls      # Run remote E2E smoke test on gls (<=4 threads, fastp+salmon+DESeq2)
  python scripts/dev_automate.py build-desktop # Build standalone OS desktop package via PyInstaller
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from phytoflow.config import ProfileStore
from phytoflow.core.job_manager import JobManager
from phytoflow.core.models import JobConfig
from phytoflow.core.remote_ssh import probe_server


def cmd_test() -> int:
    return subprocess.call([sys.executable, "-m", "pytest", "-v"], cwd=str(ROOT))


def cmd_probe_gls() -> int:
    store = ProfileStore()
    profile = store.get("gls-lab")
    if not profile:
        print("No 'gls-lab' profile found in ~/.ssh/config or profiles.json")
        return 1
    res = probe_server(profile)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0 if res.get("ok") else 1


def cmd_demo_local() -> int:
    with tempfile.TemporaryDirectory(prefix="phytoflow_local_demo_") as tmp:
        jm = JobManager(data_dir=Path(tmp))
        job = jm.submit_job(
            JobConfig(
                job_name="CLI_Local_Brassicaceae_Demo",
                execution_mode="local",
                input_type="demo",
                threads=2,
            )
        )
        while True:
            st = jm.get_job(job.job_id)
            assert st is not None
            if st.status in ("completed", "failed", "cancelled"):
                print(json.dumps(st.model_dump(), indent=2, ensure_ascii=False))
                return 0 if st.status == "completed" else 1
            time.sleep(0.5)


def cmd_demo_gls(aligner: str) -> int:
    out_root = ROOT / ".smoke_runs"
    out_root.mkdir(exist_ok=True)
    jm = JobManager(data_dir=out_root)
    if not jm.profile_store.get("gls-lab"):
        print("Missing 'gls-lab' server profile.")
        return 1
    job = jm.submit_job(
        JobConfig(
            job_name=f"GLS_Remote_Smoke_{aligner}",
            execution_mode="remote_ssh",
            input_type="demo",
            server_profile_id="gls-lab",
            aligner=aligner,  # type: ignore[arg-type]
            de_method="deseq2",
            threads=4,
        )
    )
    print(f"Submitted remote smoke job: {job.job_id} (aligner={aligner}, threads<=4)")
    while True:
        st = jm.get_job(job.job_id)
        assert st is not None
        print(f"  [{st.status}] {st.progress_pct}% step={st.current_step}", flush=True)
        if st.status in ("completed", "failed", "cancelled"):
            print("Summary:", json.dumps(st.summary_metrics, indent=2))
            if st.report_html:
                print("HTML Report:", st.report_html)
            if st.error:
                print("Error:", st.error)
                print(jm.get_logs(job.job_id, tail_lines=60))
            return 0 if st.status == "completed" else 1
        time.sleep(3.0)


def cmd_build_desktop() -> int:
    return subprocess.call(["pyinstaller", "--clean", "--noconfirm", "phytoflow.spec"], cwd=str(ROOT))


def main() -> int:
    parser = argparse.ArgumentParser(description="PhytoFlow Automation Runner")
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("test")
    sub.add_parser("probe-gls")
    sub.add_parser("demo-local")
    p_gls = sub.add_parser("demo-gls")
    p_gls.add_argument("--aligner", choices=["salmon", "hisat2_featurecounts"], default="salmon")
    sub.add_parser("build-desktop")

    args = parser.parse_args()
    if args.command == "test":
        return cmd_test()
    if args.command == "probe-gls":
        return cmd_probe_gls()
    if args.command == "demo-local":
        return cmd_demo_local()
    if args.command == "demo-gls":
        return cmd_demo_gls(args.aligner)
    if args.command == "build-desktop":
        return cmd_build_desktop()
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
