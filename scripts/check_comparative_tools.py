"""Diagnose a local or WSL comparative toolchain using the desktop's own preflight."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from phytoflow.comparative.jobs import Jobs, Request
from phytoflow.comparative.tools import INSTALL, REQUIRES


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--backend", choices=("native","wsl"), default="native")
    parser.add_argument("--bin-dir", action="append", default=[], help="Trusted binary directory, repeat in preference order")
    parser.add_argument("--require", choices=("all",*REQUIRES), default="all")
    parser.add_argument("--output", type=Path, default=Path("build/tool-reports"))
    parser.add_argument("--installation", action="store_true", help="Print a Linux environment creation recipe and exit")
    args=parser.parse_args()
    if args.installation:
        print(INSTALL)
        print("micromamba run -n phytoflow-evolution which hmmsearch")
        return 0
    request=Request(backend=args.backend,bin_dirs=args.bin_dir,task="preflight")
    jobs=Jobs(args.output.resolve(),None)
    try:
        task=jobs.submit(request)
    finally:
        jobs.pool.shutdown(wait=True)
    info=jobs.status(task["key"])
    print("Audit ZIP",jobs.download(task["key"]))
    if info["status"]!="complete":
        print(info.get("error",info["status"]),file=sys.stderr)
        return 2
    preflight=info["preflight"]
    print("backend\tplatform\ttool\tstate\tversion\tpath\tguidance")
    for key,row in preflight["tools"].items():
        print(args.backend,preflight["platform"],key,row["state"],row["version"],row["path"],row["repair"],sep="\t")
    missing=preflight["missing"]
    print("Missing or unverified",json.dumps(missing,ensure_ascii=False))
    fail=any(missing.values()) if args.require=="all" else bool(missing[args.require])
    return 1 if fail else 0


if __name__=="__main__":
    sys.exit(main())
