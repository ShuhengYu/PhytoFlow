#!/usr/bin/env python3
"""Generate the built-in synthetic Brassicaceae mini RNA-seq demo dataset."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from phytoflow.core.local_engine import generate_synthetic_brassicaceae_demo


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate synthetic Brassicaceae RNA-seq demo dataset.")
    parser.add_argument("--out", default=str(ROOT / "demo_brassicaceae"), help="Output directory")
    parser.add_argument("--seed", type=int, default=2026)
    args = parser.parse_args()
    paths = generate_synthetic_brassicaceae_demo(Path(args.out), seed=args.seed)
    print(json.dumps(paths, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
