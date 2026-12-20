"""Recalculate a local genome assessment with the same engine as the desktop."""

from __future__ import annotations

import argparse
import csv
import json
import sys
import tempfile
import zlib
from pathlib import Path

from pydantic import ValidationError

from phytoflow.core.archive_data import json_object

from .engine import BUNDLE, assess, assess_reference, restore
from .model import LIMITS, Options, require

HELP = {
    "assembly": "FASTA or FAI. Only lengths can be read from an index.",
    "annotation": "GFF3 or GTF. Reference identifiers are matched exactly.",
    "functions": "Tab-separated ID, database, term or a wide gene-by-source table.",
    "repeats": "BED4 with the repeat class in column 4.",
    "centromeres": "BED3+ of candidate centromeric regions.",
    "depth": "Sorted non-overlapping bedGraph, omitted depths are unknown.",
    "busco_genome": "Existing genome-mode BUSCO short_summary (text or JSON).",
    "busco_genes": "Existing BUSCO protein or transcriptome short_summary.",
    "busco_genome_table": "BUSCO genome full_table.tsv with coordinates and original header.",
    "busco_genes_table": "BUSCO protein full_table.tsv with original header.",
    "quast": "Existing QUAST report.tsv.",
    "merqury": "Existing Merqury .qv.",
    "lai": "Existing LTR_retriever .LAI with a whole_genome record.",
    "agp": "AGP component placements with complete sequence spans.",
    "sequence_report": "Matched NCBI assembly_report.txt for sequence roles.",
    "assembly_stats": "NCBI assembly_stats.txt for side-by-side comparison.",
}


def parser():
    p = argparse.ArgumentParser(
        prog="python -m phytoflow.genome_qc",
        description="Assess an existing assembly, annotation or both locally. Plain or gzip inputs.",
        epilog="Example: --assembly ref.fa.gz --annotation genes.gff3 --options options.json --out qc",
    )
    for role in LIMITS:
        p.add_argument(
            "--" + role.replace("_", "-"), metavar="FILE", type=Path, help=HELP[role]
        )
    p.add_argument("--options", type=Path, help="JSON settings from a prior result.")
    p.add_argument("--out", type=Path, help="New or empty output directory.")
    p.add_argument(
        "--reference", action="store_true", help="Run the local TAIR10.1 data pack."
    )
    p.add_argument(
        "--verify",
        metavar="ZIP",
        type=Path,
        help="Validate and inspect a results ZIP without rerunning.",
    )
    p.add_argument(
        "--quiet", action="store_true", help="Only print the final JSON receipt."
    )
    return p


def main(argv=None):
    args = parser().parse_args(argv)
    files = {name: path for name in LIMITS if (path := getattr(args, name)) is not None}
    stage = ""

    def progress(next_stage, amount):
        nonlocal stage
        if not args.quiet and stage != next_stage:
            print(next_stage, file=sys.stderr, flush=True)
        stage = next_stage

    try:
        if args.verify is not None:
            require(
                not (files or args.out or args.options or args.reference),
                "Use --verify on its own.",
            )
            with tempfile.TemporaryDirectory(prefix="phytoflow-check-") as tmp:
                data = restore(args.verify, Path(tmp), progress=progress)
            status = "verified"
            bundle = args.verify
        else:
            require(args.out is not None, "Select --out for an assessment.")
            require(
                bool(files) != args.reference,
                "Supply local input files or --reference.",
            )
            require(
                not (args.reference and args.options),
                "The example uses fixed settings.",
            )
            if args.options:
                require(args.options.stat().st_size <= 65536, "Oversized options file.")
                options = Options.model_validate(json_object(args.options.read_bytes()))
            else:
                options = Options()
            args.out.mkdir(parents=True, exist_ok=True)
            if args.reference:
                data = assess_reference(args.out, progress)
            else:
                data = assess(files, args.out, options, progress=progress)
            status = "assessed"
            bundle = args.out / BUNDLE
        print(
            json.dumps(
                {
                    "status": status,
                    "version": data["version"],
                    "bundle": str(bundle),
                    "label": data["options"]["label"],
                    "inputs": data["inputs"],
                    "tables": {k: v["rows"] for k, v in data["tables"].items()},
                    "figures": data["figures"],
                    "flags": data["flags"],
                },
                ensure_ascii=True,
                allow_nan=False,
            )
        )
        return 0
    except ValidationError as exc:
        row = exc.errors(include_input=False, include_url=False)[0]
        print(f"Invalid settings: {row['loc']} {row['msg']}", file=sys.stderr)
    except (OSError, EOFError, zlib.error, ValueError, csv.Error) as exc:
        print(f"Assessment failed: {str(exc)[:350]}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
