"""Refit archived Sprint B jobs into a new directory without touching the input jobs.

The remote archive must include original job_config.json, sample sheets, quant.sf,
ref_clean/tx2gene.tsv and results/counts_matrix.tsv. No scheduler or network calls.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys

try:
    from worker_contract import scaled_tpm
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from phytoflow.core.worker_contract import scaled_tpm


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def salmon_counts(job, output, samples):
    with (job / "ref_clean/tx2gene.tsv").open() as stream:
        rows = csv.reader(stream, delimiter="\t")
        next(rows)
        mapping = dict(rows)
    counts = {g: dict.fromkeys(samples, 0.0) for g in set(mapping.values())}
    tpm = {g: dict.fromkeys(samples, 0.0) for g in counts}
    for sample in samples:
        with (job / "salmon_quant" / sample / "quant.sf").open() as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                gene = mapping[row["Name"]]
                counts[gene][sample] += float(row["NumReads"])
                tpm[gene][sample] += float(row["TPM"])
    scaled_tpm(counts, tpm, samples)
    with output.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene_id"] + samples)
        for gene in sorted(counts):
            writer.writerow([gene] + [counts[gene][sample] for sample in samples])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("jobs", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--rscript", default="Rscript")
    ap.add_argument("--engine", type=Path, default=Path(__file__).resolve().parents[1] / "plugins/plant-rnaseq/scripts/run_deseq2_enrich.R")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    audit = {"engine_sha256": digest(args.engine), "jobs": {}}
    for key in ("e75a3e", "3441a0", "4299cd", "7c7a66", "ed41a2", "c7b73b", "4cf09a", "0ab05e", "4bd7d6"):
        job, = args.jobs.glob("pf_20261212_*_" + key)
        cfg = json.loads((job / "job_config.json").read_text())
        sheet = Path(cfg["sample_sheet"])
        counts = job / "results/counts_matrix.tsv"
        target = args.out / key
        target.mkdir()
        annotation = cfg.get("annotation_table") or "NONE"
        source = digest(counts)
        use_scaled = cfg.get("aligner") == "salmon" and cfg["input_type"] == "fastq"
        if use_scaled:
            with sheet.open(encoding="utf-8-sig") as stream:
                names = [r["sample"] for r in csv.DictReader(stream)]
            counts = target / "counts_matrix.tsv"
            salmon_counts(job, counts, names)
        print(key, cfg["de_method"], "scaledTPM" if use_scaled else "counts", flush=True)
        subprocess.run([args.rscript, "--vanilla", str(args.engine), str(counts), str(sheet),
                        cfg["control_group"], cfg["treatment_group"], cfg["de_method"], "1", "0.05",
                        annotation, str(target / "deg_results.tsv"), str(target / "enrichment_results.tsv")], check=True)
        audit["jobs"][key] = {"source": job.name, "input": "scaledTPM" if use_scaled else "counts",
                              "archived_counts_sha256": source, "counts_sha256": digest(counts),
                              "de_sha256": digest(target / "deg_results.tsv"),
                              "annotation_sha256": digest(Path(annotation)) if annotation != "NONE" else None}
    (args.out / "refit.json").write_text(json.dumps(audit, indent=2) + "\n")


if __name__ == "__main__":
    main()
