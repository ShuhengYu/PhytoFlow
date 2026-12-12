#!/usr/bin/env python3
"""Sprint B Part 3 — Resumable, MD5-Verified Production Runner for Brassica napus PRJNA682529.

Executes the full symmetric standard paired-end allotetraploid Brassica napus (2n=4x=38, AACC)
cold-stress transcriptome + WRKY gene family case study on `gls` using Darmor-bzh v10 (BnaOmics):
  - Default `--subset pilot_6`: 6 distinct BioSamples (T0-1..3 vs T24-1..3, 19.39 GB raw FASTQ.gz)
  - Optional `--subset factorial_12`: 12 distinct BioSamples (S0/S24 + T0/T24, 37.03 GB raw FASTQ.gz)

Features:
  1. Strict ENA byte-size & MD5 verification on every FASTQ file (resumable via `curl.exe -C -`).
  2. Remote `md5sum` verification on `gls` so interrupted uploads never re-transfer verified files.
  3. Runs BOTH hardened M1 engines (`salmon` + `hisat2` with `DESeq2`) on the exact same FASTQs
     and computes cross-aligner gene-level LFC / DEG concordance.
  4. Runs hardened M2 WRKY (`PF03106`) on Darmor-bzh v10 linked to the Salmon M1 DEGs, auditing
     A-subgenome vs C-subgenome retention and cold-stress expression response.

Note: On campus/residential links with ~0.5 MB/s ENA throughput, the 19.39 GB `pilot_6` download
takes ~6–8 hours; run overnight or in a long-running session. Every stage is safely resumable.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from phytoflow.config import ProfileStore, get_app_data_dir
from phytoflow.core.job_manager import JobManager
from phytoflow.core.models import JobConfig

MANIFEST_TSV = ROOT / "docs" / "review_v0.4.0" / "brassica_PRJNA682529_candidate.tsv"
OUT_ROOT = ROOT / "case_studies" / "sprint_b_revalidation"
LOCAL_FASTQ_DIR = OUT_ROOT / "prjna682529_fastq"
REMOTE_BASE = "/dm1/test/test_user/phytoflow_dev/case_study_PRJNA682529"
REMOTE_FASTQ_DIR = f"{REMOTE_BASE}/fastq"
REMOTE_GENOME = "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_napus/Bnap_B_napus_cv_Darmor_bzh_v10_BnaOmics_BRAS_0323/BnapusDarmor-bzh_chromosomes.fasta.gz"
REMOTE_GFF = "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_napus/Bnap_B_napus_cv_Darmor_bzh_v10_BnaOmics_BRAS_0323/BnapusDarmor-bzh_annotation.gff.gz"
REMOTE_HMM = "/dm1/test/test_user/phytoflow_dev/case_study_PRJNA1222333/ref/PF03106.hmm"


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def ena_fastq_urls(run_acc: str) -> tuple[str, str]:
    """Deterministic ENA vol1 FASTQ URLs for SRR accessions (10-digit -> 00X subdir)."""
    prefix = run_acc[:6]
    last_digit = run_acc[-1]
    base = f"https://ftp.sra.ebi.ac.uk/vol1/fastq/{prefix}/00{last_digit}/{run_acc}"
    return f"{base}/{run_acc}_1.fastq.gz", f"{base}/{run_acc}_2.fastq.gz"


def load_manifest(subset: str) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    with MANIFEST_TSV.open("r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if subset == "pilot_6" and r["pilot_6"] != "1":
                continue
            if subset == "factorial_12" and r["factorial_12"] != "1":
                continue
            b1, b2 = [int(x) for x in r["fastq_bytes_ENA"].split(";")]
            m1, m2 = r["fastq_md5_ENA"].split(";")
            u1, u2 = ena_fastq_urls(r["run"])
            rows.append(
                {
                    "sample": r["sample"],
                    "condition": f"{r['line_code']}_{r['time_h']}h",
                    "run": r["run"],
                    "biosample": r["biosample"],
                    "pairs": int(r["pairs"]),
                    "files": [
                        {"mate": 1, "name": f"{r['sample']}_{r['run']}_1.fastq.gz", "url": u1, "bytes": b1, "md5": m1},
                        {"mate": 2, "name": f"{r['sample']}_{r['run']}_2.fastq.gz", "url": u2, "bytes": b2, "md5": m2},
                    ],
                }
            )
    return rows


def ensure_downloaded(samples: List[Dict[str, Any]]) -> None:
    LOCAL_FASTQ_DIR.mkdir(parents=True, exist_ok=True)
    for s in samples:
        for f in s["files"]:
            dest = LOCAL_FASTQ_DIR / f["name"]
            if dest.exists() and dest.stat().st_size == f["bytes"]:
                actual = md5_file(dest)
                if actual == f["md5"]:
                    print(f"  [LOCAL OK] {f['name']} ({f['bytes'] / 1e9:.2f} GB, MD5 verified)", flush=True)
                    continue
                print(f"  [MD5 MISMATCH] Re-downloading {f['name']} (got {actual}, want {f['md5']})", flush=True)
                dest.unlink()
            print(f"  [DOWNLOAD] {f['name']} ({f['bytes'] / 1e9:.2f} GB) <- {f['url']}", flush=True)
            subprocess.check_call(
                [
                    "curl.exe",
                    "-L",
                    "-C",
                    "-",
                    "--retry",
                    "8",
                    "--retry-delay",
                    "5",
                    "--fail",
                    "-o",
                    str(dest),
                    f["url"],
                ]
            )
            if dest.stat().st_size != f["bytes"]:
                raise RuntimeError(f"Size mismatch for {f['name']}: {dest.stat().st_size} != {f['bytes']}")
            actual = md5_file(dest)
            if actual != f["md5"]:
                raise RuntimeError(f"MD5 mismatch for {f['name']}: {actual} != {f['md5']}")
            print(f"  [VERIFIED] {f['name']} MD5={actual}", flush=True)


def ensure_uploaded(samples: List[Dict[str, Any]], subset: str) -> str:
    subprocess.check_call(["ssh", "gls", f"mkdir -p {REMOTE_FASTQ_DIR}"])
    for s in samples:
        for f in s["files"]:
            remote_f = f"{REMOTE_FASTQ_DIR}/{f['name']}"
            chk = subprocess.run(
                ["ssh", "gls", f"test -f {remote_f} && md5sum {remote_f} | awk '{{print $1}}'"],
                capture_output=True,
                text=True,
            )
            if chk.returncode == 0 and chk.stdout.strip() == f["md5"]:
                print(f"  [REMOTE OK] {remote_f} (MD5 verified)", flush=True)
                continue
            print(f"  [UPLOAD] {f['name']} -> gls:{remote_f}", flush=True)
            subprocess.check_call(["scp", str(LOCAL_FASTQ_DIR / f["name"]), f"gls:{remote_f}"])
            chk2 = subprocess.check_output(
                ["ssh", "gls", f"md5sum {remote_f} | awk '{{print $1}}'"], text=True
            ).strip()
            if chk2 != f["md5"]:
                raise RuntimeError(f"Remote MD5 mismatch for {remote_f}: {chk2} != {f['md5']}")

    local_sheet = OUT_ROOT / f"prjna682529_{subset}_sample_sheet.csv"
    with local_sheet.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample", "condition", "fastq_1", "fastq_2"])
        for s in samples:
            w.writerow(
                [
                    s["sample"],
                    s["condition"],
                    f"{REMOTE_FASTQ_DIR}/{s['files'][0]['name']}",
                    f"{REMOTE_FASTQ_DIR}/{s['files'][1]['name']}",
                ]
            )
    remote_sheet = f"{REMOTE_BASE}/sample_sheet_{subset}.csv"
    subprocess.check_call(["scp", str(local_sheet), f"gls:{remote_sheet}"])
    return remote_sheet


def wait_job(jm: JobManager, job_id: str, label: str) -> Dict[str, Any]:
    t0 = time.perf_counter()
    last = ""
    while True:
        st = jm.get_job(job_id)
        assert st is not None
        tag = f"{st.status}:{st.progress_pct}%:{st.current_step}"
        if tag != last:
            print(f"  [{label}] [{time.perf_counter() - t0:6.1f}s] {tag}", flush=True)
            last = tag
        if st.status in ("completed", "failed", "cancelled"):
            elapsed = round(time.perf_counter() - t0, 1)
            if st.status != "completed":
                print(jm.get_logs(job_id, tail_lines=40), flush=True)
                raise RuntimeError(f"{label} failed: {st.error}")
            return {
                "job_id": job_id,
                "elapsed_sec": elapsed,
                "local_work_dir": st.local_work_dir,
                "summary_metrics": st.summary_metrics,
            }
        time.sleep(5)


def main() -> None:
    ap = argparse.ArgumentParser(description="Run Brassica napus PRJNA682529 dual-engine M1 + linked M2 on gls.")
    ap.add_argument("--subset", choices=("pilot_6", "factorial_12"), default="pilot_6")
    ap.add_argument("--dry-run", action="store_true", help="Verify manifest & remote Darmor-bzh v10 files without downloading.")
    args = ap.parse_args()

    samples = load_manifest(args.subset)
    total_gb = sum(f["bytes"] for s in samples for f in s["files"]) / 1e9
    print(f"=== PRJNA682529 ({args.subset}): {len(samples)} distinct BioSamples, {total_gb:.2f} GB total ===", flush=True)
    for s in samples:
        sb = sum(f["bytes"] for f in s["files"]) / 1e9
        print(f"  {s['sample']:5s} | {s['condition']:6s} | {s['run']} | {s['biosample']} | {sb:.2f} GB")

    if args.dry_run:
        chk = subprocess.check_output(
            ["ssh", "gls", f"ls -lh {REMOTE_GENOME} {REMOTE_GFF} {REMOTE_HMM}"], text=True
        )
        print("\n=== Remote Darmor-bzh v10 + PF03106 Verified on gls ===")
        print(chk)
        return

    ensure_downloaded(samples)
    remote_sheet = ensure_uploaded(samples, args.subset)

    jm = JobManager(data_dir=OUT_ROOT / "jobs_store_prjna682529", profile_store=ProfileStore(get_app_data_dir()))
    ctrl, treat = ("T_0h", "T_24h")

    j_sal = jm.submit_job(
        JobConfig(
            job_name=f"SprintB_Bnap_PRJNA682529_{args.subset}_Salmon",
            plugin_id="plant-rnaseq",
            execution_mode="remote_ssh",
            input_type="fastq",
            server_profile_id="gls-lab",
            sample_sheet=remote_sheet,
            genome_fasta=REMOTE_GENOME,
            annotation_gff=REMOTE_GFF,
            aligner="salmon",
            de_method="deseq2",
            control_group=ctrl,
            treatment_group=treat,
            threads=8,
        )
    )
    res_sal = wait_job(jm, j_sal.job_id, "Bnap_Salmon_DESeq2")

    j_his = jm.submit_job(
        JobConfig(
            job_name=f"SprintB_Bnap_PRJNA682529_{args.subset}_HISAT2",
            plugin_id="plant-rnaseq",
            execution_mode="remote_ssh",
            input_type="fastq",
            server_profile_id="gls-lab",
            sample_sheet=remote_sheet,
            genome_fasta=REMOTE_GENOME,
            annotation_gff=REMOTE_GFF,
            aligner="hisat2_featurecounts",
            de_method="deseq2",
            control_group=ctrl,
            treatment_group=treat,
            threads=8,
        )
    )
    res_his = wait_job(jm, j_his.job_id, "Bnap_HISAT2_DESeq2")

    df_s = pd.read_csv(Path(res_sal["local_work_dir"]) / "results" / "deg_results.tsv", sep="\t")
    df_h = pd.read_csv(Path(res_his["local_work_dir"]) / "results" / "deg_results.tsv", sep="\t")
    m = df_s.merge(df_h, on="gene_id", suffixes=("_sal", "_his"))
    both_ok = m[(m["de_status_sal"] == "ok") & (m["de_status_his"] == "ok")]
    s_sig = set(df_s.loc[(df_s["padj"] < 0.05) & (df_s["log2FoldChange"].abs() >= 1.0), "gene_id"])
    h_sig = set(df_h.loc[(df_h["padj"] < 0.05) & (df_h["log2FoldChange"].abs() >= 1.0), "gene_id"])
    inter = s_sig & h_sig
    m_inter = m[m["gene_id"].isin(inter)]
    opp = m_inter[(m_inter["log2FoldChange_sal"] * m_inter["log2FoldChange_his"]) < 0]

    concordance = {
        "n_both_ok": int(len(both_ok)),
        "lfc_pearson_r": round(float(stats.pearsonr(both_ok["log2FoldChange_sal"], both_ok["log2FoldChange_his"]).statistic), 6),
        "lfc_spearman_rho": round(float(stats.spearmanr(both_ok["log2FoldChange_sal"], both_ok["log2FoldChange_his"]).statistic), 6),
        "salmon_degs": len(s_sig),
        "hisat2_degs": len(h_sig),
        "deg_intersection": len(inter),
        "deg_jaccard": round(len(inter) / max(1, len(s_sig | h_sig)), 4),
        "opposite_sign_degs": len(opp),
    }

    j_m2 = jm.submit_job(
        JobConfig(
            job_name=f"SprintB_Bnap_WRKY_Linked_{args.subset}",
            plugin_id="plant-gene-family",
            execution_mode="remote_ssh",
            input_type="fastq",
            server_profile_id="gls-lab",
            genome_fasta=REMOTE_GENOME,
            annotation_gff=REMOTE_GFF,
            hmm_profile=REMOTE_HMM,
            family_prefix="BnaWRKY",
            linked_rnaseq_job_id=j_sal.job_id,
            threads=8,
        )
    )
    res_m2 = wait_job(jm, j_m2.job_id, "Bnap_WRKY_Linked")

    audit = {
        "study": "PRJNA682529",
        "subset": args.subset,
        "total_fastq_gb": round(total_gb, 2),
        "salmon_m1": res_sal,
        "hisat2_m1": res_his,
        "cross_aligner_concordance": concordance,
        "linked_wrky_m2": res_m2,
    }
    out_p = OUT_ROOT / f"part3_brassica_prjna682529_{args.subset}_audit.json"
    out_p.write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n=== Saved {out_p} ===")
    print(json.dumps(concordance, indent=2))


if __name__ == "__main__":
    main()
