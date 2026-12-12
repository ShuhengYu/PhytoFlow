#!/usr/bin/env python3
"""Sprint B Part 3 — High-Speed Resumable, MD5-Verified Production Runner for Brassica napus PRJNA682529.

Executes the full symmetric standard paired-end allotetraploid Brassica napus (2n=4x=38, AACC)
NaHCO3 time-course transcriptome + WRKY gene family case study on `gls` using Darmor-bzh v10 (BnaOmics):
  - Default `--subset pilot_6`: 6 distinct BioSamples (T0-1..3 vs T24-1..3, 19.39 GB raw FASTQ.gz)
  - Optional `--subset factorial_12`: 12 distinct BioSamples (S0/S24 + T0/T24, 37.03 GB raw FASTQ.gz)

Features:
  1. Multi-stream (default 6 workers) HTTP/HTTPS resumable `curl.exe -C -` with automatic slow-socket
     reconnect (`--speed-limit 80000 --speed-time 15`) and strict byte-size + ENA MD5 verification.
  2. Overlapped background `scp` upload pool (2 workers) + remote `md5sum` verification on `gls`
     so download and upload run concurrently and restarts never re-transfer verified files.
  3. Local symmetric PE protocol audit across all 6 BioSamples (median length & poly(T)10%).
  4. Runs ALL FOUR hardened production jobs on `gls` against Gmove Darmor-bzh v10 (with `run_or_reuse`):
       - 3A: M1 Salmon + DESeq2 (T_24h vs T_0h)
       - 3B: M1 HISAT2 + featureCounts + DESeq2 (T_24h vs T_0h)
       - 3C: M1 Salmon + edgeR (T_24h vs T_0h)
       - 3D: M2 WRKY (PF03106) linked to 3A Salmon+DESeq2, with A- vs C-subgenome DEG breakdown.
"""

from __future__ import annotations

import argparse
import collections
import concurrent.futures
import csv
import gzip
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
from phytoflow import __version__
from phytoflow.core.de_table import read_de_table, significant, tested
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
        for chunk in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def ena_fastq_paths(run_acc: str) -> tuple[str, str]:
    """Exact ENA vol1 FASTQ relative paths for 6/7/8/9-digit SRR/ERR/DRR accessions."""
    prefix = run_acc[:6]
    if len(run_acc) <= 9:
        base = f"ftp.sra.ebi.ac.uk/vol1/fastq/{prefix}/{run_acc}"
    else:
        subdir = run_acc[9:].zfill(3)
        base = f"ftp.sra.ebi.ac.uk/vol1/fastq/{prefix}/{subdir}/{run_acc}"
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
            p1, p2 = ena_fastq_paths(r["run"])
            rows.append(
                {
                    "sample": r["sample"],
                    "condition": f"{r['line_code']}_{r['time_h']}h",
                    "run": r["run"],
                    "biosample": r["biosample"],
                    "pairs": int(r["pairs"]),
                    "files": [
                        {"mate": 1, "name": f"{r['sample']}_{r['run']}_1.fastq.gz", "ftp_path": p1, "bytes": b1, "md5": m1},
                        {"mate": 2, "name": f"{r['sample']}_{r['run']}_2.fastq.gz", "ftp_path": p2, "bytes": b2, "md5": m2},
                    ],
                }
            )
    return rows


def get_remote_md5s() -> Dict[str, str]:
    subprocess.check_call(["ssh", "gls", f"mkdir -p {REMOTE_FASTQ_DIR}"])
    out = subprocess.run(
        ["ssh", "gls", f"cd {REMOTE_FASTQ_DIR} && md5sum *.fastq.gz 2>/dev/null || true"],
        capture_output=True,
        text=True,
    ).stdout
    res: Dict[str, str] = {}
    for ln in out.splitlines():
        parts = ln.strip().split()
        if len(parts) == 2:
            res[parts[1]] = parts[0]
    return res


def download_one(f: Dict[str, Any]) -> Path:
    dest = LOCAL_FASTQ_DIR / f["name"]
    exp_bytes = f["bytes"]
    exp_md5 = f["md5"]
    if dest.exists() and dest.stat().st_size == exp_bytes:
        actual = md5_file(dest)
        if actual == exp_md5:
            print(f"  [LOCAL OK]  {f['name']} ({exp_bytes / 1e9:.2f} GB, MD5 verified)", flush=True)
            return dest
        print(f"  [MD5 FAIL]  {f['name']}: got {actual} != {exp_md5}; removing", flush=True)
        dest.unlink()
    elif dest.exists() and dest.stat().st_size > exp_bytes:
        dest.unlink()

    t0 = time.perf_counter()
    for attempt in range(1, 60):
        scheme = "http://" if (attempt % 5 != 0) else "https://"
        url = scheme + f["ftp_path"]
        cur_bytes = dest.stat().st_size if dest.exists() else 0
        if attempt == 1:
            print(
                f"  [DL START]  {f['name']} ({cur_bytes / 1e9:.2f}/{exp_bytes / 1e9:.2f} GB) via {scheme}",
                flush=True,
            )
        rc = subprocess.run(
            [
                "curl.exe",
                "-sS",
                "-L",
                "-C",
                "-",
                "--connect-timeout",
                "15",
                "--speed-limit",
                "80000",
                "--speed-time",
                "15",
                "--fail",
                "-o",
                str(dest),
                url,
            ]
        ).returncode
        if dest.exists() and dest.stat().st_size == exp_bytes:
            actual = md5_file(dest)
            if actual == exp_md5:
                dt = time.perf_counter() - t0
                print(
                    f"  [DL OK]     {f['name']} in {dt:.1f}s ({exp_bytes / 1e6 / max(dt, 0.1):.2f} MB/s, MD5={actual[:10]})",
                    flush=True,
                )
                return dest
            print(f"  [MD5 FAIL]  {f['name']}: got {actual} != {exp_md5}; restarting", flush=True)
            dest.unlink(missing_ok=True)
        elif dest.exists() and dest.stat().st_size > exp_bytes:
            dest.unlink(missing_ok=True)
        else:
            cur_mb = dest.stat().st_size / 1e6 if dest.exists() else 0.0
            if attempt in (1, 2, 5, 10, 20, 35, 50) or (attempt % 8 == 0):
                print(
                    f"  [DL RESUME] {f['name']} {cur_mb:.1f}/{exp_bytes / 1e6:.1f} MB (rc={rc}, att={attempt})",
                    flush=True,
                )
            time.sleep(2)
    raise RuntimeError(f"Failed to download & verify {f['name']} after 59 attempts")


def upload_one(f: Dict[str, Any], remote_md5s: Dict[str, str]) -> str:
    fname = f["name"]
    exp_md5 = f["md5"]
    remote_f = f"{REMOTE_FASTQ_DIR}/{fname}"
    if remote_md5s.get(fname) == exp_md5:
        print(f"  [REMOTE OK] {fname} (MD5 already verified on gls)", flush=True)
        return fname
    local_p = LOCAL_FASTQ_DIR / fname
    t0 = time.perf_counter()
    print(f"  [UP START]  {fname} ({f['bytes'] / 1e9:.2f} GB) -> gls", flush=True)
    for attempt in range(1, 5):
        rc = subprocess.run(
            ["scp", "-o", "ServerAliveInterval=30", "-o", "ServerAliveCountMax=6", str(local_p), f"gls:{remote_f}"]
        ).returncode
        if rc == 0:
            chk = subprocess.check_output(
                ["ssh", "gls", f"md5sum {remote_f} | awk '{{print $1}}'"], text=True
            ).strip()
            if chk == exp_md5:
                dt = time.perf_counter() - t0
                print(
                    f"  [UP OK]     {fname} in {dt:.1f}s ({f['bytes'] / 1e6 / max(dt, 0.1):.2f} MB/s, remote MD5={chk[:10]})",
                    flush=True,
                )
                return fname
            print(f"  [UP MD5!]   {fname}: remote {chk} != {exp_md5}; retrying ({attempt})", flush=True)
        else:
            print(f"  [UP RETRY]  {fname} scp rc={rc} (attempt={attempt})", flush=True)
            time.sleep(3)
    raise RuntimeError(f"Failed to upload & MD5-verify {fname} on gls")


def sync_all_fastqs_pipelined(samples: List[Dict[str, Any]], subset: str, dl_workers: int = 6) -> str:
    LOCAL_FASTQ_DIR.mkdir(parents=True, exist_ok=True)
    remote_md5s = get_remote_md5s()
    all_files = [f for s in samples for f in s["files"]]

    # Skip download if already verified remotely AND present locally (or only skip upload if remote ok)
    # Note: keep local copy if needed for PE audit, or skip download completely if remote MD5 already matches!
    need_sync = [f for f in all_files if remote_md5s.get(f["name"]) != f["md5"]]
    already_remote = len(all_files) - len(need_sync)
    print(
        f"=== Syncing {len(need_sync)}/{len(all_files)} FASTQ files ({already_remote} already MD5-verified on gls) ===",
        flush=True,
    )

    if need_sync:
        with concurrent.futures.ThreadPoolExecutor(max_workers=dl_workers) as dl_pool, \
             concurrent.futures.ThreadPoolExecutor(max_workers=2) as up_pool:
            dl_futs = {dl_pool.submit(download_one, f): f for f in need_sync}
            up_futs: List[concurrent.futures.Future] = []
            for fut in concurrent.futures.as_completed(dl_futs):
                f = dl_futs[fut]
                fut.result()  # raises immediately if download failed
                up_futs.append(up_pool.submit(upload_one, f, remote_md5s))
            for ufut in concurrent.futures.as_completed(up_futs):
                ufut.result()

    # Final full remote MD5 verification check
    final_md5s = get_remote_md5s()
    for f in all_files:
        if final_md5s.get(f["name"]) != f["md5"]:
            raise RuntimeError(f"Final remote MD5 check failed for {f['name']}: {final_md5s.get(f['name'])} != {f['md5']}")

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


def audit_pe_layout_local_or_remote(samples: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    report = []
    for s in samples:
        r1 = LOCAL_FASTQ_DIR / s["files"][0]["name"]
        r2 = LOCAL_FASTQ_DIR / s["files"][1]["name"]
        if not (r1.exists() and r2.exists()):
            continue
        entry: Dict[str, Any] = {"sample": s["sample"], "run": s["run"], "biosample": s["biosample"]}
        for label, p in (("r1", r1), ("r2", r2)):
            lens: List[int] = []
            poly_t = 0
            with gzip.open(p, "rt", encoding="ascii", errors="ignore") as fh:
                for _ in range(2000):
                    h = fh.readline()
                    if not h:
                        break
                    seq = fh.readline().strip()
                    fh.readline()
                    fh.readline()
                    if seq:
                        lens.append(len(seq))
                        if "TTTTTTTTTT" in seq:
                            poly_t += 1
            lens.sort()
            entry[f"{label}_median_len"] = lens[len(lens) // 2] if lens else 0
            entry[f"{label}_polyT10_pct"] = round(100.0 * poly_t / max(1, len(lens)), 2)
        report.append(entry)
        print(
            f"  [PE AUDIT] {s['sample']} ({s['run']}): R1={entry['r1_median_len']}bp ({entry['r1_polyT10_pct']}% T10) | "
            f"R2={entry['r2_median_len']}bp ({entry['r2_polyT10_pct']}% T10)",
            flush=True,
        )
    return report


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
            print(f"  [{label}] COMPLETED in {elapsed}s -> {st.summary_metrics}", flush=True)
            return {
                "job_id": job_id,
                "elapsed_sec": elapsed,
                "local_work_dir": st.local_work_dir,
                "summary_metrics": st.summary_metrics,
            }
        time.sleep(5)


def run_or_reuse(jm: JobManager, cfg: JobConfig, label: str) -> Dict[str, Any]:
    for existing in jm.list_jobs():
        if existing.config != cfg or existing.status != "completed":
            continue
        receipt = Path(existing.local_work_dir) / "results" / "reproducibility_bundle.json"
        if receipt.is_file() and json.loads(receipt.read_text(encoding="utf-8")).get("app_version") == __version__:
            print(f"  [{label}] REUSED completed job {existing.job_id} -> {existing.summary_metrics}", flush=True)
            return {
                "job_id": existing.job_id,
                "elapsed_sec": 0.0,
                "reused": True,
                "local_work_dir": existing.local_work_dir,
                "summary_metrics": existing.summary_metrics,
            }
    job = jm.submit_job(cfg)
    return wait_job(jm, job.job_id, label)


def compare_de(dir_a: Path, dir_b: Path, label_a: str, label_b: str) -> Dict[str, Any]:
    dfa = read_de_table(dir_a / "results" / "deg_results.tsv")
    dfb = read_de_table(dir_b / "results" / "deg_results.tsv")
    dfa["tested"] = tested(dfa)
    dfb["tested"] = tested(dfb)
    m = dfa.merge(dfb, on="gene_id", suffixes=("_a", "_b"), validate="one_to_one")
    both = m[m["tested_a"] & m["tested_b"]]
    sig_a = set(dfa.loc[significant(dfa, 1.0, 0.05), "gene_id"])
    sig_b = set(dfb.loc[significant(dfb, 1.0, 0.05), "gene_id"])
    inter = sig_a & sig_b
    m_int = m[m["gene_id"].isin(inter)]
    opp = m_int[(m_int["log2FoldChange_a"] * m_int["log2FoldChange_b"]) < 0]
    return {
        "pair": f"{label_a}_vs_{label_b}",
        "n_jointly_tested": int(len(both)),
        "lfc_pearson_r": round(float(stats.pearsonr(both["log2FoldChange_a"], both["log2FoldChange_b"]).statistic), 6) if len(both) > 2 else None,
        "lfc_spearman_rho": round(float(stats.spearmanr(both["log2FoldChange_a"], both["log2FoldChange_b"]).statistic), 6) if len(both) > 2 else None,
        f"{label_a}_degs": len(sig_a),
        f"{label_b}_degs": len(sig_b),
        "deg_intersection": len(inter),
        "deg_jaccard": round(len(inter) / max(1, len(sig_a | sig_b)), 4),
        "opposite_sign_degs": int(len(opp)),
    }


def subgenome_of_gene(gid: str) -> str:
    if gid.startswith("A"):
        return "A_subgenome"
    if gid.startswith("C"):
        return "C_subgenome"
    return "unanchored_scaffold"


def main() -> None:
    ap = argparse.ArgumentParser(description="Run Brassica napus PRJNA682529 dual-engine M1 + linked M2 on gls.")
    ap.add_argument("--subset", choices=("pilot_6", "factorial_12"), default="pilot_6")
    ap.add_argument("--dl-workers", type=int, default=6, help="Concurrent ENA HTTP download streams (default: 6).")
    ap.add_argument("--dry-run", action="store_true", help="Verify manifest, ENA URLs & remote Darmor-bzh v10 files.")
    args = ap.parse_args()

    samples = load_manifest(args.subset)
    total_gb = sum(f["bytes"] for s in samples for f in s["files"]) / 1e9
    print(f"=== PRJNA682529 ({args.subset}): {len(samples)} distinct BioSamples, {total_gb:.2f} GB total ===", flush=True)
    for s in samples:
        sb = sum(f["bytes"] for f in s["files"]) / 1e9
        print(f"  {s['sample']:5s} | {s['condition']:6s} | {s['run']} | {s['biosample']} | {sb:.2f} GB | {s['files'][0]['ftp_path']}")

    if args.dry_run:
        chk = subprocess.check_output(
            ["ssh", "gls", f"ls -lh {REMOTE_GENOME} {REMOTE_GFF} {REMOTE_HMM}"], text=True
        )
        print("\n=== Remote Darmor-bzh v10 + PF03106 Verified on gls ===")
        print(chk)
        return

    t_sync0 = time.perf_counter()
    remote_sheet = sync_all_fastqs_pipelined(samples, args.subset, dl_workers=args.dl_workers)
    sync_elapsed = round(time.perf_counter() - t_sync0, 1)
    print(f"\n=== Sync (Download + Upload + Dual MD5) finished in {sync_elapsed}s ===", flush=True)

    print("\n=== PE Protocol Symmetry Audit ===", flush=True)
    pe_audit = audit_pe_layout_local_or_remote(samples)

    jm = JobManager(data_dir=OUT_ROOT / "jobs_store_prjna682529", profile_store=ProfileStore(get_app_data_dir()))
    ctrl, treat = ("T_0h", "T_24h")

    print("\n=== Step 3A: Hardened Remote M1 — Salmon + DESeq2 (B. napus Darmor-bzh v10) ===", flush=True)
    res_sal = run_or_reuse(
        jm,
        JobConfig(
            job_name=f"SprintB_Bnap_PRJNA682529_{args.subset}_Salmon_DESeq2",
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
        ),
        "3A_Bnap_Salmon_DESeq2",
    )

    print("\n=== Step 3B: Hardened Remote M1 — HISAT2 + featureCounts + DESeq2 ===", flush=True)
    res_his = run_or_reuse(
        jm,
        JobConfig(
            job_name=f"SprintB_Bnap_PRJNA682529_{args.subset}_HISAT2_DESeq2",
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
        ),
        "3B_Bnap_HISAT2_DESeq2",
    )

    print("\n=== Step 3C: Hardened Remote M1 — Salmon + edgeR ===", flush=True)
    res_edg = run_or_reuse(
        jm,
        JobConfig(
            job_name=f"SprintB_Bnap_PRJNA682529_{args.subset}_Salmon_edgeR",
            plugin_id="plant-rnaseq",
            execution_mode="remote_ssh",
            input_type="fastq",
            server_profile_id="gls-lab",
            sample_sheet=remote_sheet,
            genome_fasta=REMOTE_GENOME,
            annotation_gff=REMOTE_GFF,
            aligner="salmon",
            de_method="edger",
            control_group=ctrl,
            treatment_group=treat,
            threads=8,
        ),
        "3C_Bnap_Salmon_edgeR",
    )

    conc_aligner = compare_de(Path(res_sal["local_work_dir"]), Path(res_his["local_work_dir"]), "salmon", "hisat2")
    conc_de = compare_de(Path(res_sal["local_work_dir"]), Path(res_edg["local_work_dir"]), "deseq2", "edger")

    sal_has_tpm = (Path(res_sal["local_work_dir"]) / "results" / "tpm_matrix.tsv").exists()
    his_has_tpm = (Path(res_his["local_work_dir"]) / "results" / "tpm_matrix.tsv").exists()

    print("\n=== Step 3D: Hardened Remote M2 — B. napus Darmor-bzh v10 WRKY Linked to 3A ===", flush=True)
    res_m2 = run_or_reuse(
        jm,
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
            linked_rnaseq_job_id=res_sal["job_id"],
            threads=8,
        ),
        "3D_Bnap_WRKY_Linked",
    )

    # Allotetraploid A vs C subgenome DEG & WRKY breakdown
    df_sal = pd.read_csv(Path(res_sal["local_work_dir"]) / "results" / "deg_results.tsv", sep="\t")
    df_m2 = pd.read_csv(Path(res_m2["local_work_dir"]) / "results" / "family_members.tsv", sep="\t")
    sig_sal = df_sal[df_sal["padj"].notna() & (df_sal["padj"] < 0.05) & (df_sal["log2FoldChange"].abs() >= 1.0)]
    genome_subg_up = collections.Counter(subgenome_of_gene(g) for g in sig_sal[sig_sal["log2FoldChange"] > 0]["gene_id"])
    genome_subg_dn = collections.Counter(subgenome_of_gene(g) for g in sig_sal[sig_sal["log2FoldChange"] < 0]["gene_id"])

    wrky_ids = set(df_m2["gene_id"])
    wrky_sig = sig_sal[sig_sal["gene_id"].isin(wrky_ids)]
    wrky_subg_up = collections.Counter(subgenome_of_gene(g) for g in wrky_sig[wrky_sig["log2FoldChange"] > 0]["gene_id"])
    wrky_subg_dn = collections.Counter(subgenome_of_gene(g) for g in wrky_sig[wrky_sig["log2FoldChange"] < 0]["gene_id"])
    wrky_subg_all = collections.Counter(subgenome_of_gene(g) for g in wrky_ids)

    de_status_counts = df_sal["de_status"].value_counts(dropna=False).to_dict() if "de_status" in df_sal.columns else {}

    audit = {
        "study": "PRJNA682529",
        "organism": "Brassica napus line 2205 (reference Darmor-bzh v10, BnaOmics Gmove, 2n=4x=38 AACC)",
        "subset": args.subset,
        "contrast": "T_24h (75 mmol/L NaHCO3) vs T_0h (baseline), 3v3 pooled biological replicates",
        "total_fastq_gb": round(total_gb, 2),
        "sync_elapsed_sec": sync_elapsed,
        "pe_protocol_audit": pe_audit,
        "m1_salmon_deseq2": {**res_sal, "has_tpm_matrix": sal_has_tpm, "de_status_counts": de_status_counts},
        "m1_hisat2_deseq2": {**res_his, "has_tpm_matrix": his_has_tpm},
        "m1_salmon_edger": res_edg,
        "concordance_salmon_vs_hisat2": conc_aligner,
        "concordance_deseq2_vs_edger": conc_de,
        "m2_bnap_wrky_linked": res_m2,
        "subgenome_breakdown": {
            "genome_wide_deg_up": dict(genome_subg_up),
            "genome_wide_deg_down": dict(genome_subg_dn),
            "wrky_total_members": dict(wrky_subg_all),
            "wrky_deg_up": dict(wrky_subg_up),
            "wrky_deg_down": dict(wrky_subg_dn),
        },
        "top_15_wrky_degs": (
            wrky_sig.sort_values("padj")
            .head(15)[["gene_id", "baseMean", "log2FoldChange", "padj", "de_status"]]
            .to_dict(orient="records")
        ),
    }
    out_p = OUT_ROOT / f"part3_brassica_prjna682529_{args.subset}_audit.json"
    out_p.write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n=== PRJNA682529 ({args.subset}) Complete! Saved {out_p} ===", flush=True)
    print("Salmon vs HISAT2:", json.dumps(conc_aligner), flush=True)
    print("DESeq2 vs edgeR:", json.dumps(conc_de), flush=True)
    print("Subgenome breakdown:", json.dumps(audit["subgenome_breakdown"]), flush=True)


if __name__ == "__main__":
    main()
