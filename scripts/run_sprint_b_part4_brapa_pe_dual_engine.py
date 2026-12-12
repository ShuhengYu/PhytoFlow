#!/usr/bin/env python3
"""Sprint B Part 4 — Real Symmetric Standard-PE Brassicaceae Dual-Engine M1 + Linked M2 Validation.

Dataset: PRJDB14827 (Brassica rapa BL3F3 non-vernalization early-flowering near-isogenic lines,
         14 days after sowing, Illumina NovaSeq 6000 150 bp symmetric paired-end, 1.05 GB total):
  - BL3F3_KK (Control, 3 distinct BioSamples): DRR420816 (SAMD00560954), DRR420817 (SAMD00560955), DRR420818 (SAMD00560956)
  - BL3F3_CC (Early-flowering allele, 3 distinct BioSamples): DRR420813 (SAMD00560951), DRR420814 (SAMD00560952), DRR420815 (SAMD00560953)
Reference Genome on gls: Brassica rapa Chiifu v4.1 (BRAD, A01-A10).

Executes through PhytoFlow's hardened v0.5 production JobManager & remote workers:
  4A. Remote M1 Salmon + DESeq2 (real PE FASTQs -> fastp -> Salmon -> DESeq2 + TPM)
  4B. Remote M1 HISAT2 + featureCounts + DESeq2 (real PE FASTQs -> fastp -> HISAT2 -> featureCounts -> DESeq2)
  4C. Remote M1 Salmon + edgeR (cross-DE-engine audit on real PE FASTQs)
  4D. Remote M2 WRKY Gene Family (PF03106 on B. rapa Chiifu v4.1) linked to 4A Salmon+DESeq2
"""

from __future__ import annotations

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

OUT_ROOT = ROOT / "case_studies" / "sprint_b_revalidation"
LOCAL_FASTQ_DIR = OUT_ROOT / "prjd14827_fastq"
LOCAL_FASTQ_DIR.mkdir(parents=True, exist_ok=True)

REMOTE_BASE = "/dm1/test/test_user/phytoflow_dev/case_study_PRJDB14827"
REMOTE_FASTQ_DIR = f"{REMOTE_BASE}/fastq"
REMOTE_GENOME = "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_rapa/Brapa_Chiifu_v4.1_BRAD/Brapa_chiifu_v41_genome20230413.fasta.gz"
REMOTE_GFF = "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_rapa/Brapa_Chiifu_v4.1_BRAD/Brapa_chiifu_v41_gene20230413.gff3.gz"
REMOTE_HMM = "/dm1/test/test_user/phytoflow_dev/case_study_PRJNA1222333/ref/PF03106.hmm"

SAMPLES: List[Dict[str, Any]] = [
    {
        "sample": "BL3F3_CC_1",
        "condition": "BL3F3_CC",
        "run": "DRR420813",
        "biosample": "SAMD00560951",
        "files": [
            ("DRR420813_1.fastq.gz", "ftp.sra.ebi.ac.uk/vol1/fastq/DRR420/DRR420813/DRR420813_1.fastq.gz", 89437855, "ae1a8bd0e4fcbafcaf0208bf6a79ea55"),
            ("DRR420813_2.fastq.gz", "ftp.sra.ebi.ac.uk/vol1/fastq/DRR420/DRR420813/DRR420813_2.fastq.gz", 89157315, "4e3aa2e64841ab99b6ba98ff46ba617b"),
        ],
    },
    {
        "sample": "BL3F3_CC_2",
        "condition": "BL3F3_CC",
        "run": "DRR420814",
        "biosample": "SAMD00560952",
        "files": [
            ("DRR420814_1.fastq.gz", "ftp.sra.ebi.ac.uk/vol1/fastq/DRR420/DRR420814/DRR420814_1.fastq.gz", 108465283, "d1cbff0ea00864fdc6279236024bc4bb"),
            ("DRR420814_2.fastq.gz", "ftp.sra.ebi.ac.uk/vol1/fastq/DRR420/DRR420814/DRR420814_2.fastq.gz", 108414517, "bdf728535d3d8b09311e45dd93a92463"),
        ],
    },
    {
        "sample": "BL3F3_CC_3",
        "condition": "BL3F3_CC",
        "run": "DRR420815",
        "biosample": "SAMD00560953",
        "files": [
            ("DRR420815_1.fastq.gz", "ftp.sra.ebi.ac.uk/vol1/fastq/DRR420/DRR420815/DRR420815_1.fastq.gz", 99644047, "d7a31b31be93093f64f70c0cbc21181e"),
            ("DRR420815_2.fastq.gz", "ftp.sra.ebi.ac.uk/vol1/fastq/DRR420/DRR420815/DRR420815_2.fastq.gz", 99690521, "73280d97f8802e7fbea28dabfeba13c2"),
        ],
    },
    {
        "sample": "BL3F3_KK_1",
        "condition": "BL3F3_KK",
        "run": "DRR420816",
        "biosample": "SAMD00560954",
        "files": [
            ("DRR420816_1.fastq.gz", "ftp.sra.ebi.ac.uk/vol1/fastq/DRR420/DRR420816/DRR420816_1.fastq.gz", 79313286, "5994fda839475245ab67590026022ea2"),
            ("DRR420816_2.fastq.gz", "ftp.sra.ebi.ac.uk/vol1/fastq/DRR420/DRR420816/DRR420816_2.fastq.gz", 79373792, "c85e495c7cd97953932006be7dd9a83b"),
        ],
    },
    {
        "sample": "BL3F3_KK_2",
        "condition": "BL3F3_KK",
        "run": "DRR420817",
        "biosample": "SAMD00560955",
        "files": [
            ("DRR420817_1.fastq.gz", "ftp.sra.ebi.ac.uk/vol1/fastq/DRR420/DRR420817/DRR420817_1.fastq.gz", 76616367, "b8df36f27ecc83f016476acd8a10d878"),
            ("DRR420817_2.fastq.gz", "ftp.sra.ebi.ac.uk/vol1/fastq/DRR420/DRR420817/DRR420817_2.fastq.gz", 76627131, "699ee190517b33ce9e81c860918d5384"),
        ],
    },
    {
        "sample": "BL3F3_KK_3",
        "condition": "BL3F3_KK",
        "run": "DRR420818",
        "biosample": "SAMD00560956",
        "files": [
            ("DRR420818_1.fastq.gz", "ftp.sra.ebi.ac.uk/vol1/fastq/DRR420/DRR420818/DRR420818_1.fastq.gz", 71307706, "13513c3a5d7741e7d733871310dc177c"),
            ("DRR420818_2.fastq.gz", "ftp.sra.ebi.ac.uk/vol1/fastq/DRR420/DRR420818/DRR420818_2.fastq.gz", 71096740, "169b333b97f635aef39992fca9e8a9b8"),
        ],
    },
]


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def download_one(item: tuple[str, str, int, str]) -> str:
    fname, ftp_path, expected_bytes, expected_md5 = item
    dest = LOCAL_FASTQ_DIR / fname
    if dest.exists() and dest.stat().st_size == expected_bytes:
        if md5_file(dest) == expected_md5:
            print(f"  [CACHE OK] {fname} ({expected_bytes / 1e6:.1f} MB, MD5 verified)", flush=True)
            return fname
        dest.unlink()

    t0 = time.perf_counter()
    for attempt in range(1, 16):
        scheme = "http://" if attempt <= 12 else "https://"
        url = scheme + ftp_path
        if attempt == 1:
            print(f"  [DL START] {fname} ({expected_bytes / 1e6:.1f} MB) via {scheme}", flush=True)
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
                "120000",
                "--speed-time",
                "12",
                "--fail",
                "-o",
                str(dest),
                url,
            ]
        ).returncode
        if dest.exists() and dest.stat().st_size == expected_bytes:
            actual_md5 = md5_file(dest)
            if actual_md5 == expected_md5:
                dt = time.perf_counter() - t0
                print(
                    f"  [DL OK]    {fname} in {dt:.1f}s ({expected_bytes / 1e6 / max(dt, 0.1):.2f} MB/s, MD5={actual_md5[:10]})",
                    flush=True,
                )
                return fname
            print(f"  [MD5 FAIL] {fname}: got {actual_md5} != {expected_md5}; retrying fresh", flush=True)
            dest.unlink(missing_ok=True)
        elif dest.exists() and dest.stat().st_size > expected_bytes:
            dest.unlink(missing_ok=True)
        else:
            cur_mb = dest.stat().st_size / 1e6 if dest.exists() else 0.0
            print(
                f"  [DL RESUME] {fname} at {cur_mb:.1f}/{expected_bytes / 1e6:.1f} MB (rc={rc}, attempt={attempt})",
                flush=True,
            )
    raise RuntimeError(f"Failed to download & verify {fname} (expected {expected_bytes} bytes, md5={expected_md5})")


def audit_local_pe_layout() -> List[Dict[str, Any]]:
    report = []
    for s in SAMPLES:
        r1 = LOCAL_FASTQ_DIR / s["files"][0][0]
        r2 = LOCAL_FASTQ_DIR / s["files"][1][0]
        stats_pair = {"sample": s["sample"], "run": s["run"], "biosample": s["biosample"]}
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
            stats_pair[f"{label}_median_len"] = lens[len(lens) // 2] if lens else 0
            stats_pair[f"{label}_polyT10_pct"] = round(100.0 * poly_t / max(1, len(lens)), 2)
        report.append(stats_pair)
        print(
            f"  [PE AUDIT] {s['sample']} ({s['run']}): R1={stats_pair['r1_median_len']}bp ({stats_pair['r1_polyT10_pct']}% T10) | "
            f"R2={stats_pair['r2_median_len']}bp ({stats_pair['r2_polyT10_pct']}% T10)",
            flush=True,
        )
    return report


def upload_to_gls() -> str:
    subprocess.check_call(["ssh", "gls", f"mkdir -p {REMOTE_FASTQ_DIR}"])
    all_files = [f for s in SAMPLES for f in s["files"]]
    # Check existing remote md5s in one SSH call
    existing_out = subprocess.run(
        ["ssh", "gls", f"cd {REMOTE_FASTQ_DIR} && md5sum *.fastq.gz 2>/dev/null || true"],
        capture_output=True,
        text=True,
    ).stdout
    remote_md5s: Dict[str, str] = {}
    for ln in existing_out.splitlines():
        parts = ln.strip().split()
        if len(parts) == 2:
            remote_md5s[parts[1]] = parts[0]

    to_upload = [f for f in all_files if remote_md5s.get(f[0]) != f[3]]
    if to_upload:
        t0 = time.perf_counter()
        local_paths = [str(LOCAL_FASTQ_DIR / f[0]) for f in to_upload]
        print(f"  [SCP UPLOAD] Uploading {len(local_paths)} FASTQ files to gls:{REMOTE_FASTQ_DIR}/ ...", flush=True)
        subprocess.check_call(["scp", *local_paths, f"gls:{REMOTE_FASTQ_DIR}/"])
        print(f"  [SCP DONE] Uploaded in {time.perf_counter() - t0:.1f}s", flush=True)
        # Verify remote md5sums
        verify_out = subprocess.check_output(
            ["ssh", "gls", f"cd {REMOTE_FASTQ_DIR} && md5sum *.fastq.gz"], text=True
        )
        remote_md5s = {ln.split()[1]: ln.split()[0] for ln in verify_out.splitlines() if len(ln.split()) == 2}
        for fname, _, _, exp_md5 in all_files:
            if remote_md5s.get(fname) != exp_md5:
                raise RuntimeError(f"Remote MD5 mismatch for {fname}: {remote_md5s.get(fname)} != {exp_md5}")
    else:
        print("  [REMOTE OK] All 12 FASTQ files already MD5-verified on gls.", flush=True)

    local_sheet = OUT_ROOT / "prjd14827_sample_sheet.csv"
    with local_sheet.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample", "condition", "fastq_1", "fastq_2"])
        for s in SAMPLES:
            w.writerow(
                [
                    s["sample"],
                    s["condition"],
                    f"{REMOTE_FASTQ_DIR}/{s['files'][0][0]}",
                    f"{REMOTE_FASTQ_DIR}/{s['files'][1][0]}",
                ]
            )
    remote_sheet = f"{REMOTE_BASE}/sample_sheet.csv"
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
            print(f"  [{label}] COMPLETED in {elapsed}s -> {st.summary_metrics}", flush=True)
            return {
                "job_id": job_id,
                "elapsed_sec": elapsed,
                "local_work_dir": st.local_work_dir,
                "summary_metrics": st.summary_metrics,
            }
        time.sleep(3)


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


def main() -> None:
    print("=== Step 1: Download & MD5-verify all 12 PRJDB14827 FASTQ files (1.05 GB total) ===", flush=True)
    all_items = [f for s in SAMPLES for f in s["files"]]
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        futs = [pool.submit(download_one, it) for it in all_items]
        for fut in futs:
            fut.result()

    print("\n=== Step 2: Local Symmetric PE Protocol Audit (all 6 BioSamples) ===", flush=True)
    pe_audit = audit_local_pe_layout()

    print("\n=== Step 3: Upload & Remote MD5-Verify on gls ===", flush=True)
    remote_sheet = upload_to_gls()

    jm = JobManager(data_dir=OUT_ROOT / "jobs_store_prjd14827", profile_store=ProfileStore(get_app_data_dir()))

    print("\n=== Step 4A: Hardened Remote M1 — Salmon + DESeq2 (B. rapa Chiifu v4.1) ===", flush=True)
    res_sal = run_or_reuse(
        jm,
        JobConfig(
            job_name="SprintB_Brapa_PRJDB14827_Salmon_DESeq2",
            plugin_id="plant-rnaseq",
            execution_mode="remote_ssh",
            input_type="fastq",
            server_profile_id="gls-lab",
            sample_sheet=remote_sheet,
            genome_fasta=REMOTE_GENOME,
            annotation_gff=REMOTE_GFF,
            aligner="salmon",
            de_method="deseq2",
            control_group="BL3F3_KK",
            treatment_group="BL3F3_CC",
            threads=8,
        ),
        "4A_Salmon_DESeq2",
    )

    print("\n=== Step 4B: Hardened Remote M1 — HISAT2 + featureCounts + DESeq2 ===", flush=True)
    res_his = run_or_reuse(
        jm,
        JobConfig(
            job_name="SprintB_Brapa_PRJDB14827_HISAT2_DESeq2",
            plugin_id="plant-rnaseq",
            execution_mode="remote_ssh",
            input_type="fastq",
            server_profile_id="gls-lab",
            sample_sheet=remote_sheet,
            genome_fasta=REMOTE_GENOME,
            annotation_gff=REMOTE_GFF,
            aligner="hisat2_featurecounts",
            de_method="deseq2",
            control_group="BL3F3_KK",
            treatment_group="BL3F3_CC",
            threads=8,
        ),
        "4B_HISAT2_DESeq2",
    )

    print("\n=== Step 4C: Hardened Remote M1 — Salmon + edgeR ===", flush=True)
    res_edg = run_or_reuse(
        jm,
        JobConfig(
            job_name="SprintB_Brapa_PRJDB14827_Salmon_edgeR",
            plugin_id="plant-rnaseq",
            execution_mode="remote_ssh",
            input_type="fastq",
            server_profile_id="gls-lab",
            sample_sheet=remote_sheet,
            genome_fasta=REMOTE_GENOME,
            annotation_gff=REMOTE_GFF,
            aligner="salmon",
            de_method="edger",
            control_group="BL3F3_KK",
            treatment_group="BL3F3_CC",
            threads=8,
        ),
        "4C_Salmon_edgeR",
    )

    conc_aligner = compare_de(Path(res_sal["local_work_dir"]), Path(res_his["local_work_dir"]), "salmon", "hisat2")
    conc_de = compare_de(Path(res_sal["local_work_dir"]), Path(res_edg["local_work_dir"]), "deseq2", "edger")

    # Verify honest TPM matrix present for Salmon & HISAT2
    sal_has_tpm = (Path(res_sal["local_work_dir"]) / "results" / "tpm_matrix.tsv").exists()
    his_has_tpm = (Path(res_his["local_work_dir"]) / "results" / "tpm_matrix.tsv").exists()

    print("\n=== Step 4D: Hardened Remote M2 — B. rapa Chiifu v4.1 WRKY Linked to 4A Salmon+DESeq2 ===", flush=True)
    res_m2 = run_or_reuse(
        jm,
        JobConfig(
            job_name="SprintB_Brapa_WRKY_Linked_PRJDB14827",
            plugin_id="plant-gene-family",
            execution_mode="remote_ssh",
            input_type="fastq",
            server_profile_id="gls-lab",
            genome_fasta=REMOTE_GENOME,
            annotation_gff=REMOTE_GFF,
            hmm_profile=REMOTE_HMM,
            family_prefix="BraWRKY",
            linked_rnaseq_job_id=res_sal["job_id"],
            threads=8,
        ),
        "4D_Brapa_WRKY_M2",
    )

    # Audit top DEGs from Salmon+DESeq2 (including flowering locus FT / FLC / SOC1 candidates)
    df_sal = pd.read_csv(Path(res_sal["local_work_dir"]) / "results" / "deg_results.tsv", sep="\t")
    top_degs = (
        df_sal[df_sal["padj"].notna() & (df_sal["padj"] < 0.05) & (df_sal["log2FoldChange"].abs() >= 1.0)]
        .sort_values("padj")
        .head(15)[["gene_id", "baseMean", "log2FoldChange", "padj", "de_status"]]
        .to_dict(orient="records")
    )

    audit = {
        "study": "PRJDB14827",
        "organism": "Brassica rapa (Chiifu v4.1 BRAD)",
        "contrast": "BL3F3_CC (early-flowering) vs BL3F3_KK (control), 3v3 distinct BioSamples",
        "total_fastq_mb": 1049.1,
        "pe_protocol_audit": pe_audit,
        "m1_salmon_deseq2": {**res_sal, "has_tpm_matrix": sal_has_tpm},
        "m1_hisat2_deseq2": {**res_his, "has_tpm_matrix": his_has_tpm},
        "m1_salmon_edger": res_edg,
        "concordance_salmon_vs_hisat2": conc_aligner,
        "concordance_deseq2_vs_edger": conc_de,
        "m2_brapa_wrky_linked": res_m2,
        "top_15_degs_salmon_deseq2": top_degs,
    }
    out_p = OUT_ROOT / "part4_brapa_prjd14827_dual_engine_audit.json"
    out_p.write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
    print("\n=== Sprint B Part 4 Complete! ===", flush=True)
    print("Salmon vs HISAT2:", json.dumps(conc_aligner), flush=True)
    print("DESeq2 vs edgeR:", json.dumps(conc_de), flush=True)
    print("Saved to:", out_p, flush=True)


if __name__ == "__main__":
    main()
