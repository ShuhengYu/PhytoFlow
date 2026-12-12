#!/usr/bin/env python3
"""Sprint B Part 1 — Real Server End-to-End Revalidation on gls (Arabidopsis PRJNA1222333 / GSE289280).

Executes through PhytoFlow's hardened v0.5 production JobManager & remote workers:
  1A. Negative Protocol-Guard Test: Real PRJNA1222333 PE FASTQs MUST halt before fastp with PROTOCOL_3PRIME_MISMATCH.
  1B. Author UMI Matrix Route (ALL 10 WT samples: 5x WT_25d vs 5x WT_45d + 3v3 sensitivity):
      - Downloads GSM8788316..GSM8788325 author UMI raw count tables from NCBI GEO with strict SHA-256 verification.
      - Runs Remote M1 Matrix DESeq2 (10-WT), Remote M1 Matrix edgeR (10-WT), and Remote M1 Matrix DESeq2 (6-WT).
      - Audits preserved DESeq2 NA statuses, honest cpm_matrix.tsv, full-universe GO BH, and DESeq2 vs edgeR concordance.
  1C. Hardened Remote M2 Gene Family Worker (Arabidopsis WRKY PF03106) linked to Author-UMI 10-WT DESeq2:
      - Audits project_id / gene_id / official_symbol separation, canonical cis-site dedup, and fixed NG86 Ka/Ks.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import sys
import time
import urllib.request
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

OUT_ROOT = ROOT / "case_studies" / "sprint_b_revalidation"
OUT_ROOT.mkdir(parents=True, exist_ok=True)
GEO_META_TSV = ROOT / "docs" / "review_v0.4.0" / "geo_WT_count_metadata.tsv"
REMOTE_PRJNA_DIR = "/dm1/test/test_user/phytoflow_dev/case_study_PRJNA1222333"
REMOTE_REF = f"{REMOTE_PRJNA_DIR}/ref"

MARKERS = {
    "AT5G45890": "SAG12",
    "AT5G39610": "ORE1 / ANAC092",
    "AT1G69490": "NAP / ANAC029",
    "AT4G23810": "WRKY53",
    "AT1G62300": "WRKY6",
    "AT5G13080": "WRKY75",
    "AT1G67090": "RBCS1A",
    "AT1G29930": "CAB1",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def wait_job(jm: JobManager, job_id: str, label: str, expect_fail: bool = False) -> Dict[str, Any]:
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
            if expect_fail:
                if st.status != "failed":
                    raise RuntimeError(f"Expected {label} to fail, got status={st.status}")
                print(f"  [{label}] BLOCKED AS EXPECTED in {elapsed}s -> {st.error[:180]}", flush=True)
                return {"job_id": job_id, "status": st.status, "elapsed_sec": elapsed, "error": st.error}
            if st.status != "completed":
                print(jm.get_logs(job_id, tail_lines=40), flush=True)
                raise RuntimeError(f"{label} failed: {st.error}")
            print(f"  [{label}] COMPLETED in {elapsed}s -> {st.summary_metrics}", flush=True)
            return {
                "job_id": job_id,
                "status": st.status,
                "elapsed_sec": elapsed,
                "local_work_dir": st.local_work_dir,
                "summary_metrics": st.summary_metrics,
                "outputs": st.outputs,
            }
        time.sleep(2.0)


def download_and_verify_author_umi_counts() -> Dict[str, Any]:
    print("=== Step 1B-0: Downloading & SHA-256 verifying all 10 GEO author UMI count files ===", flush=True)
    raw_dir = OUT_ROOT / "geo_author_umi_raw"
    raw_dir.mkdir(parents=True, exist_ok=True)

    rows = list(csv.DictReader(GEO_META_TSV.open("r", encoding="utf-8"), delimiter="\t"))
    assert len(rows) == 10, f"Expected 10 WT rows in {GEO_META_TSV}, got {len(rows)}"

    series_map: Dict[str, pd.Series] = {}
    verified = []
    for r in rows:
        sname = r["sample"]
        url = r["author_counts_url"]
        exp_sha = r["counts_gz_sha256"]
        dest = raw_dir / f"{r['gsm']}_{sname}.txt.gz"
        if not dest.exists() or sha256_file(dest) != exp_sha:
            print(f"  Downloading {sname} ({r['gsm']})...", flush=True)
            urllib.request.urlretrieve(url, dest)
        got_sha = sha256_file(dest)
        if got_sha != exp_sha:
            raise RuntimeError(f"SHA-256 mismatch for {sname}: expected {exp_sha}, got {got_sha}")
        with gzip.open(dest, "rt", encoding="utf-8") as fh:
            df_s = pd.read_csv(fh, sep="\t", header=None, names=["gene_id", sname])
            # Drop header row if present
            if not str(df_s.iloc[0, 1]).isdigit():
                df_s = df_s.iloc[1:].copy()
            df_s[sname] = df_s[sname].astype(int)
        series_map[sname] = df_s.set_index("gene_id")[sname]
        verified.append({"sample": sname, "gsm": r["gsm"], "sha256_ok": True, "sum": int(series_map[sname].sum())})

    # Merge preserving exact gene order
    merged = pd.DataFrame(series_map)
    merged.index.name = "gene_id"
    merged = merged.reset_index()

    counts_10 = OUT_ROOT / "prjna1222333_author_umi_10wt_counts.tsv"
    merged.to_csv(counts_10, sep="\t", index=False)

    ss_10 = OUT_ROOT / "sample_sheet_10wt.csv"
    with ss_10.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("sample,condition\n")
        for r in rows:
            cond = "WT_25d" if r["time"] == "25d" else "WT_45d"
            fh.write(f"{r['sample']},{cond}\n")

    # 3+3 subset matching original six runs for explicit sensitivity comparison
    orig_six = [r for r in rows if r["in_original_six"] == "1"]
    ss_6 = OUT_ROOT / "sample_sheet_6wt.csv"
    with ss_6.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("sample,condition\n")
        for r in orig_six:
            cond = "WT_25d" if r["time"] == "25d" else "WT_45d"
            fh.write(f"{r['sample']},{cond}\n")
    counts_6 = OUT_ROOT / "prjna1222333_author_umi_6wt_counts.tsv"
    merged[["gene_id"] + [r["sample"] for r in orig_six]].to_csv(counts_6, sep="\t", index=False)

    print(f"  Verified 10/10 GEO author UMI tables: {len(merged)} genes x 10 samples.", flush=True)
    return {
        "counts_10": str(counts_10),
        "ss_10": str(ss_10),
        "counts_6": str(counts_6),
        "ss_6": str(ss_6),
        "n_genes": int(len(merged)),
        "verified_samples": verified,
    }


def main() -> None:
    jm = JobManager(data_dir=OUT_ROOT / "jobs_store", profile_store=ProfileStore(get_app_data_dir()))
    report: Dict[str, Any] = {}

    # ------------------------------------------------------------------
    # 1A: Negative Control — Real PRJNA1222333 PE FASTQs MUST be blocked
    # ------------------------------------------------------------------
    print("\n=== Step 1A: Testing 3'-UMI Protocol Guard on Real PRJNA1222333 PE FASTQs on gls ===", flush=True)
    job_guard = jm.submit_job(
        JobConfig(
            job_name="SprintB_PRJNA1222333_PE_Guard_NegativeTest",
            plugin_id="plant-rnaseq",
            execution_mode="remote_ssh",
            input_type="fastq",
            server_profile_id="gls-lab",
            fastq_dir=f"{REMOTE_PRJNA_DIR}/fastq",
            genome_fasta=f"{REMOTE_REF}/TAIR10.1.fna.gz",
            annotation_gff=f"{REMOTE_REF}/TAIR10.1.gff.gz",
            sample_sheet=f"{REMOTE_PRJNA_DIR}/sample_sheet.csv",
            aligner="salmon",
            de_method="deseq2",
            control_group="Control",
            treatment_group="Treatment",
            threads=4,
            upload_local_inputs=False,
        )
    )
    res_guard = wait_job(jm, job_guard.job_id, "PE_Guard", expect_fail=True)
    assert "PROTOCOL_3PRIME_MISMATCH" in res_guard["error"], f"Unexpected error: {res_guard['error']}"
    report["part_1a_protocol_guard"] = res_guard

    # ------------------------------------------------------------------
    # 1B: Author UMI Matrix Route — 10-WT DESeq2, 10-WT edgeR, 6-WT DESeq2
    # ------------------------------------------------------------------
    umi = download_and_verify_author_umi_counts()
    report["part_1b_author_umi_inputs"] = umi

    print("\n=== Step 1B-1: Submitting Remote Matrix M1 DESeq2 (10 WT: 5x25d vs 5x45d) ===", flush=True)
    j_dsq10 = jm.submit_job(
        JobConfig(
            job_name="SprintB_GSE289280_AuthorUMI_10WT_DESeq2",
            plugin_id="plant-rnaseq",
            execution_mode="remote_ssh",
            input_type="matrix",
            server_profile_id="gls-lab",
            counts_matrix=umi["counts_10"],
            sample_sheet=umi["ss_10"],
            annotation_table=f"{REMOTE_REF}/arabidopsis_tair10_go.tsv",
            de_method="deseq2",
            control_group="WT_25d",
            treatment_group="WT_45d",
            log2fc_threshold=1.0,
            padj_threshold=0.05,
            threads=4,
            upload_local_inputs=True,
        )
    )
    res_dsq10 = wait_job(jm, j_dsq10.job_id, "UMI_10WT_DESeq2")

    print("\n=== Step 1B-2: Submitting Remote Matrix M1 edgeR (10 WT: 5x25d vs 5x45d) ===", flush=True)
    j_edg10 = jm.submit_job(
        JobConfig(
            job_name="SprintB_GSE289280_AuthorUMI_10WT_edgeR",
            plugin_id="plant-rnaseq",
            execution_mode="remote_ssh",
            input_type="matrix",
            server_profile_id="gls-lab",
            counts_matrix=umi["counts_10"],
            sample_sheet=umi["ss_10"],
            annotation_table=f"{REMOTE_REF}/arabidopsis_tair10_go.tsv",
            de_method="edger",
            control_group="WT_25d",
            treatment_group="WT_45d",
            log2fc_threshold=1.0,
            padj_threshold=0.05,
            threads=4,
            upload_local_inputs=True,
        )
    )
    res_edg10 = wait_job(jm, j_edg10.job_id, "UMI_10WT_edgeR")

    print("\n=== Step 1B-3: Submitting Remote Matrix M1 DESeq2 (6 WT sensitivity: 3v3) ===", flush=True)
    j_dsq6 = jm.submit_job(
        JobConfig(
            job_name="SprintB_GSE289280_AuthorUMI_6WT_DESeq2",
            plugin_id="plant-rnaseq",
            execution_mode="remote_ssh",
            input_type="matrix",
            server_profile_id="gls-lab",
            counts_matrix=umi["counts_6"],
            sample_sheet=umi["ss_6"],
            annotation_table=f"{REMOTE_REF}/arabidopsis_tair10_go.tsv",
            de_method="deseq2",
            control_group="WT_25d",
            treatment_group="WT_45d",
            log2fc_threshold=1.0,
            padj_threshold=0.05,
            threads=4,
            upload_local_inputs=True,
        )
    )
    res_dsq6 = wait_job(jm, j_dsq6.job_id, "UMI_6WT_DESeq2")

    # Audit DESeq2 vs edgeR concordance & full-universe GO BH & markers
    d10 = pd.read_csv(Path(res_dsq10["local_work_dir"]) / "results" / "deg_results.tsv", sep="\t").set_index("gene_id")
    e10 = pd.read_csv(Path(res_edg10["local_work_dir"]) / "results" / "deg_results.tsv", sep="\t").set_index("gene_id")
    d6 = pd.read_csv(Path(res_dsq6["local_work_dir"]) / "results" / "deg_results.tsv", sep="\t").set_index("gene_id")
    go10 = pd.read_csv(Path(res_dsq10["local_work_dir"]) / "results" / "enrichment_results.tsv", sep="\t")
    goe10 = pd.read_csv(Path(res_edg10["local_work_dir"]) / "results" / "enrichment_results.tsv", sep="\t")

    common = d10.index.intersection(e10.index)
    valid = d10.loc[common, "log2FoldChange"].notna() & e10.loc[common, "log2FoldChange"].notna()
    c_val = common[valid]
    r_lfc, _ = stats.pearsonr(d10.loc[c_val, "log2FoldChange"], e10.loc[c_val, "log2FoldChange"])
    rho_lfc, _ = stats.spearmanr(d10.loc[c_val, "log2FoldChange"], e10.loc[c_val, "log2FoldChange"])

    sig_d10 = set(d10.index[d10["padj"].notna() & (d10["padj"] < 0.05) & (d10["log2FoldChange"].abs() >= 1.0)])
    sig_e10 = set(e10.index[e10["padj"].notna() & (e10["padj"] < 0.05) & (e10["log2FoldChange"].abs() >= 1.0)])
    sig_d6 = set(d6.index[d6["padj"].notna() & (d6["padj"] < 0.05) & (d6["log2FoldChange"].abs() >= 1.0)])
    inter_de = sig_d10 & sig_e10
    opp_de = [g for g in inter_de if np.sign(d10.loc[g, "log2FoldChange"]) != np.sign(e10.loc[g, "log2FoldChange"])]

    marker_table = {}
    for gid, sym in MARKERS.items():
        if gid in d10.index:
            r = d10.loc[gid]
            marker_table[gid] = {
                "symbol": sym,
                "deseq2_10wt_lfc": None if pd.isna(r["log2FoldChange"]) else float(r["log2FoldChange"]),
                "deseq2_10wt_padj": None if pd.isna(r["padj"]) else float(r["padj"]),
                "edger_10wt_lfc": None if pd.isna(e10.loc[gid, "log2FoldChange"]) else float(e10.loc[gid, "log2FoldChange"]),
                "edger_10wt_padj": None if pd.isna(e10.loc[gid, "padj"]) else float(e10.loc[gid, "padj"]),
            }

    report["part_1b_author_umi_results"] = {
        "deseq2_10wt": {
            **res_dsq10,
            "cpm_exists": (Path(res_dsq10["local_work_dir"]) / "results" / "cpm_matrix.tsv").exists(),
            "tpm_exists": (Path(res_dsq10["local_work_dir"]) / "results" / "tpm_matrix.tsv").exists(),
            "de_status_counts": d10["de_status"].value_counts(dropna=False).to_dict(),
            "n_deg": len(sig_d10),
            "go_eligible_terms_tested": int(go10["eligible_terms_tested"].iloc[0]) if len(go10) else 0,
            "go_hit_terms": int(len(go10)),
            "go_fdr_lt_05": int((go10["padj"] < 0.05).sum()) if len(go10) else 0,
        },
        "edger_10wt": {
            **res_edg10,
            "de_status_counts": e10["de_status"].value_counts(dropna=False).to_dict(),
            "n_deg": len(sig_e10),
            "go_eligible_terms_tested": int(goe10["eligible_terms_tested"].iloc[0]) if len(goe10) else 0,
            "go_fdr_lt_05": int((goe10["padj"] < 0.05).sum()) if len(goe10) else 0,
        },
        "deseq2_6wt_sensitivity": {
            **res_dsq6,
            "n_deg": len(sig_d6),
            "jaccard_vs_10wt": round(len(sig_d6 & sig_d10) / max(1, len(sig_d6 | sig_d10)), 4),
            "overlap_vs_10wt": len(sig_d6 & sig_d10),
        },
        "deseq2_vs_edger_10wt": {
            "n_tested_both": int(len(c_val)),
            "lfc_pearson_r": round(float(r_lfc), 6),
            "lfc_spearman_rho": round(float(rho_lfc), 6),
            "deg_intersection": len(inter_de),
            "deg_jaccard": round(len(inter_de) / max(1, len(sig_d10 | sig_e10)), 4),
            "opposite_sign_degs": opp_de,
        },
        "canonical_markers": marker_table,
    }

    # ------------------------------------------------------------------
    # 1C: Hardened M2 WRKY linked to Author-UMI 10-WT DESeq2 (cpm_matrix.tsv!)
    # ------------------------------------------------------------------
    print("\n=== Step 1C: Submitting Hardened Remote M2 Arabidopsis WRKY (PF03106) linked to Author-UMI 10-WT ===", flush=True)
    j_wrky = jm.submit_job(
        JobConfig(
            job_name="SprintB_Arabidopsis_WRKY_Linked_AuthorUMI_10WT",
            plugin_id="plant-gene-family",
            execution_mode="remote_ssh",
            input_type="fastq",
            server_profile_id="gls-lab",
            genome_fasta=f"{REMOTE_REF}/TAIR10.1.fna.gz",
            annotation_gff=f"{REMOTE_REF}/TAIR10.1.gff.gz",
            hmm_profile=f"{REMOTE_REF}/PF03106.hmm",
            family_prefix="AtWRKY",
            evalue=1e-5,
            promoter_bp=2000,
            tree_method="fasttree",
            offline_cis_scan=True,
            threads=4,
            upload_local_inputs=False,
            linked_rnaseq_job_id=j_dsq10.job_id,
        )
    )
    res_wrky = wait_job(jm, j_wrky.job_id, "WRKY_Linked_10WT")
    w_res = Path(res_wrky["local_work_dir"]) / "results"
    mem_df = pd.read_csv(w_res / "family_members.tsv", sep="\t")
    cis_raw = pd.read_csv(w_res / "cis_elements_hits.tsv", sep="\t")
    cis_canon = pd.read_csv(w_res / "cis_elements_canonical_sites.tsv", sep="\t")
    kaks_df = pd.read_csv(w_res / "kaks_pairs.tsv", sep="\t")

    at5g13080_row = mem_df[mem_df["gene_id"] == "AT5G13080"].to_dict(orient="records")
    report["part_1c_wrky_linked_10wt"] = {
        **res_wrky,
        "members": int(len(mem_df)),
        "columns": mem_df.columns.tolist(),
        "AT5G13080_record": at5g13080_row[0] if at5g13080_row else None,
        "cis_raw_rows": int(len(cis_raw)),
        "cis_canonical_rows": int(len(cis_canon)),
        "cis_meja_raw": int(cis_raw["element"].isin(["CGTCA-motif", "TGACG-motif"]).sum()),
        "cis_meja_canonical": int((cis_canon["canonical_motif"] == "MeJA_CGTCA_TGACG").sum()),
        "kaks_total_pairs": int(len(kaks_df)),
        "kaks_status_counts": kaks_df["status"].value_counts(dropna=False).to_dict() if "status" in kaks_df.columns else {},
        "kaks_has_purifying_label": bool(kaks_df["ratio_note"].astype(str).str.contains("Purifying|Positive", case=False).any()) if "ratio_note" in kaks_df.columns else False,
    }

    out_json = OUT_ROOT / "part1_arabidopsis_audit.json"
    out_json.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n=== Sprint B Part 1 Complete! Audit written to {out_json} ===", flush=True)


if __name__ == "__main__":
    main()
