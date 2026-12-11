#!/usr/bin/env python3
"""Run & benchmark PhytoFlow on the real public Arabidopsis thaliana Case Study (PRJNA1222333) on gls.

Runs BOTH upstream engines via PhytoFlow's Remote SSH JobManager:
  1) Engine A: fastp -> Salmon -> R DESeq2 -> TAIR10 GO Enrichment -> SVG/PNG & HTML Report
  2) Engine B: fastp -> HISAT2 | samtools sort -> featureCounts -> R DESeq2 -> TAIR10 GO Enrichment -> Report

Then computes cross-engine benchmark metrics (runtime, log2-TPM Pearson/Spearman correlation,
DEG overlap/Jaccard index, and canonical leaf-senescence marker gene validation).
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Dict

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from phytoflow.core.job_manager import JobManager
from phytoflow.core.models import JobConfig

REMOTE_ROOT = "/dm1/test/test_user/phytoflow_dev/case_study_PRJNA1222333"

# Canonical published Arabidopsis leaf senescence & photosynthesis marker genes
MARKERS = {
    "AT5G45890": ("SAG12", "Senescence-associated cysteine protease (classic UP marker)"),
    "AT5G39610": ("ORE1 / ANAC092", "NAC master senescence TF (classic UP marker)"),
    "AT1G69490": ("NAP / ANAC029", "ABA-induced leaf senescence NAC TF (classic UP marker)"),
    "AT4G23810": ("WRKY53", "Senescence regulatory WRKY TF (classic UP marker)"),
    "AT1G62300": ("WRKY6", "Senescence & stress WRKY TF (classic UP marker)"),
    "AT5G13080": ("WRKY75", "SA/ABA leaf senescence WRKY TF (classic UP marker)"),
    "AT1G67090": ("RBCS1A", "Rubisco small subunit 1A (classic DOWN photosynthesis marker)"),
    "AT1G29930": ("CAB1 / LHCB1.3", "Light-harvesting chlorophyll a/b-binding protein (classic DOWN marker)"),
}


def wait_for_job(jm: JobManager, job_id: str, aligner: str, t0: float) -> Dict[str, object]:
    last_step = ""
    while True:
        st = jm.get_job(job_id)
        assert st is not None
        tag = f"{st.status}:{st.progress_pct}%:{st.current_step}"
        if tag != last_step:
            print(f"  [{time.perf_counter()-t0:6.1f}s] {tag}", flush=True)
            last_step = tag
        if st.status in ("completed", "failed", "cancelled"):
            elapsed = round(time.perf_counter() - t0, 1)
            if st.status != "completed":
                print(f"ERROR ({aligner}): {st.error}", flush=True)
                print(jm.get_logs(job_id, tail_lines=60), flush=True)
                raise RuntimeError(f"Engine {aligner} failed: {st.error}")
            print(f"  DONE {aligner} in {elapsed}s -> {st.summary_metrics}", flush=True)
            return {
                "job_id": job_id,
                "aligner": aligner,
                "elapsed_sec": elapsed,
                "metrics": st.summary_metrics,
                "results_dir": str(Path(st.local_work_dir) / "results"),
                "report_html": st.report_html,
            }
        time.sleep(5.0)


def run_engine(jm: JobManager, aligner: str, threads: int = 8, reattach_id: str = "") -> Dict[str, object]:
    t0 = time.perf_counter()
    if reattach_id:
        existing = jm.get_job(reattach_id)
        if existing and existing.status == "completed":
            print(f"\n=== Reusing completed {aligner} job: {reattach_id} ===", flush=True)
            return {
                "job_id": reattach_id,
                "aligner": aligner,
                "elapsed_sec": 0.0,
                "metrics": existing.summary_metrics,
                "results_dir": str(Path(existing.local_work_dir) / "results"),
                "report_html": existing.report_html,
            }
        print(f"\n=== Re-attaching to detached {aligner} job: {reattach_id} ===", flush=True)
        jm.reattach_remote_job(reattach_id)
        return wait_for_job(jm, reattach_id, aligner, t0)

    job = jm.submit_job(
        JobConfig(
            job_name=f"PRJNA1222333_Arabidopsis_Senescence_{aligner}",
            execution_mode="remote_ssh",
            input_type="fastq",
            server_profile_id="gls-lab",
            fastq_dir=f"{REMOTE_ROOT}/fastq",
            genome_fasta=f"{REMOTE_ROOT}/ref/TAIR10.1.fna.gz",
            annotation_gff=f"{REMOTE_ROOT}/ref/TAIR10.1.gff.gz",
            sample_sheet=f"{REMOTE_ROOT}/sample_sheet.csv",
            annotation_table=f"{REMOTE_ROOT}/ref/arabidopsis_tair10_go.tsv",
            aligner=aligner,  # type: ignore[arg-type]
            de_method="deseq2",
            control_group="Control",
            treatment_group="Treatment",
            log2fc_threshold=1.0,
            padj_threshold=0.05,
            threads=threads,
            auto_clean_gff=True,
            upload_local_inputs=False,
            resume=True,
        )
    )
    print(f"\n=== Submitted {aligner} job: {job.job_id} ===", flush=True)
    return wait_for_job(jm, job.job_id, aligner, t0)


def compare_engines(sal_info: Dict[str, object], his_info: Dict[str, object]) -> Dict[str, object]:
    sal_dir = Path(str(sal_info["results_dir"]))
    his_dir = Path(str(his_info["results_dir"]))

    sal_tpm = pd.read_csv(sal_dir / "tpm_matrix.tsv", sep="\t").set_index("gene_id")
    his_tpm = pd.read_csv(his_dir / "tpm_matrix.tsv", sep="\t").set_index("gene_id")
    common_genes = sorted(set(sal_tpm.index) & set(his_tpm.index))
    samples = [c for c in sal_tpm.columns if c in his_tpm.columns]

    per_sample_r = {}
    per_sample_rho = {}
    for s in samples:
        x = np.log2(sal_tpm.loc[common_genes, s].astype(float) + 1.0)
        y = np.log2(his_tpm.loc[common_genes, s].astype(float) + 1.0)
        per_sample_r[s] = round(float(stats.pearsonr(x, y)[0]), 4)
        per_sample_rho[s] = round(float(stats.spearmanr(x, y)[0]), 4)

    sal_deg = pd.read_csv(sal_dir / "deg_results.tsv", sep="\t").set_index("gene_id")
    his_deg = pd.read_csv(his_dir / "deg_results.tsv", sep="\t").set_index("gene_id")

    sal_sig = set(sal_deg[(sal_deg["padj"] < 0.05) & (sal_deg["log2FoldChange"].abs() >= 1.0)].index)
    his_sig = set(his_deg[(his_deg["padj"] < 0.05) & (his_deg["log2FoldChange"].abs() >= 1.0)].index)
    overlap = sal_sig & his_sig
    union = sal_sig | his_sig

    common_deg_idx = sorted(set(sal_deg.index) & set(his_deg.index))
    lfc_r = round(
        float(
            stats.pearsonr(
                sal_deg.loc[common_deg_idx, "log2FoldChange"].fillna(0.0),
                his_deg.loc[common_deg_idx, "log2FoldChange"].fillna(0.0),
            )[0]
        ),
        4,
    )

    marker_table = []
    for gid, (sym, desc) in MARKERS.items():
        row = {"gene_id": gid, "symbol": sym, "description": desc}
        for tag, df in [("salmon", sal_deg), ("hisat2", his_deg)]:
            if gid in df.index:
                row[f"{tag}_log2fc"] = round(float(df.loc[gid, "log2FoldChange"]), 3)
                row[f"{tag}_padj"] = float(df.loc[gid, "padj"])
            else:
                row[f"{tag}_log2fc"] = None
                row[f"{tag}_padj"] = None
        marker_table.append(row)

    sal_enr = pd.read_csv(sal_dir / "enrichment_results.tsv", sep="\t").head(10)
    his_enr = pd.read_csv(his_dir / "enrichment_results.tsv", sep="\t").head(10)

    return {
        "bioproject": "PRJNA1222333",
        "species": "Arabidopsis thaliana (TAIR10.1 / GCF_000001735.4)",
        "comparison": "WT_45d (Senescence, n=3) vs WT_25d (Control, n=3)",
        "salmon": sal_info,
        "hisat2_featurecounts": his_info,
        "consistency": {
            "common_genes": len(common_genes),
            "log2_tpm_pearson_per_sample": per_sample_r,
            "log2_tpm_spearman_per_sample": per_sample_rho,
            "mean_log2_tpm_pearson": round(float(np.mean(list(per_sample_r.values()))), 4),
            "log2fc_pearson_r": lfc_r,
            "salmon_degs": len(sal_sig),
            "hisat2_degs": len(his_sig),
            "shared_degs": len(overlap),
            "deg_jaccard": round(len(overlap) / max(1, len(union)), 4),
            "deg_overlap_pct_of_smaller": round(len(overlap) / max(1, min(len(sal_sig), len(his_sig))) * 100.0, 2),
        },
        "marker_genes": marker_table,
        "top_go_salmon": sal_enr[["ontology", "term_id", "term_name", "count", "rich_factor", "padj"]].to_dict(orient="records"),
        "top_go_hisat2": his_enr[["ontology", "term_id", "term_name", "count", "rich_factor", "padj"]].to_dict(orient="records"),
    }


def main() -> None:
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--reattach-salmon", default="", help="Optional existing Salmon job_id to re-attach")
    parser.add_argument("--reattach-hisat2", default="", help="Optional existing HISAT2 job_id to re-attach")
    args = parser.parse_args()

    bench_root = ROOT / "case_studies" / "PRJNA1222333" / "phytoflow_runs"
    bench_root.mkdir(parents=True, exist_ok=True)
    jm = JobManager(data_dir=bench_root)

    sal_info = run_engine(jm, "salmon", threads=8, reattach_id=args.reattach_salmon)
    his_info = run_engine(jm, "hisat2_featurecounts", threads=8, reattach_id=args.reattach_hisat2)
    summary = compare_engines(sal_info, his_info)

    out_json = bench_root / "benchmark_summary_PRJNA1222333.json"
    out_json.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print("\n================ BENCHMARK SUMMARY ================", flush=True)
    print(json.dumps(summary["consistency"], indent=2, ensure_ascii=False), flush=True)
    print("Saved full benchmark JSON:", out_json, flush=True)


if __name__ == "__main__":
    main()
