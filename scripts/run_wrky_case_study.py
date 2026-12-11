#!/usr/bin/env python3
"""Run REAL Arabidopsis thaliana WRKY (PF03106) Gene Family Analysis on gls linked to PRJNA1222333 RNA-seq!"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from phytoflow.core.job_manager import JobManager
from phytoflow.core.models import JobConfig

REMOTE_REF = "/dm1/test/test_user/phytoflow_dev/case_study_PRJNA1222333/ref"
RNASEQ_RESULTS = ROOT / "case_studies" / "PRJNA1222333" / "phytoflow_runs" / "jobs" / "pf_20261211_103314_201a91" / "results"


def main() -> None:
    out_root = ROOT / "case_studies" / "PRJNA1222333" / "gene_family_runs"
    out_root.mkdir(parents=True, exist_ok=True)
    jm = JobManager(data_dir=out_root)

    t0 = time.perf_counter()
    job = jm.submit_job(
        JobConfig(
            job_name="Arabidopsis_TAIR10_WRKY_Linked_Senescence",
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
            threads=4,
            upload_local_inputs=False,
            linked_tpm_matrix=str(RNASEQ_RESULTS / "tpm_matrix.tsv"),
            linked_deg_results=str(RNASEQ_RESULTS / "deg_results.tsv"),
            linked_sample_groups_json=str(RNASEQ_RESULTS / "sample_groups.json"),
        )
    )
    print(f"Submitted REAL Arabidopsis WRKY Gene Family job on gls: {job.job_id}", flush=True)
    last = ""
    while True:
        st = jm.get_job(job.job_id)
        assert st is not None
        tag = f"{st.status}:{st.progress_pct}%:{st.current_step}"
        if tag != last:
            print(f"  [{time.perf_counter()-t0:6.1f}s] {tag}", flush=True)
            last = tag
        if st.status in ("completed", "failed", "cancelled"):
            elapsed = round(time.perf_counter() - t0, 1)
            if st.status != "completed":
                print("ERROR:", st.error, flush=True)
                print(jm.get_logs(job.job_id, tail_lines=80), flush=True)
                sys.exit(1)
            print(f"\nCOMPLETED in {elapsed}s!", flush=True)
            print("Summary Metrics:", json.dumps(st.summary_metrics, indent=2), flush=True)
            print("HTML Report:", st.report_html, flush=True)
            print("Results Dir:", Path(st.local_work_dir) / "results", flush=True)
            return
        time.sleep(4.0)


if __name__ == "__main__":
    main()
