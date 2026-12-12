#!/usr/bin/env python3
"""Sprint B Part 2 — 5-Species Plant Genomics Stress Test via the REAL Hardened M2 Production Worker on gls.

Replaces the standalone embedded script from v0.3 with actual `JobManager` / `run_genefamily_remote.py`
execution across 5 distinct public plant genome databases & ploidy levels:
  1. NCBI RefSeq     — Arabidopsis thaliana (TAIR10.1, 2n)
  2. Ensembl Plants  — Brassica juncea (ASM1870372v1, 4n AABB)  [gene: prefix test!]
  3. NGDC / GWH      — Brassica carinata (GWHDTZS00000000, 4n BBCC)
  4. BRAD            — Brassica juncea (Braju_tum_V2.0, 4n AABB)
  5. BnaOmics        — Brassica napus (Darmor-bzh v10, 4n AACC)  [Primary allotetraploid case!]
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from phytoflow.config import ProfileStore, get_app_data_dir
from phytoflow.core.job_manager import JobManager
from phytoflow.core.models import JobConfig

OUT_ROOT = ROOT / "case_studies" / "sprint_b_revalidation"
OUT_ROOT.mkdir(parents=True, exist_ok=True)
REMOTE_HMM = "/dm1/test/test_user/phytoflow_dev/case_study_PRJNA1222333/ref/PF03106.hmm"

FIVE_DB_GENOMES = [
    (
        "NCBI_RefSeq",
        "Arabidopsis_thaliana_TAIR10.1_2n",
        "AtWRKY",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Stage04_family/S04_Arabidopsis_thaliana_BRAS_0011/GCF_000001735.4_TAIR10.1_genomic.fna.gz",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Stage04_family/S04_Arabidopsis_thaliana_BRAS_0011/GCF_000001735.4_TAIR10.1_genomic.gff.gz",
    ),
    (
        "Ensembl_Plants",
        "Brassica_juncea_ASM1870372v1_4n_AABB",
        "BjuEnWRKY",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_juncea/Bjun_Sichuan_Huangzi_Ensembl_Plants_BRAS_0052/Brassica_juncea.ASM1870372v1.dna.toplevel.fa.gz",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_juncea/Bjun_Sichuan_Huangzi_Ensembl_Plants_BRAS_0052/Brassica_juncea.ASM1870372v1.63.gff3.gz",
    ),
    (
        "NGDC_GWH",
        "Brassica_carinata_10167_4n_BBCC",
        "BcaWRKY",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_carinata/Bcar_10167_NGDC_BRAS_0048/GWHDTZS00000000.genome.fasta.gz",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_carinata/Bcar_10167_NGDC_BRAS_0048/GWHDTZS00000000.gff.gz",
    ),
    (
        "BRAD",
        "Brassica_juncea_Braju_tum_V2.0_4n_AABB",
        "BjuBrWRKY",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_juncea/Bjun_Brassica_Genome_data_Braju_tum_V2.0_BRAD_BRAS_0194/Braju_tum_V2.0.fa.gz",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_juncea/Bjun_Brassica_Genome_data_Braju_tum_V2.0_BRAD_BRAS_0194/Braju_tum_V2.0.gff.gz",
    ),
    (
        "BnaOmics",
        "Brassica_napus_Darmor_bzh_v10_4n_AACC",
        "BnaWRKY",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_napus/Bnap_B_napus_cv_Darmor_bzh_v10_BnaOmics_BRAS_0323/BnapusDarmor-bzh_chromosomes.fasta.gz",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_napus/Bnap_B_napus_cv_Darmor_bzh_v10_BnaOmics_BRAS_0323/BnapusDarmor-bzh_annotation.gff.gz",
    ),
]


def main() -> None:
    jm = JobManager(data_dir=OUT_ROOT / "jobs_store_5species", profile_store=ProfileStore(get_app_data_dir()))
    results: List[Dict[str, Any]] = []

    for db_name, sp_label, prefix, fa_path, gff_path in FIVE_DB_GENOMES:
        print(f"\n=== Submitting REAL M2 Production Worker: {db_name} | {sp_label} ===", flush=True)
        t0 = time.perf_counter()
        job = jm.submit_job(
            JobConfig(
                job_name=f"SprintB_5Sp_{db_name}_{prefix}",
                plugin_id="plant-gene-family",
                execution_mode="remote_ssh",
                input_type="fastq",
                server_profile_id="gls-lab",
                genome_fasta=fa_path,
                annotation_gff=gff_path,
                hmm_profile=REMOTE_HMM,
                family_prefix=prefix,
                evalue=1e-5,
                promoter_bp=2000,
                tree_method="fasttree",
                offline_cis_scan=True,
                threads=4,
                upload_local_inputs=False,
            )
        )
        last = ""
        while True:
            st = jm.get_job(job.job_id)
            assert st is not None
            tag = f"{st.status}:{st.progress_pct}%:{st.current_step}"
            if tag != last:
                print(f"  [{db_name}] [{time.perf_counter() - t0:6.1f}s] {tag}", flush=True)
                last = tag
            if st.status in ("completed", "failed", "cancelled"):
                elapsed = round(time.perf_counter() - t0, 1)
                if st.status != "completed":
                    print(jm.get_logs(job.job_id, tail_lines=30), flush=True)
                    results.append({"database": db_name, "species": sp_label, "status": "failed", "error": st.error, "elapsed_sec": elapsed})
                else:
                    rdir = Path(st.local_work_dir) / "results"
                    mem = pd.read_csv(rdir / "family_members.tsv", sep="\t")
                    kaks = pd.read_csv(rdir / "kaks_pairs.tsv", sep="\t")
                    cis_raw = pd.read_csv(rdir / "cis_elements_hits.tsv", sep="\t")
                    cis_can = pd.read_csv(rdir / "cis_elements_canonical_sites.tsv", sep="\t")
                    has_gene_colon = bool(mem["gene_id"].astype(str).str.startswith("gene:").any())
                    rec = {
                        "database": db_name,
                        "species": sp_label,
                        "job_id": job.job_id,
                        "local_work_dir": st.local_work_dir,
                        "status": "completed",
                        "elapsed_sec": elapsed,
                        "members": int(len(mem)),
                        "chromosomes": int(mem["chrom"].nunique()) if len(mem) else 0,
                        "has_unstripped_gene_colon": has_gene_colon,
                        "sample_project_ids": mem["project_id"].head(3).tolist() if "project_id" in mem.columns else [],
                        "sample_gene_ids": mem["gene_id"].head(3).tolist(),
                        "kaks_total_pairs": int(len(kaks)),
                        "kaks_status_counts": kaks["status"].value_counts(dropna=False).to_dict() if "status" in kaks.columns else {},
                        "cis_raw_hits": int(len(cis_raw)),
                        "cis_canonical_sites": int(len(cis_can)),
                        "summary_metrics": st.summary_metrics,
                    }
                    print(f"  [{db_name}] COMPLETED in {elapsed}s -> members={rec['members']}, kaks_pairs={rec['kaks_total_pairs']}, cis={rec['cis_raw_hits']}->{rec['cis_canonical_sites']}", flush=True)
                    results.append(rec)
                break
            time.sleep(3.0)

    out_json = OUT_ROOT / "part2_5species_production_m2_audit.json"
    out_json.write_text(json.dumps(results, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n=== Sprint B Part 2 Complete! Written to {out_json} ===", flush=True)


if __name__ == "__main__":
    main()
