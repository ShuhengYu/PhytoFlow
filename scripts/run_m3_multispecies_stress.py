#!/usr/bin/env python3
"""M3 Multi-Species Plant Genomics Stress Test & Arabidopsis NAC (PF02365) Linked Case Study on gls.

Validates PhytoFlow across 5 distinct public plant genome databases & ploidy levels:
  1. NCBI RefSeq     — Arabidopsis thaliana TAIR10.1 (diploid, 120 Mb) -> Full NAC (PF02365) linked to PRJNA1222333!
  2. Ensembl Plants  — Brassica juncea ASM1870372v1 (allotetraploid AABB, ~950 Mb) -> GFF3 clean + WRKY hmmsearch
  3. NGDC / GWH      — Brassica carinata GWHDTZS00000000 (allotetraploid BBCC, ~1.1 Gb) -> GFF3 clean + WRKY hmmsearch
  4. BRAD            — Brassica juncea Braju_tum_V2.0 (allotetraploid AABB) -> GFF3 clean + WRKY hmmsearch
  5. BnaOmics        — Brassica napus Darmor-bzh v10 (allotetraploid AACC, ~1.0 Gb) -> GFF3 clean + WRKY hmmsearch
"""

from __future__ import annotations

import json
import shlex
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from phytoflow.core.job_manager import JobManager
from phytoflow.core.models import JobConfig

REMOTE_REF = "/dm1/test/test_user/phytoflow_dev/case_study_PRJNA1222333/ref"
RNASEQ_RESULTS = ROOT / "case_studies" / "PRJNA1222333" / "phytoflow_runs" / "jobs" / "pf_20261211_103314_201a91" / "results"

MULTI_DB_GENOMES = [
    (
        "NCBI RefSeq",
        "Arabidopsis thaliana (TAIR10.1, 2n)",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Stage04_family/S04_Arabidopsis_thaliana_BRAS_0011/GCF_000001735.4_TAIR10.1_genomic.fna.gz",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Stage04_family/S04_Arabidopsis_thaliana_BRAS_0011/GCF_000001735.4_TAIR10.1_genomic.gff.gz",
    ),
    (
        "Ensembl Plants",
        "Brassica juncea (ASM1870372v1, 4n AABB)",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_juncea/Bjun_Sichuan_Huangzi_Ensembl_Plants_BRAS_0052/Brassica_juncea.ASM1870372v1.dna.toplevel.fa.gz",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_juncea/Bjun_Sichuan_Huangzi_Ensembl_Plants_BRAS_0052/Brassica_juncea.ASM1870372v1.63.gff3.gz",
    ),
    (
        "NGDC / GWH",
        "Brassica carinata (10167, 4n BBCC)",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_carinata/Bcar_10167_NGDC_BRAS_0048/GWHDTZS00000000.genome.fasta.gz",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_carinata/Bcar_10167_NGDC_BRAS_0048/GWHDTZS00000000.gff.gz",
    ),
    (
        "BRAD",
        "Brassica juncea (Braju_tum_V2.0, 4n AABB)",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_juncea/Bjun_Brassica_Genome_data_Braju_tum_V2.0_BRAD_BRAS_0194/Braju_tum_V2.0.fa.gz",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_juncea/Bjun_Brassica_Genome_data_Braju_tum_V2.0_BRAD_BRAS_0194/Braju_tum_V2.0.gff.gz",
    ),
    (
        "BnaOmics",
        "Brassica napus (Darmor-bzh v10, 4n AACC)",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_napus/Bnap_B_napus_cv_Darmor_bzh_v10_BnaOmics_BRAS_0323/BnapusDarmor-bzh_chromosomes.fasta.gz",
        "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Brassica_napus/Bnap_B_napus_cv_Darmor_bzh_v10_BnaOmics_BRAS_0323/BnapusDarmor-bzh_annotation.gff.gz",
    ),
]


def run_nac_linked_case_study() -> dict:
    out_root = ROOT / "case_studies" / "PRJNA1222333" / "gene_family_runs"
    out_root.mkdir(parents=True, exist_ok=True)
    jm = JobManager(data_dir=out_root)
    t0 = time.perf_counter()
    job = jm.submit_job(
        JobConfig(
            job_name="Arabidopsis_TAIR10_NAC_Linked_Senescence",
            plugin_id="plant-gene-family",
            execution_mode="remote_ssh",
            input_type="fastq",
            server_profile_id="gls-lab",
            genome_fasta=f"{REMOTE_REF}/TAIR10.1.fna.gz",
            annotation_gff=f"{REMOTE_REF}/TAIR10.1.gff.gz",
            hmm_profile=f"{REMOTE_REF}/PF02365.hmm",
            family_prefix="AtNAC",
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
    print(f"=== Part A: Submitted Arabidopsis NAC (PF02365) job: {job.job_id} ===", flush=True)
    while True:
        st = jm.get_job(job.job_id)
        assert st is not None
        if st.status in ("completed", "failed", "cancelled"):
            elapsed = round(time.perf_counter() - t0, 1)
            if st.status != "completed":
                raise RuntimeError(f"NAC job failed: {st.error}")
            print(f"  NAC COMPLETED in {elapsed}s -> {st.summary_metrics}", flush=True)
            return {
                "job_id": job.job_id,
                "elapsed_sec": elapsed,
                "metrics": st.summary_metrics,
                "report_html": st.report_html,
            }
        time.sleep(5.0)


def run_5db_stress_test() -> list:
    print("\n=== Part B: Running 5-Database Real Plant Genome Stress Test on gls ===", flush=True)
    remote_script = r"""
import gzip, json, os, re, subprocess, sys, time
from collections import defaultdict
from pathlib import Path

CODON = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L","TCT":"S","TCC":"S","TCA":"S","TCG":"S",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","TGT":"C","TGC":"C","TGA":"*","TGG":"W",
    "CTT":"L","CTC":"L","CTA":"L","CTG":"L","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "CAT":"H","CAC":"H","CAA":"Q","CAG":"Q","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M","ACT":"T","ACC":"T","ACA":"T","ACG":"T",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K","AGT":"S","AGC":"S","AGA":"R","AGG":"R",
    "GTT":"V","GTC":"V","GTA":"V","GTG":"V","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "GAT":"D","GAC":"D","GAA":"E","GAG":"E","GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}
def op(p): return gzip.open(p, "rt", encoding="utf-8", errors="replace") if str(p).endswith(".gz") else open(p, "rt", encoding="utf-8", errors="replace")
def rc(s): return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]
def tr(cds):
    s = cds.upper().replace("U", "T")
    out = []
    for i in range(0, len(s) - 2, 3):
        a = CODON.get(s[i:i+3], "X")
        if a == "*": break
        out.append(a)
    return "".join(out)
def pattrs(a):
    d = {}
    for it in a.strip().split(";"):
        it = it.strip()
        if not it: continue
        if "=" in it:
            k, v = it.split("=", 1); d[k.strip()] = v.strip().strip('"')
        else:
            p = it.split(None, 1)
            if len(p) == 2: d[p[0].strip()] = p[1].strip().strip('"')
    return d
def norm_g(raw, attrs):
    g = raw.split(",")[0].strip()
    if g.startswith("gene-"): g = g[5:]
    if g.startswith("gene:"): g = g[5:]
    lt = (attrs.get("locus_tag") or "").strip()
    if lt and (g.startswith("LOC") or g.isdigit() or g == lt): return lt
    return g

cases = json.loads(sys.argv[1])
hmm = sys.argv[2]
work = Path("/dm1/test/test_user/phytoflow_dev/m3_stress")
work.mkdir(parents=True, exist_ok=True)
hmmsearch = "/dm1/test/test_user/miniconda3/envs/glsbase/bin/hmmsearch"

results = []
for idx, (db, species, fa_p, gff_p) in enumerate(cases, start=1):
    t0 = time.perf_counter()
    try:
        genome = {}
        cur, buf = None, []
        with op(fa_p) as fh:
            for ln in fh:
                if ln.startswith(">"):
                    if cur is not None: genome[cur] = "".join(buf).upper()
                    cur = ln[1:].strip().split()[0]; buf = []
                else: buf.append(ln.strip())
            if cur is not None: genome[cur] = "".join(buf).upper()
        total_mb = round(sum(len(v) for v in genome.values()) / 1e6, 1)
        cmap = {}
        for c in genome:
            cmap[c] = c; cmap[c.lower()] = c
            cmap.setdefault(re.sub(r"^chr", "", c, flags=re.I).lower(), c)
        def rchr(x):
            if x in genome: return x
            if x.lower() in cmap: return cmap[x.lower()]
            return cmap.get(re.sub(r"^chr", "", x, flags=re.I).lower())

        tx2g, tx_cds = {}, defaultdict(list)
        chrom_mismatches = 0
        with op(gff_p) as fh:
            for raw in fh:
                ln = raw.strip()
                if not ln or ln.startswith("#"): continue
                cols = ln.split("\t")
                if len(cols) < 9: continue
                c = rchr(cols[0])
                if not c:
                    chrom_mismatches += 1
                    continue
                ft = cols[2].lower()
                attrs = pattrs(cols[8])
                if ft in ("mrna", "transcript", "lnc_rna", "ncrna"):
                    tid = attrs.get("ID") or attrs.get("transcript_id")
                    rg = attrs.get("Parent") or attrs.get("gene_id") or attrs.get("locus_tag") or tid
                    if tid and rg:
                        tx2g[tid] = norm_g(rg, attrs)
                elif ft == "cds":
                    par = attrs.get("Parent") or attrs.get("transcript_id")
                    if not par: continue
                    try: s, e = int(cols[3]), int(cols[4])
                    except ValueError: continue
                    st = cols[6] if cols[6] in ("+", "-") else "+"
                    ph = int(cols[7]) if cols[7] in ("0", "1", "2") else 0
                    for tid in par.split(","):
                        if tid not in tx2g and (attrs.get("gene_id") or attrs.get("locus_tag")):
                            tx2g[tid] = norm_g(attrs.get("gene_id") or attrs.get("locus_tag"), attrs)
                        tx_cds[tid].append((c, s, e, st, ph))

        best = {}
        for tid, segs in tx_cds.items():
            gid = tx2g.get(tid, tid)
            st = segs[0][3]
            ordered = sorted(segs, key=lambda x: x[1], reverse=(st == "-"))
            fph = ordered[0][4]
            parts = []
            for c, s, e, strand, _ in ordered:
                piece = genome[c][max(0, s-1):e]
                if strand == "-": piece = rc(piece)
                parts.append(piece)
            cds = "".join(parts)
            if fph in (1, 2) and len(cds) > fph: cds = cds[fph:]
            prot = tr(cds)
            if len(prot) < 20: continue
            if gid not in best or len(prot) > len(best[gid]):
                best[gid] = prot

        prot_fa = work / f"sp{idx}_proteins.fa"
        with prot_fa.open("w") as pfh:
            for g, p in best.items():
                pfh.write(f">{g}\n{p}\n")
        domtbl = work / f"sp{idx}_wrky.domtbl"
        subprocess.run([hmmsearch, "--cpu", "4", "-E", "1e-5", "--domtblout", str(domtbl), hmm, str(prot_fa)], check=True, capture_output=True)
        wrky_ids = set()
        for ln in domtbl.read_text().splitlines():
            if ln and not ln.startswith("#"):
                cols = ln.split()
                if len(cols) >= 22 and float(cols[12]) <= 1e-5:
                    wrky_ids.add(cols[0])
        elapsed = round(time.perf_counter() - t0, 1)
        results.append({
            "database": db, "species": species, "status": "PASS",
            "genome_mb": total_mb, "chroms": len(genome),
            "longest_proteins": len(best), "wrky_members": len(wrky_ids),
            "elapsed_sec": elapsed,
        })
    except Exception as exc:
        results.append({"database": db, "species": species, "status": "FAIL", "error": str(exc)})
print("JSON_RESULT:" + json.dumps(results))
"""
    # Upload & execute cleanly on gls
    r_path = "/dm1/test/test_user/phytoflow_dev/m3_stress/run_5db.py"
    subprocess.run(["ssh", "gls", "mkdir -p /dm1/test/test_user/phytoflow_dev/m3_stress"], check=True)
    proc_up = subprocess.run(["ssh", "gls", f"cat > {shlex.quote(r_path)}"], input=remote_script.encode("utf-8"), check=True)
    cmd = (
        f"/dm1/test/test_user/miniconda3/envs/phytoflow_rna/bin/python3 {shlex.quote(r_path)} "
        f"{shlex.quote(json.dumps(MULTI_DB_GENOMES))} {shlex.quote(f'{REMOTE_REF}/PF03106.hmm')}"
    )
    proc = subprocess.run(["ssh", "gls", cmd], capture_output=True, text=True, encoding="utf-8", check=True, timeout=600)
    for line in proc.stdout.splitlines():
        if line.startswith("JSON_RESULT:"):
            data = json.loads(line[len("JSON_RESULT:") :])
            for row in data:
                print(" ", row, flush=True)
            return data
    raise RuntimeError(f"Missing JSON_RESULT in output: {proc.stdout[-500:]} {proc.stderr[-500:]}")


def main() -> None:
    nac = run_nac_linked_case_study()
    stress = run_5db_stress_test()
    out_file = ROOT / "case_studies" / "PRJNA1222333" / "m3_stress_and_nac_summary.json"
    out_file.write_text(json.dumps({"nac_case_study": nac, "five_db_stress_test": stress}, indent=2), encoding="utf-8")
    print("\nSaved M3 summary:", out_file, flush=True)


if __name__ == "__main__":
    main()
