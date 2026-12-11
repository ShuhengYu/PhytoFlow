#!/usr/bin/env python3
"""Reproducible downloader & preparer for PhytoFlow Public Case Study (PRJNA1222333).

Dataset: Arabidopsis thaliana Col-0 developmental leaf senescence (WT 25d vs WT 45d, 3 biological replicates each).
BioProject: PRJNA1222333
Reference:  NCBI RefSeq TAIR10.1 (GCF_000001735.4) + Gene Ontology TAIR GAF + go-basic.obo
"""

from __future__ import annotations

import concurrent.futures
import gzip
import json
import re
import subprocess
import sys
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Dict, List, Tuple

RUNS = [
    ("WT_25d_1", "Control", "SRR32309067"),
    ("WT_25d_2", "Control", "SRR32309066"),
    ("WT_25d_3", "Control", "SRR32309065"),
    ("WT_45d_1", "Treatment", "SRR32309062"),
    ("WT_45d_2", "Treatment", "SRR32309061"),
    ("WT_45d_3", "Treatment", "SRR32309060"),
]

TAIR_GAF_URL = "https://current.geneontology.org/annotations/tair.gaf.gz"
GO_OBO_URL = "https://purl.obolibrary.org/obo/go/go-basic.obo"


def fetch_ena_urls(accessions: List[str]) -> Dict[str, List[Tuple[str, int]]]:
    query = " OR ".join(f'run_accession="{a}"' for a in accessions)
    params = urllib.parse.urlencode(
        {"result": "read_run", "query": query, "fields": "run_accession,fastq_ftp,fastq_bytes", "format": "json"}
    )
    url = f"https://www.ebi.ac.uk/ena/portal/api/search?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "PhytoFlow/0.1"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        rows = json.loads(resp.read().decode("utf-8"))
    out: Dict[str, List[Tuple[str, int]]] = {}
    for r in rows:
        ftps = [f"https://{u}" for u in r["fastq_ftp"].split(";") if u]
        szs = [int(b) for b in r["fastq_bytes"].split(";") if b.isdigit()]
        out[r["run_accession"]] = list(zip(ftps, szs))
    return out


def download_resumable(url: str, dest: Path, expected_size: int = 0) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and expected_size > 0 and dest.stat().st_size == expected_size:
        print(f"[SKIP] {dest.name} already complete ({expected_size/1e6:.1f} MB)", flush=True)
        return dest

    for attempt in range(1, 5):
        existing = dest.stat().st_size if dest.exists() else 0
        if expected_size > 0 and existing > expected_size:
            dest.unlink()
            existing = 0
        headers = {"User-Agent": "PhytoFlow/0.1"}
        mode = "ab" if existing > 0 else "wb"
        if existing > 0:
            headers["Range"] = f"bytes={existing}-"
        try:
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=60) as resp:
                if existing > 0 and resp.status == 200:
                    mode = "wb"
                    existing = 0
                with dest.open(mode) as fh:
                    downloaded = existing
                    while True:
                        chunk = resp.read(1024 * 256)
                        if not chunk:
                            break
                        fh.write(chunk)
                        downloaded += len(chunk)
            if expected_size == 0 or dest.stat().st_size == expected_size:
                print(f"[OK]   {dest.name} ({dest.stat().st_size/1e6:.1f} MB)", flush=True)
                return dest
            print(
                f"[RETRY {attempt}] {dest.name} partial {dest.stat().st_size}/{expected_size}",
                flush=True,
            )
        except Exception as exc:
            print(f"[RETRY {attempt}] {dest.name}: {exc}", flush=True)
    raise RuntimeError(f"Failed to download {url} after retries.")


def build_tair_go_table(gaf_gz: Path, obo_path: Path, out_tsv: Path) -> int:
    """Convert official Gene Ontology TAIR GAF + go-basic.obo into PhytoFlow 4-col annotation TSV."""
    go_names: Dict[str, str] = {}
    go_ns: Dict[str, str] = {}
    ns_map = {"biological_process": "GO_BP", "molecular_function": "GO_MF", "cellular_component": "GO_CC"}

    cur_id = None
    with obo_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if line == "[Term]":
                cur_id = None
            elif line.startswith("id: GO:"):
                cur_id = line[4:].strip()
            elif cur_id and line.startswith("name: "):
                go_names[cur_id] = line[6:].strip()
            elif cur_id and line.startswith("namespace: "):
                go_ns[cur_id] = ns_map.get(line[11:].strip(), "GO")

    at_re = re.compile(r"\b(AT[1-5MC]G\d{5})\b", re.IGNORECASE)
    pairs = set()
    with gzip.open(gaf_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("!"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 11:
                continue
            qualifier = cols[3]
            if "NOT" in qualifier.split("|"):
                continue
            go_id = cols[4].strip()
            if go_id not in go_names:
                continue
            # Extract canonical ATxGxxxxx locus IDs from symbol (col 2), object_id (col 1), or synonyms (col 10)
            locus_hits = set(at_re.findall(f"{cols[1]} {cols[2]} {cols[10]}"))
            for locus in locus_hits:
                pairs.add((locus.upper(), go_id, go_names[go_id], go_ns.get(go_id, "GO")))

    with out_tsv.open("w", encoding="utf-8", newline="\n") as out:
        out.write("gene_id\tterm_id\tterm_name\tontology\n")
        for row in sorted(pairs):
            out.write("\t".join(row) + "\n")
    print(f"[GO]   Wrote {len(pairs)} TAIR10 gene-GO annotations to {out_tsv}", flush=True)
    return len(pairs)


def main() -> None:
    local_root = Path(r"F:\PhytoFlow\case_studies\PRJNA1222333")
    fq_dir = local_root / "fastq"
    ref_dir = local_root / "ref"
    fq_dir.mkdir(parents=True, exist_ok=True)
    ref_dir.mkdir(parents=True, exist_ok=True)

    # 1. Fetch official TAIR GO annotation & go-basic.obo
    gaf_gz = download_resumable(TAIR_GAF_URL, ref_dir / "tair.gaf.gz")
    obo_file = download_resumable(GO_OBO_URL, ref_dir / "go-basic.obo")
    go_tsv = ref_dir / "arabidopsis_tair10_go.tsv"
    if not go_tsv.exists():
        build_tair_go_table(gaf_gz, obo_file, go_tsv)

    # 2. Download all 6 paired-end runs (12 fastq.gz) concurrently (4 workers)
    url_map = fetch_ena_urls([acc for _, _, acc in RUNS])
    tasks: List[Tuple[str, Path, int]] = []
    ss_local = local_root / "sample_sheet_remote.csv"
    remote_root = "/dm1/test/test_user/phytoflow_dev/case_study_PRJNA1222333"
    ss_lines = ["sample,condition,fastq_1,fastq_2"]

    for sample, cond, acc in RUNS:
        files = url_map[acc]
        if len(files) != 2:
            raise RuntimeError(f"Expected 2 PE files for {acc}, got {len(files)}")
        f1_name = f"{sample}_{acc}_1.fastq.gz"
        f2_name = f"{sample}_{acc}_2.fastq.gz"
        tasks.append((files[0][0], fq_dir / f1_name, files[0][1]))
        tasks.append((files[1][0], fq_dir / f2_name, files[1][1]))
        ss_lines.append(f"{sample},{cond},{remote_root}/fastq/{f1_name},{remote_root}/fastq/{f2_name}")

    ss_local.write_text("\n".join(ss_lines) + "\n", encoding="utf-8")

    print(f"[DL]   Downloading {len(tasks)} FASTQ.gz files ({sum(t[2] for t in tasks)/1e9:.2f} GB total)...", flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(download_resumable, u, p, sz) for u, p, sz in tasks]
        for f in concurrent.futures.as_completed(futs):
            f.result()

    # 3. Stage files to gls over campus LAN + symlink existing TAIR10.1 genome & GFF3
    print("[GLS]  Creating remote case study directory and symlinking TAIR10.1 reference...", flush=True)
    ref_src = "/dm1/test/test_user/brassicaceae_pangenome_20261202/data_raw_downloads/Stage04_family/S04_Arabidopsis_thaliana_BRAS_0011"
    subprocess.run(
        [
            "ssh",
            "gls",
            f"mkdir -p {remote_root}/fastq {remote_root}/ref && "
            f"ln -sf {ref_src}/GCF_000001735.4_TAIR10.1_genomic.fna.gz {remote_root}/ref/TAIR10.1.fna.gz && "
            f"ln -sf {ref_src}/GCF_000001735.4_TAIR10.1_genomic.gff.gz {remote_root}/ref/TAIR10.1.gff.gz",
        ],
        check=True,
    )
    print("[GLS]  Uploading GO annotation, sample sheet, and 12 FASTQ.gz files via SCP...", flush=True)
    subprocess.run(["scp", str(go_tsv), f"gls:{remote_root}/ref/arabidopsis_tair10_go.tsv"], check=True)
    subprocess.run(["scp", str(ss_local), f"gls:{remote_root}/sample_sheet.csv"], check=True)
    for _, local_fq, _ in tasks:
        subprocess.run(["scp", str(local_fq), f"gls:{remote_root}/fastq/{local_fq.name}"], check=True)
    print("[DONE] PRJNA1222333 public Case Study staged cleanly on gls!", flush=True)


if __name__ == "__main__":
    main()
