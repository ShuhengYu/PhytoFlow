#!/usr/bin/env python3
"""Self-contained Remote Linux One-Click Plant RNA-seq Orchestrator (Python stdlib only).

Executed remotely via detached `setsid nohup` inside an isolated user-space Conda env (no root/Docker):
  Step 1 (preflight): Plant GFF3 auto-cleaning, chrom harmonization, longest isoform & transcripts.fa extraction
  Step 2 (qc):        fastp QC & adapter trimming -> qc_summary.json
  Step 3 (quant):     Salmon pseudoalignment OR HISAT2 + samtools sort (piped, zero SAM on disk) + featureCounts
  Step 4 (de):        R DESeq2 / edgeR differential expression
  Step 5 (enrich):    Exact hypergeometric GO/KEGG enrichment for non-model plants
  Output:             Compact results/ directory + reproducibility_bundle.json ready for desktop pull
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import traceback
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Optional, Tuple


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def open_maybe_gz(path: Path):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("rt", encoding="utf-8", errors="replace")


def parse_gff_attrs(attr_str: str) -> Dict[str, str]:
    attrs: Dict[str, str] = {}
    for item in attr_str.strip().split(";"):
        item = item.strip()
        if not item:
            continue
        if "=" in item:
            k, v = item.split("=", 1)
            attrs[k.strip()] = v.strip().strip('"')
        else:
            parts = item.split(None, 1)
            if len(parts) == 2:
                attrs[parts[0].strip()] = parts[1].strip().strip('"')
    return attrs


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def sha256_short(path: Path) -> str:
    if not path.exists() or not path.is_file():
        return ""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


class StateWriter:
    def __init__(self, path: Path) -> None:
        self.path = path
        self.state = {
            "status": "running",
            "progress_pct": 0,
            "updated_at": utc_now(),
            "steps": {},
            "error": "",
        }
        self._flush()

    def set_step(self, step_id: str, status: str, pct: int, message: str = "") -> None:
        self.state["progress_pct"] = pct
        self.state["updated_at"] = utc_now()
        self.state["steps"][step_id] = {"status": status, "message": message}
        print(f"[{utc_now()}] [{step_id}] ({status}, {pct}%) {message}", flush=True)
        self._flush()

    def finish(self, status: str, error: str = "") -> None:
        self.state["status"] = status
        if status == "completed":
            self.state["progress_pct"] = 92
        self.state["error"] = error
        self.state["updated_at"] = utc_now()
        self._flush()

    def _flush(self) -> None:
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(json.dumps(self.state, indent=2) + "\n", encoding="utf-8")
        tmp.replace(self.path)


def run_cmd(cmd: List[str], env: Dict[str, str], commands_log: List[str]) -> None:
    cmd_str = " ".join(cmd)
    commands_log.append(cmd_str)
    print(f"[CMD] {cmd_str}", flush=True)
    proc = subprocess.run(cmd, env=env, text=True, capture_output=True)
    if proc.returncode != 0:
        print(proc.stdout[-2000:], flush=True)
        print(proc.stderr[-2000:], file=sys.stderr, flush=True)
        raise RuntimeError(f"Command failed (exit {proc.returncode}): {cmd[0]} -> {proc.stderr[-600:]}")


def get_tool_version(binary: str, flag: str, env: Dict[str, str]) -> str:
    if not shutil.which(binary, path=env.get("PATH")):
        return "not_found"
    try:
        p = subprocess.run([binary, flag], env=env, capture_output=True, text=True, timeout=10)
        text = (p.stdout or p.stderr or "").strip().splitlines()
        return text[0][:100] if text else "installed"
    except Exception:
        return "installed"


def normalize_plant_gene_id(raw_id: str, attrs: Dict[str, str]) -> str:
    gid = raw_id.split(",")[0].strip()
    if gid.startswith("gene-") or gid.startswith("gene:"):
        gid = gid[5:]
    locus = (attrs.get("locus_tag") or "").strip()
    if locus and (gid.startswith("LOC") or gid.isdigit() or gid == locus):
        return locus
    return gid


def check_pe_library_protocol(fq1: Path, fq2: Path, max_reads: int = 2000) -> Tuple[bool, str]:
    """Guard against 3'-tag/UMI/BRB-seq paired-end libraries before standard PE alignment."""

    def _scan(path: Path) -> Tuple[int, float, float]:
        n = 0
        pt = 0
        lens: List[int] = []
        with open_maybe_gz(path) as fh:
            while n < max_reads:
                h = fh.readline()
                if not h:
                    break
                seq = fh.readline().strip().upper()
                fh.readline()
                fh.readline()
                if not seq:
                    break
                n += 1
                lens.append(len(seq))
                if "TTTTTTTTTT" in seq:
                    pt += 1
        if n == 0:
            return 0, 0.0, 0.0
        lens.sort()
        return n, round(pt / n * 100.0, 2), float(lens[len(lens) // 2])

    n1, pt1, l1 = _scan(fq1)
    n2, pt2, l2 = _scan(fq2)
    if n1 == 0 or n2 == 0:
        return True, ""
    asym_pt = (pt1 >= 25.0 and pt2 < 10.0) or (pt2 >= 25.0 and pt1 < 10.0)
    asym_len = (l1 <= 32.0 and l2 >= 50.0) or (l2 <= 32.0 and l1 >= 50.0)
    if asym_pt or asym_len:
        return False, (
            f"PROTOCOL_3PRIME_MISMATCH: R1 poly(T)10={pt1:.1f}% (median {l1:.0f}bp) vs "
            f"R2 poly(T)10={pt2:.1f}% (median {l2:.0f}bp). Standard PE alignment is invalid for 3'-tag/UMI libraries; "
            "import UMI-deduplicated raw counts via Matrix mode instead."
        )
    return True, ""


def clean_gff_and_extract_transcripts(
    genome_fa: Path, gff_path: Path, out_dir: Path
) -> Tuple[Path, Path, Path, Dict[str, int]]:
    """Harmonize chromosome IDs, write clean GTF for featureCounts + transcripts.fa for Salmon + tx2gene.tsv."""
    out_dir.mkdir(parents=True, exist_ok=True)
    genome_seqs: Dict[str, str] = {}
    cur: Optional[str] = None
    buf: List[str] = []
    with open_maybe_gz(genome_fa) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    genome_seqs[cur] = "".join(buf).upper()
                cur = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if cur is not None:
            genome_seqs[cur] = "".join(buf).upper()

    chrom_map: Dict[str, str] = {}
    for c in genome_seqs:
        chrom_map[c] = c
        chrom_map[c.lower()] = c
        chrom_map.setdefault(re.sub(r"^chr", "", c, flags=re.IGNORECASE).lower(), c)

    def resolve_chrom(raw_c: str) -> Optional[str]:
        if raw_c in genome_seqs:
            return raw_c
        if raw_c.lower() in chrom_map:
            return chrom_map[raw_c.lower()]
        return chrom_map.get(re.sub(r"^chr", "", raw_c, flags=re.IGNORECASE).lower())

    tx_to_gene: Dict[str, str] = {}
    tx_exons: Dict[str, List[Tuple[str, int, int, str]]] = defaultdict(list)
    tx_cds_utr: Dict[str, List[Tuple[str, int, int, str]]] = defaultdict(list)

    with open_maybe_gz(gff_path) as fh:
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                continue
            resolved = resolve_chrom(cols[0])
            if not resolved:
                continue
            ftype = cols[2].lower()
            attrs = parse_gff_attrs(cols[8])
            if ftype in ("mrna", "transcript", "lnc_rna", "ncrna", "primary_transcript"):
                tid = attrs.get("ID") or attrs.get("transcript_id")
                raw_gid = attrs.get("Parent") or attrs.get("gene_id") or attrs.get("locus_tag") or tid
                if tid and raw_gid:
                    tx_to_gene[tid] = normalize_plant_gene_id(raw_gid, attrs)
            elif ftype in ("exon", "cds", "utr", "five_prime_utr", "three_prime_utr", "5'-utr", "3'-utr"):
                parent = attrs.get("Parent") or attrs.get("transcript_id")
                if not parent:
                    continue
                try:
                    start, end = int(cols[3]), int(cols[4])
                except ValueError:
                    continue
                if end < start:
                    start, end = end, start
                strand = cols[6] if cols[6] in ("+", "-") else "+"
                raw_gid = attrs.get("gene_id") or attrs.get("locus_tag")
                target = tx_exons if ftype == "exon" else tx_cds_utr
                for tid in parent.split(","):
                    if tid not in tx_to_gene and raw_gid:
                        tx_to_gene[tid] = normalize_plant_gene_id(raw_gid, attrs)
                    target[tid].append((resolved, start, end, strand))

    # Gmove/Genoscope plant GFF3s (e.g., BnaOmics B. napus Darmor-bzh v10) omit explicit 'exon' features
    # and encode exons as contiguous CDS + UTR intervals. Reconstruct exact merged exons when 'exon' is absent.
    for tid, parts in tx_cds_utr.items():
        if tid in tx_exons:
            continue
        by_chrom: Dict[Tuple[str, str], List[Tuple[int, int]]] = defaultdict(list)
        for chrom, s, e, st in parts:
            by_chrom[(chrom, st)].append((s, e))
        merged: List[Tuple[str, int, int, str]] = []
        for (chrom, st), ivs in by_chrom.items():
            ivs.sort()
            cur_s, cur_e = ivs[0]
            for s, e in ivs[1:]:
                if s <= cur_e + 1:
                    if e > cur_e:
                        cur_e = e
                else:
                    merged.append((chrom, cur_s, cur_e, st))
                    cur_s, cur_e = s, e
            merged.append((chrom, cur_s, cur_e, st))
        merged.sort(key=lambda x: x[1])
        tx_exons[tid] = merged

    tx2gene_tsv = out_dir / "tx2gene.tsv"
    clean_gtf = out_dir / "cleaned.gtf"
    transcripts_fa = out_dir / "transcripts.fa"
    gene_lengths: Dict[str, int] = defaultdict(int)

    with tx2gene_tsv.open("w", encoding="utf-8", newline="\n") as t2g, clean_gtf.open(
        "w", encoding="utf-8", newline="\n"
    ) as gtf, transcripts_fa.open("w", encoding="utf-8", newline="\n") as tfa:
        t2g.write("transcript_id\tgene_id\n")
        for tid in sorted(tx_exons):
            gid = tx_to_gene.get(tid, tid)
            t2g.write(f"{tid}\t{gid}\n")
            exons = sorted(tx_exons[tid], key=lambda x: x[1])
            strand = exons[0][3]
            seq_parts = []
            tx_len = 0
            for chrom, s, e, st in exons:
                gtf.write(
                    f'{chrom}\tPhytoFlow\texon\t{s}\t{e}\t.\t{st}\t.\tgene_id "{gid}"; transcript_id "{tid}";\n'
                )
                seg = genome_seqs.get(chrom, "")[max(0, s - 1) : e]
                seq_parts.append(seg)
                tx_len += len(seg)
            gene_lengths[gid] = max(gene_lengths[gid], tx_len)
            tx_seq = "".join(seq_parts)
            if strand == "-":
                tx_seq = revcomp(tx_seq)
            if tx_seq:
                tfa.write(f">{tid} gene={gid}\n")
                for i in range(0, len(tx_seq), 80):
                    tfa.write(tx_seq[i : i + 80] + "\n")

    return clean_gtf, tx2gene_tsv, transcripts_fa, dict(gene_lengths)


def read_sample_sheet(path: Path) -> List[Dict[str, str]]:
    text = path.read_text(encoding="utf-8-sig")
    delim = "\t" if "\t" in text.splitlines()[0] else ","
    rows = []
    for row in csv.DictReader(text.splitlines(), delimiter=delim):
        norm = {k.strip().lower(): (v or "").strip() for k, v in row.items() if k}
        if norm.get("sample"):
            rows.append(norm)
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    args = parser.parse_args()

    cfg = json.loads(Path(args.config).read_text(encoding="utf-8"))
    work_dir = Path(cfg["work_dir"])
    results_dir = work_dir / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    state = StateWriter(work_dir / "remote_state.json")

    conda_base = os.path.expanduser(cfg["conda_base"])
    rna_bin = os.path.join(conda_base, "envs", cfg["rna_env"], "bin")
    r_bin = os.path.join(conda_base, "envs", cfg["r_env"], "bin")
    env = os.environ.copy()
    env["PATH"] = f"{rna_bin}:{r_bin}:{env.get('PATH', '')}"

    threads = max(1, min(int(cfg.get("threads", 4)), 32))
    resume = bool(cfg.get("resume", True))
    input_type = str(cfg.get("input_type", "fastq")).lower()
    aligner = str(cfg.get("aligner", "salmon")).lower()
    de_method = str(cfg.get("de_method", "deseq2")).lower()
    app_version = str(cfg.get("app_version", "0.5.0"))
    commands_log: List[str] = []
    qc_summary: Dict[str, Dict[str, float]] = {}
    input_checksums: Dict[str, str] = {}
    expression_unit = "TPM"

    try:
        if de_method not in ("deseq2", "edger"):
            raise RuntimeError(f"Unsupported remote R de_method '{de_method}'. Supported: 'deseq2', 'edger'.")

        # Step 1: Pre-flight
        state.set_step("preflight", "running", 10, f"Validating inputs ({input_type} mode)")
        sample_sheet_path = Path(cfg["sample_sheet"])
        samples = read_sample_sheet(sample_sheet_path)
        if not samples:
            raise RuntimeError("Sample sheet is empty.")
        sample_groups = {s["sample"]: s["condition"] for s in samples}
        (results_dir / "sample_groups.json").write_text(json.dumps(sample_groups, indent=2), encoding="utf-8")
        input_checksums[sample_sheet_path.name] = sha256_short(sample_sheet_path)

        counts_tsv = results_dir / "counts_matrix.tsv"
        tpm_tsv = results_dir / "tpm_matrix.tsv"
        cpm_tsv = results_dir / "cpm_matrix.tsv"

        if input_type == "matrix":
            # First-class remote matrix route: validate count matrix -> honest CPM -> R DESeq2/edgeR directly
            src_counts = Path(cfg.get("counts_matrix", ""))
            if not src_counts.exists():
                raise RuntimeError(f"Remote matrix mode requires an existing counts_matrix file: '{src_counts}'")
            input_checksums[src_counts.name] = sha256_short(src_counts)
            raw_text = src_counts.read_text(encoding="utf-8-sig").splitlines()
            if len(raw_text) < 2:
                raise RuntimeError("Count matrix has fewer than 2 lines.")
            delim = "\t" if "\t" in raw_text[0] else ","
            header = [h.strip() for h in raw_text[0].split(delim)]
            s_cols = header[1:]
            missing_s = [s["sample"] for s in samples if s["sample"] not in s_cols]
            if missing_s:
                raise RuntimeError(f"Sample sheet entries missing in count matrix: {missing_s}")

            rows_parsed = []
            col_sums = [0.0] * len(s_cols)
            for ln in raw_text[1:]:
                if not ln.strip():
                    continue
                parts = ln.split(delim)
                if len(parts) < len(header):
                    continue
                gid = parts[0].strip()
                vals = [float(x) for x in parts[1 : len(header)]]
                for j, v in enumerate(vals):
                    col_sums[j] += v
                rows_parsed.append((gid, vals))

            with counts_tsv.open("w", encoding="utf-8", newline="\n") as cfh, cpm_tsv.open(
                "w", encoding="utf-8", newline="\n"
            ) as pfh:
                cfh.write("gene_id\t" + "\t".join(s_cols) + "\n")
                pfh.write("gene_id\t" + "\t".join(s_cols) + "\n")
                for gid, vals in rows_parsed:
                    cfh.write(gid + "\t" + "\t".join(str(int(round(v))) for v in vals) + "\n")
                    cpms = [(v / (col_sums[j] / 1e6)) if col_sums[j] > 0 else 0.0 for j, v in enumerate(vals)]
                    pfh.write(gid + "\t" + "\t".join(f"{c:.4f}" for c in cpms) + "\n")

            expression_unit = "CPM"
            state.set_step("preflight", "completed", 20, f"Validated count matrix ({len(rows_parsed)} genes, {len(s_cols)} samples)")
            state.set_step("qc", "skipped", 40, "Skipped FASTQ QC (matrix input)")
            state.set_step("quant", "skipped", 68, "Skipped alignment/quantification (matrix input; computed CPM)")
        else:
            if aligner not in ("salmon", "hisat2", "hisat2_featurecounts"):
                raise RuntimeError(
                    f"Unsupported remote aligner '{aligner}'. Remote SSH RNA-seq supports 'salmon' or 'hisat2_featurecounts' (not '{aligner}')."
                )
            genome_fa = Path(cfg["genome_fasta"])
            gff_path = Path(cfg["annotation_gff"])
            if not genome_fa.exists() or not gff_path.exists():
                raise RuntimeError(f"Missing reference genome ({genome_fa}) or annotation ({gff_path}) for FASTQ mode.")
            input_checksums[genome_fa.name] = sha256_short(genome_fa)
            input_checksums[gff_path.name] = sha256_short(gff_path)

            # Screen PE reads for 3'-UMI/poly(T) protocol mismatch BEFORE running fastp/alignment!
            for s in samples[:3]:
                fq1 = Path(s["fastq_1"])
                fq2 = Path(s["fastq_2"]) if s.get("fastq_2") else None
                if fq2 and fq1.exists() and fq2.exists():
                    ok_proto, proto_msg = check_pe_library_protocol(fq1, fq2)
                    if not ok_proto:
                        raise RuntimeError(f"Sample '{s['sample']}': {proto_msg}")

            ref_dir = work_dir / "ref_clean"
            clean_gtf, tx2gene_tsv, transcripts_fa, gene_lengths = clean_gff_and_extract_transcripts(
                genome_fa, gff_path, ref_dir
            )
            state.set_step(
                "preflight",
                "completed",
                18,
                f"Prepared {len(gene_lengths)} plant genes from {gff_path.name} ({len(samples)} samples)",
            )

            # Step 2: fastp QC
            state.set_step("qc", "running", 24, f"Running fastp QC on {len(samples)} samples ({threads} threads)")
            qc_dir = work_dir / "qc"
            qc_dir.mkdir(exist_ok=True)
            clean_fastqs: Dict[str, Tuple[Path, Optional[Path]]] = {}
            fastp_threads = min(threads, 8)

            for idx_s, s in enumerate(samples, start=1):
                sname = s["sample"]
                fq1 = Path(s["fastq_1"])
                fq2 = Path(s["fastq_2"]) if s.get("fastq_2") else None
                if fq1.exists():
                    input_checksums[fq1.name] = sha256_short(fq1)
                if fq2 and fq2.exists():
                    input_checksums[fq2.name] = sha256_short(fq2)
                out1 = qc_dir / f"{sname}_clean_1.fastq.gz"
                out2 = qc_dir / f"{sname}_clean_2.fastq.gz" if fq2 else None
                jpath = qc_dir / f"{sname}_fastp.json"
                hpath = qc_dir / f"{sname}_fastp.html"
                done_flag = qc_dir / f"{sname}.done"

                qc_pct = 24 + int(14 * (idx_s - 1) / max(1, len(samples)))
                state.set_step("qc", "running", qc_pct, f"fastp QC sample {idx_s}/{len(samples)}: {sname}")
                if not (resume and done_flag.exists() and out1.exists() and jpath.exists()):
                    cmd = ["fastp", "-i", str(fq1), "-o", str(out1), "-w", str(fastp_threads), "-j", str(jpath), "-h", str(hpath)]
                    if fq2 and out2:
                        cmd.extend(["-I", str(fq2), "-O", str(out2)])
                    run_cmd(cmd, env, commands_log)
                    done_flag.write_text("ok\n", encoding="utf-8")

                jdata = json.loads(jpath.read_text(encoding="utf-8"))
                after = jdata.get("summary", {}).get("after_filtering", {})
                qc_summary[sname] = {
                    "total_reads": after.get("total_reads", 0),
                    "q30_pct": round(float(after.get("q30_rate", 0.0)) * 100.0, 2),
                    "gc_pct": round(float(after.get("gc_content", 0.0)) * 100.0, 2),
                }
                clean_fastqs[sname] = (out1, out2)

            (results_dir / "qc_summary.json").write_text(json.dumps(qc_summary, indent=2), encoding="utf-8")
            state.set_step("qc", "completed", 40, f"fastp QC finished for {len(samples)} samples")

            # Step 3: Alignment & Quantification
            state.set_step("quant", "running", 46, f"Running {aligner} quantification ({threads} threads)")
            sample_names = [s["sample"] for s in samples]

            if aligner == "salmon":
                idx_dir = work_dir / "salmon_idx"
                if not (resume and (idx_dir / "versionInfo.json").exists()):
                    run_cmd(
                        ["salmon", "index", "-t", str(transcripts_fa), "-i", str(idx_dir), "-k", "23", "-p", str(threads)],
                        env,
                        commands_log,
                    )
                tx2gene: Dict[str, str] = {}
                with tx2gene_tsv.open("r", encoding="utf-8") as fh:
                    next(fh, None)
                    for line in fh:
                        t, g = line.strip().split("\t")[:2]
                        tx2gene[t] = g

                gene_counts: Dict[str, Dict[str, float]] = {g: {s: 0.0 for s in sample_names} for g in gene_lengths}
                gene_tpm: Dict[str, Dict[str, float]] = {g: {s: 0.0 for s in sample_names} for g in gene_lengths}

                for idx_s, sname in enumerate(sample_names, start=1):
                    q_pct = 46 + int(20 * (idx_s - 1) / max(1, len(sample_names)))
                    state.set_step("quant", "running", q_pct, f"Salmon quant sample {idx_s}/{len(sample_names)}: {sname}")
                    out1, out2 = clean_fastqs[sname]
                    q_dir = work_dir / "salmon_quant" / sname
                    qsf = q_dir / "quant.sf"
                    if not (resume and qsf.exists()):
                        cmd = ["salmon", "quant", "-i", str(idx_dir), "-l", "A", "-p", str(threads), "--validateMappings", "-o", str(q_dir)]
                        if out2:
                            cmd.extend(["-1", str(out1), "-2", str(out2)])
                        else:
                            cmd.extend(["-r", str(out1)])
                        run_cmd(cmd, env, commands_log)

                    with qsf.open("r", encoding="utf-8") as fh:
                        reader = csv.DictReader(fh, delimiter="\t")
                        for row in reader:
                            gid = tx2gene.get(row["Name"], row["Name"])
                            if gid not in gene_counts:
                                gene_counts[gid] = {s: 0.0 for s in sample_names}
                                gene_tpm[gid] = {s: 0.0 for s in sample_names}
                            gene_counts[gid][sname] += float(row["NumReads"])
                            gene_tpm[gid][sname] += float(row["TPM"])

                with counts_tsv.open("w", encoding="utf-8", newline="\n") as cfh, tpm_tsv.open(
                    "w", encoding="utf-8", newline="\n"
                ) as tfh:
                    cfh.write("gene_id\t" + "\t".join(sample_names) + "\n")
                    tfh.write("gene_id\t" + "\t".join(sample_names) + "\n")
                    for gid in sorted(gene_counts):
                        cfh.write(gid + "\t" + "\t".join(str(int(round(gene_counts[gid][s]))) for s in sample_names) + "\n")
                        tfh.write(gid + "\t" + "\t".join(f"{gene_tpm[gid][s]:.4f}" for s in sample_names) + "\n")
            elif aligner in ("hisat2", "hisat2_featurecounts"):
                # HISAT2 + piped samtools sort (zero uncompressed SAM written) + featureCounts
                idx_prefix = work_dir / "hisat2_idx" / "genome"
                idx_prefix.parent.mkdir(exist_ok=True)
                if not (resume and Path(f"{idx_prefix}.1.ht2").exists()):
                    plain_genome = genome_fa
                    if str(genome_fa).lower().endswith(".gz"):
                        plain_genome = ref_dir / "genome_uncompressed.fa"
                        with gzip.open(genome_fa, "rb") as src, plain_genome.open("wb") as dst:
                            shutil.copyfileobj(src, dst)
                    run_cmd(["hisat2-build", "-p", str(threads), str(plain_genome), str(idx_prefix)], env, commands_log)

                bam_dir = work_dir / "bams"
                bam_dir.mkdir(exist_ok=True)
                bams: List[Path] = []
                is_pe = any(clean_fastqs[s][1] is not None for s in sample_names)
                for idx_s, sname in enumerate(sample_names, start=1):
                    q_pct = 46 + int(18 * (idx_s - 1) / max(1, len(sample_names)))
                    state.set_step("quant", "running", q_pct, f"HISAT2+samtools sample {idx_s}/{len(sample_names)}: {sname}")
                    out1, out2 = clean_fastqs[sname]
                    bam = bam_dir / f"{sname}.sorted.bam"
                    bams.append(bam)
                    if not (resume and bam.exists() and Path(f"{bam}.bai").exists()):
                        h_cmd = ["hisat2", "-p", str(threads), "-x", str(idx_prefix)]
                        if out2:
                            h_cmd.extend(["-1", str(out1), "-2", str(out2)])
                        else:
                            h_cmd.extend(["-U", str(out1)])
                        s_cmd = ["samtools", "sort", "-@", str(min(threads, 4)), "-o", str(bam), "-"]
                        commands_log.append(" ".join(h_cmd) + " | " + " ".join(s_cmd))
                        p1 = subprocess.Popen(h_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
                        p2 = subprocess.Popen(s_cmd, stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
                        assert p1.stdout is not None
                        p1.stdout.close()
                        _, err2 = p2.communicate()
                        _, err1 = p1.communicate()
                        if p1.returncode != 0 or p2.returncode != 0:
                            raise RuntimeError(f"HISAT2/samtools failed for {sname}: {err1.decode(errors='ignore')[-300:]} {err2.decode(errors='ignore')[-300:]}")
                        run_cmd(["samtools", "index", str(bam)], env, commands_log)

                fc_raw = work_dir / "featurecounts.txt"
                fc_cmd = ["featureCounts", "-T", str(threads), "-a", str(clean_gtf), "-t", "exon", "-g", "gene_id", "-o", str(fc_raw)]
                if is_pe:
                    fc_cmd.extend(["-p", "--countReadPairs"])
                fc_cmd.extend(str(b) for b in bams)
                run_cmd(fc_cmd, env, commands_log)

                rows = []
                with fc_raw.open("r", encoding="utf-8") as fh:
                    for line in fh:
                        if line.startswith("#"):
                            continue
                        rows.append(line.rstrip("\n").split("\t"))
                data_rows = rows[1:]
                rpk_sums = [0.0] * len(sample_names)
                parsed = []
                for r in data_rows:
                    gid = r[0]
                    length_kb = max(float(r[5]) / 1000.0, 0.1)
                    cnts = [int(float(v)) for v in r[6 : 6 + len(sample_names)]]
                    rpks = [c / length_kb for c in cnts]
                    for j, val in enumerate(rpks):
                        rpk_sums[j] += val
                    parsed.append((gid, cnts, rpks))

                with counts_tsv.open("w", encoding="utf-8", newline="\n") as cfh, tpm_tsv.open(
                    "w", encoding="utf-8", newline="\n"
                ) as tfh:
                    cfh.write("gene_id\t" + "\t".join(sample_names) + "\n")
                    tfh.write("gene_id\t" + "\t".join(sample_names) + "\n")
                    for gid, cnts, rpks in parsed:
                        cfh.write(gid + "\t" + "\t".join(str(c) for c in cnts) + "\n")
                        tpms = [(rpks[j] / (rpk_sums[j] / 1e6)) if rpk_sums[j] > 0 else 0.0 for j in range(len(sample_names))]
                        tfh.write(gid + "\t" + "\t".join(f"{t:.4f}" for t in tpms) + "\n")

            state.set_step("quant", "completed", 68, f"Quantification completed via {aligner}")

        # Step 4 & 5: R DESeq2/edgeR + non-model plant GO/KEGG enrichment
        state.set_step("de", "running", 74, f"Running R {de_method} & GO/KEGG enrichment")
        rscript_bin = os.path.join(r_bin, "Rscript")
        if not os.path.exists(rscript_bin):
            rscript_bin = shutil.which("Rscript", path=env["PATH"]) or "Rscript"
        deg_out = results_dir / "deg_results.tsv"
        enrich_out = results_dir / "enrichment_results.tsv"
        annot_arg = cfg.get("annotation_table") or "NONE"
        if annot_arg != "NONE" and Path(annot_arg).exists():
            input_checksums[Path(annot_arg).name] = sha256_short(Path(annot_arg))

        r_cmd = [
            rscript_bin,
            cfg["r_script_path"],
            str(counts_tsv),
            str(cfg["sample_sheet"]),
            cfg.get("control_group", "Control"),
            cfg.get("treatment_group", "Treatment"),
            de_method,
            str(cfg.get("log2fc_threshold", 1.0)),
            str(cfg.get("padj_threshold", 0.05)),
            annot_arg,
            str(deg_out),
            str(enrich_out),
        ]
        run_cmd(r_cmd, env, commands_log)
        state.set_step("de", "completed", 84, f"R {de_method} differential expression completed")
        state.set_step("enrich", "completed", 90, "Non-model plant GO/KEGG enrichment completed")

        # Write Reproducibility Bundle
        bundle = {
            "schema_version": "1.0",
            "app_name": "PhytoFlow",
            "app_version": app_version,
            "job_id": cfg["job_id"],
            "generated_at": utc_now(),
            "execution_mode": "remote_ssh",
            "platform_info": {
                "os": platform.platform(),
                "hostname": platform.node(),
                "python": platform.python_version(),
            },
            "tool_versions": {
                "fastp": get_tool_version("fastp", "--version", env),
                "salmon": get_tool_version("salmon", "--version", env),
                "hisat2": get_tool_version("hisat2", "--version", env),
                "samtools": get_tool_version("samtools", "--version", env),
                "featureCounts": get_tool_version("featureCounts", "-v", env),
                "Rscript": get_tool_version(rscript_bin, "--version", env),
            },
            "input_checksums": input_checksums,
            "parameters": {
                "input_type": input_type,
                "expression_unit": expression_unit,
                "aligner": aligner if input_type != "matrix" else "matrix_only",
                "de_method": de_method,
                "threads": threads,
                "control_group": cfg.get("control_group"),
                "treatment_group": cfg.get("treatment_group"),
                "log2fc_threshold": cfg.get("log2fc_threshold"),
                "padj_threshold": cfg.get("padj_threshold"),
            },
            "commands": commands_log,
            "citations": [
                f"PhytoFlow v{app_version} (MIT License)",
                "Chen et al. (2018) fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics.",
                "Patro et al. (2017) Salmon provides fast and bias-aware quantification of transcript expression. Nature Methods.",
                "Kim et al. (2019) Graph-based genome alignment and genotyping with HISAT2. Nature Biotechnology.",
                "Liao et al. (2014) featureCounts: an efficient general purpose program for assigning sequence reads. Bioinformatics.",
                "Love et al. (2014) Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology.",
            ],
        }
        (results_dir / "reproducibility_bundle.json").write_text(json.dumps(bundle, indent=2), encoding="utf-8")
        state.finish("completed")
    except Exception as exc:
        traceback.print_exc()
        state.finish("failed", error=str(exc))
        sys.exit(1)


if __name__ == "__main__":
    main()
