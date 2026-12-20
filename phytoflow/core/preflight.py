"""Plant-focused Pre-flight Validator & GFF3 Auto-Cleaner.

Catches common plant genomics failure modes BEFORE launching multi-hour RNA-seq jobs:
- FASTQ integrity (plain or .gz) and SE/PE automatic pairing
- Reference Genome FASTA <-> GFF3/GTF chromosome naming consistency (exact & case/prefix drift)
- Plant GFF3 multi-isoform redundancy -> automatic longest-transcript extraction & tx2gene mapping
- Sample sheet validation & biological replicate checks
- Memory / compute guardrails for large plant genomes (e.g., Brassica, Zea, Triticum)
"""

from __future__ import annotations

import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path

from phytoflow.core import worker_contract as contract
from typing import Dict, List, Optional, Set, Tuple

from phytoflow.core.models import CheckItem, PreflightReport, PreflightRequest, SampleEntry

FASTQ_EXTENSIONS = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
PE_PATTERNS = [
    (re.compile(r"^(.+?)(?:_R1_001|_R1|_1|\.R1|\.1)$", re.IGNORECASE), 1),
    (re.compile(r"^(.+?)(?:_R2_001|_R2|_2|\.R2|\.2)$", re.IGNORECASE), 2),
]
ILLUMINA_LANE_RE = re.compile(r"^(.+?)(?:_S\d+)?_(L\d{3})$", re.IGNORECASE)


def _open_maybe_gz(path: Path):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("rt", encoding="utf-8", errors="replace")


def strip_fastq_ext(filename: str) -> str:
    lower = filename.lower()
    for ext in FASTQ_EXTENSIONS:
        if lower.endswith(ext):
            return filename[: -len(ext)]
    return Path(filename).stem


def discover_fastq_samples(fastq_dir: Path) -> Tuple[List[SampleEntry], List[str]]:
    """Scan a directory and automatically pair PE or detect SE FASTQ files (with Illumina lane detection)."""
    warnings: List[str] = []
    if not fastq_dir.exists() or not fastq_dir.is_dir():
        return [], [f"FASTQ directory not found: {fastq_dir}"]

    files = sorted(
        p for p in fastq_dir.iterdir()
        if p.is_file() and any(p.name.lower().endswith(ext) for ext in FASTQ_EXTENSIONS)
    )
    if not files:
        return [], [f"No FASTQ files ({', '.join(FASTQ_EXTENSIONS)}) found in {fastq_dir}"]

    grouped: Dict[str, Dict[int, Path]] = defaultdict(dict)
    singles: List[Tuple[str, Path]] = []

    for f in files:
        stem = strip_fastq_ext(f.name)
        matched = False
        for regex, mate in PE_PATTERNS:
            m = regex.match(stem)
            if m:
                sample = m.group(1)
                grouped[sample][mate] = f
                matched = True
                break
        if not matched:
            singles.append((stem, f))

    # Detect Illumina multi-lane suffixes (e.g., SampleA_S1_L001_R1_001 / SampleA_S1_L002_R1_001)
    bio_to_lanes: Dict[str, List[Tuple[str, str]]] = defaultdict(list)
    for raw_sample in sorted(grouped.keys()):
        lm = ILLUMINA_LANE_RE.match(raw_sample)
        if lm:
            bio_to_lanes[lm.group(1)].append((raw_sample, lm.group(2).upper()))

    rename_single_lane: Dict[str, str] = {}
    for bio_sample, lane_entries in sorted(bio_to_lanes.items()):
        if len(lane_entries) > 1:
            lane_tags = ", ".join(ltag for _, ltag in lane_entries)
            warnings.append(
                f"Multi-lane Illumina FASTQ detected for biological sample '{bio_sample}' ({lane_tags}). "
                f"Concatenate technical lanes per sample before differential expression so lanes are not treated as biological replicates."
            )
        elif bio_sample not in grouped:
            rename_single_lane[lane_entries[0][0]] = bio_sample

    samples: List[SampleEntry] = []
    for raw_sample, mates in sorted(grouped.items()):
        sample = rename_single_lane.get(raw_sample, raw_sample)
        if 1 in mates and 2 in mates:
            samples.append(
                SampleEntry(
                    sample=sample,
                    condition="Unassigned",
                    fastq_1=str(mates[1]),
                    fastq_2=str(mates[2]),
                    layout="PE",
                )
            )
        elif 1 in mates:
            warnings.append(f"Sample '{sample}' has R1 ({mates[1].name}) but missing R2; treated as SE.")
            samples.append(SampleEntry(sample=sample, condition="Unassigned", fastq_1=str(mates[1]), layout="SE"))
        elif 2 in mates:
            warnings.append(f"Sample '{sample}' has R2 ({mates[2].name}) without R1.")

    for sample, f in singles:
        samples.append(SampleEntry(sample=sample, condition="Unassigned", fastq_1=str(f), layout="SE"))

    return samples, warnings


def validate_fastq_header(path: Path) -> Tuple[bool, str]:
    """Read the first FASTQ record to verify format & gzip integrity."""
    try:
        with _open_maybe_gz(path) as fh:
            lines = [fh.readline().rstrip("\r\n") for _ in range(4)]
        if len(lines) < 4 or not all(lines):
            return False, f"File appears truncated or empty: {path.name}"
        if not lines[0].startswith("@"):
            return False, f"Invalid FASTQ header (expected '@'): {path.name}"
        if not lines[2].startswith("+"):
            return False, f"Invalid FASTQ separator (expected '+'): {path.name}"
        if len(lines[1]) != len(lines[3]):
            return False, f"Sequence/quality length mismatch ({len(lines[1])} vs {len(lines[3])}) in {path.name}"
        return True, f"Valid FASTQ (read length {len(lines[1])} bp)"
    except Exception as exc:
        return False, f"Failed to read {path.name}: {exc}"


def check_pe_library_protocol(fq1: Path, fq2: Path, max_reads: int = 2000) -> Dict[str, object]:
    """Screen paired-end FASTQs for 3'-tag/UMI/BRB-seq mate asymmetry incompatible with standard PE alignment."""

    try:
        (n1, pt1, len1), (n2, pt2, len2) = contract.paired_profile(fq1, fq2, max_reads)
    except (ValueError, OSError, EOFError) as exc:
        return {"ok": False, "suspicious_3prime": False, "reads_checked": 0, "reason": str(exc)}
    asym_poly_t = (pt1 >= 25.0 and pt2 < 10.0) or (pt2 >= 25.0 and pt1 < 10.0)
    asym_len = (len1 <= 32.0 and len2 >= 50.0) or (len2 <= 32.0 and len1 >= 50.0)
    suspicious = asym_poly_t or asym_len
    reasons: List[str] = []
    if asym_poly_t:
        reasons.append(f"strong mate poly(T)10 asymmetry (R1={pt1:.1f}% vs R2={pt2:.1f}%)")
    if asym_len:
        reasons.append(f"strong mate length asymmetry (R1 median={len1:.0f} bp vs R2 median={len2:.0f} bp)")

    return {
        "ok": not suspicious,
        "suspicious_3prime": suspicious,
        "reads_checked": min(n1, n2),
        "r1_poly_t_pct": pt1,
        "r2_poly_t_pct": pt2,
        "r1_median_len": len1,
        "r2_median_len": len2,
        "reason": "; ".join(reasons),
    }


def inspect_genome_fasta(fasta_path: Path) -> Dict[str, object]:
    """Summarize plant reference FASTA (chromosomes, total size, GC%)."""
    chrom_lengths: Dict[str, int] = {}
    gc = 0
    total = 0
    current: Optional[str] = None
    with _open_maybe_gz(fasta_path) as fh:
        for line in fh:
            if not line or line.startswith(";"):
                continue
            if line.startswith(">"):
                current = line[1:].strip().split()[0]
                chrom_lengths[current] = 0
            elif current is not None:
                seq = line.strip().upper()
                n = len(seq)
                chrom_lengths[current] += n
                total += n
                gc += seq.count("G") + seq.count("C")

    return {
        "chrom_count": len(chrom_lengths),
        "chrom_names": list(chrom_lengths.keys()),
        "chrom_lengths": chrom_lengths,
        "total_bp": total,
        "total_mb": round(total / 1_000_000, 3),
        "gc_pct": round((gc / total * 100.0), 2) if total else 0.0,
    }


def normalize_plant_gene_id(raw_id: str, attrs: Dict[str, str]) -> str:
    """Normalize NCBI RefSeq/Ensembl/Phytozome plant gene IDs (e.g., 'gene-AT1G01010' / 'gene:BjuA001' -> clean ID)."""
    gid = raw_id.split(",")[0].strip()
    if gid.startswith("gene-") or gid.startswith("gene:"):
        gid = gid[5:]
    # Prefer canonical locus_tag when RefSeq uses numeric/LOC placeholder IDs
    locus = (attrs.get("locus_tag") or "").strip()
    if locus and (gid.startswith("LOC") or gid.isdigit() or gid == locus):
        return locus
    return gid


_normalize_plant_gene_id = normalize_plant_gene_id


def _parse_gff_attrs(attr_str: str) -> Dict[str, str]:
    """Parse both GFF3 (key=value;) and GTF (key \"value\";) attribute columns."""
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


def inspect_gff(gff_path: Path) -> Dict[str, object]:
    """Parse plant GFF3/GTF to detect dirty-format issues and isoform redundancy."""
    chroms: Set[str] = set()
    genes: Set[str] = set()
    transcripts: Dict[str, str] = {}  # tx_id -> gene_id
    tx_exon_len: Dict[str, int] = defaultdict(int)
    orphan_exons = 0
    malformed_lines = 0
    feature_counts: Dict[str, int] = defaultdict(int)

    with _open_maybe_gz(gff_path) as fh:
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                malformed_lines += 1
                continue
            chrom, _src, ftype, start_s, end_s, _score, _strand, _phase, attr_s = cols[:9]
            chroms.add(chrom)
            ftype_l = ftype.lower()
            feature_counts[ftype_l] += 1
            attrs = _parse_gff_attrs(attr_s)
            try:
                span = max(0, int(end_s) - int(start_s) + 1)
            except ValueError:
                malformed_lines += 1
                continue

            if ftype_l == "gene":
                gid = attrs.get("ID") or attrs.get("gene_id")
                if gid:
                    genes.add(_normalize_plant_gene_id(gid, attrs))
            elif ftype_l in ("mrna", "transcript", "lnc_rna", "ncrna", "primary_transcript"):
                tid = attrs.get("ID") or attrs.get("transcript_id")
                raw_gid = attrs.get("Parent") or attrs.get("gene_id") or attrs.get("locus_tag") or tid
                if tid and raw_gid:
                    gid = _normalize_plant_gene_id(raw_gid, attrs)
                    transcripts[tid] = gid
                    genes.add(gid)
            elif ftype_l == "exon":
                parent = attrs.get("Parent") or attrs.get("transcript_id")
                raw_gid = attrs.get("gene_id") or attrs.get("locus_tag")
                if not parent:
                    orphan_exons += 1
                    continue
                for tid in parent.split(","):
                    tx_exon_len[tid] += span
                    if tid not in transcripts and raw_gid:
                        gid = _normalize_plant_gene_id(raw_gid, attrs)
                        transcripts[tid] = gid
                        genes.add(gid)

    # Compute isoforms per gene
    gene_to_txs: Dict[str, List[Tuple[str, int]]] = defaultdict(list)
    for tid, gid in transcripts.items():
        gene_to_txs[gid].append((tid, tx_exon_len.get(tid, 0)))

    multi_isoform_genes = sum(1 for txs in gene_to_txs.values() if len(txs) > 1)
    return {
        "chrom_names": sorted(chroms),
        "chrom_count": len(chroms),
        "gene_count": len(genes),
        "transcript_count": len(transcripts),
        "multi_isoform_genes": multi_isoform_genes,
        "orphan_exons": orphan_exons,
        "malformed_lines": malformed_lines,
        "feature_counts": dict(feature_counts),
    }


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def clean_plant_gff_and_extract_transcripts(
    genome_fasta: Path,
    gff_path: Path,
    out_dir: Path,
) -> Dict[str, str]:
    """Auto-clean plant GFF3: standardize chrom names, extract longest isoform per gene, emit tx2gene & transcripts.fa."""
    out_dir.mkdir(parents=True, exist_ok=True)

    # Load genome sequences
    genome_seqs: Dict[str, str] = {}
    cur_name: Optional[str] = None
    chunks: List[str] = []
    with _open_maybe_gz(genome_fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur_name is not None:
                    genome_seqs[cur_name] = "".join(chunks).upper()
                cur_name = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if cur_name is not None:
            genome_seqs[cur_name] = "".join(chunks).upper()

    # Build forgiving chrom name lookup (handles Chr1 <-> chr1 <-> 1)
    cleaned_lines = ["##gff-version 3"]
    with _open_maybe_gz(gff_path) as fh:
        tx_to_gene, tx_exons, *_ = contract.parse_models(
            fh, genome_seqs, _parse_gff_attrs, _normalize_plant_gene_id,
            cleaned=cleaned_lines, audit=out_dir / "transcript_audit.tsv",
        )

    gene_best_tx: Dict[str, Tuple[str, int]] = {}
    for tid, exons in tx_exons.items():
        gid = tx_to_gene.get(tid, tid)
        tx_to_gene[tid] = gid
        length = sum(max(0, e - s + 1) for _, s, e, _ in exons)
        prev = gene_best_tx.get(gid)
        if prev is None or length > prev[1] or (length == prev[1] and tid < prev[0]):
            gene_best_tx[gid] = (tid, length)

    cleaned_gff = out_dir / "cleaned.gff3"
    cleaned_gff.write_text("\n".join(cleaned_lines) + "\n", encoding="utf-8")

    tx2gene_path = out_dir / "tx2gene.tsv"
    longest_path = out_dir / "longest_isoforms.tsv"
    transcripts_fa = out_dir / "transcripts.fa"

    with tx2gene_path.open("w", encoding="utf-8", newline="\n") as tfh:
        tfh.write("transcript_id\tgene_id\n")
        for tid in sorted(tx_to_gene):
            tfh.write(f"{tid}\t{tx_to_gene[tid]}\n")

    with longest_path.open("w", encoding="utf-8", newline="\n") as lfh, transcripts_fa.open(
        "w", encoding="utf-8", newline="\n"
    ) as fafh:
        lfh.write("gene_id\tlongest_transcript_id\texon_length_bp\n")
        for gid in sorted(gene_best_tx):
            tid, length = gene_best_tx[gid]
            lfh.write(f"{gid}\t{tid}\t{length}\n")

        # Write ALL transcripts into transcripts.fa (for Salmon/Kallisto) with clean headers
        for tid in sorted(tx_exons):
            exons = sorted(tx_exons[tid], key=lambda x: x[1])
            strand = exons[0][3]
            parts = []
            for chrom, s, e, _ in exons:
                seq = genome_seqs.get(chrom, "")
                parts.append(seq[max(0, s - 1) : e])
            tx_seq = "".join(parts)
            if strand == "-":
                tx_seq = _revcomp(tx_seq)
            if tx_seq:
                fafh.write(f">{tid} gene={tx_to_gene.get(tid, tid)}\n")
                for i in range(0, len(tx_seq), 80):
                    fafh.write(tx_seq[i : i + 80] + "\n")

    return {
        "cleaned_gff": str(cleaned_gff),
        "tx2gene": str(tx2gene_path),
        "longest_isoforms": str(longest_path),
        "transcripts_fa": str(transcripts_fa),
        "num_genes": str(len(gene_best_tx)),
        "num_transcripts": str(len(tx_exons)),
    }


def load_sample_sheet(path: Path) -> Tuple[List[SampleEntry], List[CheckItem]]:
    """Load CSV/TSV sample grouping table and validate biological design."""
    checks: List[CheckItem] = []
    if not path.exists():
        checks.append(
            CheckItem(
                code="SAMPLE_SHEET_MISSING",
                severity="error",
                title="Sample sheet not found",
                title_zh="未找到样本分组表",
                detail=f"Path does not exist: {path}",
            )
        )
        return [], checks

    text = path.read_text(encoding="utf-8-sig", errors="replace")
    delim = "\t" if "\t" in text.partition("\n")[0] else ","
    reader = csv.DictReader(text.splitlines(), delimiter=delim)
    headers = {h.strip().lower(): h for h in (reader.fieldnames or [])}
    if "sample" not in headers or "condition" not in headers or len(headers) != len(reader.fieldnames or []):
        checks.append(
            CheckItem(
                code="SAMPLE_SHEET_COLS",
                severity="error",
                title="Invalid sample sheet columns",
                title_zh="样本分组表缺少必需列",
                detail=f"Found columns: {reader.fieldnames}. Required: sample, condition.",
                suggestion="Add 'sample' and 'condition' header columns.",
            )
        )
        return [], checks

    samples: List[SampleEntry] = []
    cond_counts: Dict[str, int] = defaultdict(int)
    seen: Set[str] = set()
    for row in reader:
        s = (row.get(headers["sample"]) or "").strip()
        c = (row.get(headers["condition"]) or "").strip()
        if not s or not c or None in row or None in row.values():
            checks.append(CheckItem(code="INVALID_SAMPLE", severity="error", title="Invalid sample sheet row",
                                    title_zh="分组表行格式错误", detail=f"Row {reader.line_num}"))
            continue
        if s in seen:
            checks.append(
                CheckItem(
                    code="DUPLICATE_SAMPLE",
                    severity="error",
                    title="Duplicate sample ID",
                    title_zh="样本名重复",
                    detail=f"Duplicate sample ID '{s}' in {path.name}",
                )
            )
        seen.add(s)
        cond_counts[c] += 1
        fq1 = (row.get(headers.get("fastq_1", "")) or "").strip() if "fastq_1" in headers else ""
        fq2 = (row.get(headers.get("fastq_2", "")) or "").strip() if "fastq_2" in headers else ""
        layout = "PE" if (fq1 and fq2) else ("SE" if fq1 else "MATRIX")
        samples.append(SampleEntry(sample=s, condition=c, fastq_1=fq1, fastq_2=fq2, layout=layout))

    if len(cond_counts) < 2:
        checks.append(
            CheckItem(
                code="CONDITION_COUNT",
                severity="error",
                title="Fewer than 2 experimental conditions",
                title_zh="实验分组少于 2 组",
                detail=f"Detected conditions: {dict(cond_counts)}",
                suggestion="Differential expression requires at least 2 groups (e.g., Control vs Treatment).",
            )
        )
    else:
        min_rep = min(cond_counts.values())
        if min_rep < 2:
            checks.append(
                CheckItem(
                    code="LOW_REPLICATES",
                    severity="warn",
                    title="Insufficient biological replicates",
                    title_zh="生物学重复数不足",
                    detail=f"Group sizes: {dict(cond_counts)}. Minimum replicates per group is {min_rep}.",
                    suggestion="DESeq2/edgeR strongly recommend >= 3 biological replicates per condition.",
                )
            )
        else:
            checks.append(
                CheckItem(
                    code="SAMPLE_SHEET_OK",
                    severity="pass",
                    title="Sample grouping sheet validated",
                    title_zh="样本分组表校验通过",
                    detail=f"{len(samples)} samples across {len(cond_counts)} groups: {dict(cond_counts)}",
                )
            )
    return samples, checks


def run_preflight(req: PreflightRequest) -> PreflightReport:
    """Execute complete pre-flight plant genomics check before launching a job."""
    checks: List[CheckItem] = []
    detected_samples: List[SampleEntry] = []
    genome_stats: Dict[str, object] = {}
    gff_stats: Dict[str, object] = {}
    recommended_engine = "kallisto" if req.mode == "local" else "salmon"

    if req.input_type == "public":
        from phytoflow.plant_studies import asset
        if req.mode != "local":
            raise ValueError("Local study only / 内置案例仅在本机运行")
        return run_preflight(PreflightRequest(
            mode="local",input_type="matrix",counts_matrix=str(asset("WT6_counts.tsv")),
            sample_sheet=str(asset("WT6_groups.csv")), control_group="Control",treatment_group="Treatment",
        ))

    if req.input_type == "demo":
        return PreflightReport(
            ok=False, summary="Legacy demo retired. Select a verified study or provide inputs.",
            summary_zh="旧合成案例已停用，请选择公开案例或导入文件。",
            checks=[CheckItem(code="LEGACY_INPUT", severity="error", title="Archived format",
                              title_zh="历史输入格式", detail="Use public or upload files.")],
            recommended_engine="matrix_only",
        )

    if req.mode == "remote_ssh" and not req.upload_local_inputs:
        return PreflightReport(ok=True, summary="Remote files will be checked on the server.",
            summary_zh="尚未读取远端文件，任务将在服务器上校验输入。",
            checks=[CheckItem(code="REMOTE_PATHS_DEFERRED", severity="warn", title="Remote validation pending",
                              title_zh="等待远端检查", detail="Sample groups, file contents and library layout are pending validation.")],
            recommended_engine="matrix_only" if req.input_type == "matrix" else "salmon")

    # 1. Sample sheet check (if provided)
    if req.sample_sheet:
        ss_samples, ss_checks = load_sample_sheet(Path(req.sample_sheet))
        checks.extend(ss_checks)
        detected_samples = ss_samples
        if req.control_group or req.treatment_group:
            try:
                contract.validate_samples([s.sample for s in ss_samples], [s.condition for s in ss_samples],
                                          req.control_group, req.treatment_group)
            except ValueError as exc:
                checks.append(CheckItem(code="INVALID_CONTRAST", severity="error", title="Invalid contrast",
                                        title_zh="对比分组不匹配", detail=str(exc)))

    # 2. Matrix-only mode check
    if req.input_type == "matrix":
        recommended_engine = "matrix_only"
        mpath = Path(req.counts_matrix) if req.counts_matrix else None
        if not mpath or not mpath.exists():
            checks.append(
                CheckItem(
                    code="MATRIX_MISSING",
                    severity="error",
                    title="Expression count matrix not found",
                    title_zh="未找到基因表达 Count 矩阵",
                    detail=f"Provided path: {req.counts_matrix or '(empty)'}",
                )
            )
        else:
            try:
                names = [s.sample for s in detected_samples]
                if not names:
                    with mpath.open(encoding="utf-8-sig") as stream:
                        line = stream.readline()
                        names = next(csv.reader([line], delimiter="\t" if "\t" in line else ","))[1:]
                cols, rows, _ = contract.read_counts(mpath, names)
                checks.append(CheckItem(code="MATRIX_OK", severity="pass", title="Count matrix validated",
                                        title_zh="计数矩阵校验通过", detail=f"{len(rows)} genes, {len(cols)} samples"))
            except (ValueError, csv.Error, OSError, StopIteration) as exc:
                checks.append(CheckItem(code="SAMPLE_MATRIX_MISMATCH" if "differ" in str(exc) else "MATRIX_FORMAT",
                                        severity="error", title="Invalid matrix", title_zh="计数矩阵校验失败", detail=str(exc)))
    else:
        # 3. Raw FASTQ mode check
        if req.mode == "local" or (req.fastq_dir and Path(req.fastq_dir).exists()):
            fq_dir = Path(req.fastq_dir)
            fq_samples, fq_warns = discover_fastq_samples(fq_dir)
            for w in fq_warns:
                checks.append(
                    CheckItem(
                        code="FASTQ_PAIRING",
                        severity="warn" if fq_samples else "error",
                        title="FASTQ discovery notice",
                        title_zh="FASTQ 配对检查提示",
                        detail=w,
                    )
                )
            if fq_samples:
                if len({s.layout for s in fq_samples}) != 1:
                    checks.append(CheckItem(code="MIXED_LAYOUT", severity="error", title="Mixed SE/PE libraries",
                                            title_zh="单端和双端文库不能混用", detail="Use a single library layout."))
                for s in fq_samples:
                    ok_hdr, hdr_msg = validate_fastq_header(Path(s.fastq_1))
                    if not ok_hdr:
                        checks.append(CheckItem(code="FASTQ_INTEGRITY", severity="error", title="FASTQ header integrity",
                                                title_zh="FASTQ 文件头异常", detail=f"{s.sample}: {hdr_msg}"))
                # Screen PE samples for 3'-tag/UMI/BRB-seq protocol incompatibility
                pe_samples = [s for s in fq_samples if s.layout == "PE" and s.fastq_1 and s.fastq_2]
                flagged_3p: List[str] = []
                for s in pe_samples:
                    proto = check_pe_library_protocol(Path(s.fastq_1), Path(s.fastq_2))
                    if not proto["ok"] and not proto["suspicious_3prime"]:
                        checks.append(CheckItem(code="FASTQ_INVALID", severity="error", title="Malformed paired FASTQ",
                                                title_zh="双端 FASTQ 格式错误", detail=f"{s.sample}: {proto['reason']}"))
                    if proto["suspicious_3prime"]:
                        flagged_3p.append(f"{s.sample} ({proto['reason']})")
                if flagged_3p:
                    checks.append(
                        CheckItem(
                            code="PROTOCOL_3PRIME_MISMATCH",
                            severity="error",
                            title="Paired-end reads look like 3'-tag/UMI/BRB-seq (incompatible with standard PE alignment)",
                            title_zh="检测到疑似 3' 端标签/UMI/BRB-seq 文库（与常规双端比对不兼容）",
                            detail="; ".join(flagged_3p),
                            suggestion=(
                                "Standard paired-end Salmon/HISAT2 treats R1 and R2 as symmetric cDNA mates. "
                                "For 3'-tag/UMI libraries (e.g. BRB-seq, 10x/CEL-seq), import the UMI-deduplicated raw count matrix "
                                "via Matrix mode or preprocess barcodes/UMIs with a dedicated UMI pipeline first."
                            ),
                        )
                    )
                elif pe_samples and not any(c.code == "FASTQ_INVALID" for c in checks):
                    checks.append(
                        CheckItem(
                            code="PROTOCOL_PE_OK",
                            severity="pass",
                            title="Paired-end library symmetry check passed",
                            title_zh="双端文库读段对称性检查通过",
                            detail=f"Screened {len(pe_samples)} PE sample(s); no 3'-UMI poly(T) mate asymmetry detected.",
                        )
                    )
                if not detected_samples:
                    detected_samples = fq_samples

            # Genome FASTA & GFF3 consistency check
            if req.genome_fasta and Path(req.genome_fasta).exists():
                genome_stats = inspect_genome_fasta(Path(req.genome_fasta))
                size_mb = float(genome_stats["total_mb"])
                checks.append(
                    CheckItem(
                        code="GENOME_OK",
                        severity="pass",
                        title="Reference genome parsed",
                        title_zh="植物参考基因组解析通过",
                        detail=f"{genome_stats['chrom_count']} sequences, {size_mb} Mb total, GC {genome_stats['gc_pct']}%.",
                    )
                )
                if size_mb > 500 and req.mode == "local":
                    checks.append(
                        CheckItem(
                            code="LARGE_PLANT_GENOME",
                            severity="warn",
                            title="Large plant genome detected (>500 Mb)",
                            title_zh="检测到大型植物基因组 (>500 Mb)",
                            detail=f"Genome size is {size_mb} Mb; classical alignment (HISAT2/STAR) may exhaust laptop RAM.",
                            suggestion="Switch to Remote SSH Mode or use lightweight Salmon/Kallisto quantification.",
                        )
                    )
                    recommended_engine = "kallisto" if req.mode == "local" else "salmon"
            elif req.mode == "local":
                checks.append(
                    CheckItem(
                        code="GENOME_MISSING",
                        severity="error",
                        title="Reference genome FASTA missing",
                        title_zh="缺少参考基因组 FASTA 文件",
                        detail=f"Provided path: {req.genome_fasta or '(empty)'}",
                    )
                )

            if req.annotation_gff and Path(req.annotation_gff).exists():
                gff_stats = inspect_gff(Path(req.annotation_gff))
                checks.append(
                    CheckItem(
                        code="GFF_PARSED",
                        severity="pass",
                        title="Plant GFF3/GTF annotation parsed",
                        title_zh="植物基因注释文件解析通过",
                        detail=(
                            f"{gff_stats['gene_count']} genes, {gff_stats['transcript_count']} transcripts "
                            f"({gff_stats['multi_isoform_genes']} multi-isoform genes)."
                        ),
                    )
                )
                if gff_stats["multi_isoform_genes"] and req.auto_clean_gff:
                    checks.append(
                        CheckItem(
                            code="ISOFORM_AUTOCLEAN",
                            severity="pass",
                            title="Plant isoform redundancy auto-handling enabled",
                            title_zh="已启用植物多可变剪接自动规范化",
                            detail=f"Will generate gene-level tx2gene map and longest-isoform summary for {gff_stats['multi_isoform_genes']} multi-isoform genes.",
                        )
                    )
                if gff_stats["orphan_exons"]:
                    checks.append(
                        CheckItem(
                            code="ORPHAN_EXONS",
                            severity="warn",
                            title="Orphan exons detected in GFF",
                            title_zh="注释文件存在缺少 Parent 属性的外显子",
                            detail=f"Found {gff_stats['orphan_exons']} orphan exon lines; auto-cleaner will filter invalid lines.",
                        )
                    )
                if genome_stats:
                    g_chroms = set(genome_stats["chrom_names"])
                    a_chroms = set(gff_stats["chrom_names"])
                    g_lookup: Dict[str, str] = {}
                    for gc in g_chroms:
                        g_lookup[gc] = gc
                        g_lookup[gc.lower()] = gc
                        g_lookup.setdefault(re.sub(r"^chr", "", gc, flags=re.IGNORECASE).lower(), gc)

                    exact_matches = sorted(c for c in a_chroms if c in g_chroms)
                    fixable_matches = sorted(
                        c
                        for c in a_chroms
                        if c not in g_chroms
                        and (
                            c.lower() in g_lookup
                            or re.sub(r"^chr", "", c, flags=re.IGNORECASE).lower() in g_lookup
                        )
                    )
                    unmatched = sorted(
                        c for c in a_chroms if c not in exact_matches and c not in fixable_matches
                    )

                    if not exact_matches and not fixable_matches:
                        checks.append(
                            CheckItem(
                                code="CHROM_MISMATCH",
                                severity="error",
                                title="Zero chromosome overlap between FASTA and GFF",
                                title_zh="参考基因组与 GFF 染色体名称完全不匹配",
                                detail=f"FASTA: {sorted(g_chroms)[:5]} vs GFF: {sorted(a_chroms)[:5]}.",
                                suggestion="Verify that FASTA and GFF3 belong to the exact same genome assembly version.",
                            )
                        )
                    else:
                        if fixable_matches:
                            if req.auto_clean_gff:
                                checks.append(
                                    CheckItem(
                                        code="CHROM_PREFIX_FIXABLE",
                                        severity="warn",
                                        title="Chromosome prefix/case mismatch (auto-fixable)",
                                        title_zh="染色体命名前缀/大小写不一致（可自动修复）",
                                        detail=(
                                            f"{len(fixable_matches)} GFF contigs differ by prefix/case "
                                            f"(e.g. {fixable_matches[:3]} vs FASTA {sorted(g_chroms)[:3]})."
                                        ),
                                        suggestion="Auto-cleaner will harmonize GFF chromosome IDs to match FASTA.",
                                    )
                                )
                            else:
                                checks.append(
                                    CheckItem(
                                        code="CHROM_MISMATCH",
                                        severity="error" if not exact_matches else "warn",
                                        title="Chromosome prefix/case mismatch (auto-clean disabled)",
                                        title_zh="染色体命名前缀/大小写不一致（未启用自动清理）",
                                        detail=f"{len(fixable_matches)} GFF contigs differ by prefix/case: {fixable_matches[:5]}.",
                                        suggestion="Enable auto_clean_gff or standardize contig names between FASTA and GFF3.",
                                    )
                                )
                        if unmatched:
                            unmatched_ratio = len(unmatched) / max(1, len(a_chroms))
                            checks.append(
                                CheckItem(
                                    code="CHROM_PARTIAL_MISMATCH",
                                    severity="error" if unmatched_ratio > 0.5 else "warn",
                                    title="Unmatched annotated contigs missing from genome FASTA",
                                    title_zh="注释文件中存在参考基因组 FASTA 缺失的染色体/Scaffold",
                                    detail=(
                                        f"{len(unmatched)}/{len(a_chroms)} annotated contigs ({unmatched_ratio:.0%}) "
                                        f"are absent from FASTA (e.g. {unmatched[:5]})."
                                    ),
                                    suggestion=(
                                        "Check whether FASTA and GFF come from the same assembly release; "
                                        "transcript features on missing contigs will stop extraction."
                                    ),
                                )
                            )
                        if exact_matches and not fixable_matches and not unmatched:
                            checks.append(
                                CheckItem(
                                    code="CHROM_MATCH",
                                    severity="pass",
                                    title="All annotated GFF contigs match genome FASTA",
                                    title_zh="基因组与注释文件染色体名称完全一致",
                                    detail=f"All {len(exact_matches)} annotated chromosomes/scaffolds matched exactly.",
                                )
                            )
        else:
            checks.append(
                CheckItem(
                    code="REMOTE_PATHS_DEFERRED",
                    severity="pass",
                    title="Remote server paths queued for remote validation",
                    title_zh="远程服务器路径将在提交时于远端执行体检",
                    detail=f"Remote FASTQ dir: {req.fastq_dir}",
                )
            )

    if req.threads > 16:
        checks.append(
            CheckItem(
                code="THREAD_GUARDRAIL",
                severity="warn",
                title="High thread count requested",
                title_zh="请求线程数较高",
                detail=f"Requested {req.threads} threads; shared servers will cap this according to server profile.",
            )
        )

    has_error = any(c.severity == "error" for c in checks)
    has_warn = any(c.severity == "warn" for c in checks)
    if has_error:
        summary = "Pre-flight found blocking errors. Fix highlighted issues before running."
        summary_zh = "前置体检发现阻断性错误，请先修正标红问题再启动分析。"
    elif has_warn:
        summary = "Pre-flight passed with warnings. Review recommendations or proceed."
        summary_zh = "前置体检通过（含轻微警告），可按建议自动修复并启动运行。"
    else:
        summary = "All plant genomics pre-flight checks passed."
        summary_zh = "所有植物组学前置体检项全部通过，可一键运行。"

    return PreflightReport(
        ok=not has_error,
        summary=summary,
        summary_zh=summary_zh,
        checks=checks,
        detected_samples=detected_samples,
        genome_stats=genome_stats,
        gff_stats=gff_stats,
        recommended_engine=recommended_engine,
    )
