"""Pure stdlib input contracts shared by desktop and isolated SSH workers."""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import re
import statistics
import warnings
import zlib
from collections import defaultdict
from contextlib import contextmanager
from decimal import Decimal, InvalidOperation
from pathlib import Path


def mafft_command(binary, threads, source):
    """Keep iterative refinement serial. Other stages can use the requested workers."""
    n = max(1, int(threads))
    flags = ["--threadit", "0"] if n > 1 else []
    return [str(binary), "--auto", "--thread", str(n), *flags, str(source)]


def alignment_record(source, aligned, command):
    """Record input order and exact alignment independently of the final tree."""
    return {
        "flags": command[1:-1],
        "proteins_sha256": hashlib.sha256(Path(source).read_bytes()).hexdigest(),
        "alignment_sha256": hashlib.sha256(Path(aligned).read_bytes()).hexdigest(),
    }


def result_hashes(directory):
    """Hash the original files before the desktop adds plots and derived reports."""
    sums = {}
    for path in sorted(directory.iterdir()):
        if path.name == "transfer_manifest.json":
            continue
        if path.is_symlink() or not path.is_file():
            raise ValueError(f"Unexpected worker output {path.name}")
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1024*1024), b""):
                digest.update(chunk)
        sums[path.name] = digest.hexdigest()
    return sums


def write_result_manifest(directory):
    (directory / "transfer_manifest.json").write_text(
        json.dumps(result_hashes(directory), indent=2), encoding="utf-8"
    )


def validate_samples(names, conditions, control, treatment):
    if not names or len(names) != len(conditions) or len(names) != len(set(names)) or any(
        not s or s in (".", "..", "gene_id") or re.search(r'[/\\:\x00-\x1f]', s) for s in names
    ):
        raise ValueError("Missing, unsafe or duplicate sample name")
    if not control or not treatment or control == treatment or set(conditions) != {control, treatment}:
        raise ValueError(f"Requested contrast '{treatment}' vs '{control}' needs exactly these two distinct groups. Available groups: {sorted(set(conditions))}")


def read_counts(path, sample_names):
    """Fail on malformed records before computing either CPM or differential expression."""
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        delim = "\t" if "\t" in stream.readline() else ","
        stream.seek(0)
        table = csv.reader(stream, delimiter=delim, strict=True)
        header = next(table, [])
        cols = [c.strip() for c in header[1:]]
        if not cols or len(set(cols)) != len(cols) or not all(cols) or "gene_id" in cols:
            raise ValueError("Missing or duplicate sample columns")
        if set(cols) != set(sample_names):
            raise ValueError(f"Count matrix and sample sheet differ: {sorted(set(cols) ^ set(sample_names))}")
        rows, seen, sums = [], set(), [0] * len(cols)
        for values in table:
            if len(values) != len(header):
                raise ValueError(f"Count matrix line {table.line_num}: expected {len(header)} columns")
            gid = values[0].strip()
            if not gid or gid in seen or re.search(r"[\t\r\n]", gid):
                raise ValueError(f"Missing or duplicate gene ID at line {table.line_num}: {gid}")
            seen.add(gid)
            counts = []
            for j, raw in enumerate(values[1:]):
                try:
                    value = Decimal(raw.strip())
                    if "_" in raw or not value.is_finite() or not 0 <= value <= 2147483647 or value != value.to_integral_value():
                        raise ValueError
                    counts.append(int(value))
                except (InvalidOperation, ValueError) as exc:
                    raise ValueError(f"Expected nonnegative integer count at line {table.line_num}, {cols[j]}") from exc
                sums[j] += counts[-1]
            rows.append((gid, counts))
        if not all(sums):
            raise ValueError(f"Zero-count libraries: {[c for c,n in zip(cols,sums) if not n]}")
        return cols, rows, sums


def paired_profile(fq1, fq2, max_reads=2000):
    """Validate paired FASTQ records in the sampled prefix, retaining the existing screen."""
    if Path(fq1).samefile(fq2):
        raise ValueError("R1 and R2 point to the same FASTQ file")

    @contextmanager
    def open_reads(path):
        opener = gzip.open if str(path).lower().endswith(".gz") else open
        try:
            with opener(path, "rt", encoding="ascii") as stream:
                yield stream
        except zlib.error as exc:
            # A damaged DEFLATE block can raise zlib.error instead of BadGzipFile.
            raise ValueError(f"Invalid compressed FASTQ: {exc}") from exc

    lens = [[], []]
    poly = [0, 0]
    with open_reads(fq1) as a, open_reads(fq2) as b:
        for i in range(max_reads):
            heads = [a.readline(), b.readline()]
            if not any(heads):
                break
            keys = []
            for j, stream in enumerate((a, b)):
                head = heads[j].strip()
                seq = stream.readline().rstrip("\r\n")
                plus = stream.readline()
                qual = stream.readline().rstrip("\r\n")
                if not head.startswith("@") or not head[1:].strip() or not seq or not plus.startswith("+") or len(seq) != len(qual):
                    raise ValueError(f"Malformed or unpaired FASTQ record {i+1}, mate {j+1}")
                fields = head[1:].split()
                key = fields[0]
                if key.endswith(("/1", "/2")) and not key.endswith(f"/{j+1}"):
                    raise ValueError(f"Unexpected mate number at pair {i+1}")
                # Only interpret an explicit CASAVA read field, not arbitrary
                # descriptions such as an SRA read length or run annotation.
                if len(fields) > 1 and re.fullmatch(r"[12]:[YN]:[0-9]+:\S*", fields[1]):
                    if fields[1][0] != str(j + 1):
                        raise ValueError(f"Unexpected CASAVA mate number at pair {i+1}")
                keys.append(re.sub(r"/[12]$", "", key))
                lens[j].append(len(seq))
                poly[j] += "TTTTTTTTTT" in seq.upper()
            if keys[0] != keys[1]:
                raise ValueError(f"Mismatched read IDs at pair {i+1}")
    n = len(lens[0])
    if not n:
        raise ValueError("Empty FASTQ mate")
    return [(n, round(p*100/n, 2), float(statistics.median(lengths))) for p, lengths in zip(poly, lens)]


def scaled_tpm(counts, tpm, samples):
    """Scale each gene's summed TPM to its library's estimated fragment count."""
    if counts.keys() != tpm.keys():
        raise ValueError("Count and TPM gene IDs differ")
    for sample in samples:
        reads = math.fsum(row[sample] for row in counts.values())
        abundance = math.fsum(row[sample] for row in tpm.values())
        if not (reads > 0 and abundance > 0 and math.isfinite(reads + abundance)):
            raise ValueError(f"Empty or invalid Salmon library: {sample}")
        for gene, row in counts.items():
            if row[sample] < 0 or tpm[gene][sample] < 0:
                raise ValueError(f"Negative quantification: {gene}, {sample}")
            row[sample] = round(tpm[gene][sample] * reads / abundance)


_TX = {"mrna", "transcript", "lnc_rna", "ncrna", "primary_transcript"}
_PART = {"exon", "cds", "utr", "five_prime_utr", "three_prime_utr", "5'-utr", "3'-utr"}


def _union(intervals):
    result = []
    for start, end in sorted(intervals):
        if result and start <= result[-1][1] + 1:
            result[-1] = result[-1][0], max(end, result[-1][1])
        else:
            result.append((start, end))
    return result


def parse_models(lines, genome, attributes, normalize, cleaned=None, audit=None, coding=False, messages=None):
    """Parse closed GFF/GTF intervals once for both RNA and gene-family workers.

    Author exon boundaries win only if they cover the declared child features.
    Gmove tag discrepancies are diagnostics, never permission to invent bases.
    """
    def report_problem(message):
        if messages is not None:
            messages.append(message)
        else:
            warnings.warn(message, stacklevel=3)

    aliases = defaultdict(set)
    for key in genome:
        aliases[re.sub("^chr", "", key.lower())].add(key)
    parents, locations, declared, coords, symbols = {}, {}, {}, {}, {}
    cds, explicit, pieces = defaultdict(list), defaultdict(list), defaultdict(list)
    has_cds, has_utr, unassigned, excluded = set(), set(), 0, set()

    for i, raw in enumerate(lines, 1):
        if raw.startswith("##FASTA"):
            break
        if raw.startswith("#") or not raw.strip():
            continue
        cols = raw.rstrip("\r\n").split("\t")
        if len(cols) != 9:
            raise ValueError(f"Annotation line {i}: expected nine fields")
        kind = cols[2].lower()
        if kind not in _TX and kind not in _PART and kind != "gene":
            continue
        a = attributes(cols[8])
        if "trans-splicing" in a.get("exception", "") or a.get("Parent") in excluded:
            # RefSeq organellar trans-splicing can span both strands. Never build a partial transcript.
            excluded.add(a.get("ID") or a.get("Parent") or f"line-{i}")
            continue
        chrom = cols[0]
        if chrom not in genome:
            candidates = aliases.get(re.sub("^chr", "", chrom.lower()), set())
            if not candidates and kind == "gene":
                report_problem(f"Skipped gene feature on absent contig {chrom}")
                continue
            if len(candidates) != 1:
                raise ValueError(f"Annotation line {i}: unknown or ambiguous contig {chrom}")
            chrom = cols[0] = next(iter(candidates))
        start, end, strand = int(cols[3]), int(cols[4]), cols[6]
        if not 1 <= start <= end <= len(genome[chrom]) or strand not in {"+", "-"}:
            raise ValueError(f"Annotation line {i}: invalid strand or out of bounds {chrom}:{start}-{end} {strand}")
        if kind in _PART and not (a.get("Parent") or a.get("transcript_id")) and (kind == "exon" or "utr" in kind):
            unassigned += 1
            continue
        if cleaned is not None:
            cleaned.append("\t".join(cols))
        if kind == "gene":
            raw_id = a.get("ID") or a.get("gene_id")
            if raw_id:
                gid = normalize(raw_id, a)
                coords[gid] = (chrom, start, end, strand)
                symbol = a.get("gene") or a.get("Name") or ""
                if symbol and symbol != gid and not symbol.startswith(("gene-", "gene:")):
                    symbols[gid] = symbol
            continue
        if kind in _TX:
            ids = a.get("ID") or a.get("transcript_id")
        else:
            ids = a.get("Parent") or a.get("transcript_id")
        if not ids:
            raise ValueError(f"Annotation line {i}: missing transcript identifier for {kind}")
        for tid in map(str.strip, ids.split(",")):
            if not tid or re.search(r'[\s";]', tid):
                raise ValueError(f"Annotation line {i}: invalid transcript identifier {tid!r}")
            if locations.setdefault(tid, (chrom, strand)) != (chrom, strand):
                raise ValueError(f"{tid}: conflicting contigs or strands")
            if kind in _TX:
                parent = a.get("Parent") or a.get("gene_id") or a.get("locus_tag") or tid
                if "," in parent:
                    raise ValueError(f"{tid}: multiple gene parents")
                gid = normalize(parent, a)
                if tid in declared and (parents[tid] != gid or declared[tid][:2] != (start, end)):
                    raise ValueError(f"{tid}: conflicting transcript definitions")
                parents[tid] = gid
                coords.setdefault(gid, (chrom, start, end, strand))
                if a.get("gene") and a["gene"] != gid:
                    symbols.setdefault(gid, a["gene"])
                declared[tid] = (start, end, a.get("exons"), a.get("model_size"))
                continue
            parent = a.get("gene_id") or a.get("locus_tag")
            if parent:
                gid = normalize(parent, a)
                if a.get("gene_id") and parents.get(tid, gid) != gid:
                    raise ValueError(f"{tid}: conflicting gene assignments")
                parents.setdefault(tid, gid)
            if kind == "exon":
                explicit[tid].append((start, end))
            else:
                pieces[tid].append((start, end))
                if kind == "cds":
                    has_cds.add(tid)
                    if coding:
                        if cols[7] not in ("0", "1", "2", "."):
                            raise ValueError(f"{tid}: invalid CDS phase")
                        cds[tid].append((chrom, start, end, strand, int(cols[7]) if cols[7] != "." else 0))
                else:
                    has_utr.add(tid)

    if excluded:
        report_problem(f"Skipped unsupported trans-splicing features: {sorted(excluded)}")
    if unassigned:
        report_problem(f"{unassigned} standalone exon/UTR features without a parent were not assigned")
    exons, status, mapping = {}, {}, {}
    for tid in excluded:
        explicit.pop(tid, None)
        pieces.pop(tid, None)
        cds.pop(tid, None)
    for tid in sorted(explicit.keys() | pieces.keys()):
        chrom, strand = locations[tid]
        iv = sorted(explicit.pop(tid, []))
        parts = pieces.pop(tid, [])
        if iv:
            if any(y[0] <= x[1] for x, y in zip(iv, iv[1:])) or _union(iv + parts) != _union(iv):
                raise ValueError(f"{tid}: overlapping or incomplete exon coverage")
            source = "explicit"
        else:
            iv = _union(parts)
            source = "cds_utr_union" if tid in has_utr and tid in has_cds else ("utr_only" if tid in has_utr else "cds_only")
            if cleaned is not None:
                for j, (s, e) in enumerate(iv, 1):
                    cleaned.append(f"{chrom}\tPhytoFlow\texon\t{s}\t{e}\t.\t{strand}\t.\tID={tid}.exon{j};Parent={tid}")
        flags = []
        if tid in declared:
            left, right, n, length = declared[tid]
            if iv[0][0] < left or iv[-1][1] > right:
                raise ValueError(f"{tid}: child interval outside transcript")
            if n and n.isdigit() and int(n) != len(iv):
                flags.append("exons")
            if length and length.isdigit() and int(length) != sum(e-s+1 for s,e in iv):
                flags.append("model_size")
        gid = mapping[tid] = parents.get(tid, tid)
        if gid in coords and (coords[gid][0], coords[gid][3]) != (chrom, strand):
            raise ValueError(f"{tid}: gene and transcript contig or strand mismatch")
        status[tid] = source, ",".join(flags)
        exons[tid] = iv if coding else [(chrom, s, e, strand) for s, e in iv]
    if not exons:
        raise ValueError("Annotation has no usable transcript intervals")
    if audit is not None:
        with Path(audit).open("w", encoding="utf-8", newline="\n") as stream:
            stream.write("transcript_id\tgene_id\texon_source\tmetadata_conflicts\n")
            for tid, (source, flags) in status.items():
                stream.write(f"{tid}\t{mapping[tid]}\t{source}\t{flags}\n")
    return mapping, exons, cds, coords, symbols, status
