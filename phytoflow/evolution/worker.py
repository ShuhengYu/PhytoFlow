"""Portable jobs for WGDI 0.75, CAFE5 and MCMCTree. Python 3.10+, standard library only.

Run in a fresh directory with trusted, installed Unix tools. The desktop client copies
this file from its own resources. Projects never supply executable code or arguments.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import signal
import statistics
import subprocess
import sys
import threading
import time
import zipfile
import zlib
from pathlib import Path
from urllib.parse import quote, unquote

FILES = {
    "wgdi": (
        "a.gff",
        "b.gff",
        "a.lens",
        "b.lens",
        "a.seqids",
        "b.seqids",
        "hits.tsv",
        "all.pep",
        "b.pep",
        "all.cds",
        "b.cds",
        "pairs.ks",
    ),
    "cafe": ("time.nwk", "families.tsv"),
    "ml": ("aligned.phy",),
    "dates": ("aligned.phy", "calibrated.tre"),
}
# Keep executable and input file names fixed. Desktop controls are validated again here.
ANNOTATIONS = ["wgdi", "gff3-cds", "gff3-protein", "gff3-gene", "bed6"]
PARAMS = {
    "wgdi": {
        "self": False,
        "score": (100, 0, 100000),
        "evalue": (1e-5, 1e-300, 1),
        "format_a": ANNOTATIONS,
        "format_b": ANNOTATIONS,
        "search": ["blastp", "diamond"],
        "multiple": (1, 1, 10),
        "gap": (25, 1, 100),
        "method": ["ks_NG86", "ks_YN00"],
        "ks_limit": (0, 0, 40000),
        "threads": (2, 1, 32),
    },
    "cafe": {"threads": (2, 1, 32), "gamma": (1, 1, 10), "max_spread": (0, 0, 5000)},
    "ml": {
        "threads": (2, 1, 32),
        "seed": (731, 1, 1000000000),
        "ml_model": ["MFP", "GTR+G4", "HKY+G4", "JC"],
        "supports": True,
        "partitioned": False,
        "gene_trees": False,
    },
    "dates": {
        "burnin": (10000, 100, 100000000),
        "samples": (20000, 200, 500000),
        "thin": (10, 1, 10000),
        "clock": (2, 1, 3),
        "seed": (731, 1, 1000000000),
        "model": [4, 0],
        "rate_shape": (2.0, 0.001, 10000),
        "rate_rate": (20.0, 0.001, 1000000),
        "prior_check": False,
    },
}
TOOLS = ("wgdi", "mafft", "pal2nal.pl", "yn00", "makeblastdb", "blastp", "diamond", "iqtree2", "mcmctree", "cafe5")
LIMIT = 48 * 1024 * 1024
STALE_SECONDS = 120


def heartbeat():
    """An interrupted machine must not leave an apparently live task forever."""
    path = Path("heartbeat")
    path.touch(exist_ok=False)

    def update():
        while True:
            time.sleep(15)
            try:
                if Path("terminal.json").exists():
                    return
                os.utime(path, follow_symlinks=False)
            except OSError:
                return

    threading.Thread(target=update, name="task-heartbeat", daemon=True).start()


def need(condition, msg):
    if not condition:
        raise ValueError(msg)


def options(task):
    name = task.get("engine")
    need(isinstance(name, str) and name in PARAMS, "Choose wgdi, ml, cafe or dates.")
    data = task.get("parameters", {})
    need(isinstance(data, dict) and not (set(data) - PARAMS[name].keys()), "Unknown setting.")
    cfg = {}
    for k, spec in PARAMS[name].items():
        if isinstance(spec, bool):
            value = data.get(k, spec)
            need(isinstance(value, bool), f"Expected boolean {k}.")
        elif isinstance(spec, list):
            value = data.get(k, spec[0])
            need(type(value) is type(spec[0]) and value in spec, f"Invalid {k}.")
        else:
            default, lo, hi = spec
            value = data.get(k, default)
            need(type(value) in (int, float) and lo <= value <= hi, f"Invalid {k}: {lo}–{hi}.")
            if type(default) is int:
                need(int(value) == value, f"Expected integer {k}.")
                value = int(value)
        cfg[k] = value
    return name, cfg


def requirements(name, cfg, supplied):
    supplied = set(supplied)
    need(supplied <= set(FILES[name]), "Unknown input type.")
    if name == "wgdi":
        need("a.gff" in supplied and (cfg["self"] or "b.gff" in supplied), "Missing WGDI GFF.")
        need(not (cfg["self"] and any(x.startswith("b.") for x in supplied)), "Use only A for self comparisons.")
        need("all.pep" in supplied or "hits.tsv" in supplied, "Supply BLAST6 hits or protein FASTA.")
        for suffix in ("pep", "cds"):
            need(
                "b." + suffix not in supplied or "all." + suffix in supplied,
                f"Supply A or combined {suffix} first.",
            )
        need(
            "all.cds" not in supplied or "all.pep" in supplied and "pairs.ks" not in supplied,
            "For new Ks, use both FASTA files and remove old pairs.ks.",
        )
        need(
            not cfg.get("ks_limit") or "all.cds" in supplied,
            "抽样只适用于新计算 Ks / A block limit requires new Ks from CDS and protein FASTA.",
        )
        search = ["diamond"] if cfg["search"] == "diamond" else ["makeblastdb", "blastp"]
        return (
            ["wgdi"]
            + ([] if "hits.tsv" in supplied else search)
            + (["mafft", "pal2nal.pl", "yn00"] if "all.cds" in supplied else [])
        )
    need(set(FILES[name]) == supplied, "Missing: " + ", ".join(sorted(set(FILES[name]) - supplied)))
    return [{"cafe": "cafe5", "ml": "iqtree2", "dates": "mcmctree"}[name]]


def write(path, data):
    Path(path).write_text(data, encoding="utf-8", newline="\n")


def progress(name):
    tmp = Path("progress.tmp")
    write(tmp, json.dumps(dict(step=name, timestamp=int(time.time()))))
    tmp.replace("progress.json")
    print(name, flush=True)


def finish(status, started, error=""):
    """Keep one atomic receipt for reconnects. Never mark a partial ZIP ready."""
    meta = dict(status=status, elapsed=int(time.monotonic() - started), error=error[:600])
    if status == "completed":
        data = json.loads(Path("result.json").read_bytes())
        file = Path("results.zip")
        meta.update(bytes=file.stat().st_size, sha256=hash_file(file), stats=data["stats"], notes=data["notes"])
    write("terminal.tmp", json.dumps(meta, ensure_ascii=False, allow_nan=False))
    Path("terminal.tmp").replace("terminal.json")


def safe_input(path):
    need(path.is_file() and not path.is_symlink(), "Missing input " + path.name)
    return path.open("r", encoding="utf-8-sig", newline=None)


def annotation_lines(path, fasta_file=False):
    """Read a bounded, possibly gzipped annotation. Never expand gzip onto disk."""
    need(path.is_file() and not path.is_symlink(), "Invalid annotation.")
    with path.open("rb") as f:
        compressed = f.read(2) == b"\x1f\x8b"
    total = 0
    try:
        with (gzip.open if compressed else open)(path, "rb") as f:
            for i in range(1, 5_000_002):
                line = f.readline(1_048_577)
                if not line:
                    return
                total += len(line)
                need(
                    len(line) <= 1_048_576 and total <= 512 * 1024**2 and i <= 5_000_000,
                    "File exceeds a 1 MiB row, 512 MiB expanded or 5 million lines.",
                )
                s = line.decode("utf-8-sig").rstrip("\r\n")
                need("\0" not in s, "Expected UTF-8 annotation.")
                if s == "##FASTA" and not fasta_file:
                    return
                if s.strip() and (fasta_file or not s.startswith("#")):
                    yield i, s
    except (gzip.BadGzipFile, EOFError, zlib.error) as e:
        raise ValueError(f"Damaged gzip file: {path.name}.") from e


def sequence_map(path):
    """Explicit selection. A RefSeq assembly report selects assembled nuclear chromosomes only."""
    result, names = {}, set()
    if not path.is_file():
        return result
    report = False
    with safe_input(path) as f:
        for i, raw in enumerate(f, 1):
            if raw.startswith("# Sequence-Name\tSequence-Role\t"):
                report = True
            if raw.startswith("#") or not raw.strip():
                continue
            cols = raw.strip().split("\t")
            issue = f"{path.name} L{i} · expected seqid [tab label [tab length_bp]] or RefSeq assembly report."
            if report:
                need(len(cols) >= 9, issue)
                if (cols[1], cols[3], cols[7]) != ("assembled-molecule", "Chromosome", "Primary Assembly"):
                    continue
                seq, alias, n = cols[6], cols[2], int(cols[8])
                need(seq != "na" and alias != "na", issue)
            else:
                need(len(cols) in (1, 2, 3), issue)
                seq, alias = cols[0], cols[1] if len(cols) > 1 else cols[0]
                n = int(cols[2]) if len(cols) == 3 else None
            need(
                seq not in result
                and alias not in names
                and (n is None or 0 < n <= 10**12)
                and all(re.fullmatch(r"[A-Za-z0-9_.:|+-]{1,64}", v) for v in (seq, alias)),
                issue,
            )
            result[seq] = (alias, n)
            names.add(alias)
    need(
        1 <= len(result) <= 160,
        "Select 1–160 nuclear chromosomes. For scaffold assemblies supply an explicit seqid TSV.",
    )
    return result


def convert_annotation(path, folder, side, kind):
    """Produce standard WGDI inputs without silently renaming genes or choosing an ID field."""
    need(kind in ANNOTATIONS and side in ("a", "b"), "Invalid annotation type.")
    dest = folder / (side + ".gff")
    rows = annotation_lines(path)
    selected = sequence_map(folder / (side + ".seqids"))

    def included():
        for i, line in rows:
            if selected:
                seq, sep, tail = line.partition("\t")
                if seq not in selected:
                    continue
                line = selected[seq][0] + sep + tail
            yield i, line

    if kind == "wgdi":
        with dest.open("x", encoding="utf8", newline="\n") as file:
            for _, line in included():
                file.write(line + "\n")
        return {}
    genes = {}
    cds = {}
    protein = {}
    use_cds = kind in ("gff3-cds", "gff3-protein")
    n_parts = 0
    for i, line in included():
        item = line.split("\t")
        where = f"{side} {kind} L{i} · "
        if kind == "bed6":
            if line.startswith(("track ", "browser ")):
                continue
            need(len(item) == 6, where + "expected BED6.")
            chrom, start, end, ident, _, strand = item
            start, end = int(start) + 1, int(end)
            gene = ident
        else:
            need(len(item) == 9, where + "expected nine GFF3 columns.")
            chrom, _, feature, start, end, _, strand, _, attrs = item
            if feature not in (("gene",) if kind == "gff3-gene" else ("mRNA", "transcript", "CDS")):
                continue
            start, end = int(start), int(end)
            attrs_map = {}
            for attr in attrs.split(";"):
                key, _, value = attr.strip().partition("=")
                if key in ("ID", "Parent", "protein_id"):
                    need(key not in attrs_map, where + "repeated " + key)
                    attrs_map[key] = value
            parents = [unquote(x, errors="strict") for x in attrs_map.get("Parent", "").split(",") if x]
            if feature == "CDS":
                need(parents and len(set(parents)) == len(parents), where + "check CDS parents.")
                n_parts += len(parents)
                need(n_parts <= 1_800_000, "Too many CDS parent assignments.")
                for parent in parents:
                    cds.setdefault(parent, []).append((start, end, chrom, strand))
                    if kind == "gff3-protein":
                        prot = unquote(attrs_map.get("protein_id", ""), errors="strict")
                        need(
                            re.fullmatch(r"[A-Za-z0-9_.:|+-]{1,200}", prot)
                            and protein.setdefault(parent, prot) == prot,
                            where + "missing/conflicting protein_id.",
                        )
                continue
            ident = unquote(attrs_map.get("ID", ""), errors="strict")
            if use_cds:
                need(len(parents) == 1, where + "each mRNA/transcript needs exactly one gene Parent.")
                # The gene is a grouping key and an audit column only. Preserve reserved
                # GFF3 characters (e.g. SULTR1%3B3) without passing them to external tools.
                gene = quote(parents[0], safe="_.:|+-")
            else:
                gene = ident
        need(ident and ident not in genes and len(genes) < 500_000, where + "missing/repeated ID or too many IDs.")
        need(
            re.fullmatch(r"[A-Za-z0-9_.:|%+-]{1,600}", gene)
            and all(re.fullmatch(r"[A-Za-z0-9_.:|+-]{1,200}", x) for x in (chrom, ident))
            and 1 <= start <= end <= 10**12
            and strand in ("+", "-"),
            where + "check IDs, positions and strand.",
        )
        genes[ident] = (gene, chrom, start, end, strand)
    need(genes, f"{side}.gff · no records for {kind}. Check the selected format.")
    missing = cds.keys() - genes.keys()
    need(not missing, f"{side}.gff · no mRNA/transcript for CDS Parent: " + ", ".join(sorted(missing)[:3]))
    candidates, lengths, loci = {}, {}, {}
    for ident, (gene, chrom, start, end, strand) in genes.items():
        if use_cds:
            if ident not in cds:
                continue
            need(
                loci.setdefault(gene, (chrom, strand)) == (chrom, strand),
                "Transcripts disagree in chromosome or strand: " + gene,
            )
            last = start - 1
            size = 0
            for left, right, contig, direction in sorted(cds[ident]):
                need(
                    (contig, direction) == (chrom, strand) and last < left <= right <= end,
                    "CDS overlaps or falls outside the transcript: " + ident,
                )
                size += right - left + 1
                last = right
            lengths[ident] = size
        candidates.setdefault(gene, []).append(ident)
    need(candidates, f"{side}.gff · no coding transcripts. Check CDS, mRNA and Parent fields.")
    chosen, tied = set(), 0
    for ids in candidates.values():
        best = min(ids, key=lambda x: (-lengths.get(x, 0), x))
        chosen.add(best)
        tied += sum(lengths.get(x) == lengths.get(best) for x in ids) > 1
    ordered = {}
    with (folder / (side + ".selection.tsv")).open("x", encoding="utf8", newline="\n") as f:
        f.write("parent\tid\tchr\tstart_1based\tend_inclusive\tstrand\tcds_bp\tdecision\twgdi_id\n")
        for ident, (gene, c, start, end, strand) in genes.items():
            reason = "keep" if ident in chosen else "alternative" if ident in lengths else "no_CDS"
            final_id = protein.get(ident, ident) if ident in chosen else ""
            f.write(
                f"{gene}\t{ident}\t{c}\t{start}\t{end}\t{strand}\t{lengths.get(ident, 'NA')}\t{reason}\t{final_id}\n"
            )
            if ident in chosen:
                ordered.setdefault(c, []).append((start, end, final_id, strand))
    with dest.open("x", encoding="utf8", newline="\n") as f:
        for c, values in ordered.items():
            for rank, (start, end, ident, strand) in enumerate(sorted(values), 1):
                f.write(f"{c}\t{ident}\t{start}\t{end}\t{strand}\t{rank}\n")
    return dict(input_features=len(genes), dropped=len(genes) - len(chosen), tied_genes=tied)


def validate_gff(folder, side):
    """WGDI -icl requires a unique integer gene order on each chromosome."""
    ids = {}
    order = {}
    extents = {}
    with safe_input(folder / (side + ".gff")) as f:
        for i, raw in enumerate(f, 1):
            a = raw.strip().split("\t")
            if not raw.strip() or raw.startswith("#"):
                continue
            where = f"{side}.gff L{i} · use WGDI chr, gene, start, end, strand, order."
            need(len(a) in (6, 7, 8) and a[4] in ("+", "-"), where)
            c, g = a[:2]
            need(
                all(
                    re.fullmatch(r"[A-Za-z0-9_.:|+-]+", x)
                    and x not in ("NA", "NaN", "nan", "NULL", "N/A", "-NaN", "None")
                    for x in (c, g)
                )
                and len(c) <= 64
                and len(g) <= 200
                and not g.isdigit()
                and g not in ids
                and not (c.isdigit() and c.startswith("0") and len(c) > 1),
                where,
            )
            start, end, rank = int(a[2]), int(a[3]), int(a[5])
            need(0 <= start <= end and end > 0 and rank > 0 and rank not in order.setdefault(c, set()), where)
            order[c].add(rank)
            ids[g] = c
            extents[c] = max(extents.get(c, 0), end)
    need(ids, "No genes in " + side + ".gff.")
    need(
        len(ids) <= 500000 and len(order) <= 160,
        f"{side}.gff · choose a chromosome set of ≤160 chromosomes and ≤500000 genes.",
    )
    selected = sequence_map(folder / (side + ".seqids"))
    sizes = dict(selected.values())
    if sizes:
        omitted = sorted(sizes.keys() - extents.keys())
        need(
            not omitted and set(sizes) == set(extents),
            f"{side}.gff · selected chromosomes missing: " + ", ".join(omitted[:5]),
        )
        need(
            all(sizes[c] is None or sizes[c] >= end for c, end in extents.items()),
            f"{side}.gff · annotation exceeds supplied chromosome lengths.",
        )
    path = folder / (side + ".lens")
    if path.exists():
        seen = set()
        with safe_input(path) as f:
            for row in f:
                r = row.strip().split("\t")
                need(
                    len(r) >= 3
                    and r[0] in order
                    and r[0] not in seen
                    and sizes.get(r[0]) in (None, int(r[1]))
                    and int(r[2]) >= max(order[r[0]])
                    and int(r[1]) >= extents[r[0]],
                    f"Check {side}.lens lengths and chromosomes.",
                )
                seen.add(r[0])
        need(set(order) == seen, "GFF and lens list different chromosomes.")
        return ids, False
    write(path, "".join(f"{c}\t{sizes.get(c) or extents[c]}\t{max(order[c])}\n" for c in (sizes or extents)))
    return ids, not sizes or not all(sizes.values())


def fasta(path, protein_id=False):
    gene, buf = None, []
    with safe_input(path) as f:
        for raw in f:
            if not raw.strip():
                continue
            if raw.startswith(">"):
                if gene is not None:
                    need(buf, f"Empty FASTA: {gene}")
                    yield gene, "".join(buf)
                header = raw[1:].split()
                need(header, "Missing FASTA ID.")
                gene, buf = header[0], []
                if protein_id:
                    tags = re.findall(r"\[protein_id=([^\]]+)\]", raw)
                    need(len(tags) <= 1, "Ambiguous FASTA protein_id.")
                    if tags:
                        gene = tags[0]
                        need(re.fullmatch(r"[A-Za-z0-9_.:|+-]{1,200}", gene), "Invalid FASTA protein_id.")
            else:
                need(gene is not None and re.fullmatch("[A-Za-z*.-]+", raw.strip()), "Invalid FASTA.")
                buf.append(raw.strip())
    if gene:
        need(buf, f"Empty FASTA: {gene}")
        yield gene, "".join(buf)


def hash_file(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for buf in iter(lambda: f.read(1024 * 1024), b""):
            h.update(buf)
    return h.hexdigest()


def family_counts(src, dest, *, observe=None):
    """Validate once for CAFE preparation, marker selection and tip counts.

    The optional in-process consumer receives the original columns, so root-HOG
    membership remains inspectable. No callback comes from a file or task.
    """
    lines = iter(src)
    header = next(lines, "").rstrip("\r\n").split("\t")
    need(header and len(header) >= 3, "Empty or incomplete gene family table.")
    if header[0] == "Orthogroup":
        style = "GeneCount"
        total = header[-1] == "Total"
        species = header[1:-1] if total else header[1:]
    elif header[:3] == ["HOG", "OG", "Gene Tree Parent Clade"]:
        style = "N0"
        species = header[3:]
    else:
        style = "CAFE5"
        species = header[2:]
    need(
        2 <= len(species) <= 128
        and len(set(species)) == len(species)
        and all(re.fullmatch(r"[A-Za-z0-9_.-]+", x) for x in species),
        "Check species ID headers. Supply CAFE counts, Orthogroups.GeneCount.tsv or N0.tsv.",
    )
    if dest is not None:
        dest.write("\t".join(["Desc", "Family ID", *species]) + "\n")
    members = [set() for _ in species]
    families = set()
    gene_count = 0
    for i, raw in enumerate(lines, 2):
        if not raw.strip():
            continue
        row = raw.rstrip("\r\n").split("\t")
        ctx = f"Family matrix L{i}: "
        need(len(row) == len(header), ctx + "wrong number of fields.")
        fid = row[1] if style == "CAFE5" else row[0]
        need(
            0 < len(fid) <= 160
            and fid == fid.strip()
            and fid not in families
            and not any(ord(c) < 32 for c in fid),
            ctx + "missing, invalid or duplicate family ID.",
        )
        families.add(fid)
        if style == "N0":
            need(re.fullmatch(r"N0\.HOG[0-9]+", fid), ctx + "use root-level N0.tsv, not a nested HOG table.")
            counts = []
            for j, cell in enumerate(row[3:]):
                if observe is not None:
                    gene_count += cell.count(",") + 1 if cell.strip() else 0
                    need(
                        gene_count <= 2_000_000 and cell.count(",") < 50000,
                        "Too many member IDs for the desktop. Use a count matrix.",
                    )
                genes = [x.strip() for x in cell.split(",")] if cell.strip() else []
                for name in genes:
                    need(
                        name and name != "-" and name not in members[j],
                        ctx + "empty or repeated membership in " + species[j],
                    )
                    if observe is not None:
                        need(len(name) <= 200 and name.isprintable(), ctx + "invalid member ID.")
                    members[j].add(name)
                counts.append(str(len(genes)))
        else:
            counts = row[2:] if style == "CAFE5" else row[1:-1] if total else row[1:]
            need(
                all(re.fullmatch(r"[0-9]{1,6}", c) for c in counts),
                ctx + "expected nonnegative integer gene counts.",
            )
            if style == "GeneCount" and total:
                need(
                    re.fullmatch(r"[0-9]{1,10}", row[-1]) and int(row[-1]) == sum(map(int, counts)),
                    ctx + "Total disagrees with the species counts.",
                )
        description = row[0] if style == "CAFE5" else "(null)"
        if observe is not None:
            observe(style, species, fid, counts, row)
        if dest is not None:
            dest.write("\t".join([description, fid, *counts]) + "\n")
    need(families, "No gene families.")
    return style


def cafe_screen(countfile, tree, cap, removed=()):
    """Keep an explicit route for every family, including rows absent after pruning."""
    left, right = check_time_tree(tree, split=True)
    qc = {}
    selected = set()
    for name in removed:
        need(name and name.isprintable() and len(name) <= 160 and name not in qc, "Invalid excluded family ID.")
        qc[name] = (0, 0, 0, 0, "ingroup_zero")
    screened = countfile.with_name("screened.tsv")
    with safe_input(countfile) as source, screened.open("x", encoding="utf8", newline="\n") as dest:
        header = source.readline()
        names = header.rstrip("\r\n").split("\t")[2:]
        need(
            set(names) == left | right and len(names) == len(set(names)),
            "CAFE input requires Desc, Family ID, then exactly the time-tree tips.",
        )
        dest.write(header)
        for line_id, raw in enumerate(source, 2):
            row = raw.rstrip("\r\n").split("\t")
            need(
                len(row) == len(names) + 2
                and row[1]
                and row[1] not in qc
                and all(re.fullmatch(r"[0-9]{1,6}", x) for x in row[2:]),
                f"families.tsv L{line_id} · check family IDs, columns and counts.",
            )
            values = [int(x) for x in row[2:]]
            lo, hi = min(values), max(values)
            a = sum(k in left and v > 0 for k, v in zip(names, values))
            b = sum(k in right and v > 0 for k, v in zip(names, values))
            route = "all_zero" if hi == 0 else "spread" if cap and hi - lo > cap else "submitted"
            if route == "submitted":
                need(hi <= 5000, f"families.tsv L{line_id} · check unusually large family.")
                dest.write(raw)
                selected.add(row[1])
            qc[row[1]] = (lo, hi, a, b, route)
    need(selected, "筛选后没有家族 / No nonzero families remain after screening.")
    need(any(qc[k][1]>1 for k in selected),
         "Binary-only values cannot establish dosage for CAFE5 / 仅有 0、1 的矩阵无法排除 PAV，不进入 CAFE5")
    both = sum(1 for k in selected if qc[k][2] and qc[k][3])
    need(both, "没有家族在树根两侧同时检出 / No family is represented on both sides of the root.")
    screened.replace(countfile)
    meta = dict(
        original_families=len(qc),
        input_families=len(selected),
        both_root_sides=both,
        all_zero_removed=sum(x[4] == "all_zero" for x in qc.values()),
        spread_removed=sum(x[4] == "spread" for x in qc.values()),
        largest_spread=max(qc[k][1] - qc[k][0] for k in selected),
    )
    return selected, qc, meta


def family_routes(file, qc, inferred):
    with file.open("x", encoding="utf8", newline="\n") as f:
        f.write("family\tmin\tmax\tspread\tleft_present\tright_present\tsubmitted\treconstructed\tstatus\n")
        for fid, (lo, hi, left, right, route) in qc.items():
            submitted = route == "submitted"
            kept = fid in inferred
            state = ("reconstructed" if kept else "no_reconstruction") if submitted else route
            f.write(
                "\t".join(str(x) for x in (fid, lo, hi, hi - lo, left, right, int(submitted), int(kept), state))
                + "\n"
            )


def dna_matrix(path, dest):
    """Assemble a balanced panel of aligned loci. Never impute an absent taxon."""
    need(path.stat().st_size <= 96 * 1024**2, "Alignment exceeds 96 MiB.")
    loci = {}

    def add(locus, id_, raw):
        need(
            re.fullmatch(r"[A-Za-z0-9_.-]{1,80}", locus) and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,49}", id_),
            "Use short ASCII locus and tip IDs.",
        )
        group = loci.setdefault(locus, {})
        need(len(loci) <= 5000 and len(group) < 128, "At most 5000 loci and 128 taxa.")
        need(id_ not in group, f"Duplicate sequence: {locus}/{id_}.")
        seq = raw.upper().replace("U", "T").replace("_", "-")
        need(
            re.fullmatch(r"[ACGTRYSWKMBDHVN?-]+", seq) and any(c in seq for c in "ACGT"),
            f"Invalid or uninformative DNA: {locus}/{id_}.",
        )
        need(not group or len(seq) == len(next(iter(group.values()))), f"Unequal aligned lengths in {locus}.")
        group[id_] = seq

    with safe_input(path) as f:
        lines = (row.strip() for row in f if row.strip())
        first = next(lines, "")
        if first.startswith(">"):
            name, parts = first[1:].strip().split(), []
            need(name, "Missing FASTA ID.")
            for line in lines:
                if line.startswith(">"):
                    add("alignment", name[0], "".join(parts))
                    name, parts = line[1:].strip().split(), []
                    need(name, "Missing FASTA ID.")
                else:
                    parts.append("".join(line.split()))
            add("alignment", name[0], "".join(parts))
        elif first.lower() == "locus\ttaxon\tsequence":
            for line in lines:
                row = line.split("\t")
                need(len(row) == 3, "Expected a tab-separated locus, taxon and aligned sequence.")
                add(*row)
        else:
            need(
                re.fullmatch(r"\d+\s+\d+", first),
                "Use aligned DNA FASTA, sequential PHYLIP or locus/taxon/sequence TSV.",
            )
            n, sites = map(int, first.split())
            for line in lines:
                name, *parts = line.split()
                seq = "".join(parts)
                need(len(seq) == sites, "Use sequential PHYLIP, one species and sequence per line.")
                add("alignment", name, seq)
            need(len(loci.get("alignment", {})) == n, "PHYLIP taxon count does not match header.")
    need(loci, "Empty alignment.")
    names = list(next(iter(loci.values())))
    need(3 <= len(names) <= 128, "Use 3–128 taxa.")
    need(len(set(n.lower() for n in names)) == len(names), "Taxa cannot differ in case alone.")
    start = 1
    partitions = ["#nexus", "begin sets;"]
    index = ["partition\tlocus\tstart_1based\tend_inclusive"]
    for i, (key, rows) in enumerate(loci.items(), 1):
        need(set(rows) == set(names), f"Every locus must have exactly one alignment row per species. Check {key}.")
        end = start + len(rows[names[0]]) - 1
        partitions.append(f"  charset L{i} = {start}-{end};")
        index.append(f"L{i}\t{key}\t{start}\t{end}")
        start = end + 1
    write(dest / "loci.tsv", "\n".join(index) + "\n")
    write(dest / "partitions.nex", "\n".join(partitions + ["end;"]) + "\n")
    with (dest / "matrix.phy").open("x", encoding="ascii", newline="\n") as f:
        f.write(f"{len(names)} {start - 1}\n")
        for name in names:
            f.write(name + "  " + "".join(r[name] for r in loci.values()) + "\n")
    return names, start - 1, len(loci)


def block_rank(left, right, pairs):
    """Stable under WGDI output reordering, including directions of self hits."""
    payload = json.dumps(["PhytoFlow.WGDI.sample.v1", left, right, sorted(pairs)], separators=(",", ":"))
    return hashlib.sha256(payload.encode("ascii")).hexdigest()


def sample_targets(path, limit, is_self, labels=None):
    """Choose whole blocks before inspecting any Ks. No estimates enter selection."""
    left, right = labels if labels else ("", "")
    need((not left and not right) or (left and right and (left == right) == is_self), "Check sample taxa.")
    entries, seen = {}, set()

    def finish():
        need(len(pairs) == n, "Anchor count mismatch during sampling.")
        key = block_rank(left, right, pairs)
        if key in entries:
            need(is_self, "Duplicate inter-species block in sample.")
            entries[key][2] += 1
        else:
            entries[key] = [ident, pairs, 1]

    ident = None
    with safe_input(path) as f:
        for row in f:
            if not row.strip():
                continue
            if row.startswith("#"):
                if ident is not None:
                    finish()
                head = re.match(r"^# Alignment (\d+):.*\bN=(\d+)\b", row)
                need(head and head[1] not in seen, "Check alignment header or duplicate block ID.")
                ident, n, pairs = head[1], int(head[2]), []
                seen.add(ident)
                need(n > 0, "Empty block.")
            else:
                cells = row.split()
                need(ident is not None and len(cells) >= 4, "Malformed alignment.")
                a, b = cells[0], cells[2]
                need(a != b, "Identical IDs in a sampled collinear pair.")
                pairs.append(tuple(sorted((a, b))) if is_self else (a, b))
    need(ident is not None and 0 < limit <= 40000, "Check block limit and collinearity file.")
    finish()
    keys = sorted(entries)[:limit]
    targets = list(dict.fromkeys(pair for k in keys for pair in entries[k][1]))
    meta = dict(
        schema="phytoflow.wgdi-sample/1",
        left=left,
        right=right,
        source=hash_file(path),
        population=len(entries),
        sampled=len(keys),
        pairs=len(targets),
        raw_alignments=sum(entries[k][2] for k in keys),
        selected={entries[k][0]: k for k in keys},
    )
    return meta, targets


def audit_ks(path, method, expected):
    """Inspect exact collinear pairs. Preserve WGDI failure rows as missing, never zero."""
    native = ["id1", "id2", "ka_NG86", "ks_NG86", "ka_YN00", "ks_YN00"]
    valid = short = 0
    found = {}
    with safe_input(path) as f:
        header = f.readline().rstrip("\r\n").split("\t")
        need(
            len(set(header)) == len(header) and {"id1", "id2", method} <= set(header),
            "Missing or duplicate Ks columns.",
        )
        a, b, k = (header.index(x) for x in ("id1", "id2", method))
        for idx, line in enumerate(f, 2):
            if not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if header == native and len(fields) == 2:
                short += 1
                fields.extend([""] * 4)
            need(len(fields) == len(header), f"pairs.ks L{idx}: wrong field count.")
            pair = tuple(sorted((fields[a].strip(), fields[b].strip())))
            need(pair[0], f"pairs.ks L{idx}: blank gene ID.")
            value = fields[k].strip()
            if value.lower() in ("", ".", "-", "na", "nan", "n/a", "null", "none"):
                value = None
            else:
                v = float(value)
                value = v if math.isfinite(v) and v >= 0 else None
            valid += int(value is not None)
            if pair in expected:
                need(pair not in found or found[pair] == value, f"pairs.ks L{idx}: conflicting duplicate Ks.")
                found[pair] = value
    usable = sum(v is not None for v in found.values())
    need(
        usable, "Zero usable Ks values for collinear pairs. Check IDs, coding sequences and alignment dependencies."
    )
    if usable < len(expected):
        with (path.parent / "missing_ks.tsv").open("x", encoding="utf8", newline="\n") as f:
            f.write("id_low\tid_high\tmethod\tstatus\n")
            for pair in sorted(expected):
                if found.get(pair) is None:
                    status = "no_estimate" if pair in found else "not_in_table"
                    f.write("\t".join((*pair, method, status)) + "\n")
    return dict(
        valid_Ks_rows=valid,
        collinear_pairs=len(expected),
        estimated_pairs=usable,
        unestimated_pairs=len(expected) - usable,
        partial_Ks_rows=short,
    )


def probe():
    return {t: bool(shutil.which(t)) for t in TOOLS}


def toolchain(required):
    """Identify the actual entry points, without recording host paths or usernames."""
    result = {"python": sys.version.split()[0]}
    for name in sorted(set(required)):
        need(name in TOOLS, "Unexpected program name.")
        path = shutil.which(name)
        need(path, f"Missing executable: {name}")
        result[name] = hash_file(Path(path).resolve(strict=True))
    return result


def wgdi_version(cwd=None):
    version = subprocess.run(
        [shutil.which("wgdi"), "-v"],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        stdin=subprocess.DEVNULL,
        timeout=90,
        cwd=cwd,
        env=dict(os.environ, MPLBACKEND="Agg", OPENBLAS_NUM_THREADS="1"),
    )
    lines = version.stdout.decode("utf-8", "replace").strip().splitlines()
    return lines[-1][:80] if lines and not version.returncode else "unknown"


class Runner:
    def __init__(self, task):
        self.engine, self.cfg = options(task)
        self.selection = task.get("selection", {})
        self.out = Path("work")
        self.files = {}
        self.commands = []
        self.notes = []
        self.inputs = {}
        self.stats = {}

    def command(self, args, step, cwd=None):
        progress(step)
        cmd = args[0]
        need(cmd in TOOLS and shutil.which(cmd), f"Missing executable: {cmd}")
        self.commands.append(args)
        env = dict(
            os.environ,
            MPLBACKEND="Agg",
            OPENBLAS_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
            OMP_NUM_THREADS=str(self.cfg.get("threads", 1)),
            PYTHONNOUSERSITE=os.environ.get("PYTHONNOUSERSITE", ""),
        )
        with Path("analysis.log").open("ab") as log:
            p = subprocess.Popen(
                [shutil.which(cmd), *args[1:]],
                shell=False,
                cwd=cwd or self.out,
                env=env,
                stdin=subprocess.DEVNULL,
                stdout=log,
                stderr=log,
                start_new_session=True,
            )
            try:
                while p.poll() is None:
                    if Path("STOP").exists():
                        raise RuntimeError("Cancelled.")
                    time.sleep(0.25)
            finally:
                if p.poll() is None:
                    try:
                        os.killpg(p.pid, signal.SIGTERM)
                        p.wait(5)
                    except subprocess.TimeoutExpired:
                        os.killpg(p.pid, signal.SIGKILL)
                        p.wait()
                    except ProcessLookupError:
                        pass
        need(p.returncode == 0, f"{cmd} exited {p.returncode} during {step}. See analysis.log.")

    def keep(self, name, dest=None):
        file = self.out / name
        need(
            file.is_file() and not file.is_symlink() and file.stat().st_size,
            f"{name} empty or missing. Inspect analysis.log.",
        )
        self.files[dest or file.name] = file
        return file

    def prepare(self):
        available = {n for n in FILES[self.engine] if (Path("inputs") / n).is_file()}
        required = requirements(self.engine, self.cfg, available)
        missing = [cmd for cmd in required if not shutil.which(cmd)]
        need(not missing, "Missing tools: " + ", ".join(missing))
        self.out.mkdir(exist_ok=False)
        for name in sorted(available, key=lambda n: (not n.endswith(".seqids"), n)):
            path = Path("inputs") / name
            need(not path.is_symlink(), "Input symlinks are not supported.")
            self.inputs[name] = hash_file(path)
            if name.endswith((".pep", ".cds")):
                suffix = path.suffix
                with (self.out / ("all" + suffix)).open("a", encoding="utf-8", newline="\n") as dest:
                    first = True
                    for _, line in annotation_lines(path, fasta_file=True):
                        if first:
                            need(line.startswith(">"), f"{name} must begin with a FASTA header.")
                            first = False
                        dest.write(line + "\n")
                    need(not first, f"Empty FASTA input: {name}")
                continue
            if name in ("a.gff", "b.gff"):
                side = name[0]
                kind = self.cfg["format_" + side]
                details = convert_annotation(path, self.out, side, kind)
                self.keep(name)
                if details:
                    self.keep(side + ".selection.tsv")
                    self.stats.update({side + "_" + k: v for k, v in details.items()})
                    if kind in ("gff3-cds", "gff3-protein"):
                        self.notes.append(
                            f"{side.upper()} · longest summed CDS per gene. Ties by transcript ID. Check selection.tsv."
                        )
                continue
            with safe_input(path) as src, (self.out / name).open("w", encoding="utf-8", newline="\n") as dst:
                shutil.copyfileobj(src, dst, 1024 * 1024)

    def wgdi(self):
        cfg, out = self.cfg, self.out
        a, derived_a = validate_gff(out, "a")
        b, derived_b = (a, derived_a) if cfg["self"] else validate_gff(out, "b")
        if derived_a or derived_b:
            self.notes.append("Derived .lens from maximum gene order and end position, not full assembly spans.")
        side = "a" if cfg["self"] else "b"
        self.stats.update(a_genes=len(a), b_genes=len(b))
        self.keep("a.lens")
        self.keep(side + ".lens", "b.lens")
        need(
            cfg["self"] or a.keys().isdisjoint(b), "Gene IDs overlap. Add unique species prefixes before analysis."
        )
        supplied = set(self.inputs)
        self.stats["search"] = "precomputed" if "hits.tsv" in supplied else cfg["search"]
        if "hits.tsv" not in supplied:
            seen = set()
            with (out / "query.fa").open("w") as f, (out / "subject.fa").open("w") as g:
                for name, seq in fasta(out / "all.pep"):
                    if name in a or name in b:
                        need(name not in seen, "Repeated FASTA ID: " + name)
                        seen.add(name)
                        if name in a:
                            f.write(f">{name}\n{seq}\n")
                        if name in b:
                            g.write(f">{name}\n{seq}\n")
            need(len(a.keys() - seen) == len(b.keys() - seen) == 0, "Protein FASTA is missing GFF IDs.")
            if cfg["search"] == "diamond":
                threads = ["--threads", str(cfg["threads"])]
                self.command(
                    ["diamond", "makedb", "--in", "subject.fa", "--db", "subject", *threads], "DIAMOND · database"
                )
                self.command(
                    [
                        "diamond",
                        "blastp",
                        "--query",
                        "query.fa",
                        "--db",
                        "subject",
                        "--outfmt",
                        "6",
                        "--evalue",
                        str(cfg["evalue"]),
                        "--max-target-seqs",
                        "50",
                        "--sensitive",
                        "--block-size",
                        "0.3",
                        "--index-chunks",
                        "4",
                        *threads,
                        "--out",
                        "hits.tsv",
                    ],
                    "DIAMOND · blastp",
                )
            else:
                self.command(
                    ["makeblastdb", "-in", "subject.fa", "-dbtype", "prot", "-out", "subject"], "BLAST · database"
                )
                self.command(
                    [
                        "blastp",
                        "-query",
                        "query.fa",
                        "-db",
                        "subject",
                        "-outfmt",
                        "6",
                        "-evalue",
                        str(cfg["evalue"]),
                        "-num_threads",
                        str(cfg["threads"]),
                        "-max_target_seqs",
                        "50",
                        "-out",
                        "hits.tsv",
                    ],
                    "BLASTP",
                )
        valid_hits = 0
        with safe_input(out / "hits.tsv") as f:
            for i, line in enumerate(f, 1):
                cells = line.rstrip().split("\t")
                need(len(cells) == 12, f"hits.tsv L{i} · expected 12-column BLAST outfmt 6.")
                if (
                    cells[0] in a
                    and cells[1] in b
                    and cells[0] != cells[1]
                    and float(cells[10]) < cfg["evalue"]
                    and float(cells[11]) >= cfg["score"]
                ):
                    valid_hits += 1
        need(valid_hits, "No passing hits for GFF A → GFF B. Check ID prefixes, direction and thresholds.")
        self.stats["passing_hit_rows"] = valid_hits
        self.stats["wgdi"] = wgdi_version(out)
        base = dict(
            gff1="a.gff",
            gff2=side + ".gff",
            lens1="a.lens",
            lens2=side + ".lens",
            blast="hits.tsv",
            blast_reverse="false",
            score=cfg["score"],
            evalue=cfg["evalue"],
            repeat_number=20,
            position="order",
        )

        def run(flag, name, settings, result):
            file = name + ".conf"
            write(out / file, f"[{name}]\n" + "".join(f"{k} = {v}\n" for k, v in settings.items()))
            self.keep(file)
            self.command(["wgdi", flag, file], f"WGDI {flag} · {name}")
            self.keep(result)

        run(
            "-d",
            "dotplot",
            dict(
                base,
                genome1_name="A",
                genome2_name="A" if cfg["self"] else "B",
                multiple=cfg["multiple"],
                figsize="8,8",
                savefig="dotplot.pdf",
            ),
            "dotplot.pdf",
        )
        run(
            "-icl",
            "collinearity",
            dict(
                base,
                comparison="genomes",
                multiple=cfg["multiple"],
                process=cfg["threads"],
                grading="50,30,25",
                mg=f"{cfg['gap']},{cfg['gap']}",
                pvalue=1,
                savefile="blocks.collinearity",
            ),
            "blocks.collinearity",
        )
        genes, expected = set(), set()
        sample = None
        if cfg["ks_limit"]:
            sample, targets = sample_targets(
                out / "blocks.collinearity", cfg["ks_limit"], cfg["self"], self.selection.get("sample_taxa")
            )
            write(out / "targets.tsv", "".join(f"{g}\t{h}\n" for g, h in targets))
            self.keep("targets.tsv")
            expected = {tuple(sorted(pair)) for pair in targets}
            need(len(expected) == len(targets), "Ambiguous target pairs.")
            genes = {g for pair in targets for g in pair}
            self.stats.update(ks_sampled=sample["sampled"], ks_population=sample["population"])
            self.notes.append(
                f"Ks estimated on {sample['sampled']} of {sample['population']} distinct blocks by "
                "stable hash. Use blocks.collinearity, pairs.ks and sample.json together. "
                "BlockInfo is structural only."
            )
        else:
            with safe_input(out / "blocks.collinearity") as f:
                for line in f:
                    if not line.startswith("#") and line.strip():
                        r = line.split()
                        genes.update([r[0], r[2]])
                        if "all.cds" in supplied or "pairs.ks" in supplied:
                            expected.add(tuple(sorted((r[0], r[2]))))
        need(genes, "WGDI produced no collinear genes.")
        if "all.cds" in supplied:
            if cfg["format_a"] == "gff3-protein" or (not cfg["self"] and cfg["format_b"] == "gff3-protein"):
                # NCBI CDS FASTA uses a compound first word. Match the explicit protein_id instead.
                count = 0
                with (out / "selected.cds").open("x", encoding="utf8", newline="\n") as dest:
                    for name, seq in fasta(out / "all.cds", protein_id=True):
                        if name in genes:
                            dest.write(f">{name}\n{seq}\n")
                            count += 1
                (out / "selected.cds").replace(out / "all.cds")
                self.stats["selected_cds"] = count
                self.notes.append(
                    "Selected collinear CDSs by bracketed protein_id when present, else first FASTA word."
                )
            for filename in ("all.cds", "all.pep"):
                seen = set()
                for name, _ in fasta(out / filename):
                    need(name not in seen, f"Repeated FASTA ID: {name}.")
                    seen.add(name)
                need(genes <= seen, f"Missing collinear gene IDs in {filename}.")
            # WGDI's own ks implementation constructs a shell pipeline. Only fixed
            # bare executable names and fixed filenames can enter its configuration.
            run(
                "-ks",
                "ks",
                dict(
                    cds_file="all.cds",
                    pep_file="all.pep",
                    align_software="mafft",
                    pairs_file="targets.tsv" if sample else "blocks.collinearity",
                    ks_file="pairs.ks",
                    mafft_path="mafft",
                    pal2nal_path=perl_path(),
                    yn00_path="yn00",
                ),
                "pairs.ks",
            )
        has_ks = (out / "pairs.ks").exists()
        if has_ks:
            ks = self.keep("pairs.ks")
            self.stats.update(audit_ks(ks, cfg["method"], expected))
            if sample:
                sample["ks_sha256"] = hash_file(ks)
                write(out / "sample.json", json.dumps(sample, indent=2))
                self.keep("sample.json")
            if self.stats["unestimated_pairs"]:
                self.keep("missing_ks.tsv")
                self.notes.append(
                    "Collinear pairs without usable Ks are listed in missing_ks.tsv. Inspect analysis.log."
                )
            expected.clear()
        run(
            "-bi",
            "blockinfo",
            dict(
                base,
                collinearity="blocks.collinearity",
                ks="pairs.ks" if has_ks and not sample else "none",
                ks_col=cfg["method"],
                savefile="blockinfo.csv",
            ),
            "blockinfo.csv",
        )
        with safe_input(out / "blockinfo.csv") as f:
            rows = list(csv.DictReader(f))
            need(rows, "No blocks survived.")
            self.stats["blocks"] = len(rows)
            self.stats["anchor_rows"] = sum(int(x["length"]) for x in rows)
            self.stats["valid_medians"] = sum(float(x["ks_median"]) >= 0 for x in rows)
            need(not has_ks or sample or self.stats["valid_medians"], "No matching valid Ks in WGDI blocks.")
        if not has_ks:
            self.notes.append("Structural analysis only. Ks was neither provided nor estimated.")

    def cafe(self):
        tree = (self.out / "time.nwk").read_text(encoding="utf-8")
        if self.selection.get("excluded"):
            removed = self.selection["excluded"]
            self.stats["excluded_taxa"] = len(removed)
            self.stats["zero_rows_removed"] = self.selection["zero_rows_removed"]
            self.notes.append(
                "Ingroup-only CAFE5. Excluded taxa: "
                + ", ".join(removed)[:400]
                + ". All-zero ingroup families removed. See selection in result.json."
            )
        names = check_time_tree(tree)
        countfile = self.out / "families.tsv"
        converted = self.out / "converted.tsv"
        with safe_input(countfile) as f, converted.open("x", encoding="utf8", newline="\n") as target:
            layout = family_counts(f, target)
        converted.replace(countfile)
        self.stats["matrix_type"] = self.selection.get("matrix_type", layout)
        if self.stats["matrix_type"] != "CAFE5":
            self.notes.append(
                "OrthoFinder counts converted to families.tsv. Check orthology and family ascertainment."
            )
        zeros = []
        if self.selection.get("zero_rows_removed"):
            path = Path("inputs/removed_ids.txt")
            need(
                path.is_file()
                and not path.is_symlink()
                and path.stat().st_size <= LIMIT
                and hash_file(path) == self.selection.get("removed_sha256"),
                "Missing or changed ingroup exclusion list.",
            )
            self.inputs[path.name] = self.selection["removed_sha256"]
            with safe_input(path) as f:
                zeros = [x.rstrip("\r\n") for x in f]
            need(len(zeros) == self.selection["zero_rows_removed"], "Ingroup exclusion count mismatch.")
        rows, routes, metrics = cafe_screen(countfile, tree, self.cfg["max_spread"], zeros)
        self.keep("families.tsv")
        self.stats.update(taxa=len(names), **metrics)
        self.notes.append(
            "family_audit.tsv traces selection and reconstruction. Root-side counts describe observed "
            "nonzero tips and do not establish ancestral presence."
        )
        if metrics["spread_removed"]:
            self.notes.append(
                "An explicit copy-number range filter removed families. Check sensitivity to this threshold."
            )
        cmd = ["cafe5", "-i", "families.tsv", "-t", "time.nwk", "-o", "cafe", "-c", str(self.cfg["threads"])]
        model = "Base"
        if self.cfg["gamma"] != 1:
            model = "Gamma"
            cmd += ["-k", str(self.cfg["gamma"])]
        self.command(cmd, "CAFE5 · " + model)
        self.keep("time.nwk")
        for ext in ("clade_results.txt", "report.cafe", "results.txt", "change.tab", "count.tab"):
            self.keep(f"cafe/{model}_{ext}")
        for ext in ("family_results.txt", "branch_probabilities.tab", "asr.tre"):
            path = f"cafe/{model}_{ext}"
            if (self.out / path).is_file() and (self.out / path).stat().st_size:
                self.keep(path)
        result = self.files[model + "_results.txt"].read_text(encoding="utf-8")
        estimated = re.search(r"(?mi)^\s*Lambda:\s*(\S+)", result)
        maximum = re.search(r"Maximum possible lambda for this topology:\s*(\S+)", result)
        likelihood = re.search(r"Final Likelihood \(-lnL\):\s*(\S+)", result)
        for tag, match in (("lambda", estimated), ("lambda_limit", maximum), ("neg_log_likelihood", likelihood)):
            if match:
                val = float(match[1])
                need(
                    math.isfinite(val) and (tag == "neg_log_likelihood" or val > 0),
                    "Invalid CAFE5 estimate. Inspect likelihood, family sizes and time scale.",
                )
                self.stats[tag] = val
        if not estimated or not likelihood:
            self.notes.append("Could not read all CAFE5 estimates. Inspect the model report before interpretation.")
        if estimated and maximum and float(estimated[1]) >= float(maximum[1]) * 0.99:
            self.notes.append(
                "Lambda near its upper bound. Review family sizes and convergence before interpretation."
            )
        self.stats.update(model=model)
        # Verify clade totals from the per-family reconstruction. A missing clade
        # stays missing. Root and all-zero columns need not occur in the report.
        with safe_input(self.files[model + "_clade_results.txt"]) as f:
            values = list(csv.reader(f, delimiter="\t"))
        with safe_input(self.files[model + "_change.tab"]) as f:
            history = csv.reader(f, delimiter="\t")
            cols = next(history)[1:]
            plus, minus = [0] * len(cols), [0] * len(cols)
            inferred = set()
            for row in history:
                if not row:
                    continue
                need(len(row) == len(cols) + 1, "CAFE change table columns disagree.")
                need(row[0] in rows and row[0] not in inferred, "Unexpected or repeated reconstructed family ID.")
                inferred.add(row[0])
                for j, v in enumerate(row[1:]):
                    plus[j] += int(v) > 0
                    minus[j] += int(v) < 0
            totals = dict(zip(cols, zip(plus, minus)))
            observed = {row[0]: tuple(map(int, row[1:3])) for row in values[1:] if row}
            need(
                len(totals) == len(cols) == 2 * len(names) - 1
                and len(observed) == len(values) - 1
                and all(observed.get(k, (0, 0)) == v for k, v in totals.items())
                and observed.keys() <= totals.keys(),
                "CAFE clade totals and change.tab disagree.",
            )
            retained = len(inferred)
            need(retained, "No reconstructed families.")
            family_routes(self.out / "family_audit.tsv", routes, inferred)
            self.keep("family_audit.tsv")
            self.stats.update(
                reconstructed_families=retained, reported_branches=len(observed), reconciled_branches=len(cols) - 1
            )
            if retained != len(rows):
                self.notes.append("Reconstructed families differ from submitted families. Check CAFE filtering.")

    def ml(self):
        cfg = self.cfg
        names, sites, loci = dna_matrix(self.out / "aligned.phy", self.out)
        need(len(names) >= 4, "Use at least four taxa for an unrooted ML topology.")
        if cfg["gene_trees"]:
            need(
                loci > 1 and loci <= 10000 and loci * len(names) <= 600000,
                "Gene concordance needs a multi-locus TSV (2–10,000 loci, up to 600,000 locus × taxon entries).",
            )
        self.stats.update(taxa=len(names), sites=sites, loci=loci)
        self.keep("matrix.phy")
        self.keep("partitions.nex")
        self.keep("loci.tsv")
        cmd = [
            "iqtree2",
            "-s",
            "matrix.phy",
            "-st",
            "DNA",
            "-pre",
            "ml",
            "-m",
            cfg["ml_model"],
            "-nt",
            str(cfg["threads"]),
            "-seed",
            str(cfg["seed"]),
        ]
        if cfg["partitioned"]:
            need(loci > 1, "For partitioned inference supply multiple loci in a locus/taxon/sequence TSV.")
            cmd += ["-p", "partitions.nex"]
        if cfg["supports"]:
            cmd += ["-alrt", "1000", "-B", "1000"]
        self.command(cmd, "IQ-TREE 2 · maximum likelihood")
        for f in ("ml.treefile", "ml.iqtree", "ml.log"):
            self.keep(f)
        for f in ("ml.contree", "ml.splits.nex", "ml.best_scheme.nex"):
            if (self.out / f).is_file():
                self.keep(f)
        raw = (self.out / "ml.treefile").read_text(encoding="utf-8").strip()
        leaves = re.findall(r"[(,]\s*([^():,\s]+)\s*:", raw)
        need(
            len(leaves) == len(names) and set(leaves) == set(names) and raw.endswith(";"),
            "Inferred and submitted species IDs differ. Check ml.treefile.",
        )
        self.notes.append(
            "Unrooted ML gene or concatenation tree. Review orthology, model and conflicts. "
            "Select an outgroup split before combining a topology with other evidence."
        )
        if cfg["supports"]:
            self.notes.append("Check SH-aLRT and ultrafast bootstrap supports and convergence in ml.iqtree.")
        if cfg["gene_trees"]:
            common = ["-nt", str(cfg["threads"]), "-seed", str(cfg["seed"])]
            self.command(
                [
                    "iqtree2",
                    "-s",
                    "matrix.phy",
                    "-st",
                    "DNA",
                    "-S",
                    "partitions.nex",
                    "-m",
                    cfg["ml_model"],
                    "-pre",
                    "genes",
                    *common,
                ],
                "IQ-TREE 2 · separate locus trees",
            )
            raw = self.keep("genes.treefile")
            with safe_input(raw) as inp:
                n = sum(1 for r in inp if r.strip())
            need(n == loci, "Separate tree count differs from alignment partitions. Inspect genes.log.")
            self.stats["gene_trees"] = n
            for f in ("genes.iqtree", "genes.log"):
                self.keep(f)
            self.command(
                ["iqtree2", "-t", "ml.treefile", "--gcf", "genes.treefile", "-pre", "edge", *common],
                "IQ-TREE 2 · gene concordance factors",
            )
            for f in ("edge.cf.stat", "edge.cf.branch", "edge.cf.tree", "edge.log"):
                self.keep(f)
            self.notes.append(
                "Gene concordance uses unrooted splits. Tree numbers index genes.treefile lines. "
                "Names are not inferred from partition order. Check short, invariant or linked loci."
            )

    def dates(self):
        control = self.cfg
        tree = (self.out / "calibrated.tre").read_text(encoding="utf-8").strip()
        header = tree.splitlines()[0].strip().split() if tree else []
        need(
            len(header) == 2
            and header[1] == "1"
            and 3 <= int(header[0]) <= 128
            and tree.count(";") == 1
            and tree.endswith(";")
            and ("<" in tree or re.search(r"\b(?:B|U)\s*\(", tree)),
            "Supply one calibrated PAML tree with n 1 header and an upper bound.",
        )
        names, sites, loci = dna_matrix(self.out / "aligned.phy", self.out)
        need(len(names) == int(header[0]), "Alignment and tree must have the same number of species.")
        # Remove internal calibration expressions before scanning terminal IDs.
        # This preflight is for standard PAML binary trees with unquoted tip IDs.
        topology = " ".join(tree.splitlines()[1:])
        topology = re.sub(r"""'[^']*'|"[^"]*"|\b[A-Za-z][A-Za-z0-9]*\s*\([^()]*\)""", "", topology)
        tips = re.findall(r"[(,]\s*([A-Za-z0-9_.-]+)\s*(?=[:,)])", topology)
        need(
            len(tips) == len(names) and set(tips) == set(names),
            "Calibrated tree and alignment IDs differ. Use unquoted tip IDs and quoted calibrations.",
        )
        self.keep("calibrated.tre")
        if self.selection.get("calibrations"):
            self.stats.update(
                ma_per_unit=self.selection["ma_per_unit"], calibrations=len(self.selection["calibrations"])
            )
        self.stats.update(sites=sites, loci=loci)
        self.keep("loci.tsv")
        if loci > 1:
            self.notes.append("Concatenated loci treated as one DNA partition for dating.")
        generators, priors, labels = [], [], []
        # Keep posterior seeds independent of the decision to also inspect the prior.
        for j in [2, 3, 0, 1] if control["prior_check"] else [0, 1]:
            prior = j >= 2
            ident = ("prior" if prior else "chain") + str(j % 2 + 1)
            folder = self.out / ident
            folder.mkdir()
            seed = 2 * (control["seed"] + 7919 * j) + 1
            values = dict(
                seed=seed,
                seqfile="../matrix.phy",
                treefile="../calibrated.tre",
                outfile="out.txt",
                mcmcfile="mcmc.txt",
                ndata=1,
                seqtype=0,
                usedata=int(not prior),
                clock=control["clock"],
                model=control["model"],
                alpha=0,
                ncatG=4,
                cleandata=0,
                BDparas="1 1 0.1 C",
                kappa_gamma="6 2",
                alpha_gamma="1 1",
                rgene_gamma=f"{control['rate_shape']} {control['rate_rate']} 1",
                sigma2_gamma="1 10 1",
                print=1,
                burnin=control["burnin"],
                sampfreq=control["thin"],
                nsample=control["samples"],
            )
            write(folder / "mcmctree.ctl", "".join(f"{k} = {v}\n" for k, v in values.items()))
            role = "prior only" if prior else "chain"
            self.command(["mcmctree", "mcmctree.ctl"], f"MCMCTree · {role} {j % 2 + 1}/2", cwd=folder)
            for name in ("mcmctree.ctl", "FigTree.tre", "out.txt", "mcmc.txt"):
                self.keep(f"{ident}/{name}", f"{ident}_{name}")
            with safe_input(folder / "out.txt") as f:
                match = re.search(r"paml version\s+([0-9A-Za-z.]+)", f.read(1024), re.I)
                f.seek(0)
                labels.append(paml_node_ids(f))
            if match:
                self.stats["paml"] = match[1].rstrip(".")
            (priors if prior else generators).append(folder / "mcmc.txt")
        need(
            len(set(labels)) == 1,
            "The numbered species trees differ between runs. Do not align parameters by order.",
        )
        if labels[0]:
            write(self.out / "paml_nodes.nwk", labels[0] + "\n")
            self.keep("paml_nodes.nwk")
            self.stats["numbered_tree"] = 1
        else:
            self.notes.append(
                "No recognized PAML node index. Inspect each numbered species tree before assigning times."
            )
        if priors:
            diag = split_diagnostic(priors, control["samples"], control["thin"])
            need(len(diag) == len(names) - 1, "Prior-only time count mismatch.")
            write(
                self.out / "prior_diagnostics.tsv",
                "parameter\tclassic_split_Rhat\n"
                + "".join(f"{k}\t{v if v is not None else 'NA'}\n" for k, v in diag.items()),
            )
            self.keep("prior_diagnostics.tsv")
            self.stats["prior_rhat_flagged"] = sum(v is None or v > 1.05 for v in diag.values())
            self.notes.append(
                "Prior-only chains used usedata=0 with separate seeds. These runs measure the effective time prior."
            )
        diagnostics = split_diagnostic(generators, control["samples"], control["thin"])
        if priors:
            need(diag.keys() == diagnostics.keys(), "Prior and posterior time columns differ.")
        need(len(diagnostics) == len(names) - 1, "Expected one time parameter per internal node.")
        write(
            self.out / "diagnostics.tsv",
            "parameter\tclassic_split_Rhat\n"
            + "".join(f"{k}\t{v if v is not None else 'NA'}\n" for k, v in diagnostics.items()),
        )
        self.keep("diagnostics.tsv")
        flags = sum(v is None or v > 1.05 for v in diagnostics.values())
        self.stats.update(
            taxa=int(header[0]),
            samples_per_chain=control["samples"],
            time_parameters=len(diagnostics),
            rhat_flagged=flags,
        )
        self.notes.append(
            "Two independent chains. Check traces, ESS, calibrations and priors. Trees are not pooled."
        )
        if flags:
            self.notes.append("Unstable estimates. At least one split R-hat is missing or above 1.05.")

    def run(self):
        progress("Validating inputs")
        self.prepare()
        required = requirements(self.engine, self.cfg, self.inputs)
        tools = toolchain(required)
        {"wgdi": self.wgdi, "cafe": self.cafe, "dates": self.dates, "ml": self.ml}[self.engine]()
        if Path("STOP").exists():
            raise RuntimeError("Cancelled.")
        progress("Verifying results")
        need(
            tools == toolchain(required), "The analysis programs changed during this job. Use a stable environment."
        )
        record = dict(
            schema="phytoflow.analysis/1",
            engine=self.engine,
            toolchain=tools,
            parameters=self.cfg,
            inputs=self.inputs,
            selection=self.selection,
            commands=self.commands,
            notes=self.notes,
            stats=self.stats,
            outputs={k: hash_file(p) for k, p in self.files.items()},
        )
        write("result.json", json.dumps(record, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
        with zipfile.ZipFile("results.zip", "x", zipfile.ZIP_DEFLATED) as archive:
            archive.write("result.json")
            for k, p in self.files.items():
                archive.write(p, "outputs/" + k)
        progress("Completed")


def check_time_tree(text, *, split=False):
    """Only explicit positive lengths and a binary ultrametric species tree for CAFE5."""
    token = re.compile(r"[:(),;]|[A-Za-z0-9_.+-]+")
    text = text.strip()
    items = token.findall(text)
    need("".join(items) == re.sub(r"\s+", "", text) and len(items) < 2200, "Invalid CAFE tree.")
    position, taxa = 0, set()
    first = set()

    def take():
        nonlocal position
        need(position < len(items), "Incomplete time tree.")
        position += 1
        return items[position - 1]

    def node(depth):
        need(depth <= 128, "Time tree too deep.")
        item = take()
        if item == "(":
            a = node(depth + 1)
            if depth == 0:
                first.update(taxa)
            need(take() == ",", "Nonbinary CAFE tree.")
            b = node(depth + 1)
            need(take() == ")", "Nonbinary CAFE tree.")
            distance = min(a[0], b[0]), max(a[1], b[1])
        else:
            need(re.fullmatch(r"[A-Za-z0-9_.-]+", item) and item not in taxa, "Repeated or invalid tip ID.")
            taxa.add(item)
            distance = (0.0, 0.0)
        if depth:
            need(take() == ":", "Use plain Newick with lengths and no internal labels.")
            d = float(take())
            need(0 < d < 1e9, "CAFE branch lengths must be positive.")
            return distance[0] + d, distance[1] + d
        return distance

    lo, hi = node(0)
    need(
        2 <= len(taxa) <= 128 and take() == ";" and position == len(items) and hi - lo <= max(1e-9, hi * 1e-6),
        "CAFE needs a binary ultrametric time tree.",
    )
    return (first, taxa - first) if split else taxa


def paml_node_ids(stream):
    """Extract the first numbered topology following PAML's explicit species-tree marker."""
    for line in stream:
        if "Species tree for FigTree" in line:
            value = ""
            for row in stream:
                value += row.strip()
                if len(value) > 65536:
                    return ""
                if ";" in value:
                    return value if re.match(r"^\(+\s*\d+_", value) and value.endswith(";") else ""
            break
    return ""


def split_diagnostic(paths, samples, thin):
    """Conventional split R-hat on the time parameters, streaming two half-chains per seed."""
    parts = {}
    n = samples // 2
    for path in paths:
        with safe_input(path) as f:
            header = f.readline().strip().split()
            times = {j: k for j, k in enumerate(header) if k.startswith("t_n")}
            need(times, "No MCMCTree node time columns.")
            accum = {k: [[0, 0.0, 0.0], [0, 0.0, 0.0]] for k in times.values()}
            count = 0
            initial = False
            for line in f:
                if not line.strip():
                    continue
                row = line.strip().split()
                # Some PAML releases include generation 1 in addition to the
                # requested regularly spaced samples. Keep only the stated grid.
                if count == 0 and thin > 1 and row[0] == "1" and not initial:
                    initial = True
                    continue
                count += 1
                need(int(row[0]) == count * thin, "Unexpected MCMC generation spacing.")
                if n < count <= samples - n:
                    continue
                need(len(row) == len(header), "Incomplete chain.")
                for j, k in times.items():
                    x = float(row[j])
                    need(math.isfinite(x), "Nonfinite MCMC time.")
                    part = accum[k][int(count > n)]
                    part[0] += 1
                    prev = part[1]
                    part[1] += (x - prev) / part[0]
                    part[2] += (x - prev) * (x - part[1])
            need(count == samples, "Unexpected number of MCMC samples.")
            for k, stats in accum.items():
                parts.setdefault(k, []).extend(stats)
    values = {}
    for k, rows in parts.items():
        need(len(rows) == 4, "Chain time columns differ.")
        within = statistics.mean(x[2] / (n - 1) for x in rows)
        between = statistics.variance(r[1] for r in rows)
        values[k] = math.sqrt((n - 1) / n + between / within) if within > 0 else None
    return values


def perl_path():
    p = shutil.which("pal2nal.pl")
    need(p and re.fullmatch(r"/[A-Za-z0-9_./+-]+", p), "pal2nal.pl must be on a simple, absolute PATH.")
    return p


if __name__ == "__main__":
    os.umask(0o077)
    bin_folder = os.environ.get("PHYTOFLOW_TOOLS_BIN")
    if bin_folder and os.path.isabs(bin_folder):
        os.environ["PATH"] = bin_folder + os.pathsep + os.environ.get("PATH", "")
    if sys.argv[1:] == ["--check"]:
        print(json.dumps(probe()))
    elif sys.argv[1:] == ["--wgdi-version"]:
        print(json.dumps(wgdi_version()))
    else:
        started = time.monotonic()
        try:
            need(os.name == "posix", "Use Linux, macOS or WSL.")
            need(sys.version_info >= (3, 10), "Python 3.10+ required.")
            need(
                not Path("work").exists()
                and not Path("results.zip").exists()
                and not Path("terminal.json").exists(),
                "Use a new task directory.",
            )
            need(not Path("STOP").exists(), "Cancelled before launch.")
            heartbeat()
            with safe_input(Path("task.json")) as stream:
                Runner(json.load(stream)).run()
            finish("completed", started)
        except Exception as e:
            if not Path("terminal.json").exists():
                finish("cancelled" if Path("STOP").exists() else "failed", started, str(e))
            print(str(e)[:350], file=sys.stderr)
            sys.exit(1)
