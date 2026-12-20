"""Join external gene-pair blocks to explicit physical coordinates, without inferring alignments."""

from __future__ import annotations

import hashlib
import re

import pandas as pd

from .io_parser import MAX_UPLOAD_BYTES, ParsedTable, parse_delimited_text

MAX_PAIRS = 100_000
GENES = ("gene", "genome", "chr", "length", "start", "end", "strand")
FORMATS = ("mcscanx", "jcvi", "wgdi")


def pairs(text, fmt):
    if fmt not in FORMATS:
        raise ValueError("Select MCScanX, JCVI or WGDI.")
    block, ordinal, count = None, 0, 0
    for n, line in enumerate(text.lstrip("\ufeff").splitlines(), 1):
        line = line.strip()
        if not line:
            continue
        if line.startswith("#"):
            if fmt == "jcvi" and line == "###":
                ordinal += 1
                block = f"J{ordinal}"
            elif fmt != "jcvi" and (hit := re.match(r"^#+\s*Alignment\s+(\d+):", line)):
                block = hit[1]
            continue
        message = f"{fmt} · line {n}: check the selected file format and block header."
        if block is None:
            raise ValueError(message)
        fields = line.split()
        if fmt == "mcscanx":
            hit = re.fullmatch(r"(\d+)\s*-\s*\d+:\s+(\S+)\s+(\S+)(?:\s+\S+)?", line)
            if not hit or block != hit[1]:
                raise ValueError(message)
            a, b = hit[2], hit[3]
        elif fmt == "jcvi":
            if len(fields) not in (2, 3):
                raise ValueError(message)
            a, b = fields[:2]
        else:
            if len(fields) != 5 or not all(re.fullmatch(r"\d+(?:\.0+)?", fields[i]) for i in (1, 3)):
                raise ValueError(message)
            # WGDI locations may be gene ranks, never treat them as bp.
            a, b = fields[0], fields[2]
        count += 1
        if count > MAX_PAIRS:
            raise ValueError(f"Limit the file to {MAX_PAIRS:,} anchors.")
        yield block, a, b
    if not count:
        raise ValueError("No anchor pairs found.")


def join_anchors(fmt, links, coordinates):
    if len(links.encode()) + len(coordinates.encode()) > MAX_UPLOAD_BYTES:
        raise ValueError("Limit both input files together to 15 MB.")
    table = parse_delimited_text(coordinates.lstrip("\ufeff"))
    if table.warnings:
        raise ValueError("Coordinate table truncated. Subset it before importing.")
    required = set(GENES[:-1]) - {"length"}
    if not required.issubset(table.df):
        raise ValueError("Coordinate columns required: gene, genome, chr, start, end. Add length for bp.")
    df = table.df
    if df.gene.duplicated().any() or (df.gene == "").any():
        raise ValueError("Gene IDs in the coordinate table must be non-empty and globally unique.")
    if "strand" not in df:
        df["strand"] = "."
    if "length" not in df:
        df["length"] = ""
    for field in GENES:
        if df[field].str.len().max() > 160:
            raise ValueError(f"{field}: values longer than 160 characters.")
    index = df.set_index("gene", drop=False)
    refs = pd.DataFrame(pairs(links, fmt), columns=["block", "gene_a", "gene_b"])
    data = [refs[["block"]]]
    for side in "ab":
        ids = refs["gene_" + side]
        missing = ids[~ids.isin(index.index)]
        if not missing.empty:
            raise ValueError(
                f"Missing coordinate for {missing.iloc[0][:60]} ({len(missing)} unmatched on {side.upper()})."
            )
        data.append(index.loc[ids, list(GENES)].reset_index(drop=True).add_suffix("_" + side))
    joined = pd.concat(data, axis=1)
    # A self comparison has one namespace. Distinguish axes without changing the gene IDs.
    self_pair = (joined.genome_a == joined.genome_b).all() and joined.genome_a.nunique() == 1
    if self_pair:
        joined["genome_a"] += " [A]"
        joined["genome_b"] += " [B]"
    if joined.memory_usage(deep=True).sum() > 110_000_000:
        raise ValueError("Joined table too large. Use shorter labels or fewer blocks.")
    meta = {
        "format": fmt,
        "self_comparison": bool(self_pair),
        "rank_only": bool((joined.length_a == "").any() or (joined.length_b == "").any()),
        "pairs_sha256": hashlib.sha256(links.encode()).hexdigest(),
        "positions_sha256": hashlib.sha256(coordinates.encode()).hexdigest(),
    }
    return ParsedTable(
        df=joined,
        filename=f"{fmt}_anchors.tsv",
        encoding="utf-8",
        delimiter="\\t",
        source_kind="anchors",
        source_meta=meta,
    )
