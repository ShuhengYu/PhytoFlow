"""BUSCO full tables. Count unique markers, retain every hit, compare identical panels only."""

from __future__ import annotations

import re
from collections import Counter
from dataclasses import dataclass

from .model import Study, identifier, require

HEADER = re.compile(r"^#\s*busco\s+id\tstatus\t", re.IGNORECASE | re.MULTILINE)
LINEAGE = re.compile(r"lineage dataset(?:\s+is)?\s*:?\s+([^\s(]+)", re.IGNORECASE)
DATE = re.compile(r"Creation date:\s*(\d{4}-\d{2}-\d{2})", re.IGNORECASE)
SIZE = re.compile(r"number of BUSCOs:\s*(\d+)", re.IGNORECASE)
STATUS = {"Complete": "S", "Duplicated": "D", "Fragmented": "F", "Missing": "M"}
ORDER = ("S", "D", "F", "M")
MARKER_LIMIT = 50000
HIT_LIMIT = 200000


@dataclass(slots=True)
class MarkerSet:
    summary: dict
    counts: dict[str, int]
    states: dict[str, str]
    copies: Counter
    hits: list[tuple]
    date: str


def parse_full(study: Study, raw: str, scope: str) -> MarkerSet:
    """Read the BUSCO v5 column header and the declared ODB marker count."""
    states, hits, copies = {}, [], Counter()
    fields = {}
    lineage = date = ""
    n = 0
    seen = set()
    coordinates = False
    for i, line in enumerate(raw.splitlines(), 1):
        if not line.strip():
            continue
        error = f"BUSCO {scope} · line {i} / 请检查 full_table.tsv 第 {i} 行"
        if line.startswith("#"):
            if match := LINEAGE.search(line):
                require(not lineage and not fields, error)
                lineage = identifier(re.split(r"[\\/]", match[1].rstrip("/\\"))[-1])
                if dm := DATE.search(line):
                    date = dm[1]
                if nm := SIZE.search(line):
                    n = int(nm[1])
                    require(0 < n <= MARKER_LIMIT, error)
            if HEADER.match(line):
                require(
                    not fields and lineage and n > 0,
                    "BUSCO full table needs lineage and number of BUSCOs / 请保留谱系及标记总数表头",
                )
                cols = [c.strip().lower() for c in line.lstrip("# ").split("\t")]
                fields = {name: j for j, name in enumerate(cols)}
                require(
                    len(fields) == len(cols)
                    and {"sequence", "score", "length"} <= fields.keys(),
                    error,
                )
                coords = {"gene start", "gene end"}
                require(
                    not coords.intersection(fields) or coords <= fields.keys(), error
                )
                coordinates = coords <= fields.keys()
                require(
                    coordinates == (scope == "genome"),
                    "Wrong BUSCO full table slot / 坐标全表用于组装，蛋白全表用于注释。转录本请用摘要",
                )
            continue
        cells = line.split("\t")
        require(fields and len(cells) >= 2 and cells[1] in STATUS, error)
        marker = identifier(cells[0])
        require(re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.:-]{0,199}", marker), error)
        status = STATUS[cells[1]]
        old = states.setdefault(marker, status)
        require(
            len(states) <= n
            and old == status
            and (not copies[marker] or status == "D"),
            error,
        )
        if status == "M":
            require(len(cells) == 2 or not any(c.strip() for c in cells[2:]), error)
            require(marker not in copies, error)
            copies[marker] = 0
            continue

        def field(key, fields=fields, cells=cells, error=error):
            require(fields[key] < len(cells), error)
            return cells[fields[key]].strip()

        target = identifier(field("sequence"))
        score = field("score")
        length = field("length")
        require(
            re.fullmatch(r"-?\d{1,10}(?:\.\d{1,12})?", score)
            and re.fullmatch(r"[1-9]\d{0,9}", length),
            error,
        )
        start = end = strand = None
        if coordinates:
            s, e = field("gene start"), field("gene end")
            require(
                re.fullmatch(r"\d{1,13}", s) and re.fullmatch(r"\d{1,13}", e), error
            )
            start, end = int(s), int(e)
            strand = field("strand") if "strand" in fields else None
            require(strand in (None, "+", "-"), error)
            if study.seqs:
                require(
                    target in study.seqs
                    and max(start, end) <= study.seqs[target].length,
                    f"Incompatible BUSCO target or position at line {i} / 组装与 BUSCO 全表的序列名或坐标不一致，第 {i} 行",
                )
        unique = (marker, target, start, end, strand)
        require(unique not in seen and len(hits) < HIT_LIMIT, error)
        seen.add(unique)
        copies[marker] += 1
        hits.append(
            (
                scope,
                marker,
                status,
                target,
                start,
                end,
                strand,
                float(score),
                int(length),
            )
        )
    require(
        fields and n == len(states),
        "Incomplete BUSCO marker list / 标记数与 BUSCO 表头不一致",
    )
    require(
        all(copies[k] >= 2 for k, v in states.items() if v == "D"),
        "Incomplete duplicated BUSCO hits / 重复标记未提供全部命中",
    )
    count = Counter(states.values())
    nums = {"C": count["S"] + count["D"], **{k: count[k] for k in ORDER}}
    summary = {
        "scope": scope,
        "lineage": lineage,
        "mode": "genome" if coordinates else "proteins",
        "n": n,
        **{key: round(100 * v / n, 1) for key, v in nums.items()},
    }
    return MarkerSet(summary, nums, states, copies, hits, date)


def write_marker_tables(
    study: Study, panels: dict[str, MarkerSet], bundles: dict, comparable: bool
) -> None:
    if not panels:
        return
    study.table(
        "busco_hits",
        "scope marker status target reported_start reported_end strand score length",
        (hit for p in panels.values() for hit in p.hits),
    )
    study.table(
        "busco_markers",
        "scope marker status hits",
        (
            (scope, k, status, p.copies[k])
            for scope, p in panels.items()
            for k, status in p.states.items()
        ),
    )
    study.table(
        "busco_counts",
        "scope lineage dataset_date n complete single duplicated fragmented missing",
        (
            (scope, p.summary["lineage"], p.date, p.summary["n"], *p.counts.values())
            for scope, p in panels.items()
        ),
    )
    bundles["busco_counts"] = {k: p.counts for k, p in panels.items()}
    if not comparable or len(panels) != 2:
        return
    a, b = panels["genome"], panels["genes"]
    pairs = Counter((v, b.states[k]) for k, v in a.states.items())
    matrix = [[pairs[x, y] for y in ORDER] for x in ORDER]
    transitions = [(x, y, pairs[x, y]) for x in ORDER for y in ORDER]
    study.table("busco_transitions", "genome genes markers", transitions)
    changed = [
        (k, v, b.states[k], a.copies[k], b.copies[k])
        for k, v in a.states.items()
        if v != b.states[k]
    ]
    study.table("busco_changes", "marker genome genes genome_hits gene_hits", changed)
    bundles["busco_comparison"] = {
        "matrix": matrix,
        "changed": len(changed),
        "total": len(a.states),
        "complete_genome_only": sum(
            n for x, y, n in transitions if x in ("S", "D") and y in ("F", "M")
        ),
        "complete_genes_only": sum(
            n for x, y, n in transitions if y in ("S", "D") and x in ("F", "M")
        ),
    }
