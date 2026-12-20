"""Structural checks for imported data. Matching hashes do not authenticate the sender."""

from __future__ import annotations

import csv
import re

from .model import LIMITS, Options, check_roles, identifier, require, safe_cell
from .overview import BINS, MAX_PLOT_SEQS

MESSAGE = "Invalid result snapshot / 结果快照结构无效"


def _text(value):
    return isinstance(value, str) and bool(identifier(value))


def _integer(value, minimum=0, maximum=10**15):
    return type(value) is int and minimum <= value <= maximum


def _number(value, maximum=10**15):
    return value is None or (type(value) in (int, float) and 0 <= value <= maximum)


def _row(row, width):
    return (
        isinstance(row, list)
        and len(row) == width
        and all(type(v) in (int, float, str, bool, type(None)) for v in row)
    )


def _tracks(tracks):
    require(isinstance(tracks, list) and 1 <= len(tracks) <= MAX_PLOT_SEQS, MESSAGE)
    seen = set()
    for entry in tracks:
        require(
            isinstance(entry, dict)
            and _text(entry.get("sequence"))
            and _integer(entry.get("length"), 1)
            and _integer(entry.get("stride"), 1),
            MESSAGE,
        )
        name = entry["sequence"]
        length = entry["length"]
        row = entry.get("row")
        require(
            name not in seen
            and _row(row, 20)
            and row[:2] == [name, length]
            and all(_number(v) for v in row[1:]),
            MESSAGE,
        )
        seen.add(name)
        bands = entry.get("bands")
        require(isinstance(bands, list) and 1 <= len(bands) <= BINS, MESSAGE)
        left = 0
        for band in bands:
            require(
                _row(band, 7)
                and _integer(band[0])
                and band[0] == left
                and _integer(band[1], left + 1, length)
                and all(_number(v, 100) for v in band[2:6])
                and _number(band[6], 10**8),
                MESSAGE,
            )
            left = band[1]
        require(left == length, MESSAGE)


def _sections(data):
    for key, role in [
        ("assembly", "assembly"),
        ("annotation", "annotation"),
        ("functions", "functions"),
        ("agp", "agp"),
        ("sequence_roles", "sequence_report"),
        ("assembly_comparison", "assembly_stats"),
        ("repeats", "repeats"),
        ("centromeres", "centromeres"),
        ("depth", "depth"),
    ]:
        require(
            (role in data["inputs"]) == (key in data)
            and isinstance(data.get(key, {}), dict),
            MESSAGE,
        )
    require(("assembly" in data) == ("tracks" in data), MESSAGE)
    if "assembly" in data:
        a = data["assembly"]
        require(
            a.get("format") in ("FASTA", "FAI")
            and isinstance(a.get("records"), dict)
            and isinstance(a.get("fragments", {}), dict)
            and _integer(a["records"].get("count"), 1)
            and _integer(a["records"].get("span_bp"), 1),
            MESSAGE,
        )
        _tracks(data["tracks"])
    if "annotation" in data:
        a = data["annotation"]
        require(
            a.get("format") in ("GFF3", "GTF")
            and _integer(a.get("genes"))
            and _integer(a.get("transcripts")),
            MESSAGE,
        )
        # Older previews predate source grouping. Keep them readable.
        if "phase_patterns" in a or "phase_sources" in data["tables"]:
            groups = a.get("phase_patterns")
            require(
                isinstance(groups, dict)
                and set(groups)
                <= {
                    "single",
                    "unknown_strand",
                    "nonzero_first",
                    "overlap",
                    "outside_exons",
                    "missing_phase",
                    "rejected_part",
                    "phase_only",
                    "remainder_only",
                    "all_zero",
                    "neither",
                }
                and all(_integer(n, 1) for n in groups.values())
                and sum(groups.values()) == a.get("coding_transcripts")
                and a["coding_transcripts"] <= a["transcripts"]
                and ("phase_sources" in data["tables"]) == bool(a.get("phase_checks")),
                MESSAGE,
            )
            if "phase_sources" in data["tables"]:
                info = data["tables"]["phase_sources"]
                require(
                    isinstance(info, dict)
                    and info.get("columns")
                    == [
                        "phase_group",
                        "CDS_source",
                        "models",
                        "checked",
                        "phase_only",
                        "remainder_only",
                        "all_zero",
                        "neither",
                        "excluded",
                    ]
                    and _integer(info.get("rows"), 1, a["coding_transcripts"]),
                    MESSAGE,
                )
    if "functions" in data:
        require(_row(data["functions"].get("union"), 7), MESSAGE)
        record = data["functions"].get("protein_coding")
        require(record is None or _row(record, 4), MESSAGE)
    for k, field, width, limit in [
        ("sequence_roles", "groups", 6, 6),
        ("assembly_comparison", "review", 4, 400),
        ("functions", "sources", 7, 256),
        ("repeats", "top", 4, 20),
    ]:
        if k in data:
            rows = data[k].get(field)
            require(
                isinstance(rows, list)
                and len(rows) <= limit
                and all(_row(r, width) and _text(r[0]) for r in rows),
                MESSAGE,
            )
    if "boundaries" in data:
        counts = data["boundaries"]
        require(
            isinstance(counts, dict)
            and set(counts) == {"junction", "CDS_status", "initial", "terminal"}
            and all(
                isinstance(c, dict)
                and len(c) <= 10
                and all(_integer(n, 1) for n in c.values())
                for c in counts.values()
            )
            and "boundary_summary" in data["tables"],
            MESSAGE,
        )
    ex = data.get("external", {})
    require(isinstance(ex, dict) and ("lai" not in ex or _row(ex["lai"], 7)), MESSAGE)
    if "busco" in ex:
        b = ex["busco"]
        require(
            isinstance(b, list)
            and 1 <= len(b) <= 2
            and all(
                isinstance(v, dict)
                and v.get("scope") in ("genome", "genes")
                and _integer(v.get("n"), 1)
                and isinstance(v.get("lineage"), str)
                and isinstance(v.get("mode"), str)
                and all(
                    type(v.get(k)) in (float, int) and 0 <= v[k] <= 100 for k in "CSDFM"
                )
                for v in b
            )
            and len({v["scope"] for v in b}) == len(b),
            MESSAGE,
        )
    if "busco_comparison" in ex:
        comp = ex["busco_comparison"]
        require(
            isinstance(comp, dict)
            and {
                "busco_hits",
                "busco_markers",
                "busco_transitions",
                "busco_changes",
                "busco_counts",
            }
            <= data["tables"].keys(),
            MESSAGE,
        )
        matrix = comp.get("matrix")
        require(
            isinstance(matrix, list)
            and len(matrix) == 4
            and all(
                isinstance(row, list)
                and len(row) == 4
                and all(_integer(n) for n in row)
                for row in matrix
            ),
            MESSAGE,
        )
        total = sum(map(sum, matrix))
        changed = total - sum(row[i] for i, row in enumerate(matrix))
        require(
            len(ex.get("busco", [])) == 2
            and all(v["n"] == total for v in ex["busco"])
            and comp.get("total") == total
            and comp.get("changed") == changed
            and sum(sum(row[2:]) for row in matrix[:2])
            == comp.get("complete_genome_only")
            and sum(sum(row[:2]) for row in matrix[2:])
            == comp.get("complete_genes_only"),
            MESSAGE,
        )
    for key, width, limit in [
        ("quast", 3, 4000),
        ("merqury", 5, 30),
        ("busco", None, 2),
        ("busco_stops", 4, 2),
    ]:
        if key in ex:
            rows = ex[key]
            require(
                isinstance(rows, list)
                and 1 <= len(rows) <= limit
                and all(_row(r, width) if width else isinstance(r, dict) for r in rows),
                MESSAGE,
            )


def _table(path, meta, progress):
    require(
        isinstance(meta, dict) and _integer(meta.get("rows"), 0, 100_000_000), MESSAGE
    )
    cols = meta.get("columns")
    preview = meta.get("preview")
    require(
        isinstance(cols, list)
        and 1 <= len(cols) <= 100
        and all(
            isinstance(k, str) and re.fullmatch(r"[A-Za-z0-9_]{1,64}", k) for k in cols
        )
        and len(set(cols)) == len(cols)
        and isinstance(preview, list)
        and len(preview) == min(meta["rows"], 12),
        MESSAGE,
    )
    with path.open(encoding="utf8", newline="") as f:
        reader = csv.reader(f, delimiter="\t", strict=True)
        require(next(reader, None) == cols, MESSAGE)
        count = 0
        for count, row in enumerate(reader, 1):
            require(
                len(row) == len(cols) and sum(map(len, row)) < 128000,
                "Invalid result row / 结果表格式异常",
            )
            if count <= len(preview):
                values = preview[count - 1]
                require(
                    _row(values, len(cols))
                    and row == ["" if v is None else str(safe_cell(v)) for v in values],
                    MESSAGE,
                )
            if progress and not count % 50000:
                progress("verify", count)
        require(count == meta["rows"], "Result row count mismatch / 记录数与摘要不一致")


def validate(data, manifest, out, progress):
    names = set(manifest["sha256"])
    require(
        data.get("format") == manifest["format"]
        and data.get("version") == manifest.get("version")
        and _text(data.get("version"))
        and isinstance(data.get("tables"), dict)
        and isinstance(data.get("figures"), list)
        and isinstance(data.get("inputs"), dict)
        and isinstance(data.get("flags"), dict)
        and isinstance(data.get("flag_labels"), dict)
        and isinstance(data.get("options"), dict),
        MESSAGE,
    )
    check_roles(set(data["inputs"]))
    Options.model_validate(data["options"])
    for role, item in data["inputs"].items():
        require(
            isinstance(item, dict)
            and _text(item.get("name"))
            and not re.search(r"[/\\]", item["name"])
            and _integer(item.get("bytes"), 1, LIMITS[role])
            and isinstance(item.get("sha256"), str)
            and re.fullmatch(r"[0-9a-f]{64}", item["sha256"]),
            MESSAGE,
        )
    require(
        set(data["flags"]) == set(data["flag_labels"])
        and all(
            _text(k) and _integer(n, 1) and isinstance(data["flag_labels"][k], str)
            for k, n in data["flags"].items()
        ),
        MESSAGE,
    )
    _sections(data)
    if "comparison_bytes" in data:
        pair = {"comparison_lengths.tsv", "comparison_qc.tsv"}
        require(
            pair <= names
            and _integer(data["comparison_bytes"], 1)
            and data["comparison_bytes"] == sum((out / k).stat().st_size for k in pair),
            MESSAGE,
        )
    figures = data["figures"]
    require(
        all(isinstance(v, str) and v + ".svg" in names for v in figures)
        and len(set(figures)) == len(figures),
        MESSAGE,
    )
    require(
        {"flags", "flag_examples"} <= set(data["tables"])
        and names
        == {"summary.json", "README.txt", "options.json", "report.html"}
        | {k + ".tsv" for k in data["tables"]}
        | {k + ".svg" for k in figures},
        "Unexpected report members / 结果文件与索引不符",
    )
    for key, meta in data["tables"].items():
        _table(out / (key + ".tsv"), meta, progress)
