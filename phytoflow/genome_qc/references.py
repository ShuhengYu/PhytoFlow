"""Reconcile supplied reference reports without reinterpreting component metadata as FASTA gaps."""

from __future__ import annotations

from collections import Counter, defaultdict

from .assembly import continuity
from .model import MAX_FEATURES, MAX_SEQUENCES, Study, identifier, ratio, require


def _positive(text):
    return text.isascii() and text.isdigit() and len(text) <= 13 and int(text) > 0


def _roles(study: Study):
    """Use exact accession, sequence or UCSC names that identify one supplied record."""
    matched = {}
    header = False
    unmatched = 0
    for i, text in study.lines("sequence_report"):
        if text.startswith("#"):
            if text.lstrip("# ").startswith("Sequence-Name\tSequence-Role\t"):
                header = True
            continue
        fields = text.split("\t")
        require(
            header and len(fields) == 10 and _positive(fields[8]),
            f"NCBI assembly_report.txt · {i} · Check the ten columns and header / 需要含表头的十列表格",
        )
        (
            seq,
            role,
            molecule,
            location,
            genbank,
            _relation,
            refseq,
            unit,
            length,
            ucsc,
        ) = fields
        ids = {
            x
            for x in (seq, genbank, refseq, ucsc)
            if x.lower() not in ("na", "n/a", "-", "") and x in study.seqs
        }
        if not ids:
            unmatched += 1
            continue
        require(
            len(ids) == 1, f"NCBI · {i} · Ambiguous sequence / 一个记录匹配了多条序列"
        )
        key = ids.pop()
        require(
            key not in matched and study.seqs[key].length == int(length),
            f"NCBI · {i} · Length differs or duplicate ID / 长度不符或序列重复 · {key}",
        )
        matched[key] = [
            identifier(v) for v in (role, molecule, location, unit, genbank, refseq)
        ]
    require(matched, "NCBI sequence IDs do not match / NCBI 序列表与组装没有匹配的 ID")
    by_group = defaultdict(list)

    def records():
        for name, seq in study.seqs.items():
            meta = matched.get(name)
            if not meta:
                study.issue("missing_sequence_role", 0, name)
                group = "unmatched"
            else:
                role, _, location, unit, *_ = meta
                if unit.lower() == "non-nuclear" or location.lower() in (
                    "chloroplast",
                    "mitochondrion",
                    "plastid",
                ):
                    group = "non_nuclear"
                elif role == "assembled-molecule" and location.lower() == "chromosome":
                    group = "chromosome"
                elif role in ("unlocalized-scaffold", "unplaced-scaffold"):
                    group = role.replace("-", "_")
                else:
                    group = "other"
            seq.role_group = group
            by_group[group].append(seq.length)
            yield name, seq.length, group, *(meta or [None] * 6)

    study.table(
        "sequence_roles",
        "sequence length_bp group role molecule location assembly_unit GenBank RefSeq",
        records(),
    )
    total = sum(s.length for s in study.seqs.values())
    groups = []
    for group, lengths in sorted(by_group.items()):
        stats = continuity(lengths)
        groups.append(
            [
                group,
                stats["count"],
                stats["span_bp"],
                ratio(stats["span_bp"], total),
                stats["N50"],
                stats["L50"],
            ]
        )
    study.table("role_summary", "group sequences span_bp pct_of_input N50 L50", groups)
    study.data["sequence_roles"] = {
        "matched": len(matched),
        "unused_rows": unmatched,
        "groups": groups,
    }


def _agp(study: Study):
    # Validate object coverage and part order. We do not infer the meaning of linkage evidence.
    observed = study.data["assembly"]["format"] == "FASTA"
    counts = defaultdict(Counter)
    seen = set()
    current = None
    right = part = cursor = 0
    gap_types = Counter()
    component_ids = set()

    def parts():
        nonlocal current, right, part, cursor
        for i, text in study.lines("agp"):
            if text.startswith("#"):
                continue
            fields = text.partition("#")[0].rstrip().split("\t")
            require(
                len(fields) == 9 and all(_positive(v) for v in fields[1:4]),
                f"AGP · {i} · Expected nine columns / 需要九列 AGP",
            )
            name, left, stop, index, code, label, start, finish, orientation = fields
            seq = study.seqs.get(name)
            if current != name:
                require(
                    seq is not None and name not in seen and len(seen) < MAX_SEQUENCES,
                    f"AGP · {i} · Unknown or repeated object / 序列未匹配或分散在多处 · {name[:80]}",
                )
                if current is not None:
                    require(
                        right == study.seqs[current].length,
                        f"AGP · Incomplete object / 对象长度不一致 · {current}",
                    )
                current = name
                right = part = cursor = 0
                seen.add(name)
            a, b, idx = int(left) - 1, int(stop), int(index)
            require(
                a == right and a < b <= seq.length and idx == part + 1,
                f"AGP · {i} · Coordinates or part number not consecutive / 位置或组件编号不连续",
            )
            part = idx
            right = b
            size = b - a
            stats = counts[name]
            stats["parts"] += 1
            require(i <= MAX_FEATURES, "AGP too large / AGP 超过行数上限")
            is_gap = code in ("N", "U")
            if is_gap:
                require(
                    _positive(label)
                    and int(label) == size
                    and finish in ("yes", "no")
                    and (code != "U" or size == 100),
                    f"AGP · {i} · Check gap length and linkage / 缺口长度或连接字段异常",
                )
                stats["gap_count"] += 1
                stats["gap_bp"] += size
                gap_types[identifier(start)] += 1
                identifier(orientation)
            else:
                require(
                    code in {"A", "D", "F", "G", "O", "P", "W"}
                    and _positive(start)
                    and _positive(finish)
                    and int(finish) - int(start) + 1 == size
                    and orientation in ("+", "-", "?", "0", "na"),
                    f"AGP · {i} · Check component type, length or orientation / 组件类别、长度或方向异常",
                )
                component_ids.add(identifier(label))
                stats["component_count"] += 1
            overlap = None
            if observed:
                overlap = 0
                while cursor < len(seq.gaps):
                    x, y = seq.gaps[cursor]
                    if x >= b:
                        break
                    overlap += max(0, min(b, y) - max(x, a))
                    if y > b:
                        break
                    cursor += 1
                if is_gap:
                    stats["overlap"] += overlap
                    if size > overlap:
                        study.issue("agp_gap_not_covered", i, name)
                else:
                    stats["internal_run_bp"] += overlap
            yield name, a + 1, b, part, code, label, start, finish, orientation, overlap
        require(seen, "No AGP rows / AGP 为空")
        require(
            right == study.seqs[current].length,
            f"AGP · Incomplete object / 对象长度不一致 · {current}",
        )

    study.table(
        "agp_parts",
        "sequence start_1 end_1 part type component_or_gap_bp begin_or_gap_type end_or_linkage orientation_or_evidence N_run_overlap_bp",
        parts(),
    )
    study.table(
        "agp_objects",
        "sequence length_bp components gaps gap_bp gap_N_overlap_bp within_component_N_run_bp",
        (
            (
                name,
                study.seqs[name].length,
                s["component_count"],
                s["gap_count"],
                s["gap_bp"],
                s["overlap"] if observed else None,
                s["internal_run_bp"] if observed else None,
            )
            for name, s in counts.items()
        ),
    )
    sums = Counter()
    for v in counts.values():
        sums.update(v)
    study.data["agp"] = {
        "objects": len(seen),
        "components": len(component_ids),
        "placements": sums["component_count"],
        "gap_count": sums["gap_count"],
        "gap_bp": sums["gap_bp"],
        "gap_types": dict(gap_types),
        "gap_overlap_bp": sums["overlap"] if observed else None,
        "within_component_N_run_bp": sums["internal_run_bp"] if observed else None,
    }


def _ncbi_stats(study: Study):
    values = {}
    for i, line in study.lines("assembly_stats"):
        if line.startswith("#"):
            continue
        row = line.split("\t")
        require(
            len(row) == 6,
            f"NCBI assembly_stats.txt · {i} · Expected six columns / 需要六列统计表",
        )
        if row[:4] != ["all"] * 4:
            continue
        metric, value = row[4:]
        if metric == "gc-perc" or "." in value:
            continue
        require(
            metric not in values
            and len(values) < 400
            and value.isascii()
            and value.isdigit()
            and len(value) <= 15,
            f"NCBI · {i} · Check statistic / 指标重复或数值无效",
        )
        values[identifier(metric)] = int(value)
    require(
        "total-length" in values,
        "No overall totals in assembly_stats.txt / 缺少全组装总长度",
    )
    a = study.data["assembly"]
    items = a["records"]
    gaps = study.options.gap_min == 10 and "fragments" in a
    local = {
        "total-length": items["span_bp"],
        "scaffold-count": items["count"],
        "scaffold-N50": items["N50"],
        "scaffold-L50": items["L50"],
        "scaffold-N75": items["Nx"][74][0],
        "scaffold-N90": items["N90"],
    }
    if gaps:
        local.update(
            {
                "contig-count": a["fragments"]["count"],
                "contig-N50": a["fragments"]["N50"],
                "contig-L50": a["fragments"]["L50"],
                "total-gap-length": a["gap_bp"],
            }
        )
        if "spanned-gaps" in values and "unspanned-gaps" in values:
            values["gaps (sum)"] = values["spanned-gaps"] + values["unspanned-gaps"]
            local["gaps (sum)"] = a["gap_count"]
    agp = study.data.get("agp")
    if agp and agp["objects"] == len(study.seqs):
        local["component-count"] = agp["components"]
    rows = []
    for key, reported in values.items():
        actual = local.get(key)
        status = (
            "reference_only"
            if actual is None
            else "match"
            if reported == actual
            else "review"
        )
        if status == "review":
            study.issue("ncbi_difference", 0, f"{key} · {reported} vs {actual}")
        rows.append([key, reported, actual, status])
    study.table("assembly_comparison", "metric reported computed status", rows)
    study.data["assembly_comparison"] = {
        "checked": sum(r[2] is not None for r in rows),
        "matched": sum(r[3] == "match" for r in rows),
        "review": [r for r in rows if r[3] == "review"],
        "reported_components": values.get("component-count"),
        "reported_contigs": values.get("contig-count"),
    }


def reference_tables(study: Study):
    for name, load in (
        ("sequence_report", _roles),
        ("agp", _agp),
        ("assembly_stats", _ncbi_stats),
    ):
        if name in study.files:
            study.progress(name, 0)
            load(study)
