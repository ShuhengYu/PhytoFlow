"""Already called repeat/centromere BED intervals and measured depth bedGraph."""

from __future__ import annotations

from collections import defaultdict

from .model import (
    MAX_FEATURES,
    Study,
    aggregate,
    finite,
    identifier,
    merge,
    ratio,
    require,
)

LEVELS = (1, 4, 10, 20)


def bed(study: Study, role):
    count = 0
    for line, text in study.lines(role):
        if text.startswith(("#", "track ", "browser ")):
            continue
        row = text.split("\t")
        require(
            len(row) >= (3 if role == "centromeres" else 4)
            and row[1].isdigit()
            and row[2].isdigit()
            and max(len(row[1]), len(row[2])) <= 13,
            f"{role} · {line} · Expected tab-separated BED / 需要制表符分隔的 BED 坐标",
        )
        name = identifier(row[0])
        seq = study.seqs.get(name)
        require(
            seq is not None, f"{role} · {line} · Unknown sequence / 找不到序列 {name}"
        )
        left, right = int(row[1]), int(row[2])
        require(
            0 <= left < right <= seq.length,
            f"{role} · {line} · Out of range / 坐标越界 {name}",
        )
        count += 1
        require(
            count
            <= (
                100_000
                if role == "centromeres"
                else 100_000_000
                if role == "depth"
                else MAX_FEATURES
            ),
            f"{role} · Too many intervals / 区间数过多",
        )
        yield line, seq, left, right, row[3] if len(row) > 3 else ""
    require(count, f"{role} · Empty track / 轨迹无数据")


def repeat_track(study: Study):
    groups = defaultdict(lambda: defaultdict(list))
    classes = set()
    for _, seq, start, end, label in bed(study, "repeats"):
        key = identifier(label.strip())
        require(key != "ALL (union)", "Reserved repeat class / 重复类型名与汇总行冲突")
        classes.add(key)
        require(
            len(classes) <= 2000,
            "Use repeat classes in column 4 / 第 4 列请提供重复序列类别，最多 2000 种",
        )
        groups[seq.name][key].append((start, end))
    study.table(
        "repeat_intervals",
        "sequence start_1 end_1 length_bp class",
        (
            (name, a + 1, b, b - a, kind)
            for name, by_class in groups.items()
            for kind, items in by_class.items()
            for a, b in items
        ),
    )
    sums = defaultdict(lambda: [0, 0])
    total = sum(s.length for s in study.seqs.values())
    count = bases = 0
    for name, by_class in groups.items():
        intervals = []
        for k, values in by_class.items():
            sums[k][0] += len(values)
            sums[k][1] += sum(e - s for s, e in merge(values))
            intervals.extend(values)
        count += len(intervals)
        bases += aggregate(study.seqs[name], intervals, study, "repeats")
    rows = [
        [key, *values, ratio(values[1], total)]
        for key, values in sorted(sums.items(), key=lambda kv: (-kv[1][1], kv[0]))
    ]
    study.table(
        "repeat_classes",
        "class intervals union_bp genome_pct",
        [["ALL (union)", count, bases, ratio(bases, total)], *rows],
    )
    study.data["repeats"] = {
        "intervals": count,
        "bp": bases,
        "pct": ratio(bases, total),
        "classes": len(rows),
        "top": rows[:20],
    }
    # Keep the assembly denominator and the scope selected by sequence roles separate.
    # No intervals in a group does not establish biological absence.
    if "sequence_roles" in study.data:
        by_role = defaultdict(lambda: [0, 0, 0, 0])
        for seq in study.seqs.values():
            stats = by_role[seq.role_group]
            stats[0] += 1
            stats[1] += int(seq.name in groups)
            stats[2] += seq.length
            stats[3] += seq.repeats
        role_rows = [
            [k, *v, ratio(v[3], v[2]) if v[1] else None]
            for k, v in sorted(by_role.items())
        ]
        study.table(
            "repeat_groups",
            "group records with_intervals span_bp union_bp group_pct",
            role_rows,
        )


def centromeres(study):
    def intervals():
        for _, seq, start, end, _ in bed(study, "centromeres"):
            seq.centromeres.append((start, end))
            yield seq.name, start + 1, end, end - start

    study.table(
        "candidate_centromeres", "sequence start_1 end_1 length_bp", intervals()
    )
    study.data["centromeres"] = {
        "intervals": study.tables["candidate_centromeres"]["rows"],
        "sequences": sum(bool(s.centromeres) for s in study.seqs.values()),
    }


def depth_track(study: Study):
    """Handle sparse bedGraph. Missing intervals are unobserved, never implicit zeroes."""
    stops = {}
    for line, seq, start, end, value in bed(study, "depth"):
        require(
            start >= stops.get(seq.name, 0),
            f"depth · {line} · Sort and remove overlaps / 同一序列的深度区间须升序、不重叠",
        )
        stops[seq.name] = end
        depth = finite(value, 1e8)
        for i, threshold in enumerate(LEVELS):
            if depth >= threshold:
                seq.depth_counts[i] += end - start
        for w, size in study.overlaps(seq, start, end):
            w.covered += size
            w.depth_sum += size * depth
            if depth >= 1:
                w.positive += size

    def summary(seqs):
        span = sum(s.length for s in seqs)
        n = sum(w.covered for s in seqs for w in s.windows)
        total = sum(w.depth_sum for s in seqs for w in s.windows)
        return {
            "span_bp": span,
            "observed_bp": n,
            "observed_pct": ratio(n, span),
            "mean_x": round(total / n, 5) if n else None,
            **{
                f"ge{level}x_pct": ratio(sum(s.depth_counts[i] for s in seqs), n)
                for i, level in enumerate(LEVELS)
            },
        }

    stats = study.data["depth"] = summary(study.seqs.values())
    if stats["observed_bp"] < stats["span_bp"]:
        study.issue("sparse_depth")
    study.table(
        "depth",
        "sequence " + " ".join(stats),
        ([s.name, *summary([s]).values()] for s in study.seqs.values()),
    )


def add_tracks(study):
    for role, fn in [
        ("centromeres", centromeres),
        ("repeats", repeat_track),
        ("depth", depth_track),
    ]:
        if role in study.files:
            study.progress(role, 0)
            fn(study)
