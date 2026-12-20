"""Parse existing QC output. No aligner, database search, or external process is run."""

from __future__ import annotations

import json
import re

from .completeness import DATE, HEADER, parse_full, write_marker_tables
from .model import LIMITS, Study, finite, identifier, open_binary, require

SCORES = ("C", "S", "D", "F", "M")
LABELS = ("complete", "singlecopy", "duplicated", "fragmented", "missing")
DECIMAL = r"(\d{1,3}(?:\.\d+)?)"
BUSCO_TEXT = re.compile(
    rf"C:\s*{DECIMAL}%\s*\[\s*S:\s*{DECIMAL}%\s*,\s*D:\s*{DECIMAL}%\s*\]"
    rf"\s*,\s*F:\s*{DECIMAL}%\s*,\s*M:\s*{DECIMAL}%\s*,\s*n:\s*(\d+)",
    re.IGNORECASE,
)
QUAST = {
    "# contigs",
    "# contigs (>= 0 bp)",
    "Largest contig",
    "Total length",
    "Total length (>= 0 bp)",
    "GC (%)",
    "N50",
    "NG50",
    "N90",
    "L50",
    "LG50",
    "L90",
    "auN",
    "auNG",
    "# N's per 100 kbp",
    "Genome fraction (%)",
    "Duplication ratio",
    "# misassemblies",
    "# mismatches per 100 kbp",
    "# indels per 100 kbp",
    "Reference length",
    "NA50",
    "NGA50",
    "NG90",
    "LG90",
}


def _number(value):
    require(type(value) in (str, int, float), "Invalid score / 分数无效")
    return finite(str(value).strip().removesuffix("%"), 100)


def _from_json(raw):
    obj = json.loads(raw)
    require(
        isinstance(obj, dict) and isinstance(obj.get("results"), dict),
        "Expected BUSCO results JSON / 需要 BUSCO short_summary JSON",
    )
    result = {
        re.sub(r"[^a-z0-9]", "", key.lower()): v for key, v in obj["results"].items()
    }
    params = obj.get("parameters", {})
    line = obj.get("lineage_dataset", {})
    require(
        isinstance(params, dict) and isinstance(line, dict),
        "Invalid BUSCO metadata / BUSCO 元数据无效",
    )
    markers = [
        result[key]
        for key in (
            "nmarkers",
            "nbusco",
            "numberofbuscos",
            "totalbuscogroupssearched",
            "ntotalbuscogroupssearched",
        )
        if key in result
    ]
    markers.extend(
        meta["number_of_buscos"]
        for meta in (line, params)
        if "number_of_buscos" in meta
    )
    require(
        markers and all(str(n) == str(markers[0]) for n in markers),
        "Missing or inconsistent BUSCO n / 缺少 BUSCO 标记数或数据集的标记数不一致",
    )
    n = markers[0]
    lineage = (
        line.get("name") or params.get("lineage_dataset") or params.get("lineage") or ""
    )
    mode = params.get("mode", "")
    require(
        isinstance(lineage, str) and isinstance(mode, str),
        "Invalid lineage / 谱系名称无效",
    )
    scores = []
    for key in LABELS:
        options = [key + "percentage", key + "percent", key + "buscospercentage"]
        if key == "duplicated":
            options.extend(("multicopypercentage", "multicopypercent"))
        value = next((result[k] for k in options if k in result), None)
        require(value is not None, f"Missing BUSCO % / 缺少百分比 {key}")
        scores.append(_number(value))
    return scores, n, re.split(r"[\\/]", lineage.rstrip("/\\"))[-1], mode


def busco(raw, scope):
    if raw.lstrip().startswith("{"):
        values, n, lineage, mode = _from_json(raw)
    else:
        hits = BUSCO_TEXT.findall(raw)
        require(
            len(hits) == 1,
            "Expected one BUSCO summary / 每份文件需要一组 C、S、D、F、M、n",
        )
        values, n = list(map(_number, hits[0][:5])), hits[0][5]
        match = re.search(
            r"lineage dataset(?:\s+is)?\s*:?\s+([^\s(]+)", raw, re.IGNORECASE
        )
        lineage = re.split(r"[\\/]", match[1].rstrip("/\\"))[-1] if match else ""
        match = re.search(r"BUSCO was run in mode:\s*([^\s]+)", raw, re.IGNORECASE)
        mode = match[1] if match else ""
    require(
        re.fullmatch(r"[1-9]\d{0,9}", str(n)) and len(lineage) < 180 and len(mode) < 80,
        "BUSCO n or lineage invalid / 请核对 BUSCO 的 n 和谱系",
    )
    complete, single, dup, frag, missing = values
    require(
        abs(complete - single - dup) <= 0.21
        and abs(complete + frag + missing - 100) <= 0.21,
        "Contradictory BUSCO percentages / BUSCO 百分比矛盾",
    )
    require(
        not (
            (scope == "genes" and "genome" in mode.lower())
            or (
                scope == "genome"
                and ("protein" in mode.lower() or "transcript" in mode.lower())
            )
        ),
        "Wrong BUSCO slot / 组装和注释 BUSCO 报告位置不符",
    )
    return {
        "scope": scope,
        "lineage": identifier(lineage) if lineage else "",
        "mode": identifier(mode) if mode else "",
        "n": int(n),
        **dict(zip(SCORES, values)),
    }


def quast(study):
    names = None
    results = []
    seen = set()
    for line, text in study.lines("quast"):
        row = [s.strip() for s in text.split("\t")]
        key = row[0]
        if names is None:
            names = [identifier(x) for x in row[1:]]
            require(
                key == "Assembly"
                and 1 <= len(names) <= 100
                and len(set(names)) == len(names),
                "Use QUAST report.tsv / 需要标准 QUAST 表，首列为 Assembly",
            )
            continue
        if key not in QUAST and not re.fullmatch(
            r"(?:# contigs|Total length) \(>= [0-9]{1,12} bp\)", key
        ):
            continue
        require(
            len(row) == len(names) + 1 and key not in seen,
            f"QUAST · {line} · Invalid row / 列数不符或指标重复",
        )
        seen.add(key)
        for name, value in zip(names, row[1:]):
            if value not in ("-", "NA", "", "None"):
                results.append(
                    [name, key, finite(value, 100 if key.endswith("(%)") else 1e12)]
                )
    require(results, "No QUAST metrics / 没有可读取的 QUAST 指标")
    require(
        len(results) <= 4000, "Too many QUAST measurements / QUAST 指标超过 4000 项"
    )
    study.table("quast", "assembly metric value", results)
    return results


def merqury(study):
    rows = []
    for line, text in study.lines("merqury"):
        if text.startswith("#"):
            continue
        parts = text.split()
        if len(parts) == 5 and parts[3].lower() == "qv":
            continue
        require(
            len(parts) == 5
            and parts[1].isdigit()
            and parts[2].isdigit()
            and 0 <= int(parts[1]) <= int(parts[2])
            and int(parts[2]) > 0,
            f"Merqury · {line} · Expected five columns / 需要 5 列 .qv",
        )
        err = finite(parts[4], 1)
        score = (
            None
            if err == 0 and parts[3].lower() in ("inf", "+inf", "infinity")
            else finite(parts[3])
        )
        rows.append([identifier(parts[0]), int(parts[1]), int(parts[2]), score, err])
        require(len(rows) <= 100000, "Too many QV records / QV 行数过多")
    require(rows, "Empty .qv / 缺少 QV 数据")
    study.table("merqury", "assembly assembly_only total QV error_rate", rows)
    return rows[:30]


def lai(study):
    summary = None

    def records():
        nonlocal summary
        for line, text in study.lines("lai"):
            if text.startswith("#"):
                continue
            row = text.split()
            if (
                len(row) > 1
                and row[0].lower() in ("chr", "chromosome")
                and not row[1].isdigit()
            ):
                continue
            require(
                len(row) == 7
                and row[1].isdigit()
                and row[2].isdigit()
                and 1 <= int(row[1]) <= int(row[2]),
                f"LAI · {line} · Expected seven columns / 需要 7 列 .LAI",
            )
            values = [
                None
                if v.lower() in ("-", "na", "nan", ".")
                else finite(v.rstrip("%"), 100 if i < 2 else 1e6)
                for i, v in enumerate(row[3:])
            ]
            result = [identifier(row[0]), int(row[1]), int(row[2]), *values]
            if row[0].lower() == "whole_genome":
                require(summary is None, "Duplicate genome LAI / 全基因组 LAI 重复")
                summary = result
            yield result

    study.table(
        "lai", "region start_1 end_1 intact_pct total_pct raw_LAI LAI", records()
    )
    require(
        summary is not None and (summary[-1] is not None or summary[-2] is not None),
        "Missing whole_genome LAI / 缺少全基因组 LAI 行",
    )
    if study.seqs and summary[2] != sum(s.length for s in study.seqs.values()):
        study.issue("lai_length_mismatch")
    return summary


def _summary_details(text, summary):
    date = ""
    counts = {}
    stop_count = stop_pct = None
    if text.lstrip().startswith("{"):
        obj = json.loads(text)
        meta = obj.get("lineage_dataset", {})
        stamp = meta.get("creation_date")
        if isinstance(stamp, str) and re.fullmatch(r"\d{4}-\d{2}-\d{2}", stamp):
            date = stamp
        results = obj["results"]
        for k, field in zip(
            SCORES,
            (
                "Complete BUSCOs",
                "Single copy BUSCOs",
                "Multi copy BUSCOs",
                "Fragmented BUSCOs",
                "Missing BUSCOs",
            ),
        ):
            if field in results:
                counts[k] = results[field]
        stop_count = results.get("internal_stop_codon_count")
        stop_pct = results.get("internal_stop_codon_percent")
    else:
        if match := DATE.search(text):
            date = match[1]
        for n, key in re.findall(
            r"(?m)^\s*(\d+)[ \t]+[^\n]+BUSCOs[ \t]+\(([CSDFM])\)", text
        ):
            require(key not in counts, "Repeated BUSCO counts / BUSCO 计数重复")
            counts[key] = int(n)
        if match := re.search(r"of which (\d+) contain internal stop codons", text):
            stop_count = int(match[1])
        if match := re.search(r"n:\s*\d+,\s*E:\s*" + DECIMAL + "%", text):
            stop_pct = match[1]
    n = summary["n"]
    for k, v in counts.items():
        require(
            str(v).isdigit()
            and 0 <= int(v) <= n
            and abs(100 * int(v) / n - summary[k]) <= 0.11,
            "Conflicting BUSCO counts and percentages / BUSCO 计数与百分比不一致",
        )
        counts[k] = int(v)
    if len(counts) == 5:
        require(
            counts["C"] == counts["S"] + counts["D"]
            and counts["C"] + counts["F"] + counts["M"] == n,
            "Inconsistent BUSCO n / BUSCO 标记数不一致",
        )
    if stop_pct is not None:
        stop_pct = _number(stop_pct)
    if stop_count is not None:
        require(
            str(stop_count).isdigit() and 0 <= int(stop_count) <= counts.get("C", n),
            "Invalid BUSCO internal stops / 终止密码子统计异常",
        )
        stop_count = int(stop_count)
        if counts.get("C") and stop_pct is not None:
            require(
                abs(100 * stop_count / counts["C"] - stop_pct) <= 0.11,
                "Conflicting BUSCO stop percentage / 内部终止密码子比例不符",
            )
    return date, counts, stop_count, stop_pct


def _read_busco(study, role):
    with open_binary(study.files[role]) as f:
        raw = f.read(LIMITS[role] + 1)
    require(
        len(raw) <= LIMITS[role] and b"\0" not in raw,
        "BUSCO file too large or invalid / BUSCO 文件超限或无效",
    )
    return raw.decode("utf-8-sig")


def read_evidence(study: Study):
    bundles, completeness = {}, []
    panels, dates = {}, {}
    comparable = False
    for scope in ("genome", "genes"):
        role = "busco_" + scope
        full = role + "_table"
        row = None
        counts = {}
        if role in study.files:
            text = _read_busco(study, role)
            require(
                not HEADER.search(text),
                "Choose the BUSCO full table field / full_table.tsv 请放入 BUSCO 全表入口",
            )
            row = busco(text, scope)
            date, counts, stops, stop_pct = _summary_details(text, row)
            dates[scope] = date
            if stops is not None or stop_pct is not None:
                bundles.setdefault("busco_stops", []).append(
                    [scope, stops, counts.get("C"), stop_pct]
                )
                if stops or stop_pct:
                    study.issue("busco_internal_stops", detail=scope)
        if full in study.files:
            panel = parse_full(study, _read_busco(study, full), scope)
            panels[scope] = panel
            if row:
                require(
                    row["lineage"] == panel.summary["lineage"]
                    and row["n"] == panel.summary["n"]
                    and (not date or not panel.date or date == panel.date)
                    and "transcript" not in row["mode"].lower()
                    and all(abs(row[k] - panel.summary[k]) <= 0.11 for k in SCORES)
                    and all(panel.counts[k] == v for k, v in counts.items()),
                    "BUSCO summary and full table disagree / BUSCO 摘要与全表不一致，请使用同一任务的输出",
                )
            else:
                row = panel.summary
            dates[scope] = panel.date or dates.get(scope, "")
        if row:
            completeness.append(row)
    if "busco_stops" in bundles:
        study.table(
            "busco_stops",
            "scope internal_stops complete percent_of_complete",
            bundles["busco_stops"],
        )
    if completeness:
        study.table(
            "busco",
            "scope lineage mode n complete_pct single_pct duplicated_pct fragmented_pct missing_pct",
            (row.values() for row in completeness),
        )
        bundles["busco"] = completeness
        if len(completeness) == 2:
            a, b = completeness
            comparable = bool(
                a["lineage"]
                and a["lineage"] == b["lineage"]
                and a["n"] == b["n"]
                and len(set(filter(None, dates.values()))) <= 1
                and (
                    len(panels) != 2
                    or panels["genome"].states.keys() == panels["genes"].states.keys()
                )
            )
            if comparable:
                delta = b["C"] - a["C"]
                if len(panels) == 2:
                    delta = (
                        100
                        * (panels["genes"].counts["C"] - panels["genome"].counts["C"])
                        / a["n"]
                    )
                bundles["gene_minus_genome_pp"] = round(delta, 4)
            else:
                study.issue("incomparable_busco")
        write_marker_tables(study, panels, bundles, comparable)
    for role, parse in (("quast", quast), ("merqury", merqury), ("lai", lai)):
        if role in study.files:
            bundles[role] = parse(study)
    if bundles:
        study.data["external"] = bundles
