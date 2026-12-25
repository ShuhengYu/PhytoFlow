"""Desktop-only independent accounting and T1 projection. No upload handle enters a payload."""
from __future__ import annotations

from collections import Counter
import io
from pathlib import Path
import re
import tempfile
from types import SimpleNamespace

from . import pan_prep as prep
from .pan_prep_io import (AUDIT, MiB, audit_record, canonical, database, digest, number, require,
                          rows, tsv_line, unique_json)
from .sequences import codon_reason
from .tools import need

LIMIT = 24 * MiB
TYPES = {"copies": "GeneCount.tsv", "presence": "PAV.tsv"}
SCOPES = ("strict", "eligible_only")


def _fasta(path):
    with path.open(encoding="ascii") as f:
        while header := f.readline(100):
            seq = f.readline(300005).rstrip("\n")
            need(header.startswith(">") and header.endswith("\n") and seq, "Truncated FASTA")
            yield header[1:].rstrip("\n"), seq


def _verify_inputs(db, out, summary, settings, check):
    codes, totals = summary["columns"], summary["materials"]
    materials = settings["materials"]
    need([m["code"] for m in materials] == codes and set(totals) == set(codes), "Different material set")
    for expected, actual in zip(materials, rows(out/"materials.tsv", prep.MATERIAL_COLUMNS), strict=True):
        need(all(actual[k] == str(v) for k, v in expected.items()), "Material mismatch")
        for prefix in ("fasta", "gff3"):
            need(actual[prefix+"_sha256"] == settings["inputs"][expected[prefix+"_name"]], "Input fingerprint")
        need(all(str(totals[actual["code"]][k]) == actual[k] for k in prep.MATERIAL_COLUMNS[11:]),
             "Mismatched material summary")
    db.executescript("""
        CREATE TABLE chosen(pid TEXT PRIMARY KEY, code TEXT, gene TEXT, tx TEXT, UNIQUE(code,gene));
        CREATE TABLE audit(code TEXT, number INTEGER, PRIMARY KEY(code,number));
    """)
    audit_counts = Counter()
    for i, item in enumerate(rows(out/"isoform_audit.tsv", AUDIT)):
        if i % 4096 == 0:
            check()
        audit_record(item)
        code = item["code"]
        need(code in totals, "Audit code")
        db.execute("INSERT INTO audit VALUES(?,?)", (code, number(item["record_no"], 1)))
        audit_counts[code, "candidates"] += 1
        audit_counts[code, "eligible" if item["status"] != "excluded" else "excluded"] += 1
        if item["selected"] == "1":
            db.execute("INSERT INTO chosen VALUES(?,?,?,?)",
                       (item["protein_id"], code, item["gene_id"], item["transcript_id"]))
            audit_counts[code, "selected"] += 1
    for item in rows(out/"cell_audit.tsv", prep.EXCEPT_COLUMNS):
        code = item["code"]
        need(code in totals and item["group_id"] == "*" and item["reason"] == "unresolved_model"
             and db.execute("SELECT 1 FROM audit WHERE code=? AND number=?", (code, item["record_no"])).fetchone(),
             "Unknown cell exception")
        audit_counts[code, "unresolved"] += 1
    for code, data in totals.items():
        for name in ("candidates", "eligible", "excluded", "selected", "unresolved"):
            need(audit_counts[code, name] == data[name], "Audit summary mismatch")
    seqs = [_fasta(out/p) for p in ("representatives.faa", "representatives.cds.fa", "original_cds.fa")]
    seen = Counter()
    for item, aa, dna, raw in zip(rows(out/"id_map.tsv", prep.ID_COLUMNS), *seqs, strict=True):
        code = item["code"]
        i = codes.index(code)
        seen[code] += 1
        pid, tool = item["protein_id"], item["tool_id"]
        need(pid == item["global_gene_id"] == aa[0] == dna[0] == raw[0] == f"G{i+1:03d}_{seen[code]:06d}"
             and tool == (pid if settings["cluster_engine"] == "mmseqs2" else f"P{i:03d}_{seen[code]:06d}")
             and all(item[k] == materials[i][k] for k in ("accession", "assembly_id", "annotation_id"))
             and db.execute("SELECT 1 FROM chosen WHERE pid=? AND code=? AND gene=? AND tx=?",
                            (pid, code, item["gene_id"], item["transcript_id"])).fetchone()
             and item["protein_sha256"] == digest(aa[1].encode()) and item["cds_sha256"] == digest(dna[1].encode())
             and re.fullmatch("[ACGT]+", dna[1]) and codon_reason(dna[1], aa[1]) == "eligible"
             and raw[1] in {dna[1], *(dna[1]+stop for stop in ("TGA", "TAA", "TAG"))},
             "Representative ID or translation mismatch")
        db.execute("INSERT INTO member VALUES(?,?,?,NULL,NULL)", (pid, code, tool))
    need(all(seen[c] == totals[c]["selected"] for c in codes), "Missing selected member")


def _compare_members(db, out):
    stream = db.execute("SELECT code,pid,tool,state,grp FROM member ORDER BY pid")
    expected_map = iter(rows(out/"pan_map.tsv", ["gene_id", "group_id"]))
    for row, item in zip(stream, rows(out/"assignments.tsv", prep.ASSIGN_COLUMNS), strict=True):
        need(list(row) == list(item.values()), "Assignment table changed / 成员表不一致")
        if row["state"] == "assigned":
            need(next(expected_map, None) == dict(gene_id=row["pid"], group_id=row["grp"]), "pan_map mismatch")
    need(next(expected_map, None) is None, "Excess pan_map entry")


def _matrix_rows(db, out, summary):
    codes, totals = summary["columns"], summary["materials"]
    fields = ["group_id", *codes]
    streams = [rows(out/f, fields) for f in ("observed_counts.tsv", "GeneCount.tsv", "PAV.tsv")]
    for (gid, counts), obs, copies, pav in zip(prep.grouped(db, codes), *streams, strict=True):
        expected = prep.cells(totals, codes, counts)
        need(all(r["group_id"] == gid for r in (obs, copies, pav)) and [number(obs[c]) for c in codes] == counts
             and [copies[c] for c in codes] == expected[0] and [pav[c] for c in codes] == expected[1],
             "Observed or strict matrix mismatch / 观测数或严格矩阵核对失败")
        yield gid, counts, expected


def _input(matrix_type, primary):
    return dict(analysis="pan", primary=primary, matrix_type=matrix_type, exclude="", subset="", soft=0.95)


def _line_bytes(line):
    return len(canonical(line))-2


def verify(out, settings, scratch, check=lambda: None):
    summary = unique_json((out/"summary.json").read_bytes())
    engine, codes = settings["cluster_engine"], summary["columns"]
    need(engine == summary["cluster_engine"] and prep.METHODS[engine] == summary["group_method"]
         and settings["selector"] == summary["selector"], "Unknown clustering provenance")
    with tempfile.TemporaryDirectory(dir=scratch) as tmp, database(Path(tmp)/"verify.sqlite") as db:
        prep._member_index(db)
        _verify_inputs(db, out, summary, settings, check)
        if engine == "orthofinder":
            prep._orthogroups(db, out/"raw", codes, check)
        else:
            prep._mmseqs(db, out/"raw"/"clusters_cluster.tsv", check)
        totals = {c: dict(selected=summary["materials"][c]["selected"]) for c in codes}
        prep._reconcile(db, totals)
        need(all(all(v == summary["materials"][c][k] for k, v in t.items()) for c, t in totals.items()),
             "Per-material counts mismatch")
        _compare_members(db, out)
        header = tsv_line(["group_id", *codes])
        sizes = {(s, k): len(canonical(_input(k, header))) for s in SCOPES for k in TYPES}
        n = 0
        complete = Counter(copies=0, presence=0)
        for n, (gid, counts, strict) in enumerate(_matrix_rows(db, out, summary), 1):
            if n % 1024 == 0:
                check()
            for i, kind in enumerate(TYPES):
                complete[kind] += "NA" not in strict[i]
                sizes["strict", kind] += _line_bytes(tsv_line([gid, *strict[i]]))
                limited = counts if kind == "copies" else [int(x > 0) for x in counts]
                sizes["eligible_only", kind] += _line_bytes(tsv_line([gid, *limited]))
        need(n == summary["groups"] > 0 and dict(complete) == summary["strict_complete"], "Matrix summary mismatch")
    handoff = {}
    for scope in SCOPES:
        handoff[scope] = {}
        for kind in TYPES:
            ready = (n <= 150000 and len(codes) <= 200 and n * (len(codes)+1) <= 6000000 and
                     sizes[scope, kind] <= LIMIT)
            handoff[scope][kind] = dict(ready=ready, records=n, bytes=sizes[scope, kind],
                                        reason="" if ready else "T1 size limit / 超出 T1 容量，请缩小范围后重验")
    return summary, handoff


def _eligible(out, summary, kind, scratch):
    """Recount only assigned IDs. Never fill NA using the strict matrix."""
    codes = summary["columns"]
    with tempfile.TemporaryDirectory(dir=scratch) as tmp, database(Path(tmp)/"eligible.sqlite") as db:
        prep._member_index(db)
        for row in rows(out/"assignments.tsv", prep.ASSIGN_COLUMNS):
            state, group = row["status"], row["orthogroup"]
            need(state in {"assigned", "unassigned"} and (state == "unassigned") == (group == "NA")
                 and row["code"] in codes, "Unknown assignment")
            db.execute("INSERT INTO member VALUES(?,?,?,?,?)",
                       (row["protein_id"], row["code"], row["tool_id"], group, state))
            if state == "assigned":
                db.execute("INSERT OR IGNORE INTO groups VALUES(?)", (group,))
        prep._reconcile(db, {c: dict(selected=summary["materials"][c]["selected"]) for c in codes})
        yield tsv_line(["group_id", *codes])
        for gid, counts, _ in _matrix_rows(db, out, summary):
            values = counts if kind == "copies" else [int(x > 0) for x in counts]
            yield tsv_line([gid, *values])


def payload(out, key, manifest, kind, scope, acknowledge, handoff, scratch):
    from phytoflow.research.genomes import _copy_table, _occupancy

    require(scope in SCOPES and kind in TYPES and handoff[scope][kind]["ready"], "not_ready",
            "T1 handoff unavailable / 暂不可交接")
    require(scope == "strict" or acknowledge is True, "acknowledgement",
            "Confirm denominator exclusions first / 请先确认仅统计合格且入组的代表")
    summary = unique_json((out/"summary.json").read_bytes())
    target = io.StringIO()
    size = len(canonical(_input(kind, "")))
    with (out/TYPES[kind]).open(encoding="utf-8", newline="") as strict:
        for line in strict if scope == "strict" else _eligible(out, summary, kind, scratch):
            size += _line_bytes(line)
            need(size <= LIMIT and line.endswith("\n") and "\r" not in line, "T1 payload too large or invalid LF")
            target.write(line)
    primary = target.getvalue()
    inputs = _input(kind, primary)
    need(len(canonical(inputs)) == size == handoff[scope][kind]["bytes"], "Request size mismatch")
    samples, inner, _, matrix = _copy_table(SimpleNamespace(**inputs, public_case=""), set())
    need(samples == summary["columns"] and len(matrix) == summary["groups"], "T1 round-trip mismatch")
    classes = Counter(_occupancy(sum(bool(v) for v in values), values.count(None), len(inner), inputs["soft"])
                      for _, values in matrix)
    materials = summary["materials"]
    provenance = dict(job_key=key, manifest_sha256=manifest, matrix_sha256=digest(primary.encode()),
                      cluster_engine=summary["cluster_engine"], group_method=summary["group_method"],
                      selector=summary["selector"], scope=scope, matrix_type=kind, columns=samples,
                      excluded_counts={c: d["excluded"] for c, d in materials.items()}, denominators=materials,
                      occupancy=dict(classes))
    warnings = ["Annotation representatives only. Zero does not establish biological absence. / "
                "仅统计注释代表，0 不能证明生物学缺失。"]
    if scope == "eligible_only":
        warnings.append("Exploratory subset of eligible assigned representatives / 探索性，仅统计合格且入组的代表")
    if classes["uncertain"] == len(matrix):
        warnings.append("No complete rows for additional analyses / 无完整行，仅可查看基础分类")
    if len(samples) < 4:
        warnings.append("Heaps needs four ingroup materials / Heaps 至少需四份内群材料")
    return dict(inputs=inputs, provenance=provenance, warnings=warnings)
