"""Disk-backed GFF3 graph and deterministic complete nuclear CDS selection."""
from __future__ import annotations

from collections import Counter
import math
import re
from urllib.parse import unquote

if __package__:
    from .locus_io import clean
    from .pan_prep_io import GiB, Issue, checked_lines, require, number
    from .sequences import CODONS
    from .tools import need
else:
    from locus_io import clean
    from pan_prep_io import GiB, Issue, checked_lines, require, number
    from sequences import CODONS
    from tools import need

PARTS = "CDS stop_codon exon".split()
STOPS = {"TAA", "TAG", "TGA"}
NONCODING = {"lncrna", "ncrna", "mirna", "trna", "rrna", "snrna", "snorna", "pseudogenic_transcript",
             "ncRNA_gene".casefold(), "pseudogene", "noncoding", "non_coding", "noncoding_rna",
             "transposable_element_gene", "processed_pseudogene", "antisense_rna", "pseudogenic_trna"}


def decoded(text):
    need(not re.search("%(?![A-Fa-f0-9]{2})", text), "Malformed percent encoding")
    value = clean(unquote(text, errors="strict"))
    need(not re.search(r"%[0-9a-fA-F]{2}", value) and not re.search(r"[\x80-\x9f\u2028\u2029]", value),
         "Ambiguous encoded identifier / 标识转义不明确")
    return value


def attributes(text):
    tags = {}
    if text != ".":
        for item in text.rstrip(";").split(";"):
            key, sep, value = item.partition("=")
            need(sep and key and key not in tags and value, "Malformed or duplicate GFF3 attribute")
            tags[key] = value
    need("," not in tags.get("ID", ""), "Multiple IDs")
    name = decoded(tags["ID"]) if "ID" in tags else ""
    # Split raw syntax first. A percent-encoded comma is part of a single identifier.
    parents = sorted(decoded(item) for item in tags["Parent"].split(",")) if "Parent" in tags else []
    need(len(parents) == len(set(parents)) and len(parents) <= 1024, "Repeated or excessive parent list")
    return name, parents, tags


def classify(kind, tags):
    k = kind.casefold()
    label = "other"
    if k in {"gene", "pseudogene"} or k.endswith("_gene"):
        label = "gene"
    elif k in {"mrna", "transcript"} or k.endswith(("rna", "_transcript")):
        label = "tx"
    elif kind in PARTS:
        label = "part"
    known = k in {"gene", "protein_coding_gene", "mrna", "transcript"} or kind in PARTS
    values = {tags.get(x, "").casefold() for x in ("gene_biotype", "transcript_biotype", "biotype", "gene_type")}
    reason = ""
    if (k in NONCODING or values & NONCODING or tags.get("pseudo", "").casefold() in {"1", "true"}
            or tags.get("pseudogene") or tags.get("transl_table", "1") != "1"
            or tags.get("genome", "").casefold() in {"chloroplast", "mitochondrion", "plastid"}):
        reason = "out_of_scope"
    elif tags.get("partial", "").casefold() in {"true", "1"} or "start_range" in tags or "end_range" in tags:
        reason = "partial_model"
    elif "transl_except" in tags or "exception" in tags:
        reason = "unsupported_translation"
    elif not known:
        reason = "unknown_type"
    return label, reason


def scan(path, genome, db, check=lambda: None, *, annotation=False):
    """No translation here. Bound the longest potential CDS per gene, including shared parts."""
    stats, regions, names = {}, {}, set()
    db.executescript("""
        CREATE TABLE feature(line INTEGER PRIMARY KEY, name TEXT, level TEXT, kind TEXT, seqid TEXT,
            a INTEGER, b INTEGER, strand TEXT, phase TEXT, reason TEXT, issue TEXT);
        CREATE TABLE link(child INTEGER, parent TEXT, PRIMARY KEY(child,parent)) WITHOUT ROWID;
        CREATE INDEX by_name ON feature(name);
        CREATE INDEX by_parent ON link(parent);
    """)
    count = conflicts = 0
    embedded = False
    for i, line in enumerate(checked_lines(path, 2 * GiB, stats, check), 1):
        if embedded:
            continue
        if line == "##FASTA":
            embedded = True
            continue
        if not line or line.startswith("#"):
            if line.startswith("##sequence-region"):
                fields = line.split()
                require(len(fields) == 4 and fields[0] == "##sequence-region", "region",
                        "Malformed sequence-region / 序列范围声明错误", role="annotation", row=i)
                key = decoded(fields[1])
                require(key not in regions and key in genome.sequences and number(fields[2], 1) == 1
                        and number(fields[3], 1) == genome.sequences[key]["length"], "version_conflict",
                        "Sequence region conflicts with FASTA / 注释与组装长度冲突", role="annotation", row=i)
                regions[key] = genome.sequences[key]["length"]
            elif line.startswith("##gff-version"):
                require(line.split() == ["##gff-version", "3"], "gff_version",
                        "Expected GFF3 / 须用 GFF3", role="annotation", row=i)
            continue
        try:
            cols = line.split("\t")
            need(len(cols) == 9 and all(cols), "Expected nine GFF3 fields")
            seqid, source, kind, a, b, score, strand, phase, attr = cols
            seqid = decoded(seqid)
            a, b = number(a, 1), number(b, 1)
            need(a <= b and strand in ("+", "-", ".", "?") and
                 (score == "." or math.isfinite(float(score))), "Invalid GFF3 coordinate")
            need(phase in (".", "0", "1", "2") or kind == "CDS", "Invalid feature phase")
            name, parents, tags = attributes(attr)
            level, reason = classify(kind, tags)
        except ValueError as exc:
            raise Issue("gff3", "Invalid GFF3 fields or escapes / 核对 GFF3 九列与转义",
                        role="annotation", row=i) from exc
        issue = ("missing_seqid" if seqid not in genome.sequences else
                 "out_of_bounds" if b > genome.sequences[seqid]["length"] else "")
        require(not annotation or not issue, issue, "Annotation outside FASTA / 注释坐标越界", role="annotation", row=i)
        if issue:
            conflicts += 1
        else:
            names.add(seqid)
        if name:
            previous = db.execute("SELECT * FROM feature WHERE name=? LIMIT 1", (name,)).fetchone()
            if previous:
                old = [x[0] for x in db.execute("SELECT parent FROM link WHERE child=? ORDER BY parent",
                                               (previous["line"],))]
                require(kind == previous["kind"] == "CDS" and parents and old == parents and
                        seqid == previous["seqid"] and strand == previous["strand"] and
                        reason == previous["reason"], "conflicting_id",
                        "Conflicting feature ID / 特征 ID 冲突", role="annotation", row=i)
        db.execute("INSERT INTO feature VALUES(?,?,?,?,?,?,?,?,?,?,?)",
                   (i, name, level, kind, seqid, a, b, strand, phase, reason, issue))
        db.executemany("INSERT INTO link VALUES(?,?)", ((i, p) for p in parents))
        count += 1
    require(count and names, "empty_gff3", "No features matching FASTA / 缺少与组装匹配的特征", role="annotation")
    db.executescript("""
        CREATE INDEX by_level ON feature(level,name);
        CREATE TEMP TABLE edge AS SELECT DISTINCT name AS src,parent AS dst
            FROM feature JOIN link ON line=child WHERE name!='';
        CREATE INDEX on_src ON edge(src);
    """)
    depth = 0
    while db.execute("SELECT 1 FROM edge LIMIT 1").fetchone():
        depth += 1
        require(depth <= 128, "parent_depth", "Excessive hierarchy / 归属层级过深，请离线复核", role="annotation")
        check()
        n = db.execute("DELETE FROM edge WHERE dst NOT IN (SELECT src FROM edge)").rowcount
        require(n, "parent_cycle", "Cycle in ID/Parent graph / ID 归属关系成环", role="annotation")
    db.execute("DROP TABLE edge")
    if annotation:
        bad = db.execute("SELECT line FROM feature WHERE level='gene' AND name='' LIMIT 1").fetchone()
        require(not bad, "missing_gene_id", "Gene ID required / 缺少基因编号", role="annotation",
                row=bad[0] if bad else 0)
        stats.update(regions=regions, features=sorted(names), records=count)
        return stats
    # A feature of unknown type anchoring CDS is a failed candidate, never inferred as noncoding.
    db.execute("""UPDATE feature SET level='tx' WHERE level='other' AND name IN
        (SELECT parent FROM link JOIN feature ON child=line WHERE kind='CDS')""")
    db.executescript("""
        CREATE TEMP TABLE tx AS SELECT f.line AS line, COALESCE(min(g.line),0) AS gene,
          count(l.parent) AS parents FROM feature f LEFT JOIN link l ON f.line=l.child
          LEFT JOIN feature g ON g.name=l.parent AND g.level='gene' WHERE f.level='tx' GROUP BY f.line;
        CREATE INDEX tx_gene ON tx(gene);
        CREATE UNIQUE INDEX tx_line ON tx(line);
        CREATE TEMP TABLE sizes AS SELECT parent AS tid,sum(b-a+1) AS bp FROM link
          JOIN feature ON child=line WHERE kind='CDS' GROUP BY parent;
        CREATE UNIQUE INDEX sizes_tid ON sizes(tid);
    """)
    genes = db.execute("SELECT count(*) FROM feature WHERE level='gene'").fetchone()[0]
    candidates = db.execute("SELECT count(*) FROM tx").fetchone()[0]
    max_bytes = db.execute("""SELECT COALESCE(sum((longest+2)/3+32),0) FROM (
        SELECT tx.gene,max(COALESCE(sizes.bp,0)) AS longest FROM tx JOIN feature ON tx.line=feature.line
        LEFT JOIN sizes ON name=tid WHERE tx.gene>0 GROUP BY tx.gene)""").fetchone()[0]
    stats.update(genes=genes, candidates=candidates, protein_bytes=max_bytes + 32 * genes,
                 coordinate_conflicts=conflicts, records=count)
    return stats


def _parts(db, name):
    if not name:
        return []
    result = db.execute("""SELECT f.* FROM feature f JOIN link ON child=f.line
        WHERE parent=? AND level='part' ORDER BY line LIMIT 100002""", (name,)).fetchall()
    require(len(result) <= 100000, "model_too_large", "Too many features per model / 单模型片段过多，请离线复核")
    return result


def _positions(parts, reverse, last=3):
    coords = []
    for part in parts:
        a, b = part["a"], part["b"]
        coords.extend(range(min(a+last-1, b), a-1, -1) if reverse else range(max(a, b-last+1), b+1))
    return coords[-last:]


def _stop(cds, stops, exons, reverse, sequence, read):
    """Verify a genomic or spliced adjacency, never fetch a putative stop by extension."""
    if not stops:
        return ("", sequence[-3:]) if sequence[-3:] in STOPS else ("partial_model", "NA")
    if sum(p["b"] - p["a"] + 1 for p in stops) != 3:
        return "stop_unverified", "NA"
    last, positions = _positions(cds, reverse), _positions(stops, reverse)
    bases = "".join(read(p) for p in stops)
    if bases not in STOPS or len(set(positions)) != 3:
        return "stop_unverified", "NA"
    if last == positions and sequence.endswith(bases):
        return "", bases
    if sequence[-3:] in STOPS or set(last) & set(positions):
        return "stop_unverified", "NA"
    path = [last[-1], *positions]
    if exons:
        mapped, seen, cursor = {}, set(), 0
        for exon in exons:
            lo, hi = exon["a"], exon["b"]
            for pos in path:
                if lo <= pos <= hi:
                    if pos in seen:
                        return "stop_unverified", "NA"
                    mapped[pos] = cursor + (hi-pos if reverse else pos-lo)
                    seen.add(pos)
            cursor += hi-lo+1
        if set(path) != seen:
            return "stop_unverified", "NA"
        path = [mapped[p] for p in path]
    elif reverse:
        path = [-p for p in path]
    if any(b != a+1 for a, b in zip(path, path[1:])):
        return "stop_unverified", "NA"
    return "stop_separate", bases


def _line_ranges(numbers):
    result = []
    first = last = None
    for i in sorted(set(numbers)):
        if first is None:
            first = i
        elif i != last + 1:
            result.append(str(first) if first == last else f"{first}-{last}")
            first = i
        last = i
    if first is not None:
        result.append(str(first) if first == last else f"{first}-{last}")
    return ",".join(result)


def evaluate(genome, source, gene, tx, parts, nparents, code, record, write_part):
    base = tx or gene or parts[0]
    fields = [p for p in (gene, tx, *parts) if p]
    reasons = []
    if not gene or not gene["name"] or not tx or not tx["name"] or nparents != 1:
        reasons.append("invalid_parent" if tx or not gene else "no_transcript")
    reverse = base["strand"] == "-"
    if base["strand"] not in ("+", "-") or any(p["strand"] != base["strand"] for p in fields):
        reasons.append("mixed_strand")
    if any(p["seqid"] != base["seqid"] for p in fields):
        reasons.append("mixed_seqid")
    for p in fields:
        if p["issue"]:
            reasons.append(p["issue"])
        if p["reason"]:
            reasons.append(p["reason"])
    if gene and tx and (tx["a"] < gene["a"] or tx["b"] > gene["b"] or
                        any(p["a"] < tx["a"] or p["b"] > tx["b"] for p in parts)):
        reasons.append("outside_parent")
    parts = sorted(parts, key=lambda p: (-p["b"] if reverse else p["a"], p["line"]))
    cds, stops, exons = ([p for p in parts if p["kind"] == kind] for kind in PARTS)
    if not cds:
        reasons.append("no_cds")
    previous, length = None, 0
    for part in cds:
        if previous and (part["b"] >= previous["a"] if reverse else part["a"] <= previous["b"]):
            reasons.append("overlapping_cds")
        phase, expected = part["phase"], (-length) % 3
        if phase == ".":
            reasons.append("phase_missing")
        elif phase not in ("0", "1", "2") or int(phase) != expected:
            reasons.append("partial_5prime" if not previous and phase in ("1", "2") else "phase_mismatch")
        write_part(code, record, part["line"], part["seqid"], part["a"], part["b"],
                   part["strand"], phase, expected)
        previous, length = part, length + part["b"] - part["a"] + 1
    raw = protein = coding = ""
    stop = "NA"
    if not reasons:
        require(length <= 300003, "protein_size", "Over 100,000 aa / 蛋白超过 10 万 aa，请离线复核")

        def read(p):
            return genome.read(source, p["seqid"], p["a"]-1, p["b"], p["strand"])

        raw = "".join(read(p) for p in cds)
        if re.search("[^ACGT]", raw):
            reasons.append("ambiguous_cds")
        if length < 6 or length % 3:
            reasons.append("frame_length")
        if not raw.startswith("ATG"):
            reasons.append("nonstandard_start")
        evidence, stop = _stop(cds, stops, exons, reverse, raw, read)
        if evidence:
            reasons.append(evidence)
        if not re.search("[^ACGT]", raw) and not length % 3:
            translated = "".join(CODONS[raw[j:j+3]] for j in range(0, length, 3))
            if "*" in translated[:-1]:
                reasons.append("internal_stop")
            if stop != "NA" and not (set(reasons) - {"stop_separate"}):
                coding = raw if evidence == "stop_separate" else raw[:-3]
                protein = translated.removesuffix("*")
                need(len(protein) <= 100000 and len(coding) == 3 * len(protein), "Bad translation length")
    reasons = list(dict.fromkeys(reasons))
    audit = [code, record, _line_ranges(p["line"] for p in fields), gene["name"] if gene and gene["name"] else "NA",
             tx["name"] if tx and tx["name"] else "NA", base["seqid"], base["strand"],
             length if cds else "NA", len(protein) if protein else "NA", stop]
    return dict(audit=audit, reasons=reasons, coding=coding, protein=protein, raw=raw)


def _groups(db):
    for gene in db.execute("SELECT * FROM feature WHERE level='gene' ORDER BY name,line"):
        children = db.execute("""SELECT f.*,tx.parents FROM tx JOIN feature f ON tx.line=f.line
                                  WHERE tx.gene=? ORDER BY name,line""", (gene["line"],))
        yield gene, children, []
    for tx in db.execute("""SELECT f.*,tx.parents FROM tx JOIN feature f ON tx.line=f.line
                            WHERE tx.gene=0 ORDER BY name,line"""):
        yield None, [tx], []
    # A shared CDS may have both a valid and an absent parent. Keep the latter in the audit.
    for orphan in db.execute("""SELECT DISTINCT p.* FROM feature p LEFT JOIN link ON child=p.line
           LEFT JOIN feature t ON t.name=parent AND t.level='tx'
           WHERE p.kind='CDS' AND t.line IS NULL ORDER BY p.line"""):
        yield None, [], [orphan]


def select(db, genome, code, selector, write_part, write_audit, write_rep, write_exception,
           check=lambda: None):
    """Hold only the current best sequence. Spool candidate metadata to disk for ranking."""
    import json
    need(selector in ("longest_cds", "longest_protein"), "Unknown selector")
    db.execute("CREATE TEMP TABLE candidate(record INTEGER PRIMARY KEY,score INTEGER,tid TEXT,audit TEXT,reasons TEXT)")
    counter, n, valid, selected, unresolved, conflicts = Counter(), 0, 0, 0, 0, 0
    with genome.index.open("rb") as source:
        for gene, children, orphan in _groups(db):
            start, best, best_score, in_scope = n + 1, None, 0, False
            if gene and gene["issue"]:
                conflicts += 1
            txs = iter(children)
            tx = next(txs, None)
            while True:
                n += 1
                if n % 256 == 1:
                    check()
                parts = _parts(db, tx["name"]) if tx else orphan
                if tx and tx["parents"] > 1:
                    conflicts += 1
                candidate = evaluate(genome, source, gene, tx, parts, tx["parents"] if tx else 0,
                                     code, n, write_part)
                audit, reasons = candidate["audit"], candidate["reasons"]
                in_scope |= "out_of_scope" not in reasons
                counter.update(reasons)
                score = len(candidate["coding" if selector == "longest_cds" else "protein"])
                if score:
                    valid += 1
                    if score > best_score:  # transcript IDs already ordered by SQLite UTF-8 BINARY
                        best, best_score = candidate, score
                db.execute("INSERT INTO candidate VALUES(?,?,?,?,?)",
                           (n, score, audit[4], json.dumps(audit), ",".join(reasons)))
                tx = next(txs, None)
                if tx is None:
                    break
            if best:
                selected += 1
                require(selected <= 500000, "material_limit", "Over 500,000 proteins / 单材料蛋白数超限")
                selected_id = write_rep(selected, best)
            elif in_scope:
                unresolved += 1
                write_exception(code, "*", "unresolved_model", start)
            for rank, row in enumerate(db.execute("SELECT * FROM candidate ORDER BY score DESC,tid,record"), 1):
                chosen = best is not None and row["record"] == best["audit"][1]
                status = "selected" if chosen else "eligible_not_selected" if row["score"] else "excluded"
                reasons = row["reasons"]
                if status == "eligible_not_selected":
                    reasons = ",".join(filter(None, (reasons, "id_tie" if row["score"] == best_score else "shorter")))
                write_audit(*json.loads(row["audit"]), status, reasons or "NA", int(chosen),
                            selected_id if chosen else "NA", rank=rank, score=row["score"])
            db.execute("DELETE FROM candidate")
    return dict(candidates=n, eligible=valid, selected=selected, unresolved=unresolved, excluded=n-valid,
                identity_conflicts=conflicts,
                exclusion_fraction=round((n-valid)/n, 8) if n else 0, reasons=dict(sorted(counter.items())))
