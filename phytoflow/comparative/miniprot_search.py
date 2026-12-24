"""Splice-aware locus evidence. Uses only the standard library on the compute node."""
from __future__ import annotations

from collections import Counter, defaultdict
from contextlib import ExitStack
import json
import re
from pathlib import Path
from tempfile import TemporaryDirectory

if __package__:
    from . import locus_search as blast
    from .locus_io import lines, read_genes, sequences
    from .sequences import CODONS, read_table, save_fasta, table
    from .tools import hash_file, need
else:
    import locus_search as blast
    from locus_io import lines, read_genes, sequences
    from sequences import CODONS, read_table, save_fasta, table
    from tools import hash_file, need


HIT_KEYS = ("code query_id model seqid start end strand qstart qend qlen coverage identity "
            "score rank frameshifts internal_stops cds_blocks terminal_stop signal subject").split()
LOCUS_KEYS = ("accession locus_id subgenome state gene_id seqid start end strand "
              "source event evidence review").split()
LIMIT = 200
BAD = "Invalid miniprot alignment / miniprot 比对字段、坐标或标识不一致"


def _paf(fields, subjects, queries):
    """PAF matches and aligned length are in nucleotides, query is amino acids."""
    need(len(fields) >= 12 and fields[0] in queries, BAD)
    q, qlen, q0, q1, strand, sid, length, a, b, matches, aligned, quality = fields[:12]
    qlen, q0, q1, length, a, b, matches, aligned, quality = (
        int(v) for v in (qlen, q0, q1, length, a, b, matches, aligned, quality))
    need(qlen == len(queries[q]) and 0 <= quality <= 255, BAD)
    if sid == "*":
        need(strand == "*" and (q0, q1, length, a, b, matches, aligned) == (0,) * 7, BAD)
        return None
    need(sid in subjects and strand in {"+", "-"}, BAD)
    loc = subjects[sid]
    need(length == loc["end"] - loc["start"] + 1 and 0 <= a < b <= length and
         0 <= q0 < q1 <= qlen and 0 <= matches <= aligned and aligned > 0, BAD)
    tags = {}
    for item in fields[12:]:
        tag, typ, val = item.split(":", 2)
        need(tag not in tags, BAD)
        tags[tag] = int(val) if typ == "i" else val
    need(all(isinstance(tags.get(k), int) for k in ("AS", "fs", "st")) and
         tags["fs"] >= 0 and tags["st"] >= 0, BAD)
    return dict(query=q, subject=sid, seqid=loc["seqid"], qstart=q0 + 1, qend=q1, qlen=qlen,
                start=loc["start"] + a, end=loc["start"] + b - 1, strand=strand,
                coverage=(q1 - q0) / qlen, identity=matches / aligned, score=tags["AS"],
                internal_stops=tags["st"], frameshifts=tags["fs"], blocks=[], stop=None,
                splice_signals=set())


def _feature(h, fields, subjects):
    need(h is not None and len(fields) == 9 and fields[0] == h["subject"]
         and fields[1] == "miniprot" and fields[6] == h["strand"], BAD)
    loc = subjects[h["subject"]]
    offset = loc["start"] - 1
    a, b = int(fields[3]) + offset, int(fields[4]) + offset
    need(loc["start"] <= a <= b <= loc["end"], BAD)
    tags = {}
    for item in fields[8].rstrip(";").split(";"):
        key, value = item.split("=", 1)
        need(key not in tags, BAD)
        tags[key] = value
    if fields[2] == "mRNA":
        # Some miniprot releases extend the mRNA and last CDS over a stop codon.
        ext = (h["start"], h["end"] + 3) if h["strand"] == "+" else (h["start"] - 3, h["end"])
        need("model" not in h and re.fullmatch(r"MP[0-9]+", tags.get("ID", "")) and
             (a, b) in ((h["start"], h["end"]), ext) and
             tags.get("Target", "").split() == [h["query"], str(h["qstart"]), str(h["qend"])] and
             abs(float(tags.get("Identity", "nan")) - h["identity"]) <= 0.000051 and
             int(tags.get("Frameshift", "0")) == h["frameshifts"] and
             int(tags.get("StopCodon", "0")) == h["internal_stops"], BAD)
        h.update(model=tags["ID"], rank=int(tags.get("Rank", "")), span=(a, b))
        return
    need("model" in h and tags.get("Parent") == h["model"] and
         h["span"][0] <= a <= b <= h["span"][1], BAD)
    if fields[2] == "CDS":
        need(fields[7] in {"0", "1", "2"} and len(h["blocks"]) < 5000, BAD)
        h["blocks"].append((a, b, int(fields[7])))
        for name in ("Donor", "Acceptor"):
            if name in tags:
                need(re.fullmatch("[ACGTNacgtn]{2}", tags[name]), BAD)
                h["splice_signals"].add(name + "=" + tags[name])
    else:
        need(fields[2] == "stop_codon" and h["stop"] is None and b - a == 2 and
             (a == h["end"] + 1 if h["strand"] == "+" else b == h["start"] - 1), BAD)
        h["stop"] = (a, b)


def _finish(h):
    need(h["blocks"] and "model" in h and h["rank"] >= 1, BAD)
    reverse = h["strand"] == "-"
    h["blocks"].sort(reverse=reverse)
    previous = None
    for a, b, _ in h["blocks"]:
        need(previous is None or (b < previous if reverse else a > previous), BAD)
        previous = a if reverse else b
    lo = min(x[0] for x in h["blocks"])
    hi = max(x[1] for x in h["blocks"])
    need((lo, hi) == (h["start"], h["end"]) or
         (h["stop"] and (lo, hi) == h["span"]), BAD)
    h.update(cds_blocks=len(h["blocks"]), terminal_stop=bool(h["stop"]),
             signal=",".join(sorted(h["splice_signals"])) or "NA")
    return h


def parse_hits(path, subjects, queries):
    """Read miniprot --gff -u output. A missing or truncated report is never a no-hit."""
    need(path.is_file() and 0 < path.stat().st_size <= 128 * 1024**2,
         "Missing or oversized miniprot output / miniprot 输出缺失或超限")
    hit = None
    status = {}
    count = 0
    for line in lines(path, max_bytes=128 * 1024**2):
        if line.startswith("##PAF\t"):
            if hit is not None:
                yield _finish(hit)
            fields = line.split("\t")[1:]
            hit = _paf(fields, subjects, queries)
            q = fields[0]
            need(q not in status or (status[q] and hit is not None), BAD)
            status[q] = hit is not None
            count += 1
            need(count <= 250000, "Too many miniprot hits / 请缩小检索范围")
        elif line and not line.startswith("#"):
            _feature(hit, line.split("\t"), subjects)
    if hit is not None:
        yield _finish(hit)
    need(set(status) == set(queries), "Missing miniprot query records / miniprot 查询记录不完整")


def _intact(h, seq):
    """Verify the predicted spliced ORF from the input bases on the original strand."""
    if (h["frameshifts"] or h["internal_stops"] or h["qstart"] != 1 or
            h["qend"] != h["qlen"] or not h["terminal_stop"]):
        return False
    pieces = []
    size = 0
    for a, b, phase in h["blocks"]:
        if phase != (-size) % 3:
            return False
        dna = seq[a-1:b]
        if h["strand"] == "-":
            dna = dna.translate(blast.COMP)[::-1]
        pieces.append(dna)
        size += len(dna)
    stop_start, stop_end = h["stop"]
    a, b, _ = h["blocks"][-1]
    if not (a <= stop_start and stop_end <= b):
        dna = seq[stop_start-1:stop_end]
        pieces.append(dna if h["strand"] == "+" else dna.translate(blast.COMP)[::-1])
    coding = "".join(pieces)
    if not 6 <= len(coding) <= 300003 or len(coding) % 3:
        return False
    protein = "".join(CODONS.get(coding[i:i+3], "X") for i in range(0, len(coding), 3))
    return protein.startswith("M") and protein.endswith("*") and "*" not in protein[:-1] and "X" not in protein


def _strong(h, cfg):
    return h["coverage"] >= cfg["min_coverage"] and h["identity"] >= cfg["min_identity"]


def _apart(a, b):
    return (a["seqid"] != b["seqid"] or a["strand"] != b["strand"] or
            a["end"] < b["start"] or b["end"] < a["start"])


def decision(target, hits, genes, subjects, sid, cfg, seq, query, capped=False):
    # Reuse target, window, and independent-evidence checks. A miniprot miss
    # alone cannot qualify as a deletion under the existing BLAST evidence rule.
    row = blast.decision(target, [], genes, subjects, sid, cfg, query=query)
    row.update(backend="miniprot", model="NA", frameshifts=None, terminal_stop=None,
               splice_signal="NA", hit_limit=capped)
    if not hits:
        if row["state"] == "reliable_absence" or capped:
            row.update(classification="not_detected", state="unknown" if row["state"] != "conflict" else "conflict",
                       review="hit_limit_reached" if capped else "miniprot_miss_needs_independent_review")
        return row
    h = hits[0]
    overlaps = [g for g in genes.values() if g["seqid"] == h["seqid"] and
                g["start"] <= h["end"] and g["end"] >= h["start"]]
    matches = [g for g in overlaps if g["strand"] == h["strand"] and
               g["start"] <= h["start"] and g["end"] >= h["end"]]
    intact = _intact(h, seq)
    named = row["reference_gene"]
    rival = any(_strong(other, cfg) and _apart(h, other) for other in hits[1:])
    row.update(seqid=h["seqid"], start=h["start"], end=h["end"], strand=h["strand"],
               model=h["model"], query_coverage=h["coverage"], identity=h["identity"],
               hit_count=len(hits), segments=h["cds_blocks"], internal_stops=h["internal_stops"],
               frameshifts=h["frameshifts"], frame_change=h["frameshifts"] > 0, intact_orf=intact,
               terminal_stop=h["terminal_stop"], splice_signal=h["signal"], state="unknown", gene_id="NA")
    if (target.get("event") in blast.INDEPENDENT or rival or len(matches) > 1 or
            named != "NA" and (not matches or matches[0]["gene_id"] != named)):
        row.update(classification="ambiguous_hit", state="conflict", review="multiple_loci_or_discordant_evidence")
    elif capped or not _strong(h, cfg):
        row.update(classification="partial_hit",
                   review="hit_limit_reached" if capped else "coverage_or_identity_below_threshold")
    elif overlaps and not matches:
        row.update(classification="ambiguous_hit", state="conflict", review="overlap_needs_review")
    elif h["frameshifts"] or h["internal_stops"] or (matches and matches[0]["pseudogene"]):
        row.update(classification="pseudogene", review="candidate_only_disruption_or_pseudogene_annotation")
    elif matches:
        row.update(classification="annotated_present", state="present", gene_id=matches[0]["gene_id"],
                   review="miniprot_contained_strand_match")
    elif intact:
        row.update(classification="unannotated_intact", review="candidate_only_reconstructed_spliced_orf")
    else:
        row.update(classification="partial_hit", review="no_complete_spliced_orf")
    return row


def compare(t, m):
    """Reconcile reviews without combining scores or turning uncertainty into dose."""
    row = dict(m)
    row["backend"] = "both"
    fields = ("classification state gene_id seqid start end strand hit_count query_coverage identity "
              "segments internal_stops frame_change intact_orf review").split()
    side = {k: m[k] for k in ("code", "accession", "locus_id", "query_id")}
    for k in fields:
        side.update({"tblastn_" + k: t[k], "miniprot_" + k: m[k]})
    side.update({"tblastn_" + k: t.get(k) for k in ("evalue", "cds_status", "cds_identity", "cds_coverage")})
    side.update({"miniprot_" + k: m.get(k) for k in
                 ("model", "frameshifts", "terminal_stop", "splice_signal", "hit_limit")})
    if t["state"] == "conflict" or m["state"] == "conflict":
        status = "conflicting_evidence"
    elif t["hit_count"] and m["hit_count"] and (
            _apart(t, m) or t["state"] == m["state"] == "present" and t["gene_id"] != m["gene_id"]):
        status = "different_locations"
    elif (not t["hit_count"] and not m["hit_count"] and t["state"] == "reliable_absence"
          and not m["hit_limit"]):
        status = "independent_absence_both_missed"
        row.update(state=t["state"], classification=t["classification"])
    elif t["classification"] == m["classification"] and t["state"] == m["state"]:
        status = "concordant"
    else:
        status = "different_support"
    if status in {"conflicting_evidence", "different_locations", "different_support"}:
        # Do not inherit either backend's location, call, or numerical scores.
        conflict = (status != "different_support" or t["state"] == "reliable_absence" or
                    ("present" in (t["state"], m["state"]) and
                     "pseudogene" in (t["classification"], m["classification"])))
        row.update(state="conflict" if conflict else "unknown", classification="ambiguous_hit",
                   seqid="NA", start=None, end=None, strand="NA", gene_id="NA", model="NA",
                   splice_signal="NA")
        for key in ("segments", "query_coverage", "identity", "frame_change", "internal_stops",
                    "intact_orf", "frameshifts", "terminal_stop", "hit_count"):
            row[key] = None
    row["review"] = status
    # Keep the two calls next to each other before the full audit columns.
    return row, dict(code=m["code"], locus_id=m["locus_id"], comparison=status, state=row["state"],
                     tblastn_classification=t["classification"], miniprot_classification=m["classification"],
                     gene_id=row["gene_id"]) | side


def _summarize(targets, genome, genes, subjects, windows, by, cfg, queries, cancelled):
    grouped = defaultdict(list)
    for t in targets:
        win = blast.interval(t)
        sid = windows.get(win)
        hits = by[t["query_id"], sid]
        hits.sort(key=lambda h: (not _strong(h, cfg), -h["score"], h["rank"], h["seqid"], h["start"]))
        contig = hits[0]["seqid"] if hits else None
        grouped[contig].append((t, hits, sid, len(hits) >= LIMIT))
    def assign(contig, seq):
        for t, hits, sid, capped in grouped.pop(contig, []):
            yield decision(t, hits, genes, subjects, sid, cfg, seq, queries[t["query_id"]], capped)
    yield from assign(None, None)
    if grouped:
        for contig, seq in sequences(genome):
            need(not cancelled(), "Cancelled / 已取消")
            yield from assign(contig, seq)
            if not grouped:
                break
    need(not grouped, "Missing miniprot subject / 缺少比对序列")


def _tsv(path, rows, keys=None):
    table(path, [{k: ("NA" if v is None else v) for k, v in row.items()} for row in rows], keys)


def scopes(subject, subjects, windows, rows):
    """Isolate windows so one perfect locus cannot suppress another partial hit."""
    requested = defaultdict(set)
    for target in rows:
        requested[windows.get(blast.interval(target))].add(target["query_id"])
    if len(requested) == 1:
        sid = next(iter(requested))
        yield sid, subject, subjects, requested[sid]
        return
    full = subject.with_name("assembly.fna")
    contigs = {}
    with ExitStack() as stack:
        if None in requested:
            whole = stack.enter_context(full.open("w", encoding="ascii", newline="\n"))
        for sid, seq in sequences(subject):
            if None in requested and subjects[sid]["full"]:
                contigs[sid] = subjects[sid]
                whole.write(">" + sid + "\n")
                for i in range(0, len(seq), 80):
                    whole.write(seq[i:i+80] + "\n")
            if sid in requested:
                fragment = subject.with_name("interval.fna")
                save_fasta(fragment, {sid: seq})
                yield sid, fragment, {sid: subjects[sid]}, requested[sid]
    if None in requested:
        yield None, full, contigs, requested[None]


def search(run):
    cfg = run.settings
    dual = cfg["absence_backend"] == "both"
    blast_rows = blast.search(run, dual=True) if dual else []
    project = json.loads((run.inputs / "project.json").read_bytes())
    need(project["format"] == "phytoflow.absence/1", "Wrong locus project / 核查项目格式不符")
    targets = list(read_table(run.inputs / "targets.tsv"))
    queries = dict(sequences(run.inputs / "queries.faa", protein=True))
    need(set(queries) == {r["query_id"] for r in targets} and
         all(len(s) >= 15 and set(s) != {"X"} for s in queries.values()),
         "Match query IDs and use informative proteins ≥15 aa / 蛋白须匹配目标且至少 15 aa")
    review, all_hits = [], []
    for taxon in project["species"]:
        code = taxon["code"]
        rows = [r for r in targets if r["code"] == code]
        genome = run.inputs / (code + ".fna.gz")
        genes, _ = read_genes(run.inputs / (code + ".gff.gz"))
        labels = {f"Q{i+1}": q for i, q in enumerate(sorted({r["query_id"] for r in rows}))}
        proteins = {k: queries[q] for k, q in labels.items()}
        qfile = code + ".queries.faa"
        if not dual:
            save_fasta(run.out / qfile, proteins)
            table(run.out / (code + ".query_ids.tsv"), [dict(query=k, query_id=v) for k, v in labels.items()])
        by = defaultdict(list)
        with TemporaryDirectory(dir=run.out, prefix="splice-") as tmp:
            subject = Path(tmp) / "subject.fna"
            subjects, windows = blast.stage_subject(subject, genome, rows, genes, run.cancelled)
            digest = hash_file(subject)
            if dual:
                need(run.stats["subject_sha256"][code] == digest, "Search spaces differ / 两后端检索范围不符")
            else:
                run.stats.setdefault("subject_sha256", {})[code] = digest
                table(run.out / (code + ".subjects.tsv"), list(subjects.values()))
            for sid, file, subset, names in scopes(subject, subjects, windows, rows):
                tag = code + "." + (sid or "genome")
                raw = run.out / (tag + ".miniprot.gff3")
                group = {k: proteins[k] for k, name in labels.items() if name in names}
                qpath = run.out / (tag + ".faa")
                save_fasta(qpath, group)
                run.run("miniprot", ["--gff", "-u", "-t", run.threads, "-N", LIMIT, f"--outn={LIMIT}",
                                     "--outs=0.1", "--outc=0", file.relative_to(run.out).as_posix(), qpath.name],
                        output=raw, expect=[raw.name])
                for h in parse_hits(raw, subset, group):
                    need(len(all_hits) < 250000, "Too many miniprot hits / 请缩小检索范围")
                    name = labels[h["query"]]
                    h["model"] = tag + "." + h["model"]
                    by[name, sid].append(h)
                    all_hits.append(dict(code=code, query_id=name, **{k: h[k] for k in HIT_KEYS[2:]}))
        for r in _summarize(rows, genome, genes, subjects, windows, by, cfg, queries, run.cancelled):
            review.append(dict(code=code, accession=taxon["accession"], **r))
    need(len(review) == len(targets), "Incomplete miniprot review / 核查结果不全")
    review.sort(key=lambda r: (r["code"], r["locus_id"]))
    _tsv(run.out / "miniprot_hits.tsv", all_hits, HIT_KEYS)
    if dual:
        _tsv(run.out / "miniprot_review.tsv", review)
        final, comparison = [], []
        for t, m in zip(blast_rows, review, strict=True):
            need(all(t[k] == m[k] for k in ("code", "locus_id", "query_id", "accession")),
                 "Mismatched review keys / 两后端标识不符")
            row, side = compare(t, m)
            final.append(row)
            comparison.append(side)
        _tsv(run.out / "absence_comparison.tsv", comparison)
        run.stats["comparisons"] = dict(Counter(r["comparison"] for r in comparison))
        review = final
    _tsv(run.out / "review.tsv", review)
    _tsv(run.out / "loci.tsv", [{k: r[k] for k in LOCUS_KEYS} for r in review], LOCUS_KEYS)
    run.stats.update(absence_backend=cfg["absence_backend"], targets=len(review),
                     miniprot_alignments=len(all_hits), spliced=sum(h["cds_blocks"] > 1 for h in all_hits),
                     states=dict(Counter(r["state"] for r in review)),
                     classifications=dict(Counter(r["classification"] for r in review)),
                     note="miniprot splice predictions are candidates. A miss alone is unknown. "
                          "For dual runs, compare both reviews. Shared metrics in review.tsv are miniprot values "
                          "only for concordant calls. GFF3 coordinates are relative to the staged search windows.")
