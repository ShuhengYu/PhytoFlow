"""Version-specific SyRI 1.8.2 decoding. A syri.out event is never counted again from the VCF."""
from __future__ import annotations

from collections import Counter
from contextlib import ExitStack
import re

if __package__:
    from .pan_prep_io import BLOCKS, MAX_LINE, number, require, table, tsv_line
    from .tools import need
else:
    from pan_prep_io import BLOCKS, MAX_LINE, number, require, table, tsv_line
    from tools import need

PARSING = "syri-1.8.2/bam-v1"
PARENTS = {"SYN", "INV", "TRANS", "INVTR", "DUP", "INVDP"}
CHILDREN = {p+"AL": p for p in PARENTS}
REVERSED = {"INV", "INVTR", "INVDP"}
SMALL = {"INS", "DEL", "SNP", "HDR", "CPG", "CPL", "TDM"}
SUPPORTED = {"INV", "DUP", "TRA", "DEL", "INS"}
EVENTS = ("variant_id raw_id parent_id raw_type source_line rule_id ref_seqid start0 end0 svtype "
          "chrom2 start2 length source_filter bed_status vcf_status reason").split()
EXCLUDED = "raw_id parent_id raw_type source_line reason".split()
BED = "chrom start end svtype variant_id chrom2 start2 length".split()


def _lines(path):
    with path.open(encoding="utf-8") as f:
        i = 0
        while line := f.readline(MAX_LINE+1):
            i += 1
            need(len(line) <= MAX_LINE, "SyRI output line exceeds 8 MiB")
            yield i, line.rstrip("\r\n")


def read_source(raw, db, pair):
    db.executescript("""
        CREATE TABLE event(line INTEGER PRIMARY KEY,ref TEXT,a INTEGER,b INTEGER,r TEXT,q TEXT,
                        qry TEXT,c INTEGER,d INTEGER,id TEXT UNIQUE,parent TEXT,kind TEXT,copy TEXT);
        CREATE INDEX parents ON event(parent,kind);
        CREATE TABLE source(id TEXT PRIMARY KEY,chrom TEXT,pos INTEGER,ref TEXT,alt TEXT,flag TEXT,
                          end INTEGER,qry TEXT,c TEXT,d TEXT,parent TEXT,copy TEXT);
        CREATE TABLE emitted(signature TEXT PRIMARY KEY);
    """)
    for i, line in _lines(raw/"syri.out"):
        if i % 1024 == 1:
            pair.check()
        fields = line.split("\t")
        need(len(fields) == 12, "Expected 12-column SyRI 1.8.2 table")
        ref, a, b, r, q, qry, c, d, key, parent, kind, copy = fields
        need(re.fullmatch(r"[A-Za-z][A-Za-z0-9_.-]{0,127}", key) and
             re.fullmatch(r"[A-Za-z][A-Za-z0-9_]{0,40}", kind) and
             (parent == "-" or re.fullmatch(r"[A-Za-z][A-Za-z0-9_.-]{0,127}", parent)),
             "Unknown SyRI identifier syntax")
        coords = []
        for name, start, end in ((ref, a, b), (qry, c, d)):
            if name == "-":
                need(kind == "NOTAL" and start == end == "-", "Unsupported missing coordinates")
                coords.extend((None, None))
            else:
                need(name in pair.data, "Unexpected SyRI sequence / SyRI 意外更改序列配对")
                coords.extend((number(start, 1), number(end, 1)))
        db.execute("INSERT INTO event VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?)",
                   (i, ref, *coords[:2], r, q, qry, *coords[2:], key, parent, kind, copy))
    header = False
    for i, line in _lines(raw/"syri.vcf"):
        if i % 1024 == 1:
            pair.check()
        if i == 1:
            need(line == "##fileformat=VCFv4.3", "Unexpected source VCF version")
        elif line.startswith("##"):
            need(not header, "Unexpected VCF header")
        elif line.startswith("#"):
            need(not header and line.split("\t")[:8] == "#CHROM POS ID REF ALT QUAL FILTER INFO".split(),
                 "Malformed SyRI VCF header")
            header = True
        else:
            parts = line.split("\t")
            need(header and len(parts) in (8, 10), "Malformed SyRI VCF row")
            chrom, pos, key, ref, alt, _, flag, info = parts[:8]
            need(flag and re.fullmatch(r"[a-zA-Z0-9_.;-]+", flag), "Invalid source FILTER")
            attrs = {}
            for attr in info.split(";"):
                k, sep, v = attr.partition("=")
                need(k and k not in attrs, "Duplicate INFO entry")
                attrs[k] = v if sep else True
            need({"END", "ChrB", "StartB", "EndB", "Parent", "DupType"} <= attrs.keys(), "SyRI INFO mismatch")
            need(db.execute("SELECT 1 FROM event WHERE id=?", (key,)).fetchone(), "Orphan source VCF ID")
            if any(k in attrs for k in ("IMPRECISE", "CIPOS", "CIEND")):
                flag = "uncertain_breakpoint"
            db.execute("INSERT INTO source VALUES(?,?,?,?,?,?,?,?,?,?,?,?)",
                       (key, chrom, number(pos, 1), ref, alt, flag, number(attrs["END"], 1), attrs["ChrB"],
                        attrs["StartB"], attrs["EndB"], attrs["Parent"], attrs["DupType"]))
    need(header, "Missing SyRI VCF header")


def source_status(db, row):
    src = db.execute("SELECT * FROM source WHERE id=?", (row["id"],)).fetchone()
    if not src:
        return ".", ""
    literal = row["kind"] in {"INS", "DEL", "SNP"}
    matches = (src["chrom"] == row["ref"] and src["pos"] == row["a"] and src["end"] == row["b"]
               and src["qry"] == row["qry"] and src["c"] == str(row["c"]) and src["d"] == str(row["d"])
               and src["parent"] == ("." if row["parent"] == "-" else row["parent"])
               and (src["ref"] == row["r"] and src["alt"] == row["q"] if literal else
                    src["alt"] == "<"+row["kind"]+">")
               and (row["copy"] == "-" or src["copy"] == row["copy"]))
    if not matches:
        return src["flag"], "source_conflict"
    return src["flag"], "" if src["flag"] in ("PASS", ".") else "filter_failed"


def _bounds(pair, row):
    return all(row[name] == "-" or max(row[start], row[end]) <= pair.data[row[name]][name+"_bp"]
               for name, start, end in (("ref", "a", "b"), ("qry", "c", "d")))


def _spans(row):
    return row["a"]-1, row["b"], min(row["c"], row["d"])-1, max(row["c"], row["d"])


def _backed(db, row, invert):
    a, b, c, d = _spans(row)
    return db.execute("""SELECT 1 FROM aligned WHERE ref=? AND qry=? AND a<? AND b>? AND c<? AND d>?
                         AND rev=? LIMIT 1""", (row["ref"], row["qry"], b, a, d, c, int(invert))).fetchone()


def _parent(db, row):
    p = db.execute("SELECT * FROM event WHERE id=?", (row["parent"],)).fetchone()
    if p is None or p["kind"] not in PARENTS or row["ref"] != p["ref"] or row["qry"] != p["qry"]:
        return None
    a,b,c,d = _spans(row)
    x,y,z,t = _spans(p)
    return p if x <= a < b <= y and z <= c < d <= t else None


def _child(db, row, invert):
    return any(_parent(db, child) and (child["c"] > child["d"]) == invert and
               _backed(db, child, invert) for child in db.execute(
               "SELECT * FROM event WHERE parent=? AND kind=?", (row["id"], row["kind"]+"AL")))


def _project_recipient(db, row):
    """A transposed block alone has only one reference. Require both matching flanks at a unique cut."""
    _, _, c, d = _spans(row)
    left = set(db.execute("SELECT ref,b FROM aligned WHERE qry=? AND ref=qry AND d=? AND rev=0",
                          (row["qry"], c)))
    right = set(db.execute("SELECT ref,a FROM aligned WHERE qry=? AND ref=qry AND c=? AND rev=0",
                           (row["qry"], d)))
    # sqlite3.Row compares column names too, so compare coordinate tuples.
    left, right = {tuple(x) for x in left}, {tuple(x) for x in right}
    return next(iter(left)) if len(left) == 1 and left == right else None


def _same_sequence(pair, ref, a, b, qry, c, d, reverse=False):
    if b-a != d-c:
        return False
    for x in range(0, b-a, 65536):
        pair.check()
        n = min(65536, b-a-x)
        dna = pair.read("ref", ref, a+x, a+x+n)
        other = pair.read("qry", qry, d-x-n, d-x, "-") if reverse else pair.read("qry", qry, c+x, c+x+n)
        if dna != other or re.search("[^ACGT]", dna):
            return False
    return True


def candidate(row, pair, db):
    """Return (type, start, end, size, second short ID, second point) or an exclusion reason."""
    typ, ref, qry = row["kind"], row["ref"], row["qry"]
    a, b, c, d = _spans(row)
    if typ in ("DEL", "INS"):
        parent = _parent(db, row)
        if not parent or parent["kind"] != "SYN" or row["c"] > row["d"] or not _backed(db, parent, False):
            return "unverified_indel_parent"
        before = db.execute("""SELECT 1 FROM aligned WHERE ref=? AND qry=? AND rev=0
            AND a<=? AND c<=? AND b>=? AND d>=? LIMIT 1""", (ref,qry,a,c,parent["a"],parent["c"])).fetchone()
        after = (b == parent["b"] or d == parent["d"] or
                 db.execute("""SELECT 1 FROM aligned WHERE ref=? AND qry=? AND rev=0 AND b>? AND d>?
                    AND a<? AND c<? LIMIT 1""", (ref,qry,b,d,parent["b"],parent["d"])).fetchone())
        if not before or not after:
            return "indel_flanks_unverified"
        r, q = row["r"], row["q"]
        if (not re.fullmatch("[ACGT]+", r) or not re.fullmatch("[ACGT]+", q) or
                len(r) != b-a or len(q) != d-c or pair.read("ref", ref, a,b) != r or
                pair.read("qry", qry, c,d) != q):
            return "indel_sequence"
        if (typ == "DEL" and not (len(r) > 1 and len(q) == 1)) or \
                (typ == "INS" and not (len(q) > 1 and len(r) == 1)):
            return "indel_length"
        if r[0] == q[0]:
            a += 1
        elif a == 0 and r[-1] == q[-1]:
            b -= 1
        else:
            return "indel_anchor"
        return typ, a, b, abs(len(r)-len(q)), None, None
    if typ in PARENTS and not _child(db, row, typ in REVERSED):
        return "missing_alignment_child"
    if typ == "INV":
        if ref != qry or not _same_sequence(pair, ref, a, b, qry, c, d, True):
            return "inversion_sequence_unverified"
        return "INV", a, b, b-a, None, None
    if typ == "DUP":
        # SyRI's duplication category alone does not specify a query-side gain.
        if row["copy"] != "CPG" or not _same_sequence(pair, ref, a,b, qry, c,d):
            return "duplication_direction_unresolved"
        originals = db.execute("""SELECT qry,c,d FROM aligned WHERE ref=? AND a<=? AND b>=? AND
                              rev=0 AND (qry!=? OR d<=? OR c>=?) LIMIT 1""", (ref,a,b,qry,c,d)).fetchone()
        if not originals:
            return "second_copy_unverified"
        return "DUP", a, b, b-a, None, None
    if typ == "TRANS":
        endpoint = _project_recipient(db, row)
        if not endpoint or endpoint[0] == ref or endpoint[1] >= pair.data[endpoint[0]]["ref_bp"] or \
                not _same_sequence(pair, ref, a,b, qry, c,d):
            return "two_reference_breakpoints_unverified"
        return "TRA", a, a+1, None, *endpoint
    return "unsupported_type"


def vcf_header(assembly):
    lines = ["##fileformat=VCFv4.2", "##reference="+assembly, "##source=PhytoFlow_B4_SyRI_review"]
    for typ in sorted(SUPPORTED):
        lines.append(f'##ALT=<ID={typ},Description="PhytoFlow T2.4 {typ}">')
    for key, kind, desc in [("END", "Integer", "End on reference"), ("SVTYPE", "String", "Structural event"),
                            ("SVLEN", "Integer", "Signed length for indels"),
                            ("CHR2", "String", "Second reference contig for TRA"),
                            ("POS2", "Integer", "Second reference position for TRA")]:
        lines.append(f'##INFO=<ID={key},Number=1,Type={kind},Description="{desc}">')
    return "\n".join(lines)+"\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


def representations(variant, identifier, chrom, second, base, source_filter, *, evaluated):
    """Only explicit QC permits BED. Stock SyRI 1.8.2 writes a constant PASS and a synthetic GT."""
    typ, a, b, length, _, start2 = variant
    need(source_filter in ("PASS", ".") and typ in SUPPORTED, "Event not transferable")
    need(0 <= a <= b and (typ == "INS") == (a == b) and
         (typ == "TRA" and second and start2 is not None and start2 >= 0 and length is None and b == a+1 or
          typ != "TRA" and second is None and start2 is None and length and length > 0 and
          (typ == "INS" or length == b-a)), "Invalid derived coordinates")
    passed = source_filter == "PASS" and evaluated
    bed = [chrom, a, b, typ, identifier, second or ".", start2 if second else ".", length or "."] if passed else None
    pos = a+1 if typ == "TRA" else a
    vcf = None
    notes = [] if passed else ["automatic_pass_not_qc" if source_filter == "PASS" else "unassessed"]
    if pos == 0 or base not in ("A", "C", "G", "T"):
        notes.append("no_left_anchor" if pos == 0 else "ambiguous_anchor")
    else:
        attrs = [f"SVTYPE={typ}"]
        if typ == "TRA":
            attrs.extend([f"CHR2={second}", f"POS2={start2+1}"])
        else:
            attrs.append(f"END={b}")
            if typ in ("DEL", "INS"):
                attrs.append(f"SVLEN={-length if typ == 'DEL' else length}")
        vcf = [chrom, pos, identifier, base, "<"+typ+">", ".", "PASS" if passed else ".", ";".join(attrs)]
    return bed, vcf, notes


def signature(variant, chrom, second):
    typ,a,b,_,_,start2 = variant
    if typ == "TRA":
        return repr(sorted(((chrom, a), (second, start2))))
    return repr((chrom, a, b, typ))


def convert(raw, out, pair, db, assembly):
    read_source(raw, db, pair)
    tally = Counter(candidates=0, parent_events=0, child_blocks=0, synteny=0, inversions=0, translocations=0,
                    bed=0, vcf=0, unassessed=0, excluded=0, normalized=0)
    admitted, rejected, reasons = Counter(), Counter(), Counter()
    homologs = set()
    with ExitStack() as stack:
        block = stack.enter_context(table(out/"blocks.tsv", BLOCKS))
        event = stack.enter_context(table(out/"event_map.tsv", EVENTS))
        exclude = stack.enter_context(table(out/"excluded.tsv", EXCLUDED))
        write_bed = stack.enter_context(table(out/"variants.bed", BED))
        f = stack.enter_context((out/"variants.vcf").open("w", encoding="ascii", newline="\n"))
        f.write(vcf_header(assembly))
        for row in db.execute("SELECT * FROM event ORDER BY line"):
            if row["line"] % 512 == 1:
                pair.check()
            typ, parent = row["kind"], row["parent"] if row["parent"] != "-" else "NA"
            ref, qry = row["ref"], row["qry"]
            key = row["id"]
            identity = [key, parent, typ, row["line"]]
            tally["candidates"] += 1

            def reject(reason):
                tally["excluded"] += 1
                rejected[typ] += 1
                reasons[reason] += 1
                exclude(*identity, reason)

            if not _bounds(pair, row) or ref != "-" and row["a"] > row["b"]:
                reject("out_of_bounds")
                continue
            if typ == "NOTAL":
                for side, short, aa, bb in (("ref", ref, row["a"], row["b"]), ("qry", qry, row["c"], row["d"])):
                    if short != "-":
                        a,b = pair.interval(side, short, min(aa,bb)-1, max(aa,bb))
                        db.execute("INSERT INTO span VALUES('syri',?,?,?,?)", (side, short,a,b))
                reject("unaligned_not_sv")
                continue
            if typ not in PARENTS | set(CHILDREN) | SMALL:
                reject("unsupported_type")
                continue
            chrom = pair.name("ref", ref)
            flag, conflict = source_status(db, row)
            if typ in PARENTS or typ in CHILDREN:
                root = CHILDREN.get(typ, typ)
                invert = root in REVERSED
                if typ in CHILDREN:
                    p = _parent(db, row)
                    if not p or p["kind"] != root or (row["c"] > row["d"]) != invert:
                        reject("invalid_child")
                        continue
                    tally["child_blocks"] += 1
                elif parent != "NA" or row["c"] > row["d"]:
                    reject("invalid_parent")
                    continue
                a,b,c,d = _spans(row)
                qa,qb = pair.interval("qry", qry, c,d)
                rev = invert ^ pair.reverse("qry", qry)
                block(key, chrom, a,b, pair.name("qry", qry), qa,qb, "-" if rev else "+", typ, parent)
                if typ in CHILDREN:
                    if conflict or not _backed(db, row, invert):
                        reject(conflict or "unsupported_alignment")
                    continue
                tally["parent_events"] += 1
                if typ == "SYN":
                    need(ref == qry and not conflict and _child(db, row, False),
                         "SyRI homolog assignment or supporting alignment differs / 同源匹配或支持证据不符")
                    homologs.add(ref)
                    tally["synteny"] += 1
                    continue
                tally["inversions"] += typ == "INV"
                tally["translocations"] += typ in ("TRANS", "INVTR")
            if conflict:
                reject(conflict)
                continue
            variant = candidate(row, pair, db)
            if isinstance(variant, str):
                reject(variant)
                continue
            svtype, a,b, length, other, start2 = variant
            second = pair.name("ref", other) if other else None
            fresh = db.execute("INSERT OR IGNORE INTO emitted VALUES(?)", (signature(variant, chrom, second),)).rowcount
            if not fresh:
                reject("duplicate_breakpoint")
                continue
            identifier = f"SP{row['line']:08d}"
            pos = a+1 if svtype == "TRA" else a
            base = pair.read("ref", ref, pos-1, pos) if pos else None
            bed, vcf, notes = representations(variant, identifier, chrom, second, base, flag, evaluated=False)
            if bed:
                write_bed(*bed)
                tally["bed"] += 1
            if vcf:
                f.write(tsv_line(vcf))
                tally["vcf"] += 1
                tally["unassessed"] += vcf[6] == "."
            if not (bed or vcf):
                reject(notes[-1])
            else:
                admitted[svtype] += 1
            tally["normalized"] += 1
            event(identifier, *identity, PARSING+"/"+typ, chrom, a,b, svtype, second or "NA",
                  start2 if second else "NA", length or "NA", flag, "written" if bed else "excluded",
                  "written" if vcf else "excluded", ",".join(notes) or "NA")
    require(homologs == set(pair.data), "homologs",
            "SyRI dropped or rematched a pair / SyRI 改配或遗漏了同源对")
    return dict(parser=PARSING, source_format="SyRI 1.8.2 table + VCF 4.3", reference=assembly,
                transferable=dict(admitted), excluded_types=dict(rejected), reasons=dict(reasons), **tally)
