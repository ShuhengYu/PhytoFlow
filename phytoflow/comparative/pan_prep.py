"""B4.1 portable worker. Counts are observations of selected annotations, never chromosome dosage."""
from __future__ import annotations

from collections import Counter
from contextlib import ExitStack
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
import tempfile

if __package__:
    from . import pan_prep_models as models
    from .pan_prep_io import AUDIT, MATERIAL, GiB, Genome, database, digest, number, require, rows, table
    from .sequences import codon_reason
    from .species import traced_orthofinder, proteome
    from .tools import hash_file, need, save
else:
    import pan_prep_models as models
    from pan_prep_io import AUDIT, MATERIAL, GiB, Genome, database, digest, number, require, rows, table
    from sequences import codon_reason
    from species import traced_orthofinder, proteome
    from tools import hash_file, need, save

MATERIAL_FILES = MATERIAL[:7] + "fasta_name gff3_name".split()
MATERIAL_COLUMNS = MATERIAL_FILES + ("fasta_sha256 gff3_sha256 candidates eligible selected assigned unassigned "
                                     "excluded unresolved exclusion_fraction unassigned_fraction "
                                     "affected_count_cells affected_pav_cells").split()
PART_COLUMNS = "code record_no line_no seqid start1 end1 strand phase_seen phase_expected".split()
ID_COLUMNS = ("code accession assembly_id annotation_id gene_id transcript_id global_gene_id protein_id "
              "tool_id cds_sha256 protein_sha256").split()
ASSIGN_COLUMNS = "code protein_id tool_id status orthogroup".split()
EXCEPT_COLUMNS = "code group_id reason record_no".split()
RANK_COLUMNS = "code record_no rank score".split()
TABLES = dict(materials="materials.tsv", isoforms="isoform_audit.tsv", assignments="assignments.tsv",
              counts="GeneCount.tsv", pav="PAV.tsv", pan_map="pan_map.tsv", cell_audit="cell_audit.tsv")
CORE = ("materials.tsv", "isoform_audit.tsv", "cds_parts.tsv", "id_map.tsv", "cell_audit.tsv", "rank.tsv",
        "representatives.faa", "representatives.cds.fa", "original_cds.fa")
OUTPUTS = (*CORE, "assignments.tsv", "GeneCount.tsv", "PAV.tsv", "pan_map.tsv", "observed_counts.tsv",
           "summary.json")
OF_TABLES = ("Orthogroups.GeneCount.tsv", "Orthogroups.tsv", "Orthogroups_UnassignedGenes.tsv")
METHODS = {"orthofinder": "orthogroup", "mmseqs2": "sequence_cluster"}


def output_files(engine):
    raw = OF_TABLES if engine == "orthofinder" else ("clusters_cluster.tsv",)
    return set(OUTPUTS) | {"raw/" + name for name in raw}


def inspect(materials, paths, scratch, check=lambda: None):
    totals = dict(U=0, P=0, N=0, F=len(materials), G=0, E=0)
    details = []
    for i, item in enumerate(materials, 1):
        check()
        with tempfile.TemporaryDirectory(dir=scratch) as tmp:
            directory = Path(tmp)
            genome = Genome(paths[item["fasta_name"]], directory/"seq", check=check)
            with database(directory/"gff.sqlite") as db:
                stats = models.scan(paths[item["gff3_name"]], genome, db, check)
            expanded = genome.stats["expanded"] + stats["expanded"]
            totals["U"] += expanded
            totals["N"] += stats["genes"]
            totals["P"] += stats["protein_bytes"]
            totals["E"] += 32 * stats["candidates"] + 64
            require(totals["U"] <= 64 * GiB, "expanded", "Over 64 GiB expanded / 展开总量超限")
            details.append(dict(code=item["code"], bp=genome.stats["bp"], expanded=expanded,
                                genes=stats["genes"], candidates=stats["candidates"],
                                coordinate_conflicts=stats["coordinate_conflicts"],
                                normalized_sha256=genome.stats["normalized_sha256"]))
    return totals, details


def _member_index(db):
    db.executescript("""
        CREATE TABLE member(pid TEXT PRIMARY KEY, code TEXT, tool TEXT UNIQUE, grp TEXT, state TEXT);
        CREATE TABLE groups(gid TEXT PRIMARY KEY);
    """)


def _save_materials(out, materials, totals, inputs):
    with table(out/"materials.tsv", MATERIAL_COLUMNS) as write:
        for row in materials:
            item = dict(row, fasta_sha256=inputs[row["fasta_name"]], gff3_sha256=inputs[row["gff3_name"]],
                        **totals[row["code"]])
            write(*(item.get(k, "NA") for k in MATERIAL_COLUMNS))


def _extract(run, work, db, check):
    materials, engine = run.settings["materials"], run.settings["cluster_engine"]
    inputs, out = run.settings["inputs"], run.out
    totals = {}
    n = 0
    (work/"derived").mkdir()
    (work/"proteomes").mkdir()
    with ExitStack() as stack:
        audit = stack.enter_context(table(out/"isoform_audit.tsv", AUDIT))
        ranking = stack.enter_context(table(out/"rank.tsv", RANK_COLUMNS))
        parts = stack.enter_context(table(out/"cds_parts.tsv", PART_COLUMNS))
        exceptions = stack.enter_context(table(out/"cell_audit.tsv", EXCEPT_COLUMNS))
        ids = stack.enter_context(table(out/"id_map.tsv", ID_COLUMNS))
        fasta, cds, raw = [stack.enter_context((out/name).open("w", encoding="ascii", newline="\n"))
                           for name in ("representatives.faa", "representatives.cds.fa", "original_cds.fa")]

        def write_audit(*values, rank, score):
            audit(*values)
            ranking(values[0], values[1], rank, score)

        for i, mat in enumerate(materials):
            check()
            code = mat["code"]
            derived = work/"derived"/(code+".faa.gz")
            expected, size = hashlib.sha256(), 0

            def write_rep(j, rep):
                nonlocal n, size
                n += 1
                require(n <= 1000000, "proteins", "Over one million proteins / 总蛋白数超限")
                pid = f"G{i+1:03d}_{j:06d}"
                tid = f"P{i:03d}_{j:06d}" if engine == "orthofinder" else pid
                dna, aa, original = rep["coding"], rep["protein"], rep["raw"]
                need(codon_reason(dna, aa) == "eligible", "Paired translation mismatch")
                ids(code, mat["accession"], mat["assembly_id"], mat["annotation_id"], *rep["audit"][3:5],
                    pid, pid, tid, digest(dna.encode()), digest(aa.encode()))
                db.execute("INSERT INTO member VALUES(?,?,?,NULL,NULL)", (pid, code, tid))
                fasta.write(f">{pid}\n{aa}\n")
                cds.write(f">{pid}\n{dna}\n")
                raw.write(f">{pid}\n{original}\n")
                data = f">{tid}\n{aa}\n".encode()
                size += len(data)
                need(size <= 2*GiB, "Protein FASTA exceeds 2 GiB")
                expected.update(data)
                compressed.write(data)
                return pid

            with tempfile.TemporaryDirectory(dir=work) as tmp, gzip.open(derived, "wb") as compressed:
                genome = Genome(run.inputs/mat["fasta_name"], Path(tmp)/"dna", check=check)
                with database(Path(tmp)/"gff.sqlite") as graph:
                    models.scan(run.inputs/mat["gff3_name"], genome, graph, check)
                    totals[code] = models.select(graph, genome, code, run.settings["selector"], parts, write_audit,
                                                 write_rep, exceptions, check)
            # OrthoFinder 2.5.5 ignores .faa.gz. Re-read in the same order as species.orthology.
            if engine == "orthofinder":
                dest = work/"proteomes"/(code+".faa")
                with dest.open("wb") as f:
                    for j, (label, aa) in enumerate(proteome(derived), 1):
                        need(label == f"P{i:03d}_{j:06d}", "Protein ID mismatch")
                        f.write(f">{label}\n{aa}\n".encode())
                need(hash_file(dest) == expected.hexdigest(), "Derived proteome changed")
    _save_materials(out, materials, totals, inputs)
    require(not any(item["identity_conflicts"] for item in totals.values()), "identity_conflict",
            "Unresolved gene coordinates or identity / 基因主体坐标或归属不明，已保留逐行审计")
    require(all(item["selected"] for item in totals.values()), "no_representative",
            "Material without a valid representative / 存在完全无合格代表的材料，请复核审计")
    return totals


def mmseqs_args(threads):
    return ["easy-cluster", "representatives.faa", "clusters", "tmp", "--min-seq-id", "0.5",
            "-c", "0.8", "--cov-mode", "0", "--threads", str(threads)]


def orthofinder_args(threads):
    return ["-f", "proteomes", "-t", str(threads), "-a", "1", "-S", "diamond"]


def _mmseqs(db, path, check):
    db.execute("CREATE TABLE cluster(rep TEXT PRIMARY KEY, gid TEXT UNIQUE)")
    with path.open(encoding="ascii") as stream:
        for i, line in enumerate(stream):
            if i % 4096 == 0:
                check()
            rep, pid = line.rstrip("\r\n").split("\t")
            changed = db.execute("UPDATE member SET grp=?,state='assigned' WHERE pid=? AND state IS NULL",
                                 (rep, pid)).rowcount
            need(changed == 1, "Unknown or repeated MMseqs2 member / 成员未知或重复")
    db.execute("CREATE INDEX by_cluster ON member(grp)")
    # With disjoint nonempty member sets, min(member) uniquely decides full tuple ordering.
    for i, (rep,) in enumerate(db.execute("SELECT grp FROM member GROUP BY grp ORDER BY min(pid)"), 1):
        need(rep and db.execute("SELECT 1 FROM member WHERE pid=? AND grp=?", (rep, rep)).fetchone(),
             "Missing member or representative self-assignment / 成员遗漏或簇代表未归入本簇")
        gid = f"MC{i:07d}"
        db.execute("INSERT INTO cluster VALUES(?,?)", (rep, gid))
        db.execute("INSERT INTO groups VALUES(?)", (gid,))
    db.execute("UPDATE member SET grp=(SELECT gid FROM cluster WHERE rep=member.grp)")


def _orthogroups(db, folder, codes, check):
    db.execute("CREATE TABLE counts(gid TEXT PRIMARY KEY, counts TEXT, reconciled INTEGER)")
    for i, row in enumerate(rows(folder/OF_TABLES[0])):
        if i % 4096 == 0:
            check()
        need(set(row) == set(codes) | {"Orthogroup", "Total"}, "Unexpected GeneCount columns")
        gid, counts = row["Orthogroup"], [number(row[k]) for k in codes]
        need(re.fullmatch(r"OG[0-9]+", gid) and number(row["Total"], 1) == sum(counts),
             "Check orthogroup ID, counts and Total")
        db.execute("INSERT INTO counts VALUES(?,?,0)", (gid, json.dumps(counts)))
        db.execute("INSERT INTO groups VALUES(?)", (gid,))
    for state, filename in zip(("assigned", "unassigned"), OF_TABLES[1:]):
        with (folder/filename).open(encoding="utf-8-sig") as f:
            header = f.readline().rstrip("\r\n").split("\t")
            need(len(header) == len(codes)+1 and set(header) == set(codes) | {"Orthogroup"},
                 "Unexpected assignment columns")
        for i, row in enumerate(rows(folder/filename)):
            if i % 4096 == 0:
                check()
            gid = row["Orthogroup"]
            counts = []
            need(re.fullmatch(r"OG[0-9]+", gid), "Invalid orthogroup ID")
            for code in codes:
                members = [p.strip() for p in row[code].split(",")] if row[code] else []
                counts.append(len(members))
                for tid in members:
                    changed = db.execute("""UPDATE member SET grp=?,state=?
                        WHERE code=? AND tool=? AND state IS NULL""",
                        (gid if state == "assigned" else "NA", state, code, tid)).rowcount
                    need(changed == 1, "Unknown or repeated OrthoFinder member / 成员未知或重复")
            if state == "assigned":
                changed = db.execute("UPDATE counts SET reconciled=1 WHERE gid=? AND counts=? AND reconciled=0",
                                     (gid, json.dumps(counts))).rowcount
                need(changed == 1, "OrthoFinder membership or count mismatch / 成员表与计数不符")
            else:
                need(sum(counts) > 0, "Empty unassigned row")
    need(not db.execute("SELECT 1 FROM counts WHERE reconciled=0 LIMIT 1").fetchone(),
         "Missing OrthoFinder group / 缺少群成员")


def _collect(work, raw, filename):
    found = list(work.rglob(filename))
    need(len(found) == 1 and found[0].is_file() and not found[0].is_symlink()
         and found[0].resolve().is_relative_to(work.resolve()) and 0 < found[0].stat().st_size < GiB,
         "Missing, ambiguous or oversized tool table / 工具表缺失、重名或超限")
    shutil.copyfile(found[0], raw/filename)
    return found[0].parent


def _cluster(run, work, db, codes, check):
    raw = run.out/"raw"
    raw.mkdir()
    if run.settings["cluster_engine"] == "orthofinder":
        traced_orthofinder(run, orthofinder_args(run.threads), cwd=work)
        need(len({_collect(work/"proteomes", raw, name) for name in OF_TABLES}) == 1,
             "OrthoFinder output folders disagree")
        _orthogroups(db, raw, codes, check)
    else:
        shutil.copyfile(run.out/"representatives.faa", work/"representatives.faa")
        run.run("mmseqs2", mmseqs_args(run.threads), cwd=work, expect=("clusters_cluster.tsv",))
        _collect(work, raw, "clusters_cluster.tsv")
        _mmseqs(db, raw/"clusters_cluster.tsv", check)


def _reconcile(db, totals):
    need(not db.execute("SELECT 1 FROM member WHERE state IS NULL LIMIT 1").fetchone(),
         "Lost cluster members / 丢失聚类成员")
    require(db.execute("SELECT 1 FROM groups LIMIT 1").fetchone(), "no_groups",
            "No non-empty groups / 没有非空群，不能交接")
    counts = {(c, s): n for c, s, n in db.execute("SELECT code,state,count(*) FROM member GROUP BY code,state")}
    for code, d in totals.items():
        assigned = counts.get((code, "assigned"), 0)
        unassigned = counts.get((code, "unassigned"), 0)
        need(assigned + unassigned == d["selected"] > 0, "Per-material conservation failed / 代表数不守恒")
        d.update(assigned=assigned, unassigned=unassigned, unassigned_fraction=round(unassigned/d["selected"], 8))
    db.execute("CREATE INDEX IF NOT EXISTS by_group ON member(grp,code)")


def grouped(db, codes):
    for gid, in db.execute("SELECT gid FROM groups ORDER BY gid"):
        tally = dict(db.execute("SELECT code,count(*) FROM member WHERE grp=? GROUP BY code", (gid,)))
        need(tally and tally.keys() <= set(codes), "Empty group or unknown material")
        yield gid, [tally.get(c, 0) for c in codes]


def cells(totals, codes, counts):
    copies = ["NA" if totals[c]["unresolved"] else str(v) for c, v in zip(codes, counts)]
    pav = ["1" if v else "NA" if totals[c]["unresolved"] else "0" for c, v in zip(codes, counts)]
    return copies, pav


def _matrices(out, db, totals, check):
    codes = list(totals)
    fields = ["group_id", *codes]
    usable, affected = Counter(copies=0, presence=0), Counter()
    n = 0
    with table(out/"assignments.tsv", ASSIGN_COLUMNS) as assignments, \
            table(out/"pan_map.tsv", ["gene_id", "group_id"]) as mapping:
        for item in db.execute("SELECT code,pid,tool,state,grp FROM member ORDER BY pid"):
            assignments(*item)
            if item["state"] == "assigned":
                mapping(item["pid"], item["grp"])
    with table(out/"observed_counts.tsv", fields) as observed, table(out/"GeneCount.tsv", fields) as copy, \
            table(out/"PAV.tsv", fields) as presence:
        for n, (gid, counts) in enumerate(grouped(db, codes), 1):
            if n % 1024 == 1:
                check()
            copies, pav = cells(totals, codes, counts)
            observed(gid, *counts)
            copy(gid, *copies)
            presence(gid, *pav)
            usable["copies"] += "NA" not in copies
            usable["presence"] += "NA" not in pav
            affected.update(c for c, v in zip(codes, pav) if v == "NA")
    for c in codes:
        totals[c].update(affected_count_cells=n if totals[c]["unresolved"] else 0, affected_pav_cells=affected[c])
    return dict(groups=n, columns=codes, materials=totals, strict_complete=dict(usable))


def execute(run, work, check):
    engine = run.settings["cluster_engine"]
    with database(work/"assign.sqlite") as db:
        _member_index(db)
        run.notify("extract")
        totals = _extract(run, work, db, check)
        exact_bytes = sum(p.stat().st_size for p in run.out.iterdir() if p.is_file())
        min_assignments = 30 * sum(m["selected"] for m in totals.values())
        require(exact_bytes + min_assignments < GiB, "result_size",
                "Minimum audit and membership output exceeds 1 GiB / 审计和成员表最少回传量超限，请离线评估")
        run.notify("cluster")
        _cluster(run, work, db, list(totals), check)
        run.notify("reconcile")
        _reconcile(db, totals)
        summary = _matrices(run.out, db, totals, check)
        summary.update(cluster_engine=engine, group_method=METHODS[engine], selector=run.settings["selector"])
        _save_materials(run.out, run.settings["materials"], totals, run.settings["inputs"])
        save(run.out/"summary.json", summary)
        run.stats.update(groups=summary["groups"], representatives=sum(i["selected"] for i in totals.values()))
