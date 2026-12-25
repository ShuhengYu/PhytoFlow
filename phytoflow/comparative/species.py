"""Independent orthology, family expansion and dating tasks on source-declared inputs."""
from __future__ import annotations

from collections import defaultdict
import gzip
import json
import re
import os
import sys
import shutil

if __package__:
    from phytoflow.evolution.worker import Runner, check_time_tree, need
    from .sequences import NAME, AA, alignment, backtranslate, codon_reason, read_table, save_fasta, table, write
else:
    from evo_worker import Runner, check_time_tree, need
    from sequences import NAME, AA, alignment, backtranslate, codon_reason, read_table, save_fasta, table, write


class RecordedEvolution(Runner):
    """Use existing evolution matrix validators, diagnostics and branch reconciliation."""

    def __init__(self, rec, engine, keys, selection=None):
        super().__init__(dict(engine=engine, parameters={k: rec.settings[k] for k in keys},
                              selection=selection or {}))
        self.rec = rec
        self.out = rec.out / engine
        self.out.mkdir()

    def command(self, args, step, cwd=None):
        seed = None
        if args[0] == "mcmctree":
            seed = int((cwd / "mcmctree.ctl").read_text().splitlines()[0].split("=")[1])
        self.rec.run(args[0], args[1:], cwd=cwd or self.out, seed=seed)


def panel(run, taxa):
    loci = defaultdict(dict)
    seen = set()
    for row in read_table(run.inputs / "orthologs.tsv"):
        locus, code, pid = row["locus_id"], row["code"], row["protein_id"]
        need(re.fullmatch("[a-zA-Z0-9_.-]{1,80}", locus) and code in taxa and code not in loci[locus]
             and re.fullmatch(r"[a-zA-Z0-9_][a-zA-Z0-9_.-]{0,127}", pid) and (code, pid) not in seen,
             "Check ortholog, taxon and protein identifiers")
        need(AA.fullmatch(row["protein"]) and codon_reason(row["cds"], row["protein"]) == "eligible",
             f"Protein/CDS mismatch {locus}/{code}")
        seen.add((code, pid))
        loci[locus][code] = row
    need(0 < len(loci) <= 5000 and all(set(v) == taxa for v in loci.values()), "Incomplete ortholog panel")
    return loci


def traced_orthofinder(run, args, *, cwd=None):
    """Record the actual dependency argv. Do not claim an installed version was used if PATH was overridden."""
    if os.name != "posix":
        run.run("orthofinder", args, cwd=cwd)
        run.stats["dependency_trace"] = "OrthoFinder native log only; child commands not independently verified"
        return
    interp = shutil.which("python3", path=run.env["PATH"]) if getattr(sys, "frozen", False) else sys.executable
    need(interp and not any(c.isspace() for c in interp), "A Python 3 interpreter is needed to record OrthoFinder dependencies")
    folder = run.root / "trace-bin"
    folder.mkdir(mode=0o700)
    records = run.log / "orthofinder_commands"
    records.mkdir()
    for tool in ("diamond", "mcl", "fastme"):
        binary = run.tools[tool]["path"]
        shim = folder / tool
        content = (
            f"#!{interp} -I\nimport json,os,sys,time,tempfile\n"
            f"argv=[{binary!r}]+sys.argv[1:]\n"
            f"with tempfile.NamedTemporaryFile(mode='w',suffix='.json',dir={str(records)!r},delete=False) as f:\n"
            f" json.dump(dict(tool={tool!r},argv=argv,cwd=os.getcwd(),time=time.time()),f)\n"
            "os.execv(argv[0],argv)\n"
        )
        write(shim, content)
        shim.chmod(0o700)
    previous = run.env["PATH"]
    run.env["PATH"] = str(folder) + os.pathsep + previous
    try:
        run.run("orthofinder", args, cwd=cwd)
    finally:
        run.env["PATH"] = previous
    calls = [json.loads(p.read_bytes()) for p in records.glob("*.json")]
    counts = {k:sum(c["tool"] == k for c in calls) for k in ("diamond", "mcl", "fastme")}
    run.stats["dependency_trace"] = counts
    need(all(counts.values()), "OrthoFinder changed dependency PATH. Use an environment which preserves PATH and rerun.")


def proteome(path):
    """Stream one ordinary protein FASTA. Descriptions never enter executable arguments."""
    with gzip.open(path, "rb") as stream:
        total = 0
        pid = ""
        seq = bytearray()
        while raw := stream.readline(2**20):
            total += len(raw)
            need(total <= 2*1024**3 and len(raw)<2**20, "Protein FASTA exceeds the input limits")
            if raw.startswith(b">"):
                if pid:
                    yield pid, bytes(seq).decode("ascii").removesuffix("*")
                header = raw[1:].split(None,1)
                need(header and len(header[0])<=500, "Protein identifier missing or too long")
                pid = header[0].decode("utf-8")
                need(not re.search(r"[\x00-\x1f]", pid), "Invalid protein identifier")
                seq.clear()
            elif raw.strip():
                need(pid, "Protein sequence without an identifier")
                seq.extend(raw.strip().upper())
                need(len(seq)<=100001, "A protein exceeds 100,000 residues")
        if pid:
            yield pid, bytes(seq).decode("ascii").removesuffix("*")


def assignments(folder, taxa, proteins, matrix, dest):
    """Match every taxon–ID pair against OrthoFinder, including singleton/unassigned records."""
    counts = {r["Orthogroup"]:r for r in matrix}
    need(len(matrix) == len(counts), "Duplicate orthogroup")
    seen, groups = set(), set()
    assigned = 0
    with dest.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("code\tprotein_id\ttool_id\tstatus\torthogroup\n")
        for status, filename in (("assigned","Orthogroups.tsv"),("unassigned","Orthogroups_UnassignedGenes.tsv")):
            for row in read_table(folder / filename):
                need(set(row) == taxa | {"Orthogroup"}, "Unexpected assignment columns")
                group = row["Orthogroup"]
                if status == "assigned":
                    need(group in counts and group not in groups, "Assignment and count rows differ")
                    groups.add(group)
                for code in sorted(taxa):
                    members = [p.strip() for p in row[code].split(",") if p.strip()]
                    if status == "assigned":
                        need(len(members)==int(counts[group][code]), "Orthogroup count mismatch")
                        assigned += len(members)
                    for pid in members:
                        key = (code,pid)
                        need(key in proteins and key not in seen, "Unknown or repeated protein assignment")
                        seen.add(key)
                        og = group if status=="assigned" else "NA"
                        fh.write(f"{code}\t{proteins[key]}\t{pid}\t{status}\t{og}\n")
    need(seen==proteins.keys() and groups==counts.keys(), "Not all supplied proteins are accounted for")
    return assigned


def orthology(run, taxa, loci, direct):
    root = run.out / "proteomes"
    root.mkdir()
    proteins, quantities = {}, {}
    for i,code in enumerate(sorted(taxa)):
        found = set()
        entries = (proteome(run.inputs / (code + ".faa.gz")) if direct else
                   ((v[code]["protein_id"],v[code]["protein"]) for v in loci.values()))
        with (root/(code+".fa")).open("w", encoding="ascii", newline="\n") as out:
            for j,(pid,seq) in enumerate(entries,1):
                need(pid not in found and j<=500000 and len(proteins)<1000000,
                     f"Duplicate protein ID or input limit exceeded in {code}")
                need(AA.fullmatch(seq) and len(seq)<=100000, f"Check protein {code}/{pid}")
                found.add(pid)
                label = f"P{i:03d}_{j:06d}" if direct else pid
                proteins[code,label] = pid
                out.write(f">{label}\n{seq}\n")
        need(found, f"Empty proteome {code}")
        quantities[code] = len(found)
    traced_orthofinder(run, ["-f", "proteomes", "-t", run.threads, "-a", 1, "-S", "diamond"])
    outputs = list(root.rglob("Orthogroups.GeneCount.tsv"))
    need(len(outputs) == 1, "No unique OrthoFinder gene-count table. Check logs and dependencies.")
    matrix = list(read_table(outputs[0]))
    need(matrix and set(matrix[0]) == taxa | {"Orthogroup", "Total"}, "OrthoFinder taxon mismatch")
    need(all(sum(int(r[t]) for t in taxa) == int(r["Total"]) for r in matrix), "Unexpected orthogroup totals")
    assigned = assignments(outputs[0].parent,taxa,proteins,matrix,run.out/"assignments.tsv")
    need(0 < assigned <= len(proteins), "Invalid number of assigned proteins")
    table(run.out / "orthogroups.tsv", matrix)
    run.stats["orthology"] = dict(groups=len(matrix), proteins=len(proteins), assigned=assigned,
                                  unassigned=len(proteins)-assigned, per_species=quantities,
                                  single_copy=sum(all(r[t]=="1" for t in taxa) for r in matrix),
                                  scope="Supplied protein FASTA files" if direct else "Supplied marker panel only",
                                  input="proteomes" if direct else "marker_panel")


def dating(run, meta, taxa, loci):
    selection = dict(calibrations=meta["calibrations"], ma_per_unit=meta["time_unit_ma"])
    runner = RecordedEvolution(run, "dates", ["seed", "burnin", "samples", "thin", "prior_check"], selection)
    aligned = []
    for i, (locus, rec) in enumerate(loci.items(), 1):
        folder = runner.out / f"locus_{i:04}"
        folder.mkdir()
        proteins = {k: rec[k]["protein"] for k in sorted(taxa)}
        cds = {k: rec[k]["cds"] for k in sorted(taxa)}
        save_fasta(folder / "peptides.fa", proteins)
        run.run("mafft", ["--auto", "--thread", 1, "peptides.fa"], cwd=folder,
                output=folder / "peptides.afa", expect=["peptides.afa"])
        aln = alignment(folder / "peptides.afa", taxa, proteins)
        codons = backtranslate(run, folder, proteins, cds, aln)
        aligned.extend(dict(locus=locus, taxon=k, sequence=codons[k]) for k in sorted(taxa))
    table(runner.out / "aligned.phy", aligned)
    write(runner.out / "calibrated.tre", (run.inputs / "calibrated.tre").read_text(encoding="ascii"))
    runner.dates()
    run.stats["dating"] = dict(runner.stats, notes=runner.notes, scope="Separate loci in one DNA partition",
                               ma_per_unit=meta["time_unit_ma"])


def expansion(run, meta, taxa):
    tree = meta["count_tree"]
    need(check_time_tree(tree) == taxa, "Time tree and family counts use different taxa")
    runner = RecordedEvolution(run, "cafe", ["threads"])
    write(runner.out / "time.nwk", tree.strip() + "\n")
    with (runner.out / "families.tsv").open("w", encoding="utf-8", newline="\n") as dest:
        ordered = sorted(taxa)
        dest.write("Desc\tFamily ID\t" + "\t".join(ordered) + "\n")
        for row in read_table(run.inputs / "counts.tsv"):
            need(set(row) == taxa | {"family_id"} and re.fullmatch(r"[a-zA-Z0-9_.-]{1,160}", row["family_id"]),
                 "Check family IDs and species columns")
            need(all(re.fullmatch("[0-9]{1,5}", row[k]) and int(row[k]) <= 5000 for k in ordered),
                 "Missing or out-of-range counts. Resolve them before CAFE5.")
            dest.write("(null)\t" + row["family_id"] + "\t" + "\t".join(row[k] for k in ordered) + "\n")
    runner.cafe()
    run.stats["expansion"] = dict(runner.stats, notes=runner.notes, source=meta["dated_source"])


def species(run):
    meta = json.loads((run.inputs / "project.json").read_bytes())
    taxa = set(meta["taxa"])
    task = run.settings["task"]
    need(meta["format"] == "phytoflow.orthology/1" and 3 <= len(taxa) <= 128
         and all(NAME.fullmatch(t) for t in taxa), "Invalid species panel")
    if task != "expansion":
        direct = meta.get("orthology_input") == "proteomes"
        loci = {} if direct and task == "orthology" else panel(run, taxa)
        if task in ("orthology", "species"):
            orthology(run, taxa, loci, direct)
        if task in ("dating", "species"):
            dating(run, meta, taxa, loci)
    if task in ("expansion", "species"):
        expansion(run, meta, taxa)
