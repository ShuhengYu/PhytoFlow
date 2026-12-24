"""Joint family discovery and collinearity. Protein labels are local, stable and collision-free."""
from __future__ import annotations

from collections import Counter, defaultdict
from contextlib import ExitStack
import gzip
import hashlib
import json
import math
import re
import statistics

if __package__:
    from .sequences import AA, DNA, NAME, alignment, backtranslate, codon_reason, save_fasta, table, valid_tree, write
    from .tools import hash_file, need, save
else:
    from sequences import AA, DNA, NAME, alignment, backtranslate, codon_reason, save_fasta, table, valid_tree, write
    from tools import hash_file, need, save

TAXON = ("species", "accession", "assembly_version", "annotation_version")
KEY = TAXON + ("gene_id",)


def label(x):
    need(isinstance(x, str) and x and x == x.strip() and len(x) <= 256
         and not re.search(r"[\x00-\x1f]", x), "Missing or invalid member identifier")
    return x


def records(path):
    with gzip.open(path, "rb") as src:
        total = 0
        while line := src.readline(2**20):
            total += len(line)
            need(len(line) < 2**20 and total <= 2**31, "Sequence record or project is too large")
            record = json.loads(line)
            need(isinstance(record, dict), "Expected a gene record per line")
            yield record


def reference_status(project, row):
    # The application sets origin while staging, independent of any uploaded claim.
    if project.get("origin") != "verified_example":
        return "unverified"
    return row.get("reference_check", "unverified")


def validate_taxa(taxa, mode):
    need(mode in {"cross_species","within_species"}, "Unknown family mode")
    need(isinstance(taxa,list) and 2 <= len(taxa) <= 26 and
         all(isinstance(t,dict) and all(k in t for k in (*TAXON, "code")) for t in taxa),
         "Select 2–26 assemblies with complete identifiers / 需提供 2–26 份完整标识的组装")
    def canon(value):
        v = " ".join(label(value).casefold().split())
        need(v not in {"na","n/a",".","unknown","null","nan"}, "Missing assembly identity / 组装标识不可缺失")
        return v
    keys = [tuple(canon(t[k]) for k in TAXON) for t in taxa]
    need(len(set(keys)) == len(taxa), "Duplicate assembly identity / 重复组装标识")
    need(len({label(t["code"]).casefold() for t in taxa}) == len(taxa) and
         all(NAME.fullmatch(t["code"]) for t in taxa), "Duplicate or invalid taxon code / 材料代码重复或无效")
    n_species = len({key[0] for key in keys})
    if mode == "within_species":
        need(n_species == 1 and len({key[1] for key in keys}) == len(keys),
             "Use one species with distinct accessions / 种内模式需要同一物种的不同材料，版本不能替代材料")
    else:
        need(n_species >= 2, "Joint analysis requires at least two species / 种间模式至少需要两个物种")


def identify(run):
    info = json.loads((run.inputs / "project.json").read_bytes())
    species = info["species"]
    need(info["format"] == "phytoflow.family/1" and 2 <= len(species) <= 26,
         "Select between 2 and 26 assemblies")
    mode = run.settings.get("family_mode","cross_species")
    need(info.get("family_mode", mode) == mode, "Project and task modes disagree / 项目模式不符")
    validate_taxa(species, mode)
    relation = ("accession_homology_candidate" if mode=="within_species" else "between_assembly_homology_candidate")
    run.stats.update(family_mode=mode, relationship=relation)
    table(run.out / "assembly_scope.tsv", [
        {**{k:t[k] for k in ("code",*TAXON)}, "family_mode":mode,"relationship":relation}
        for t in species])
    threshold = run.settings["evalue"]
    profile = run.inputs / "family.hmm"
    hdr = profile.read_text(encoding="ascii")
    need(hdr.startswith("HMMER3/") and hdr.splitlines().count("//") == 1 and "amino" in hdr, "One amino HMM profile required")
    out = run.out
    domains, members, proteins, cds, mappings = [], [], {}, {}, {}
    summary = {}
    with ExitStack() as stack:
        genome = stack.enter_context((out / "genome.faa").open("w", encoding="ascii", newline="\n"))
        gff = stack.enter_context((out / "blocks.gff").open("w", encoding="ascii", newline="\n"))
        matrix = stack.enter_context((out / "identities.tsv").open("w", encoding="utf-8", newline="\n"))
        matrix.write("member_id\tcode\t" + "\t".join(KEY) + "\ttranscript_id\tprotein_id\tchrom\tblock_chrom\tstart\tend\tstrand\n")
        for no, taxon in enumerate(species):
            code = taxon["code"]
            need(NAME.fullmatch(code), "Use short alphanumeric taxon codes")
            path = run.inputs / (code + ".jsonl.gz")
            need(taxon["records"] == path.name and hash_file(path) == taxon["records_sha256"],
                 f"Invalid sequence input for {code}")
            prefix = chr(65+no)*2
            seen, chrom = set(), {}
            ids = []
            with (out / f"{code}.faa").open("w", encoding="ascii", newline="\n") as fa:
                for i, row in enumerate(records(path), 1):
                    gid = label(row["gene_id"])
                    need(gid not in seen and i <= 500000, f"Duplicate gene ID or too many genes in {code}: {gid}")
                    seen.add(gid)
                    pid, tid = label(row.get("protein_id") or "NA"), label(row["tx_id"])
                    seq, s, left, right, strand = row["protein"], label(row["chrom"]), row["start"], row["end"], row["strand"]
                    need(AA.fullmatch(seq) and len(seq) <= 100000, f"Invalid protein {gid}")
                    need(type(left) is type(right) is int and 1 <= left <= right <= 2147483647 and strand in ("+", "-"),
                         f"Check coordinates for {gid}")
                    mid = f"{prefix}{i:06d}"
                    ids.append(mid)
                    cname = chrom.setdefault(s, f"{prefix}{len(chrom)+1:04d}")
                    dna = row.get("cds", "")
                    need((not dna or DNA.fullmatch(dna)) and (not row.get("promoter") or DNA.fullmatch(row["promoter"])),
                         f"Invalid DNA in {gid}")
                    mappings[mid] = (code, gid)
                    for f in (genome, fa):
                        f.write(f">{mid}\n{seq}\n")
                    gff.write(f"{cname}\t{mid}\t{left}\t{right}\n")
                    fields = [mid, code, *(taxon[k] for k in TAXON), gid, tid, pid, s, cname, str(left), str(right), strand]
                    matrix.write("\t".join(fields) + "\n")
            need(ids, f"Empty proteome {code}")
            result = f"{code}.domains"
            run.run("hmmsearch", ["--noali", "--cpu", run.threads, "--seed", run.seed, "-E", threshold,
                                  "--domtblout", result, "../inputs/family.hmm", f"{code}.faa"],
                    seed=run.seed, expect=[result])
            hits = defaultdict(list)
            for line in (out / result).read_text(encoding="utf-8").splitlines():
                if not line.strip() or line.startswith("#"):
                    continue
                r = line.split()
                if float(r[6]) > threshold or float(r[12]) > threshold:
                    continue
                mid = r[0]
                need(mappings[mid][0] == code, "HMMER identifier not in input")
                hit = dict(member_id=mid, code=code, gene_id=mappings[mid][1], domain=r[3], accession=r[4],
                           full_evalue=r[6], i_evalue=r[12], score=r[13], hmm_start=r[15], hmm_end=r[16],
                           aa_start=r[17], aa_end=r[18], envelope_start=r[19], envelope_end=r[20])
                domains.append(hit)
                hits[mid].append(hit)
            summary[code] = dict(proteome=len(ids), members=len(hits), domains=sum(map(len, hits.values())))
            need(hits, f"No passing members in {code}. Inspect the profile, database and threshold / 未检出合格成员")
            need(len(hits) + len(proteins) <= 3000, "Family too large for joint desktop analysis (3000 members)")
            for mid, row in zip(ids, records(path), strict=True):
                if mid not in hits:
                    continue
                proteins[mid], cds[mid] = row["protein"], row.get("cds") or ""
                ident = {key: taxon[key] for key in TAXON}
                members.append(dict(member_id=mid, code=code, **ident, gene_id=row["gene_id"],
                                    transcript_id=row["tx_id"], protein_id=row.get("protein_id") or "NA",
                                    chrom=row["chrom"], start=row["start"], end=row["end"], strand=row["strand"],
                                    reference_check=reference_status(info, row), domains=len(hits[mid]),
                                    i_evalue=min(float(r["i_evalue"]) for r in hits[mid]),
                                    codon_status=codon_reason(cds[mid], proteins[mid]),
                                    promoter=row.get("promoter", ""), exon_source=row.get("exon_source", "unknown"),
                                    exons=row.get("exon_intervals", []), cds_intervals=row.get("cds_intervals", [])))
    save(out / "features.json", members)
    table(out / "members.tsv", [{k:v for k,v in m.items() if k not in {"promoter", "exons", "cds_intervals"}}
                                for m in members])
    table(out / "domains.tsv", domains)
    save_fasta(out / "members.faa", proteins)
    run.stats.update(taxa=summary, members=len(members), domains=len(domains),
                     codon_status=dict(Counter(m["codon_status"] for m in members)),
                     threshold=threshold, profile_sha256=hash_file(profile), source=info.get("source", "user"))
    return proteins, cds, mappings


def trees(run, proteins):
    p = run.out
    # Fix iteration order for this joint alignment, irrespective of the search thread budget.
    run.run("mafft", ["--auto", "--thread", 1, "members.faa"],
            output=p / "joint.afa", expect=["joint.afa"])
    aln = alignment(p / "joint.afa", proteins, proteins)
    trim = run.settings.get("trim_occupancy")
    rule = ["-automated1"] if trim is None else ["-gt", trim]
    run.run("trimal", ["-in", "joint.afa", "-out", "trimmed.afa", *rule], expect=["trimmed.afa"])
    run.stats["trimming"] = rule
    trimmed = alignment(p / "trimmed.afa", proteins)
    need(all(s.strip("-") for s in trimmed.values()), "A member has no aligned sites after trimming")
    run.run("FastTree", ["-seed", run.seed, "trimmed.afa"], seed=run.seed,
            output=p / "fasttree.nwk", expect=["fasttree.nwk"])
    valid_tree(p / "fasttree.nwk", proteins)
    run.run("iqtree", ["-s", "trimmed.afa", "-st", "AA", "-m", "LG+G4", "-nt", run.threads, "-seed", run.seed,
                       "-pre", "joint", "-keep-ident"] + (["-fast"] if run.settings["fast_tree_search"] else []),
            seed=run.seed, expect=["joint.treefile", "joint.iqtree"])
    valid_tree(p / "joint.treefile", proteins)
    run.stats.update(aligned_sites=len(next(iter(aln.values()))), retained_sites=len(next(iter(trimmed.values()))),
                     tree_leaves=len(proteins), iqtree_search="fast" if run.settings["fast_tree_search"] else "standard")
    return aln


def blast(run, mappings):
    run.run("blastp", ["-query", "members.faa", "-subject", "members.faa", "-evalue", run.settings["evalue"],
                       "-max_hsps", 1, "-max_target_seqs", 3000, "-outfmt", 6, "-out", "homology.tsv"],
            expect=["homology.tsv"])
    best = {}
    for line in (run.out / "homology.tsv").read_text().splitlines():
        q, s, *fields = line.split("\t")
        if mappings[q][0] == mappings[s][0]:
            continue
        value = (-float(fields[-1]), float(fields[-2]), s)
        group = q, mappings[s][0]
        best[group] = min(best.get(group, value), value)
    pairs = {tuple(sorted((q, x[2]))) for (q, _), x in best.items()
             if best.get((x[2], mappings[q][0]), (None, None, None))[2] == q}
    table(run.out / "reciprocal.tsv", [dict(left=l, right=r, left_gene=mappings[l][1], right_gene=mappings[r][1])
                                       for l, r in sorted(pairs)], ["left", "right", "left_gene", "right_gene"])
    run.stats["reciprocal_pairs"] = len(pairs)
    return pairs


def blocks(run, mappings, proteins):
    out = run.out
    run.run("diamond", ["makedb", "--in", "genome.faa", "--db", "genome", "--threads", run.threads],
            expect=["genome.dmnd"])
    run.run("diamond", ["blastp", "-d", "genome", "-q", "genome.faa", "-o", "genome.hits",
                         "--threads", run.threads, "--max-target-seqs", 25, "--evalue", "1e-5",
                         "--outfmt", 6, "--block-size", "0.4", "--index-chunks", 4], expect=["genome.hits"])
    retained, seen = 0, Counter()
    with (out / "genome.hits").open() as raw, (out / "blocks.blast").open("w", newline="\n") as dest:
        for line in raw:
            q, s, _ = line.split("\t", 2)
            target = mappings[s][0]
            if mappings[q][0] != target and seen[q, target] < 5:
                dest.write(line)
                retained += 1
                seen[q, target] += 1
    need(retained > 0, "No between-assembly DIAMOND hits at 1e-5 / 组装间未检出合格命中")
    run.run("MCScanX", ["blocks", "-b", 2, "-s", 5, "-m", 25, "-e", "1e-5"],
            expect=["blocks.collinearity"])
    current = None
    pairs = set()
    data = []
    for line in (out / "blocks.collinearity").read_text().splitlines():
        start = re.match(r"## Alignment\s+(\d+):", line)
        if start:
            current = int(start[1])
        if not line.strip() or line.startswith("#"):
            continue
        head, q, s, ev = line.split("\t")
        need(current is not None and mappings[q][0] != mappings[s][0], "Check collinearity identifiers")
        family = q in proteins and s in proteins
        if family:
            pairs.add(tuple(sorted((q, s))))
        data.append(dict(block=current, left=q, right=s, left_gene=mappings[q][1], right_gene=mappings[s][1],
                         family=int(family), evalue=ev.strip()))
    table(out / "anchors.tsv", data, ["block", "left", "right", "left_gene", "right_gene", "family", "evalue"])
    run.stats.update(diamond_cross_hits=retained, collinear_blocks=len({r["block"] for r in data}),
                     anchors=len(data), family_anchor_pairs=len(pairs))
    return pairs


def yn_value(path):
    # 2YN.dS and 2YN.dN are lower-triangle matrices, not the NG86 section in the report.
    lines = [l.split() for l in path.read_text().strip().splitlines() if l.strip()]
    need(len(lines) == 3 and lines[0] == ["2"] and lines[1] == ["seq1"] and lines[2][0] == "seq2"
         and len(lines[2]) == 2, f"Unexpected YN00 matrix {path.name}")
    value = float(lines[2][1])
    return value if math.isfinite(value) and value >= 0 else None


def rates(run, pairs, codons, kind):
    picked = []
    review = []
    for q, s in sorted(pairs, key=lambda t: hashlib.sha256(f"{run.seed}|{t[0]}|{t[1]}".encode()).digest()):
        reason = "sampled"
        n = None
        if q not in codons or s not in codons:
            reason = "ineligible_cds"
        else:
            both = [(codons[q][i:i+3], codons[s][i:i+3]) for i in range(0, len(codons[q]), 3)
                    if "-" not in codons[q][i:i+3] + codons[s][i:i+3]]
            n = len(both)
            if n < 30:
                reason = "fewer_than_30_shared_codons"
            elif len(picked) >= run.settings["max_pairs"]:
                reason = "outside_sample"
            else:
                picked.append((q, s, both))
        review.append(dict(left=q, right=s, basis=kind, shared_codons=n if n is not None else "NA", status=reason))
    table(run.out / "pair_scope.tsv", review, ["left", "right", "basis", "shared_codons", "status"])
    need(picked, f"No eligible {kind} pairs for yn00. Check pair_scope.tsv. No surrogate pairs were used.")
    rows = []
    for j, (q, s, both) in enumerate(picked, 1):
        folder = run.out / "yn00" / f"pair{j:04}"
        folder.mkdir(parents=True)
        left, right = ("".join(x) for x in zip(*both))
        write(folder / "pair.phy", f"2 {len(left)}\nseq1  {left}\nseq2  {right}\n")
        write(folder / "yn00.ctl", "seqfile = pair.phy\noutfile = result.txt\nverbose = 1\n"
              "icode = 0\nweighting = 0\ncommonf3x4 = 0\n")
        run.run("yn00", ["yn00.ctl"], cwd=folder, expect=["2YN.dS", "2YN.dN", "result.txt"])
        ks, ka = yn_value(folder / "2YN.dS"), yn_value(folder / "2YN.dN")
        ok = ks is not None and 0 < ks < 3 and ka is not None
        status = ("invalid_distance" if ka is None or ks is None else
                  "zero_Ks" if ks == 0 else "Ks_ge_3" if ks >= 3 else "finite")
        rows.append(dict(pair=j, left=q, right=s, basis=kind, codons=len(both),
                         Ka=ka if ka is not None else "NA", Ks=ks if ks is not None else "NA",
                         Ka_Ks=ka/ks if ok else "NA", status=status))
    table(run.out / "yn00.tsv", rows)
    valid = [x for x in rows if x["status"] == "finite"]
    run.stats.update(yn00_basis=kind, pair_universe=len(pairs), yn00_pairs=len(rows), finite_pairs=len(valid),
                     median_Ks=statistics.median(r["Ks"] for r in valid) if valid else None,
                     median_ratio=statistics.median(r["Ka_Ks"] for r in valid) if valid else None)


def family(run):
    proteins, cds, mapping = identify(run)
    need(len(proteins) >= 4, "Need at least four joint tree tips")
    reciprocal = blast(run, mapping)
    aligned = trees(run, proteins)
    codons = backtranslate(run, run.out, proteins, cds, aligned)
    if run.settings["task"] == "family":
        pairs = blocks(run, mapping, proteins)
        rates(run, pairs, codons, "MCScanX")
    else:
        rates(run, reciprocal, codons, "reciprocal_BLASTP")
