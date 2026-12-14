"""Optional offline marker preparation for a trusted multispecies job kit.

No branch lengths, ages or orthology assignments are inferred here. The input
sources are single-copy root HOGs, complete one-to-one syntenic anchors, or both.
Only the original, unfiltered family matrix is appropriate for family-size models.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from collections import Counter
from itertools import combinations, product
from pathlib import Path

if __package__:
    from . import family_cli as batch
    from . import worker
else:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import run_analysis as worker
    import run_family as batch

ensure = batch.ensure
BASES = "TCAG"
CODE = dict(
    zip(map("".join, product(BASES, repeat=3)), "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
)
AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
WARNING = (
    "Selection for complete, conserved anchors is biased. Check orthology, taxon coverage, "
    "tree discordance and rate models independently. Never fit CAFE5 to this marker subset."
)


def single_copy(path, taxa):
    """Let the same validator used by CAFE check root level, membership and IDs."""
    with path.open(encoding="utf-8-sig") as f, open(os.devnull, "w", encoding="utf8") as sink:
        ensure(worker.family_counts(f, sink) == "N0", "Supply the complete root HOG table N0.tsv.")
    out, total = {}, 0
    with path.open(encoding="utf-8-sig") as src:
        names = next(src).rstrip("\r\n").split("\t")[3:]
        ensure(set(taxa) == set(names), "N0 species must match the plan including all outgroups.")
        order = [names.index(t) + 3 for t in taxa]
        for line in src:
            if not line.strip():
                continue
            total += 1
            fields = line.rstrip("\r\n").split("\t")
            members = tuple(fields[j].strip() for j in order)
            if all(g and "," not in g for g in members):
                out[members] = fields[0]
    return out, dict(families=total, single_copy=len(out))


def edges(raw, min_block):
    """Reject competing partners even if they occur in shorter blocks."""
    left, right, large = {}, {}, set()
    remain = n = 0

    def add(mapping, a, b):
        if mapping.setdefault(a, b) != b:
            mapping[a] = None

    for line in raw.decode("utf-8-sig").splitlines():
        if not line.strip():
            continue
        if line.startswith("#"):
            size = re.search(r"\bN=(\d+)", line)
            ensure(not remain and size and line.startswith("# Alignment "), "Malformed WGDI block header.")
            n = remain = int(size[1])
            continue
        cols = line.split()
        ensure(remain > 0 and len(cols) >= 4, "Malformed WGDI anchors.")
        remain -= 1
        a, b = cols[0], cols[2]
        add(left, a, b)
        add(right, b, a)
        if n >= min_block:
            large.add((a, b))
    ensure(not remain and left, "Incomplete WGDI blocks.")
    return {a: b for a, b in left.items() if b and right[b] == a and (a, b) in large}


def intersect(taxa, ingroup, graphs, read=None, *, audit=None, policy="require", singletons=None):
    """Join the pivot's neighborhood first, then test one additional edge at a time.

    Graphs are oriented by the order of taxa, with ingroup taxa first. All
    ingroup pairs and each ingroup × outgroup edge are mandatory. Additional
    edges between outgroups are constraints by default. In audit mode we
    report their effect while retaining the same complete pivot-based set.
    """
    anchor = taxa[0]
    required = {(a, b) for a, b in combinations(taxa, 2) if a in ingroup or b in ingroup}
    for a, b in sorted(required):
        ensure((a, b) in graphs, f"Missing required comparison: {a} × {b}.")
    load = read or graphs.__getitem__
    rows = None
    for t in taxa[1:]:
        links = load((anchor, t))
        if rows is None:
            rows = {g: [g, other] for g, other in links.items() if other}
        else:
            for g in list(rows):
                if links.get(g):
                    rows[g].append(links[g])
                else:
                    del rows[g]
        del links
    ensure(policy in ("require", "audit"), "Unknown outgroup edge policy.")
    for a, b in required:
        if a == anchor:
            continue
        links = load((a, b))
        i, j = taxa.index(a), taxa.index(b)
        for g in list(rows):
            if links.get(rows[g][i]) != rows[g][j]:
                del rows[g]
        del links
    controls = []
    lost = set()
    for a, b in graphs:
        if (a, b) in required:
            continue
        ensure(a not in ingroup and b not in ingroup, "Unexpected comparison orientation.")
        links = load((a, b))
        i, j = taxa.index(a), taxa.index(b)
        absent = other = 0
        for g, genes in rows.items():
            match = links.get(genes[i])
            if match != genes[j]:
                lost.add(g)
                if match is None:
                    absent += 1
                else:
                    other += 1
        controls.append(
            dict(a=a, b=b, no_eligible_link=absent, different_partner=other, consistent=len(rows) - absent - other)
        )
        del links
    if audit is not None:
        audit.update(
            policy=policy,
            required_pairs=len(required),
            comparisons=controls,
            baseline=len(rows),
            all_supplied=len(rows) - len(lost),
        )
        if singletons is not None:
            matched = {g for g, r in rows.items() if tuple(r) in singletons}
            audit.update(single_copy_baseline=len(matched), single_copy_all_supplied=len(matched - lost))
    if policy == "require":
        for g in lost:
            del rows[g]
    result = {}
    for genes in rows.values():
        cols = tuple(genes)
        result[cols] = "SYN_" + batch.checksum(batch.encode([taxa, cols]))[:18]
    ensure(len(set(result.values())) == len(result), "Marker name collision.")
    return result


def archived_links(archive, plan):
    """Bring forward a raw family bundle even after the external worker has changed."""
    ensure(
        archive.is_file() and not archive.is_symlink() and archive.stat().st_size <= 144 * batch.MIB,
        "Use a regular PhytoFlow family ZIP.",
    )
    with zipfile.ZipFile(archive) as z:
        entries = z.infolist()
        ensure(len({f.filename for f in entries}) == len(entries) <= 305, "Repeated or excessive ZIP entries.")

        def read(key, limit):
            entry = z.getinfo(key)
            ensure(
                0 < entry.file_size <= limit and entry.compress_type in (zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED),
                "Oversized or unsupported family input.",
            )
            return z.read(entry)

        manifest = read("project.json", 2 * batch.MIB)
        ensure(batch.checksum(manifest).encode() == read("project.sha256", 128).strip(), "Invalid manifest digest.")
        meta = json.loads(manifest)
        ensure(
            meta.get("schema") == "phytoflow.family-results/1" and meta.get("simulated") is False,
            "Use the raw family result ZIP, not an edited project or simulation.",
        )
        pairs = meta["project"]["pairs"]
        batch.consistent_tools(meta["project"].get("receipts", ()))
        ensure(
            len(pairs) == len(plan["pairs"])
            and all([p["left"], p["right"]] == list(q) for p, q in zip(pairs, plan["pairs"]))
            and set(meta["view"]["outgroups"]) == set(plan["outgroups"]),
            "The taxon roles, comparisons and order must match the original plan.",
        )
        result = {}
        total = 0
        for i, pair in enumerate(pairs, 1):
            if pair["left"] == pair["right"]:
                continue
            k = pair["blocks"]
            ensure(
                re.fullmatch(r"input_\d{3}\.txt", k) and pair["method"] != "blockinfo",
                "Gene IDs are required. Repeat --collect without --compact.",
            )
            raw = read("inputs/" + k, 48 * batch.MIB)
            total += len(raw)
            ensure(
                total <= 96 * batch.MIB and batch.checksum(raw) == meta["sources"][k]["sha256"],
                "Family block size or checksum mismatch.",
            )
            result[i] = raw
        return result


def candidates(home, plan, mode, min_block, archive=None, outgroup_edges="require"):
    taxa = plan["ingroup"] + plan["outgroups"]
    ensure(len(taxa) >= 3, "At least three taxa are needed for a tree.")
    report = {"source": mode, "taxa": taxa, "outgroups": plan["outgroups"], "warning": WARNING}
    ensure(not archive or mode != "hog", "--project requires --source both or synteny.")
    if mode in ("hog", "both"):
        hog = batch.source(home / "inputs", "N0.tsv", True)
        groups, counts = single_copy(hog, taxa)
        report.update(counts, N0_sha256=batch.digest(hog))
    if mode in ("synteny", "both"):
        graphs = {}
        receipts = {}
        environments = []
        report.update(min_block=min_block)
        stored = archived_links(archive, plan) if archive else None
        if stored:
            report["project_sha256"] = batch.digest(archive)
        for i, (x, y) in enumerate(plan["pairs"], 1):
            if x == y:
                continue
            graphs[tuple(sorted((x, y), key=taxa.index))] = i

        def load(pair):
            i = graphs[pair]
            x, y = plan["pairs"][i - 1]
            if stored is not None:
                raw = stored[i]
            else:
                _, _, result, job = batch.run_pair(home, plan, i, "collect")
                environments.append(result)
                key = "blocks.collinearity"
                with zipfile.ZipFile(job) as z:
                    info = z.getinfo("outputs/" + key)
                    ensure(info.file_size <= 48 * batch.MIB, "Split oversized inputs.")
                    raw = z.read(info)
                ensure(batch.checksum(raw) == result["outputs"][key], "Anchor file digest mismatch.")
            graph = edges(raw, min_block)
            receipts[i] = dict(left=x, right=y, unique_links=len(graph), blocks_sha256=batch.checksum(raw))
            return graph if pair == (x, y) else {b: a for a, b in graph.items()}

        audit = {}
        anchors = intersect(
            taxa,
            plan["ingroup"],
            graphs,
            load,
            audit=audit,
            policy=outgroup_edges,
            singletons=groups if mode == "both" else None,
        )
        report["outgroup_edge_audit"] = audit
        batch.consistent_tools(environments)
        report["comparisons"] = [receipts[i] for i in sorted(receipts)]
        report["complete_links"] = len(anchors)
        if mode == "synteny":
            groups = anchors
        else:
            groups = {genes: name for genes, name in groups.items() if genes in anchors}
    ensure(groups, "No complete candidates. Review taxon coverage, identifiers and orthology.")
    ensure(len(groups) <= 1_000_000, "Too many candidate loci.")
    report["candidates"] = len(groups)
    return groups, report


def sequences(path, genes, protein_id=False):
    result = {}
    active = None
    seq = []

    def save():
        if active in genes:
            ensure(active not in result and seq, "Missing sequence or repeated FASTA ID: " + active)
            result[active] = "".join(seq).upper()

    for _, line in worker.annotation_lines(path, fasta_file=True):
        if line.startswith(">"):
            save()
            words = line[1:].split()
            ensure(words, "Missing FASTA ID.")
            tags = re.findall(r"\[protein_id=([^\]]+)\]", line) if protein_id else []
            ensure(len(tags) <= 1, "Ambiguous protein_id.")
            active = tags[0] if tags else words[0]
            seq = []
        else:
            ensure(active is not None, "Expected FASTA header.")
            if active in genes:
                seq.append(line.strip())
    save()
    return result


def checked(pep, cds):
    """Nuclear genetic code only. Never repair a reading frame or impute a base."""
    if not pep or not cds:
        return "missing"
    pep = pep.removesuffix("*")
    if not pep or not set(pep) <= AA:
        return "ambiguous_peptide"
    if len(cds) % 3 or set(cds) - set(BASES):
        return "ambiguous_or_partial_cds"
    if CODE[cds[-3:]] == "*":
        cds = cds[:-3]
    if len(cds) != 3 * len(pep):
        return "length_mismatch"
    codons = [cds[i : i + 3] for i in range(0, len(cds), 3)]
    if "".join(CODE[c] for c in codons) != pep:
        return "translation_mismatch"
    return pep, codons


def aligned(matrix, checked_rows, positions):
    ensure(
        len({len(row) for row in matrix}) == 1 and len(matrix) == len(checked_rows),
        "MAFFT returned incompatible rows.",
    )
    ensure(
        all(row.replace("-", "") == x[0] for row, x in zip(matrix, checked_rows)),
        "MAFFT changed one or more protein records.",
    )
    idx = [0] * len(matrix)
    dna = [[] for _ in matrix]
    keep = []
    for i, col in enumerate(zip(*matrix), 1):
        if "-" not in col:
            keep.append(i)
            for j, (_, codons) in enumerate(checked_rows):
                dna[j].extend(codons[idx[j]][int(p) - 1] for p in positions)
        for j, c in enumerate(col):
            idx[j] += int(c != "-")
    return ["".join(row) for row in dna], keep


def align_once(tmp, records, threads):
    aa = tmp / "proteins.fa"
    aa.write_text("".join(f">T{i:03d}\n{r[0]}\n" for i, r in enumerate(records)), encoding="ascii")
    path = tmp / "aligned.fa"
    names = [f"T{i:03d}" for i in range(len(records))]
    with path.open("wb") as out, (tmp / "mafft.log").open("ab") as log:
        proc = subprocess.run(
            ["mafft", "--quiet", "--auto", "--thread", str(threads), "proteins.fa"],
            cwd=tmp,
            stdin=subprocess.DEVNULL,
            stdout=out,
            stderr=log,
        )
    ensure(not proc.returncode, "MAFFT failed. Check the installed version and sequences.")
    items = list(worker.fasta(path))
    ensure(len(items) == len(names) and set(dict(items)) == set(names), "MAFFT dropped or repeated a sequence.")
    seq = dict(items)
    return [seq[k].upper() for k in names]


def clean(value):
    ensure(not re.search(r"[\x00-\x1f]", value), "Invalid TSV cell.")
    return "'" + value if value.lstrip().startswith(("=", "+", "-", "@")) else value


def proteomes(home, plan):
    """Prepare the exact WGDI gene universe for an independent OrthoFinder run.

    This produces data and a provenance table only. It never infers a species
    tree or substitutes membership from the marker subset for all families.
    """
    warning = (
        "Sequences reflect the coordinate selections, including scaffold restrictions. "
        "Check genome completeness before interpreting copy-number changes."
    )
    report = dict(
        schema="phytoflow.selected-proteomes/1",
        plan_sha256=batch.digest(home / "plan.json"),
        warning=warning,
        species={},
        scripts_sha256={
            k: batch.digest(home / k) for k in ("build_markers.py", "run_family.py", "run_analysis.py")
        },
    )
    with tempfile.TemporaryDirectory(dir=home) as temp:
        dest = Path(temp) / "result"
        fastas = dest / "proteomes"
        fastas.mkdir(parents=True)
        for taxon in plan["ingroup"] + plan["outgroups"]:
            folder = home / "inputs" / taxon
            side = Path(temp) / "coordinates" / taxon
            side.mkdir(parents=True)
            ann = batch.source(folder, "genes.gff", True, True)
            protein = batch.source(folder, "proteins.fa", True, True)
            meta = dict(
                role="ingroup" if taxon in plan["ingroup"] else "outgroup",
                inputs={"genes.gff": batch.digest(ann), "proteins.fa": batch.digest(protein)},
            )
            for optional in ("seqids", "lens"):
                src = batch.source(folder, optional)
                if src:
                    meta["inputs"][optional] = batch.digest(src)
                    shutil.copyfile(src, side / ("a." + optional))
            stats = worker.convert_annotation(ann, side, "a", plan["formats"][taxon])
            ids, _ = worker.validate_gff(side, "a")
            seqs = sequences(protein, ids)
            missing = set(ids) - seqs.keys()
            ensure(not missing, f"{taxon}: {len(missing)} selected proteins absent. Check gene and FASTA IDs.")
            out = fastas / (taxon + ".fa")
            stops = ambiguous = 0
            lengths = set()
            with out.open("x", encoding="ascii", newline="\n") as f:
                for gene in sorted(ids):
                    pep = seqs[gene]
                    stops += int(pep.endswith("*"))
                    pep = pep.removesuffix("*")
                    ensure(
                        re.fullmatch("[A-Z]+", pep),
                        f"{taxon}: {gene} has a gap, internal stop or invalid amino acid.",
                    )
                    lengths.add(len(pep))
                    ambiguous += int(bool(set(pep) - AA))
                    f.write(f">{gene}\n{pep}\n")
            if len(lengths) == 1:
                print(
                    f"Warning: {taxon} proteins all have identical lengths. Verify length normalization in OrthoFinder."
                )
            meta.update(
                genes=len(ids),
                annotation=stats,
                terminal_stops_trimmed=stops,
                distinct_lengths=len(lengths),
                minimum_aa=min(lengths),
                maximum_aa=max(lengths),
                nonstandard_residue_sequences=ambiguous,
                fasta_sha256=batch.digest(out),
                gff_sha256=batch.digest(side / "a.gff"),
                lens_sha256=batch.digest(side / "a.lens"),
            )
            report["species"][taxon] = meta
            print(
                f"{taxon} · {meta['role']} · {len(ids)} proteins · {ambiguous} with non-standard residues",
                flush=True,
            )
        payload = batch.encode(report)
        (dest / "proteomes.json").write_bytes(payload)
        final = home / ("orthofinder_input_" + batch.checksum(payload)[:12])
        if final.exists():
            ensure(
                not final.is_symlink()
                and (final / "proteomes.json").read_bytes() == payload
                and not (final / "proteomes").is_symlink()
                and {p.name for p in (final / "proteomes").iterdir() if p.is_file()}
                == {t + ".fa" for t in report["species"]}
                and all(
                    batch.digest(final / "proteomes" / (t + ".fa")) == item["fasta_sha256"]
                    for t, item in report["species"].items()
                ),
                "Existing proteomes differ. Use a new plan directory.",
            )
        else:
            batch.publish(dest, final)
    print(warning)
    print(f"Review {final.name}/proteomes.json. Input folder for OrthoFinder: {final.name}/proteomes")
    return final


def run(home, args):
    plan = batch.validated(json.loads((home / "plan.json").read_bytes()))
    if getattr(args, "proteomes", False):
        ensure(
            not args.project and not args.source, "Use --proteomes by itself with the original annotation inputs."
        )
        return proteomes(home, plan)
    ensure(args.source, "Choose --source hog, synteny or both.")
    ensure(
        args.source in ("synteny", "hog", "both")
        and 2 <= args.min_block <= 10_000
        and 1 <= args.limit <= 5000
        and 10 <= args.min_aa <= 10_000
        and 1 <= args.threads <= 32
        and args.positions in ("12", "123", "3")
        and 0 < args.min_fraction <= 1,
        "Check limits, threads and retention thresholds.",
    )
    groups, report = candidates(
        home,
        plan,
        args.source,
        args.min_block,
        getattr(args, "project", None),
        getattr(args, "outgroup_edges", "require"),
    )
    outer = report.get("outgroup_edge_audit")
    if outer and outer["comparisons"]:
        print(
            f"Outgroup-only edges ({outer['policy']}) · complete anchor sets "
            f"{outer['baseline']} before, {outer['all_supplied']} after requiring all supplied edges."
        )
    taxa = report["taxa"]
    priority = batch.source(home / "inputs", "keep_markers.txt")
    if priority:
        names = [s.strip() for s in priority.read_text(encoding="utf-8-sig").splitlines() if s.strip()]
        ensure(
            len(names) == len(set(names)) and 0 < len(names) <= args.limit and set(names) <= set(groups.values()),
            "keep_markers.txt contains unknown, duplicate or too many IDs.",
        )
        order = {k: i for i, k in enumerate(names)}
        chosen = sorted((k for k in groups if groups[k] in order), key=lambda k: order[groups[k]])
        report["keep_markers_sha256"] = batch.digest(priority)
    else:
        chosen = sorted(groups, key=lambda k: batch.checksum(batch.encode(["PhytoFlow.markers.v1", taxa, k])))[
            : args.limit
        ]
    settings = {k: v for k, v in vars(args).items() if k != "project"}
    report.update(
        selected=len(chosen),
        settings=settings,
        plan_sha256=batch.digest(home / "plan.json"),
        scripts_sha256={
            k: batch.digest(home / k) for k in ("build_markers.py", "run_family.py", "run_analysis.py")
        },
    )
    mode = "catalog" if args.check else "alignment"
    name = "markers_" + mode + "_" + batch.checksum(batch.encode(report))[:12]
    with tempfile.TemporaryDirectory(dir=home) as base:
        temp = Path(base)
        dest = temp / "reports"
        dest.mkdir()
        with (dest / "candidates.tsv").open("w", encoding="utf8", newline="\n") as out:
            out.write("\t".join(["locus", "selected", *taxa]) + "\n")
            selected = set(chosen)
            for k in sorted(groups):
                out.write("\t".join([groups[k], str(int(k in selected)), *map(clean, k)]) + "\n")
        if not args.check:
            ensure(shutil.which("mafft"), "Install MAFFT for protein alignment.")
            ver = subprocess.run(
                ["mafft", "--version"],
                cwd=temp,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=30,
                text=True,
                errors="replace",
            )
            report.update(
                mafft=ver.stdout.strip()[:100], inputs={}, command="mafft --quiet --auto --thread N proteins.fa"
            )
            aa, cds = {}, {}
            for i, t in enumerate(taxa):
                wanted = {k[i] for k in chosen}
                for filename, store in (("proteins.fa", aa), ("cds.fa", cds)):
                    p = batch.source(home / "inputs" / t, filename, True, True)
                    report["inputs"][t + "/" + p.name] = batch.digest(p)
                    store[t] = sequences(p, wanted, store is cds and plan["formats"][t] == "gff3-protein")
            name += "_" + batch.checksum(batch.encode(report))[:10]
            counts = Counter()
            with (
                (dest / "markers.tsv").open("w", encoding="ascii", newline="\n") as out,
                (dest / "codons.tsv").open("w", encoding="ascii", newline="\n") as codons,
                (dest / "proteins.aligned.tsv").open("w", encoding="ascii", newline="\n") as msa,
                (dest / "selection.tsv").open("w", encoding="utf8", newline="\n") as log,
            ):
                out.write("locus\ttaxon\tsequence\n")
                codons.write("locus\ttaxon\tcomplete_codons\n")
                msa.write("locus\ttaxon\tprotein_alignment\n")
                log.write("locus\tstatus\ttaxon\taligned_aa\tkept_codons\tkept_alignment_columns_1based\n")
                for j, genes in enumerate(chosen, 1):
                    ensure(not (home / "STOP").exists(), "STOP before next marker.")
                    locus = groups[genes]
                    print(f"[{j}/{len(chosen)}] {locus}", flush=True)
                    checks = [checked(aa[t].get(g), cds[t].get(g)) for t, g in zip(taxa, genes)]
                    bad = next((i for i, r in enumerate(checks) if isinstance(r, str)), None)
                    if bad is not None:
                        counts[checks[bad]] += 1
                        log.write(f"{locus}\t{checks[bad]}\t{taxa[bad]}\t\t\t\n")
                        continue
                    matrix = align_once(temp, checks, args.threads)
                    dna, keep = aligned(matrix, checks, args.positions)
                    for taxon, sequence in zip(taxa, matrix):
                        msa.write(f"{locus}\t{taxon}\t{sequence}\n")
                    ensure(msa.tell() <= 96 * batch.MIB, "Split large protein panels.")
                    status = (
                        "keep"
                        if len(keep) >= max(args.min_aa, args.min_fraction * len(matrix[0]))
                        else "too_sparse"
                    )
                    log.write(
                        f"{locus}\t{status}\t\t{len(matrix[0])}\t{len(keep)}\t" + ",".join(map(str, keep)) + "\n"
                    )
                    counts[status] += 1
                    if status == "keep":
                        triplets = dna if args.positions == "123" else aligned(matrix, checks, "123")[0]
                        for t, seq, complete in zip(taxa, dna, triplets):
                            out.write(f"{locus}\t{t}\t{seq}\n")
                            codons.write(f"{locus}\t{t}\t{complete}\n")
                        ensure(out.tell() <= 48 * batch.MIB, "Split large alignments into smaller panels.")
            report.update(qc=dict(counts))
            if counts["keep"]:
                tips, sites, loci = worker.dna_matrix(dest / "markers.tsv", dest)
                ensure(tips == taxa and loci == counts["keep"], "Alignment validation failed.")
                report.update(aligned_loci=loci, sites=sites)
            if (temp / "mafft.log").exists():
                shutil.copyfile(temp / "mafft.log", dest / "mafft.log")
        report.update(outputs={f.name: batch.digest(f) for f in dest.iterdir() if f.stat().st_size})
        (dest / "markers.json").write_bytes(batch.encode(report))
        final = home / name
        if final.exists():
            ensure(
                not final.is_symlink()
                and (final / "markers.json").read_bytes() == batch.encode(report)
                and all(batch.digest(final / k) == v for k, v in report["outputs"].items()),
                "Different prior output. Use a new plan directory.",
            )
        else:
            batch.publish(dest, final)
    print(f"{len(groups)} candidate loci. Review {final.name}/markers.json and candidates.tsv.")
    print(WARNING)
    ensure(args.check or report.get("aligned_loci"), "No markers passed QC. Review selection.tsv.")
    return final


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cmd = cli.add_mutually_exclusive_group(required=True)
    cmd.add_argument("--check", action="store_true", help="Catalog candidate memberships without reading FASTAs")
    cmd.add_argument(
        "--align", action="store_true", help="Validate CDS, align proteins, retain complete codon columns"
    )
    cmd.add_argument(
        "--proteomes", action="store_true", help="Match proteins to every selected WGDI gene for OrthoFinder"
    )
    cli.add_argument("--source", choices=["hog", "both", "synteny"])
    cli.add_argument(
        "--project", type=Path, help="Existing raw PhytoFlow_Family_*.zip from the same comparison plan"
    )
    cli.add_argument(
        "--limit", type=int, default=50, help="Preselect this many loci before sequence QC. No replacements."
    )
    cli.add_argument("--min-block", type=int, default=5)
    cli.add_argument(
        "--outgroup-edges",
        choices=["require", "audit"],
        default="require",
        help="Additional outgroup × outgroup links: enforce all supplied edges or only audit them",
    )
    cli.add_argument("--min-aa", type=int, default=50)
    cli.add_argument("--min-fraction", type=float, default=0.5)
    cli.add_argument("--threads", type=int, default=1)
    cli.add_argument("--positions", choices=["12", "123", "3"], default="12")
    args = cli.parse_args()
    os.umask(0o077)
    bin_dir = os.environ.get("PHYTOFLOW_TOOLS_BIN")
    if bin_dir and os.path.isabs(bin_dir):
        os.environ["PATH"] = bin_dir + os.pathsep + os.environ.get("PATH", "")
    run(Path(__file__).resolve().parent, args)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, KeyError, zipfile.BadZipFile) as e:
        raise SystemExit(f"Marker preparation: {e}") from None
