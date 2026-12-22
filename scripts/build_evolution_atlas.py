"""Rebuild the small, offline Brassicaceae worked project. See docs/EVOLUTION_ATLAS.md."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
import subprocess
import zipfile
from collections import defaultdict
from pathlib import Path

# None of the downloaded archives or sequence files are desktop assets.
FILES = {
    "proteomes_longest_isoform.zip": (24296595, "7a94fbe12f4786d4ced95529f51a9804ea8040a8b4cde8d4c2bd944205bf9c20"),
    "species_tree_node_labels.nw": (24296595, "2e0bf3f2870c62692c88b37cce9f91e384e99d306819d6133962cb5f1f1a3809"),
    "orthofinder_results.zip": (24296595, "b0788d01f8ed2c302af8cac16ec3175aa964e7950330a8b6da4a855462d61629"),
    "node_divergence_times.txt": (24765900, "a3fa7bcc7a82afd6c62c26ff3211629849f0c0e2fdd82eae95e3662c0059295f"),
    "annotations_denovo.zip": (22137464, "7f8bf6fb44b18022a624ed6fe8e7245eb97ba205961f221f0170d3df00305d17"),
}
# Protein identifier -> sequence group and ordinal number. Check against separate
# deposited annotations before projecting any marker. No bp positions are imputed.
TAXA = {
    "BrapaFPsc": ("Brassica rapa", r"Brara\.([A-J])(\d+)", "A{:02d}", 10),
    "Boleracea": ("Brassica oleracea", r"Bo([1-9])g(\d+)", "C{}", 9),
    "TarvensevarMN106": ("Thlaspi arvense", r"TaMN106\.([1-7])G(\d+)", "Chr{:02d}", 7),
    "Athaliana": ("Arabidopsis thaliana", r"AT([1-5])G(\d+)", "Chr{}", 5),
    "Alyrata": ("Arabidopsis lyrata", r"AL([1-8])G(\d+)", "scaffold_{}", 8),
    "Ahalleri": ("Arabidopsis halleri", r"Ah([1-8])G(\d+)", "chr{}", 8),
    "Cneglecta": ("Camelina neglecta", r"Cne0([1-6])g(\d+)", "Chr{}", 6),
    "Aarabicum": ("Aethionema arabicum", r"Aa31LG(\d+)G(\d+)", "LG-{}", 11),
}
REF = "Athaliana"
N = 1500


def require(condition, hint):
    if not condition:
        raise ValueError(hint)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def source(home, name):
    record, expected = FILES[name]
    file = home / name
    if not file.exists():
        file = home / f"{record}_{name}"
    require(digest(file.read_bytes()) == expected, f"Check source file {name} at doi:10.5281/zenodo.{record}")
    return file


def write(file, rows):
    with file.open("w", encoding="utf-8", newline="") as out:
        csv.writer(out, delimiter="\t", lineterminator="\n").writerows(rows)


def trees(home, out):
    from phytoflow.evolution.tree import Newick, Tree

    tree = Newick(source(home, "species_tree_node_labels.nw").read_bytes())
    raw = source(home, "node_divergence_times.txt").read_text(encoding="utf-8")
    durations = [row.split("\t") for row in raw.split("Branch durations")[1].splitlines() if "\t" in row]
    ages = {tree.root: 105.0}
    for node, (label, duration) in zip(list(tree.root.walk())[1:], durations, strict=True):
        if node.children:
            require(label == node.raw, "Divergence table has been reordered")
        elif node.name in TAXA:
            require(label.replace("_", " ").startswith(TAXA[node.name][0]), f"Unmatched taxon {node.name}")
        ages[node] = round(ages[node.parent] - float(duration), 6)
        require((ages[node] > 0 if node.children else ages[node] == 0), "Bad node age")

    def prune(node, timed):
        if not node.children:
            return (node.name, node) if node.name in TAXA else None
        subs = [item for child in node.children if (item := prune(child, timed))]
        if len(subs) < 2:
            return subs[0] if subs else None
        parts = []
        for nwk, tip in subs:
            if timed:
                length = ages[node] - ages[tip]
            else:
                length = 0
                while tip is not node:
                    length += tip.length
                    tip = tip.parent
            parts.append(f"{nwk}:{length:.9g}")
        return "(" + ",".join(parts) + ")", node

    for timed, file in [(True, "time.nwk"), (False, "topology.nwk")]:
        data = (prune(tree.root, timed)[0] + ";\n").encode()
        parsed = Tree(data, 1.0) if timed else Newick(data)
        require(parsed.names == set(TAXA), "Incomplete pruning")
        (out / file).write_bytes(data)
    write(out / "labels.tsv", [["id", "label"], *[[key, info[0]] for key, info in TAXA.items()]])


def hogs(home, out):
    with zipfile.ZipFile(source(home, "orthofinder_results.zip")) as archive:
        with archive.open("orthofinder_results/Phylogenetic_Hierarchical_Orthogroups/N0.tsv") as rows:
            reader = csv.DictReader(io.TextIOWrapper(rows, encoding="utf-8"), delimiter="\t")
            keys = reader.fieldnames[:3] + list(TAXA)
            eligible = [r for r in reader if all(r[t].strip() and r[t].count(",") < 7 for t in TAXA)]
    selected = sorted(eligible, key=lambda r: digest(r["HOG"].encode()))[:N]
    require(len(selected) == N, "Too few complete families")
    write(out / "N0.tsv", [keys, *[[r[k] for k in keys] for r in selected]])
    members = {r["HOG"]: {t: [g.strip() for g in r[t].split(",")] for t in TAXA} for r in selected}
    for t in TAXA:
        names = [g for m in members.values() for g in m[t]]
        require(len(names) == len(set(names)) and all(g and g != "-" for g in names), f"Check {t} members")
    for file, limit in [("all.tsv", 7), ("restricted.tsv", 3)]:
        counts = [["Desc", "Family ID", *TAXA]]
        for key, m in members.items():
            sizes = [len(m[t]) for t in TAXA]
            if max(sizes) <= limit:
                counts.append(["(null)", key, *sizes])
        write(out / file, counts)
        print(file, len(counts) - 1, "of", len(eligible), "complete families")
    return members


def position(taxon, gene):
    _, pattern, sequence, limit = TAXA[taxon]
    match = re.match(pattern + r"(?:\.|$)", gene)
    if match:
        seq = match[1]
        idx = int(seq) if seq.isdigit() else ord(seq) - ord("A") + 1
        if 1 <= idx <= limit:
            return sequence.format(idx), int(match[2])
    return None


def check_order(home):
    stats = {}
    with zipfile.ZipFile(source(home, "annotations_denovo.zip")) as archive:
        for t, (name, _, _, count) in TAXA.items():
            file = name.replace(" ", "_") + ".gff"
            entry = next(n for n in archive.namelist() if n.split("/")[-1] == file)
            by_chr = defaultdict(list)
            for row in archive.read(entry).decode("utf-8").splitlines():
                fields = row.split("\t")
                if len(fields) != 9 or fields[2] != "gene":
                    continue
                gene = fields[8].split(";")[0].removeprefix("ID=").removeprefix("gene:")
                hit = position(t, gene)
                if hit:
                    require(fields[0] == hit[0], f"Sequence group mismatch for {gene}")
                    by_chr[hit[0]].append((int(fields[3]), hit[1]))
            require(len(by_chr) == count, f"Unverified sequence group for {t}")
            total = good = 0
            for group in by_chr.values():
                group.sort()
                require(len(group) >= 10, f"Too few annotations for {t}")
                ranks = [n for _, n in group]
                # Pairwise concordance of tag ordinals and start positions.
                signs = [a < b for i, a in enumerate(ranks) for b in ranks[i + 1:] if a != b]
                require(sum(signs) / len(signs) > 0.97, f"Unreliable ordering in {t}")
                total += len(signs)
                good += sum(signs)
            stats[t] = dict(annotations=sum(map(len, by_chr.values())), concordant=good, pairs=total)
    return stats


def blocks(anchors):
    """Exact order runs among pairwise single-copy HOGs, allowing up to four skipped ranks."""
    for (left, right), points in sorted(anchors.items()):
        run, sign = [], 0
        for point in sorted(points):
            if run:
                x, y = point[0] - run[-1][0], point[1] - run[-1][1]
                if x > 5 or abs(y) > 5 or y * sign < 0:
                    if len(run) >= 5:
                        yield left, right, sign, run
                    run = []
                else:
                    sign = 1 if y > 0 else -1
            run.append(point)
            if len(run) == 1:
                sign = 0
        if len(run) >= 5:
            yield left, right, sign, run


def marker_runs(out, members):
    tags, ranks, tracks = {}, {}, [["species", "chr", "start", "end", "group"]]
    for key, m in members.items():
        ref = [position(REF, g) for g in m[REF]]
        if len(ref) == 1 and ref[0]:
            tags[key] = "At" + ref[0][0].removeprefix("Chr")
    for t in TAXA:
        by_chr = defaultdict(list)
        for key, m in members.items():
            for gene in m[t]:
                hit = position(t, gene)
                if hit:
                    by_chr[hit[0]].append((hit[1], gene, key))
        rank = {}
        lengths = [["chr", "marker_count"]]
        require(len(by_chr) == TAXA[t][3], f"Incomplete marker series for {t}")
        for seq, markers in sorted(by_chr.items(), key=lambda item: int(re.search(r"\d+", item[0])[0])):
            require(len(set(row[0] for row in markers)) == len(markers), "Ambiguous marker rank")
            lengths.append([seq, len(markers)])
            for i, (_, gene, key) in enumerate(sorted(markers), 1):
                rank[gene] = (seq, i)
                if key not in tags:
                    continue
                if tracks[-1][0:2] == [t, seq] and tracks[-1][3:] == [i - 1, tags[key]]:
                    tracks[-1][3] = i
                else:
                    tracks.append([t, seq, i, i, tags[key]])
        ranks[t] = rank
        write(out / f"{t}.ranks.tsv", lengths)
    write(out / "markers.tsv", tracks)
    pairs = []
    comparisons = [("BrapaFPsc", "Boleracea"), ("Alyrata", "Ahalleri")]
    comparisons += [(REF, t) for t in TAXA if t != REF]
    for a, b in comparisons:
        anchors = defaultdict(list)
        for m in members.values():
            if len(m[a]) != 1 or len(m[b]) != 1:
                continue
            g, h = m[a][0], m[b][0]
            if g in ranks[a] and h in ranks[b]:
                c, x = ranks[a][g]
                d, y = ranks[b][h]
                anchors[c, d].append((x, y, g, h))
        lines = []
        for i, (c, d, sign, run) in enumerate(blocks(anchors), 1):
            direction = "plus" if sign > 0 else "minus"
            lines.append(f"# Alignment {i}: marker-order N={len(run)} {c}&{d} {direction}")
            lines.extend(f"{g}\t{x}\t{h}\t{y}" for x, y, g, h in run)
        require(lines, f"No order runs in {a} × {b}")
        name = f"{a}-{b}.anchors"
        (out / name).write_bytes(("\n".join(lines) + "\n").encode())
        pairs.append(dict(name=f"{a} × {b}", left=a, right=b, blocks=name,
                          lens1=f"{a}.ranks.tsv", lens2=f"{b}.ranks.tsv"))
        print(name, len(lines) - i, "anchors in", i, "runs")
    return pairs


def prepare(home, out):
    out.mkdir(parents=True, exist_ok=True)
    trees(home, out)
    members = hogs(home, out)
    stats = check_order(home)
    print(stats)
    pairs = marker_runs(out, members)
    (out / "checks.json").write_text(json.dumps({"order": stats, "pairs": pairs}, indent=2), encoding="utf-8")


def fit(out):
    for name, table in [("primary", "all.tsv"), ("restricted", "restricted.tsv")]:
        with (out / f"{name}.log").open("wb") as log:
            subprocess.run(["cafe5", "-i", table, "-t", "time.nwk", "-o", name, "-c", "1"],
                           cwd=out, stdout=log, stderr=subprocess.STDOUT, check=True)


def infer(home, out):
    # Only the resulting Newicks and locus IDs are distributed. Keep raw proteins local.
    with (out / "N0.tsv").open(encoding="utf-8") as raw:
        rows = list(csv.DictReader(raw, delimiter="\t"))
    sequences = {}
    with zipfile.ZipFile(source(home, "proteomes_longest_isoform.zip")) as archive:
        for t in TAXA:
            wanted = {g.strip() for r in rows for g in r[t].split(",")}
            name = f"proteomes_longest_isoform/{t}.longest_per_gene_header.fa"
            with archive.open(name) as file:
                for entry in file.read().decode("ascii").split(">")[1:]:
                    header, _, sequence = entry.partition("\n")
                    gene = header.split()[0].removesuffix("_" + t)
                    if gene in wanted:
                        require(gene not in sequences, f"Repeated protein {gene}")
                        sequences[gene] = "".join(sequence.split()).upper().rstrip("*")
            require(wanted <= sequences.keys(), "Unmatched sequence ID")
    loci = [["locus", "newick"]]
    copies = [["method", "og", "newick"]]
    for row in rows:
        groups = {t: [s.strip() for s in row[t].split(",")] for t in TAXA}
        genes = [g for slot in groups.values() for g in slot]
        single = len(genes) == len(TAXA)
        if (single and len(loci) >= 25) or (not single and (len(copies) >= 9 or len(genes) > 14)):
            continue
        if not all(re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]{100,600}", sequences[g]) for g in genes):
            continue
        name = row["HOG"]
        labels = list(TAXA) if single else genes
        d = out / name
        d.mkdir(exist_ok=True)
        fasta = "".join(f">{label}\n{sequences[g]}\n" for label, g in zip(labels, genes, strict=True))
        (d / "members.fa").write_bytes(fasta.encode())
        with (d / "mafft.log").open("wb") as log, (d / "msa.fa").open("wb") as msa:
            subprocess.run(["mafft", "--thread", "1", "--auto", "members.fa"], cwd=d,
                           stdout=msa, stderr=log, check=True)
        with (d / "iq.log").open("wb") as log:
            subprocess.run(["iqtree2", "-s", "msa.fa", "-m", "LG+G4", "-nt", "1", "-keep-ident",
                            "-seed", "314159", "-redo"], cwd=d, stdout=log, stderr=subprocess.STDOUT, check=True)
        nwk = (d / "msa.fa.treefile").read_text(encoding="ascii").strip()
        require(all(label + ":" in nwk for label in labels), f"Tips lost for {name}")
        if single:
            loci.append([name, nwk])
        else:
            copies.append(["IQ-TREE 2", row["OG"], nwk])
        print(name, len(labels), flush=True)
        if len(loci) == 25 and len(copies) == 9:
            break
    require(len(loci) == 25 and len(copies) == 9, "Not enough gene trees")
    write(out / "loci.tsv", loci)
    write(out / "copies.tsv", copies)


def bundle(home, out):
    from phytoflow.evolution import report
    from phytoflow.evolution.study import local_project

    for file in FILES:
        source(home, file)
    checks = json.loads((out / "checks.json").read_text(encoding="utf-8"))
    fits = {}
    for folder in ("primary", "restricted"):
        slots = dict(cafe="clade_results.txt", report="report.cafe", changes="change.tab", counts="count.tab")
        fits[folder] = {}
        for key, suffix in slots.items():
            data = (out / folder / ("Base_" + suffix)).read_bytes()
            if key == "report":
                data = b"\n".join(data.splitlines()[:9]) + b"\n"
            file = folder + "_" + suffix
            (out / file).write_bytes(data)
            fits[folder][key] = file
    project = dict(
        name="Brassicaceae · 8 species",
        scope="1,500 complete root HOGs · CAFE5 directions only · ordered marker subset (no bp coordinates)",
        tree="time.nwk", scale=1, alt_tree="topology.nwk", species="labels.tsv", orthogroups="N0.tsv",
        tracks=[dict(file="markers.tsv", unit="order")], pairs=checks["pairs"], **fits["primary"],
        family_reference=dict(label="1,175 HOGs · at most 3 copies", **fits["restricted"]),
        gene_trees="loci.tsv", copy_trees="copies.tsv",
    )
    view = dict(outgroups=["Aarabicum"], tree_order="outside_last", reference=REF, focus="BrapaFPsc",
                comparison="Athaliana × Alyrata", show_ci=False)
    analysis = local_project(out, project, view)
    manifest, aliases = report.make_manifest(analysis)
    sources = analysis.study.sources
    fingerprint = digest("\n".join(sorted(digest(s.data) for s in sources.values())).encode())
    print(len(sources), "inputs", fingerprint, analysis.available)
    # Explicit allowlist only. Never include external programs, alignments, logs or raw sequences.
    raw = report.encode(manifest)
    content = {"project.json": raw, "project.sha256": digest(raw).encode()}
    content.update({"inputs/" + aliases[k]: v.data for k, v in sources.items()})
    content["credits.txt"] = (Path(__file__).resolve().parents[1] / "docs/EVOLUTION_ATLAS.md").read_bytes().replace(
        b"\r\n", b"\n"
    )
    content["validation.json"] = report.encode(checks["order"])
    path = out / "brassicaceae.pfatlas"
    with zipfile.ZipFile(path, "w") as archive:
        for key, data in sorted(content.items()):
            entry = zipfile.ZipInfo(key)
            entry.create_system = 3
            archive.writestr(entry, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    restored = report.restore(path.read_bytes())
    print(path.name, path.stat().st_size, digest(path.read_bytes()), len(report.draw(restored).svg()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["prepare", "fit", "infer", "bundle"])
    parser.add_argument("home", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    if args.stage == "fit":
        fit(args.out.resolve())
    else:
        globals()[args.stage](args.home.resolve(), args.out.resolve())


if __name__ == "__main__":
    main()
