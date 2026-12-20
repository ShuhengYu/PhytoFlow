"""Optional small real-data benchmark, not a WGD estimator.

Run on Linux/macOS/WSL. Select whole blocks deterministically before reading Ks or
sequences. Inputs are one completed PhytoFlow WGDI job and RefSeq FASTAs from
the same assemblies, named inputs/{taxon}/{proteins.fa.gz,cds.fa.gz}.
The subset is intentionally isolated from whole-genome coverage calculations.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from phytoflow.evolution.worker import audit_ks, hash_file, need, perl_path


def sample(raw, left, right, count):
    """Choose by gene content. Keep every reported P for selected self-blocks."""
    entries, identifiers = {}, set()
    for block in raw.strip().removeprefix("# Alignment ").split("\n# Alignment "):
        header, *rows = block.splitlines()
        ident = header.split(":")[0]
        size = re.search(r"\bN=(\d+)", header)
        need(ident.isdigit() and size and 0 < int(size[1]) == len(rows), "Invalid WGDI block header.")
        need(ident not in identifiers, "Duplicate WGDI alignment id.")
        identifiers.add(ident)
        pairs = []
        for row in rows:
            cols = row.split()
            need(len(cols) >= 4, "Malformed WGDI anchor.")
            a, b = cols[0], cols[2]
            pairs.append(tuple(sorted((a, b))) if left == right else (a, b))
        key = json.dumps(["PhytoFlow.WGDI.sample.v1", left, right, sorted(pairs)], separators=(",", ":")).encode()
        rank = hashlib.sha256(key).hexdigest()
        record = "# Alignment " + block.rstrip() + "\n"
        if rank in entries:
            need(left == right, "Duplicate inter-species WGDI block. Check input.")
            entries[rank][1].append(record)
        else:
            entries[rank] = (ident, [record], pairs)
    need(1 <= count <= len(entries), f"Only {len(entries)} distinct blocks.")
    return len(entries), [
        (rank, key, "".join(records), pairs)
        for rank in sorted(entries)[:count]
        for key, records, pairs in [entries[rank]]
    ]


def selected(path, genes, cds):
    name, buf = None, []
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                if name in genes:
                    yield name, "".join(buf)
                tag = re.search(r"\[protein_id=([^\]]+)\]", line) if cds else None
                name, buf = tag[1] if tag else line[1:].split()[0], []
            elif name in genes:
                buf.append(line.strip())
    if name in genes:
        yield name, "".join(buf)


def run(args):
    species = list(dict.fromkeys([args.left, args.right]))
    for taxon in species:
        need(re.fullmatch("[A-Za-z0-9][A-Za-z0-9._-]{0,27}", taxon), "Use short species IDs.")
    run_dir = args.run_dir.resolve()
    src = run_dir / "work" / "blocks.collinearity"
    config = json.loads((run_dir / "result.json").read_bytes())
    need(config["engine"] == "wgdi" and hash_file(src) == config["outputs"][src.name], "Stale blocks.")
    need(config["parameters"]["self"] == (len(species) == 1), "Check species.")
    pop, subset = sample(src.read_text(encoding="utf8"), args.left, args.right, args.count)
    pairs = list(dict.fromkeys(p for _, _, _, ps in subset for p in ps))
    expected = {tuple(sorted(p)) for p in pairs}
    need(len(expected) == len(pairs), "Ambiguous within-comparison IDs.")
    dest = args.output.resolve()
    dest.mkdir(parents=True, exist_ok=False)
    (dest / src.name).write_text("".join(b for _, _, b, _ in subset), encoding="utf8")
    (dest / "targets.tsv").write_text("".join(f"{a}\t{b}\n" for a, b in pairs), encoding="utf8")
    meta = dict(
        schema="phytoflow.wgdi-sample/1",
        left=args.left,
        right=args.right,
        population=pop,
        sampled=len(subset),
        pairs=len(expected),
        source=hash_file(src),
        raw_alignments=sum(r.count("# Alignment ") for _, _, r, _ in subset),
        selected={i: h for h, i, _, _ in subset},
        inputs={},
    )
    for name in ["a.lens", "b.lens"]:
        path = run_dir / "work" / ("a.lens" if len(species) == 1 else name)
        need(hash_file(path) == config["outputs"][name], "Stale lengths.")
        shutil.copyfile(path, dest / name)
    for filename, ext in [("proteins.fa.gz", "pep"), ("cds.fa.gz", "cds")]:
        seqs = {}
        for index, taxon in enumerate(species):
            genes = {p[index] for p in pairs} if len(species) > 1 else {g for p in pairs for g in p}
            path = args.inputs / taxon / filename
            meta["inputs"][taxon + "/" + filename] = hash_file(path)
            seen = set()
            for gene, seq in selected(path, genes, ext == "cds"):
                need(seq and re.fullmatch(r"[A-Za-z*.-]+", seq) and gene not in seqs, "Check FASTA: " + gene)
                seqs[gene] = seq
                seen.add(gene)
            need(genes == seen, f"{taxon} {ext}: missing {len(genes - seen)} genes.")
        (dest / ("all." + ext)).write_text("".join(f">{g}\n{seqs[g]}\n" for g in sorted(seqs)), encoding="utf8")
    (dest / "sample.json").write_text(json.dumps(meta, indent=2), encoding="utf8")
    (dest / "ks.conf").write_text(
        "[ks]\ncds_file = all.cds\npep_file = all.pep\n"
        "align_software = mafft\npairs_file = targets.tsv\nks_file = pairs.ks\n"
        f"mafft_path = mafft\npal2nal_path = {perl_path()}\nyn00_path = yn00\n",
        encoding="utf8",
    )
    print(args.left, args.right, pop, "→", len(subset), "blocks,", len(pairs), "pairs", flush=True)
    with (dest / "analysis.log").open("xb") as log:
        subprocess.run(
            ["wgdi", "-ks", "ks.conf"],
            cwd=dest,
            check=True,
            stdin=subprocess.DEVNULL,
            stdout=log,
            stderr=subprocess.STDOUT,
            env=dict(os.environ, MPLBACKEND="Agg"),
        )
    metrics = audit_ks(dest / "pairs.ks", "ks_NG86", expected)
    metrics["sha256"] = hash_file(dest / "pairs.ks")
    meta["ks_sha256"] = metrics["sha256"]
    (dest / "sample.json").write_text(json.dumps(meta, indent=2), encoding="utf8")
    (dest / "verified.json").write_text(json.dumps(metrics, indent=2), encoding="utf8")
    print(metrics, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("run-dir", "inputs", "output"):
        p.add_argument("--" + arg, required=True, type=Path)
    p.add_argument("--left", required=True)
    p.add_argument("--right", required=True)
    p.add_argument("--count", type=int, default=48)
    run(p.parse_args())
