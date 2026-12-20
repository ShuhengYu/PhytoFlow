"""Strict, portable sequence and table helpers shared by comparative tasks."""
from __future__ import annotations

import csv
import re
from pathlib import Path

if __package__:
    from phytoflow.evolution.worker import fasta, need
else:
    from evo_worker import fasta, need

CODE = "FFLLSSSSYY**CC*W" "LLLLPPPPHHQQRRRR" "IIIMTTTTNNKKSSRR" "VVVVAAAADDEEGGGG"
CODONS = dict(zip((a+b+c for a in "TCAG" for b in "TCAG" for c in "TCAG"), CODE))
NAME = re.compile(r"[A-Za-z][A-Za-z0-9_]{0,11}")
AA = re.compile(r"[ACDEFGHIKLMNPQRSTVWYXUBZOJ]+")
DNA = re.compile(r"[ACGTNRYKMSWBDHV]+")


def codon_reason(dna, protein):
    if not dna:
        return "missing_cds"
    if len(dna) % 3:
        return "incomplete_codon"
    peptide = "".join(CODONS.get(dna[i:i+3], "X") for i in range(0, len(dna), 3)).removesuffix("*")
    if "*" in peptide:
        return "internal_stop"
    if "X" in peptide:
        return "ambiguous_codon"
    return "eligible" if peptide == protein else "translation_mismatch"


def write(p, s):
    p.write_text(s, encoding="utf-8", newline="\n")


def table(p, rows, columns=None):
    with p.open("w", newline="", encoding="utf-8") as handle:
        if columns is None:
            need(rows, f"Empty {p.name}")
            columns = list(rows[0])
        w = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def read_table(p):
    with p.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        need(reader.fieldnames and len(reader.fieldnames) == len(set(reader.fieldnames)), f"Check {p.name} header")
        for row in reader:
            need(None not in row and None not in row.values(), f"Check row {reader.line_num} in {p.name}")
            yield row


def save_fasta(path, seqs):
    with path.open("w", encoding="ascii", newline="\n") as handle:
        for name, seq in seqs.items():
            need(re.fullmatch(r"[a-zA-Z0-9_.-]+", name) and seq, "Invalid sequence or ID")
            handle.write(f">{name}\n{seq}\n")


def alignment(path, names, source=None, codons=False):
    data = {}
    for k, seq in fasta(path):
        need(k not in data and k in names, f"Unexpected or duplicate ID {k} in {path.name}")
        s = seq.upper()
        if source is not None:
            need(s.replace("-", "") == source[k], f"Sequence changed in {path.name}: {k}")
        if codons:
            need(len(s) % 3 == 0 and re.fullmatch("(?:[ACGT]{3}|---)+", s), f"Invalid codons for {k}")
        data[k] = s
    need(data.keys() == set(names) and len({len(x) for x in data.values()}) == 1,
         f"Missing sequence or inconsistent alignment lengths in {path.name}")
    return data


def backtranslate(run, cwd, proteins, cds, aligned):
    """Verify each projected codon, including complete gap triplets and transcript identity."""
    eligible = {k: aligned[k] for k in proteins if codon_reason(cds[k], proteins[k]) == "eligible"}
    need(len(eligible) >= 2, "Need at least two unambiguous matched protein/CDS records")
    save_fasta(cwd / "eligible.afa", eligible)
    save_fasta(cwd / "eligible.fna", {k: cds[k][:len(proteins[k])*3] for k in eligible})
    run.run("pal2nal", ["eligible.afa", "eligible.fna", "-output", "fasta"], cwd=cwd,
            output=cwd / "codons.fa", expect=["codons.fa"])
    result = alignment(cwd / "codons.fa", eligible, codons=True)
    for name, dna in result.items():
        peptide = "".join(CODONS.get(dna[i:i+3], "-") for i in range(0, len(dna), 3))
        need(peptide == eligible[name] and dna.replace("-", "") == cds[name][:len(proteins[name])*3],
             f"Codon projection changed {name}")
    return result


def valid_tree(file, tips):
    tree = file.read_text(encoding="utf-8").strip()
    labels = re.findall(r"[(,]\s*([A-Za-z0-9_.-]+)\s*(?=[:),])", tree)
    need(tree.endswith(";") and tree.count(";") == 1 and tree.count("(") == tree.count(")")
         and set(labels) == set(tips) and len(labels) == len(tips), f"Check leaves in {file.name}")
    return tree
