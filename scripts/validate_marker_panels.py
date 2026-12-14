"""Audit nested and disjoint marker experiments without importing PhytoFlow.

Only use complete marker panels produced by build_markers.py and matching
ortholog tables and IQ-TREE result archives. Cross-checks the rows actually
given to IQ-TREE. It does not rerun MAFFT, yn00 or tree estimation.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
from collections import Counter
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(f):
    h = sha256()
    with f.open("rb") as src:
        for block in iter(lambda: src.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def index(f, columns):
    rows = {}
    with f.open(encoding="utf-8-sig", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        for row in reader:
            check(len(row) == len(header), f"{f.name}: bad row width")
            key = tuple(row[:columns]) if columns > 1 else row[0]
            check(key not in rows, f"{f.name}: duplicate {key}")
            rows[key] = tuple(row[columns:])
    return header, rows


def splits(line, names):
    """Unweighted unrooted splits for IQ-TREE's unquoted short names."""
    stack, observed = [], set()
    for token in re.findall(r"[^(),;]+|[()]", line.strip()):
        if token == "(":
            stack.append(set())
        elif token == ")":
            edge = stack.pop()
            if stack:
                other = names - edge
                if min(len(edge), len(other)) > 1:
                    observed.add(min(tuple(sorted(edge)), tuple(sorted(other))))
                check(edge.isdisjoint(stack[-1]), "Repeated tip group")
                stack[-1].update(edge)
            else:
                check(edge == names, "Tree tips differ from panel")
                return frozenset(observed)
        elif token and not token.startswith(":"):
            leaf = token.split(":")[0]
            check(leaf in names and leaf not in stack[-1], "Unknown or duplicate tip")
            stack[-1].add(leaf)
    raise ValueError("Incomplete gene tree")


class Panel:
    def __init__(self, folder, rates, ml):
        meta = self.meta = json.loads((folder / "markers.json").read_bytes())
        for name in (
            "candidates.tsv",
            "codons.tsv",
            "markers.tsv",
            "proteins.aligned.tsv",
            "selection.tsv",
            "loci.tsv",
        ):
            check(digest(folder / name) == meta["outputs"][name], f"Changed marker output {name}")
        header, rows = index(folder / "candidates.tsv", 1)
        taxa = self.taxa = meta["taxa"]
        check(header[2:] == taxa and len(rows) == meta["candidates"], "Check candidates")
        check(all(row[0] in ("1", "0") for row in rows.values()), "Invalid selection bit")
        self.selected = {k: row[1:] for k, row in rows.items() if row[0] == "1"}
        self.members = {(t, g) for r in self.selected.values() for t, g in zip(taxa, r)}
        check(len(self.members) == len(self.selected) * len(taxa), "Gene reused across selected loci")
        self.selection = index(folder / "selection.tsv", 1)[1]
        check(
            self.selected.keys() == self.selection.keys() and len(self.selected) == meta["selected"],
            "Selection does not match candidates",
        )
        check(Counter(q[0] for q in self.selection.values()) == meta["qc"], "QC histogram mismatch")
        kept = self.kept = {k for k, q in self.selection.items() if q[0] == "keep"}
        loci = list(index(folder / "loci.tsv", 1)[1].values())
        check(len(loci) == len(kept) == meta["aligned_loci"] and {q[0] for q in loci} == kept, "Loci mismatch")
        self.align = {n: index(folder / (n + ".tsv"), 2)[1] for n in ("codons", "proteins.aligned", "markers")}
        aligned = {k for k, q in self.selection.items() if q[0] in ("keep", "too_sparse")}
        for n, data in self.align.items():
            expected = aligned if n == "proteins.aligned" else kept
            check(set(data) == {(k, t) for k in expected for t in taxa}, f"Incomplete {n} panel")
        for locus in aligned:
            proteins = [self.align["proteins.aligned"][locus, t][0] for t in taxa]
            n = int(self.selection[locus][2])
            check(all(len(p) == n for p in proteins), "Inconsistent protein alignment")
            cols = [str(i) for i, c in enumerate(zip(*proteins), 1) if "-" not in c]
            check(",".join(cols) == self.selection[locus][4], "Wrong ungapped column set")
            threshold = max(meta["settings"]["min_aa"], n * meta["settings"]["min_fraction"])
            check((len(cols) >= threshold) == (locus in kept), "Inconsistent alignment QC")
        seq = {t: [] for t in taxa}
        pos = meta["settings"]["positions"]
        offset = 1
        for locus, start, end in loci:
            q = self.selection[locus]
            n = int(q[3])
            check(int(start) == offset and int(end) - offset + 1 == n * len(pos), "Partition size mismatch")
            offset = int(end) + 1
            columns = [int(x) for x in q[4].split(",")]
            check(len(columns) == n and columns == sorted(set(columns)), "Ambiguous alignment columns")
            for t in taxa:
                a = self.align["proteins.aligned"][locus, t][0]
                c = self.align["codons"][locus, t][0]
                x = self.align["markers"][locus, t][0]
                check(len(a) == int(q[2]) and len(c) == 3 * n, "Aligned length mismatch")
                check(all(1 <= i <= len(a) and a[i - 1] != "-" for i in columns), "Gapped position retained")
                check(x == "".join(v for i, v in enumerate(c) if str(i % 3 + 1) in pos), "Wrong codon subset")
                seq[t].append(x)
        check(offset - 1 == meta["sites"], "Site count mismatch")
        payload = f"{len(taxa)} {offset - 1}\n" + "".join(t + "  " + "".join(seq[t]) + "\n" for t in taxa)
        check(sha256(payload.encode()).hexdigest() == meta["outputs"]["matrix.phy"], "Matrix mismatch")
        with ZipFile(ml) as z:
            check(z.read("outputs/matrix.phy") == payload.encode(), "ML used different sequences")
            check(z.read("outputs/loci.tsv") == (folder / "loci.tsv").read_bytes(), "ML used different loci")
            lines = z.read("outputs/genes.treefile").decode().splitlines()
            check(len(lines) == len(loci), "Missing gene tree")
            self.trees = {k: tree for (k, start, end), tree in zip(loci, lines)}
            self.splits = {k: splits(q, set(taxa)) for k, q in self.trees.items()}
        run = json.loads((rates / "run.json").read_bytes())
        self.rate_meta = run
        check(
            run["marker_record_sha256"] == digest(folder / "markers.json")
            and run["panel_sha256"] == meta["outputs"]["codons.tsv"]
            and run["output_sha256"] == digest(rates / "ortholog_ks.tsv"),
            "Distance provenance mismatch",
        )
        header, rows = index(rates / "ortholog_ks.tsv", 4)
        check(set(rows) == {(k, *group) for k in kept for group in run["trios"]}, "Missing locus or trio")
        self.rates = {}
        for key, row in rows.items():
            check(
                int(row[0]) == int(self.selection[key[0]][3]) and row[-1] == run["panel_sha256"],
                "Codon count or marker ID mismatch",
            )
            self.rates[key] = row[:-1]
        self.report = dict(
            record=digest(folder / "markers.json"),
            rates=run["output_sha256"],
            iqtree=digest(ml),
            selected=len(self.selected),
            kept=len(kept),
            sites=meta["sites"],
            qc=meta["qc"],
            rows=len(rows),
        )


def same_sources(a, b):
    check(a.taxa == b.taxa and a.meta["outgroups"] == b.meta["outgroups"], "Roles differ")
    check(a.meta["N0_sha256"] == b.meta["N0_sha256"], "Different root HOG definitions")
    for k in ("min_aa", "positions", "min_fraction", "threads"):
        check(a.meta["settings"][k] == b.meta["settings"][k], f"Different settings: {k}")
    check(
        a.meta["inputs"] == b.meta["inputs"] and a.meta["mafft"] == b.meta["mafft"], "Different inputs or aligner"
    )
    for k in ("yn00_sha256", "controls", "trios", "estimator"):
        check(a.rate_meta[k] == b.rate_meta[k], f"Different rate setting: {k}")


def compare(a, b=None, holdout=None):
    report = {"baseline": a.report}
    if b:
        same_sources(a, b)
        check(b.selected.items() <= a.selected.items(), "Unexpected marker or member change")
        check(b.selection.items() <= a.selection.items(), "QC mismatch among shared loci")
        for n in a.align:
            check(b.align[n].items() <= a.align[n].items(), f"Shared {n} sequences differ")
        check(b.rates.items() <= a.rates.items(), "Shared rates differ")
        changed = sorted(k for k in b.kept if a.splits[k] != b.splits[k])
        report.update(
            nested=b.report,
            excluded_before_qc=len(a.selected) - len(b.selected),
            excluded_after_qc=len(a.kept - b.kept),
            identical_members=len(b.members),
            identical_rates=len(b.rates),
            identical_sequences={n: len(rows) for n, rows in b.align.items()},
            identical_gene_tree_strings=sum(a.trees[k] == b.trees[k] for k in b.kept),
            changed_gene_tree_splits=changed,
        )
    if holdout:
        same_sources(a, holdout)
        check(set(a.selected).isdisjoint(holdout.selected), "Shared HOG in holdout")
        check(a.members.isdisjoint(holdout.members), "Shared member in holdout")
        report.update(disjoint=holdout.report, shared_holdout_members=0, shared_holdout_families=0)
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("baseline", "nested", "disjoint"):
        p.add_argument(
            "--" + name,
            type=Path,
            nargs=3,
            metavar=("MARKERS", "ORTHOLOG_KS", "ML_ZIP"),
            required=name == "baseline",
        )
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    result = compare(
        Panel(*args.baseline),
        Panel(*args.nested) if args.nested else None,
        Panel(*args.disjoint) if args.disjoint else None,
    )
    if args.output:
        args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    print(
        {k: v if k != "changed_gene_tree_splits" else len(v) for k, v in result.items() if not isinstance(v, dict)}
    )


if __name__ == "__main__":
    main()
