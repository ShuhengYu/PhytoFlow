"""Compare all raw vote counts to IQ-TREE 2. The app does not use IQ-TREE to read gene trees."""

import argparse
import csv
import io
import json
import random
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from phytoflow.evolution.models import Project
from phytoflow.evolution.study import Source, Study
from phytoflow.evolution.tree import Newick


def verify(ref, genes, labeled, stats):
    names = sorted(Newick(ref, allow_unrooted=True).names)
    data = dict(tree=Source("species.nwk", ref), gene_trees=Source("genes.treefile", genes))
    cf = Study(Project(tree="tree", gene_trees="gene_trees", root_on=[names[0]]), data).concordance
    tree = Newick(labeled, allow_unrooted=True)

    def split(tags):
        return min(tuple(sorted(tags)), tuple(sorted(tree.names - set(tags))))

    edge = {node.name: split(node.tips) for node in tree.nodes[1:] if node.children}
    rows = (s for s in io.StringIO(stats.decode("utf-8-sig")) if not s.startswith("#"))
    reference = {edge[r["ID"]]: r for r in csv.DictReader(rows, delimiter="\t")}
    if tree.names != set(names) or len(reference) != len(cf.rows):
        raise ValueError("Reference scope or edge count mismatch")
    match = []
    for r in cf.rows:
        a, b, c, d = r["groups"]
        other = reference[split((a + "|" + b).split("|"))]
        # Rotating a node may exchange NNI1 and NNI2.
        counts = [int(other[k]) for k in ("gCF_N", "gDF1_N", "gDF2_N", "gDFP_N", "gN")]
        expected = (counts[0], sorted(counts[1:3]), counts[3], counts[4])
        observed = (r["counts"][0], sorted(r["counts"][1:3]), r["counts"][3], r["n"])
        if observed != expected:
            raise ValueError(f"Mismatch {r} at edge {other}")
        match.append(dict(split=a + "|" + b, id=other["ID"], decisive=r["n"], votes=r["counts"], gcf=r["gcf"]))
    return dict(taxa=len(names), edges=len(match), trees=cf.n, partial=cf.partial, verified=match)


def generated(seed=22998):
    rng = random.Random(seed)

    def unrooted(tips):
        work = list(tips)
        while len(work) > 3:
            rng.shuffle(work)
            work = [f"({work[0]},{work[1]})", *work[2:]]
        return "(" + ",".join(work) + ");"

    binary = shutil.which("iqtree2")
    if binary is None:
        raise ValueError("IQ-TREE 2 is required for an independent recheck")
    results = []
    for size in (4, 5, 6, 7, 8, 10, 12, 16, 20, 25):
        names = [f"T{i}" for i in range(size)]
        for partial in (False, True):
            ref = unrooted(names)
            trees = [
                ref if j % 7 == 0 else unrooted(rng.sample(names, rng.randint(4, size)) if partial else names)
                for j in range(120)
            ]
            with TemporaryDirectory() as folder:
                d = Path(folder)
                (d / "ref.nwk").write_text(ref, encoding="utf8")
                (d / "genes.nwk").write_text("\n".join(trees) + "\n", encoding="utf8")
                p = subprocess.run(
                    [binary, "-t", "ref.nwk", "--gcf", "genes.nwk", "-nt", "1", "-seed", "731", "-pre", "test"],
                    cwd=d,
                    text=True,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    timeout=120,
                )
                if p.returncode:
                    raise ValueError(p.stdout[-400:])
                result = verify(
                    *[
                        (d / name).read_bytes()
                        for name in ("ref.nwk", "genes.nwk", "test.cf.branch", "test.cf.stat")
                    ]
                )
                results.append(result)
    return dict(
        seed=seed,
        trees=sum(r["trees"] for r in results),
        partial=sum(r["partial"] for r in results),
        edges=sum(r["edges"] for r in results),
        details=results,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("zip", nargs="?", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.zip:
        with ZipFile(args.zip) as z:
            report = verify(
                *(
                    z.read("outputs/" + f)
                    for f in ("ml.treefile", "genes.treefile", "edge.cf.branch", "edge.cf.stat")
                )
            )
    else:
        report = generated()
    if args.output:
        args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    print({k: v for k, v in report.items() if k != "details"})
