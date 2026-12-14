"""Independent topology audit. Install DendroPy only for this optional verification."""

import argparse
import json
import random
import sys
from pathlib import Path

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from phytoflow.evolution.topology import Scope
from phytoflow.evolution.tree import Newick


def verify(seed=51018):
    import dendropy
    from dendropy.calculate.treecompare import symmetric_difference

    rng = random.Random(seed)

    def simulate(tips, max_fork):
        todo = list(tips)
        while len(todo) > 1:
            take = rng.randint(2, min(len(todo), max_fork))
            rng.shuffle(todo)
            todo = todo[take:] + ["(" + ",".join(todo[:take]) + ")"]
        return todo[0] + ";"

    n, rooted, unrooted = 0, 0, 0
    for size in (2, 3, 4, 5, 6, 7, 8, 9, 12, 16, 20, 23, 30, 50):
        tips = [f"T{i}" for i in range(size)]
        for i in range(30):
            trees = [simulate(tips, 2 if i % 2 == 0 else 4), simulate(tips, 2 if i % 3 == 0 else 6)]
            ours = [Newick(s.encode()).root for s in trees]
            for keep in (set(tips), set(rng.sample(tips, max(2, size * 2 // 3)))):
                scope = Scope(*ours, keep)
                n += 1
                for mode in ("rooted", "unrooted"):
                    names = dendropy.TaxonNamespace()
                    trees2 = [
                        dendropy.Tree.get(data=s, schema="newick", rooting="force-" + mode, taxon_namespace=names)
                        for s in trees
                    ]
                    for tree in trees2:
                        if len(keep) < size:
                            tree.retain_taxa_with_labels(keep)
                    ref = symmetric_difference(*trees2)
                    result = scope.stats[mode]["rf"]
                    if result != ref:
                        raise AssertionError((trees, sorted(keep), mode, result, ref))
                    if mode == "rooted":
                        rooted += 1
                    else:
                        unrooted += 1
    return dict(
        seed=seed,
        dendropy=dendropy.__version__,
        scopes=n,
        rooted_checks=rooted,
        unrooted_checks=unrooted,
        maximum_absolute_error=0,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", type=Path)
    a = ap.parse_args()
    result = json.dumps(verify(), indent=2) + "\n"
    if a.output:
        a.output.write_text(result, encoding="utf-8")
    print(result, end="")
