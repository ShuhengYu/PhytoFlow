"""Test-only fixture for historical evolution archives."""

from __future__ import annotations

import csv
import io
import random
from statistics import median

from phytoflow.evolution.models import Arrangement, Event, Pair, Project, Track, View
from phytoflow.evolution.study import Source, Study
from phytoflow.evolution.tree import Tree

NAMES = {
    "Bra": "Brassica rapa",
    "Bol": "Brassica oleracea",
    "Bni": "Brassica nigra",
    "Rsa": "Raphanus sativus",
    "Ath": "Arabidopsis thaliana",
    "Cru": "Capsella rubella",
    "Cle": "Tarenaya hassleriana",
    "Cpa": "Carica papaya",
}
DATE = """#NEXUS
begin trees;
UTREE 1 = ((((((Bra:0.04,Bol:0.04)[&95%HPD={0.03,0.055}]:0.035,Bni:0.075)[&95%HPD={0.06,0.09}]:0.065,
Rsa:0.14)[&95%HPD={0.12,0.17}]:0.17,(Ath:0.12,Cru:0.12)[&95%HPD={0.1,0.15}]:0.19)[&95%HPD={0.28,0.34}]:0.13,
Cle:0.44)[&95%HPD={0.40,0.49}]:0.28,Cpa:0.72)[&95%HPD={0.66,0.78}];
end;
"""
CHRS = dict(zip(NAMES, (10, 9, 8, 9, 5, 8, 10, 9)))


def simulated():
    rng = random.Random(576)
    sources = {}

    def add(filename, text):
        sources[filename] = Source(filename, text.encode())
        return filename

    tree = Tree(DATE.encode(), 100)
    cafe = ["#Taxon_ID\tIncrease\tDecrease"]
    ids = {}

    def tagged(node):
        idx = len(ids) + 1
        ids[node.key] = idx
        tag = ("" if node.children else node.name) + f"<{idx}>"
        if node.parent:
            cafe.append(f"{tag}\t{rng.randint(20, 490)}\t{rng.randint(10, 367)}")
        if node.children:
            return "(" + ",".join(tagged(n) for n in reversed(node.children)) + ")" + tag
        return tag

    def timed(n):
        name = "(" + ",".join(timed(c) for c in n.children) + ")" if n.children else n.name
        return name + (f":{n.parent.age - n.age:.6g}" if n.parent else "")

    report = "Tree:" + timed(tree.root) + ";\n# IDs of nodes:" + tagged(tree.root)
    kary = ["species\tchr\tstart\tend\tgroup"]
    lengths = {}
    for j, (t, n) in enumerate(CHRS.items()):
        values = {}
        for i in range(n):
            prefix = {"Bra": "A", "Bol": "C", "Bni": "B", "Ath": "At", "Cle": "Th", "Cpa": "Cp"}.get(t, t)
            cname = f"{prefix}{i + 1:02d}"
            size = rng.randint(920, 1890)
            values[cname] = size
            intervals = [0] + sorted(rng.sample(range(130, size - 100, 86), rng.randint(1, 3))) + [size]
            for ix, (a, b) in enumerate(zip(intervals, intervals[1:])):
                group = chr(65 + (i + 3 * ix + (j // 3)) % 8)
                kary.append(f"{t}\t{cname}\t{a + 1}\t{b}\t{group}")
        lengths[t] = values
        add(f"{t}.lens", "".join(f"{c}\t{v * 2050}\t{v}\n" for c, v in values.items()))
    series = []
    synthetic_link = None
    for left, right, age, nblocks in [
        ("Bra", "Bra", 0.34, 142),
        ("Bol", "Bol", 0.38, 131),
        ("Bni", "Bni", 0.32, 96),
        ("Bra", "Rsa", 0.23, 104),
        ("Bra", "Cle", 0.81, 225),
        ("Ath", "Ath", 1.14, 75),
        ("Cle", "Bol", 0.84, 195),
        ("Ath", "Cle", 0.74, 151),
        ("Bra", "Cpa", 1.22, 180),
        ("Cpa", "Bol", 1.28, 141),
        ("Ath", "Cpa", 1.09, 106),
    ]:
        output = io.StringIO()
        w = csv.writer(output, lineterminator="\n")
        w.writerow("id chr1 chr2 start1 end1 start2 end2 pvalue length ks_median block1 block2 ks".split())
        for i in range(1, nblocks + 1):
            u = rng.choice(list(lengths[left]))
            v = rng.choice([k for k in lengths[right] if right != left or k != u])
            n = rng.randint(6, 56)
            centre = rng.gauss(age, 0.05 if age < 0.5 else 0.097)
            if left == right and left != "Ath" and i % 3 == 0:
                centre = rng.gauss(1.14, 0.117)
            if i % 12 == 0:
                centre = rng.uniform(0.08, 1.95)
            xs, ys = [], []
            x, y = rng.randint(0, lengths[left][u] - 4 * n), rng.randint(0, lengths[right][v] - 4 * n)
            vals = []
            for k in range(n):
                x += rng.randint(1, 4)
                y += rng.randint(1, 4)
                xs.append(x)
                ys.append(y)
                vals.append(max(0.001, round(rng.gauss(centre, 0.036), 4)) if k or i % 9 else -1)
            if i % 4 == 0:
                ys.reverse()
            # Two synthetic cross-species blocks revisit the same reference
            # ranks as both arms of a focal self block. Keep the RNG stream intact.
            if left == right == "Bra" and not synthetic_link and 0.24 <= median(k for k in vals if k >= 0) <= 0.44:
                synthetic_link = ((u, xs), (v, ys))
            if (left, right) == ("Bra", "Cle") and i in (1, 2):
                u, xs = synthetic_link[i - 1]
                v = "Th01"
                n = len(xs)
                ys = [300 + 2 * j for j in range(n)]
                vals = [0.81 + 0.002 * j for j in range(n)]
            w.writerow(
                [
                    i,
                    u,
                    v,
                    xs[0],
                    xs[-1],
                    ys[0],
                    ys[-1],
                    rng.choice([0.001, 0.01, 0.04, 0.12]),
                    n,
                    median(k for k in vals if k >= 0),
                    *["_".join(map(str, part)) for part in (xs, ys, vals)],
                ]
            )
        series.append(
            Pair(
                name=f"{left} × {right}",
                left=left,
                right=right,
                method="blockinfo",
                blocks=add(f"{left}_{right}.blockinfo.csv", output.getvalue()),
                lens1=f"{left}.lens",
                lens2=f"{right}.lens",
            )
        )
    # Separate simulated ortholog distances. No orthology is inferred from the blocks.
    rates = ["Focal_Species\tSister_Species\tOut_Species\tAB\tAB_SD\tAO\tAO_SD\tBO\tBO_SD"]
    for b, ab, bc, bp in (
        ("Bol", 0.12, 0.84, 1.28),
        ("Bni", 0.175, 0.80, 1.26),
        ("Rsa", 0.23, 0.76, 1.20),
        ("Ath", 0.61, 0.74, 1.09),
    ):
        for o, ao, bo in [("Cle", 0.81, bc), ("Cpa", 1.22, bp)]:
            rates.append(f"Bra\t{b}\t{o}\t{ab}\t.012\t{ao}\t.02\t{bo}\t.015")
    rates.extend(
        [
            "Bra\tBol\tRsa\t.12\t.012\t.23\t.012\t.27\t.012",
            "Bol\tBra\tCle\t.12\t.012\t.84\t.015\t.81\t.02",
            "Bol\tBra\tCpa\t.12\t.012\t1.28\t.015\t1.22\t.02",
        ]
    )
    # A small, independent root-HOG example. Do not pretend these families
    # produced the unrelated synthetic CAFE branch totals above.
    hogs = ["HOG\tOG\tGene Tree Parent Clade\t" + "\t".join(NAMES)]
    trees = ["method\tOG\tnewick"]
    for j in range(1, 49):
        counts = [rng.choice([0, 1, 1, 1, 2, 2, 3, 5, 7]) for _ in NAMES]
        if j % 7 == 0:
            counts = [1] * 8
        elif j % 8 == 0:
            counts = [1] * 6 + [0, 0]
        elif j % 13 == 0:
            counts = [0] * 6 + [1, 2]
        tokens = [", ".join(f"{t}_sim{j:04d}_{k + 1}" for k in range(n)) for t, n in zip(NAMES, counts)]
        hogs.append(f"N0.HOG{j:07d}\tOG{j:07d}\tn0\t" + "\t".join(tokens))
        if j in (1, 2, 41):
            # Use the simulated N0 members verbatim, including the outside taxa.
            members = [cell.split(", ") if cell else [] for cell in tokens]
            for method in ["A", "B"] if j != 2 else ["A"]:
                left = [row.copy() for row in members]
                if method == "B":
                    left[1].reverse()
                groups = []
                while all(left[:4]):
                    a, b, c, d = (row.pop(0) for row in left[:4])
                    groups.append(f"((({a},{b}),{c}),{d})")
                groups.extend(t for row in left for t in row)
                trees.append(f"{method}\tOG{j:07d}\t({','.join(groups)});")
    patterns = [
        "((((Bra,Bol),Bni),Rsa),(Ath,Cru),(Cle,Cpa));",
        "((((Bra,Bni),Bol),Rsa),(Cru,Ath),(Cle,Cpa));",
        "((((Bra,Bol),Bni),Rsa),(Ath,Cru),(Cpa,Cle));",
        "((((Bol,Bni),Bra),Rsa),(Cru,Ath),(Cle,Cpa));",
        "((((Bra,Bol),Bni),Rsa),(Ath,Cle),(Cpa,Cru));",
        "(((Bra,Bol),Bni),(Ath,Cru),Rsa);",
        "(((Bra,Bol),Bni),(Ath,Cru),(Cpa,Cle));",
        "(((Bra,Bol),(Bni,Rsa)),(Ath,Cru),(Cle,Cpa));",
    ]
    votes = ["locus\tnewick"] + [f"Sim{i + 1:02d}\t{patterns[(5 * i) % 8]}" for i in range(36)]
    project = Project(
        name="Brassicales · simulated",
        tree=add("FigTree.tre", DATE),
        scale=100,
        gene_trees=add("simulated_trees.tsv", "\n".join(votes)),
        copy_trees=add("copy_trees.tsv", "\n".join(trees)),
        alt_tree=add("other.nwk", "((Cle,Cpa),((((Bra,Bol),Bni),Rsa),(Ath,Cru)));"),
        orthogroups=add("N0.tsv", "\n".join(hogs)),
        rates=add("ortholog_modes.tsv", "\n".join(rates)),
        species=add("species.tsv", "id\tlabel\n" + "".join(f"{k}\t{v}\n" for k, v in NAMES.items())),
        cafe=add("Base_clade_results.txt", "\n".join(cafe)),
        report=add("Base_report.cafe", report),
        pairs=series,
        tracks=[Track(file=add("segments.tsv", "\n".join(kary)))],
    )
    study = Study(project, {k: sources[k] for k in project.references()}, demo=True)
    view = View(
        outgroups=["Cle", "Cpa"],
        comparison=series[0].name,
        focus="Bra",
        window=(0.24, 0.44),
        x_max=2,
        ks_overlay="species",
        ks_taxon="Bra",
        rate_focal="Bra",
        rate_series=series[0].name,
        arrangements=[
            Arrangement(
                name="Model 1",
                clade="Ath|Bni|Bol|Bra|Cru|Rsa",
                source="Simulation only. A single-copy block order for testing neighborhoods.",
                chromosomes=[
                    {"name": "Anc1", "groups": ["A", "D", "G"]},
                    {"name": "Anc2", "groups": ["B", "E", "C"]},
                    {"name": "Anc3", "groups": ["F", "H"]},
                ],
            )
        ],
        events=[
            Event(
                name="H1",
                branch="Bni|Bol|Bra|Rsa",
                kind="WGT",
                source=series[0].name,
                interval=(0.24, 0.44),
                evidence="Simulation · compare Bra, Bol and Bni. Ploidy not inferred from Ks.",
            ),
            Event(
                name="H2",
                branch="Ath|Bni|Bol|Bra|Cru|Rsa",
                kind="WGD",
                source="Ath × Ath",
                interval=(0.93, 1.37),
                evidence="Simulation · investigate the ingroup stem.",
            ),
        ],
    )
    return study.analyse(view)
