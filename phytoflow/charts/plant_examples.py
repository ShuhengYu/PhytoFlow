"""Deterministic synthetic plant datasets. The two scenarios per chart are independent teaching examples."""

from __future__ import annotations

import itertools
from hashlib import sha256

import numpy as np
import pandas as pd


def frame(headers, rows):
    return pd.DataFrame(rows, columns=headers.split() if isinstance(headers, str) else headers)


def plant_table(key, variant=0):
    seed = int.from_bytes(sha256(f"PhytoFlow/plant/v1/{key}/{variant}".encode()).digest()[:8], "big")
    rng = np.random.default_rng(seed)
    alt = bool(variant)
    if key == "cis_track":
        genes = [f"{'OsNAC' if alt else 'BrTCP'}{i:02}" for i in range(1, 15 if alt else 12)]
        motifs = [
            ("ABRE", "Hormone"),
            ("G-box", "Light"),
            ("DRE", "Stress"),
            ("CAT-box", "Development"),
            ("TCA", "Hormone"),
            ("W-box", "Defense"),
        ]
        rows = []
        for i, gene in enumerate(genes):
            span = (1800 if alt else 2000) if i != 4 else 1150
            observations = [
                round(max(0, 3 + np.sin(i * 0.86 + j) * 2 + rng.normal(0, 0.5)), 2) for j in range(4)
            ]
            if alt and i in (3, 12):
                rows.append([gene, span if i == 3 else 0, "", "", "", *observations])
                continue
            for j in range(6 + i % 6):
                item = [
                    gene,
                    span,
                    str(-int(rng.integers(25, span))),
                    *motifs[rng.integers(len(motifs))],
                    *observations,
                ]
                rows.append(item)
                if j == 0 and i % 4 == 0:
                    rows.append(item)
        return frame(
            "gene_id scanned_bp position_bp motif category "
            + ("TPM_0h TPM_2h TPM_8h TPM_24h" if alt else "TPM_Root TPM_Leaf TPM_Bud TPM_Pod"),
            rows,
        )
    if key == "locus_arrows":
        rows = []
        for i, region in enumerate(["R1", "R2", "R3", "R4", "R5"] if alt else ["A03", "A08", "C03", "C08"]):
            origin = int(1e5 + i * 17231)
            pos = origin - 3800
            for j, fam in enumerate(["Flank", "TF", "Enzyme", "Enzyme", "Transport", "Flank"]):
                if (i == 1 and j == 2) or (alt and (i, j) in ((2, 1), (3, 4))):
                    pos += 350
                    continue
                end = pos + int(rng.integers(830, 1900))
                rows.append(
                    [
                        region,
                        f"{'Os' if alt else 'Bn'}{i + 1}.{j + 1}",
                        pos,
                        end,
                        "-" if j in ((0, 2, 3, 5) if i == 2 else (0, 5)) else "+",
                        fam,
                        origin,
                    ]
                )
                pos = end + int(rng.integers(210, 970))
        return frame("region gene_id start end strand family origin", rows)
    if key == "variant_lollipop":
        aa = "AVPLGMTYIKRS"
        length = 782 if alt else 488
        values = (
            [23, 82, 135, 245, 323, 414, 477, 545, 695, 747]
            if alt
            else [31, 85, 128, 190, 244, 244, 295, 355, 408, 463]
        )
        return frame(
            "variant residue length_aa consequence count",
            [
                [
                    f"{aa[values.index(pos)]}{pos}{aa[i + 1] if i != 7 else '*'}",
                    pos,
                    length,
                    "Stop gain" if i == 7 else "Conservative" if i % 4 == 1 else "Other missense",
                    int(rng.integers(2, 24)),
                ]
                for i, pos in enumerate(values)
            ],
        )
    if key == "sequence_logo":
        centers = "TGTCAAGTTTAC" if alt else "GACACGTGGTC"
        return frame(
            "position A C G T",
            [
                [
                    i + 1,
                    *rng.multinomial(
                        130, np.full(4, (1 - p) / 3) + np.eye(4)["ACGT".index(b)] * (p - (1 - p) / 3)
                    ),
                ]
                for i, b in enumerate(centers)
                for p in [rng.uniform(0.69, 0.98) if 1 < i < 9 else 0.5]
            ],
        )
    if key == "annotated_tree":
        rows = []
        taxa = ["NAC", "NAC", "NAC", "NAC"] if alt else ["TCP", "TCP", "TCP"]
        for i, gene in enumerate(taxa):
            group = f"Clade {chr(65 + i)}"
            rows.append(["Root", f"I{i}", 0.12 + i * 0.023, "", ""])
            for j in range(2):
                rows.append([f"I{i}", f"F{i}{j}", 0.065 + j * 0.032, "", ""])
                for k in range(2):
                    name = ("Os" if alt else "Br") + gene + str(4 * i + 2 * j + k + 1)
                    rows.append(
                        [
                            f"F{i}{j}",
                            name,
                            round(rng.uniform(0.04, 0.14), 4),
                            group,
                            round(rng.normal(i - 1, 0.65), 2) if alt else int(rng.integers(4, 20)),
                        ]
                    )
        return frame("parent child length group signal", rows)
    if key == "genome_windows":
        rows = []
        for i in range(5 if alt else 6):
            count = 37 + i * 3
            width = 200000 if alt else 500000
            for j in range(count):
                if 13 <= j <= 17 and i == 3:
                    continue
                effect = round(0.58 * np.sin(j * 0.5 + i * 0.4) + rng.normal(0, 0.2), 3)
                value = effect if alt else int(rng.poisson(12 + 29 * abs(j / count - 0.52)))
                rows.append(
                    [
                        ("Chr" if alt else "A") + f"{i + 1:02}",
                        j * width + 1,
                        (j + 1) * width,
                        value if j != 22 or i != 2 else "",
                        count * width,
                    ]
                )
        return frame("chrom start end signal length", rows)
    if key == "assembly_nx":
        assemblies = (
            [("Draft", 260, 0.87), ("Polished", 95, 1.0), ("Scaffold", 38, 0.63)]
            if not alt
            else [("Haplotype A", 125, 1.03), ("Haplotype B", 147, 1.04)]
        )
        rows = []
        for asm, n, sigma in assemblies:
            v = rng.lognormal(1, sigma, n)
            for i, length in enumerate(v / v.sum() * (395e6 if alt else 128e6)):
                rows.append([asm, f"ctg_{i:04}", round(length)])
        return frame("assembly contig length_bp", rows)
    if key == "pan_core_curve":
        n = 24 if alt else 12
        return frame(
            "occupancy families genomes",
            [
                [
                    k,
                    int(
                        17000
                        if k == n
                        else (9400 if alt else 4100) / k**1.4 + 1950 / (n + 1 - k) + rng.integers(0, 190)
                    ),
                    n,
                ]
                for k in range(1, n + 1)
            ],
        )
    if key == "haplotype_tile":
        rows = []
        for i in range(8 if alt else 10):
            for j in range(14 if alt else 11):
                a = (["Ref", "Alt", "Del"] if alt else list("ACTG"))[
                    (j + (i // 3 if j % 3 else i % 2)) % (3 if alt else 4)
                ]
                rows.append(
                    [
                        f"Hap{i + 1:02}",
                        f"{'InDel' if alt else 'S'}{j + 1}",
                        31020 + 97 * j + j * j,
                        a if (i, j) not in [(3, 6), (7, 4)] else ".",
                    ]
                )
        return frame("haplotype marker position allele", rows)
    if key == "ld_triangle":
        n = 9 if alt else 15
        pos = np.cumsum(rng.integers(330, 5300, n)) + 175000
        rows = []
        for i, j in itertools.combinations(range(n), 2):
            if alt and (i, j) in ((0, 3), (3, 5)):
                continue
            v = (
                rng.uniform(0.63, 0.99)
                if i // (3 if alt else 5) == j // (3 if alt else 5)
                else rng.uniform(0.01, 0.36)
            )
            rows.append([f"M{i + 1}", pos[i], f"M{j + 1}", pos[j], round(v, 3), "Chr2" if alt else "A03"])
        return frame("marker_a pos_a marker_b pos_b r2 chrom", rows)
    if key == "ancestry_q":
        pops = ["Coastal", "Valley", "Highland"] if alt else ["North", "Central", "South", "Wild"]
        k = 3 if alt else 4
        rows = []
        for j, name in enumerate(pops):
            for i in range(20 if alt else 25):
                weights = np.eye(k)[j] * 5 + 1
                v = rng.dirichlet(weights)
                rows.append([f"{name[0]}-{i + 1:02}", name, *np.round(v, 7)])
        return frame(["sample", "group", *[f"K{i + 1}" for i in range(k)]], rows)
    if key == "regional_assoc":
        n, center = (118, 61) if alt else (162, 75)
        rows = []
        for i in range(n):
            r2 = np.exp(-abs(i - center) / 14) * rng.uniform(0.64, 1.0)
            z = 1 + rng.uniform(0, 2) + 7 * r2
            rows.append(
                [
                    "Chr7" if alt else "A03",
                    f"v{i + 1:03}",
                    (8200000 if alt else 12300000) + i * 920,
                    f"{10**-z:.6g}" if i != center else "4.1e-11",
                    int(i == center),
                    1 if i == center else "" if i % 23 == 0 else round(r2, 4),
                    round(0.28 + 2.3 * (1 + np.sin(0.082 * i)) ** 2, 3),
                ]
            )
        return frame("chrom marker position pval lead r2 recombination", rows)
    if key == "matrix_bubble":
        rows = []
        ys = (
            ["Photosystem", "Cell wall", "ABA response", "Root growth", "Sugar export", "Defence"]
            if alt
            else ["FLC-A", "FLC-B", "FLC-C", "FT", "SOC1", "CO", "SVP"]
        )
        xs = ["Leaf", "Root", "Bud", "Flower", "Silique"] if alt else [f"Acc-{i:02}" for i in range(1, 9)]
        for i, y in enumerate(ys):
            for j, x in enumerate(xs):
                if (i, j) in ((2, 4), (5, 3)):
                    continue
                count = int(rng.integers(2, 48) if alt else rng.choice([0, 1, 1, 1, 2, 2, 3, 4]))
                value = round(rng.normal(0, 1.7), 2)
                prob = 10 ** (-rng.uniform(0, 3.4))
                rows.append([y, x, count, value, round(prob, 5)])
        return frame("row column size color padj", rows)
    if key == "annotated_matrix":
        categories = ["Early", "Late", "Sustained"] if alt else ["MYB", "WRKY", "NAC"]
        ts = ["0h", "4h", "12h", "24h"] if alt else ["Root", "Stem", "Leaf"]
        rows = []
        for i in range(12):
            k = i % 3 if alt else i // 4
            gene = ("Gene" if alt else categories[k]) + f"{i + 1:02}"
            for j, tissue in enumerate(ts):
                for r in range(1, 4):
                    v = max(0.0, rng.normal(2 + (j == k) * 4 + (alt and k == 2 and j >= 2) * 2, 0.6))
                    if alt and (i, j, r) in [(3, 1, 3), (7, 2, 1)]:
                        continue
                    rows.append([gene, f"{tissue}.{r}", categories[k], tissue, round(v, 3)])
        return frame("row column row_group col_group value", rows)
    if key == "enrichment_map":
        terms = (
            [
                "Seed growth",
                "Lipid storage",
                "Oil body",
                "FA elongation",
                "Photosystem",
                "Thylakoid",
                "Carbon fixation",
                "Cell division",
                "Cytokinesis",
                "Cuticle",
            ]
            if alt
            else [
                "Cold",
                "ABA",
                "Water loss",
                "Stomata",
                "Cell wall",
                "Lignin",
                "Xylem",
                "Chloroplast",
                "Light",
                "Flowering",
            ]
        )
        starts = [0, 3, 7, 9, 30, 33, 37, 60, 64, 90] if alt else [1, 5, 10, 13, 30, 33, 37, 60, 66, 84]
        rows = []
        for i, name in enumerate(terms):
            n = int(rng.integers(11, 17))
            p = round(10 ** (-rng.uniform(1.5, 6)), 8)
            for j in range(starts[i], starts[i] + n):
                rows.append([f"Set{i + 1:02}", f"{'Gm' if alt else 'At'}G{j:03}", n, p, name])
        return frame("term gene_id count padj description", rows)
    if key == "rank_enrichment":
        n = 560 if alt else 350
        score = rng.standard_normal(n)
        direction = -1 if alt else 1
        prob = np.exp(direction * 0.88 * score)
        hit = rng.choice(n, size=55 if alt else 31, p=prob / prob.sum(), replace=False)
        return frame(
            "gene_id metric hit",
            [[f"{'Os' if alt else 'At'}G{i:04}", round(s, 5), int(i in hit)] for i, s in enumerate(score)],
        )
    if key == "corr_links":
        env = (
            ["Soil N", "Soil P", "Soil K", "pH", "Water", "Clay", "CEC"]
            if alt
            else ["PAR", "Leaf T", "VPD", "Water", "CO2", "Wind", "Height", "LAI"]
        )
        traits = ["Root length", "Root mass", "P uptake"] if alt else ["Carbon gain", "Conductance", "Yield"]
        loadings = rng.normal(size=(len(env), 3))
        corr = np.corrcoef(loadings @ rng.normal(size=(3, 32)) + rng.normal(0, 0.55, (len(env), 32)))
        rows = [
            ["pair", env[i], env[j], round(corr[i, j], 3), ""]
            for i, j in itertools.combinations(range(len(env)), 2)
        ]
        for i, t in enumerate(traits):
            for j in range(i, len(env), 2):
                rows.append(
                    [
                        "link",
                        t,
                        env[j],
                        round(rng.uniform(-0.83, 0.85), 3),
                        round(rng.uniform(0.001, 0.108), 4),
                    ]
                )
        return frame("kind source target coefficient padj", rows)
    if key == "categorical_chord":
        groups = ["Leaf", "Root", "Stem", "Flower", "Seed"] if not alt else ["Early", "Middle", "Late"]
        states = ["Up", "Down"] if not alt else ["Storage", "Defence", "Transport", "Growth"]
        return frame(
            "source target weight", [[a, b, int(rng.integers(13, 240))] for a in groups for b in states]
        )
    if key == "network_comparison":
        conditions = ["Root", "Leaf", "Seed"] if alt else ["Control", "Water deficit"]
        nodes = (
            ["WRKY1", "NAC2", "MYB3", "ERF4", "bZIP5", "TCP6", "ARF7", "IAA8"]
            if alt
            else ["SOD", "CAT", "APX", "GR", "POD", "GST", "GPX", "MDHAR"]
        )
        rows = []
        for i, condition in enumerate(conditions):
            for j, k in itertools.combinations(range(len(nodes)), 2):
                if (j == 0 and k == 1) or rng.random() < (0.32 + 0.1 * i):
                    rows.append(
                        [
                            condition,
                            nodes[j],
                            nodes[k],
                            round(rng.choice([-1, 1]) * rng.uniform(0.31, 0.98), 3),
                        ]
                    )
        return frame("condition source target weight", rows)
    if key == "nested_treemap":
        groups = (
            {
                "Pigments": ["Carotene", "Lutein", "Chl a", "Chl b"],
                "Sugars": ["Sucrose", "Fructose", "Glucose"],
                "Acids": ["Citrate", "Malate", "Oxalate"],
            }
            if alt
            else {
                "Transcription": ["MYB", "TCP", "WRKY", "NAC"],
                "Signalling": ["RLK", "MAPK", "PP2C"],
                "Transport": ["ABC", "MATE", "SWEET"],
                "Growth": ["AUX", "SAUR", "GH3"],
            }
        )
        return frame(
            "parent item weight", [[g, k, int(rng.integers(25, 180))] for g, v in groups.items() for k in v]
        )
    if key == "effect_concordance":
        n = 1350 if alt else 940
        a = rng.normal(0, 1.5, n)
        b = (-0.68 if alt else 0.61) * a + rng.normal(0, 1.3, n)
        return frame(
            "gene_id effect_a effect_b padj_a padj_b",
            [
                [
                    f"G{i + 1:04}",
                    round(x, 4),
                    round(y, 4),
                    round(0.5 * np.exp(-1.71 * abs(x)), 7),
                    round(0.5 * np.exp(-1.65 * abs(y)), 7),
                ]
                for i, (x, y) in enumerate(zip(a, b))
            ],
        )
    if key == "forest_interval":
        traits = (
            ["Emergence", "Rooting", "Pod set", "Seed set", "Survival", "Regrowth", "Flowering", "Maturity"]
            if alt
            else ["North 1", "North 2", "East 1", "East 2", "South 1", "South 2", "West 1", "West 2"]
        )
        rows = []
        for i, name in enumerate(traits):
            v, h = (
                rng.normal(0.12, 0.33) if alt else rng.normal(0.6, 1.3),
                rng.uniform(0.12, 0.67) if alt else rng.uniform(0.61, 1.53),
            )
            points = [v, v - h, v + h]
            rows.append(
                [
                    name,
                    *np.round(np.exp(points) if alt else points, 3),
                    ("Early" if i < 4 else "Late") if alt else ("Irrigated" if i % 2 == 0 else "Dryland"),
                ]
            )
        return frame("label estimate low high group", rows)
    if key == "paired_change":
        rows = []
        for i in range(22 if alt else 16):
            plant = f"P{i + 1:02}"
            a = rng.normal(14 if alt else 43, 2.6 if alt else 5.3)
            b = a + rng.normal(5 if alt else -4.2, 2.6 if alt else 4.0)
            rows.append([plant, "Wilt" if alt else "Day 0", round(a, 2)])
            if not alt or i not in (4, 13):
                rows.append([plant, "Recovery" if alt else "Day 5", round(b, 2)])
        return frame("pair_id condition value", rows)
    if key == "ridge_density":
        groups = (
            ["Wild", "Landrace", "Elite", "Hybrid", "F2"] if alt else ["S1", "S2", "S3", "S4", "S5", "S6"]
        )
        return frame(
            "group value",
            [
                [
                    g,
                    round(
                        rng.normal(18 + i * 2.7, 1.7 + i * 0.38)
                        if alt
                        else rng.lognormal(2.7 + i * 0.21, 0.22),
                        3,
                    ),
                ]
                for i, g in enumerate(groups)
                for j in range(86)
            ],
        )
    if key == "ecdf":
        groups = ["Cool", "Ambient", "Warm"] if alt else ["Old cultivar", "New cultivar", "Landrace"]
        rows = [
            [g, round(rng.normal(68 - 4 * i, 5)) if alt else round(rng.lognormal(1.2 + i * 0.16, 0.36), 3)]
            for i, g in enumerate(groups)
            for j in range(90 + 25 * i)
        ]
        return frame("group value", rows)
    if key == "ternary":
        groups = ["Line A", "Line B", "Line C"] if alt else ["Control", "Low N", "Shade"]
        rows = []
        for i, g in enumerate(groups):
            for j in range(18):
                v = rng.dirichlet(np.array([2.9, 3.6, 4.1]) + np.eye(3)[i] * 8)
                if alt:
                    a, b = np.round(v[:2] * 100, 3)
                    row = [a, b, round(100 - a - b, 3)]
                else:
                    row = np.round(v * rng.uniform(10, 30), 4)
                rows.append([f"G{i + 1}-{j + 1:02}", *row, g])
        return frame("sample oil protein other group" if alt else "sample root stem leaf group", rows)
    if key == "joint_marginal":
        rows = []
        groups = ["Sun", "Shade"] if alt else ["Wild", "Cultivar", "Hybrid"]
        for i, g in enumerate(groups):
            for _ in range(105):
                x = rng.normal(14 + i * 4.7, 3)
                y = 38 - 0.63 * x + rng.normal(0, 3) if alt else 12 + 0.84 * x + rng.normal(0, 3.7)
                rows.append([round(x, 2), round(y, 2), g])
        return frame("x y group", rows)
    if key == "reaction_norm":
        rows = []
        envs = (
            ["Low N", "Medium N", "High N", "Very high N"]
            if alt
            else ["Site A", "Site B", "Site C", "Site D", "Site E"]
        )
        for i, line in enumerate(["Line A", "Line B", "Line C", "Line D"]):
            for j, site in enumerate(envs):
                if alt and i == 1 and j == 1:
                    continue
                for r in range(1 if alt and (i, j) == (2, 3) else 4):
                    avg = (
                        40 + 5 * i + (6 - i * 1.4) * j
                        if alt
                        else 5 + i * 0.35 + np.sin(i + j * 1.3) * 1.1 + 0.2 * j
                    )
                    rows.append([line, site, f"R{r + 1}", round(avg + rng.normal(0, 2 if alt else 0.32), 3)])
        return frame("genotype environment replicate value", rows)
    if key == "field_layout":
        rows = []
        for i in range(6 if not alt else 8):
            for j in range(10 if not alt else 8):
                if (i == 2 and j == 5) or (alt and j == 3):
                    continue
                block = i // (4 if alt else 3) * 2 + j // (4 if alt else 5)
                line = (13 * i + j * 7) % 15
                v = (
                    ""
                    if (i, j) in [(1, 2), (3, 6)]
                    else round(4 + 0.21 * i + 0.11 * line + rng.normal(0, 0.38), 2)
                )
                rows.append([i + 1, j + 1, f"P{i + 1}{j + 1:02}", f"Block {block + 1}", f"L{line + 1:02}", v])
        return frame("row column plot block genotype value", rows)
    raise ValueError(f"No plant case for {key!r}.")
