"""Deterministic, fictional plant datasets. No demonstration is a biological inference."""

import numpy as np
import pandas as pd

from .studio_catalog import STUDIO_IDS


def synteny_demo():
    rows = []
    genomes = ["B. rapa", "B. napus", "B. oleracea"]
    lengths = [[28, 34, 26], [32, 26, 31, 27], [28, 31, 32]]
    for pair in range(2):
        for j, (a, b, reverse) in enumerate(
            [(0, 0, False), (0, 1, True), (1, 1, False), (1, 2, False), (2, 2, True), (2, 3, False)]
        ):
            if pair:
                a, b = b, a
            for k in range(7):
                row = {"block": f"B{pair * 6 + j + 1:02}"}
                for side, g, index, rank in (("a", pair, a, k), ("b", pair + 1, b, 6 - k if reverse else k)):
                    length = lengths[g][index] * 1_000_000
                    chrom = ("A", "N", "C")[g] + f"{index + 1:02}"
                    start = int(length * (0.075 + 0.48 * (j % 2) + rank * 0.055 + 0.018 * pair))
                    row.update(
                        {
                            key + "_" + side: v
                            for key, v in zip(
                                ("genome", "chr", "length", "start", "end", "gene", "strand"),
                                (
                                    genomes[g],
                                    chrom,
                                    length,
                                    start,
                                    start + 47000 + k * 2300,
                                    f"{chrom}g{pair}{j}{rank}",
                                    "-" if (rank + index) % 3 == 1 else "+",
                                ),
                            )
                        }
                    )
                rows.append(row)
    return pd.DataFrame(rows)


def demo_table(chart):
    if chart not in STUDIO_IDS:
        raise KeyError(chart)
    rng = np.random.default_rng(601)
    if chart == "synteny_atlas":
        return synteny_demo()
    if chart == "genome_circos":
        rows = []
        chroms = ("A01", "A02", "A03", "A04", "C01", "C02", "C03", "C04")
        for i, ch in enumerate(chroms):
            count = 24 + (i * 5) % 13
            for j in range(count):
                rows.append(
                    (
                        ch,
                        (j * 1000000) + 1,
                        (j + 1) * 1000000,
                        count * 1000000,
                        f"WRKY{i + 1}" if j == 7 else "",
                        round(rng.normal(np.sin(j / 3), 0.55), 2),
                        int(rng.integers(1, 60)),
                        chroms[(i + 3 + j % 2) % 8] if j in (7, 16) else "",
                        (j + 3) * 1000000 if j in (7, 16) else "",
                    )
                )
        return pd.DataFrame(
            rows,
            columns=["chrom", "start", "end", "length", "label", "expression", "density", "to_chr", "to_pos"],
        )
    if chart == "network_venn":
        data = []
        for i, name in enumerate(["Drought", "Salt", "Cold"]):
            ids = [f"Gene{j:03}" for j in range(1, 6)]
            ids += [f"Pair{k}_{n}" for k in (i, (i + 1) % 3) for n in range(6 + i)]
            ids += [f"{name}{j:02}" for j in range(34 + i * 8)]
            data.extend((name, gene) for gene in ids)
        return pd.DataFrame(data, columns=["group", "member"])
    if chart == "interaction_network":
        rows = []
        for i, tf in enumerate(["WRKY18", "NAC2", "MYB4", "DREB1"]):
            for j in range(7):
                w = round(rng.uniform(0.4, 1), 2) * (-1 if (i + j) % 3 == 1 else 1)
                rows.append(
                    (tf, f"Gene{(5 * i + j) % 20 + 1:02}", w, "Activation" if w > 0 else "Repression")
                )
        return pd.DataFrame(rows, columns=["source", "target", "weight", "relation"])
    if chart == "sample_map":
        rows = []
        for i, (x, y) in enumerate(
            [
                (104.07, 30.65),
                (120.15, 30.28),
                (114.3, 30.6),
                (108.94, 34.34),
                (118.8, 32.05),
                (116.4, 39.9),
                (126.63, 45.75),
                (112.55, 37.87),
                (121.47, 31.23),
                (106.55, 29.57),
                (117.0, 36.65),
                (123.43, 41.8),
                (102.72, 25.04),
                (113.62, 34.75),
                (115.89, 28.68),
            ]
        ):
            for j in range(1 + i % 7):
                rows.append(
                    (f"S{len(rows) + 1:03}", x, y, ("Winter", "Spring", "Semi-winter")[(i + j // 2) % 3])
                )
        return pd.DataFrame(rows, columns=["sample", "lon", "lat", "group"])
    if chart == "radial_heatmap":
        rows = []
        for i in range(24):
            group = ["WRKY", "NAC", "MYB"][i // 8]
            values = np.sin(np.arange(6) * 0.93 + 2 * i // 8) + rng.normal(1.6, 0.35, 6)
            rows.append([group + str(i % 8 + 1), group, *values.round(2)])
        return pd.DataFrame(rows, columns=["gene", "group", "CK1", "CK2", "CK3", "T1", "T2", "T3"])
    return pd.DataFrame(
        [
            (m, t, round(r, 2), 0.018 if abs(r) > 0.62 else 0.42)
            for m in ["Blue", "Turquoise", "Yellow", "Green", "Brown", "Red", "Purple"]
            for t in ["Root length", "Biomass", "Leaf area", "Flowering", "Seed mass"]
            for r in [rng.uniform(-0.91, 0.91)]
        ],
        columns=["module", "trait", "r", "padj"],
    )
