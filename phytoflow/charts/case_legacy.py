"""Additional independent teaching datasets for the first 31 views."""

import itertools

import numpy as np
import pandas as pd

from .plant_examples import frame

# Some original one-click demos intentionally compare different visual
# treatments of the same data. Give them independent case-library inputs.
FRESH_BOTH = {"violin_box", "raincloud", "pcoa_plot", "ma_plot", "gwas_qq", "enrich_bubble"}


def extra_table(key, variant):
    import hashlib

    seed = int.from_bytes(hashlib.sha256(f"plant/legacy/v1/{key}/{variant}".encode()).digest()[:8], "big")
    rng = np.random.default_rng(seed)
    alt = bool(variant)
    if key == "grouped_bar":
        return frame(
            "Species Treatment Value Replicate",
            [
                [crop, dose, round(rng.normal(16 + i * 3 + j * (i - 2.3), 1.6), 2), k + 1]
                for i, crop in enumerate(["Barley", "Wheat", "Rice", "Sorghum"])
                for j, dose in enumerate(["Full N", "Half N", "Low N"])
                for k in range(5)
            ],
        )
    if key == "stacked_bar":
        return frame(
            "Sample Category Count",
            [
                [stage, tissue, value]
                for stage, v in zip(
                    ["V4", "V8", "R1", "R3", "R6"],
                    [[4, 7, 6, 0], [6, 10, 13, 0], [7, 13, 18, 2], [7, 11, 21, 9], [6, 8, 18, 28]],
                )
                for tissue, value in zip(["Root", "Leaf", "Stem", "Grain"], v)
            ],
        )
    if key == "pie_donut":
        return frame(
            "Category Count", [["Single-copy", 825], ["Duplicated", 59], ["Fragmented", 28], ["Missing", 21]]
        )
    if key == "radar_chart":
        return frame(
            "Trait Early Middle Late",
            [
                [a, *rng.integers(32, 99, 3)]
                for a in ["Yield", "Oil", "Height", "Pod count", "Seed size", "Vigour", "Branching"]
            ],
        )
    if key == "hist_kde":
        return frame(
            "ID Group Length",
            [
                [f"{k[:1]}{j:03}", k, int(rng.lognormal(mu, 0.55))]
                for k, mu in [("Core", 7.3), ("Specific", 6.7), ("Accessory", 7)]
                for j in range(180)
            ],
        )
    if key in ("box_jitter", "violin_box", "raincloud"):
        configs = {
            "box_jitter": (["Clear", "Low salt", "High salt"], [29, 23, 16], 4, "Root_cm"),
            "violin_box": (
                (["WW", "Mild", "Severe", "Recovery"], [45, 39, 27, 38], 5.6, "SPAD")
                if alt
                else (["Zinc 0", "Zinc 1", "Zinc 2"], [31, 39, 54], 6.8, "Zn_mg_kg")
            ),
            "raincloud": (
                (["North", "East", "South"], [86, 72, 63], 8.9, "Days")
                if alt
                else (["Elite", "Landrace", "Wild"], [39, 31, 22], 4.5, "TKW_g")
            ),
        }
        groups, mu, sd, field = configs[key]
        return frame(
            ["Sample", "Group", field],
            [
                [f"P{i + 1}-{j:03}", g, round(max(0.1, rng.normal(mu[i] + (sd if j % 5 == 0 else 0), sd)), 2)]
                for i, g in enumerate(groups)
                for j in range(28 + 4 * i)
            ],
        )
    if key == "scatter_reg":
        return frame(
            "Sample Group X Y",
            [
                [f"{g}-{i + 1:02}", g, round(x, 3), round(1.72 * x + rng.normal(3, 3), 3)]
                for g in ["Sun", "Shade"]
                for i, x in enumerate(rng.uniform(2, 22, 38))
            ],
        )
    if key == "line_area":
        return frame(
            "Day Group Value",
            [
                [t, g, round(8 + 52 / (1 + np.exp(-(t - 21 + i * 4) / 6)) + rng.normal(0, 1.5), 2)]
                for i, g in enumerate(["Cultivar A", "Cultivar B", "Cultivar C"])
                for t in range(1, 50, 4)
                for k in range(4)
            ],
        )
    if key == "pca_score":
        groups = ["Winter", "Spring", "Semi-winter"]
        means = rng.normal(45, 7, (3, 7))
        return frame(
            "Sample Group Height Branches Seeds Pods TGW Oil Flowering",
            [
                [f"L{i + 1}-{j + 1:02}", g, *np.round(rng.normal(means[i], 4), 3)]
                for i, g in enumerate(groups)
                for j in range(10)
            ],
        )
    if key == "pcoa_plot":
        groups = ["Young", "Mature", "Old"] if alt else ["Root", "Rhizosphere", "Bulk soil"]
        base = rng.gamma(1, 1, (3, 12))
        return frame(
            ["Sample", "Group", *[f"{'Met' if alt else 'ASV'}{i:02}" for i in range(12)]],
            [
                [f"A{i + 1}-{j + 1:02}", g, *rng.multinomial(180, row / row.sum())]
                for i, g in enumerate(groups)
                for j in range(7)
                for row in [base[i] + rng.uniform(0, 1, 12)]
            ],
        )
    if key == "corr_heatmap":
        z = rng.normal(size=(3, 72))
        m = rng.normal(size=(7, 3)) @ z + rng.normal(0, 0.7, (7, 72))
        return frame(
            "Line Root_mass Leaf_area Water_use Biomass Yield Seed_mass Pod_count",
            [[f"B{i:03}", *np.round(50 + 5 * v, 3)] for i, v in enumerate(m.T)],
        )
    if key == "cluster_heatmap":
        return frame(
            ["gene_id", *[f"{s}_{r}" for s in ["Bud", "Open", "Senescent", "Pod"] for r in (1, 2, 3)]],
            [
                [
                    f"OsMADS{i + 1:02}",
                    *np.round(np.maximum(0, rng.normal(np.repeat(np.roll([3, 7, 1, 2], i % 4), 3), 0.72)), 3),
                ]
                for i in range(20)
            ],
        )
    if key in {"venn_petal", "upset_plot", "network_venn"}:
        groups = {
            "venn_petal": ["Leaf", "Seed", "Root"],
            "upset_plot": ["At", "Br", "Bo", "Bn", "Rs"],
            "network_venn": ["Red", "Blue", "Far-red", "White"],
        }[key]
        memberships = {
            g: sorted(
                rng.choice(
                    92 if key == "network_venn" else 206,
                    size=(37 + 3 * i if key == "network_venn" else 99 + 8 * i),
                    replace=False,
                )
            )
            for i, g in enumerate(groups)
        }
        if key == "network_venn":
            return frame("group member", [[g, f"Light{n:03}"] for g, ids in memberships.items() for n in ids])
        return pd.DataFrame(
            {
                g: pd.Series([f"{'OG' if key == 'upset_plot' else 'Prot'}{v:04}" for v in ids])
                for g, ids in memberships.items()
            }
        ).fillna("")
    if key == "sankey_alluvial":
        return frame(
            "Source Target Value",
            [
                ["Core", "Conserved", 69],
                ["Core", "Variable", 11],
                ["Accessory", "Conserved", 13],
                ["Accessory", "Variable", 47],
                ["Conserved", "Transport", 32],
                ["Conserved", "Growth", 50],
                ["Variable", "Defence", 40],
                ["Variable", "Growth", 18],
            ],
        )
    if key in {"volcano_plot", "ma_plot"}:
        n = (650 if alt else 460) if key == "ma_plot" else 820
        mean = np.exp(rng.uniform(0, 9, n))
        effects = rng.normal(0, 1.91 / (1 + mean**0.29) + 0.23, n)
        effects[::11] += rng.choice([-1, 1], size=len(effects[::11])) * rng.uniform(
            1.7, 5.0, size=len(effects[::11])
        )
        p = np.minimum(1, 2 * np.power(10.0, -np.abs(effects) * rng.uniform(1.1, 3.7, n)))
        prefix = "Bn" if key == "volcano_plot" else "Zm" if alt else "Os"
        return frame(
            "gene_id baseMean log2FoldChange padj",
            [
                [f"{prefix}G{i + 1:04}", round(m, 3), round(e, 5), f"{q:.7g}"]
                for i, (m, e, q) in enumerate(zip(mean, effects, p))
            ],
        )
    if key == "enrich_bubble":
        pathways = (
            [
                "Fatty acid storage",
                "Lipid transport",
                "Seed coat",
                "Protein folding",
                "Carbon fixation",
                "Acyl transfer",
                "Photosynthesis",
                "Fatty acid synthesis",
                "Cell wall",
                "Sucrose transport",
            ]
            if alt
            else [
                "Root development",
                "Ion transport",
                "Water response",
                "Cell division",
                "Osmotic stress",
                "Vacuole",
                "Membrane",
                "Cell wall",
                "Aquaporin activity",
                "Potassium transport",
            ]
        )
        return frame(
            "term_name ontology count rich_factor padj",
            [
                [
                    name,
                    "Set " + str(1 + i // 5),
                    n,
                    round(n / (n + int(rng.integers(20, 120))), 3),
                    f"{10 ** rng.uniform(-12, -1.4):.8g}",
                ]
                for i, name in enumerate(pathways)
                for n in [int(rng.integers(7, 60))]
            ],
        )
    if key == "chrom_map":
        return frame(
            "gene_id chrom start chrom_len group",
            [
                [
                    f"OsNAC{i + 1:02}",
                    f"Chr{j + 1}",
                    int(rng.integers(10000, length)),
                    length,
                    ["NAC-I", "NAC-II", "NAC-III"][i % 3],
                ]
                for i in range(36)
                for j in [i % 6]
                for length in [int((38 - j * 2) * 1e6)]
            ],
        )
    if key == "gene_structure_track":
        rows = []
        for i in range(8):
            start = 1
            for j in range(4 + i % 3):
                end = start + int(rng.integers(35, 185))
                rows.append([f"BrNAC{i + 1:02}", "UTR" if j in (0, 3 + i % 3) else "CDS", start, end])
                start = end + int(rng.integers(25, 281))
        return frame("gene_id feature start end", rows)
    if key == "gwas_manhattan":
        return frame(
            "SNP CHR BP P",
            [
                [f"M{i:04}", f"Chr{j + 1}", (i % 170 + 1) * 120000, f"{prob:.6g}"]
                for i in range(1020)
                for j in [i // 170]
                for prob in [
                    10 ** (-rng.uniform(5, 10))
                    if 387 <= i <= 394 or 722 <= i <= 724
                    else rng.uniform(0.0001, 1)
                ]
            ],
        )
    if key == "gwas_qq":
        p = rng.uniform(0.00001, 1, 1300 if alt else 980)
        if alt:
            p[::100] = 10 ** (-rng.uniform(3, 9, len(p[::100])))
        return frame("Marker P", [[f"v{i:04}", f"{v:.12g}"] for i, v in enumerate(p)])
    if key == "synteny_atlas":
        rows = []
        for i, (a, b) in enumerate([("Chr1", "Chr3"), ("Chr2", "Chr1"), ("Chr3", "Chr2")]):
            for j in range(14):
                x = j * 840000 + 1830000
                y = (13 - j if i == 1 else j) * 982000 + 2710000
                rows.append(
                    [
                        f"Blk{i + 1}",
                        "Rice",
                        a,
                        19500000,
                        x,
                        x + 2200,
                        f"Os{i + 1}.{j + 1}",
                        "+",
                        "Sorghum",
                        b,
                        20800000,
                        y,
                        y + 3330,
                        f"Sb{i + 1}.{j + 1}",
                        "-" if i == 1 else "+",
                    ]
                )
        fields = [
            "block",
            *[
                f"{k}_{s}"
                for s in "ab"
                for k in ("genome", "chr", "length", "start", "end", "gene", "strand")
            ],
        ]
        return frame(fields, rows)
    if key == "genome_circos":
        bins = [36, 42, 38, 32, 41]
        rows = []
        for i, n in enumerate(bins):
            for j in range(n):
                link = j % 11 == 2
                rows.append(
                    [
                        f"C{i + 1:02}",
                        j * 400000 + 1,
                        (j + 1) * 400000,
                        400000 * n,
                        f"L{i + 1}" if j == 13 else "",
                        round(np.sin(0.28 * j + i), 3),
                        int(rng.poisson(18)),
                        round(rng.normal(0, 1.8), 3),
                        f"C{(i + 1) % 5 + 1:02}" if link else "",
                        400000 * (j % 29) + 5000 if link else "",
                    ]
                )
        return frame("chrom start end length label log2fc density trait_score to_chr to_pos", rows)
    if key == "interaction_network":
        rows = [
            [a, b, round(rng.uniform(0.24, 0.96), 3), "TF to gene"]
            for a in ["MYB1", "bHLH2", "WRKY3"]
            for b in rng.choice(["CHS", "CHI", "F3H", "DFR", "ANS", "UGT"], 4, replace=False)
        ]
        rows.extend(
            [a, b, round(rng.uniform(0.34, 0.91), 3), "Gene to compound"]
            for a, b in zip(
                ["CHS", "CHI", "F3H", "DFR", "ANS", "UGT"],
                ["Chalcone", "Flavanone", "Flavonol", "Pigment", "Pigment", "Glycoside"],
            )
        )
        return frame("source target weight relation", rows)
    if key == "radial_heatmap":
        return frame(
            "gene group T0 T1 T2 T3 T4 T5 T6 T7",
            [
                [
                    f"P{i + 1:02}",
                    ["Early", "Middle", "Late"][i % 3],
                    *np.round(
                        5 + np.cos(np.arange(8) * np.pi / 4 - i % 3 * 1.8) * 3 + rng.normal(0, 0.5, 8), 3
                    ),
                ]
                for i in range(33)
            ],
        )
    if key == "sample_map":
        clusters = [(-112, 38, "Americas"), (9, 47, "Europe"), (113, 32, "Asia"), (26, -18, "Africa")]
        return frame(
            "sample lon lat group",
            [
                [f"S{i + 1}-{j + 1}", round(rng.normal(x, 2.1), 3), round(rng.normal(y, 1.5), 3), pop]
                for i, (x, y, pop) in enumerate(clusters)
                for j in range(9)
            ],
        )
    if key == "module_trait":
        return frame(
            "module trait r padj",
            [
                [m, t, round(q, 3), round(0.59 * np.exp(-5.2 * abs(q)), 6)]
                for m, t in itertools.product(
                    ["M1", "M2", "M3", "M4", "M5", "M6"], ["Oil", "Protein", "Starch", "Seed mass", "Pods"]
                )
                for q in [rng.uniform(-0.89, 0.92)]
            ],
        )
    raise ValueError(f"Unregistered legacy chart {key}.")
