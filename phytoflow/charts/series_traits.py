"""Synthetic field trials and matched physiology examples."""

import numpy as np
import pandas as pd

from .series_common import (
    bivariate,
    correlations,
    heat,
    interval,
    map_sites,
    paired,
    table,
    triangle,
    values,
    wide,
)


def tomato(rng):
    days = [0, 2, 4, 6, 8]
    stages = ["Breaker", "Turning", "Pink", "Light red", "Red"]
    groups = np.repeat(stages, 18)
    samples = [f"T{i + 1:03}" for i in range(len(groups))]
    z = np.repeat(np.linspace(0, 1, len(stages)), 18)
    u = z + rng.normal(0, 0.075, len(z))
    lyco = rng.lognormal(0.97 + u * 3, 0.29)
    beta = rng.lognormal(1.4 + u, 0.22)
    green = rng.lognormal(3.4 - u * 3.3, 0.33)
    brix = 4.3 + 1.5 * u + rng.normal(0, 0.46, len(u))
    firm = 20 - 13 * u + rng.normal(0, 1.4, len(u))
    shade = 15 + 64 * u + rng.normal(0, 3, len(u))
    exposed = shade + 3.5 + rng.normal(0, 3, len(u))
    pigments = ["Lycopene", "Carotene", "Chlorophyll"]
    traits = pd.DataFrame(dict(zip(pigments, [lyco, beta, green])), dtype=float)
    traits["Brix"] = brix
    traits["Firmness"] = firm
    traits["Colour"] = (shade + exposed) / 2
    means = np.column_stack([traits[groups == c].mean().to_numpy() for c in stages])
    return {
        "line_area": table(
            "Day Group Value",
            ([day, k, v] for day, g in zip(days, stages) for k in pigments for v in traits[k][groups == g]),
        ),
        "stacked_bar": table(
            "Sample Category Value", ([g, k, traits[k][groups == g].sum()] for g in stages for k in pigments)
        ),
        "ternary": triangle(samples, groups, [k.lower() for k in pigments], traits[pigments].to_numpy()),
        "violin_box": values(groups, firm),
        "corr_heatmap": traits,
        "pca_score": wide(samples, groups, list(traits), traits.to_numpy()),
        "annotated_matrix": heat(
            list(traits),
            ["Pigment"] * 3 + ["Quality"] * 3,
            stages,
            ["Early", "Early", "Mid", "Late", "Late"],
            means,
        ),
        "joint_marginal": bivariate(groups, brix, firm),
        "ridge_density": values(groups, lyco),
        "paired_change": paired(samples, "Shade", "Exposed", shade, exposed),
    }


def wheat(rng):
    sites = ["Plains", "Upland", "Valley", "Coast"]
    lines = ["Check", "W1", "W2", "W3", "W4", "W5"]
    effect = np.array(
        [
            [0, 0.42, 0.24, -0.32, 0.7, -0.21],
            [0, 0.63, 0.04, 0.24, 0.17, -0.4],
            [0, -0.12, 0.72, -0.14, 0.88, 0.47],
            [0, 0.35, 0.93, 0.14, -0.32, 0.48],
        ]
    )
    layout = []
    data = []
    for s, site in enumerate(sites):
        for block in range(8):
            shift = rng.normal(0, 0.22)
            for col, j in enumerate(rng.permutation(len(lines))):
                ears = round(rng.normal(476 + 15 * s - 10 * j, 42))
                yield_t = round(
                    [6.5, 5.35, 7.21, 6.18][s]
                    + effect[s, j]
                    + 0.004 * (ears - 470)
                    + shift
                    + rng.normal(0, 0.24),
                    3,
                )
                missing = s == 0 and block == 2 and j == 1
                if s == 0:
                    layout.append(
                        [
                            block + 1,
                            col + 1 + int(col >= 3),
                            f"P{block + 1}.{col + 1}",
                            f"B{block + 1}",
                            lines[j],
                            "" if missing else yield_t,
                        ]
                    )
                data.append(
                    [
                        site,
                        block + 1,
                        lines[j],
                        np.nan if missing else yield_t,
                        ears,
                        rng.normal(36 + j + s, 2),
                        rng.normal(8 - j * 0.45 + s * 0.3, 1),
                        rng.normal(12 + 0.31 * s + 0.08 * j, 0.5),
                    ]
                )
    df = table("Site Block Line Yield Ears TGW Lodging Protein", data)
    observed = df.dropna(subset=["Yield"])
    pivot = df.pivot(index=["Site", "Block"], columns="Line", values="Yield")
    pairs = pivot[["Check", "W1"]]
    stats = [
        interval(f"{s} · {line}", (pivot.loc[s, line] - pivot.loc[s, "Check"]).dropna(), line)
        for s in sites
        for line in ("W1", "W2")
    ]
    means = df.groupby("Line")[["Yield", "Ears", "TGW", "Lodging", "Protein"]].mean()
    scaled = 100 * (means - means.min()) / (means.max() - means.min())
    scaled["Lodging"] = 100 - scaled["Lodging"]
    bars = observed[observed.Line.isin(lines[:3])]
    return {
        "field_layout": table("row column plot block genotype value", layout),
        "reaction_norm": table(
            "genotype environment replicate value", observed[["Line", "Site", "Block", "Yield"]].to_numpy()
        ),
        "forest_interval": table("label estimate low high group", stats),
        "grouped_bar": table("Sample Group Value", bars[["Site", "Line", "Yield"]].to_numpy()),
        "paired_change": paired([f"{s}.{b}" for s, b in pairs.index], "Check", "W1", pairs.Check, pairs.W1),
        "raincloud": values(observed.Site, observed.Yield),
        "scatter_reg": bivariate(observed.Site, observed.Ears, observed.Yield),
        "ecdf": values(observed.Line, observed.Yield),
        "radar_chart": table(["Trait", *lines[:4]], ([k, *scaled.loc[lines[:4], k]] for k in scaled)),
        "box_jitter": values(df.Line, df.TGW),
    }


def sorghum(rng):
    groups = ["S1", "S2", "S3", "S4"]
    hours = [0, 2, 8, 24]
    plants = np.repeat(groups, 16)
    names = [f"{g}.{i % 16 + 1:02}" for i, g in enumerate(plants)]
    n = len(plants)
    x = np.arange(n) // 16
    response = (np.array([0.55, 0.8, 0.41, 0.7])[x] + rng.normal(0, 0.1, n))[:, None]
    curve = response * np.array([0, 0.25, 0.64, 1.0])
    water = rng.normal(61, 3, (n, 1)) + curve * 30 + rng.normal(0, 1.8, curve.shape)
    temp = rng.normal(34, 1.2, (n, 1)) - curve * 8 + rng.normal(0, 0.8, curve.shape)
    conduct = 86 + curve * 152 - 6 * (temp - 31) + rng.normal(0, 15, curve.shape)
    parts = rng.lognormal(np.array([1.6, 1.85, 2.0]) + np.column_stack((x * 0.18, x * -0.06, x * 0.02)), 0.21)
    roots, stems, leaves = parts.T
    diff = temp[:, -1] - temp[:, 0]
    traits = pd.DataFrame(
        {
            "Water": water[:, -1],
            "Temp": temp[:, -1],
            "Stomata": conduct[:, -1],
            "Root": roots,
            "Stem": stems,
            "Leaf": leaves,
        }
    )
    return {
        "paired_change": paired(names, "Dry", "24 h", water[:, 0], water[:, -1]),
        "reaction_norm": table(
            "genotype environment replicate value",
            ([g, f"{h} h", names[i], water[i, j]] for i, g in enumerate(plants) for j, h in enumerate(hours)),
        ),
        "line_area": table(
            "Time Group Value",
            ([h, g, conduct[i, j]] for j, h in enumerate(hours) for i, g in enumerate(plants)),
        ),
        "forest_interval": table(
            "label estimate low high group", (interval(g, diff[plants == g], "24 h − 0 h") for g in groups)
        ),
        "scatter_reg": bivariate(plants, temp[:, -1], conduct[:, -1]),
        "raincloud": values(plants, temp[:, 0]),
        "ridge_density": values(np.repeat([f"{h} h" for h in hours], n), water.T.ravel()),
        "joint_marginal": bivariate(plants, water[:, -1] - water[:, 0], -diff),
        "corr_heatmap": traits,
        "ternary": triangle(names, plants, ["root", "stem", "leaf"], parts),
    }


def pine(rng):
    origins = ["North", "South", "Coast", "Inland"]
    gardens = ["G1", "G2", "G3", "G4"]
    layout = []
    rows = []
    for j, site in enumerate(gardens):
        for block in range(4):
            for col, k in enumerate(rng.permutation(4)):
                name = f"{site}.{block + 1}.{col + 1}"
                start = round(rng.normal(24 + 2 * k, 2), 2)
                moisture = round(rng.normal(20 + 1.5 * j - block, 1.2), 2)
                light = round(rng.normal(75 + 3 * col, 4), 2)
                heat = round(rng.normal(17 + 1.8 * j, 1), 2)
                inc = round(
                    10 + (-1) ** k * 0.34 * (2 * j - 3) + 0.46 * k + 0.15 * (moisture - 18) + rng.normal(), 2
                )
                needle = round(rng.normal(72 + 9 * k + 1.2 * heat, 8), 2)
                diameter = round(4 + 0.14 * inc + rng.normal(0, 0.5), 2)
                crown = round(13 + 0.19 * start + rng.normal(0, 1.7), 2)
                rows.append(
                    [
                        name,
                        site,
                        block + 1,
                        origins[k],
                        start,
                        start + inc,
                        inc,
                        moisture,
                        light,
                        heat,
                        needle,
                        diameter,
                        crown,
                    ]
                )
                if j == 0:
                    layout.append([block + 1, col + 1, name, f"B{block + 1}", origins[k], inc])
    df = table(
        "Sample Garden Block Origin Initial Height Growth Water Light Temp Needle Diameter Crown", rows
    )
    group = df.Origin
    xs = ["Height", "Growth", "Needle", "Diameter", "Crown"]
    shape = df[xs]
    scaled = shape / shape.max()
    first = df[df.Garden == "G1"]
    means = df.groupby("Origin")[xs].mean()
    radar = 100 * means / means.max()
    site_avg = df.groupby(["Origin", "Garden"]).Growth.mean()
    coords = {"North": (125, 48), "South": (111, 26), "Coast": (119, 35), "Inland": (101, 32)}
    # Origins label collection sites, independent of garden row and column.
    return {
        "sample_map": map_sites(df.Sample, group, [coords[g] for g in group]),
        "ecdf": values(group, df.Height),
        "reaction_norm": table(
            "genotype environment replicate value", df[["Origin", "Garden", "Block", "Growth"]].to_numpy()
        ),
        "forest_interval": table(
            "label estimate low high group", [interval(g, site_avg.loc[g], "Garden means") for g in origins]
        ),
        "violin_box": values(group, df.Needle),
        "paired_change": paired(first.Sample, "Year 1", "Year 2", first.Initial, first.Height),
        "pcoa_plot": wide(df.Sample, group, xs, scaled.to_numpy()),
        "corr_links": correlations(dict(shape.items()), dict(df[["Water", "Light", "Temp"]].items())),
        "radar_chart": table(["Trait", *origins], ([k, *radar.loc[origins, k]] for k in xs)),
        "field_layout": table("row column plot block genotype value", layout),
    }


def phenotypes(key, rng):
    return {"tomato": tomato, "pine": pine, "sorghum": sorghum, "wheat": wheat}[key](rng)
