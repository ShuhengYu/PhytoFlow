"""Reproducible synthetic expression, metabolite and soil teaching data."""

from collections import Counter
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, hypergeom, pearsonr, ttest_ind

from .series_common import (
    association,
    bivariate,
    correlations,
    heat,
    member_frame,
    radial,
    sets_frame,
    table,
    triangle,
    values,
    wide,
)


def responses(key, rng):
    """Two contrasts, a common feature universe and complete term memberships."""
    potato = key == "potato"
    n = 480
    genes = np.array([f"{'St' if potato else 'Os'}G{i + 1:04}" for i in range(n)])
    terms = (
        [
            "Sugar turnover",
            "Starch",
            "Respiration",
            "Membrane",
            "Cold signal",
            "Lipid storage",
            "Transport",
            "Protein folding",
        ]
        if potato
        else [
            "Ion transport",
            "Osmotic response",
            "K uptake",
            "Water loss",
            "Salinity",
            "ROS removal",
            "Lipid transport",
            "Cell wall",
        ]
    )
    organs = ["Cold", "Warmed"] if potato else ["Root", "Leaf"]
    base = rng.uniform(4, 11, (n, 1))
    first = rng.normal(0, 0.3, (n, 1))
    first[:120] += rng.choice([-1, 1], (120, 1)) * rng.uniform(1.1, 3.8, (120, 1))
    second = first * rng.choice([0.8, 0.25, -0.7], (n, 1), p=[0.46, 0.3, 0.24]) + rng.normal(0, 0.38, (n, 1))
    second[130:185] += rng.choice([-2, 2], size=(55, 1))
    normal = rng.normal(base, 0.24, (n, 4))
    ref = normal if potato else rng.normal(base, 0.24, (n, 4))
    a = rng.normal(base + first, 0.24, (n, 4))
    b = rng.normal(base + second, 0.24, (n, 4))

    def test(treatment, control):
        fc = treatment.mean(1) - control.mean(1)
        p = ttest_ind(treatment, control, equal_var=False, axis=1).pvalue
        q = false_discovery_control(p)
        return fc, q, (np.abs(fc) >= 1) & (q < 0.05)

    x, qx, hx = test(a, normal)
    y, qy, hy = test(b, ref)
    table_a = table("gene_id log2FoldChange padj", zip(genes, x, qx))
    ma_case = (b, ref, y, qy) if potato else (a, normal, x, qx)
    v, w, fc, q = ma_case
    mean = np.exp2(np.column_stack((v, w))).mean(axis=1)
    # Overlapping sets are drawn from the universe, not from a clipped list of hits.
    masks = []
    for i in range(len(terms)):
        mask = np.zeros(n, bool)
        start = [0, 13, 26, 55, 64, 83, 90, 105][i]
        mask[start : start + 40] = True
        mask[rng.choice(np.arange(120, n), 24 + i * 3, replace=False)] = True
        masks.append(mask)
    bg = np.array([int(mask.sum()) for mask in masks])
    hits = np.array([int((mask & hx).sum()) for mask in masks])
    padj = false_discovery_control(hypergeom.sf(hits - 1, n, bg, hx.sum()))
    calls = table(
        "source target weight",
        (
            [g, d, int((ok & (sign * f > 0)).sum())]
            for g, f, ok in zip(organs, [x, y], [hx, hy])
            for sign, d in ((1, "Up"), (-1, "Down"))
        ),
    )
    control_names = (
        ["Baseline", "Cold", "Warm"] if potato else ["Root CK", "Root salt", "Leaf CK", "Leaf salt"]
    )
    m = np.column_stack((normal, a, b) if potato else (normal, a, ref, b))
    cols = [
        f"{group.replace(' ', '')[:3]}{i + 1}_{j + 1}"
        for i, group in enumerate(control_names)
        for j in range(4)
    ]
    focus = np.argsort(-np.abs(x))[:16]
    cls = np.where(x[focus] > 0, "Up", "Down")
    sets = {k: genes[h] for k, h in zip(organs, [hx, hy])}
    sets.update({k: genes[idx] for k, idx in zip(terms[: 3 if potato else 2], masks)})
    out = {
        "volcano_plot": table_a,
        "ma_plot": table("gene_id baseMean log2FoldChange padj", zip(genes, mean, fc, q)),
        "effect_concordance": table("gene_id effect_a effect_b padj_a padj_b", zip(genes, x, y, qx, qy)),
        "rank_enrichment": table("gene_id metric hit", zip(genes, x, masks[0].astype(int))),
        "enrich_bubble": table(
            "term_name rich_factor count padj ontology set_size",
            ([name, hits[i] / bg[i], hits[i], padj[i], "Sim", bg[i]] for i, name in enumerate(terms)),
        ),
        "enrichment_map": table(
            "term gene_id count padj description",
            (
                [f"Set{i + 1}", g, hits[i], padj[i], name]
                for i, name in enumerate(terms)
                for g in genes[masks[i] & hx]
            ),
        ),
        "categorical_chord": calls,
        "upset_plot" if potato else "venn_petal": sets_frame(sets),
    }
    if potato:

        def status(f, ok, prefix):
            return [prefix + " " + k for k in np.where(ok, np.where(f > 0, "Up", "Down"), "Below")]

        transitions = Counter(zip(status(x, hx, "Cold"), status(y, hy, "Warm")))
        out["sankey_alluvial"] = table(
            "Source Target Value", ([a, b, v] for (a, b), v in transitions.items())
        )
        out["radial_heatmap"] = radial(genes[focus], cls, cols, np.exp2(m[focus]))
    else:
        out["annotated_matrix"] = heat(genes[focus], cls, cols, np.repeat(control_names, 4), m[focus])
        out["matrix_bubble"] = table(
            "row column size color",
            (
                [k, g, int((idx & h).sum()), f[idx & h].mean()]
                for k, idx in zip(terms, masks)
                for g, f, h in zip(organs, [x, y], [hx, hy])
            ),
        )
    return out


def clock(rng):
    genes = [f"AtD{i + 1:02}" for i in range(32)]
    phases = ["Dawn", "Day", "Dusk", "Night"]
    times = list(range(0, 24, 3))
    groups = np.repeat(phases, 8)
    peaks = np.repeat([1, 7, 13, 19], 8) + rng.normal(0, 0.8, len(genes))
    signal = np.cos((np.array(times)[None, :] - peaks[:, None]) * np.pi / 12)
    levels = rng.uniform(12, 48, (32, 1)) + signal * rng.uniform(7, 11, (32, 1))
    data = rng.lognormal(np.log(levels)[:, :, None], 0.14, (32, 8, 4))
    avg = data.mean(axis=2)
    flat = data.reshape((len(genes), -1))
    samples = [f"T{h:02}.{r + 1}" for h in times for r in range(4)]
    markers = [0, 4, 8, 10, 16, 18, 24, 26]
    cols = [f"ZT{h:02}" for h in times]
    group_hits = {
        g: [s for s, v in zip(genes, avg) if v[2 * i : 2 * i + 2].mean() > v.mean()]
        for i, g in enumerate(phases)
    }
    return {
        "line_area": table(
            "Time Gene Value",
            ([h, genes[i], v] for i in (0, 8, 16) for j, h in enumerate(times) for v in data[i, j]),
        ),
        "radial_heatmap": radial(genes, groups, cols, avg),
        "annotated_matrix": heat(genes, groups, cols, ["Light"] * 4 + ["Dark"] * 4, avg),
        "cluster_heatmap": table(["gene_id", *samples], ([g, *row] for g, row in zip(genes, flat))),
        "pca_score": wide(samples, np.repeat(phases, 8), genes, flat.T),
        "grouped_bar": table(
            "Gene Condition TPM",
            (
                [genes[i], c, v]
                for i in (0, 9, 16, 18, 24)
                for j, c in [(0, "Dawn"), (4, "Dusk")]
                for v in data[i, j]
            ),
        ),
        "corr_heatmap": pd.DataFrame(flat[markers].T, columns=[genes[i] for i in markers]),
        "ecdf": values(np.tile(np.repeat(phases, 8), len(genes)), flat.ravel()),
        "network_venn": member_frame(group_hits),
        "ridge_density": values(np.repeat(cols, len(genes)), avg.T.ravel()),
    }


def soy(rng):
    compartments = ["Bulk", "Rhizosphere", "Endosphere"]
    groups = np.repeat(compartments, 14)
    samples = [f"S{i + 1:02}" for i in range(len(groups))]
    phyla = ["Bacillota", "Pseudomonadota", "Actinomycetota", "Bacteroidota"]
    taxa = [f"ASV{j + 1:02}" for j in range(24)]
    nutrient = rng.normal(0, 0.7, len(groups)) + np.repeat([-0.5, 0.1, 0.6], 14)
    soil = {
        "pH": 6.3 + nutrient * 0.31 + rng.normal(0, 0.14, len(groups)),
        "Nitrogen": 1.4 + nutrient * 0.2 + rng.normal(0, 0.11, len(groups)),
        "Carbon": 18 + nutrient * 2 + rng.normal(0, 1.3, len(groups)),
        "Moisture": 25 + nutrient * 1.5 + rng.normal(0, 3, len(groups)),
    }
    levels = np.array([[2, 5, 3, 4], [3, 8, 2, 1], [7, 4, 1, 1]])
    counts = []
    for i in range(len(groups)):
        w = rng.gamma(2, 1, 24) * np.repeat(levels[i // 14], 6)
        keep = rng.random(24) > np.clip(0.16 + 0.098 * (i // 14) + 0.09 * nutrient[i], 0.1, 0.55)
        keep[::6] = True
        # Some taxa are restricted to one compartment, others occur in two.
        idx = i // 14
        for j in range(3):
            if j != idx:
                keep[6 * j + 1 : 6 * j + 3] = False
        keep[6 * idx + 3] = False
        w *= keep
        counts.append(rng.multinomial(int(rng.integers(1400, 5600)), w / w.sum()))
    counts = np.array(counts)
    total = counts.sum(axis=1)
    rel = counts / total[:, None]
    richness = (counts > 0).sum(1)
    diversity = -(rel * np.log(np.maximum(rel, 1e-12))).sum(1)
    t = counts.reshape(len(samples), 4, 6).sum(2)
    detected, abundant = {}, {}
    matrix = []
    for comp in compartments:
        select = groups == comp
        freq = (counts[select] > 0).mean(0)
        pct = rel[select].mean(0)
        detected[comp] = [k for k, v in zip(taxa, freq) if v >= 0.5]
        abundant[comp] = [taxa[i] for i in np.argsort(-pct, kind="stable")[:8]]
        matrix.extend([taxa[i], comp, freq[i], 100 * pct[i]] for i in range(12))
    rh = counts[groups == compartments[1]].sum(0)
    return {
        "pcoa_plot": wide(samples, groups, taxa, counts),
        "stacked_bar": table(
            "Sample Category Count",
            ([g, p, n] for g in compartments for p, n in zip(phyla, t[groups == g].sum(0))),
        ),
        "venn_petal": sets_frame(detected),
        "network_venn": member_frame(abundant),
        "nested_treemap": table(
            "parent item weight", ([phyla[i // 6], taxa[i], v] for i, v in enumerate(rh) if v > 0)
        ),
        "corr_links": correlations(soil, {"Richness": richness, "Shannon": diversity}),
        "box_jitter": values(groups, richness),
        "joint_marginal": bivariate(groups, total, richness),
        "matrix_bubble": table("row column size color", matrix),
        "ternary": triangle(samples, groups, phyla[:3], t[:, :3]),
    }


def cotton(rng):
    stages = ["Elongation", "Secondary wall"]
    labels = np.repeat(stages, 12)
    names = [f"F{i + 1:02}" for i in range(24)]
    modules = [f"M{i + 1}" for i in range(4)]
    genes = [f"G{i + 1:02}" for i in range(12)]
    ms = np.repeat(modules, 3)
    scores = rng.normal(size=(4, 24)) + np.repeat(
        [[0.6, -0.5], [-0.8, 0.8], [0, 0.3], [-0.2, -0.45]], 12, axis=1
    )
    expr = np.repeat(scores, 3, axis=0) + rng.normal(0, 0.51, (12, 24))
    expr[2, 12:] = -0.8 * scores[0, 12:] + rng.normal(0, 0.5, 12)
    expr[6, 12:] = scores[1, 12:] + rng.normal(0, 0.5, 12)
    scores = expr.reshape(4, 3, 24).mean(axis=1)

    def noise():
        return rng.normal(0, 0.47, len(names))

    traits = {
        "Length": 27 + 2 * scores[0] + noise(),
        "Strength": 29 - 1.5 * scores[2] + noise(),
        "Maturity": 0.75 + 0.03 * (scores[1] + noise()),
        "Uniformity": 80 + scores[0] + scores[3] + noise(),
        "Fineness": 4.3 + 0.3 * noise() + 0.12 * scores[2],
    }
    metabolites = {
        "Sucrose": 4 + scores[0] + noise(),
        "Malate": 6 + scores[1] + noise(),
        "Citrate": 5 - scores[2] + noise(),
        "Glucose": 5 + scores[3] + noise(),
    }
    mod = dict(zip(modules, scores))

    def module_pairs(right):
        pairs = [(k, t, *pearsonr(x, y)) for k, x in mod.items() for t, y in right.items()]
        qs = false_discovery_control([p[-1] for p in pairs])
        return [(a, b, r, q) for (a, b, r, _), q in zip(pairs, qs)]

    links = []
    for stage in stages:
        for a, b in combinations(range(len(genes)), 2):
            r = association(expr[a, labels == stage], expr[b, labels == stage])
            if abs(r) >= 0.66:
                links.append([stage, genes[a], genes[b], r])
    edges, weight = [], Counter()
    for name, group, g in zip(genes, ms, expr):
        for k, x in metabolites.items():
            r = association(g, x)
            if abs(r) >= 0.58:
                edges.append([name, k, r, "Transcript to metabolite"])
                weight[group, k] += 1
    combined = pd.DataFrame({**mod, **metabolites})
    std = (combined - combined.mean()) / combined.std(ddof=1)
    return {
        "module_trait": table("module trait r padj", module_pairs(traits)),
        "network_comparison": table("condition source target weight", links),
        "interaction_network": table("source target weight relation", edges),
        "corr_links": correlations(traits, metabolites),
        "categorical_chord": table("source target weight", ([a, b, n] for (a, b), n in weight.items())),
        "matrix_bubble": table(
            "row column size color padj", ([a, b, abs(r), r, q] for a, b, r, q in module_pairs(metabolites))
        ),
        "pca_score": wide(names, labels, list(std), std.to_numpy()),
        "annotated_matrix": heat(genes, ms, names, labels, expr),
        "corr_heatmap": combined,
        "scatter_reg": bivariate(labels, scores[0], traits["Length"]),
    }
