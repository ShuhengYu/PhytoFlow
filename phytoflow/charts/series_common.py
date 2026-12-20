"""Table builders shared by the synthetic multi-view teaching projects."""

from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import t


def table(names, rows):
    return pd.DataFrame(list(rows), columns=names.split() if isinstance(names, str) else names)


def sets_frame(groups):
    return pd.DataFrame(
        {name: pd.Series(sorted(members), dtype=str) for name, members in groups.items()}
    ).fillna("")


def member_frame(groups):
    return table(
        "group member", ((name, item) for name, members in groups.items() for item in sorted(members))
    )


def wide(samples, groups, labels, values):
    return table(
        ["Sample", "Group", *labels],
        ([s, g, *row] for s, g, row in zip(samples, groups, values, strict=True)),
    )


def heat(genes, classes, cols, labels, values):
    return table(
        "row column row_group col_group value",
        (
            [gene, col, classes[i], labels[j], values[i, j]]
            for i, gene in enumerate(genes)
            for j, col in enumerate(cols)
        ),
    )


def radial(genes, classes, cols, values):
    return table(
        ["gene", "group", *cols], ([s, g, *row] for s, g, row in zip(genes, classes, values, strict=True))
    )


def association(a, b):
    return float(np.clip(np.corrcoef(a, b)[0, 1], -1.0, 1.0))


def correlations(traits, external):
    pairs = [("pair", a, b, association(traits[a], traits[b])) for a, b in combinations(traits, 2)]
    links = [("link", a, b, association(x, y)) for a, x in external.items() for b, y in traits.items()]
    return table("kind source target coefficient", pairs + links)


def interval(label, values, group):
    x = np.array(values)
    avg = x.mean()
    gap = t.ppf(0.975, len(x) - 1) * x.std(ddof=1) / np.sqrt(len(x))
    return [label, avg, avg - gap, avg + gap, group]


def paired(keys, before, after, a, b):
    return table(
        "pair_id condition value",
        (
            [k, cond, val]
            for k, x, y in zip(keys, a, b, strict=True)
            for cond, val in ((before, x), (after, y))
        ),
    )


def bivariate(groups, x, y):
    return table("group x y", zip(groups, x, y, strict=True))


def map_sites(samples, groups, coords):
    return table(
        "sample group lon lat", ([s, g, *xy] for s, g, xy in zip(samples, groups, coords, strict=True))
    )


def values(groups, x):
    return table("group value", zip(groups, x, strict=True))


def triangle(samples, groups, names, parts):
    return table(
        ["sample", "group", *names], ([s, g, *row] for s, g, row in zip(samples, groups, parts, strict=True))
    )
