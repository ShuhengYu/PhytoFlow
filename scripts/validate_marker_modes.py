"""Independent numerical check of the ortholog NG86 contrasts in a PhytoFlow TSV.

Rebuild the original Gaussian smoothing operator in a different way (zero-padded
linear convolution and explicit mirrored counts). Check all 400 paired resamples
and compare the main peak with a separate unbinned density. No WGDI call is made.
This checks numerical consistency conditional on an input table, not orthology.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import statistics
import sys
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.signal import fftconvolve

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from phytoflow.evolution.models import Project
from phytoflow.evolution.study import Source, Study


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def bandwidth(observations):
    q1, _, q3 = statistics.quantiles(observations, n=4, method="inclusive")
    dev = statistics.stdev(observations)
    scatter = min(dev, (q3 - q1) / 1.34) if q1 != q3 else dev
    return min(0.20, max(0.01, 0.9 * scatter * len(observations) ** (-0.2)))


def modes(rows, h):
    step = 3.0 / 2048
    radius = math.ceil(10 * h / step)
    g = np.exp(-0.5 * (np.arange(-radius, radius + 1) * step / h) ** 2)
    g /= g.sum()
    mirrored = np.concatenate([rows[:, ::-1], rows], axis=1)
    y = fftconvolve(mirrored, g[None, :], axes=1, mode="same")[:, 3072:5120]
    return (np.round(y, 11).argmax(axis=1) + 0.5) * step


def unbinned(a, h):
    # A separate finer grid and the original, unbinned estimates.
    grid = np.linspace(0.0, 3.0, 8193)

    def density(x):
        v = x[:, None]
        return (np.exp(-0.5 * ((v - a) / h) ** 2) + np.exp(-0.5 * ((v + a) / h) ** 2)).sum(axis=1)

    y = np.concatenate([density(grid[j : j + 96]) for j in range(0, len(grid), 96)])
    return float(grid[np.argmax(y)])


def check_pair(key, values, draws, app):
    valid = [v for v in values if v is not None]
    inside = [v for v in valid if v <= 3]
    n = len(inside)
    check((len(valid), n, len(values)) == (app["valid"], app["within"], app["total"]), "Coverage mismatch")
    stats = dict(pair=key, valid=len(valid), inside=n, flags=app["flags"])
    if n < 8 or min(inside) == max(inside):
        check(app["mode"] is None, "Expected no peak for " + key)
        return (stats, None)
    h = bandwidth(inside)
    check(abs(h - app["bandwidth"]) < 1e-12, "Bandwidth discrepancy")

    def histogram(row):
        labels = [int(x * 2048.0 / 3) for x in row if x is not None and x < 4.5]
        return np.bincount(labels, minlength=3072)

    obs = histogram(values)[None, :]
    for k, scale in [("mode", h), ("narrower", 0.75 * h), ("wider", 1.25 * h), ("reference", 0.1)]:
        value = float(modes(obs, scale)[0])
        check(value == app[k], f"{key} {k} {value} != {app[k]}")
        stats[k] = value
    vector = np.array(values, dtype=float)
    locations = []
    for j in range(0, len(draws), 20):
        batches = vector[draws[j : j + 20]]
        y = modes(np.stack([histogram(batch) for batch in batches]), h)
        locations.extend([v if np.any(b <= 3.0) else np.nan for v, b in zip(y, batches)])
    nvalid = sum(math.isfinite(v) for v in locations)
    check(app["n_draws"] == nvalid, "Resample count differs")
    if nvalid > 1:
        check(
            abs(statistics.stdev(v for v in locations if math.isfinite(v)) - app["sd"]) < 1e-11,
            f"Bootstrap SD mismatch for {key}",
        )
    ref = unbinned(np.array(valid), h)
    stats.update(h=h, sd=app["sd"], unbinned_mode=ref, abs_difference=abs(ref - app["mode"]))
    return stats, np.asarray(locations)


def validate(data, topology):
    study = Study(
        Project(tree="tree", rates="rates"),
        {"tree": Source("rooted.nwk", topology.encode()), "rates": Source("ortholog_ks.tsv", data)},
    )
    raw = {}
    ids = set()

    def pair(a, b):
        return "|".join(sorted((a, b)))

    table = csv.reader(io.StringIO(data.decode("utf-8-sig")), delimiter="\t")
    next(table)
    for locus, a, b, o, _, ab, ao, bo, _ in table:
        ids.add(locus)
        for key, token in ((pair(a, b), ab), (pair(a, o), ao), (pair(b, o), bo)):
            raw.setdefault(key, {})[locus] = float(token) if token != "NA" else None
    loci = sorted(ids)
    draws = np.random.default_rng(731).integers(len(loci), size=(400, len(loci)), dtype=np.int32)
    app = {item["pair"]: item for row in study.rates for item in row["components"]}
    estimates = {}
    components = []
    for key, series in sorted(raw.items()):
        stats, estimates[key] = check_pair(key, [series[locus] for locus in loci], draws, app[key])
        components.append(stats)
    rows = []
    for row in study.rates:
        a, b, o = (row[k] for k in ("focal", "sister", "outgroup"))
        keys = [pair(a, b), pair(a, o), pair(b, o)]
        for k in keys:
            old = estimates[k]
            now = study.rates.draws.get(tuple(k.split("|")))
            check(
                (old is None and now is None)
                or (old is not None and now is not None and np.array_equal(old, now, equal_nan=True)),
                "Individual bootstrap modes differ for " + k,
            )
        complete = sum(all(raw[k][locus] is not None for k in keys) for locus in ids)
        shared = sum(all(raw[k][locus] is not None and raw[k][locus] <= 3.0 for k in keys) for locus in ids)
        check((complete, shared) == (row["complete"], row["shared"]), "Overlap mismatch")
        if all(estimates[k] is not None for k in keys):
            u, v, w = [estimates[k] for k in keys]
            arr = u + v - w
            neg = sum(np.minimum(np.minimum(arr, u + w - v), v + w - u) < 0)
            check(neg == row["negative_draws"], "Inconsistent negative branch counts")
            usable = [float(x) for x in arr if np.isfinite(x)]
            check(len(usable) == row["draws"], "Draw count mismatch")
            ab, ao, bo = [app[k]["mode"] for k in keys]
            check(ab + ao - bo == row["adjusted"], "Mode discrepancy")
            if len(usable) > 1:
                q = statistics.quantiles(usable, n=40, method="inclusive")
                check(
                    max(
                        abs(q[0] - row["draw_low"]),
                        abs(q[-1] - row["draw_high"]),
                        abs(statistics.stdev(usable) - row["sd"]),
                    )
                    < 1e-11,
                    "Joint distribution differs.",
                )
        else:
            check(row["adjusted"] is None and not row["draws"], "Should have missing value")
        rows.append({k: v for k, v in row.items() if k not in {"components", "panel", "node"}})
    return dict(
        source_sha256=sha256(data).hexdigest(),
        topology=topology,
        panel=study.rates[0]["panel"],
        loci=len(ids),
        pairs=len(components),
        trios=len(rows),
        seed=731,
        draws=400,
        checked_unflagged=sum(not r["flags"] for r in rows),
        checked_mode_draws=400 * sum(x is not None for x in estimates.values()),
        largest_unbinned_shift=max((r.get("abs_difference", 0) for r in components), default=None),
        components=components,
        contrasts=rows,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file", type=Path)
    p.add_argument("--topology", required=True, help="Rooted Newick, e.g. '(((A,B),C),D);'")
    p.add_argument("--output", required=True, type=Path)
    args = p.parse_args()
    result = validate(args.file.read_bytes(), args.topology)
    args.output.write_text(
        json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf8"
    )
    print({k: v for k, v in result.items() if k not in ("contrasts", "components", "panel", "topology")})
