"""Two-chain time diagnostics. Rank-normalization and folding follow Vehtari et al. (2021).

The worker remains standard-library only. The desktop and replay compute these
diagnostics from the retained samples, never from chart pixels or thinned previews.
"""

from __future__ import annotations

import io
import math
import re

import numpy as np
from scipy.fft import irfft, next_fast_len, rfft
from scipy.special import ndtri
from scipy.stats import rankdata

from .text import MIB, check

MAX_VALUES = 3_000_000
MAX_BYTES = 24 * MIB


def split(x):
    half = x.shape[1] // 2
    return np.concatenate((x[:, :half], x[:, -half:]), axis=0)


def normal_scores(x):
    z = (rankdata(x, method="average").reshape(x.shape) - 0.375) / (x.size + 0.25)
    return ndtri(z)


def variances(z):
    n = z.shape[1]
    within = np.var(z, axis=1, ddof=1).mean()
    pooled = within * (n - 1) / n + np.var(z.mean(axis=1), ddof=1)
    return within, pooled


def scale_ratio(z):
    within, pooled = variances(z)
    return float(np.sqrt(pooled / within)) if within > 0 else None


def effective(z):
    """Geyer's initial positive, monotone sequence using pooled split-chain autocovariances."""
    n = z.shape[1]
    within, pooled = variances(z)
    if pooled <= 0:
        return None
    fft_len = next_fast_len(2 * n)
    freq = rfft(z - z.mean(axis=1, keepdims=True), fft_len, axis=1)
    autocov = irfft((freq.real**2 + freq.imag**2).mean(axis=0), fft_len)[:n] / n
    rho = 1 - (within - autocov) / pooled
    rho[0] = 1.0
    # Work with adjacent pairs. The unmatched following positive even lag
    # bounds underestimation for antithetic sampling.
    limit = (n - 3) // 2
    pairs = rho[: 2 * limit].reshape(-1, 2).sum(axis=1)
    bad = np.flatnonzero(pairs <= 0)
    end = int(bad[0]) if bad.size else limit
    tau = -1 + 2 * np.minimum.accumulate(pairs[:end]).sum() + max(0.0, rho[2 * end])
    return float(z.size / max(tau, 1 / math.log10(z.size)))


def diagnose(x):
    x = np.asarray(x, dtype=float)
    check(x.ndim == 2 and x.shape[0] == 2 and x.shape[1] >= 20 and np.isfinite(x).all(), "Invalid chain traces.")
    z = split(x)
    ranked = normal_scores(z)
    folded = normal_scores(np.abs(z - np.median(z)))
    ratios = [scale_ratio(ranked), scale_ratio(folded)]
    rhat = None if None in ratios else max(ratios)
    bulk = effective(ranked)
    tails = [effective(split((x <= q).astype(float))) for q in np.quantile(x, [0.05, 0.95])]
    tail = None if None in tails else min(tails)
    # Fixed review thresholds, not a test or a convergence certificate.
    flag = any(k is None for k in (rhat, bulk, tail)) or rhat > 1.01 or min(bulk, tail) < 400
    return dict(rhat=rhat, bulk=bulk, tail=tail, review=bool(flag))


def read(data, n, thin):
    check(0 < len(data) <= MAX_BYTES, "MCMC file exceeds 24 MiB.")
    stream = io.BytesIO(data)
    header = stream.readline(65536).decode("utf-8-sig").split()
    times = {v: i for i, v in enumerate(header) if re.fullmatch(r"t_n\d+", v)}
    check(
        header and header[0].lower() == "gen" and len(header) == len(set(header)) and 1 <= len(times) <= 127,
        "Invalid MCMCTree generation or time columns.",
    )
    check(
        200 <= n <= 500000 and n * len(times) <= MAX_VALUES and 1 <= thin <= 10000,
        "Review larger chains in an external MCMC diagnostics package.",
    )
    values = np.empty((len(times), n))
    count = 0
    init = False
    for raw in stream:
        row = raw.split()
        if not row:
            continue
        check(len(row) == len(header), "Incomplete MCMC record.")
        if not count and thin > 1 and not init and row[0] == b"1":
            init = True
            continue
        check(count < n and int(row[0]) == (count + 1) * thin, "Unexpected MCMC generation spacing.")
        for column, idx in enumerate(times.values()):
            values[column, count] = float(row[idx])
        count += 1
    check(count == n and np.isfinite(values).all() and values.min() >= 0, "Missing or invalid MCMC ages.")
    return {k: v for k, v in zip(times, values)}


def node_map(data, tree, traces):
    """Match PAML's numbered tree, including taxon prefixes, to descendant sets."""
    from .tree import Newick, key

    indexed = Newick(data)
    m = len(tree.tips)
    labels = {}
    leaves = set()
    groups = {}
    for node in reversed(indexed.nodes):
        if not node.children:
            match = re.fullmatch(r"([1-9]\d{0,2})_(.+)", node.name)
            check(match and match[2] in tree.names, "PAML 末端编号不匹配 / Mismatched PAML leaf.")
            leaves.add(int(match[1]))
            labels[node] = (match[2],)
        else:
            check(
                len(node.children) == 2 and re.fullmatch(r"[1-9]\d{0,2}", node.name),
                "PAML 内部编号格式错误 / Malformed internal PAML ID.",
            )
            labels[node] = tuple(t for c in node.children for t in labels[c])
            group = key(labels[node])
            name = "t_n" + node.name
            check(
                group in tree.bykey and name in traces[0] and name not in groups,
                "PAML 节点与时间树或采样不匹配 / Node labels disagree with the tree or traces.",
            )
            groups[name] = group
            for child in node.children:
                if child.children:
                    for a in traces:
                        check(
                            np.all(a[name] >= a["t_n" + child.name]),
                            "后代时间早于祖先 / Child older than parent in a retained draw.",
                        )
    check(
        leaves == set(range(1, m + 1))
        and key(labels[indexed.root]) == tree.root.key
        and set(groups) == set(traces[0])
        and len(groups) == m - 1,
        "PAML 节点映射不完整 / Incomplete PAML clade mapping.",
    )
    return groups


class Diagnostics:
    def __init__(self, left, right, n, thin, *, numbered=None, tree=None):
        a, b = read(left, n, thin), read(right, n, thin)
        check(a.keys() == b.keys(), "Chain time columns differ.")
        groups = node_map(numbered, tree, (a, b)) if numbered else {}
        self.n = n
        self.thin = thin
        self.rows = {}
        self.traces = {}
        self.same = True
        for name in a:
            x = np.stack([a[name], b[name]])
            self.same &= bool(np.array_equal(x[0], x[1]))
            row = diagnose(x)
            row.update(
                name=name,
                mean1=float(x[0].mean()),
                mean2=float(x[1].mean()),
                clade=groups.get(name, ""),
                quantiles=np.quantile(x, [0.025, 0.5, 0.975], axis=1).T.tolist(),
            )
            self.rows[name] = row
            size = min(n, 200)
            start = np.arange(size) * n // size
            count = np.diff(np.r_[start, n])
            self.traces[name] = (
                np.minimum.reduceat(x, start, axis=1),
                np.maximum.reduceat(x, start, axis=1),
                np.add.reduceat(x, start, axis=1) / count,
            )
        self.flags = sum(row["review"] for row in self.rows.values())
        self.first = next((k for k, v in self.rows.items() if v["review"]), next(iter(self.rows)))

    def info(self):
        return dict(
            samples=self.n, thin=self.thin, identical=self.same, flagged=self.flags, rows=list(self.rows.values())
        )

    def records(self):
        keys = ["name", "mean1", "mean2", "rhat", "bulk", "tail", "review"]
        yield [
            "parameter",
            "mean1_input_units",
            "mean2_input_units",
            "rank_folded_split_Rhat",
            "bulk_ESS",
            "tail_ESS",
            "review_parameter",
            "identical_time_matrices",
            "draws_per_chain",
            "generation_step",
            "clade",
        ]
        for item in self.rows.values():
            yield [*(item[k] for k in keys), self.same, self.n, self.thin, item["clade"]]


def intervals(s):
    yield from study_intervals(s.study)


def study_intervals(study):
    yield ["trace", "chain", "parameter", "clade", "unit", "q025", "median", "q975", "review"]
    for kind, d in (("posterior", study.diagnostics), ("effective_prior", study.prior)):
        if d:
            factor = study.project.scale or 1.0
            for name, row in d.rows.items():
                for j, values in enumerate(row["quantiles"], 1):
                    yield [
                        kind,
                        j,
                        name,
                        row["clade"],
                        "Ma" if study.project.scale else "input",
                        *(x * factor for x in values),
                        d.same or row["review"],
                    ]


def chain_plot(s):
    from .scene import GRID, INK, MUTED, PALETTES, PAPER, Scene, tint

    d = s.study.prior if s.view.prior_clock else s.study.diagnostics
    key = s.view.parameter
    height = 730 + 35 * len(d.rows) + (222 if s.study.prior else 0)
    title = "MCMCTree diagnostics" + ("   /   prior only" if s.view.prior_clock else "   /   posterior")
    fig = Scene(1280, height, title, s.study.demo)
    pal = PALETTES[s.view.palette]
    tip = f"{d.n:,} retained draws per chain   /   every {d.thin:,} generations   /   {d.flags} of {len(d.rows)} node times flagged"
    if d.same:
        tip += "   /   CHECK IDENTICAL CHAINS"
    fig.heading(tip)
    lower, upper, average = d.traces[key]
    lo, hi = float(lower.min()), float(upper.max())
    spread = hi - lo or max(1e-5, abs(hi) * 0.01)
    hi += spread * 0.055
    lo -= spread * 0.055
    n = average.shape[1]
    x0, step = 191, 1048 / n
    fig.text(39, 119, key, 21, INK, True)
    from .scene import fit

    text = f"Node time (input units)    /    mean and range in {n} consecutive bins"
    if d.rows[key]["clade"]:
        text += "    /    " + d.rows[key]["clade"].replace("|", " · ")
    fig.text(x0, 119, fit(text, 1034, 16), 16, MUTED)
    for j in (0, 1):
        mid = 218 + j * 166
        color = pal[j]
        fig.rect(x0, mid - 69, 1048, 138, PAPER, 5)
        fig.text(37, mid, "Chain " + str(j + 1), 17, color, True)
        for a, k in enumerate((hi, (hi + lo) / 2, lo)):
            y = mid + (a - 1) * 66
            fig.line(x0, y, 1239, y, GRID)
            fig.text(x0 - 9, y, f"{k:.4g}", 13, MUTED, False, "end")
        line = []

        def yvalue(v, mid=mid):
            return mid + 66 - 132 * (float(v) - lo) / (hi - lo)

        for i in range(n):
            x = x0 + (i + 0.5) * step
            fig.line(x, yvalue(lower[j, i]), x, yvalue(upper[j, i]), tint(color, 0.33), max(1.0, step * 0.7))
            line.append((x, yvalue(average[j, i])))
        fig.path(line, color, 1.8)
    for i in range(6):
        fig.text(x0 + i * 1048 / 5, 475, format(max(1, round(d.n * i / 5)), ","), 14, MUTED, False, "middle")
    fig.text(36, 475, "RETAINED DRAW", 13, MUTED, True)
    for x, t in [
        (41, "PARAMETER"),
        (380, "MEAN 1"),
        (529, "MEAN 2"),
        (716, "R-HAT"),
        (883, "BULK ESS"),
        (1050, "TAIL ESS"),
        (1235, "SCREEN"),
    ]:
        fig.text(x, 530, t, 15, MUTED, True, "start" if x < 100 else "end")
    fig.line(36, 548, 1243, 548, GRID)
    for i, r in enumerate(d.rows.values()):
        active = r["name"] == key
        y = 569 + i * 35
        action = fig.target("time-trace", r["name"], r["name"])
        fig.rect(
            34, y - 17, 1212, 34, tint(pal[0], 0.1) if active else PAPER if i % 2 else "#FFFFFF", 3, hit=action
        )
        fig.text(42, y, r["name"], 16, pal[0] if active else INK, True, hit=action)
        for x, k, spec in [
            (380, "mean1", ".5g"),
            (529, "mean2", ".5g"),
            (716, "rhat", ".4f"),
            (883, "bulk", ",.1f"),
            (1050, "tail", ",.1f"),
        ]:
            val = r[k]
            fig.text(x, y, format(val, spec) if val is not None else "—", 16, INK, k == "rhat", "end", hit=action)
        flag = r["review"] or d.same
        fig.text(1235, y, "REVIEW" if flag else "—", 15, "#A65320" if flag else MUTED, True, "end", hit=action)
    if s.study.prior:
        _compare_clocks(fig, s, key, height - 332, pal)
    fig.line(36, height - 129, 1243, height - 129)
    fig.text(
        36,
        height - 98,
        "Rank-normalized split R-hat with folding. Review if > 1.01, bulk or tail ESS < 400, unavailable, or identical time matrices.",
        15,
        MUTED,
    )
    fig.text(
        36,
        height - 66,
        "Diagnostics use all retained draws. Display bins do not affect estimates. No automated declaration of convergence.",
        15,
        MUTED,
    )
    fig.text(
        36,
        height - 34,
        "Names follow PAML trace columns, not the tree's display index. Screen calibrations, priors and non-time parameters separately.",
        15,
        MUTED,
    )
    return fig


def _compare_clocks(fig, s, key, top, pal):
    from .scene import GRID, INK, MUTED, tint

    scale = s.study.project.scale
    rows = []
    for label, d, color, prior in (
        ("Effective prior", s.study.prior, pal[3], True),
        ("Posterior", s.study.diagnostics, pal[0], False),
    ):
        r = d.rows[key]
        for j, q in enumerate(r["quantiles"], 1):
            rows.append((f"{label}   {j}", color, [v * (scale or 1.0) for v in q], d.same or r["review"], prior))
    lo = min(v[0] for _, _, v, _, _ in rows)
    hi = max(v[2] for _, _, v, _, _ in rows)
    unit = "Ma" if scale else "input units"
    fig.text(39, top, "EFFECTIVE PRIOR  /  POSTERIOR   ·   " + key, 15, INK, True)
    fig.text(1240, top, f"Median and central 95% interval per chain ({unit})", 15, MUTED, False, "end")
    fig.line(36, top + 18, 1243, top + 18, GRID)
    for i, (name, color, values, review, prior) in enumerate(rows):
        y = top + 43 + 36 * i
        a, b, c = values
        x, m, end = (271 + 580 * (v - lo) / (hi - lo) if hi > lo else 561 for v in values)
        hit = fig.target("clock-kind", "prior" if prior else "posterior", name)
        fig.text(40, y, name, 15, color, True, hit=hit)
        if review:
            fig.text(199, y, "CHECK", 13, "#A65320", True, hit=hit)
        fig.line(271, y, 851, y, tint(color, 0.11), 2)
        fig.line(x, y, end, y, tint(color, 0.59), 6, hit=hit)
        fig.point(m, y, 5, color, hit)
        fig.text(1240, y, f"{b:.5g}   [{a:.5g}, {c:.5g}]", 15, INK, False, "end", hit=hit)
    fig.text(
        40,
        top + 185,
        "Equal-tailed trace intervals. Tree annotations use the selected PAML run. A shift can reflect the specified clock and calibrations.",
        14,
        MUTED,
    )
