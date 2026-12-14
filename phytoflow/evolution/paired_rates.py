"""Exploratory focal-scale contrasts from ortholog markers, resampling by locus.

Unlike an imported ksrates summary, these modes and standard deviations are
recalculated from the per-locus NG86 estimates in the project. A replicate
uses one common draw of locus IDs for every pair before masking missing values.
"""

from __future__ import annotations

import re

import numpy as np
from scipy.fft import dct, idct

from .text import check, integer, label, number

HEADER = "Locus Focal_Species Sister_Species Out_Species Codons NG86_AB NG86_AO NG86_BO Panel_SHA256".split()
REPLICATES = 400
SEED = 731
LIMIT = 3.0
GRID = 2048
MIN_H = 0.01
MAX_H = 0.20


def _modes(values, draws, pair):
    """Locate reflected Gaussian modes by a cosine transform of binned counts.

    Retain a half-axis of padding on the right (at least 6 x the widest
    smoothing bandwidth). A shared bandwidth is held fixed over the bootstrap.
    """
    a = np.asarray(values, dtype=float)
    finite = np.isfinite(a)
    window = finite & (a <= LIMIT)
    n = int(window.sum())
    out = dict(
        pair="|".join(pair),
        total=len(a),
        valid=int(finite.sum()),
        within=n,
        mode=None,
        sd=None,
        n_draws=0,
        narrower=None,
        wider=None,
        bandwidth=None,
        reference=None,
        median=None,
        flags=[],
    )
    flags = out["flags"]
    if n < 8 or np.ptp(a[window]) == 0:
        flags.append("sparse" if n < 8 else "constant")
        return out, None
    if n * 2 < len(a):
        flags.append("coverage")
    # bw.nrd0 on usable observations; explicit limits keep extreme scales
    # resolvable on this grid. Preserve a fixed h=0.10 sensitivity estimate.
    q1, med, q3 = np.percentile(a[window], (25, 50, 75))
    sd = np.std(a[window], ddof=1)
    width = 0.9 * min(sd, (q3 - q1) / 1.34 or sd) * n ** (-0.2)
    h = float(np.clip(width, MIN_H, MAX_H))
    step = LIMIT / GRID
    bins = GRID * 3 // 2
    offset = (np.pi / (bins * step)) * np.arange(bins)
    ids = np.full(len(a), bins, dtype=np.int32)
    mask = finite & (a < bins * step)
    ids[mask] = np.floor(a[mask] / step).astype(np.int32)

    def smooth(spectra, bw):
        weights = np.exp(-0.5 * (bw * offset) ** 2)
        return idct(spectra * weights, type=2, axis=-1)[..., :GRID]

    def peak(y):
        # Deterministic nearest bin centre. Prefer the left end of ties.
        return (np.argmax(np.round(y, 11), axis=-1) + 0.5) * step

    spectrum = dct(np.bincount(ids, minlength=bins + 1)[:bins].astype(float), type=2)
    density = smooth(spectrum, h)
    point = float(peak(density))
    nearby = [float(peak(smooth(spectrum, k))) for k in (h * 0.75, h * 1.25, 0.1)]
    if point <= step or point >= LIMIT - step:
        flags.append("boundary")
    if any(abs(k - point) > h for k in nearby[:2]):
        flags.append("bandwidth")
    positions = np.empty(len(draws))
    for start in range(0, len(draws), 48):
        sample = draws[start : start + 48]
        tally = np.empty((len(sample), bins))
        for i, x in enumerate(sample):
            tally[i] = np.bincount(ids[x], minlength=bins + 1)[:bins]
        pos = peak(smooth(dct(tally, type=2, axis=-1), h))
        pos[~np.any(window[sample], axis=1)] = np.nan
        positions[start : start + len(sample)] = pos
    valid = int(np.isfinite(positions).sum())
    out.update(
        mode=point,
        median=float(med),
        n_draws=valid,
        bandwidth=h,
        sd=float(np.nanstd(positions, ddof=1)) if valid > 1 else None,
        narrower=nearby[0],
        wider=nearby[1],
        reference=nearby[2],
        # Normalize only for the within-pair thumbnail. Include the peak
        # bin so the narrowest mode is visible at every display size.
        profile=np.rint(np.maximum(density, 0).reshape(256, -1).max(axis=1) * (1000.0 / density.max()))
        .astype(int)
        .tolist(),
    )
    return out, positions


class MarkerTable(list):
    """Keep matched draws off the serializable rows and shared by species pair."""

    def __init__(self, modes):
        super().__init__()
        self.draws = {p: sample for p, (_, sample) in modes.items() if sample is not None}


def parse_markers(headers, lines, tree):
    check(headers == HEADER, "ortholog_ks.tsv 的列名或顺序有误 / Wrong marker Ks columns.")
    panel = None
    trios = {}
    pairs = {}
    sizes = {}
    for i, (line, raw) in enumerate(lines, 1):
        check(i <= 32768, "请拆分三元组 / Up to 32,768 trio-by-locus rows.")
        fields = raw.split("\t")
        msg = f"ortholog_ks.tsv L{line} · "
        check(len(fields) == len(headers), msg + "Check column count.")
        locus = label(fields[0], 160)
        a, b, o = fields[1:4]
        check(len({a, b, o}) == 3 and {a, b, o} <= tree.names, msg + "物种 ID 不符 / Use distinct tip IDs.")
        clade = tree.bykey[a]
        while b not in clade.tips:
            clade = clade.parent
        check(o not in clade.tips, msg + "外群应位于分化节点之外 / Local outgroup must lie outside the MRCA.")
        size = integer(fields[4], msg, 10, 100000)
        check(sizes.setdefault(locus, size) == size, msg + "Codon counts differ.")
        check(len(sizes) <= 5000, "Up to 5,000 markers.")
        panel = panel or fields[-1]
        check(
            panel == fields[-1] and re.fullmatch("[0-9a-f]{64}", panel),
            msg + "标记集摘要不同 / Different panel hashes.",
        )
        key = (a, b, o, clade.key)
        seen = trios.setdefault(key, set())
        check(len(trios) <= 48 and locus not in seen, msg + "Too many trios or duplicate marker.")
        seen.add(locus)
        for x, y, field in ((a, b, 5), (a, o, 6), (b, o, 7)):
            v = None if fields[field] == "NA" else number(fields[field], msg + "Ks", 0, 1e5)
            estimates = pairs.setdefault(tuple(sorted((x, y))), {})
            check(
                estimates.setdefault(locus, v) == v,
                msg + "同一基因座的物种对数值不一致 / Conflicting marker distance.",
            )
    check(
        trios and all(t == sizes.keys() for t in trios.values()),
        "所有三元组需同一组位点，缺失请用 NA / Match locus sets, including explicit NA.",
    )
    order = sorted(sizes)
    draws = np.random.Generator(np.random.PCG64(SEED)).integers(
        0, len(order), size=(REPLICATES, len(order)), dtype=np.int32
    )
    modes = {k: _modes([values[locus] for locus in order], draws, k) for k, values in pairs.items()}
    result = MarkerTable(modes)
    for a, b, o, clade in trios:
        keys = [tuple(sorted(k)) for k in ((a, b), (a, o), (b, o))]
        components = [modes[k][0] for k in keys]
        ab, ao, bo = [c["mode"] for c in components]
        u, v, w = [modes[k][1] for k in keys]
        flags = sorted({f for c in components for f in c["flags"]})
        adjusted = ka = kb = ko = error = low = high = negative_draws = None
        total = 0
        if all(sample is not None for sample in (u, v, w)):
            theta = u + v - w
            total = int(np.isfinite(theta).sum())
            negative_draws = int(((theta < 0) | (u + w - v < 0) | (v + w - u < 0)).sum())
            adjusted = ab + ao - bo
            ka, kb, ko = adjusted / 2, (ab + bo - ao) / 2, (ao + bo - ab) / 2
            if min(ka, kb, ko) < 0:
                flags.append("negative")
            if total > 1:
                error = float(np.nanstd(theta, ddof=1))
                low, high = map(float, np.nanpercentile(theta, (2.5, 97.5)))
            if total < REPLICATES:
                flags.append("empty_draw")
        complete = sum(all(pairs[k][locus] is not None for k in keys) for locus in order)
        shared = sum(all(pairs[k][locus] is not None and pairs[k][locus] <= LIMIT for k in keys) for locus in order)
        if shared < 8:
            flags.append("few_complete")
        elif shared * 2 < len(order) and "coverage" not in flags:
            flags.append("coverage")
        result.append(
            dict(
                focal=a,
                sister=b,
                outgroup=o,
                mode="markers",
                node="",
                clade=clade,
                original=ab,
                orig_sd=components[0]["sd"],
                adjusted=adjusted,
                sd=error,
                ksrates_sd=None,
                ka=ka,
                kb=kb,
                ko=ko,
                flags=flags,
                panel=panel,
                markers=len(order),
                complete=complete,
                shared=shared,
                draws=total,
                draw_low=low,
                draw_high=high,
                negative_draws=negative_draws,
                components=components,
            )
        )
    return result


def component_records(data):
    keys = (
        "pair",
        "total",
        "valid",
        "within",
        "mode",
        "sd",
        "n_draws",
        "narrower",
        "wider",
        "bandwidth",
        "median",
        "reference",
    )
    yield [*keys[:-1], "mode_at_h_0.1", "flags", "panel_sha256", "seed", "replicates", "axis_max", "grid_size"]
    seen = set()
    for r in data:
        for c in r["components"]:
            if c["pair"] not in seen:
                yield [
                    *(c[k] for k in keys),
                    ",".join(c["flags"]) or "ok",
                    r["panel"],
                    SEED,
                    REPLICATES,
                    LIMIT,
                    GRID,
                ]
                seen.add(c["pair"])
