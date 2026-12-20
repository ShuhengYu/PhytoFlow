"""Diagnostic peak experiments for complete self comparisons."""

from itertools import product


def smooth_modes(data, bandwidth, xmax):
    """Independent, unbinned reference with reflection at zero.

    Search only for positive-to-negative derivative crossings (local maxima).
    This deliberately makes no prominence, height or independence claims. The
    0.005 bracket grid is for diagnostics, not an exhaustive roots guarantee.
    """
    import numpy as np
    from scipy.optimize import brentq

    v = np.asarray(data, dtype=float)
    if not len(v) or np.ptp(v) == 0:
        return []
    points = np.concatenate([v, -v])

    def derivative(x):
        u = (points - x) / bandwidth
        return float((u * np.exp(-0.5 * u * u)).sum())

    grid = np.linspace(0, xmax, 601)
    previous = 0.0
    sign = 0.0
    found = []
    for x in grid[1:]:
        y = derivative(x)
        if y < 0 < sign:
            root = float(brentq(derivative, previous, float(x)))
            if not found or root - found[-1] > 1e-7:
                found.append(root)
        if y != 0:
            sign, previous = y, float(x)
    return found


def profile(t):
    """Return all displayed local maxima for each setting, not only hits in a preferred interval."""
    import numpy as np
    from .density import density

    blocks = t["blocks"]
    seqs = t.get("sequences", sorted({c for r in blocks for c in r[1:3]}))
    seq = set(seqs)
    if len(seq) != len(seqs) or len(seq) > 160 or not all(r[1] in seq and r[2] in seq for r in blocks):
        raise ValueError("Check chromosome list and collinearity labels")
    out = []
    # One unit is one mirrored-block representative, or one distinct undirected
    # anchor among retained blocks. A threshold on length uses the original n.
    for m, j in product(range(4), range(2)):

        def evaluate(values, h=0.1, extent=3.0):
            valid = np.asarray([v for v in values if v is not None])
            n = len(valid)
            inside = valid[valid <= extent]
            fit = density(valid, extent, h)
            enough = len(inside) >= 8 and np.ptp(inside) > 0
            return dict(
                n=n,
                missing=len(values) - n,
                over=int(fit["over"]),
                enough=bool(enough),
                peaks=[p["ks"] for p in fit["peaks"]],
            )

        full = [r[6][m][2 + j] for r in blocks]
        grid = []
        for lower, p_max in product([1, 10], [1.0, 0.05]):
            kept = [
                r for r in blocks if len(r[5]) >= lower and (p_max == 1 or (r[3] is not None and r[3] <= p_max))
            ]
            indexes = sorted({abs(a[0]) - 1 for r in kept for a in r[5]})
            anchor = []
            for i in indexes:
                a, b = t["pairs"][i][2:]
                if (m >= 1 and (a is None or b is None)) or (m >= 2 and b == 99):
                    anchor.append(None)
                else:
                    anchor.append((a, b)[j])
            for unit in ["blocks", "anchors"]:
                values = [r[6][m][2 + j] for r in kept] if unit == "blocks" else anchor
                for h in (0.06, 0.1, 0.14):
                    grid.append(dict(length=lower, p=p_max, unit=unit, h=h, **evaluate(values, h)))
        axes = [dict(x=x, **evaluate(full, extent=x)) for x in [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0]]
        omissions = []
        for c in seqs:
            v = [v for r, v in zip(blocks, full) if c not in r[1:3]]
            q = evaluate(v)
            removed = grid[1]["n"] - q["n"]
            if not removed:
                q["peaks"] = []
            omissions.append(dict(chrom=c, removed=removed, **q))
        check = smooth_modes([v for v in full if v is not None], 0.1, 3.0)
        out.append(
            dict(
                mode=m,
                method=j,
                grid=grid,
                axes=axes,
                omissions=omissions,
                unbinned=check,
            )
        )
    return out
