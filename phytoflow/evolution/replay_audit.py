"""Compare independently regenerated files without silently rounding scientific output.

Allow roundoff in named MCMC diagnostics and the ordinate of a reported Ks
peak. Peak locations, filter decisions, counts, trees, IDs and any unrecognized
fields must match exactly. Hash the original snapshot before comparisons.
"""

from __future__ import annotations

import csv
import io
import json
import math
from pathlib import Path

from phytoflow.core.archive_data import digest, json_object

RELATIVE = 1e-12
ABSOLUTE = 1e-12
DIAGNOSTICS = {
    "mcmc_diagnostics.tsv",
    "prior_diagnostics.tsv",
    "B_mcmc_diagnostics.tsv",
    "B_prior_diagnostics.tsv",
}
FIELDS = {"mean1", "mean2", "rhat", "bulk", "tail"}
COLUMNS = {
    "mean1_input_units",
    "mean2_input_units",
    "rank_folded_split_Rhat",
    "bulk_ESS",
    "tail_ESS",
}


PEAK_COLUMNS = (
    "comparison role unit bandwidth mode_Ks density window_low window_high "
    "n_in_window n_total match_075h match_125h persistent"
).split()
PEAK_ULPS = 32


def _height(old: float, new: float):
    # scipy.ndimage's Gaussian filter can vary in the last few bits between
    # builds. Keep the reported values. No tolerance for positions or flags.
    if not (
        math.isfinite(old)
        and math.isfinite(new)
        and min(old, new) > 0
        and abs(old - new) <= PEAK_ULPS * min(math.ulp(old), math.ulp(new))
    ):
        raise ValueError("peak height")
    return old, new


def _changes(a: bytes, b: bytes, name: str):
    """Yield only named continuous diagnostics and peak heights."""
    if name in DIAGNOSTICS or name == "modes.tsv":

        def table(raw):
            return csv.reader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t", strict=True)

        x, y = table(a), table(b)
        header = next(x, [])
        peak_table = name == "modes.tsv"
        known = header == PEAK_COLUMNS if peak_table else COLUMNS.issubset(header)
        if not known or header != next(y, []) or len(set(header)) != len(header):
            raise ValueError("header")
        for left, right in zip(x, y, strict=True):
            for field, old, new in zip(header, left, right, strict=True):
                if old != new:
                    if peak_table and field == "density":
                        yield (field, *_height(float(old), float(new)))
                    elif not peak_table and field in COLUMNS:
                        yield field, float(old), float(new)
                    else:
                        raise ValueError("categorical or integer field")
    elif name == "statistics.json":
        x, y = json_object(a), json_object(b)
        # Mask ONLY compared floating fields, and compare every other value
        # and type (including false vs 0) in the remaining JSON tree.
        for section in ("diagnostics", "prior"):
            if not x.get(section) or not y.get(section):
                continue
            for left, right in zip(x[section]["rows"], y[section]["rows"], strict=True):
                for field in sorted(FIELDS):
                    old, new = left.get(field), right.get(field)
                    if type(old) is float and type(new) is float and old != new:
                        yield section + "." + field, old, new
                        right[field] = old
        for lhs, rhs in zip(x.get("series", []), y.get("series", []), strict=True):
            for p, q in zip(lhs.get("peaks", []), rhs.get("peaks", []), strict=True):
                old, new = p.get("height"), q.get("height")
                if type(old) is float and type(new) is float and old != new:
                    yield ("series.peaks.height", *_height(old, new))
                    q["height"] = old
        if json.dumps(x, sort_keys=True) != json.dumps(y, sort_keys=True):
            raise ValueError("non-numeric or protected JSON field")
    else:
        raise ValueError("exact file required")


def comparison(original: Path, regenerated: Path, expected: str, strict=False) -> dict:
    """Operate on a name emitted by the renderer, never a path from the digest map."""
    row = {"original": expected, "state": "missing"}
    if not all(p.is_file() and not p.is_symlink() for p in (original, regenerated)):
        return row
    before = original.read_bytes()
    if digest(before) != expected:
        return dict(row, state="reference_changed")
    after = regenerated.read_bytes()
    row["reproduced"] = digest(after)
    if row["reproduced"] == expected:
        return dict(row, state="exact")
    if strict:
        return dict(row, state="different")
    changed, maximum, relative = {}, 0.0, 0.0
    height_ulps = 0.0
    try:
        for field, old, new in _changes(before, after, original.name):
            if not (
                math.isfinite(old)
                and math.isfinite(new)
                and math.isclose(old, new, rel_tol=RELATIVE, abs_tol=ABSOLUTE)
            ):
                return dict(row, state="different")
            changed[field] = changed.get(field, 0) + 1
            if field in {"density", "series.peaks.height"}:
                height_ulps = max(height_ulps, abs(old - new) / min(math.ulp(old), math.ulp(new)))
            maximum = max(maximum, abs(old - new))
            relative = max(relative, abs(old - new) / max(abs(old), abs(new), ABSOLUTE))
    except (TypeError, ValueError, csv.Error, KeyError, AttributeError, OverflowError):
        return dict(row, state="different")
    if not changed:
        return dict(row, state="different")
    if "density" in changed or "series.peaks.height" in changed:
        row.update(peak_height_limit_ulps=PEAK_ULPS, max_peak_height_ulps=height_ulps)
    return dict(row, state="numeric", changed=changed, max_abs=maximum, max_rel=relative)


def verify(base: Path, out: Path, names: list[str], strict=False) -> dict:
    """Report file-level differences for a complete, trusted export."""
    original = base / "results"
    digests = json_object((base / "results.sha256.json").read_bytes())
    generated = set(names)
    recorded = {p.name for p in original.iterdir() if p.is_file()} if original.is_dir() else set()
    coverage = len(generated) == len(names) and generated == set(digests) == recorded
    files = {name: comparison(original / name, out / name, digests.get(name), strict) for name in names}
    exact = sum(row["state"] == "exact" for row in files.values())
    numeric = sum(row["state"] == "numeric" for row in files.values())
    return dict(
        passed=coverage and exact + numeric == len(files),
        matching_file_sets=coverage,
        exact=exact,
        numeric=numeric,
        total=len(files),
        strict=strict,
        relative_tolerance=0 if strict else RELATIVE,
        absolute_tolerance=0 if strict else ABSOLUTE,
        files=files,
    )
