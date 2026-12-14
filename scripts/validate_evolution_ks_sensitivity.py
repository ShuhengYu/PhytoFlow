"""Audit a native WGDI self comparison using raw IDs and an unbinned Gaussian kernel.

The counts are tested exactly, including unestimated, off-axis and same-chromosome
pairs. Positions are compared with a continuous density near each reported mode.
The continuous calculation does not implement PhytoFlow's prominence criterion.
No point estimates are converted into event ages, probabilities or ploidy levels.
Run on trusted native projects only.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import re
import sys
from hashlib import sha256
from pathlib import Path
from statistics import median
from zipfile import ZipFile

import numpy as np
from scipy.optimize import minimize_scalar

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from phytoflow.evolution.models import Pair, Project, View
from phytoflow.evolution.study import Source, Study


def read_self(path, taxon):
    with ZipFile(path) as z:
        manifest = json.loads(z.read("project.json"))
        matches = [p for p in manifest["project"]["pairs"] if p["left"] == p["right"] == taxon]
        if len(matches) != 1:
            raise ValueError("Use one self comparison per target taxon.")
        spec = Pair.model_validate(matches[0])
        if not (spec.ks and spec.blocks and (spec.lens1 or spec.lens2)):
            raise ValueError("Need lens, raw WGDI blocks and pairs.ks.")
        project = Project(pairs=[spec])
        sources = {}
        for key in set(project.references()):
            raw = z.read("inputs/" + key)
            entry = manifest["sources"][key]
            if sha256(raw).hexdigest() != entry["sha256"]:
                raise ValueError(f"SHA-256 mismatch in {key}")
            sources[key] = Source(entry["filename"], raw)

    def content(key):
        return sources[key].data.decode("utf-8-sig")

    lengths = [s.split()[0] for s in content(spec.lens1 or spec.lens2).splitlines() if s.strip()]
    pairs = {}
    for row in csv.DictReader(io.StringIO(content(spec.ks)), delimiter="\t"):
        key = tuple(sorted((row["id1"], row["id2"])))
        if key[0] == key[1]:
            continue
        try:
            value = float(row[spec.method])
        except (ValueError, TypeError):
            value = math.nan
        pairs[key] = value if math.isfinite(value) and value >= 0 else None
    raw = content(spec.blocks)
    subset = set(json.loads(content(spec.ks_sample))["selected"]) if spec.ks_sample else None
    # Identify mirror copies by the complete multiset of unordered gene pairs.
    by_id = {}
    for section in re.split(r"^#+\s+Alignment\s+", raw, flags=re.M)[1:]:
        header, *rows = section.splitlines()
        ident = header.split(":")[0].strip()
        fields = header.split()
        seq = frozenset(next(x for x in fields if "&" in x).split("&"))
        p = next((float(x.split("=")[1]) for x in fields if x.startswith("pvalue=")), None)
        keys = []
        for row in rows:
            if row and not row.startswith("#"):
                x, _, y, *_ = row.split()
                keys.append(tuple(sorted([x, y])))
        assert len(keys) == int(next(x[2:] for x in fields if x.startswith("N=")))
        seal = tuple(sorted(keys))
        if seal in by_id:
            assert by_id[seal][0] == seq
        _, labels, ps = by_id.setdefault(seal, (seq, set(), []))
        labels.add(ident)
        ps.append(p)
    if not by_id:
        raise ValueError("This check expects raw native WGDI alignments.")
    blocks = [(keys, seq, ps) for keys, (seq, ids, ps) in by_id.items() if subset is None or subset & ids]
    assert subset is None or len(blocks) == len(subset)
    return Study(project, sources), lengths, blocks, pairs, len(by_id)


def collect(blocks, pairs, mode, min_length, cutoff):
    counts = []
    seen = set()
    for keys, seq, ps in blocks:
        if len(keys) < min_length or (cutoff < 1 and any(p is None or p > cutoff for p in ps)):
            continue
        if mode == "anchors":
            for key in keys:
                if key[0] != key[1] and key not in seen:
                    seen.add(key)
                    counts.append((seq, pairs.get(key)))
        else:
            finite = [pairs[k] for k in keys if pairs.get(k) is not None]
            counts.append((seq, median(finite) if finite else None))
    return counts


def nearest_peak(values, x, h, axis):
    # Compare the binned peak to a directly evaluated reflected Gaussian sum.
    a = np.asarray([v for v in values if v <= x + 12 * h])

    def neg_density(t):
        return -float(np.sum(np.exp(-0.5 * ((a - t) / h) ** 2) + np.exp(-0.5 * ((a + t) / h) ** 2)))

    lo, hi = max(x - h * 0.65, 0), min(x + h * 0.65, axis)
    fit = minimize_scalar(neg_density, bounds=(lo, hi), method="bounded", options={"xatol": 1e-10})
    if not (fit.success and lo + 1e-6 < fit.x < hi - 1e-6):
        return None
    return float(fit.x)


def run(path, taxon, window, axis=3.0, widths=(0.06, 0.1, 0.14)):
    st, lengths, blocks, pairs, total = read_self(path, taxon)
    output = dict(
        taxon=taxon,
        sha256=sha256(path.read_bytes()).hexdigest(),
        window=window,
        axis=axis,
        chromosomes=lengths,
        blocks=total,
        selected=len(blocks),
        gene_pairs=len(pairs),
        valid_gene_pairs=sum(k is not None for k in pairs.values()),
        checks=[],
    )
    max_diff = 0
    matched = detected = count = 0
    for size, cut in [(1, 1.0), (10, 1.0), (1, 0.05), (10, 0.05)]:
        for mode in ("blocks", "anchors"):
            observed = collect(blocks, pairs, mode, size, cut)
            if not any(v is not None for _, v in observed):
                output["checks"].append(dict(length=size, max_p=cut, unit=mode, empty=True))
                continue
            for width in widths:
                s = st.analyse(
                    View(
                        chart="ks",
                        ks_omit=True,
                        window=window,
                        x_max=axis,
                        bandwidth=width,
                        mode=mode,
                        min_length=size,
                        max_p=cut,
                    )
                )
                o = s.omission
                assert [r["chromosome"] for r in o.trials] == lengths
                rows = []
                for r in [o.primary, *o.trials]:
                    count += 1
                    c = r["chromosome"]
                    remaining = [v for incident, v in observed if c not in incident]
                    values = [v for v in remaining if v is not None]
                    n = len(values)
                    on_axis = [v for v in values if v <= axis]
                    assert r["valid"] == n and r["missing"] == len(remaining) - n
                    assert r["removed"] == sum(v is not None for j, v in observed if c in j)
                    assert r["removed_missing"] == sum(v is None for j, v in observed if c in j)
                    assert r["hits"] == sum(window[0] <= v <= window[1] for v in values)
                    assert r["axis"] == len(on_axis) and r["fraction"] == (r["hits"] / n if n else None)
                    if c and not r["removed"]:
                        assert r["state"] == "unrepresented"
                    elif len(on_axis) < 8 or min(on_axis) == max(on_axis):
                        assert r["state"] == "insufficient"
                    else:
                        assert r["state"] in ("mode", "absent")
                    exact = None
                    if r["state"] == "mode":
                        detected += 1
                        assert window[0] <= r["position"] <= window[1]
                        exact = nearest_peak(values, r["position"], width, axis)
                        if exact is not None:
                            matched += 1
                            max_diff = max(max_diff, abs(exact - r["position"]))
                    rows.append({**r, "direct_nearby_position": exact})
                output["checks"].append(
                    dict(
                        length=size,
                        max_p=cut,
                        unit=mode,
                        bandwidth=width,
                        detected=o.detected,
                        evaluated=o.evaluated,
                        sensitive=o.sensitive,
                        rows=rows,
                    )
                )
    output.update(
        count_checks=count,
        reported_modes=detected,
        nearby_direct_modes=matched,
        maximum_absolute_shift=max_diff if matched else None,
    )
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("--taxon", required=True)
    parser.add_argument("--window", nargs=2, type=float, required=True)
    parser.add_argument("--axis", type=float, default=3.0)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not 0 <= args.window[0] < args.window[1] <= args.axis or not __debug__:
        parser.error("Check the window, axis and assertion settings.")
    report = run(args.project, args.taxon, args.window, args.axis)
    args.output.write_text(
        json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
    print({k: v for k, v in report.items() if k != "checks"})
    for trial in report["checks"]:
        if trial.get("bandwidth") == 0.1:
            r = trial["rows"][0]
            print(
                trial["unit"],
                trial["length"],
                trial["max_p"],
                r["hits"],
                r["valid"],
                r["position"],
                trial["detected"],
                "/",
                trial["evaluated"],
            )
