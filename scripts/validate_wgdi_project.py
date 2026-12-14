"""Audit a trusted PhytoFlow project of sampled WGDI jobs in block mode.

Usage from the repository: python scripts/validate_wgdi_project.py P.zip
    [--previous smaller.zip] [--output result.json]
Uses the original collinearity files and pair tables in the project. Verifies
selection, grouping of reciprocal alignments, all recorded counts and medians.
This is separate from evaluating the biological adequacy of those estimates.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median
from zipfile import ZipFile

if __package__:
    from .validate_wgdi_samples import check, content_hash, pair_key, population
else:
    from validate_wgdi_samples import check, content_hash, pair_key, population


def rows(raw):
    return csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t")


def by_series(z, file, field):
    groups = defaultdict(dict)
    for row in rows(z.read("results/" + file + ".tsv")):
        group = groups[row["comparison"]]
        ident = row[field]
        check(ident not in group, f"Duplicate {file} row")
        group[ident] = row
    return groups


def estimates(raw, method, targets):
    table = csv.reader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t")
    header = next(table)
    index = header.index(method)
    counts = Counter(targets=len(targets), partial=0, invalid=0, empty=0, zeros=0, valid=0)
    pairs = {}
    for row in table:
        if not row:
            continue
        check(len(row) in (2, len(header)), "Ragged estimate")
        key = pair_key(*row[:2])
        check(key in targets and key not in pairs, "Unexpected or duplicate estimated pair")
        v = None
        if len(row) == 2:
            counts["partial"] += 1
        elif row[index].lower().strip() in {"", "na", "n/a", "null", ".", "-", "none", "nan"}:
            counts["empty"] += 1
        else:
            value = float(row[index])
            if not math.isfinite(value) or value < 0:
                counts["invalid"] += 1
            else:
                v = value
                counts["valid"] += 1
                counts["zeros"] += int(v == 0)
        pairs[key] = v
    counts["absent"] = len(targets) - len(pairs)
    check(
        sum(counts[k] for k in ("valid", "partial", "empty", "invalid", "absent")) == len(targets),
        "Inconsistent totals",
    )
    return pairs, counts


def verify(raw, spec, view, blocks, samples, series):
    a, b = spec["left"], spec["right"]
    name = spec["name"]
    og = set(view["outgroups"])
    role = ("out_self" if a in og else "self") if a == b else ("out_cross" if {a, b} & og else "cross")
    meta = json.loads(raw("ks_sample"))
    data = raw("blocks")
    check((meta["left"], meta["right"]) == (a, b), name + " taxa")
    check(
        content_hash(data) == meta["source"] and content_hash(raw("ks")) == meta["ks_sha256"],
        name + " input digests",
    )
    groups = population(data, a, b)
    chosen = {groups[h][0][0]: h for h in sorted(groups)[: meta["sampled"]]}
    check(meta["selected"] == chosen and len(chosen) == meta["sampled"], name + " hash selection")
    check(sum(len(groups[h]) for h in chosen.values()) == meta["raw_alignments"], name + " directions")
    check(len(groups) == meta["population"], name + " population")
    targets = {pair_key(g, h) for rank in chosen.values() for g, _, h, _ in groups[rank][0][2]}
    check(len(targets) == meta["pairs"], name + " targets")
    pairs, count = estimates(raw("ks"), spec["method"], targets)
    check(not meta.get("extension") or len(pairs) == len(targets), name + " incomplete extension")
    count.update(
        population=len(groups),
        sampled=len(chosen),
        raw=sum(map(len, groups.values())),
        anchors=0,
        medians=0,
        window_hits=0,
        retained=0,
        retained_sample=0,
    )
    filtered = {}
    values = {}
    for group in groups.values():
        key, p, anchors, _ = group[0]
        pmax = max(r[1] for r in group)
        if len(anchors) < view["min_length"] or pmax > view["max_p"]:
            continue
        count["retained"] += 1
        count["anchors"] += len(anchors)
        picked = key in chosen
        vals = [pairs.get(pair_key(g, h)) for g, _, h, _ in anchors] if picked else []
        vals = [v for v in vals if v is not None]
        estimate = median(vals) if vals else None
        filtered[key] = estimate
        window = view.get("window")
        hit = bool(window and estimate is not None and window[0] <= estimate <= window[1])
        row = blocks[key]
        check(
            row["role"] == role and int(row["n"]) == len(anchors) == int(row["anchors_with_positions"]),
            name + " role or count " + key,
        )
        check(
            float(row["pvalue"]) == p
            and float(row["filter_p_max"]) == pmax
            and int(row["reciprocal_count"]) == len(group) - 1,
            name + " directions " + key,
        )
        check(
            int(row["sampled_for_Ks"]) == picked and row["matched_window"] == (str(int(hit)) if window else ""),
            name + " flags " + key,
        )
        check((float(row["median_Ks"]) if row["median_Ks"] else None) == estimate, name + " median " + key)
        if picked:
            mapped = samples[key]
            check(
                mapped["estimator"] == spec["method"] and mapped["role"] == role and mapped["unit"] == "blocks",
                name + " type " + key,
            )
            check((float(mapped["Ks"]) if mapped["Ks"] else None) == estimate, name + " estimate " + key)
            values[key] = estimate
            count["retained_sample"] += 1
            count["medians"] += int(estimate is not None)
            count["window_hits"] += int(hit)
    usable = [v for v in values.values() if v is not None]
    check(filtered.keys() == blocks.keys() and values.keys() == samples.keys(), name + " block set")
    check(
        len(usable) == series["n"]
        and series["missing"] == len(values) - len(usable)
        and series["blocks"] == len(filtered)
        and series["anchors"] == count["anchors"]
        and series["over"] == sum(v > view["x_max"] for v in usable),
        name + " summary",
    )
    point = median(usable) if usable else None
    check(point == series["median"], name + " global median")
    return dict(
        name=name, role=role, counts=dict(count), median=point, source=meta["source"], ks_sha256=meta["ks_sha256"]
    ), (chosen, pairs, values, meta.get("inputs"))


def profiles(z, m, detail, records):
    """Rebuild plotted self profiles from verified selections, without NumPy."""
    v = m["view"]
    target = v.get("tree_ks")
    if not target:
        return []
    event = next(e for e in v["events"] if e["name"] == target)
    lo, hi = event["interval"]
    axis = max(hi, v["x_max"])
    breaks = [i * (axis / 96) for i in range(96)] + [axis]
    desc = set(event["branch"].split("|"))
    og = set(v["outgroups"])
    pair = m["project"]["pairs"]
    ref = next(p for p in pair if p["name"] == event["source"])
    counts = {r["name"]: r["counts"] for r in records}
    check(ref["left"] == ref["right"] and ref["left"] in desc, "Invalid profile source")
    names = set()
    output = []
    for row in rows(z.read("results/tree_ks.tsv")):
        t = row["taxon"]
        check(t not in names, "Duplicate profile taxon")
        names.add(t)
        focal = t == ref["left"]
        check(
            row["event"] == target
            and row["branch"] == event["branch"]
            and row["unit"] == "blocks"
            and row["method"] == ref["method"]
            and (float(row["Ks_min"]), float(row["Ks_max"]), float(row["axis_max"])) == (lo, hi, axis),
            t + " axes",
        )
        role = [int(row[x]) for x in ("visible", "outgroup", "descendant", "focal")]
        check(role == [not v["ingroup_only"] or t not in og, t in og, t in desc, focal], t + " role")
        runs = [p for p in pair if p["left"] == p["right"] == t]
        candidates = [p["name"] for p in runs if p["method"] == ref["method"]]
        check(json.loads(row["source_options"]) == candidates, t + " options")
        key = (
            event["source"] if focal else candidates[0] if len(candidates) == 1 else v["tree_ks_sources"].get(t, "")
        )
        check(key == row["series"], t + " selection")
        if not key:
            check(
                row["status"] == ("choose" if candidates else "incompatible" if runs else "absent")
                and not any(row[k] for k in ("valid", "hits", "missing", "median", "histogram_96_bins")),
                t + " gap",
            )
            continue
        data = list(detail[key][2].values())
        usable = [x for x in data if x is not None]
        hist = [0] * 96
        for x in usable:
            if x <= axis:
                hist[min(bisect_right(breaks, x) - 1, 95)] += 1
        hits = sum(lo <= x <= hi for x in usable)
        c = counts[key]
        check(row["status"] == ("empty" if not usable else "ok" if sum(hist) else "off_axis"), t + " status")
        check(
            (float(row["median"]) if row["median"] else None) == (median(usable) if usable else None), t + " median"
        )
        check(
            [int(row[k]) for k in ("valid", "missing", "on_axis", "sampled")]
            == [len(usable), len(data) - len(usable), sum(hist), c["sampled"] < c["population"]],
            t + " denominators",
        )
        check(
            row["hits"] == (str(hits) if usable else "") and json.loads(row["histogram_96_bins"]) == hist,
            t + " histogram",
        )
        output.append(
            dict(
                species=t,
                hits=hits if usable else None,
                valid=len(usable),
                on_axis=sum(hist),
                available=len(data),
                outgroup=t in og,
                descendant=t in desc,
            )
        )
    check(len(names) == m["checks"]["tips"] and (og | desc) <= names, "Profile coverage")
    return output


def audit(file, previous=None):
    with ZipFile(file) as z:
        m = json.loads(z.read("project.json"))
        v = m["view"]
        check(v["mode"] == "blocks", "Use block mode")
        blocks = by_series(z, "blocks", "id")
        samples = by_series(z, "ks_samples", "block")
        out, detail = [], {}
        total = Counter()
        for spec in m["project"]["pairs"]:

            def read(key, *, spec=spec):
                ref = spec[key]
                data = z.read("inputs/" + ref)
                check(content_hash(data) == m["sources"][ref]["sha256"], "Source digest mismatch")
                return data

            name = spec["name"]
            rec, stats = verify(read, spec, v, blocks[name], samples[name], m["checks"]["series"][name])
            out.append(rec)
            total.update(rec["counts"])
            detail[name] = stats
        check(set(detail) == set(blocks) == set(samples), "Unknown comparison")
        profiles_on_tree = profiles(z, m, detail, out)
    result = dict(
        project=content_hash(file.read_bytes()),
        window=v["window"],
        filters=[v["min_length"], v["max_p"]],
        comparisons=out,
        counts=dict(total),
        profiles=profiles_on_tree,
    )
    if previous:
        earlier, old = audit(previous)
        check(
            set(old) == set(detail)
            and result["filters"] == earlier["filters"]
            and result["window"] == earlier["window"],
            "Scope or settings changed",
        )
        for now, then in zip(out, earlier["comparisons"]):
            name = now["name"]
            check(all(now[k] == then[k] for k in ("name", "source", "role")), "Order, blocks or roles changed")
            check(old[name][3] == detail[name][3], name + " input sequences changed")
            for index, label in enumerate(("selection", "pairs", "medians")):
                check(old[name][index].items() <= detail[name][index].items(), name + " inconsistency in " + label)
        result.update(consistent_subset=earlier["project"], subset_counts=earlier["counts"])
    return result, detail


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("--previous", type=Path)
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    record, _ = audit(args.project, args.previous)
    if args.output:
        args.output.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n", encoding="utf8")
    print(record["counts"])


if __name__ == "__main__":
    main()
