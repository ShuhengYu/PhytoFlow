"""Recount a PhytoFlow gene evidence project with Python 3.10+ standard library only.

Run: python -I scripts/audit_evidence.py PhytoFlow_Evidence.zip
Checks integrity, per-gene calls, overlaps and heatmap selection without extracting
files. Does not refit a model, verify source authenticity or inspect annotations.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
from collections import Counter
from pathlib import Path
from zipfile import BadZipFile, ZipFile

MIB = 1024 ** 2


def require(value, message):
    if not value:
        raise ValueError(message)


def safe_text(text):
    return "'" + text if text.lstrip().startswith(("=", "+", "-", "@")) else text


def read_table(z, name):
    with z.open(name) as data, io.TextIOWrapper(data, "utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t", strict=True)
        fields = rows.fieldnames or []
        require(fields and len(fields) == len(set(fields)), f"{name}: invalid headers")
        for i, row in enumerate(rows, 1):
            require(i <= 300_000 and None not in row and None not in row.values(), f"{name}: invalid row {i}")
            yield row


def check_files(z):
    files = z.infolist()
    names = set(z.namelist())
    require(0 < len(files) == len(names) <= 32, "Missing, duplicate or excessive files")
    require(sum(f.file_size for f in files) <= 256 * MIB, "Project is too large")
    require(z.getinfo("SHA256SUMS.txt").file_size < 16_384, "Invalid manifest")
    checked = {}
    for line in z.read("SHA256SUMS.txt").decode("utf-8-sig").splitlines():
        digest, name = line.split("  ", 1)
        require(name not in checked, "Repeated checksum entry")
        checked[name] = digest
    require(set(checked) == names - {"SHA256SUMS.txt"}, "Checksum manifest mismatch")
    for name, digest in checked.items():
        h = hashlib.sha256()
        with z.open(name) as f:
            while chunk := f.read(MIB):
                h.update(chunk)
        require(h.hexdigest() == digest, "SHA-256 mismatch")
    for name in ("project.json", "summary.json"):
        require(z.getinfo(name).file_size <= MIB, "Metadata is too large")
    meta = json.loads(z.read("project.json"))
    require(meta["format"] == "phytoflow.evidence/1", "Unsupported project version")
    for key, src in meta["sources"].items():
        require(checked["inputs/" + key + ".tsv"] == src["sha256"], "Input digest mismatch")
    require({s for s in names if s.startswith("inputs/")} ==
            {"inputs/" + k + ".tsv" for k in meta["sources"]}, "Unexpected input table")
    return meta


def read_fit(z, i, conf):
    out = {}
    for row in read_table(z, f"inputs/fit_{i}.tsv"):
        key = row["gene_id"]
        require(key and key not in out and len(out) < 200_000, "Invalid fit ID or row count")
        effect, p = row["log2FoldChange"], row["padj"]
        x, q = number(effect), number(p)
        if q is not None:
            require(0 <= q <= 1, "Invalid adjusted P")
        state = "untested"
        if x is not None and q is not None:
            state = "other"
            if x != 0 and abs(x) >= conf["lfc"] and q < conf["alpha"]:
                state = "up" if x > 0 else "down"
        require((state == "untested") == (row["de_status"] != "ok"), "Inconsistent test status")
        out[key] = (state, x, q)
    return out


def number(raw):
    if not raw:
        return None
    value = float(raw)
    require(math.isfinite(value), "Nonfinite statistic")
    return value


def heatmap(z, conf, pool, shared):
    values, variance = {}, {}
    samples = None
    seen = set()
    for row in read_table(z, "inputs/matrix.tsv"):
        key = row.pop("gene_id")
        require(key and key not in seen and len(seen) < 200_000, "Invalid matrix ID or row count")
        seen.add(key)
        if samples is None:
            samples = list(row)
            require(2 <= len(samples) <= 32, "Invalid sample count")
        if key not in pool:
            continue
        vals = list(map(float, row.values()))
        require(all(math.isfinite(x) and x >= 0 for x in vals), "Invalid matrix value")
        if conf["log"]:
            vals = [math.log1p(x) / math.log(2) for x in vals]
        if max(vals) > min(vals):
            mu = math.fsum(vals) / len(vals)
            var = math.fsum((x - mu) ** 2 for x in vals) / (len(vals) - 1)
            require(0 < var < math.inf, "Variance out of range")
            values[key], variance[key] = vals, var
    eligible = set(values) & shared if conf.get("lock_rows") else values
    order = sorted(eligible, key=lambda k: (-variance[k], k))[:conf["top"]]
    if conf.get("lock_rows"):
        recorded = json.loads(z.read("row_selection.json"))
        require(recorded["heatmap_ids"] == order and recorded["lock_rows"], "Locked row selection differs")
    if not order:
        require("heat_input.tsv" not in z.namelist() and "heat_row_z.tsv" not in z.namelist(),
                "Unexpected selected rows")
        return set(), 0, len(values)
    for name in ("heat_input.tsv", "heat_row_z.tsv"):
        rows = read_table(z, name)
        for i, key in enumerate(order, 1):
            row = next(rows, None)
            require(row is not None and row.pop("gene_id") == safe_text(key),
                    f"{name}: row {i} differs. Inspect variance ties and ranking")
            require(list(row) == [safe_text(x) for x in samples], "Sample order differs")
            expected = values[key]
            if name == "heat_row_z.tsv":
                mu = math.fsum(expected) / len(expected)
                sd = math.sqrt(variance[key] * (len(expected) - 1) / len(expected))
                expected = [(x - mu) / sd for x in expected]
            require(all(math.isclose(float(a), b, rel_tol=1e-10, abs_tol=1e-12)
                        for a, b in zip(row.values(), expected, strict=True)),
                    f"{name}: value mismatch at row {i}")
        require(next(rows, None) is None, f"{name}: unexpected rows")
    return set(order), len(order) * len(samples), len(values)


def audit(path):
    require(Path(path).stat().st_size <= 96 * MIB, "Archive exceeds 96 MiB")
    with ZipFile(path) as z:
        meta = check_files(z)
        summary = json.loads(z.read("summary.json"))
        cfg = meta["settings"]
        n = len(cfg["labels"])
        require(1 <= n <= 3 and 0 < cfg["alpha"] <= 1 and 0 <= cfg["lfc"] <= 100 and
                isinstance(cfg["log"], bool) and 1 <= cfg["top"] <= 180, "Invalid settings")
        require(summary["settings"] == cfg, "Settings mismatch")
        sources = meta["sources"]
        require(set(sources) - {"family", "matrix"} == {f"fit_{i+1}" for i in range(n)}, "Invalid fits")
        fits = [read_fit(z, i+1, cfg) for i in range(n)]
        family = None
        if "family" in sources:
            family = set()
            for row in read_table(z, "inputs/family.tsv"):
                key = row["gene_id"]
                require(key and key not in family and len(family) < 200_000, "Invalid family IDs")
                family.add(key)
        pool = family if family is not None else set(fits[0])
        keys = set(pool).union(*fits)
        require(0 < len(keys) <= 300_000, "Invalid project size")
        matrix = "matrix" in sources
        shared_ids = set.intersection(*[{g for g, record in fit.items() if record[0] in ("up", "down")} for fit in fits])
        selected, cells, varying = heatmap(z, cfg, pool, shared_ids) if matrix else (set(), 0, 0)
        if matrix:
            require(summary["profile"]["selected"] == len(selected) and
                    summary["profile"]["varying"] == varying, "Heatmap row count mismatch")
        require(len(summary["fits"]) == n, "Incorrect fit count")
        for fit, recorded in zip(fits, summary["fits"], strict=True):
            c = Counter(rec[0] for rec in fit.values())
            expected = dict(rows=len(fit), tested=len(fit)-c["untested"], untested=c["untested"],
                            called=c["up"]+c["down"], up=c["up"], down=c["down"], absent=len(keys)-len(fit))
            require(all(recorded[k] == v for k, v in expected.items()), "Fit count mismatch")
        counts, common = Counter(), Counter()
        eligible = {"up", "down", "other"}
        called = {"up", "down"}
        evidence = read_table(z, "evidence.tsv")
        conflicts = 0
        absent = ("absent", None, None)
        for i, key in enumerate(sorted(keys), 1):
            row = next(evidence, None)
            require(row and row["gene_id"] == safe_text(key), f"ID mismatch at row {i}")
            states = []
            for tag, fit in zip("ABC"[:n], fits, strict=True):
                state, x, q = fit.get(key, absent)
                require(x == number(row[tag + "_log2FC"]) and q == number(row[tag + "_padj"]),
                        f"Statistic mismatch at row {i} in {tag}")
                states.append(state)
            exact = "".join("1" if s in called else "0" for s in states)
            joint = all(s in eligible for s in states)
            opposite = called.issubset(states)
            conflicts += int(opposite)
            require(row["pattern"] == exact and row["all_tested"] == str(joint) and
                    row["opposing_calls"] == str(opposite) and
                    [row[tag + "_state"] for tag in "ABC"[:n]] == states,
                    f"Call mismatch at row {i}")
            if matrix:
                require(row["displayed"] == str(key in selected), f"Selection mismatch at row {i}")
            counts[exact] += 1
            if joint:
                common[exact] += 1
        require(next(evidence, None) is None, "Unexpected evidence rows")
        hit = {k for k in pool if fits[0].get(k, absent)[0] in called}
        out = dict(rows=len(keys), common_tested=sum(common.values()),
                   union=len(keys)-counts["0"*n], common_union=sum(common.values())-common["0"*n],
                   shared=counts["1"*n], opposing=conflicts, pool=len(pool), primary_hits=len(hit),
                   retained=len(hit & selected), omitted=len(hit-selected) if matrix else 0,
                   extra=sum(fits[0].get(k, absent)[0] == "other" for k in selected))
        require(all(summary[k] == v for k, v in out.items()), "Summary count mismatch")
        combos = [{"pattern": k, "count": counts[k], "common": common[k]} for k in
                  sorted((format(i, f"0{n}b") for i in range(1, 2 ** n)), key=lambda s: (-s.count("1"), -int(s, 2)))]
        exported = [{"pattern": r["pattern"], "count": int(r["count"]), "common": int(r["common"])}
                    for r in read_table(z, "combinations.tsv")]
        require(combos == exported == summary["patterns"], "Exact combination mismatch")
        return dict(status="PASS", **out, combinations=len(combos), heat_rows=len(selected),
                    heat_values_per_table=cells)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path, help="An exported gene evidence ZIP")
    args = parser.parse_args()
    try:
        print(json.dumps(audit(args.project), indent=2))
    except (ValueError, KeyError, TypeError, OverflowError, OSError, BadZipFile, csv.Error,
            RuntimeError, ZeroDivisionError, AttributeError, EOFError) as exc:
        parser.exit(1, f"REVIEW: {exc}\n")
