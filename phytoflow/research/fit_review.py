"""Read data from a WGCNA fit without running uploaded R, Python or shell code."""

from __future__ import annotations

import base64
from collections import Counter
import csv
import io
import json
import math
from pathlib import Path
import re

from phytoflow import __version__
from phytoflow.core.archive_data import DataArchive, digest, json_object
from . import compute_node as node, wgcna
from .tables import check, number

BAD = "结果与输入或参数不符 / Inconsistent WGCNA results"
LIMIT = 64 * node.MIB
# The old template differs only by the optional tree-coordinate table. Never
# execute the archived script. Preserve provenance when upgrading the data ZIP.
SCRIPT_A3 = "af17acf4d1246edd34908d040cce5043dd448a87fd6473c0b254d55b050f125a"


def _image(raw):
    # Never pass a general file or oversized image straight through to the browser.
    from PIL import Image

    try:
        with Image.open(io.BytesIO(raw), formats=["PNG"]) as img:
            check(0 < img.width <= 4000 and 0 < img.height <= 3200, BAD)
            img.verify()
    except (ValueError, OSError, SyntaxError, Image.DecompressionBombError, EOFError) as exc:
        raise ValueError("Invalid WGCNA image / 质控图损坏") from exc


def outputs(archive, folder, prefix="", hashes=None):
    names = {k[len(prefix):] for k in archive.zip.namelist() if k.startswith(prefix)}
    check(set(node.REQUIRED) <= names <= set(node.REQUIRED + node.OPTIONAL), BAD)
    folder.mkdir(exist_ok=False)
    for name in sorted(names):
        expected = hashes[prefix + name] if hashes is not None else None
        raw = archive.read(prefix + name, 32 * node.MIB, expected)
        if name.endswith(".png"):
            _image(raw)
        (folder / name).write_bytes(raw)


def _rows(path, maximum):
    with path.open(encoding="utf-8-sig", newline="") as src:
        reader = csv.DictReader(src, delimiter="\t", quoting=csv.QUOTE_NONE, strict=True)
        names = reader.fieldnames
        check(names and len(set(names)) == len(names) and len(names) <= 1000, BAD)
        for n, row in enumerate(reader):
            check(n < maximum and None not in row and all(v is not None for v in row.values()), BAD)
            yield row


def _finite(value, lo=0, hi=1, na=False):
    if na and value == "NA":
        return None
    return number(value, "WGCNA", lo, hi)


def validate(root, meta):
    """Cross-check keyed tables, direction, filtering and edge accounting, including grey and empty graphs."""
    out = root / "fit"
    cfg = meta["settings"]
    n = meta["samples"]
    limit = cfg["max_genes"]
    stats = list(_rows(out / "summary.tsv", 1))
    check(len(stats) == 1, BAD)
    stats = stats[0]
    check(int(stats["genes"]) == meta["genes"] and int(stats["samples"]) == n, BAD)
    check(all(re.fullmatch(r"[0-9][\d.-]{0,34}", stats[k]) for k in ("R", "engine")), BAD)
    powers = {}
    selected = []
    for p in _rows(out / "power.tsv", 31):
        k = number(p["power"], "power", 1, 30, integer=True)
        check(k not in powers and p["selected"] in ("0", "1"), BAD)
        r2 = _finite(p["R2"], na=True)
        slope = _finite(p["slope"], -1e20, 1e20, na=True)
        mean = _finite(p["mean_k"], 0, limit, na=True)
        powers[k] = (r2, slope, mean)
        if p["selected"] == "1":
            selected.append(k)
    chosen = int(stats["power"])
    check(selected == [chosen] and set(powers) == set(range(1, 11)) | set(range(12, 31, 2)) | {chosen}, BAD)
    rule = stats["rule"]
    eligible = [v for v, (fit, slope, mean) in sorted(powers.items())
                if None not in (fit, slope, mean) and fit >= cfg["fit_cut"] and slope < 0 and mean >= 1]
    if cfg["power"]:
        check(rule == "manual" and chosen == cfg["power"], BAD)
    elif rule == "exploratory_fallback":
        check(not eligible and chosen == (18 if n < 20 else 16 if n < 30 else 14 if n < 40 else 12), BAD)
    else:
        check(rule == "first_eligible" and bool(eligible) and chosen == eligible[0], BAD)

    source = (root / "expression.tsv").open(encoding="utf8")
    with source:
        samples = source.readline().rstrip("\r\n").split("\t")[1:]
        retained, usable, count = set(), 0, 0
        for row in _rows(out / "filter.tsv", meta["genes"]):
            count += 1
            check(row["gene_id"] == source.readline().partition("\t")[0], BAD)
            choice = row["decision"]
            check(choice in ("retained", "below_variance_rank", "low_expression", "constant"), BAD)
            usable += choice in ("below_variance_rank", "retained")
            if choice == "retained":
                retained.add(row["gene_id"])
        check(not source.readline() and count == meta["genes"] and usable == int(stats["usable"]), BAD)
    check(int(stats["retained"]) == len(retained) == min(usable, limit) and len(retained) > 0, BAD)
    check([row["sample"] for row in _rows(out / "samples.tsv", n)] == samples, BAD)
    members = {}
    for row in _rows(out / "membership.tsv", limit):
        name = row["gene_id"]
        check(name not in members and re.fullmatch("[a-zA-Z][a-zA-Z0-9]{0,50}", row["module"]), BAD)
        members[name] = row["module"]
    check(set(members) == retained, BAD)
    modules = set(members.values()) - {"grey"}
    check(len(modules) == int(stats["modules"]) > 0, BAD)
    check(sum(c == "grey" for c in members.values()) == int(stats["grey"]), BAD)
    eigen = list(_rows(out / "eigengenes.tsv", n))
    check([row["sample"] for row in eigen] == samples and set(eigen[0]) == {"sample"} | {"ME" + m for m in modules}, BAD)
    for row in eigen:
        for m in modules:
            _finite(row["ME" + m], -1.001, 1.001)
    grid = {(m, t) for m in modules for t in meta["traits"]}
    for row in _rows(out / "associations.tsv", len(grid)):
        pair = row["module"], row["trait"]
        check(pair in grid and int(row["n"]) == n, BAD)
        grid.remove(pair)
        _finite(row["r"], -1.000001, 1.000001)
        _finite(row["pvalue"])
        _finite(row["padj"])
    check(not grid, BAD)
    degrees = {}
    passing = {}
    candidates = 0
    for row in _rows(out / "nodes.tsv", limit):
        name = row["gene_id"]
        check(name not in degrees and members.get(name) == row["module"], BAD)
        gs = _finite(row["GS"], -1, 1)
        mm = _finite(row["MM"], -1, 1, na=row["module"] == "grey")
        _finite(row["GS_pvalue"])
        _finite(row["GS_padj"])
        candidate = int(row["candidate"])
        check(candidate in (0, 1) and (row["module"] != "grey" or not candidate), BAD)
        if mm is not None:
            cutoff = min(abs(gs), abs(mm)) - cfg["hub"]
            if abs(cutoff) > 1e-12:
                check(candidate == (cutoff > 0), BAD)
        candidates += candidate
        degrees[name] = int(row["exported_degree"])
        passing[name] = int(row["passing_degree"])
        check(0 <= degrees[name] <= passing[name] < len(retained), BAD)
    check(set(degrees) == retained and int(stats["candidates"]) == candidates, BAD)
    check(sum(v == 0 for v in degrees.values()) == int(stats["exported_isolates"])
          and sum(v == 0 for v in passing.values()) == int(stats["passing_isolates"]), BAD)
    check(sum(passing.values()) == 2 * int(stats["passing_edges"]), BAD)
    pairs, actual = set(), Counter()
    path = out / "edges.tsv"
    with path.open(encoding="utf-8-sig") as src:
        check(src.readline().rstrip("\r\n") == "Source\tTarget\tWeight", BAD)
    for row in _rows(path, cfg["edge_limit"]):
        a, b = sorted((row["Source"], row["Target"]))
        weight = _finite(row["Weight"])
        check(a != b and a in retained and b in retained and (a, b) not in pairs
              and weight > 0 and weight + 1e-12 >= cfg["weight"], BAD)
        pairs.add((a, b))
        actual.update((a, b))
    check(len(pairs) == int(stats["exported_edges"]) == min(int(stats["passing_edges"]), cfg["edge_limit"]), BAD)
    check(all(actual[k] == value for k, value in degrees.items()), BAD)


def result(root, meta, origin, verify=True):
    try:
        if verify:
            validate(root, meta)
        data = wgcna.read_results(root, meta)
        data["images"] = {name: base64.b64encode((root / "fit" / (name + ".png")).read_bytes()).decode("ascii")
                          for name in data["graphics"]}
        from .fit_explore import coordinates
        data.update(coordinates(root, meta))
        data["origin"] = origin
        return data
    except (KeyError, IndexError, TypeError, UnicodeError, csv.Error, OverflowError) as exc:
        raise ValueError(BAD) from exc


def inputs(archive, folder, hashes=None):
    """Validate plain input tables and rebuild ancillary files with this installation."""
    info = json_object(archive.read("manifest.json", node.MIB))
    compatible = ("0.7.0a3", "0.7.0a4", "0.7.0a5", "0.8.0", "0.9.0a1", "0.9.5a1", __version__)
    check(info.get("version") in compatible and isinstance(info.get("settings"), dict)
          and info.get("engine") in ("wsl", "native", "ssh") and type(info.get("synthetic")) is bool, BAD)
    checks = info.get("sha256")
    check(isinstance(checks, dict) and set(checks) == set(wgcna.INPUTS) - {"README.txt", "manifest.json"}
          and all(isinstance(v, str) for v in checks.values()), BAD)
    raw = {name: archive.read(name, 25 * node.MIB, check_) for name, check_ in checks.items()}
    check(len(raw["expression.tsv"]) + len(raw["design.txt"]) <= 25 * node.MIB, BAD)
    if hashes is not None:
        for name in wgcna.INPUTS:
            archive.read(name, 25 * node.MIB, hashes[name])
    cfg = info["settings"]
    check(not {"expression", "traits", "engine", "synthetic", "rscript_path"} & set(cfg), BAD)
    parsed = wgcna.Fit(expression=raw["expression.tsv"].decode("utf-8"), traits=raw["design.txt"].decode("utf-8"),
                       engine="wsl" if info["engine"] == "wsl" else "native", synthetic=info["synthetic"], **cfg)
    meta = wgcna.prepare(parsed, folder)
    for k in ("settings", "samples", "genes", "traits", "groups"):
        check(meta[k] == info.get(k), BAD)
    prior = info.get("source_version", info["version"])
    check(prior in compatible, BAD)
    for name, content in raw.items():
        if name == "fit.R" and prior == "0.7.0a3" and digest(content.replace(b"\r\n", b"\n")) == SCRIPT_A3:
            continue
        check((folder / name).read_bytes().replace(b"\r\n", b"\n") == content.replace(b"\r\n", b"\n"),
              "脚本、输入或设计版本不匹配 / Kit input or engine mismatch")
    meta["engine"] = info["engine"]
    meta["source_version"] = prior
    from phytoflow.plant_studies import matches_network, CITATIONS
    if not meta["synthetic"] and matches_network(hashes):
        meta["public_study"] = CITATIONS["network"]._asdict()
    if info.get("legacy_output") or (hashes is None and prior == "0.7.0a3"):
        meta["legacy_output"] = True
    if info["engine"] == "ssh":
        check(info.get("environment") in ("path", "conda"), BAD)
        meta["environment"] = info["environment"]
    (folder / "manifest.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf8")
    return meta


def restore(blob: bytes, folder: Path):
    with DataArchive(blob, max_bytes=160 * node.MIB, max_entries=25) as data:
        names = set(data.zip.namelist())
        check(all(k.startswith("fit/") or k in wgcna.INPUTS or k == "checksums.json" for k in names)
              and set(wgcna.INPUTS) <= names, "请打开含结果的完整建网包 / Select a complete WGCNA results ZIP")
        hashes = None
        if "checksums.json" in names:
            hashes = json_object(data.read("checksums.json", 16384))
            check(set(hashes) == names - {"checksums.json"} and
                  all(isinstance(v, str) and re.fullmatch("[0-9a-f]{64}", v) for v in hashes.values()), BAD)
        meta = inputs(data, folder, hashes)
        outputs(data, folder / "fit", "fit/", hashes)
    if hashes is None:
        meta["legacy_output"] = True
        (folder / "manifest.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf8")
    return result(folder, meta, "legacy" if meta.get("legacy_output") else "imported")
