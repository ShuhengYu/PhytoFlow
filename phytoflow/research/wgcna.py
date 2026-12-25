"""Local R WGCNA kit. Fixed scripts, with an optional local WSL interpreter."""
from __future__ import annotations

import csv
import hashlib
import io
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
from collections import Counter
from typing import Literal
from zipfile import ZIP_DEFLATED, ZipFile

from pydantic import BaseModel, ConfigDict, Field, model_validator

from phytoflow import __version__
from phytoflow.config import get_bundle_root
from .tables import check, label, number, table
from .compute_node import OPTIONAL, REQUIRED as OUTPUTS, run_env


def validate_rscript(engine, path):
    """Only an exact Linux Rscript pathname, never a shell fragment or an argument."""
    if path is None:
        return
    check(engine == "wsl" and isinstance(path, str) and len(path) <= 700
          and re.fullmatch(r"/(?:[A-Za-z0-9_.+@-]+/)*Rscript", path)
          and ".." not in path and "." not in path.split("/"),
          "Expected a WSL absolute path ending in /Rscript, without spaces or traversal "
          "/ 仅 WSL 可填写以 /Rscript 结尾的绝对路径，不能含空格或相对路径")


def check_wsl_rscript(path):
    """Check in the default distribution. A directory may pass -x, so also require -f."""
    validate_rscript("wsl", path)
    binary = shutil.which("wsl.exe")
    check(sys.platform == "win32" and binary, "WSL unavailable / WSL 不可用")
    message = "WSL Rscript missing or not executable / WSL 中未找到可执行的 Rscript"
    try:
        for flag in ("-f", "-x"):
            result = subprocess.run(
                [binary, "--exec", "/usr/bin/test", flag, path], shell=False,
                stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                timeout=15, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            check(result.returncode == 0, message)
    except (OSError, subprocess.SubprocessError) as exc:
        raise ValueError(message) from exc


class Fit(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True, allow_inf_nan=False)
    expression: str
    traits: str
    engine: Literal["native", "wsl"] = "native"
    rscript_path: str | None = Field(default=None, max_length=700, exclude=True, repr=False)
    scale: Literal["counts", "log"] = "counts"
    target: str = Field(default="", max_length=160)
    max_genes: int = Field(default=1500, ge=50, le=3500)
    min_size: int = Field(default=30, ge=5, le=200)
    merge: float = Field(default=0.25, ge=0, le=0.75)
    power: int = Field(default=0, ge=0, le=30)
    fit_cut: float = Field(default=0.8, ge=0.5, le=1)
    weight: float = Field(default=0.1, ge=0, le=1)
    hub: float = Field(default=0.8, ge=0, le=1)
    edge_policy: Literal["coverage", "strongest"] = "coverage"
    edge_limit: int = Field(default=30000, ge=1, le=50000)
    synthetic: bool = False

    @model_validator(mode="after")
    def valid_interpreter(self):
        validate_rscript(self.engine, self.rscript_path)
        return self


def engines():
    return {"native": bool(shutil.which("Rscript")), "wsl": bool(sys.platform == "win32" and shutil.which("wsl.exe"))}


def safe_id(value):
    # The R kit uses unquoted TSVs shared with ordinary spreadsheet readers.
    check(not value.startswith(("=", "+", "-", "@")) and '"' not in value, f"Unsafe identifier / 请更改标识 {value[:60]!r}")
    return label(value)


def design(text, samples, target):
    fields, rows = table(text, ("sample",), max_rows=200, max_width=33)
    check(15 <= len(samples) <= 200, "WGCNA requires 15–200 samples here / 本机拟合需 15–200 个独立样本")
    meta = {}
    for row in rows:
        r = dict(zip(fields, row))
        s = safe_id(r.pop("sample"))
        check(s not in meta, f"Repeated sample / 样本重复 {s}")
        meta[s] = r
    check(set(meta) == set(samples), "Expression and traits must match exactly / 表达与性状样本必须完全匹配")
    covars = [safe_id(k) for k in fields if k not in ("sample", "condition", "fastq_1", "fastq_2")]
    levels = Counter()
    if "condition" in fields:
        levels = Counter(safe_id(meta[s]["condition"]) for s in samples)
    encoded = list(levels) if len(levels) > 1 else []
    names = covars + encoded
    check(1 <= len(names) <= 32 and len(set(names)) == len(names) and "sample" not in names,
          "Supply 1–32 distinct traits or condition levels / 需 1–32 个不重名的性状或分组")
    values = []
    for s in samples:
        line = [number(meta[s][k], k, -1e12, 1e12) for k in covars]
        line.extend(int(meta[s]["condition"] == k) for k in encoded)
        values.append(line)
    for name, col in zip(names, zip(*values)):
        check(len(set(col)) > 1, f"Constant trait / 性状无变异 {name}")
    target = target.strip() or names[0]
    check(target in names, "Unknown target / 目标性状可选 " + ", ".join(names)[:300])
    return names, values, target, dict(levels)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(fit: Fit, root: Path):
    check(fit.max_genes >= fit.min_size * 2, "Gene cap must be ≥ twice the minimum module size / 基因上限应至少为最小模块的两倍")
    columns, rows = table(fit.expression, max_rows=150_000, max_width=201, max_cells=4_000_000)
    samples = [safe_id(s) for s in columns[1:]]
    check("gene_id" not in samples, "Sample ID gene_id is reserved")
    names, values, target, levels = design(fit.traits, samples, fit.target)
    raw = fit.scale == "counts"
    seen, totals = set(), [0] * len(samples)
    with (root / "expression.tsv").open("w", encoding="utf8", newline="") as f:
        f.write("\t".join(["gene_id", *samples]) + "\n")
        for row in rows:
            g = safe_id(row[0])
            check(g not in seen, f"Duplicate gene / 基因重复 {g}")
            seen.add(g)
            if raw:
                for k, v in enumerate(row[1:]):
                    if not (v.isascii() and v.isdigit() and len(v) <= 10 and int(v) <= 2147483647):
                        raise ValueError(f"{g} · {samples[k]} · Expected raw integer count / 需要原始非负整数计数")
                    totals[k] += int(v)
            else:
                for v in row[1:]:
                    number(v, g, -1e6, 1e6)
            f.write("\t".join(row) + "\n")
    check(not raw or all(totals), "Zero library / 存在总计数为零的样本")
    check(len(seen) >= max(50, fit.min_size * 2), "Too few genes / 拟合至少需要 50 个基因且不少于最小模块的两倍")
    with (root / "traits.tsv").open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", *names])
        writer.writerows([s, *line] for s, line in zip(samples, values))
    (root / "design.txt").write_bytes(fit.traits.encode("utf8"))
    settings = fit.model_dump(exclude={"traits", "expression", "engine", "synthetic"})
    settings["target"] = target
    (root / "settings.tsv").write_bytes(("key\tvalue\n" + "".join(f"{k}\t{v}\n" for k, v in settings.items())).encode())
    shutil.copyfile(get_bundle_root() / "phytoflow/research/fit.R", root / "fit.R")
    meta = dict(version=__version__, settings=settings, samples=len(samples), genes=len(seen), traits=names,
                groups=levels, synthetic=fit.synthetic, engine=fit.engine,
                sha256={p.name: digest(p) for p in root.iterdir() if p.name in INPUTS})
    (root / "manifest.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf8")
    (root / "README.txt").write_text(
        "PhytoFlow · local R WGCNA\nRun in this folder with Rscript --vanilla fit.R\n"
        "Requires WGCNA, dynamicTreeCut and matrixStats. Actual versions are recorded in fit/sessionInfo.txt.\n"
        "The folder includes your input data. Check permissions before sharing.\n"
        "Counts use log2(CPM + 1), keeping ≥1 CPM in ≥20% of samples. Log mode assumes pre-normalized values.\n"
        "Rank positive-variance genes before fitting. Signed Pearson adjacency, signed TOM, average linkage,\n"
        "dynamic tree cut and eigengene-based merging. Unassigned grey genes have no module membership score.\n"
        "BH is applied across module-trait tests and separately across target-trait gene tests.\n"
        "Candidate and graph thresholds are descriptive. Only positive edges meeting the specified threshold\n"
        "are exported. Coverage prioritizes the strongest edge per gene, then fills with the strongest remaining\n"
        "edges. A very small cap can truncate even reserved edges. Strongest mode ranks globally. Compare\n"
        "passing_degree with exported_degree in nodes.tsv. Do not interpret correlations as causal effects.\n",
        encoding="utf8")
    return meta


INPUTS = ("expression.tsv", "traits.tsv", "design.txt", "settings.tsv", "fit.R", "manifest.json", "README.txt")


def package(root, complete):
    stream = io.BytesIO()
    with ZipFile(stream, "w", ZIP_DEFLATED, compresslevel=3) as z:
        for name in INPUTS:
            z.write(root / name, name)
        if complete:
            checksums = {name: digest(root / name) for name in INPUTS}
            for name in OUTPUTS + OPTIONAL:
                path = root / "fit" / name
                if path.is_file():
                    z.write(path, "fit/" + name)
                    checksums["fit/" + name] = digest(path)
            z.writestr("checksums.json", json.dumps(checksums, sort_keys=True))
    return stream.getvalue()


def local_r_command(engine, root, script, rscript_path=None):
    validate_rscript(engine, rscript_path)
    check(engine in ("native", "wsl"), "Unsupported local engine")
    check(script in ("fit.R", "design.R"), "Unsupported R task")
    binary = shutil.which("Rscript" if engine == "native" else "wsl.exe")
    check(binary and (engine == "native" or sys.platform == "win32"),
          "Rscript unavailable / 未找到可用 R 环境，请检查所选计算位置和 Rscript")
    prefix = [binary]
    if engine == "wsl":
        if rscript_path is not None:
            check_wsl_rscript(rscript_path)
        prefix.extend(["--cd", str(root.resolve()), "--exec", "/usr/bin/env", "OMP_NUM_THREADS=1",
                       "OPENBLAS_NUM_THREADS=1", "MKL_NUM_THREADS=1", rscript_path or "/usr/bin/Rscript"])
    return [*prefix, "--vanilla", script]


def command(engine, root, rscript_path=None):
    return local_r_command(engine, root, "fit.R", rscript_path)


def invoke(engine, root, poll, rscript_path=None):
    env = run_env()
    path = root / "progress.txt"
    start = time.monotonic()
    with (root / "engine.log").open("wb") as log:
        proc = subprocess.Popen(command(engine, root, rscript_path), cwd=root, stdin=subprocess.DEVNULL,
                                stdout=log, stderr=subprocess.STDOUT, env=env,
                                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        with proc:
            while proc.poll() is None:
                try:
                    step = path.read_text(encoding="utf8").strip() if path.exists() else "loading"
                except OSError:
                    step = "loading"
                if poll(step) or time.monotonic() - start > 900:
                    (root / "cancel").touch()
                    proc.terminate()
                    try:
                        proc.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        proc.kill()
                    raise ValueError("Cancelled or timed out / 已取消或超过 15 分钟")
                try:
                    proc.wait(timeout=0.4)
                except subprocess.TimeoutExpired:
                    continue
    if proc.returncode or not path.exists() or path.read_text().strip() != "complete":
        detail = (root / "engine.log").read_bytes()[-720:].decode("utf-8", errors="replace").replace("\x00", "")
        raise ValueError("R / WGCNA · " + detail)


def read_results(root: Path, meta):
    out = root / "fit"
    check(all((out / k).is_file() for k in OUTPUTS), "Incomplete WGCNA output")
    def read(name):
        return (out / name).read_text(encoding="utf-8-sig")

    def data(name):
        return list(csv.DictReader(io.StringIO(read(name + ".tsv")), delimiter="\t"))
    info = data("summary")[0]
    for k in ("samples", "genes", "usable", "retained", "power", "modules", "grey", "candidates",
              "passing_edges", "exported_edges", "passing_isolates", "exported_isolates"):
        info[k] = int(info[k])
    nodes, edges = data("nodes"), data("edges")
    ids = {r["gene_id"] for r in nodes}
    check(len(ids) == len(nodes) == info["retained"] and len(edges) == info["exported_edges"]
          and info["samples"] == meta["samples"] and info["genes"] == meta["genes"], "WGCNA output size mismatch")
    check(all(e["Source"] in ids and e["Target"] in ids and 0 < float(e["Weight"]) <= 1 for e in edges),
          "Invalid TOM edge")
    check(info["passing_isolates"] <= info["exported_isolates"] <= len(nodes)
          and sum(int(r["exported_degree"]) for r in nodes) == 2 * len(edges)
          and sum(int(r["passing_degree"]) for r in nodes) == 2 * info["passing_edges"], "TOM degree mismatch")
    associations = data("associations")
    check(len(associations) == info["modules"] * len(meta["traits"]), "Incomplete trait grid")
    return dict(summary=info, meta=meta, power=data("power"), associations=associations,
                distribution=dict(Counter(r["module"] for r in nodes)),
                primary=read("nodes.tsv"), secondary=read("edges.tsv"),
                graphics=[name for name in ("sample_tree", "modules") if (out / (name + ".png")).exists()])
