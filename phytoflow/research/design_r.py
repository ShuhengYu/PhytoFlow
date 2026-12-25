"""Run a packaged, numeric-only batch contrast locally and verify the R result before display."""
from __future__ import annotations

import csv
import hashlib
import os
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np
from scipy.stats import norm, t as student

from phytoflow.config import get_bundle_root
from phytoflow.core.local_engine import _bh_adjust
from .compute_node import run_env
from .tables import check
from .wgcna import local_r_command

PACKAGES = {"deseq2": ("DESeq2",), "limma_voom": ("limma", "edgeR")}
BAD = "Inconsistent R output / R 返回的统计量或样本顺序不一致"
HEADER = ["index", "tested", "effect", "se", "stat", "p", "padj", "df"]


def _read(root, name, ceiling=128*1024):
    file = root / name
    check(file.is_file() and not file.is_symlink() and 0 < file.stat().st_size <= ceiling, BAD)
    try:
        return file.read_text("utf-8-sig")
    except UnicodeError as exc:
        raise ValueError(BAD) from exc


def _number(text):
    # Refuse diagnostic text, Python-only number syntax and non-finite literals.
    check(len(text) <= 64 and re.fullmatch(r"-?[0-9]+(?:[.][0-9]+)?(?:[eE][+-]?[0-9]+)?", text), BAD)
    return float(text)


def _invoke(root, method, engine, rscript_path=None):
    binary = local_r_command(engine, root, "design.R", rscript_path)
    env = run_env()
    env.update(TMPDIR=str(root), TEMP=str(root), TMP=str(root), R_DEFAULT_INTERNET_TIMEOUT="10")
    required = ", ".join(PACKAGES[method])
    try:
        with (root / "engine.log").open("wb") as log:
            result = subprocess.run(binary, env=env, cwd=root, stdin=subprocess.DEVNULL, stdout=log,
                                    stderr=subprocess.STDOUT, timeout=900,
                                    creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    except subprocess.TimeoutExpired as exc:
        raise ValueError("R model timed out after 15 min / R 模型运行超过 15 分钟") from exc
    except OSError as exc:
        raise ValueError("Cannot run Rscript / 无法启动 Rscript") from exc
    if (root / "missing.txt").exists():
        missing = _read(root, "missing.txt", 500).splitlines()
        check(missing and set(missing) <= set(PACKAGES[method]), BAD)
        raise ValueError("Missing or unusable R packages / 缺少或无法加载 R 包 " + ", ".join(missing))
    if result.returncode:
        with (root / "engine.log").open("rb") as log:
            log.seek(max(0, log.seek(0, os.SEEK_END) - 4096))
            detail = log.read().lower()
        if b"geometric mean" in detail or b"contains at least one zero" in detail:
            raise ValueError("DESeq2 size factors unavailable / 无法估计 DESeq2 中位数比值，请检查零计数分布")
        if b"dispersion" in detail:
            raise ValueError("DESeq2 dispersion fit failed / 离散度拟合失败，请检查重复与计数分布")
        raise ValueError(f"R fit failed ({required}). Check Rscript, packages and counts. "
                         "/ R 拟合失败，请核对计算环境、重复及计数分布。未切换至 OLS。")


def _read_fit(root, method, keep, n):
    raw = _read(root, "fit.tsv", 48*1024**2)
    data = csv.reader(raw.splitlines(), delimiter="\t", strict=True)
    check(next(data, None) == HEADER, BAD)
    values = np.full((len(keep), 6), np.nan)
    valid = np.zeros(len(keep), dtype=bool)
    for k, idx in enumerate(keep):
        row = next(data, None)
        check(row and len(row) == len(HEADER) and row[0] == str(idx+1) and row[1] in ("0","1"), BAD)
        if row[1] == "0":
            check(row[2:] == ["NA"]*6, BAD)
            continue
        valid[k] = True
        if method == "deseq2":
            check(row[-1] == "NA", BAD)
            values[k, :5] = [_number(v) for v in row[2:7]]
        else:
            values[k] = [_number(v) for v in row[2:]]
    check(next(data, None) is None, BAD)
    effect, se, stat, p, adj, df = values[valid].T
    check(np.isfinite(values[valid, :5]).all() and np.all(se > 0) and np.all((p >= 0) & (p <= 1))
          and np.all((adj >= 0) & (adj <= 1)) and np.allclose(stat, effect/se, atol=1e-10, rtol=1e-8), BAD)
    if method == "deseq2":
        dist = norm
    else:
        check(np.isfinite(df).all() and np.all(df > 0), BAD)
        dist = student(df)
    margin = dist.ppf(.975)*se
    check(np.allclose(2*dist.sf(np.abs(stat)), p, rtol=1e-7, atol=1e-300)
          and np.allclose(_bh_adjust(p), adj, rtol=1e-8, atol=1e-300), BAD)
    tested = keep[valid]
    table = np.full((n, 7), np.nan)
    table[tested] = np.column_stack((effect, se, stat, p, adj, effect-margin, effect+margin))
    check(np.isfinite(table[tested]).all(), BAD)
    return table, tested, keep[~valid]


def _metadata(root, method, engine, script, samples, report):
    receipt = _read(root, "finish.txt", 128).splitlines()
    check(len(receipt) == 3 and receipt[0] == method and receipt[2].isdecimal(), BAD)
    check(receipt[1] in ({"local","parametric","mean"} if method=="deseq2" else {"voom"}), BAD)
    versions = _read(root, "versions.tsv").splitlines()
    check(versions and versions[0] == "package\tversion" and all(re.fullmatch(
        r"[A-Za-z][A-Za-z0-9.]*\t[0-9][0-9.-]*", r) for r in versions[1:]), BAD)
    packages = dict(r.split("\t") for r in versions[1:])
    required = ("R", *PACKAGES[method])
    check(len(packages) == len(versions)-1 and set(required) <= packages.keys(), BAD)
    factors = _read(root, "factors.tsv").splitlines()
    check(len(factors) == len(samples)+1 and factors[0]=="index\tfactor", BAD)
    numbers = []
    for i, line in enumerate(factors[1:], 1):
        pair = line.split("\t")
        check(len(pair)==2 and pair[0]==str(i), BAD)
        numbers.append(_number(pair[1]))
    check(np.isfinite(numbers).all() and min(numbers)>0, BAD)
    report.write("normalization.tsv", ["sample_id","size_factor" if method=="deseq2" else "TMM_factor"],
                 zip(samples,numbers))
    return dict(engine=engine, method=method, versions={k:packages[k] for k in required}, fit=receipt[1],
                warnings=int(receipt[2]), script_sha256=hashlib.sha256(script).hexdigest())


def fit(inp, counts, status, design, samples, report):
    method = inp.method
    keep = np.flatnonzero(status == "ok")
    check(len(keep) >= 2, "R requires ≥2 retained genes / R 拟合需要至少两个通过过滤的基因")
    # Hash, execute and export the same UTF-8/LF script on Windows and Linux.
    script = (get_bundle_root() / "phytoflow/research/design.R").read_text(encoding="utf-8").encode("utf-8")
    with tempfile.TemporaryDirectory(prefix="pf-rna-") as folder:
        root = Path(folder)
        (root / "design.R").write_bytes(script)
        (root / "method.txt").write_text(method+"\n",encoding="ascii")
        # No user-provided text, identifiers, formulas or paths reach the R interpreter.
        for name, matrix in (("counts.tsv", counts), ("design.tsv", design), ("retained.txt", keep+1)):
            np.savetxt(root/name, matrix, fmt="%d", delimiter="\t")
        if inp.rscript_path is None:
            _invoke(root, method, inp.engine)
        else:
            _invoke(root, method, inp.engine, inp.rscript_path)
        meta = _metadata(root, method, inp.engine, script, samples, report)
        if inp.rscript_path is not None:
            meta["custom_wsl_rscript"] = True
        if meta["warnings"]:
            # R diagnostics can contain local paths. Export only fixed categories.
            detail = _read(root, "warnings.txt").lower()
            categories = {"convergence": "converg", "dispersion": "dispersion",
                          "variance": "variance", "weights": "weight", "replication": "replicat"}
            meta["warning_topics"] = [k for k, word in categories.items() if word in detail] or ["other"]
        table, tested, skipped = _read_fit(root, method, keep, len(counts))
        status[skipped] = "r_not_tested"
        if report.archive:
            for name in ("design.R","method.txt","counts.tsv","design.tsv","retained.txt",
                         "versions.tsv","factors.tsv","fit.tsv","finish.txt"):
                report.text_file("r/"+name, _read(root,name,48*1024**2))
            report.text_file("r/README.txt", "Run Rscript --vanilla design.R in this directory.\n"
                             "Rows follow input gene order (1-based). Columns follow ../samples.tsv.\n"
                             "Design columns follow ../model_matrix.tsv. Use matching package versions.\n"
                             "Review warning counts in ../manifest.json. A rerun writes warnings.txt if needed.\n"
                             "NA means unavailable. Untested results never enter the BH family.\n")
    return table, tested, meta
