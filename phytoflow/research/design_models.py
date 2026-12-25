"""Explicit additive designs and descriptive time profiles on raw RNA-seq counts."""
from __future__ import annotations

from collections import Counter
from typing import Literal

import numpy as np
from pydantic import BaseModel, ConfigDict, Field, model_validator
from scipy.stats import t as student

from phytoflow.core.local_engine import _bh_adjust
from .gsea import identifier
from .wgcna import validate_rscript
from .tables import check, number, table

ZERO = 1e-10


class CountInput(BaseModel):
    model_config = ConfigDict(strict=True, extra="forbid", allow_inf_nan=False)
    counts: str = Field(min_length=1)
    design: str = Field(min_length=1)
    unit: Literal["counts"]


class DesignInput(CountInput):
    method: Literal["ols", "deseq2", "limma_voom"] = "ols"
    engine: Literal["native", "wsl"] = "native"
    rscript_path: str | None = Field(default=None, max_length=700, exclude=True, repr=False)
    control: str = Field(min_length=1, max_length=160)
    contrast: str = Field(min_length=1, max_length=160)
    formula: Literal["~ batch + condition"] = "~ batch + condition"

    @model_validator(mode="after")
    def valid_interpreter(self):
        validate_rscript(self.engine, self.rscript_path)
        check(self.method != "ols" or self.rscript_path is None, "OLS uses Python / OLS 不接受 R 路径")
        return self


class TrendInput(CountInput):
    clusters: int = Field(default=4, ge=2, le=12)
    seed: int = Field(default=731, ge=0, le=2147483647)


def read_design(text):
    header, rows = table(text, ["sample_id", "condition"], max_rows=200, max_width=4)
    check(set(header) <= {"sample_id", "condition", "batch", "time"},
          "Unknown design columns / 请只保留 sample_id、condition 和所需的 batch 或 time")
    samples = {}
    for values in rows:
        row = dict(zip(header, values))
        sample = identifier(row["sample_id"])
        check(sample != "gene_id" and sample not in samples, f"Duplicate or reserved sample / 样本重复或保留 {sample}")
        identifier(row["condition"])
        if "batch" in row:
            identifier(row["batch"])
        if "time" in row:
            row["time"] = number(row["time"], "time", -1e9, 1e9)
        samples[sample] = row
    return header, samples


def _expression(text, samples, report, *, raw=False):
    headers, rows = table(text, ["gene_id"], max_rows=150000, max_width=201, max_cells=4000000)
    check(headers[0] == "gene_id" and set(headers[1:]) == set(samples),
          "Count columns must match sample IDs exactly / 首列须为 gene_id，计数列与样本表须完全一致")
    # Canonical sample order makes results independent of sample-sheet and matrix column order.
    order = sorted(samples)
    columns = [headers.index(name) for name in order]
    genes, seen = [], set()
    mat = np.empty((min(150000, 4000000 // len(headers)), len(order)))
    for i, row in enumerate(rows):
        gene = identifier(row[0])
        check(gene not in seen, f"Duplicate gene / 基因重复 {gene}")
        seen.add(gene)
        genes.append(gene)
        mat[i, :] = [number(row[j], gene, 0, 2147483647, integer=True) for j in columns]
    mat = mat[:len(genes)]
    libraries = mat.sum(axis=0)
    check(np.all(libraries > 0), "Zero-count library / 样本总计数不能为零")
    report.write("samples.tsv", ["sample_id", "library_size", "condition", "batch", "time"],
                 ([s, int(lib), samples[s]["condition"], samples[s].get("batch", "NA"),
                   samples[s].get("time", "NA")] for s, lib in zip(order, libraries)))
    cpm = mat * 1e6 / libraries
    status = np.full(len(genes), "ok", dtype=object)
    status[np.count_nonzero(cpm >= 1, axis=1) < 2] = "low_expression"
    status[~mat.any(axis=1)] = "all_zero"
    return genes, mat if raw else np.log2(cpm + 0.5), status


def _design(inp):
    header, samples = read_design(inp.design)
    check("batch" in header and "time" not in header, "Supply batch, omit time / 加性设计须含 batch，不含 time")
    control, contrast = inp.control, inp.contrast
    ordered = [samples[s] for s in sorted(samples)]
    conditions = Counter(row["condition"] for row in ordered)
    check(control != contrast and set(conditions) == {control, contrast},
          "Choose two different labels covering all conditions / 指定两个不同且覆盖全部条件的对照和处理")
    check(min(conditions.values()) >= 2, "At least two replicates per condition / 每个条件至少两个重复")
    batches = sorted({r["batch"] for r in ordered})
    check(len(batches) >= 2, "At least two batch levels required / 至少两个批次水平")
    cells = Counter((r["batch"], r["condition"]) for r in ordered)
    repeats = [dict(batch=b, control=cells[b, control], contrast=cells[b, contrast]) for b in batches]
    design = np.array([[1, *(r["batch"] == b for b in batches[1:]), r["condition"] == contrast]
                       for r in ordered], dtype=float)
    rank = int(np.linalg.matrix_rank(design))
    check(rank == design.shape[1],
          "Rank deficient. Batch and condition are confounded / 批次与条件混杂，设计矩阵不满秩，效应不可估计")
    check(all(r["control"] + r["contrast"] >= 2 for r in repeats),
          "At least two samples per batch / 每个批次至少两个样本")
    df = len(ordered) - rank
    check(df >= 2, "Need at least two residual degrees of freedom / 残差自由度至少为 2，请增加独立重复")
    warnings = []
    if any(not r["control"] or not r["contrast"] for r in repeats):
        warnings.append(["存在空单元。条件效应仅由同时有两组的批次识别，解释须谨慎。",
                         "Empty cells. Only batches containing both conditions identify the contrast."])
    if len(set(cells.values())) > 1 or len(cells) != 2 * len(batches):
        warnings.append(["批次与条件组合不平衡，请检查重复分布及异常值。",
                         "Unbalanced batch by condition cells. Inspect replicates and outliers."])
    if min(cells.values()) == 1:
        warnings.append(["部分组合仅有一个样本。模型假定各批次条件效应相同。",
                         "Some observed cells have one sample. A common condition effect is assumed."])
    return samples, batches, repeats, design, rank, df, warnings


def _ols(y, status, design, rank, df):
    # Solve via a reduced QR. SE for the condition coefficient is sigma times
    # the norm of the final row of inv(R), without forming the normal equations.
    q, r = np.linalg.qr(design, mode="reduced")
    contrast = np.linalg.solve(r.T, np.eye(rank)[-1])
    projection = y @ q
    effect = projection @ contrast
    residuals = y - projection @ q.T
    sigma = np.sqrt(np.einsum("ij,ij->i", residuals, residuals) / df)
    status[(status == "ok") & (sigma <= ZERO)] = "zero_residual_variance"
    tested = np.flatnonzero(status == "ok")
    se = sigma[tested] * np.linalg.norm(contrast)
    statistic = effect[tested] / se
    p = 2 * student.sf(np.abs(statistic), df)
    check(np.isfinite(p).all(), "Non-finite test probabilities / 检验概率非有限值")
    adjusted = _bh_adjust(p)
    margin = student.ppf(0.975, df) * se
    estimates = np.column_stack((effect[tested], se, statistic, p, adjusted, effect[tested] - margin,
                                 effect[tested] + margin))
    table_data = np.full((len(y), 7), np.nan)
    table_data[tested] = estimates
    return table_data, tested


def analyse_design(inp, report):
    samples, batches, repeats, design, rank, df, warnings = _design(inp)
    use_r = inp.method != "ols"
    check(use_r or inp.engine == "native", "OLS uses local Python / OLS 仅使用本机 Python")
    genes, y, status = _expression(inp.counts, samples, report, raw=use_r)
    if use_r:
        from . import design_r
        table_data, tested, backend = design_r.fit(inp, y, status, design, sorted(samples), report)
        if backend["warnings"]:
            topics = {"convergence": "收敛", "dispersion": "离散度", "variance": "方差",
                      "weights": "权重", "replication": "重复数", "other": "其他"}
            names = backend["warning_topics"]
            warnings.append([f"R 拟合出现 {backend['warnings']} 条警告（{'、'.join(topics[k] for k in names)}）。"
                             "请复核模型。可在导出包的 r 目录复算并查看 warnings.txt。",
                             f"R reported {backend['warnings']} warnings ({', '.join(names)}). "
                             "Review the fit. Rerun the exported R script to inspect warnings.txt."])
        if backend["method"] == "deseq2" and backend["fit"] != "parametric":
            warnings.append(["DESeq2 实际离散度拟合方式为 " + backend["fit"],
                             "DESeq2 dispersion fit used " + backend["fit"]])
        if np.any(status == "r_not_tested"):
            warnings.append(["部分基因缺少有效检验值，已列为 NA。请复核异常点及可估计性。",
                             "Some genes lack valid tests. Check outliers and estimability."])
    else:
        table_data, tested = _ols(y, status, design, rank, df)
    statistic, adjusted = table_data[tested, 2], table_data[tested, 4]
    stat_name = {"ols":"t", "limma_voom":"moderated_t", "deseq2":"wald"}[inp.method]
    fields = ["effect", "se", stat_name, "pvalue", "padj", "ci95_low", "ci95_high"]
    columns = ["gene_id", "status", *fields]

    def row(i):
        return [genes[i], status[i], *(table_data[i].tolist() if status[i] == "ok" else ["NA"] * len(fields))]

    report.write("effects.tsv", columns, (row(i) for i in range(len(genes))))
    report.write("replicates.tsv", ["batch", "control_n", "contrast_n"],
                 ([r["batch"], r["control"], r["contrast"]] for r in repeats))
    report.write("model_matrix.tsv", ["sample_id", "intercept", *(f"batch={b}" for b in batches[1:]),
                                      f"condition={inp.contrast}"],
                 ([sample, *values] for sample, values in zip(sorted(samples), design.astype(int).tolist())))
    if not len(tested):
        warnings.append(["没有可检验的基因，请核对重复和原始计数。",
                         "No genes were testable. Review the counts and replicates."])
    preview = sorted(tested, key=lambda i: (table_data[i, 4], table_data[i, 3], genes[i]))[:100]
    # Transfer all finite signed statistics or none. A cropped ranking changes the null universe.
    ranking = [[genes[i], float(t)] for i, t in zip(tested, statistic)] if 2 <= len(tested) <= 50000 else []
    result = dict(metrics=dict(samples=len(samples), genes=len(genes), tested=len(tested), rank=rank,
                             residual_df=df, batches=len(batches), significant_bh_05=int((adjusted < .05).sum())),
                formula=inp.formula, control=inp.control, contrast=inp.contrast, batch_reference=batches[0],
                replicates=repeats, statuses=dict(Counter(status)), warnings=warnings,
                columns=columns, rows=[row(i) for i in preview], ranking=ranking,
                method="Exploratory OLS on log2(CPM + 0.5) with full input library totals. "
                       "Categorical additive batch and condition effects. Contrast minus control. "
                       "Independent samples, approximately normal residuals, equal variance within gene. "
                       "No interaction, pairing or empirical Bayes. Two-sided Student t, 95% CI and BH across "
                       "tested genes. Requires CPM >= 1 in at least 2 samples and residual SD > 1e-10.",
                method_zh="探索性普通最小二乘。用输入全表列和换算 CPM，再取 log2(CPM + 0.5)。"
                          "批次与条件均为分类变量，效应为处理减对照。假定样本独立、残差近似正态、基因内方差相等。"
                          "未拟合交互、配对或经验贝叶斯收缩。双侧 t 检验和 95% 置信区间，仅对已检验基因做 BH 校正。"
                          "要求至少两个样本 CPM ≥ 1，残差标准差大于 1e-10。")
    if use_r:
        result["r_backend"] = backend
        if inp.method == "deseq2":
            en = ("DESeq2 negative binomial GLM, median-ratio size factors on retained genes. "
                  "Unshrunken log2 fold change, two-sided Wald test and normal 95% CI. "
                  "Cook's filtering on, no automatic count replacement or independent filtering. ")
            zh = ("DESeq2 负二项模型。用保留基因的中位数比值估计大小因子。报告未收缩的 log₂ 倍数变化、"
                  "双侧 Wald 检验和正态近似 95% 置信区间。保留 Cook 距离过滤，关闭自动替换与独立过滤。")
        else:
            en = ("limma-voom weighted linear model. TMM on retained genes using full library totals. "
                  "Log2 fold change, empirical Bayes moderated t and 95% CI using posterior variance. ")
            zh = ("limma-voom 加权线性模型。保留全表文库总量，在过滤后做 TMM 归一化。"
                  "报告 log₂ 倍数变化、经验贝叶斯调节 t 检验及基于后验方差的 95% 置信区间。")
        result["method"] = en + ("Treatment minus control, additive batch adjustment. Independent samples, "
                                 "no pairing or interactions. CPM ≥ 1 in ≥ 2 samples. BH across valid tests.")
        result["method_zh"] = zh + ("处理减对照，校正批次。假定样本独立，无配对和交互项。"
                                   "至少两个样本 CPM ≥ 1，仅对有效检验做 BH 校正。")
    return result


def _distance(x, centers):
    return np.maximum(0, np.einsum("ij,ij->i", x, x)[:, None] +
                      np.einsum("ij,ij->i", centers, centers)[None, :] -
                      2 * np.einsum("ij,kj->ik", x, centers))


def _lloyd(x, k, rng):
    # k-means++ D² seeding followed by exact assignment and centroid updates.
    centers = [x[rng.integers(len(x))]]
    nearest = np.full(len(x), np.inf)
    for _ in range(k - 1):
        delta = x - centers[-1]
        nearest = np.minimum(nearest, np.einsum("ij,ij->i", delta, delta))
        nearest[nearest < 1e-18] = 0
        total = nearest.sum()
        check(total > 0, "Too few distinct profiles. Reduce k / 不同轨迹少于聚类数，请调低 k")
        centers.append(x[rng.choice(len(x), p=nearest / total)])
    centers = np.array(centers)
    previous = None
    for iteration in range(1, 101):
        distances = _distance(x, centers)
        groups = distances.argmin(axis=1)
        if np.array_equal(previous, groups):
            squared = np.sum((x - centers[groups]) ** 2, axis=1)
            return float(squared.sum()), centers, groups, np.sqrt(squared), iteration
        sizes = np.bincount(groups, minlength=k)
        if not sizes.all():
            return None
        for i, column in enumerate(x.T):
            centers[:, i] = np.bincount(groups, weights=column) / sizes
        previous = groups
    return None


def analyse_trends(inp, report):
    header, samples = read_design(inp.design)
    check("time" in header and "batch" not in header,
          "Use numeric time without a batch column / 趋势分析须有数值 time，不含 batch")
    check(len({r["condition"] for r in samples.values()}) == 1,
          "Use one condition per series / 每次仅分析一个条件的时间序列，不能混合不同处理")
    sample_times = np.array([samples[s]["time"] for s in sorted(samples)], dtype=float)
    times, repeats = np.unique(sample_times, return_counts=True)
    check(len(times) >= 3 and repeats.min() >= 2,
          "At least three times with two replicates each / 至少三个时间点，每个时间点至少两个重复")
    genes, y, status = _expression(inp.counts, samples, report)
    means = np.column_stack([y[:, sample_times == t].mean(axis=1) for t in times])
    spread = means.std(axis=1)
    status[(status == "ok") & (spread <= ZERO)] = "flat"
    selected = np.array(sorted(np.flatnonzero(status == "ok"), key=genes.__getitem__), dtype=int)
    k = inp.clusters
    check(len(selected) >= k, "Fewer eligible genes than k / 可用于聚类的基因少于 k，请检查计数或调低 k")
    check(len(selected) * len(times) * k <= 12000000,
          "Too many profiles for k / 聚类规模过大，请调低 k 或减少基因")
    x = means[selected]
    x = (x - x.mean(axis=1, keepdims=True)) / spread[selected, None]
    rng = np.random.Generator(np.random.PCG64(inp.seed))
    best = None
    converged = 0
    for _ in range(5):
        fit = _lloyd(x, k, rng)
        if fit is not None:
            converged += 1
            if best is None or fit[0] < best[0]:
                best = fit
    check(best is not None, "K-means did not converge. Reduce k / 聚类未收敛，请调低 k")
    inertia, centers, groups, distances, iterations = best
    # Stable labels follow increasing peak time, with the full centroid as tie breaker.
    order = sorted(range(k), key=lambda i: (int(centers[i].argmax()), *centers[i]))
    labels = np.argsort(order)[groups] + 1
    sizes = np.bincount(labels, minlength=k + 1)
    centroids = [dict(cluster=i, count=int(sizes[i]), values=centers[original].tolist())
                 for i, original in enumerate(order, 1)]
    warnings = []
    if 1 in sizes[1:]:
        warnings.append(["部分簇仅含一个基因，需检查离群轨迹。",
                         "Singleton clusters detected. Review possible outliers."])
    if len(set(repeats)) > 1:
        warnings.append(["各时点重复数不同，聚类时各时点权重相等。",
                         "Unequal replicate counts. Time points carry equal weight."])
    if converged < 5:
        warnings.append(["仅保留在 100 次迭代内无空簇且收敛的起点。",
                         "Only runs converging within 100 iterations without empty clusters were retained."])
    names = [repr(float(t)) for t in times]
    report.write("centers.tsv", ["cluster", "genes", *("z_at_" + t for t in names)],
                 ([c["cluster"], c["count"], *c["values"]] for c in centroids))
    lookup = {i: j for j, i in enumerate(selected)}

    def row(i):
        if i in lookup:
            j = lookup[i]
            return [genes[i], "ok", int(labels[j]), float(distances[j]), *means[i].tolist(), *x[j].tolist()]
        return [genes[i], status[i], "NA", "NA", *means[i].tolist(), *(["NA"] * len(times))]

    report.write("trajectories.tsv", ["gene_id", "status", "cluster", "distance",
                                     *("mean_at_" + t for t in names), *("z_at_" + t for t in names)],
                 (row(i) for i in range(len(genes))))
    for c in centroids:
        ids = np.flatnonzero(labels == c["cluster"])
        closest = ids[np.argsort(distances[ids], kind="stable")[:8]]
        c["representatives"] = [genes[selected[i]] for i in closest]
    return dict(metrics=dict(genes=len(genes), samples=len(samples), clustered=len(selected), clusters=k,
                             time_points=len(times), within_ss=inertia, iterations=iterations, converged=converged),
                statuses=dict(Counter(status)), condition=next(iter(samples.values()))["condition"],
                times=times.tolist(), replicates=repeats.tolist(), centers=centroids, warnings=warnings,
                method="Exploratory trajectory clustering for one condition. Mean log2(CPM + 0.5) at each numeric "
                       "time. Full input library totals. Require CPM >= 1 in at least 2 samples. Standardize "
                       "each gene across times (population SD > 1e-10). Unweighted Euclidean k-means++ with "
                       "PCG64, best of 5 starts, up to 100 Lloyd steps each. Labels ordered by peak time. "
                       "No interval weighting, covariate adjustment, paired analysis or significance tests.",
                method_zh="单条件探索性轨迹聚类。用输入全表列和换算 CPM，要求至少两个样本 CPM ≥ 1。"
                          "按时间升序计算各时点重复的平均 log2(CPM + 0.5)，每个基因按总体标准差标准化，"
                          "标准差不超过 1e-10 的轨迹排除。等权欧氏距离 k-means++，用 PCG64 取 5 个起点中的最优解，"
                          "每次最多 100 步，按峰值时间编号。不按时间间隔加权，不调整协变量，不做配对或显著性检验。")
