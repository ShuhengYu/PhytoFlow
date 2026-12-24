"""Pre-ranked, signed running-sum enrichment with size-matched gene-set permutations."""
from __future__ import annotations

from collections import defaultdict
from decimal import Decimal, InvalidOperation
from typing import Literal

import numpy as np
from pydantic import BaseModel, ConfigDict, Field

from phytoflow.charts.plant_omics import RANK_TOLERANCE, rank_walk
from phytoflow.core.local_engine import _bh_adjust
from .tables import check, label, number, table


class GseaInput(BaseModel):
    model_config = ConfigDict(strict=True, extra="forbid", allow_inf_nan=False)
    ranks: str = Field(min_length=1)
    sets: str = Field(min_length=1)
    weight: Literal["abs", "equal"] = "abs"
    min_size: int = Field(default=10, ge=1, le=5000)
    max_size: int = Field(default=500, ge=1, le=5000)
    permutations: int = Field(default=1000, ge=100, le=65536)
    seed: int = Field(default=731, ge=0, le=2147483647)


def identifier(text):
    check(text.upper() not in {"NA", "N/A", "NAN", ".", "NULL"}, "Missing ID / 缺少标识符")
    return label(text)


def read_ranked(text):
    header, rows = table(text, ("gene_id", "metric"), max_rows=50000, max_width=2)
    gene, metric = header.index("gene_id"), header.index("metric")
    ranks = {}
    for row in rows:
        key = identifier(row[gene])
        check(key not in ranks, f"Duplicate ranked gene / 排序基因重复 {key}")
        value = number(row[metric], "metric", -1e12, 1e12)
        try:
            check(abs(value) >= 1e-100 or Decimal(row[metric]).is_zero(),
                  "Rescale tiny metrics / 极小指标请先统一缩放")
        except InvalidOperation as exc:
            raise ValueError("Invalid exponent / 数值指数过大") from exc
        ranks[key] = value
    check(len(ranks) >= 2 and len(set(ranks.values())) > 1,
          "At least two distinct ranking scores required / 排序至少需要两个不同的分值")
    return header, sorted(ranks.items(), key=lambda item: (-item[1], item[0]))


def read_sets(text):
    header, rows = table(text, ("set_id", "gene_id"), max_rows=300000, max_width=2)
    term, gene = header.index("set_id"), header.index("gene_id")
    groups = defaultdict(set)
    for row in rows:
        key, member = identifier(row[term]), identifier(row[gene])
        check(member not in groups[key], f"Duplicate set member / 集合内基因重复 {key} · {member}")
        groups[key].add(member)
        check(len(groups) <= 2000, "At most 2,000 gene sets / 最多 2,000 个基因集")
    return header, groups


def check_format(kind, raw):
    if kind == "gsea_ranks":
        columns, pairs = read_ranked(raw)
        return len(pairs), columns
    check(kind == "gsea_sets", "Unknown gene-set format")
    columns, groups = read_sets(raw)
    return sum(map(len, groups.values())), columns


def observed(weights, positions):
    """Match BioChart's rank_enrichment score path exactly, including the first absolute peak."""
    hit = np.zeros(len(weights), dtype=bool)
    hit[positions] = True
    _, path, peak, opposed = rank_walk(weights, hit, first_peak=True)
    score = float(path[peak])
    core = positions[positions <= peak] if score >= 0 else positions[positions > peak][::-1]
    return score, peak + 1, core, opposed


def sampled_scores(weights, indices):
    """Only the boundaries of upward steps can be extrema. Indices are sorted and zero-based."""
    size = indices.shape[1]
    hits = weights[indices]
    total = hits.sum(axis=1, keepdims=True)
    # Invalid draws have no defined weighted score. Never switch to uniform weights.
    valid = total[:, 0] > 0
    increments = hits[valid] / total[valid]
    misses = (indices[valid] - np.arange(size)) / (len(weights) - size)
    after = np.cumsum(increments, axis=1) - misses
    # Consider both sides of each hit in rank order. Use one threshold across both
    # signs and retain the actual first value even when a later peak is slightly taller.
    boundaries = np.empty((len(after), 2 * size))
    boundaries[:, ::2] = after - increments
    boundaries[:, 1::2] = after
    absolute = np.abs(boundaries)
    peaks = (absolute >= absolute.max(axis=1, keepdims=True) - RANK_TOLERANCE).argmax(axis=1)
    return boundaries[np.arange(len(after)), peaks]


def null_distribution(weights, size, count, seed):
    """Independent stream per matched size. Draw complete subsets uniformly, without replacement."""
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([seed, size])))
    batch = min(512, 65536 // size)
    chunks = []
    for start in range(0, count, batch):
        idx = np.empty((min(batch, count - start), size), dtype=np.int64)
        for row in idx:
            row[:] = rng.choice(len(weights), size, replace=False, shuffle=False)
        idx.sort(axis=1)
        chunks.append(sampled_scores(weights, idx))
    return np.concatenate(chunks)


def _exclusion(count, n, inp, total):
    if not count:
        return "no_overlap"
    if count == n:
        return "all_hits"
    if count < inp.min_size:
        return "too_small"
    if count > inp.max_size:
        return "too_large"
    if not total:
        return "zero_hit_weight"
    return ""


def analyse(inp, report):
    check(inp.min_size <= inp.max_size, "Minimum exceeds maximum / 集合大小下限高于上限")
    _, ranking = read_ranked(inp.ranks)
    _, groups = read_sets(inp.sets)
    indices = {gene: i for i, (gene, _) in enumerate(ranking)}
    scores = np.array([s for _, s in ranking], dtype=float)
    n = len(ranking)
    ties = n - len(set(scores))
    weights = np.abs(scores) if inp.weight == "abs" else np.ones(n)
    warnings = []
    if ties:
        warnings.append(["同分按基因 ID 升序排列。更换同分顺序可能改变结果。",
                         "Ties are ordered by ascending gene ID. Other tie orders can change the scores."])
    if scores.min() >= 0 or scores.max() <= 0:
        warnings.append(["指标只在零的一侧。富集方向表示排序两端，不能直接当作上下调。",
                         "One-sided scores. Interpret direction as rank position, not expression change."])
    rows, by_size = [], defaultdict(list)
    for name, members in sorted(groups.items()):
        hit = np.array(sorted(indices[m] for m in members if m in indices), dtype=int)
        size = len(hit)
        status = _exclusion(size, n, inp, weights[hit].sum())
        row = dict(set_id=name, size=size, submitted=len(members), unmatched=len(members) - size,
                   status=status or "tested", ES=None, NES=None, pvalue=None, padj=None, peak_rank=None,
                   same_sign=None, tail_count=None, null_mean_abs=None, invalid_draws=None,
                   leading_count=None, opposite_peaks=None, hit_ranks=[], leading_ranks=[])
        rows.append(row)
        if not status:
            by_size[size].append((row, hit))
    check(len(by_size) * inp.permutations <= 450000 and sum(by_size) * inp.permutations <= 64000000,
          "Permutation budget exceeded. Reduce sizes or permutations / 超出置换预算，请缩小集合范围或次数")
    if any(r["unmatched"] for r in rows):
        warnings.append(["部分成员未进入排序，集合大小按交集计算。见未匹配表。",
                         "Some members are outside the ranking. Matched size determines eligibility."])
    diagnostics = []
    for size, requests in sorted(by_size.items()):
        draws = null_distribution(weights, size, inp.permutations, inp.seed)
        positive, negative = draws[draws >= 0], -draws[draws < 0]
        invalid = inp.permutations - len(draws)
        diagnostics.append([size, len(requests), inp.permutations, invalid, len(positive), len(negative),
                            float(positive.mean()) if len(positive) else "NA",
                            float(negative.mean()) if len(negative) else "NA"])
        for row, hit in requests:
            es, peak, leading, opposed = observed(weights, hit)
            dist = positive if es >= 0 else negative
            row.update(ES=es, peak_rank=peak, leading_count=len(leading), opposite_peaks=opposed,
                       hit_ranks=(hit + 1).tolist(), leading_ranks=(leading + 1).tolist(),
                       same_sign=len(dist), invalid_draws=invalid)
            if not len(dist) or not dist.mean():
                row["status"] = "no_same_sign_null"
                continue
            mean = float(dist.mean())
            tail = int(np.count_nonzero(dist >= abs(es) - RANK_TOLERANCE))
            row.update(null_mean_abs=mean, tail_count=tail, NES=es / mean, pvalue=(tail + 1) / (len(dist) + 1))
    if any(r["opposite_peaks"] for r in rows):
        warnings.append(["出现正负绝对峰值并列。观测和置换均在 1e-12 内取首峰，方向可能与 fgsea 不同。",
                         "Opposite peaks tie. Observed and permuted scores take the first peak within 1e-12. "
                         "Direction may differ from fgsea."])
    if any(r["invalid_draws"] for r in rows):
        warnings.append(["置换中命中总权重为零的抽样未进入分母，详见置换表。",
                         "Zero-weight permutations were excluded from null denominators. See permutations.tsv."])
    tested = [r for r in rows if r["pvalue"] is not None]
    if not tested:
        warnings.append(["没有可检验集合，请核对标识符、权重和集合大小。",
                         "No testable sets. Review identifiers, weights and size limits."])
    for row, padj in zip(tested, _bh_adjust(np.array([r["pvalue"] for r in tested]))):
        row["padj"] = float(padj)
    rows.sort(key=lambda r: (r["padj"] is None, r["padj"], r["pvalue"], r["set_id"]))
    columns = [k for k in rows[0] if k not in ("leading_ranks", "hit_ranks")]
    report.write("gsea.tsv", columns, (["NA" if row[k] is None else row[k] for k in columns] for row in rows))
    report.write("ranking.tsv", ["rank", "gene_id", "metric"], ([i, g, v] for i, (g, v) in enumerate(ranking, 1)))
    report.write("leading_edge.tsv", ["set_id", "rank", "gene_id", "metric"],
                 ([r["set_id"], rank, *ranking[rank - 1]] for r in rows for rank in r["leading_ranks"]))
    report.write("unmatched.tsv", ["set_id", "gene_id"],
                 ([name, g] for name in sorted(groups) for g in sorted(groups[name]) if g not in indices))
    report.write("permutations.tsv", ["size", "sets", "draws", "invalid", "positive", "negative",
                                      "mean_positive", "mean_abs_negative"], diagnostics)
    return dict(metrics=dict(genes=n, sets=len(rows), tested=len(tested), excluded=len(rows) - len(tested),
                             tied_scores=ties, null_sizes=len(diagnostics)), rows=rows, ranking=ranking,
                warnings=warnings,
                method="Pre-ranked GSEA. Order by decreasing metric then ascending gene ID. "
                       "First absolute running-sum peak within 1e-12. For each matched size, PCG64(seed, size) samples "
                       "uniform gene subsets without replacement within a draw. No phenotype permutations. "
                       "NES = ES / mean absolute same-sign null ES. Nominal P = (1 + same-sign tail) / "
                       "(1 + same-sign draws), inclusive tolerance 1e-12. BH over tested sets only.",
                method_zh="指标降序，同分按基因 ID 升序。取累积分数绝对值首次最大处，容差 1e-12。"
                          "按匹配大小共享置换分布，PCG64(seed, size) 每次等概率无放回抽取基因，不置换表型。"
                          "NES 为 ES 除以同号置换 ES 的平均绝对值。名义 P 为同号尾数加一除以同号次数加一，"
                          "尾部含等值，容差 1e-12。仅对已检验集合做 BH 校正。")
