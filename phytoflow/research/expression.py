"""Shared-control screening and explicit import of external WGCNA results."""
import re
import warnings
from collections import Counter

import numpy as np
import pandas as pd

from phytoflow.core.local_engine import _bh_adjust, run_differential_expression_python
from phytoflow.core.worker_contract import validate_samples

from .tables import check, label, number, records, result, table


def comparisons(inp, report, contrast=None):
    samples = {}
    design, rows = table(inp.secondary, ["condition"], max_rows=200)
    sample_columns = [k for k in ("sample_id", "sample") if k in design]
    check(len(sample_columns)==1, "Expected sample_id and condition / 设计表需要 sample_id 与 condition")
    for values in rows:
        r = dict(zip(design, values))
        s = label(r[sample_columns[0]])
        check(s not in samples, f"Duplicate sample / 重复样本 {s}")
        samples[s] = label(r["condition"])
    sizes = Counter(samples.values())
    ctrl = inp.control.strip()
    check(ctrl in sizes and 2 <= len(sizes) <= 13, "Choose a control among 2–13 groups / 需 2–13 组且包含所选对照")
    fields, data = table(inp.primary, max_width=201, max_rows=150_000, max_cells=4_000_000)
    check(set(fields[1:]) == set(samples) and "gene_id" not in samples,
          "Sample columns must match the design exactly / 计数列与分组表样本必须完全一致")
    groups = [g for g in sizes if g != ctrl]
    ids, seen, matrix = [], set(), []
    for row in data:
        gene = label(row[0])
        check(gene not in seen, f"Duplicate gene / 基因重复 {gene}")
        seen.add(gene)
        ids.append(gene)
        matrix.append([number(x, gene, 0, 2147483647, integer=True) for x in row[1:]])
        check(len(ids) * len(groups) <= 500_000, "Maximum 500,000 gene–contrast pairs / 请缩小比较规模")
    counts = pd.DataFrame(matrix, columns=fields[1:])
    check((counts.sum() > 0).all(), "Zero-count library / 存在总数为零的样本")
    counts.insert(0, "gene_id", ids)
    fits = []
    for group in groups:
        mapping = {s: g for s, g in samples.items() if g == ctrl or g == group}
        validate_samples(list(mapping), mapping.values(), ctrl, group)
        # Fit each pair on the exact two-group input accepted by M1. All-zero
        # rows stay in the report, with no invented p-values.
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="Mean of empty slice", category=RuntimeWarning)
            fit = run_differential_expression_python(counts[["gene_id", *mapping]], mapping, ctrl, group)
        fit.insert(1, "control", ctrl)
        fit.insert(2, "condition", group)
        fits.append(fit)
    out = pd.concat(fits, ignore_index=True).rename(columns={"padj": "padj_pair"})
    tested = out["pvalue"].notna()
    out["padj_global"] = np.nan
    if tested.any():
        out.loc[tested, "padj_global"] = _bh_adjust(out.loc[tested, "pvalue"].to_numpy())
    out["pass_global"] = (out["padj_global"] < inp.alpha) & (out["log2FoldChange"].abs() >= inp.effect)
    if contrast is not None:
        check(contrast in groups, "Unknown contrast / 指定比较不存在")
        # Global correction is applied before subsetting. Retain untested IDs, including all-zero genes.
        selected = out.loc[out["condition"] == contrast, ["gene_id", "log2FoldChange", "padj_global", "de_status"]]
        return selected.rename(columns={"padj_global": "padj"})
    lines = []
    for group, sub in out.groupby("condition", sort=False):
        passed = sub.loc[sub["pass_global"], "log2FoldChange"]
        lines.append([group, ctrl, sizes[group], sizes[ctrl], int(sub["pvalue"].count()),
                      int((passed > 0).sum()), int((passed < 0).sum()), int(sub["pvalue"].isna().sum())])
    keys = ["condition", "control", "n_test", "n_ctrl", "tested", "up", "down", "untested"]
    report.write("comparisons.tsv", keys, lines)
    if report.archive:
        report.write("effects.tsv", list(out.columns), out.astype(object).where(out.notna(), None).itertuples(index=False, name=None))
    top = out.loc[tested].sort_values(["padj_global", "pvalue"], kind="stable")["gene_id"].drop_duplicates().head(16)
    sub = out.loc[out.gene_id.isin(top)].set_index(["gene_id", "condition"])
    heat = [[gene, [round(float(sub.at[(gene, g), "log2FoldChange"]), 4) for g in groups],
             [bool(sub.at[(gene, g), "pass_global"]) for g in groups]] for gene in top]
    return result({"samples": len(samples), "genes": len(ids), "comparisons": len(groups),
                   "tested_pairs": int(tested.sum())}, keys, lines, {"heat": heat, "groups": groups, "lines": lines},
                  "Independent M1 Python moderated t fits on integer gene counts, each treatment vs shared control. "
                  "Pair-specific normalization. BH within contrast and across all tested gene–contrast pairs. "
                  "Summary uses global BH < alpha and absolute log2FC >= effect. No batch, pairing or time model.",
                  selection=dict(design=dict(sizes), reference=inp.source, control=ctrl, alpha=inp.alpha, effect=inp.effect))


def network(inp, report):
    sizes = [number(x, "n", 1, 100000, integer=True) for x in re.split(r"[\s,，]+", inp.groups.strip())] if inp.groups.strip() else []
    modules, nodes, pairs, edges = Counter(), {}, set(), []
    for r in records(inp.primary, ["gene_id", "module", "GS", "MM"], max_rows=50_000):
        gene, module = label(r["gene_id"]), label(r["module"])
        check(gene not in nodes, f"Duplicate gene / 基因重复 {gene}")
        gs, mm = [number(r[k], k, -1, 1) if r[k] not in ("", "NA", ".") else None for k in ("GS", "MM")]
        lfc = number(r["log2FC"], "log2FC", -10**6, 10**6) if r.get("log2FC", "") not in ("", "NA", ".") else None
        family = label(r["family"]) if r.get("family") else ""
        hub = (module.lower() not in ("grey", "gray", "0", "unassigned")
               and gs is not None and mm is not None and min(abs(mm), abs(gs)) > inp.hub)
        nodes[gene] = [gene, gene, module, gs, mm, lfc, family, int(hub)]
        modules[module] += 1
    target = inp.module.strip()
    check(not target or target in modules, f"Unknown module / 未知模块 {target}")
    chosen = {k: v for k, v in nodes.items() if not target or v[2] == target}
    degree = Counter()
    for r in records(inp.secondary, ["Source", "Target", "Weight"], max_rows=200_000, allow_empty=True):
        a, b = sorted([r["Source"], r["Target"]])
        check(a in nodes and b in nodes and a != b and (a, b) not in pairs,
              f"Unknown endpoint, loop or duplicate / 端点未知、自环或重复 {a} · {b}")
        pairs.add((a, b))
        w = number(r["Weight"], "TOM", 0, 1)
        if a in chosen and b in chosen and w >= inp.weight and w > 0:
            edges.append([a, b, w, "Undirected"])
            degree.update([a, b])
    if inp.fit_origin is not None:
        check(len(pairs) == inp.fit_origin.exported <= inp.fit_origin.passing, "Incorrect retained TOM edge count")
        check(inp.weight >= inp.fit_origin.min_weight, "Cannot lower TOM below the fitted export limit / 降低门槛需要重新导出边")
    keys = ["Id", "Label", "Module", "GS", "MM", "log2FC", "Family", "Candidate", "Degree"]
    rows = [v + [degree[g]] for g, v in chosen.items()]
    rows.sort(key=lambda x: (-x[7], -x[8], x[0]))
    report.write("nodes.csv", keys, rows, ",")
    report.write("edges.csv", ["Source", "Target", "Weight", "Type"], edges, ",")
    hubs = sum(r[7] for r in rows)
    # The visible graph and weight ranking are independent projections of
    # the same filtered export. Neither truncates the Gephi tables or degrees.
    shortlist = rows[:44]
    ids = {r[0] for r in shortlist}
    links = sorted((e for e in edges if e[0] in ids and e[1] in ids), key=lambda e: -e[2])[:180]
    return result({"nodes": len(rows), "edges": len(edges), "candidates": hubs, "isolates": len(rows) - len(degree)},
                  keys, rows, {"nodes": shortlist, "edges": links, "sizes": sizes,
                               "strongest": sorted(edges, key=lambda e: -e[2])[:200],
                               "exploratory": not sizes or sum(sizes) < 15 or min(sizes) < 8},
                  "WGCNA node and edge tables.  Candidate requires both |GS| and |MM| strictly above threshold, "
                  "excluding grey/unassigned. Degree includes all retained positive undirected edges. Isolates kept. "
                  "Sample-size warnings are project heuristics, not significance tests.",
                  selection=dict(groups=sizes, module=target, min_TOM=inp.weight, hub=inp.hub))
