"""Numerical review of fitted WGCNA traits and optional vector tree coordinates.

This module neither fits a network nor changes the archived fit. Reassessment
uses fixed R modules, all retained genes and the original library denominators.
"""
from __future__ import annotations

import csv
import io
import math
import re
from zipfile import ZipFile

from .tables import check

BAD = "Inconsistent tree or sample coordinates / 树形或样本坐标不一致"
MISMATCH = "Recomputed correlations disagree with this fit / 相关性复核未通过，请核对原始计算包"


def _rows(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE, strict=True))


def _tree(rows, labels, order):
    count = len(labels)
    check(count >= 2 and len(rows) == count - 1 and sorted(order) == list(range(1, count+1)), BAD)
    # Each child must represent a disjoint, contiguous span of the final leaf
    # order. Consuming a child once also disallows cycles and repeated leaves.
    remaining = {-(i+1): (pos, pos) for i, pos in enumerate(order)}
    edges, previous = [], 0.
    for index, row in enumerate(rows, 1):
        left, right = int(row["left"]), int(row["right"])
        height = float(row["height"])
        check(left != right and left in remaining and right in remaining and
              math.isfinite(height) and previous-1e-10 <= height <= 1e13 and height >= 0, BAD)
        a, b = remaining.pop(left), remaining.pop(right)
        check(a[1]+1 == b[0], BAD)
        remaining[index] = (a[0], b[1])
        edges.append([left, right, height])
        previous = height
    check(remaining == {count-1: (1, count)}, BAD)
    return {"leaves": labels, "order": order, "merges": edges}


def coordinates(root, meta):
    """Plain numbers and labels only. Never render markup from a submitted file."""
    out = root / "fit"
    eigen, traits = _rows(out / "eigengenes.tsv"), _rows(root / "traits.tsv")
    samples = [r["sample"] for r in traits]
    check(len(samples) == meta["samples"] and [r["sample"] for r in eigen] == samples, BAD)
    scores = {"samples": samples,
              "traits": {k: [float(r[k]) for r in traits] for k in meta["traits"]},
              "modules": {k[2:]: [float(r[k]) for r in eigen] for k in eigen[0] if k.startswith("ME")}}
    result = dict(scores=scores, trees={})
    path = out / "trees.tsv"
    if not path.exists():
        return result
    genes = _rows(out / "membership.tsv")
    groups = {"samples": [], "genes": []}
    with path.open(encoding="utf8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE, strict=True)
        check(reader.fieldnames == ["tree", "left", "right", "height"], BAD)
        for i, r in enumerate(reader):
            check(i < len(samples) + len(genes) - 2 and r["tree"] in groups and None not in r, BAD)
            groups[r["tree"]].append(r)
    a = _tree(groups["samples"], samples, [int(r["order"]) for r in _rows(out / "samples.tsv")])
    b = _tree(groups["genes"], [r["gene_id"] for r in genes], [int(r["order"]) for r in genes])
    for field in ("initial", "module"):
        b[field] = [r[field] for r in genes]
        check(all(re.fullmatch(r"[a-zA-Z][a-zA-Z0-9]{0,50}", v) for v in b[field]), BAD)
    result["trees"] = {"samples": a, "genes": b}
    return result


def _math():
    import numpy as np
    from scipy.special import stdtr
    from scipy.stats import false_discovery_control

    def unit(rows):
        centered = rows - rows.mean(axis=1, keepdims=True)
        norm = np.linalg.norm(centered, axis=1, keepdims=True)
        check(np.isfinite(norm).all() and (norm > 0).all(), MISMATCH)
        return centered / norm

    def stats(r, n):
        r = np.clip(r, -1., 1.)
        with np.errstate(divide="ignore"):
            t = np.abs(r) * np.sqrt((n-2)/(1. - r*r))
        p = np.clip(2 * stdtr(n-2, -t), 0., 1.)
        return p, false_discovery_control(p, method="bh")
    return np, unit, stats


def _expressions(archive, nodes, meta, np):
    pos = {r["gene_id"]: i for i, r in enumerate(nodes)}
    x = np.empty((len(pos), meta["samples"]), dtype=np.float64)
    raw = meta["settings"]["scale"] == "counts"
    total = np.zeros(meta["samples"], dtype=np.float64)
    with ZipFile(io.BytesIO(archive)) as src, src.open("expression.tsv") as fp:
        next(fp)
        for line in fp:
            k, _, values = line.decode("utf8").partition("\t")
            i = pos.pop(k, None)
            if not raw and i is None:
                continue
            # Already validated, tab-only numeric data written by wgcna.prepare().
            row = np.fromstring(values.strip(), sep="\t", dtype=np.float64)
            check(row.size == total.size and np.isfinite(row).all(), MISMATCH)
            if raw:
                total += row
            if i is not None:
                x[i] = row
    check(not pos, MISMATCH)
    if raw:
        check((total > 0).all(), MISMATCH)
        return np.log2(1. + x/(total / 1.e6)), x, total
    return x, None, None


def review(archive, fit, trait, *, matrix=None):
    """Audit all stored associations, MM, fitted GS and adjust a chosen trait separately."""
    m, scores = fit["meta"], fit["scores"]
    names = m["traits"]
    target = m["settings"]["target"]
    check(isinstance(trait, str) and trait in names, "Unknown trait / 未找到指定性状")
    np, unit, statistics = _math()
    nodes = list(csv.DictReader(io.StringIO(fit["primary"]), delimiter="\t", quoting=csv.QUOTE_NONE))
    if matrix is None:
        matrix, _, _ = _expressions(archive, nodes, m, np)
    x = unit(matrix)
    traits = unit(np.array([scores["traits"][k] for k in names]))
    labels = list(scores["modules"])
    eigen = unit(np.array([scores["modules"][k] for k in labels]))
    position = {k: i for i, k in enumerate(labels)}
    n = m["samples"]
    deltas = {}

    def audit(key, observed, expected):
        difference = np.abs(observed - np.asarray(expected, dtype=float))
        check(np.isfinite(difference).all(), MISMATCH)
        deltas[key] = float(difference.max(initial=0.))

    source = fit["associations"]
    rs = np.clip(eigen @ traits.T, -1., 1.)
    assoc = np.array([rs[position[r["module"]], names.index(r["trait"])] for r in source])
    p, q = statistics(assoc, n)
    for key, value in (("r", assoc), ("pvalue", p), ("padj", q)):
        audit("module_" + key, value, [r[key] for r in source])

    module = np.array([position.get(r["module"], -1) for r in nodes])
    assigned = module >= 0
    mm = np.sum(x[assigned] * eigen[module[assigned]], axis=1)
    audit("MM", mm, [r["MM"] for r in nodes if r["module"] != "grey"])
    original = np.clip(x @ traits[names.index(target)], -1., 1.)
    p, q = statistics(original, n)
    for key, value in (("GS", original), ("GS_pvalue", p), ("GS_padj", q)):
        audit(key, value, [r[key] for r in nodes])
    check(max(deltas.values()) <= 1e-6, MISMATCH)

    # Original ZIP always reflects the fitted target. Only the derived table
    # and its downstream network workspace receive these exploratory columns.
    if trait != target:
        gs = np.clip(x @ traits[names.index(trait)], -1., 1.)
        p, q = statistics(gs, n)
        for i, r in enumerate(nodes):
            r.update(GS=format(gs[i], ".16g"), GS_pvalue=format(p[i], ".16g"), GS_padj=format(q[i], ".16g"))
            selected = assigned[i] and min(abs(gs[i]), abs(float(r["MM"]))) > m["settings"]["hub"]
            r["candidate"] = "1" if selected else "0"
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(nodes[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(nodes)
    return dict(trait=trait, original=target, primary=buf.getvalue(),
                candidates=sum(int(r["candidate"]) for r in nodes), n=n, genes=len(nodes),
                max_absolute_error=deltas, tolerance=1e-6)


class GeneProfiles:
    """One validated fit in memory. No re-fit and no inference of omitted TOM edges."""

    def __init__(self, archive, fit):
        import numpy as np

        self.archive, self.fit = archive, fit
        nodes = self._records(fit["primary"])
        self.positions = {r["gene_id"]: i for i, r in enumerate(nodes)}
        self.x, self.counts, self.total = _expressions(archive, nodes, fit["meta"], np)
        self.trait = None
        self.scored = {}
        scores, levels = fit["scores"], list(fit["meta"]["groups"])
        self.conditions = []
        if len(levels) == 1:
            self.conditions = levels * fit["meta"]["samples"]
        elif levels:
            for i in range(fit["meta"]["samples"]):
                values = [name for name in levels if scores["traits"][name][i] == 1]
                check(len(values) == 1, BAD)
                self.conditions.append(values[0])

    @staticmethod
    def _records(data):
        return list(csv.DictReader(io.StringIO(data), delimiter="\t", quoting=csv.QUOTE_NONE))

    def inspect(self, gene, trait):
        check(isinstance(gene, str) and gene in self.positions,
              "Gene not in this network / 该基因不在当前拟合网络中")
        check(isinstance(trait, str) and trait in self.fit["meta"]["traits"],
              "Unknown trait / 未找到指定性状")
        if self.trait != trait:
            reviewed = review(self.archive, self.fit, trait, matrix=self.x)
            self.scored = {r["gene_id"]: r for r in self._records(reviewed["primary"])}
            self.trait = trait

        row = self.scored[gene]
        # Rank only incident edges *present in the exported graph*. The number
        # of passing edges can be larger even when the coverage policy was used.
        links = []
        for edge in csv.DictReader(io.StringIO(self.fit["secondary"]), delimiter="\t", quoting=csv.QUOTE_NONE):
            a, b = edge["Source"], edge["Target"]
            if gene == a or gene == b:
                links.append((float(edge["Weight"]), b if gene == a else a))
        check(len(links) == int(row["exported_degree"]), BAD)
        links.sort(key=lambda x: (-x[0], x[1]))

        def series(name, weight=None):
            data = self.scored[name]
            return dict(gene=name, module=data["module"], weight=weight, GS=float(data["GS"]),
                        expression=self.x[self.positions[name]].tolist())

        idx = self.positions[gene]
        cfg = self.fit["meta"]["settings"]
        return dict(**series(gene), scale=cfg["scale"], fitted_trait=cfg["target"], trait=trait,
                    p=float(row["GS_pvalue"]), bh=float(row["GS_padj"]),
                    MM=None if row["module"] == "grey" else float(row["MM"]),
                    candidate=bool(int(row["candidate"])), conditions=self.conditions,
                    samples=self.fit["scores"]["samples"], values=self.fit["scores"]["traits"][trait],
                    counts=self.counts[idx].astype("int64").tolist() if self.counts is not None else None,
                    libraries=self.total.astype("int64").tolist() if self.total is not None else None,
                    passing=int(row["passing_degree"]), exported=len(links),
                    neighbors=[series(name, w) for w, name in links[:10]])
