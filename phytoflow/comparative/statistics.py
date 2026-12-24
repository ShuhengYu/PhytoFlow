"""Dose-expression associations within a single locus, subgenome, generation, condition and unit."""
from __future__ import annotations

from collections import defaultdict
from functools import lru_cache
from itertools import combinations, permutations
import math

import numpy as np
from scipy import stats


def adjust(records, field, target):
    """Benjamini–Hochberg for one prespecified family of defined tests only."""
    order = sorted((idx for idx, row in enumerate(records) if row.get(field) is not None),
                   key=lambda i: records[i][field])
    for row in records:
        row[target] = None
    running = 1.0
    for i in range(len(order), 0, -1):
        row = records[order[i-1]]
        running = min(running, row[field]*len(order)/i)
        row[target] = running


@lru_cache(maxsize=8)
def _permutations(n):
    return np.asarray(list(permutations(range(n))), dtype=np.int16)


def extreme(sample, original):
    return float(np.count_nonzero(sample >= original - 1e-10*max(abs(original), 1e-12))/sample.size)


def corr(x, y, method):
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return None, None
    if len(x) > 8:
        r, p = (stats.pearsonr if method == "pearson" else stats.spearmanr)(x,y)
        return float(r), float(p)
    if method == "spearman":
        x, y = stats.rankdata(x), stats.rankdata(y)
    dx, dy = x-x.mean(), y-y.mean()
    denom = np.linalg.norm(dx)*np.linalg.norm(dy)
    observed = float(np.dot(dx,dy)/denom)
    dist = np.sum(dx*dy[_permutations(len(dx))], axis=1)/denom
    return max(-1.,min(1.,observed)), extreme(abs(dist),abs(observed))


def grouped(x, y, keys):
    labels = np.minimum(x, 3)
    observed = sorted(set(labels.tolist()))
    groups = [labels == g for g in observed]
    stats_by_group = {("3+" if g == 3 else str(int(g))):dict(n=int(w.sum()), median=float(np.median(y[w])))
                      for g,w in zip(observed,groups)}
    result = dict(groups=stats_by_group, kruskal=None, kruskal_p=None)
    pairwise = []
    if len(groups)<2 or np.ptp(y)==0:
        return result, pairwise
    h,p=kruskal_test(y,groups)
    result.update(kruskal=h,kruskal_p=p)
    for a,b in combinations(observed,2):
        va,vb=y[labels==a],y[labels==b]
        u,p,method=mann_whitney_test(va,vb)
        pairwise.append(dict(**keys, low="3+" if a==3 else str(int(a)), high="3+" if b==3 else str(int(b)),
                             n_low=len(va),n_high=len(vb),U=u,mann_whitney_p=p,method=method))
    return result,pairwise


def kruskal_test(y,groups):
    # Rank ties are carried through every enumeration. The variance correction is permutation-invariant.
    n = len(y)
    h, p = stats.kruskal(*(y[w] for w in groups))
    if n <= 8:
        ranks = stats.rankdata(y)
        samples = ranks[_permutations(n)]
        def statistic(matrix):
            return sum(w.sum() * (matrix[:,w].mean(axis=1)-(n+1)/2)**2 for w in groups)
        p = extreme(statistic(samples), float(statistic(ranks[None,:])[0]))
    return float(h),float(p)


def mann_whitney_test(va,vb):
    na,nb=len(va),len(vb)
    u,p=stats.mannwhitneyu(va,vb,alternative="two-sided",method="asymptotic")
    method="normal_approximation"
    if na+nb<=12:
        rank=stats.rankdata(np.r_[va,vb])
        null=np.array([rank[list(idx)].sum()-na*(na+1)/2 for idx in combinations(range(na+nb),na)])
        p=extreme(abs(null-na*nb/2),abs(u-na*nb/2))
        method="exact_permutation"
    return float(u),float(p),method


def scaling(x,y):
    """Compare two one-parameter curves on positive doses. A smaller residual is not a mechanism test."""
    keep=x>0
    x,y=x[keep], y[keep]
    result=dict(positive_n=len(x), per_copy=None, rmse_additive=None, rmse_constant=None,
                scaling="insufficient_positive_doses")
    if len(x)<3 or np.ptp(x)==0 or not np.any(y>0):
        return result
    beta=float(np.dot(x,y)/np.dot(x,x))
    prop=float(np.mean((y-beta*x)**2)**0.5)
    flat=float(np.mean((y-y.mean())**2)**0.5)
    label=("similar" if math.isclose(prop,flat,rel_tol=1e-8,abs_tol=1e-12) else
           "closer_to_additive" if prop<flat else "closer_to_compensation")
    return dict(result,per_copy=beta,rmse_additive=prop,rmse_constant=flat,scaling=label)


STRATUM = ("locus_id", "subgenome", "generation", "tissue", "condition", "unit")


def associations(observations):
    groups = defaultdict(list)
    for row in observations:
        if row["expression"] is not None and row["copy_number"] is not None:
            groups[tuple(row[k] for k in STRATUM)].append(row)
    estimates, pairs = [], []
    for key, points in sorted(groups.items()):
        tags = dict(zip(STRATUM,key))
        lines = defaultdict(list)
        for r in points:
            lines[r.get("line") or r["accession"]].append(r)
        # Replicates at the same dose are averaged. Discordant dose or multiple genes in one
        # accession require an explicit aggregation rule from the user.
        usable = [rs for rs in lines.values() if len({(r["gene_id"],r["copy_number"]) for r in rs})==1]
        x=np.asarray([rs[0]["copy_number"] for rs in usable], dtype=float)
        y=np.asarray([np.mean([r["expression"] for r in rs]) for rs in usable], dtype=float)
        spearman, sp = corr(x,y,"spearman")
        pearson, pp = corr(x,y,"pearson")
        group, mw = grouped(x,y,tags)
        estimates.append(dict(**tags,n=len(x), observed_rows=len(points), excluded_lines=len(lines)-len(usable),
                              spearman=spearman,spearman_p=sp,pearson=pearson,pearson_p=pp,
                              inference="exact_permutation" if len(x)<=8 else "parametric_or_asymptotic",
                              **group,**scaling(x,y)))
        pairs.extend(mw)
    for k in ("spearman","pearson","kruskal"):
        adjust(estimates,k+"_p",k+"_q")
    adjust(pairs,"mann_whitney_p","mann_whitney_q")
    return estimates,pairs
