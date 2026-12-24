"""Rank tests on independent accessions and diversity on a fixed callable mask."""
from __future__ import annotations

from collections import Counter
from itertools import combinations
import math
from statistics import median

import numpy as np

from .sequences import table
from .statistics import adjust, kruskal_test, mann_whitney_test
from .tools import need


def export(folder, name, rows, header):
    fields=header.split()
    def encoded():
        for r in rows:
            need(r.keys()==set(fields), "Internal table schema mismatch: "+name)
            yield {k:("NA" if v is None else v) for k,v in r.items()}
    table(folder/(name+".tsv"),encoded(),fields)


def diversity(msa):
    """Mean pairwise mismatches per shared base and Tajima's D, never per pairwise mask."""
    n=len(msa)
    need(n>=2 and len({len(s) for s in msa})==1 and msa[0],"Need two aligned coding sequences / 至少两条等长比对序列")
    pairs=n*(n-1)//2
    sites=seg=diff=multi=0
    for column in zip(*msa):
        c=Counter(column)
        if not c.keys()<={"A","C","G","T"}:
            continue
        sites+=1
        if len(c)>1:
            seg+=1
            multi+=int(len(c)>2)
            diff+=pairs-sum(v*(v-1)//2 for v in c.values())
    a1=sum(1/i for i in range(1,n))
    a2=sum(1/i**2 for i in range(1,n))
    b1=(n+1)/(3*(n-1))
    b2=2*(n*n+n+3)/(9*n*(n-1))
    e1=(b1-1/a1)/a1
    e2=(b2-(n+2)/(a1*n)+a2/(a1*a1))/(a1*a1+a2)
    variance=e1*seg+e2*seg*(seg-1)
    delta=diff/pairs
    status=("no_callable_sites" if not sites else "too_few_samples" if n<4 else
            "monomorphic" if not seg else "undefined_variance" if variance<=0 else "defined")
    return dict(n=n,alignment_bp=len(msa[0]),callable_bp=sites,excluded_bp=len(msa[0])-sites,
                segregating_sites=seg if sites else None,multiallelic_sites=multi if sites else None,
                mean_pairwise_differences=delta if sites else None,pi=delta/sites if sites else None,
                theta_w=seg/a1/sites if sites else None,
                tajima_d=(delta-seg/a1)/math.sqrt(variance) if status=="defined" else None,tajima_status=status)


def compare(left,right,min_n):
    """Two-sided Mann–Whitney using all tied ranks for exact small-sample permutations."""
    a,b=len(left),len(right)
    status="tested"
    u=p=method=None
    if min(a,b)<min_n:
        status="insufficient"
    elif len(set(left+right))==1:
        status="constant"
    else:
        u,p,method=mann_whitney_test(np.asarray(left,float),np.asarray(right,float))
    return dict(n_left=a,n_right=b,median_left=median(left) if a else None,
                median_right=median(right) if b else None,status=status,U=u,p=p,method=method)


def test_traits(locus,assign,traits):
    """Keep every observed group. Singleton haplotypes stop the omnibus test."""
    grouped={}
    for r in traits:
        trait=r["trait"]
        code=r["code"]
        value=float(r["value"]) if r["value"]!="NA" else None
        item=grouped.setdefault(trait,dict(unit=r["unit"],source=r["source"],values={}))
        item["values"][code]=value
    calls=[];tests=[];pairs=[]
    for trait,item in sorted(grouped.items()):
        base=dict(locus_id=locus,trait=trait,unit=item["unit"],source=item["source"])
        groups={h:[] for h in sorted(set(assign.values())-{None})}
        for code,h in assign.items():
            v=item["values"].get(code)
            usable=h is not None and v is not None
            calls.append(dict(**base,code=code,haplotype=h,value=v,status="included" if usable else
                             "no_haplotype" if h is None else "no_measurement"))
            if usable:
                groups[h].append(v)
        y=np.array([x for vals in groups.values() for x in vals],dtype=float)
        n=len(y)
        hstat=p=method=None
        state="tested"
        if len(groups)<2 or any(len(v)<2 for v in groups.values()):
            state="insufficient"
        elif np.ptp(y)==0:
            state="constant"
        else:
            labels=np.repeat(np.arange(len(groups)),[len(v) for v in groups.values()])
            hstat,p=kruskal_test(y,[labels==i for i in range(len(groups))])
            method="exact_permutation" if n<=8 else "chi_square"
        tests.append(dict(**base,n=n,excluded=len(assign)-n,groups=len(groups),status=state,
                          H=hstat,p=p,method=method))
        for a,b in combinations(groups,2):
            pairs.append(dict(**base,left=a,right=b,**compare(groups[a],groups[b],2)))
    return calls,tests,pairs


def save_traits(folder,calls,tests,pairs):
    for rows in (tests,pairs):
        adjust(rows,"p","q")
    prefix="locus_id trait unit source "
    export(folder,"hap_phenotypes",calls,prefix+"code haplotype value status")
    export(folder,"hap_kw",tests,prefix+"n excluded groups status H p method q")
    export(folder,"hap_mw",pairs,prefix+"left right n_left n_right median_left median_right status U p method q")
