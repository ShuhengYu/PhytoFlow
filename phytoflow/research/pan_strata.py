"""Group-level comparisons with declared join keys and database-specific backgrounds."""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

import numpy as np

from phytoflow.comparative.pan_inputs import parse
from phytoflow.comparative.statistics import adjust, kruskal_test, mann_whitney_test
from phytoflow.core.enrichment_counts import counts
from phytoflow.core.local_engine import run_hypergeometric_enrichment
from .tables import check

CLASSES=("core","soft","shared","private")
ROOTS={"GO:0008150","GO:0003674","GO:0005575"}


def write_rows(report,path,rows):
    report.write(path,list(rows[0]),(["NA" if x is None else x for x in r.values()] for r in rows))


def compare_features(fields,linked,classes,report):
    grouped=defaultdict(list)
    for gid,row in linked:
        grouped[gid].append(row)
    totals=Counter(classes.values())
    summary,overall,pairs=[],[],[]
    values={}
    for gid,records in grouped.items():
        values[gid]=[(median(observed) if (observed:=[r[k] for r in records if r[k] is not None]) else None)
                     for k in fields]
    report.write("features_by_group.tsv",["group_id","class",*fields],
                 ([gid,classes[gid],*["NA" if x is None else x for x in data]] for gid,data in values.items()))
    for i,field in enumerate(fields):
        by={c:[] for c in CLASSES}
        for gid,row in values.items():
            if row[i] is not None:
                by[classes[gid]].append(row[i])
        for c,x in by.items():
            quant=np.quantile(x,[0,.25,.5,.75,1]).tolist() if x else [None]*5
            summary.append(dict(feature=field,stratum=c,eligible=totals[c],observed=len(x),missing=totals[c]-len(x),
                                minimum=quant[0],q1=quant[1],median=quant[2],q3=quant[3],maximum=quant[4]))
        valid=[c for c in CLASSES if by[c]]
        y=np.array([value for c in valid for value in by[c]],dtype=float)
        test=dict(feature=field,test="Kruskal-Wallis",left=",".join(valid) or "NA",right="NA",
                  n_left=len(y),n_right=None,statistic=None,pvalue=None,method="not_estimable")
        if len(valid)>=2 and np.ptp(y)>0:
            labels=np.repeat(np.arange(len(valid)),[len(by[c]) for c in valid])
            h,p=kruskal_test(y,[labels==j for j in range(len(valid))])
            test.update(statistic=h,pvalue=p,method="exact_permutation" if len(y)<=8 else "chi_square")
        overall.append(test)
        for a,b in combinations(CLASSES,2):
            va,vb=by[a],by[b]
            pair=dict(feature=field,test="Mann-Whitney",left=a,right=b,n_left=len(va),n_right=len(vb),
                      statistic=None,pvalue=None,method="not_estimable")
            if va and vb and np.ptp(va+vb)>0:
                u,p,method=mann_whitney_test(va,vb)
                pair.update(statistic=u,pvalue=p,method=method)
            pairs.append(pair)
    for family in (overall,pairs):
        adjust(family,"pvalue","padj")
    check(any(r["observed"] for r in summary),"No measured features in eligible groups / 匹配的特征值全部缺测")
    write_rows(report,"features_summary.tsv",summary)
    write_rows(report,"feature_tests.tsv",overall+pairs)
    return dict(fields=fields,summary=summary,tests=overall+pairs,
                method="Median of available values per group and feature. Independent units are groups. "
                "Mutually exclusive core, soft, shared (variable nonprivate below threshold) and private strata. "
                "Tie-adjusted Kruskal–Wallis across observed strata and two-sided Mann–Whitney comparisons. "
                "Exact label permutations for total n≤8 and pair n≤12 respectively, otherwise asymptotic. "
                "BH across defined omnibus tests, separately across all defined pairwise tests. "
                "Sparse strata and linked groups limit inference.")


def enrichment(linked,classes,report):
    by=defaultdict(set)
    for gid,r in linked:
        db="GO" if r["ontology"].startswith("GO") else "KEGG"
        if r["term_id"] not in ROOTS:
            by[db].add((gid,r["term_id"],r["term_name"],r["ontology"]))
    check(by,"No non-root GO or KEGG terms for eligible groups / 匹配后没有可用的非根注释")
    summary,preview=[],[]
    def tables():
        with TemporaryDirectory() as td:
            for db,ann in sorted(by.items()):
                bg=sorted({r[0] for r in ann})
                path=Path(td)/(db+".tsv")
                with path.open("w",encoding="utf-8",newline="\n") as stream:
                    stream.write("gene_id\tterm_id\tterm_name\tontology\n")
                    for r in sorted(ann):
                        stream.write("\t".join(r)+"\n")
                for c in CLASSES:
                    ids=[g for g in bg if classes[g]==c]
                    info=dict(database=db,stratum=c,background=len(bg),foreground=len(ids))
                    if not ids or len(ids)==len(bg):
                        summary.append(dict(**info,status="no_contrast",enrichment_tested_terms=None,
                                            enrichment_hit_terms=None,enriched_terms_fdr05=None))
                        continue
                    all_terms=run_hypergeometric_enrichment(ids,bg,path,all_terms=True)
                    summary.append(dict(**info,status="tested" if len(all_terms) else "no_eligible_terms",
                                        **counts(all_terms,full=True)))
                    if len(all_terms):
                        hits=all_terms.loc[all_terms["count"]>0].sort_values(["padj","pvalue","term_id"]).head(20)
                        preview.extend(dict(database=db,stratum=c,**r) for r in hits.drop(columns=["genes"]).to_dict("records"))
                        for row in all_terms.itertuples(index=False,name=None):
                            yield [db,c,*row]
    columns=run_hypergeometric_enrichment([],[],None,all_terms=True).columns.tolist()
    data=tables()
    if report.archive:
        report.write("enrichment.tsv",["database","stratum",*columns],data)
    else:
        for _ in data:
            pass
    write_rows(report,"enrichment_summary.tsv",summary)
    return dict(summary=summary,hits=preview,method="Group union, exact term IDs, three GO roots removed. "
                "Each database uses its own complete detected groups with non-root annotations as background. "
                "For background ≥5,000 retain terms of size 5–1,500. One-sided hypergeometric tests. "
                "BH within each database × stratum includes all eligible zero-hit terms. No test without contrast. "
                "Preview shows up to 20 hits per comparison, independent of FDR.")


def strata(options,classes,report):
    mapping={}
    if options.mapping:
        _,rows=parse("pan_map",options.mapping)
        mapping={r["gene_id"]:r["group_id"] for r in rows}
        del rows
    used_map=False
    out={"joins":[]}
    audit=[]
    for kind,raw in (("features",options.features),("terms",options.terms)):
        if not raw:
            continue
        header,rows=parse("pan_"+kind,raw)
        key=header[0]
        mapped=bool(mapping) and key=="gene_id"
        used_map|=mapped
        linked=[]
        seen=set()
        excluded=Counter()
        for row in rows:
            iid=row[key]
            gid=mapping.get(iid) if mapped else iid
            layer=classes.get(gid)
            state=layer or ("unmapped_gene" if gid is None else "outside_selection")
            if iid not in seen:
                seen.add(iid)
                audit.append([kind,key,iid,gid or "NA",state])
                if layer not in CLASSES:
                    excluded[state]+=1
            if layer in CLASSES:
                linked.append((gid,row))
        check(linked,f"{kind} · No IDs match eligible groups / 没有匹配到可用同源群，请核对 ID 与映射")
        out["joins"].append(dict(table=kind,key=key,mapped=mapped,rows=len(rows),matched_rows=len(linked),
                                 ids=len(seen),excluded_ids=sum(excluded.values()),reasons=dict(excluded),
                                 matched_groups=len({gid for gid,_ in linked})))
        if kind=="features":
            out["features"]=compare_features(header[1:],linked,classes,report)
        else:
            out["enrichment"]=enrichment(linked,classes,report)
        del rows,linked
    check(not mapping or used_map,"Mapping requires a gene_id attachment / 基因映射需配合 gene_id 附表")
    report.write("attachment_matches.tsv",["table","input_key","input_id","group_id","status"],audit)
    return out
