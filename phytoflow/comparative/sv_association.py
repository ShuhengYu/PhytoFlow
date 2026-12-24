"""Join only explicitly observed genotypes to expression at the same accession and gene."""
from __future__ import annotations

from collections import defaultdict, Counter
from statistics import fmean

from .statistics import adjust
from .sv_io import genotypes
from .tools import need
from .variant_inputs import load, measured, call
from .variation_stats import compare, export

STRATUM=("tissue","condition","unit","source")


class Expression:
    def __init__(self,base,genes,settings):
        self.settings=settings
        self.external=defaultdict(dict)
        self.by_gene=defaultdict(lambda:defaultdict(lambda:defaultdict(list)))
        self.samples=set()
        self.tests=[];self.observations=[]
        self.reasons=Counter()
        self.external_ids=set()
        self.external_accessions=set()
        self.genotyped=set()
        self.joined=set()
        self.n=0
        if (base/"genotypes.tsv").exists():
            need(not settings["sv_min_dp"] and not settings["sv_min_gq"],
                 "Depth and quality thresholds require VCF sample fields / 深度和质量过滤需要 VCF 样本列")
            for r in load(base,"genotypes.tsv","sv_genotypes"):
                gt=r["gt"]
                self.external[r["variant_id"]][r["accession"]]=(gt,call(gt),"uncalled" if call(gt)=="unknown" else None)
                self.external_ids.add(r["variant_id"])
                self.external_accessions.add(r["accession"])
        if (base/"expression.tsv").exists():
            for r in load(base,"expression.tsv","sv_expression"):
                g=r["gene_id"];s=r["accession"]
                need(g in genes,"Expression gene is outside target list / 表达基因不在目标列表 "+g)
                self.samples.add(s)
                self.by_gene[g][tuple(r[k] for k in STRATUM)][s].append(measured(r["value"],True))
                self.n+=1

    def evidence(self,event,samples):
        key=event["variant_id"]
        if samples:
            need(not self.external_ids, "Use VCF genotypes or a separate table, not both / VCF 自带样本列，不可再附基因型表")
            result=dict(zip(samples,genotypes(event,self.settings),strict=True))
        else:
            need(not self.settings["sv_min_dp"] and not self.settings["sv_min_gq"],"DP/GQ filters require VCF genotypes / 深度或质量阈值需要 VCF 样本")
            result=self.external.get(key,{})
            if len(result)<len(self.external_accessions):
                self.reasons["not_reported"]+=len(self.external_accessions)-len(result)
        if self.by_gene:
            need(samples or self.external_ids,"Expression comparison requires genotypes / 表达比较需要独立的基因型表或 VCF 样本列")
        self.genotyped.update(result)
        self.reasons.update(why for _,_,why in result.values() if why is not None)
        return result

    def evaluate(self,gid,event,gt):
        result=[]
        for stratum,accessions in sorted(self.by_gene.get(gid,{}).items()):
            need(len(self.observations)+len(accessions)<=500000 and len(self.tests)<30000,
                 "Narrow expression comparisons / 表达配对超过 500000 或检验超过 30000，请缩小范围")
            tag=f"T{len(self.tests)+1:05d}"
            fields=dict(test_id=tag,variant_id=event["variant_id"],svtype=event["svtype"],gene_id=gid,
                        **dict(zip(STRATUM,stratum)))
            a=[];b=[];unknown=missing=0;obs=[]
            for acc,values in sorted(accessions.items()):
                usable=[x for x in values if x is not None]
                x=fmean(usable) if usable else None
                raw,state,why=gt.get(acc,(None,"unknown","not_reported"))
                if acc in gt:
                    self.joined.add(acc)
                if state=="unknown":
                    unknown+=1
                elif x is None:
                    missing+=1
                else:
                    (a if state=="carrier" else b).append(x)
                    obs.append([acc,state,x])
                self.observations.append(dict(**fields,accession=acc,gt=raw,state=state,
                                              call_issue=why,replicates=len(values),observed=len(usable),value=x,
                                              included=int(state!="unknown" and x is not None)))
            comp=compare(a,b,3)
            outcome=dict(**fields,unknown_gt=unknown,no_value_with_gt=missing,**comp)
            self.tests.append(outcome)
            result.append((outcome,obs))
        return result

    def finish(self,out,ids):
        need(self.external_ids<=ids,"Genotype variant IDs not found / 基因型表含未知变异 ID")
        if self.by_gene:
            need(self.samples & self.genotyped,"Expression and genotype samples do not match / 表达和基因型材料不匹配")
            adjust(self.tests,"p","q")
            fields="test_id variant_id svtype gene_id tissue condition unit source "
            export(out,"sv_tests",self.tests,fields+"unknown_gt no_value_with_gt n_left n_right median_left median_right status U p method q")
            export(out,"sv_samples",self.observations,fields+"accession gt state call_issue replicates observed value included")
        return dict(expression_rows=self.n,expression_accessions=len(self.samples),accessions_in_calls=len(self.genotyped),
                    common_accessions=len(self.samples & self.genotyped),accessions_in_comparisons=len(self.joined),
                    compared=len(self.tests),tested=sum(t["status"]=="tested" for t in self.tests),
                    genotype_exclusions=dict(self.reasons))
