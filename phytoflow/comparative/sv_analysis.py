"""Local SV intersections. Retain audit trails for unsupported records, boundaries and missing evidence."""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
import json
from statistics import median

from .locus_io import lines
from .sv_association import Expression
from .sv_enrichment import Enrichment
from .sv_io import records, TYPES
from .sv_regions import REGIONS, Index
from .tools import need, save
from .variant_inputs import load
from .variation_stats import export

EVENT_KEYS="line variant_id svtype chrom start0 end0 chrom2 start2 length filter mate".split()
GENE="gene_id family seqid start end strand transcripts "
MAX_VIEWS=500


def exclusion(r,opts):
    if r["reason"]:
        return r["reason"]
    if r["filter"]==".":
        if not opts["sv_allow_unfiltered"]:
            return "filter_not_assessed"
    elif r["filter"] not in {"PASS","bed"}:
        return "failed_filter"
    if r["svtype"]!="TRA":
        if r["length"] is None and opts["sv_min_size"]>1:
            return "length_unknown"
        if r["length"] is not None and r["length"]<opts["sv_min_size"]:
            return "below_minimum"
    return None


def tsv_writer(handle,keys):
    w=csv.writer(handle,delimiter="\t",lineterminator="\n")
    w.writerow(keys)
    def emit(r):
        w.writerow(["NA" if r.get(k) is None else r[k] for k in keys])
    return emit


def gene_rows(index,counters):
    for gid,g in index.genes.items():
        d=counters.get(gid,Counter())
        yield dict(**{k:g[k] for k in GENE.split()},events=d["events"],boundaries=d["boundaries"],
                   **{k:d[k] for k in sorted(TYPES)},
                   **{k:d[k] if index.ranges[gid][k] is not None else None for k in REGIONS})


def family_rows(index,counters,events):
    members=defaultdict(list)
    for gid,g in index.genes.items():
        members[g["family"]].append(gid)
    for family,genes in sorted(members.items()):
        d=events[family]
        pairs=sum(counters[gid]["events"] for gid in genes)
        assessed={k:sum(index.ranges[gid][k] is not None for gid in genes) for k in REGIONS}
        yield dict(family=family,genes=len(genes),hit_genes=sum(counters[gid]["events"]>0 for gid in genes),
                   events=d["events"],event_gene_pairs=pairs,**{t:d[t] for t in sorted(TYPES)},
                   **{k:d[k] if n else None for k,n in assessed.items()},
                   **{k+"_assessed":n for k,n in assessed.items()})


def feature_rows(index):
    for gid,regions in index.ranges.items():
        for k,spans in regions.items():
            # Empty measured spans (e.g. a single exon) are distinct from unassessed spans.
            if not spans:
                yield dict(gene_id=gid,region=k,start=None,end=None,bp=0 if spans==[] else None,
                           status="empty" if spans==[] else "unknown_or_disabled")
            for a,b in spans or ():
                yield dict(gene_id=gid,region=k,start=a+1,end=b,bp=b-a,status="measured")


def analyze(root,settings,cancelled):
    base=root/"inputs"
    out=root/"outputs";out.mkdir(exist_ok=True)
    metadata=json.loads((base/"project.json").read_bytes())
    annotation,=base.glob("annotation.gff3*")
    source,=base.glob("variants.*")
    kind="sv_vcf" if ".vcf" in source.name else "sv_bed"
    families=None
    if (base/"targets.tsv").is_file():
        families={r["gene_id"]:r.get("family") for r in load(base,"targets.tsv","sv_targets")}
    index=Index(annotation,families,settings,cancelled)
    expr=Expression(base,index.genes,settings)
    enrichment=Enrichment()
    seen=set();excluded=Counter()
    counters=defaultdict(Counter)
    by_family=defaultdict(Counter)
    with_families=bool(families and any(families.values()))
    sizes=defaultdict(list);totals=Counter();target_hits=Counter()
    views={}
    summary={}
    pairs=boundaries=unassessed_included=0
    fields=EVENT_KEYS+["carrier","reference","unknown","target_genes","boundary_only"]
    hit_fields=EVENT_KEYS+["gene_id","family","sides","regions","boundaries"]+[k+"_bp" for k in REGIONS]
    with (out/"sv_variants.tsv").open("w",encoding="utf-8",newline="") as f, \
         (out/"sv_excluded.tsv").open("w",encoding="utf-8",newline="") as j, \
         (out/"sv_hits.tsv").open("w",encoding="utf-8",newline="") as h:
        write=tsv_writer(f,fields);reject=tsv_writer(j,EVENT_KEYS+["reason"]);hit=tsv_writer(h,hit_fields)
        for evt in records(lines(source),kind,summary,inspect=False,cancelled=cancelled):
            if not seen:
                need(not summary["assembly"] or summary["assembly"]==metadata["assembly"],
                     "VCF ##reference and project assembly differ / 请核对参考组装名称")
            vid=evt["variant_id"];seen.add(vid)
            reason=exclusion(evt,settings)
            if reason:
                excluded[reason]+=1
                reject(dict(evt,reason=reason))
                continue
            if evt["filter"]==".":
                unassessed_included+=1
            info={k:evt.get(k) for k in EVENT_KEYS}
            genotypes=expr.evidence(evt,summary["samples"])
            groups=Counter(s for _,s,_ in genotypes.values())
            if expr.external_ids:
                groups["unknown"]+=len(expr.external_accessions)-len(genotypes)
            typ=evt["svtype"]
            totals[typ]+=1
            if evt["length"] is not None:
                sizes[typ].append(evt["length"])
            overlaps=index.intersections(evt)
            enrichment.observe(evt,overlaps)
            if with_families:
                roles_by_family=defaultdict(set)
                for gid,ov in overlaps.items():
                    if ov["roles"]:
                        roles_by_family[families[gid]].update(ov["roles"])
                for name,roles in roles_by_family.items():
                    by_family[name].update(["events",typ,*roles])
            ng=nb=0
            for gid,ov in sorted(overlaps.items()):
                need(pairs+boundaries<250000,"More than 250000 overlaps / 重叠过多，请限定基因或变异范围")
                roles=sorted(ov["roles"])
                edges=sorted(ov["edges"])
                feature=dict(**info,gene_id=gid,family=index.genes[gid]["family"],sides=",".join(ov["sides"]),
                             regions=",".join(roles) or None,boundaries=",".join(edges) or None,
                             **{k+"_bp":v for k,v in ov["bp"].items()})
                hit(feature)
                cc=counters[gid]
                if roles:
                    pairs+=1;ng+=1
                    cc["events"]+=1;cc[typ]+=1
                    cc.update(roles)
                else:
                    boundaries+=1;nb+=1;cc["boundaries"]+=1
                if gid in views or len(views)<MAX_VIEWS:
                    view=views.setdefault(gid,dict(events=[],tests=[],test_count=0))
                    if len(view["events"])<200:
                        view["events"].append(feature)
                if roles:
                    for test,obs in expr.evaluate(gid,evt,genotypes):
                        if gid in views:
                            view["test_count"]+=1
                            if len(view["tests"])<30 and sum(v["shown"] for v in view["tests"])+len(obs)<=30000:
                                view["tests"].append(dict(test=test,observations=obs,shown=len(obs)))
            target_hits[typ]+=ng
            write(dict(**info,carrier=groups["carrier"] if groups else None,
                       reference=groups["reference"] if groups else None,unknown=groups["unknown"] if groups else None,
                       target_genes=ng,boundary_only=nb))
    need(totals,"No eligible SVs. Review sv_excluded.tsv, FILTER ('.' requires explicit permission), type and size / 没有合格变异，请检查过滤状态、类型和长度；点号需明确放行")
    comparisons=expr.finish(out,seen)
    enriched=enrichment.run(index,out,settings["seed"],cancelled,independent=settings["sv_independent_targets"])
    counts=[]
    buckets=[]
    for typ in sorted(TYPES):
        vals=sizes[typ]
        for lo,hi in ((1,49),(50,99),(100,499),(500,999),(1000,9999),(10000,99999),(100000,None)):
            buckets.append(dict(svtype=typ,from_bp=lo,to_bp=hi,
                                events=sum(n>=lo and (hi is None or n<=hi) for n in vals)))
        buckets.append(dict(svtype=typ,from_bp=None,to_bp=None,events=totals[typ]-len(vals)))
        counts.append(dict(svtype=typ,events=totals[typ],length_known=len(vals),length_unknown=totals[typ]-len(vals),
                           min_bp=min(vals) if vals else None,median_bp=median(vals) if vals else None,
                           max_bp=max(vals) if vals else None,event_gene_pairs=target_hits[typ]))
    export(out,"sv_counts",counts,"svtype events length_known length_unknown min_bp median_bp max_bp event_gene_pairs")
    export(out,"sv_lengths",buckets,"svtype from_bp to_bp events")
    export(out,"sv_features",feature_rows(index),"gene_id region start end bp status")
    export(out,"sv_genes",gene_rows(index,counters),GENE+"events boundaries "+" ".join(sorted(TYPES))+" "+" ".join(REGIONS))
    if with_families:
        export(out,"sv_families",family_rows(index,counters,by_family),
               "family genes hit_genes events event_gene_pairs "+" ".join(sorted(TYPES))+" "+
               " ".join(REGIONS)+" "+" ".join(k+"_assessed" for k in REGIONS))
    index_rows=[]
    for i,(gid,v) in enumerate(views.items(),1):
        code=f"V{i:05d}";g=index.genes[gid]
        index_rows.append(dict(id=code,label=gid))
        v.update(kind="sv",gene=g,regions=index.ranges[gid],total=counters[gid]["events"]+counters[gid]["boundaries"])
        save(out/(code+".json"),v)
        need((out/(code+".json")).stat().st_size<=12*1024**2,"Narrow the selected SV panel / 请缩小 SV 范围")
    save(out/"variation_index.json",dict(task="sv",items=index_rows,counts=counts,bins=buckets,enrichment=enriched))
    stats=dict(assembly=metadata["assembly"],source_format=kind,events=summary["events"],included=sum(totals.values()),
               paired_breakends=summary["paired_breakends"],excluded=dict(excluded),genes=len(index.genes),
               hit_genes=sum(c["events"]>0 for c in counters.values()),event_gene_pairs=pairs,boundary_only=boundaries,
               gene_views=len(views),types=dict(totals),region_tests=sum(r["p"] is not None for r in enriched),
               permutations=max(r["permutations"] for r in enriched),seed=settings["seed"],
               independent_targets=settings["sv_independent_targets"],
               families=len(set(families.values())) if with_families else None,**comparisons)
    if kind=="sv_vcf":
        stats.update(allow_unfiltered=settings["sv_allow_unfiltered"],unassessed_included=unassessed_included)
    save(out/"summary.json",dict(stats=stats,source=metadata["source"],
         coordinates="VCF symbolic span [POS, END) in zero-based coordinates. BED and start0/end0 are zero-based half-open. INS is a cut after POS, interior hits have zero reference bp. TRA counts only the two point loci. Feature tables use one-based inclusive coordinates.",
         regions="Body includes all gene bases. Flanking intervals respect strand. Upstream excludes promoter. Spans are clipped to declared sequence-region bounds. Exon and intron unions are separate across transcripts and can overlap. NA means unassessed. Edge-only insertions are not tested.",
         enrichment="Distinct events intersecting the union of assessed target regions, per type. Only test after explicit confirmation that targets and calls were selected independently of their overlaps. 999 common circular shifts per chromosome preserve lengths, spacing and paired events. Requires GFF3 sequence-region starting at 1 for all event contigs of that type. Treat declared limits as chromosome ends. PCG64 with the run seed in sorted bounded contig order. One-sided p = (1 + number of shifts at least as extreme) / 1000. BH across all defined type-region tests. Zero null mean gives NA fold. Assumes exchangeability across the chromosome. Accessibility, assembly gaps and selection can bias results.",
         groups="Group left = carrier, right = explicit reference. Missing or partial GT, zero DP and excluded calls are unknown. Average available expression replicates within accession/gene/tissue/condition/unit/source first. Minimum three per group. Two-sided MW exact permutations for total <=12, otherwise tie-corrected normal. BH across all defined tests.",
         limits="Existing calls only. Proximity and unadjusted associations are not evidence of causation. Gene and region counts overlap. Preview covers up to 500 genes, 200 events and 30 complete comparisons per gene within 30000 observations. Tables hold all results."))
    return stats
