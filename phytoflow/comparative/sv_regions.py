"""Transcript-aware GFF3 intervals on a single assembly, indexed by chromosome."""
from __future__ import annotations

from bisect import bisect_right
from collections import defaultdict
from urllib.parse import unquote

from .locus_io import clean, lines, read_genes
from .tools import need

REGIONS=("body","promoter","exon","intron","upstream","downstream")
TRANSCRIPTS={"mRNA","transcript","lnc_RNA","tRNA","ncRNA","miRNA","snoRNA","snRNA","rRNA",
             "primary_transcript","pseudogenic_transcript","lncRNA","pre_miRNA"}


def merge(spans):
    result=[]
    for a,b in sorted(spans):
        if b<=a:
            continue
        if result and result[-1][1]>=a:
            result[-1]=(result[-1][0],max(b,result[-1][1]))
        else:
            result.append((a,b))
    return result


def projections(path,selected,cancelled):
    lengths={};transcripts={};segments=defaultdict(list)
    associations=0
    for i,line in enumerate(lines(path),1):
        if i%10000==0:
            need(not cancelled(),"Cancelled / 任务已停止")
        if line.startswith("##FASTA"):
            break
        if line.startswith("##sequence-region "):
            tokens=line.split()
            need(len(tokens)==4 and tokens[2].isdigit() and tokens[3].isdigit() and
                 1<=int(tokens[2])<=int(tokens[3])<=2147483647, "Check GFF3 sequence-region / 核对注释范围")
            name=clean(unquote(tokens[1]))
            need(name not in lengths,"Duplicate sequence-region / 注释序列范围重复")
            lengths[name]=(int(tokens[2])-1,int(tokens[3]))
        if not line or line.startswith("#"):
            continue
        chrom,_,kind,a,b,_,strand,_,attributes=line.split("\t")
        if kind not in TRANSCRIPTS and kind!="exon":
            continue
        need(a.isdigit() and b.isdigit() and 1<=int(a)<=int(b)<=2147483647 and strand in {"+","-",".","?"},
             f"GFF3 L{i} · invalid model coordinates / 转录本或外显子坐标有误")
        chrom=clean(unquote(chrom))
        a,b=int(a)-1,int(b)
        attrs=[x.split("=",1) for x in attributes.split(";") if x.startswith(("ID=","Parent="))]
        properties=dict(attrs)
        need(len(properties)==len(attrs), "Duplicate GFF3 ID/Parent / 重复的 ID 或 Parent")
        parents=[clean(unquote(x)) for x in properties.get("Parent","").split(",") if x]
        if kind=="exon":
            associations+=len(parents)
            need(associations<=2000000,"Over two million exon assignments / 外显子归属数超过 200 万，请缩小注释范围")
            need(parents and len(parents)<=64, f"Exon with missing or excessive parents / 外显子归属异常 L{i}")
            for p in parents:
                segments[p].append((a,b,chrom,strand))
        elif any(p in selected for p in parents):
            name=clean(unquote(properties.get("ID","")))
            need(name not in transcripts and len(parents)==1,"Duplicate or ambiguous transcript / 转录本归属不明确")
            g=selected[parents[0]]
            need(g["seqid"]==chrom and (g["strand"]==strand or g["strand"] in ".?") and
                 g["start"]-1<=a<b<=g["end"],"Transcript disagrees with gene / 转录本超出基因范围或链向冲突 "+name)
            transcripts[name]=(parents[0],a,b,chrom,strand)
        need(len(segments)<=500000 and len(transcripts)<=300000,"Too many transcripts / 转录本过多")
    by_gene=defaultdict(list)
    for tid,(gid,a,b,chrom,strand) in transcripts.items():
        parts=[]
        for left,right,c,s in sorted(segments.get(tid,())):
            need(c==chrom and s==strand and a<=left<right<=b and (not parts or parts[-1][1]<=left),
                 "Check exon order, strand or parent / 外显子重叠、链向或归属异常 "+tid)
            parts.append((left,right))
        by_gene[gid].append(parts)
    return lengths,by_gene


def regions(g,parts,promoter,flank,limits):
    a,b=g["start"]-1,g["end"]
    lo,hi=limits
    need(lo<=a<b<=hi,"Gene outside sequence-region / 基因超出注释范围")
    ranges={r:None for r in REGIONS}
    ranges["body"]=[(a,b)]
    if g["strand"] in {"+","-"}:
        side=[(a-promoter,a),(a-promoter-flank,a-promoter),(b,b+flank)] if g["strand"]=="+" else [
            (b,b+promoter),(b+promoter,b+promoter+flank),(a-flank,a)]
        for role,(start,end) in zip(("promoter","upstream","downstream"),side):
            ranges[role]=merge([(max(lo,start),min(hi,end))])
        if not flank:
            ranges["upstream"]=ranges["downstream"]=None
    # No introns are inferred from the complement of merged exons across isoforms.
    if parts and all(parts):
        ranges["exon"]=merge([v for model in parts for v in model])
        ranges["intron"]=merge([(x[1],y[0]) for model in parts for x,y in zip(model,model[1:])])
    return ranges


class Index:
    def __init__(self,path,families,settings,cancelled):
        genes,chrom=read_genes(path)
        self.contigs=set(chrom)
        if families is not None:
            diff=set(families)-genes.keys()
            need(not diff,"Targets absent from GFF3 / GFF3 中找不到基因 "+", ".join(sorted(diff)[:5]))
            genes={k:v for k,v in genes.items() if k in families}
        need(1<=len(genes)<=50000,"Select up to 50,000 genes / 请限定到最多 50000 个目标基因")
        self.genes=genes
        self.limits,models=projections(path,genes,cancelled)
        self.contigs.update(self.limits)
        self.ranges={}
        self.chrom={}
        by_contig=defaultdict(list)
        for gid,g in genes.items():
            c=g["seqid"]
            g["family"]=families[gid] if families else None
            g["transcripts"]=len(models[gid]) or None
            ranges=regions(g,models[gid],settings["promoter_bp"],settings["sv_flank_bp"],self.limits.get(c,(0,2147483647)))
            self.ranges[gid]=ranges
            span=[s for r in ranges.values() for s in (r or [])]
            by_contig[c].append((min(s[0] for s in span),max(s[1] for s in span),gid))
        for c,spans in by_contig.items():
            spans.sort()
            prefix=[]
            for a,b,gid in spans:
                prefix.append(max(prefix[-1],b) if prefix else b)
            self.chrom[c]=[s[0] for s in spans],prefix,spans

    def query(self,c,a,b):
        need(c in self.contigs, "Variant chromosome not in GFF3 / 变异染色体与注释不匹配 "+c)
        lo,hi=self.limits.get(c,(0,2147483647))
        need(lo<=a<=b<=hi,"Variant outside sequence-region / 变异超出注释范围")
        if c not in self.chrom:
            return
        start,prefix,spans=self.chrom[c]
        cut=a==b
        idx=bisect_right(start,b if cut else b-1)-1
        while idx>=0 and prefix[idx]>=a+(0 if cut else 1):
            if spans[idx][1]>=a+(0 if cut else 1):
                yield spans[idx][2]
            idx-=1

    def intersections(self,event):
        pieces=[(event["chrom"],event["start0"],event["end0"])]
        if event["chrom2"]:
            p=event["start2"]
            pieces.append((event["chrom2"],p,p+1))
        hits={}
        for i,(c,a,b) in enumerate(pieces,1):
            for gid in self.query(c,a,b):
                roles=[];edges=[];overlap={}
                for role,spans in self.ranges[gid].items():
                    if spans is None:
                        overlap[role]=None
                        continue
                    bp=sum(max(0,min(b,y)-max(a,x)) for x,y in spans)
                    overlap[role]=bp
                    if bp or (a==b and any(x<a<y for x,y in spans)):
                        roles.append(role)
                    elif a==b and any(a==x or a==y for x,y in spans):
                        edges.append(role)
                if not roles and not edges:
                    continue
                r=hits.setdefault(gid,dict(roles=set(),edges=set(),sides=[],bp={}))
                r["roles"].update(roles)
                r["edges"].update(edges)
                r["sides"].append(str(i))
                for k,v in overlap.items():
                    r["bp"][k]=r["bp"].get(k,0)+v if v is not None else None
        return hits
