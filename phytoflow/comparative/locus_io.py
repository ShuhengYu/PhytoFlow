"""Portable readers shared by the desktop and the isolated locus worker."""
from __future__ import annotations

from collections import defaultdict
import gzip
import re
from urllib.parse import unquote

if __package__:
    from .sequences import AA, DNA
    from .tools import need
else:
    from sequences import AA, DNA
    from tools import need


def lines(path, max_bytes=2*1024**3):
    total=0
    opener=gzip.open if path.suffix==".gz" else open
    with opener(path,"rb") as f:
        while raw:=f.readline(8*1024**2+1):
            total+=len(raw)
            need(len(raw)<=8*1024**2 and total<=max_bytes,
                 f"{path.name} exceeds decompressed size or line limit / 文件或单行超限")
            yield raw.decode("utf-8-sig" if total==len(raw) else "utf-8").rstrip("\r\n")


def clean(value):
    need(0<len(value)<=256 and value==value.strip() and value.casefold() not in {"na","n/a","unknown","nan","null","."}
         and not re.search(r"[\0-\x1f\x7f]",value)
         and not value.startswith(("=","+","-","@")), "Invalid identifier / 标识符无效")
    return value


def read_genes(path):
    genes,chrom={},defaultdict(list)
    for i,line in enumerate(lines(path),1):
        if line.startswith("##FASTA"):
            break
        if not line or line.startswith("#"):
            continue
        row=line.split("\t")
        need(len(row)==9,f"{path.name} GFF3 L{i} · expected nine columns / 需九列")
        seqid,_,kind,a,b,_,strand,_,attributes=row
        if kind not in {"gene","pseudogene","protein_coding_gene","ncRNA_gene"}:
            continue
        seqid=clean(unquote(seqid))
        need(a.isdigit() and b.isdigit() and 1<=int(a)<=int(b)<=2147483647 and strand in {"+","-",".","?"},
             f"{path.name} L{i} · invalid gene interval / 基因坐标错误")
        ids=[unquote(q[3:]) for q in attributes.split(";") if q.startswith("ID=")]
        need(len(ids)==1, f"{path.name} L{i} · gene needs one ID / 须有唯一的 gene ID")
        gid=clean(ids[0])
        need(gid not in genes and len(genes)<500000, f"Duplicate gene or too many genes / 基因重复或超限 {gid}")
        pseudo=kind=="pseudogene" or "pseudo=true" in attributes.split(";")
        genes[gid] = dict(gene_id=gid,seqid=seqid,start=int(a),end=int(b),strand=strand,pseudogene=pseudo)
        chrom[seqid].append(gid)
    need(genes,f"No gene records / 没有可定位的 gene 记录 {path.name}")
    for ids in chrom.values():
        ids.sort(key=lambda g:(genes[g]["start"],genes[g]["end"],g))
        for i,gid in enumerate(ids):
            genes[gid]["rank"]=i
    return genes,chrom


def sequences(path, protein=False):
    seen=set()
    label=None
    buf=[]
    length=0
    for raw in lines(path):
        if not raw.strip():
            continue
        if raw.startswith(">"):
            if label is not None:
                need(buf, "Empty sequence / 空序列 "+label)
                yield label,"".join(buf)
            fields=raw[1:].split()
            need(fields,"Missing FASTA ID / FASTA 标识为空")
            label=clean(fields[0])
            need(label not in seen and len(seen)<(500 if protein else 500000), "Duplicate FASTA ID or too many sequences / FASTA 重复或超限")
            seen.add(label)
            buf=[]
            length=0
        else:
            seq=raw.strip().upper()
            length+=len(seq)
            need(label and (AA if protein else DNA).fullmatch(seq) and length<=(100000 if protein else 512*1024**2),
                 f"Invalid or oversized sequence / 序列字符或长度错误 {label}")
            buf.append(seq)
    need(label and buf, "Empty FASTA / FASTA 为空")
    yield label,"".join(buf)


def coding_models(path, genes, wanted):
    """Read only models of nominated genes. Preserve CDS order in transcript direction."""
    if not wanted:
        return {}
    transcripts={}
    blocks=defaultdict(list)
    windows={}
    for gid in wanted:
        g=genes[gid]
        c=g["seqid"]
        lo,hi=windows.get(c,(g["start"],g["end"]))
        windows[c]=(min(lo,g["start"]),max(hi,g["end"]))
    for line in lines(path):
        if line.startswith("##FASTA"):
            break
        if not line or line.startswith("#"):
            continue
        c,_,kind,a,b,_,strand,phase,attr=line.split("\t")
        if kind not in {"transcript","mRNA","CDS"}:
            continue
        c=unquote(c)
        if c not in windows:
            continue
        lo,hi=windows[c]
        need(a.isdigit() and b.isdigit() and 1<=int(a)<=int(b),"Invalid transcript interval / 转录本坐标错误")
        a,b=int(a),int(b)
        if a>hi or b<lo:
            continue
        tags=dict(x.split("=",1) for x in attr.split(";") if "=" in x)
        parents=[unquote(p) for p in tags.get("Parent","").split(",") if p]
        if kind=="CDS":
            for parent in parents:
                blocks[parent].append((a,b,c,strand,phase))
        elif any(p in wanted for p in parents):
            tid=clean(unquote(tags.get("ID","")))
            need(len(parents)==1 and tid not in transcripts,"Ambiguous transcript parent / 转录本归属冲突")
            gene=genes[parents[0]]
            need(gene["seqid"]==c and gene["strand"]==strand and gene["start"]<=a<=b<=gene["end"],
                 "Transcript and gene disagree / 转录本与基因坐标或方向冲突 "+tid)
            transcripts[tid]=(parents[0],a,b)
    models=defaultdict(list)
    for tid,(gid,start,end) in transcripts.items():
        g=genes[gid]
        reverse=g["strand"]=="-"
        parts=sorted(blocks.get(tid,[]),reverse=reverse)
        size=0
        intervals=[]
        for a,b,c,strand,phase in parts:
            need(c==g["seqid"] and strand==g["strand"] and start<=a<=b<=end and
                 (not intervals or (b<intervals[-1][0] if reverse else a>intervals[-1][1])),
                 "Check CDS parent or coordinates / 编码区归属或坐标错误 "+tid)
            if phase!=str((-size)%3) or strand not in {"+","-"}:
                break
            size+=b-a+1
            intervals.append((a,b))
        else:
            if 3<=size<=300003 and size%3==0:
                models[gid].append((tid,intervals))
    return models
