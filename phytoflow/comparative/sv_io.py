"""Stream structural events as 0-based half-open spans, insertion cuts and paired point loci."""
from __future__ import annotations

import math
import re

from .contracts import SCHEMA
from .locus_io import clean
from .tools import need
from .variant_inputs import call

TYPES={"DEL","INS","DUP","INV","TRA"}
BASES=re.compile("[ACGTN]+",re.I)
BREAKEND=re.compile(r"([A-Za-z.]*)([\[\]])([^\[\]\s]+):([1-9][0-9]*)\2([A-Za-z.]*)")
MAX_EVENTS=250000


def number(text,minimum=0):
    need(isinstance(text,str) and re.fullmatch("[0-9]{1,10}",text) and minimum<=int(text)<=2**31-1,
         "Check variant coordinate or length / 核对变异坐标和长度")
    return int(text)


def bed(line,i):
    v=line.split("\t")
    need(len(v) in (4,5,7,8),f"BED L{i} · chrom, start, end, svtype [, variant_id, chrom2, start2, length]")
    c=clean(v[0]);a=number(v[1]);b=number(v[2]);kind=v[3].upper()
    key=clean(v[4]) if len(v)>4 and v[4]!="." else f"bed_{i}"
    need(kind in TYPES and (a==b if kind=="INS" else b>a),f"BED L{i} · check type and half-open coordinates / 类型或半开坐标错误")
    second=pos2=None
    if kind=="TRA":
        need(len(v)>=7 and b==a+1,"TRA requires a 1 bp locus and chrom2, start2 / 易位需两个断点")
        second=clean(v[5]);pos2=number(v[6])
    else:
        need(len(v)<7 or v[5:7] in ([".","."],["NA","NA"]),"Only TRA needs two breakpoints / 仅易位可有第二断点")
    length=b-a if kind not in {"TRA","INS"} else None
    if len(v)==8 and v[7] not in (".","NA"):
        size=number(v[7],1)
        need(kind!="TRA" and (length is None or length==size),"BED length mismatch / 长度与区间不符")
        length=size
    return dict(line=i,variant_id=key,svtype=kind,chrom=c,start0=a,end0=b,chrom2=second,start2=pos2,
                length=length,filter="bed",reason=None,format_keys=(),genotypes=())


def _info(text):
    info={}
    if text==".":
        return info
    for token in text.split(";"):
        k,sep,v=token.partition("=")
        if not token:
            continue
        need(k and k not in info and (not sep or v),"Duplicate or empty VCF INFO / VCF INFO 重复或为空")
        info[k]=v if sep else True
    return info


def size_in(info):
    s=info.get("SVLEN",".")
    if s==".":
        return None
    need(isinstance(s,str) and re.fullmatch(r"[+-]?\d{1,10}",s),"Expected one SVLEN / 每行只能有一个变异长度")
    need(abs(int(s))<=2**31-1,"SVLEN out of range / 变异长度超限")
    return abs(int(s)) or None


def literal(pos,ref,alt):
    """Remove shared sequence, including right-padding for a chromosome-start indel."""
    need(BASES.fullmatch(ref) and BASES.fullmatch(alt),"Check REF and ALT / 核对变异碱基")
    left=0
    while left<min(len(ref),len(alt)) and ref[left]==alt[left]:
        left+=1
    right=0
    while right<min(len(ref),len(alt))-left and ref[-right-1]==alt[-right-1]:
        right+=1
    nr=len(ref)-left-right
    na=len(alt)-left-right
    a=pos-1+left
    if (nr>0)==(na>0):
        return None
    return ("DEL" if nr else "INS",a,a+nr,nr or na)


def vcf(line,i,samples):
    v=line.split("\t")
    need(len(v)==(9+len(samples) if samples else 8),f"VCF L{i} · check field and sample counts / 列数不符")
    chrom,pos,identifier,ref,alt,quality,flag,attrs=v[:8]
    chrom=clean(chrom);p=number(pos,1)
    key=clean(identifier) if identifier!="." else f"vcf_{i}"
    need(";" not in key and flag and not any(c.isspace() for c in flag), "Use a single variant ID and FILTER / 需要单一 ID 和有效 FILTER")
    need(BASES.fullmatch(ref) and alt and "," not in alt, f"VCF L{i} · split multiallelic calls and remap GT before import / 请拆分多等位记录并重编码 GT")
    need(quality=="." or re.fullmatch(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?\d+)?",quality) and math.isfinite(float(quality)),
         "Invalid VCF QUAL / QUAL 格式错误")
    info=_info(attrs)
    typ=info.get("SVTYPE","")
    need(isinstance(typ,str), "VCF SVTYPE is missing a value / 变异类型缺值")
    typ=typ.upper().split(":")[0]
    reason=None
    second=point2=length=None
    a=p-1;b=p
    m=BREAKEND.fullmatch(alt)
    if m:
        need(typ in {"","TRA","BND"} and bool(m[1])!=bool(m[5]) and BASES.fullmatch(m[1] or m[5]),
             "Conflicting breakend / 断点字段冲突")
        second=clean(m[3]);point2=number(m[4],1)-1
        if typ!="TRA" and second==chrom:
            reason="intrachromosomal_breakend"
        typ="TRA"
        if "MATEID" in info:
            need(isinstance(info["MATEID"],str) and "," not in info["MATEID"] and identifier!=".",
                 "Expected one reciprocal MATEID and ID / 需要单一且成对的断点 ID")
    elif alt.startswith("<") and alt.endswith(">"):
        token=alt[1:-1].split(":")[0].upper()
        need(not typ or typ==token,"ALT and SVTYPE disagree / ALT 与 SVTYPE 冲突")
        typ=token
        if typ not in TYPES:
            reason="unsupported_svtype"
        elif typ=="TRA":
            second=clean(info.get("CHR2","") if isinstance(info.get("CHR2"),str) else "")
            point2=number(info.get("POS2",info.get("END")),1)-1
        elif typ=="INS":
            a=b=p
            length=size_in(info)
            need("END" not in info or number(info["END"],1)==p, "INS END must equal POS / 插入终点应与锚点一致")
        else:
            a=p
            length=size_in(info)
            need("END" in info or length is not None, "Provide END or SVLEN / 缺少终点与长度")
            b=number(info["END"],1) if "END" in info else p+length
            need(a<b<=2**31-1 and (not length or length==b-a),
                 f"VCF L{i} · END/SVLEN mismatch / 终点与长度不符")
            length=b-a
    elif alt in {".","*"} or alt.startswith(".") or alt.endswith("."):
        reason="unresolved_allele"
    else:
        change=literal(p,ref.upper(),alt.upper())
        if change is None:
            reason="not_simple_indel"
        else:
            t,a,b,length=change
            need((not typ or typ==t) and size_in(info) in (None,length)
                 and ("END" not in info or number(info["END"],1)==p+len(ref)-1),
                 f"VCF L{i} · allele, SVTYPE or length conflicts / 等位与类型或长度不一致")
            typ=t
    if not reason and "CHR2" in info:
        need(info["CHR2"]==(second or chrom),"Inconsistent second chromosome / 变异第二染色体不一致")
    if not reason and ("IMPRECISE" in info or any(k in info and info[k] not in ("0,0","0") for k in ("CIPOS","CIEND"))):
        reason="uncertain_breakpoint"
    fmt=v[8].split(":") if samples else []
    need(not samples or fmt and fmt[0]=="GT" and all(fmt) and len(set(fmt))==len(fmt),
         f"VCF L{i} · sample columns require GT first / 有样本列时 FORMAT 须以 GT 开头")
    return dict(line=i,variant_id=key,svtype=typ or "other",chrom=chrom,start0=a,end0=b,chrom2=second,start2=point2,
                length=length,filter=flag,reason=reason,format_keys=fmt,genotypes=v[9:],
                mate=clean(info["MATEID"]) if m and "MATEID" in info else None)


def genotypes(event,settings):
    if "partner" not in event:
        yield from _calls(event,settings)
        return
    left=_calls(event,settings)
    right=_calls(event["partner"],settings)
    for (a,x,why),(b,y,other) in zip(left,right,strict=True):
        if x!=y or why or other or sorted(re.split(r"[/|]",a))!=sorted(re.split(r"[/|]",b)):
            yield a+";"+b,"unknown","unresolved_mate"
        else:
            yield a+";"+b,x,None


def _calls(event,settings):
    fmt=event["format_keys"]
    indices={name:i for i,name in enumerate(fmt)}
    for item in event["genotypes"]:
        parts=item.split(":")
        need(len(parts)<=len(fmt) and all(parts),"Malformed sample field / 样本字段错误")
        gt=parts[0]
        state=call(gt)
        why="uncalled" if state=="unknown" else None
        ft=indices.get("FT")
        if ft is not None and (ft>=len(parts) or parts[ft]!="PASS"):
            why="sample_filter"
        for field,threshold in (("GQ",settings.get("sv_min_gq",0)),("DP",settings.get("sv_min_dp",0))):
            idx=indices.get(field,len(parts))
            val=parts[idx] if idx<len(parts) else "."
            if val==".":
                if threshold:
                    why=why or "missing_"+field
            else:
                need(re.fullmatch(r"\d+" if field=="DP" else r"\d+(?:\.\d+)?",val)
                     and math.isfinite(float(val)),"Check DP and GQ / 检查深度和质量")
                if float(val)<threshold:
                    why=why or "low_"+field
                elif field=="DP" and float(val)==0:
                    why=why or "zero_depth"
        yield gt,"unknown" if why else state,why


def records(lines,kind,meta,*,inspect=True,cancelled=lambda:False):
    """Check the metadata once and validate paired breakends before accepting a run."""
    isvcf=kind=="sv_vcf"
    required=SCHEMA[kind]["fields"]
    samples=[]
    meta.update(samples=samples,assembly=None,events=0,paired_breakends=0)
    version=header=False
    seen=set()
    pending={}
    singles=set()
    width=None
    first=True
    for i,line in enumerate(lines,1):
        if i%512==0:
            need(not cancelled(),"Cancelled / 任务已停止")
        if not line:
            continue
        if isvcf:
            if not version:
                need(re.fullmatch(r"##fileformat=VCFv4\.[0-5]",line),"Expected VCF 4.x / 首行需要 VCF 4.x")
                version=True
                continue
            if line.startswith("##"):
                need(not header and not line.startswith("##fileformat="),"Unexpected VCF metadata / 元数据位置或版本重复")
                if line.startswith("##reference="):
                    need(not meta["assembly"],"Duplicate VCF reference / 参考版本重复")
                    meta["assembly"]=clean(line.partition("=")[2])
                continue
            if line.startswith("#"):
                cols=line.split("\t")
                need(not header and cols[:8]==required and (len(cols)==8 or len(cols)>=10 and cols[8]=="FORMAT"),
                     "Check #CHROM header / 检查 VCF 表头")
                samples.extend(clean(c) for c in cols[9:])
                need(len(samples)<=5000 and len(set(samples))==len(samples),"Duplicate VCF sample or over 5000 / 样本重复或超过 5000")
                header=True
                continue
            need(header,"VCF needs #CHROM / 缺少 VCF 表头")
            event=vcf(line,i,samples)
            if inspect:
                for _ in genotypes(event,{}):
                    pass
        else:
            if line.startswith("#") and not line.startswith("#chrom\t"):
                continue
            if first and line.lstrip("#").startswith("chrom\tstart\t"):
                fields=line.lstrip("#").split("\t")
                names=required+SCHEMA[kind]["optional"]
                need(len(fields) in (4,5,7,8) and fields==names[:len(fields)], "Check BED header / 请核对 BED 表头")
                width=len(fields);first=False
                continue
            first=False
            if width:
                need(line.count("\t")+1==width, f"BED L{i} · field count mismatch / 列数不一致")
            event=bed(line,i)
        key=event["variant_id"]
        need(len(seen)<MAX_EVENTS and key not in seen,f"L{i} · duplicate variant or over {MAX_EVENTS} records / 变异 ID 重复或超限")
        seen.add(key)
        mate=event.get("mate")
        if isvcf and event["svtype"]=="TRA" and not mate and not event["reason"]:
            ends=tuple(sorted(((event["chrom"],event["start0"]),(event["chrom2"],event["start2"]))))
            need(ends not in singles, "Repeated translocation endpoints. Supply reciprocal MATEID or one collapsed record / 易位断点重复，请标明互指的 MATEID 或只留一个合并后事件")
            singles.add(ends)
        if mate:
            if key in pending:
                partner=pending.pop(key)
                need(partner["variant_id"]==mate and (partner["chrom"],partner["start0"],partner["chrom2"],partner["start2"])==
                     (event["chrom2"],event["start2"],event["chrom"],event["start0"]),
                     "Breakend mate or position mismatch / 两个断点记录不匹配")
                if partner["reason"] or event["reason"] or partner["filter"]!=event["filter"]:
                    partner["reason"]="unresolved_pair"
                partner["partner"]=event
                event=partner
                meta["paired_breakends"]+=1
            else:
                need(mate not in seen and mate not in pending and len(pending)<5000 and
                     (len(pending)+1)*(1+len(samples))<=250000,"Unpaired or too many pending breakends / 断点配对错误或等待配对过多")
                pending[mate]=event
                continue
        meta["events"]+=1
        yield event
    need(not pending, "Missing breakend mate / 断点缺少对应记录")
    need(meta["events"], "No structural variant records / 变异记录为空")
