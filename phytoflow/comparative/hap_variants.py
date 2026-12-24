"""Reference-oriented coding differences and user-sourced promoter motif comparisons."""
from __future__ import annotations

from collections import defaultdict
import re

from .sequences import CODONS
from .tools import need
from .variant_project import oriented

IUPAC={"A":"A","C":"C","G":"G","T":"T","R":"AG","Y":"CT","S":"CG","W":"AT",
       "K":"GT","M":"AC","B":"CGT","D":"AGT","H":"ACT","V":"ACG","N":"ACGT"}


def differences(reference,sample):
    """Project an alignment pair first. Shared gap codons are not evidence of two indels."""
    need(len(reference)==len(sample) and len(reference)%3==0,"Invalid codon alignment / 密码子比对错误")
    rpos=spos=0
    pending=None
    for j in range(0,len(reference),3):
        a,b=reference[j:j+3],sample[j:j+3]
        if a==b=="---":
            continue
        need((a in CODONS or a=="---") and (b in CODONS or b=="---"),"Split codon / 非整密码子缺口")
        op="INS" if a=="---" else "DEL" if b=="---" else "match"
        if pending and op!=pending["kind"]:
            yield pending
            pending=None
        if op!="match":
            if not pending:
                pending=dict(kind=op,aln_start=j+1,ref_start=rpos+1 if op=="DEL" else None,
                             ref_after=rpos if op=="INS" else None,alt_start=spos+1 if op=="INS" else None,
                             ref="",alt="",aa_ref="",aa_alt="",codon_changes=None,effect="inframe_"+op.lower())
            pending.update(aln_end=j+3)
            pending["ref"]+=a.replace("-","")
            pending["alt"]+=b.replace("-","")
            pending["aa_ref"]+=CODONS.get(a,"")
            pending["aa_alt"]+=CODONS.get(b,"")
        elif a!=b:
            changes=sum(x!=y for x,y in zip(a,b))
            for k,(x,y) in enumerate(zip(a,b)):
                if x!=y:
                    yield dict(kind="SNP",aln_start=j+k+1,aln_end=j+k+1,ref_start=rpos+k+1,
                               ref_after=None,alt_start=spos+k+1,ref=x,alt=y,aa_ref=CODONS[a],aa_alt=CODONS[b],
                               codon_changes=changes,effect="synonymous" if CODONS[a]==CODONS[b] else "nonsynonymous")
        if a!="---":
            rpos+=3
        if b!="---":
            spos+=3
    if pending:
        yield pending


def upstream_differences(reference,sample):
    """Offsets count toward the gene from the 5' end. Boundary gaps are censored, not polarized."""
    need(len(reference)==len(sample), "Invalid promoter alignment / 启动子比对错误")
    a=-len(reference.replace("-",""))
    b=-len(sample.replace("-",""))
    start_ref,start_alt=a,b
    pending=None
    for i,(r,s) in enumerate(zip(reference,sample),1):
        if r==s=="-":
            continue
        op="INS" if r=="-" else "DEL" if s=="-" else "SNP" if r!=s else "same"
        if pending and pending["kind"]!=op:
            yield pending
            pending=None
        if op=="SNP":
            yield dict(kind=op,aln_start=i,aln_end=i,ref_offset=a,alt_offset=b,
                       before_offset=None,ref=r,alt=s,status="substitution")
        elif op!="same":
            if not pending:
                # A cut before offset 0 touches the gene boundary. It has no reference base.
                edge=(a in (start_ref,0) if op=="INS" else b in (start_alt,0))
                pending=dict(kind=op,aln_start=i,ref_offset=a if op=="DEL" else None,
                             alt_offset=b if op=="INS" else None,before_offset=a if op=="INS" else None,
                             ref="",alt="",status="window_edge" if edge else "internal_gap")
            pending["aln_end"]=i
            pending["ref"]+=r.replace("-","")
            pending["alt"]+=s.replace("-","")
        a+=r!="-"
        b+=s!="-"
    if pending:
        yield pending


def patterns(motif):
    def compile_site(s):
        return re.compile("(?=("+"".join("["+IUPAC[ch]+"]" for ch in s)+"))")
    seq=motif["consensus"]
    rc=oriented(seq,True)
    return [(compile_site(seq),"+"),(compile_site(rc),"-")]


def scan(seq,compiled):
    """Search both strands, counting coincident hits once, including palindromes."""
    need(re.fullmatch("[ACGT]+",seq), "A complete unambiguous promoter is required / 需要无歧义上游序列")
    positions={}
    for pat,strand in compiled:
        for m in pat.finditer(seq):
            key=m.start(1),m.end(1)
            positions[key]="both" if key in positions else strand
    return positions


def promoter_comparison(locus,rows,entries,aligned,reference,motifs):
    """Match motif ID, strand and the complete homologous footprint. No rate for partial scans."""
    if not motifs:
        return [],[]
    ids={r["token"]:r["code"] for r in rows}
    footprint={t:[j+1 for j,c in enumerate(s) if c!="-"] for t,s in aligned.items()}
    summary=[];sites=[]
    for m in motifs:
        pats=patterns(m)
        fields=dict(locus_id=locus,motif_id=m["motif_id"],consensus=m["consensus"],source=m["source"])
        found={}
        for t,e in entries.items():
            if "promoter" not in e:
                continue
            seq=e["promoter"]
            calls={}
            for (a,b),strand in sorted(scan(seq,pats).items()):
                cols=tuple(footprint[t][a:b]) if t in footprint else ()
                index=(cols,strand) if cols else (a,b,strand)
                calls[index]=dict(**fields,code=ids[t],start=a-len(seq),end=b-len(seq)-1,
                                  strand=strand,match=seq[a:b],aln_start=cols[0] if cols else None,
                                  aln_end=cols[-1] if cols else None,alignment_columns=",".join(map(str,cols)) or None)
            found[t]=calls
        for r in rows:
            t=r["token"]
            calls=found.get(t)
            ref=found.get(reference)
            comparable=calls is not None and ref is not None and t in aligned and reference in aligned
            shared=gain=loss=None
            if comparable:
                shared=len(set(calls)&set(ref))
                gain=len(calls)-shared
                loss=len(ref)-shared
            summary.append(dict(**fields,code=ids[t],scanned_bp=len(entries[t]["promoter"]) if calls is not None else None,
                                hits=len(calls) if calls is not None else None,shared=shared,gain=gain,loss=loss,
                                status=("reference" if t==reference else "compared") if comparable else
                                r["upstream_status"] if calls is None else "no_comparable_reference"))
            for index,hit in (calls or {}).items():
                status="unpaired" if not comparable else "reference" if t==reference else "shared" if index in ref else "gain"
                sites.append(dict(**hit,change=status))
            need(len(sites)<=200000,"Too many motif hits / 基序命中过多，请缩小范围")
    return summary,sites
