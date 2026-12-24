"""Conservative locus review using real translated subject alignments. Portable standard-library worker."""
from __future__ import annotations

from collections import Counter, defaultdict
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

if __package__:
    from .locus_io import coding_models, read_genes, sequences
    from .sequences import CODONS, read_table, save_fasta, table
    from .tools import need, hash_file
else:
    from locus_io import coding_models, read_genes, sequences
    from sequences import CODONS, read_table, save_fasta, table
    from tools import need, hash_file

COLUMNS = "qseqid sseqid qlen qstart qend sstart send sframe length nident pident evalue bitscore qseq sseq"
INDEPENDENT = {"independent_deletion", "assay_absence", "syntenic_deletion"}
COMP = str.maketrans("ACGTNRYKMSWBDHV","TGCANYRMKSWVHDB")


def known(s):
    return bool(s and s.casefold() not in {"na",".","unknown","n/a","null","nan"})


def interval(row):
    return (row["seqid"],int(row["start"]),int(row["end"])) if known(row["seqid"]) else None


def stage_subject(path, genome, targets, genes, cancelled):
    wanted={interval(t) for t in targets}
    chrom=defaultdict(list)
    for window in wanted - {None}:
        chrom[window[0]].append(window)
    bounds=defaultdict(int)
    for g in genes.values():
        bounds[g["seqid"]]=max(bounds[g["seqid"]],g["end"])
    subjects={}
    windows={}
    full_bp=0
    with path.open("w", encoding="ascii", newline="\n") as dest:
        for seqid,seq in sequences(genome):
            need(not cancelled(), "Cancelled / 已取消")
            need(bounds.pop(seqid,0)<=len(seq),f"GFF3 outside FASTA / 注释坐标越界 {seqid}")
            ranges=sorted(chrom.pop(seqid,[]))
            if None in wanted:
                ranges.append((seqid,1,len(seq)))
            for key in dict.fromkeys(ranges):
                _,a,b=key
                need(1<=a<=b<=len(seq),f"Review window outside FASTA / 核查区间越界 {seqid}")
                fragment=seq[a-1:b]
                full_bp+=len(fragment)
                need(full_bp<=2*1024**3 and len(subjects)<500000, "Review search space too large / 请缩小检索范围")
                sid=f"S{len(subjects)+1}"
                subjects[sid]=dict(subject=sid,seqid=seqid,start=a,end=b,full=(a==1 and b==len(seq)),
                                   ambiguous_bp=len(fragment)-sum(fragment.count(k) for k in "ACGT"))
                windows[key]=sid
                dest.write(">"+sid+"\n")
                for j in range(0,len(fragment),80):
                    dest.write(fragment[j:j+80]+"\n")
    need(not chrom and not bounds and subjects, "FASTA, GFF3 and target contigs must match / 参考序列与注释或目标不匹配")
    return subjects, windows


def parse_hits(path, subjects, queries):
    with path.open(encoding="ascii") as source:
        for i,line in enumerate(source,1):
            fields=line.rstrip("\r\n").split("\t")
            need(len(fields)==len(COLUMNS.split()) and i<=250000, "Check tblastn columns or narrow search / 回比字段错误或命中过多")
            r=dict(zip(COLUMNS.split(),fields))
            q,s=r["qseqid"],r["sseqid"]
            need(q in queries and s in subjects, "Unknown BLAST identifier / 比对标识与输入不符")
            for k in "qlen qstart qend sstart send sframe length nident".split():
                r[k]=int(r[k])
            for k in ("pident","evalue","bitscore"):
                r[k]=float(r[k])
                need(math.isfinite(r[k]) and r[k]>=0,"Invalid tblastn score")
            loc=subjects[s]
            a,b=sorted((r["sstart"],r["send"]))
            frame=r["sframe"]
            size=loc["end"]-loc["start"]+1
            need(1<=r["qstart"]<=r["qend"]<=r["qlen"]==len(queries[q]) and
                 1<=a<=b<=size and abs(frame)==1+((a-1 if frame>0 else size-b)%3) and
                 frame!=0 and
                 (r["send"]>=r["sstart"])==(frame>0) and
                 0<=r["nident"]<=r["length"]==len(r["qseq"])==len(r["sseq"]) and r["length"]>0 and
                 r["pident"]<=100 and abs(100*r["nident"]/r["length"]-r["pident"])<=.00051 and
                 r["qseq"].upper().replace("-","")==queries[q][r["qstart"]-1:r["qend"]] and
                 b-a+1==3*len(r["sseq"].replace("-","")), "Invalid tblastn coordinates or sequences / 回比区间或序列异常")
            yield dict(r,seqid=loc["seqid"],start=loc["start"]+a-1,end=loc["start"]+b-1,
                       strand="+" if frame>0 else "-",coverage=(r["qend"]-r["qstart"]+1)/r["qlen"])


def chain(hits):
    """Best-scoring segment plus non-overlapping, collinear query segments on the same strand."""
    ranked=sorted(hits,key=lambda x:(-x["bitscore"],x["evalue"],x["seqid"],x["start"]))
    parts=[ranked[0]]
    for h in ranked[1:]:
        if h["seqid"]!=parts[0]["seqid"] or h["strand"]!=parts[0]["strand"]:
            continue
        if len(parts)>=300:
            break
        direction=1 if h["strand"]=="+" else -1
        if not all((p["qend"]<h["qstart"] or h["qend"]<p["qstart"]) and
                   (p["end"]<h["start"] or h["end"]<p["start"]) and
                   (p["start"]-h["start"])*(p["qstart"]-h["qstart"])*direction>0 for p in parts):
            continue
        if min(abs(p["start"]-h["start"]) for p in parts)<=20000:
            parts.append(h)
    return sorted(parts,key=lambda h:h["qstart"])


def orf(seq, h):
    """A positive intact call requires a contiguous complete ORF and a sequenced terminal stop."""
    a,b=h["start"]-1,h["end"]
    if h["strand"]=="+":
        dna=seq[a:b+3]
    else:
        dna=seq[max(0,a-3):b].translate(COMP)[::-1]
    peptide="".join(CODONS.get(dna[i:i+3],"X") for i in range(0,len(dna),3))
    return (h["qstart"]==1 and h["qend"]==h["qlen"] and peptide.startswith("M") and
            peptide.endswith("*") and "*" not in peptide[:-1] and "X" not in peptide and
            peptide[:-1]==h["sseq"].replace("-","").upper())


def decision(t,hits,genes,subjects,window_id,settings,seq=None,query=None):
    key=interval(t)
    named=t.get("gene_id") if known(t.get("gene_id")) else ""
    if named:
        need(named in genes, "Unknown annotated gene / GFF3 中无指定基因 "+named)
        g=genes[named]
        need(not key or g["seqid"]==key[0] and g["start"]<=key[2] and g["end"]>=key[1],
             "Gene outside locus / 指定基因位于目标之外")
    event=t.get("event","")
    substantiated=(event in INDEPENDENT and all(known(t.get(k)) for k in ("source","evidence")) and key is not None)
    seqid,a,b=key or ("NA",None,None)
    evidence="no_alignment"
    call="not_detected"
    state="unknown"
    gid="NA"
    strand="NA"
    cov=ident=evalue=frame=stops=parts_n=None
    complete=False
    conflicting=False
    if hits:
        parts=chain(hits)
        h=parts[0]
        parts_n=len(parts)
        seqid,strand=h["seqid"],h["strand"]
        a=min(p["start"] for p in parts)
        b=max(p["end"] for p in parts)
        cov=sum(p["qend"]-p["qstart"]+1 for p in parts)/h["qlen"]
        ident=sum(p["nident"] for p in parts)/sum(p["length"] for p in parts)
        evalue=min(p["evalue"] for p in parts)
        frame=len({p["sframe"] for p in parts})>1
        stops=sum(p["sseq"].count("*") for p in parts)
        complete=bool(len(parts)==1 and seq and orf(seq,h))
        strong=cov>=settings["min_coverage"] and ident>=settings["min_identity"]
        # A second independently plausible location or overlapping gene prevents a unique call.
        rivals=[p for p in hits if p["coverage"]>=settings["min_coverage"] and
                p["pident"]>=settings["min_identity"]*100 and
                (p["seqid"]!=seqid or p["strand"]!=strand or p["end"]<a or p["start"]>b)]
        overlaps=[g for g in genes.values() if g["seqid"]==seqid and g["start"]<=b and g["end"]>=a]
        matches=[g for g in overlaps if g["strand"]==strand and g["start"]<=a and g["end"]>=b]
        conflicting=bool(substantiated or rivals or len(matches)>1 or
                         named and (not matches or matches[0]["gene_id"]!=named))
        if conflicting:
            call,state,evidence="ambiguous_hit","conflict","multiple_loci_or_discordant_evidence"
        elif not strong:
            call,evidence="partial_hit","coverage_or_identity_below_threshold"
        elif (matches and matches[0]["pseudogene"]) or (stops and not overlaps and len(parts)==1):
            call,evidence="pseudogene","candidate_only_internal_stop_or_pseudogene_annotation"
        elif stops or len(parts)>1 and not matches:
            call,evidence="partial_hit","possible_splice_or_disruption"
        elif matches:
            call,state,evidence,gid="annotated_present","present","contained_strand_match",matches[0]["gene_id"]
        elif overlaps:
            call,state,evidence="ambiguous_hit","conflict","overlap_needs_review"
        elif complete:
            call,evidence="unannotated_intact","candidate_only_full_contiguous_orf"
        else:
            call,evidence="partial_hit","no_complete_contiguous_orf"
    elif key:
        ambiguous=subjects[window_id]["ambiguous_bp"]
        if named or any(g["seqid"]==seqid and g["start"]<=b and g["end"]>=a for g in genes.values()):
            evidence="annotation_in_no_hit_interval"
            if named or substantiated:
                state="conflict"
        elif ambiguous:
            evidence="ambiguous_bases_in_window"
        elif substantiated and (not query or len(query)<50 or len(set(query))<8 or
                               set(query)-set("ACDEFGHIKLMNPQRSTVWY") or b-a+1<3*len(query)
                               or settings["evalue"]<1e-5):
            evidence="limited_reference_window_or_search_sensitivity"
        elif substantiated:
            call,state,evidence="true_absence","reliable_absence","independent_evidence_and_no_hit"
    base=dict(locus_id=t["locus_id"],subgenome=t["subgenome"],gene_id=gid,state=state,
              seqid=seqid,start=a,end=b,strand=strand,
              source=t.get("source") or "NA",event=event or "NA",evidence=t.get("evidence") or "NA")
    return dict(base,query_id=t["query_id"],classification=call,review=evidence,hit_count=len(hits),
                segments=parts_n,query_coverage=cov,identity=ident,evalue=evalue,frame_change=frame,
                internal_stops=stops,intact_orf=complete if hits else None,
                reference_gene=named or "NA",scope="interval" if key else "assembly",
                cds_transcript="NA",cds_coverage=None,cds_identity=None,cds_evalue=None,cds_status="not_tested")


def blast(run, qfile, subject, raw, subjects, queries):
    """A successful native run may produce zero HSPs. An absent output file is an error."""
    run.run("tblastn",["-query",qfile,"-subject",subject.relative_to(run.out).as_posix(),
                        "-evalue",run.settings["evalue"],"-seg","yes","-max_target_seqs",max(5,len(subjects)),
                        "-outfmt","6 "+COLUMNS,"-out",raw])
    output=run.out/raw
    need(output.is_file() and output.stat().st_size<=128*1024**2, "Missing or excessive tblastn output / 输出丢失或超限")
    return parse_hits(output,subjects,queries)


def check_cds(run, code, gff, genome, genes, candidates, qfile, labels, queries):
    """Independently test spliced, phase-consistent CDS at the observed genomic hits.

    Retain the original genomic HSP coordinates/scores. Only a unique on-strand,
    in-frame, high-coverage match in a complete annotated model can rescue a call.
    """
    if not candidates:
        return
    models=coding_models(gff,genes,candidates)
    wanted=defaultdict(list)
    for gid,items in candidates.items():
        wanted[genes[gid]["seqid"]].append(gid)
        for row,_,_ in items:
            row["cds_status"]="no_complete_model"
    subjects,seqs={},{}
    size=0
    for chrom,seq in sequences(genome):
        need(not run.cancelled(),"Cancelled / 已取消")
        for gid in sorted(wanted.pop(chrom,[])):
            g=genes[gid]
            for tid,intervals in models.get(gid,[]):
                dna="".join(seq[a-1:b] if g["strand"]=="+" else seq[a-1:b].translate(COMP)[::-1] for a,b in intervals)
                size+=len(dna)
                need(len(seqs)<25000 and size<=64*1024**2,"Too many coding models / 请缩小位点范围")
                peptide="".join(CODONS.get(dna[i:i+3],"X") for i in range(0,len(dna),3))
                complete=(peptide.startswith("M") and peptide.endswith("*") and "X" not in peptide)
                sid=f"C{len(seqs)+1}"
                subjects[sid]=dict(subject=sid,seqid=tid,start=1,end=len(dna),gene_id=gid,
                                   intervals=intervals,complete=complete,stops=peptide[:-1].count("*"))
                seqs[sid]=dna
        if not wanted:
            break
    if not seqs:
        return
    subject=run.out/(code+".cds.fna")
    save_fasta(subject,seqs)
    table(run.out/(code+".cds_models.tsv"),[dict(s,intervals=json.dumps(s["intervals"])) for s in subjects.values()])
    grouped=defaultdict(list)
    for h in blast(run,qfile,subject,code+".cds.tblastn.tsv",subjects,queries):
        model=subjects[h["sseqid"]]
        if h["sframe"]==1:
            grouped[model["gene_id"],labels[h["qseqid"]]].append((h,model))
    cfg=run.settings
    for gid,items in candidates.items():
        for r,hits,window in items:
            ranked=[]
            for h,m in grouped[gid,r["query_id"]]:
                if window and not all(window[1]<=a<=b<=window[2] for a,b in m["intervals"]):
                    continue
                if not any(a<=p["end"] and b>=p["start"] and p["seqid"]==r["seqid"] and p["strand"]==r["strand"]
                           for a,b in m["intervals"] for p in hits):
                    continue
                passing=(m["complete"] and h["coverage"]>=cfg["min_coverage"] and h["pident"]>=cfg["min_identity"]*100)
                ranked.append((passing, h,m))
            if not ranked:
                if models.get(gid):
                    r["cds_status"]="no_eligible_cds_hit"
                continue
            passed,h,m=max(ranked,key=lambda item:(item[0],-item[2]["stops"],item[1]["bitscore"]))
            r.update(cds_transcript=m["seqid"],cds_coverage=h["coverage"],cds_identity=h["nident"]/h["length"],
                     cds_evalue=h["evalue"],cds_status="supported" if passed else "inconclusive")
            if r["state"]=="conflict":
                if passed:
                    r["review"]="cds_support_with_discordant_genomic_evidence"
                continue
            if not passed:
                continue
            if m["stops"] or genes[gid]["pseudogene"]:
                r.update(classification="pseudogene",state="unknown",gene_id="NA",review="candidate_only_cds_stop_or_pseudogene")
            else:
                r.update(classification="annotated_present",state="present",gene_id=gid,review="genomic_hit_and_spliced_cds")


def search(run, *, dual=False):
    info=json.loads((run.inputs/"project.json").read_bytes())
    need(info["format"]=="phytoflow.absence/1","Wrong locus review project")
    rows=list(read_table(run.inputs/"targets.tsv"))
    queries=dict(sequences(run.inputs/"queries.faa",protein=True))
    need(set(queries)=={r["query_id"] for r in rows}, "Query IDs must match targets / 蛋白与目标 ID 不一致")
    need(all(len(s)>=15 and set(s)!={"X"} for s in queries.values()),"Use informative reference proteins ≥15 aa / 参考蛋白至少 15 aa")
    cfg=run.settings
    review=[]
    all_hits=[]
    for taxon in info["species"]:
        code=taxon["code"]
        targets=[t for t in rows if t["code"]==code]
        gff=run.inputs/(code+".gff.gz")
        genes,_=read_genes(gff)
        genome=run.inputs/(code+".fna.gz")
        query_ids=sorted({r["query_id"] for r in targets})
        labels={f"Q{i+1}":v for i,v in enumerate(query_ids)}
        query_seqs={k:queries[v] for k,v in labels.items()}
        qfile=f"{code}.queries.faa"
        save_fasta(run.out/qfile,query_seqs)
        table(run.out/(code+".query_ids.tsv"),[dict(query=k,query_id=v) for k,v in labels.items()])
        raw=code+".tblastn.tsv"
        with TemporaryDirectory(dir=run.out,prefix="search-") as tmp:
            subject=Path(tmp)/"subject.fna"
            subjects,windows=stage_subject(subject,genome,targets,genes,run.cancelled)
            table(run.out/(code+".subjects.tsv"),list(subjects.values()))
            run.stats.setdefault("subject_sha256",{})[code]=hash_file(subject)
            by=defaultdict(list)
            for h in blast(run,qfile,subject,raw,subjects,query_seqs):
                need(len(all_hits)<250000, "Too many hits / 命中过多，请缩小项目")
                name=labels[h["qseqid"]]
                by[name].append(h)
                all_hits.append(dict(code=code,query_id=name,**{k:v for k,v in h.items() if k not in ("sseq","qseq")}))
        chosen=defaultdict(list)
        for t in targets:
            win=interval(t)
            sid=windows.get(win)
            hits=[h for h in by[t["query_id"]] if (h["sseqid"]==sid if win else subjects[h["sseqid"]]["full"])]
            contig=min(hits,key=lambda x:(-x["bitscore"],x["evalue"],x["seqid"],x["start"]))["seqid"] if hits else None
            chosen[contig].append((t,hits,sid))
        candidates=defaultdict(list)
        def assign(contig,sequence):
            for t,hits,sid in chosen.pop(contig,[]):
                result=decision(t,hits,genes,subjects,sid,cfg,sequence,queries[t["query_id"]])
                result=dict(code=code,accession=taxon["accession"],**result)
                review.append(result)
                if hits:
                    ids=[gid for gid,g in genes.items() if g["seqid"]==contig and g["strand"]==result["strand"]
                         and g["start"]<=result["end"] and g["end"]>=result["start"]]
                    if len(ids)==1 and result["reference_gene"] in {"NA",ids[0]}:
                        candidates[ids[0]].append((result,hits,interval(t)))
        assign(None,None)
        if chosen:
            for contig,sequence in sequences(genome):
                need(not run.cancelled(), "Cancelled / 已取消")
                assign(contig,sequence)
                if not chosen:
                    break
        need(not chosen,"Unresolved subject sequence")
        check_cds(run,code,gff,genome,genes,candidates,qfile,labels,query_seqs)
    need(len(review)==len(rows),"Incomplete locus review")
    review.sort(key=lambda r:(r["code"],r["locus_id"]))
    def values(r):
        return {k:("NA" if v is None else v) for k,v in r.items()}
    prefix = "tblastn_" if dual else ""
    table(run.out/(prefix+"review.tsv"),[values(r) for r in review])
    columns="accession locus_id subgenome state gene_id seqid start end strand source event evidence review".split()
    table(run.out/(prefix+"loci.tsv"),[{k:values(r)[k] for k in columns} for r in review],columns)
    hit_columns=["code","query_id",*COLUMNS.split()[:-2],"seqid","start","end","strand","coverage"]
    table(run.out/"blast_hits.tsv",all_hits,hit_columns)
    run.stats.update(targets=len(rows),alignments=len(all_hits),classifications=dict(Counter(r["classification"] for r in review)),
                     states=dict(Counter(r["state"] for r in review)),outfmt="6 "+COLUMNS,
                     cds_supported=sum(r["cds_status"]=="supported" for r in review),
                     note="Genomic HSPs and annotated CDS alignments reported separately. Genome frame changes and stops can reflect introns. No hit alone is unknown.")
    return review
