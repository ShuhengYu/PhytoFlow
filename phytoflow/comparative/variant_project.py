"""Bounded, data-only haplotype and structural variant projects."""
from __future__ import annotations

from collections import defaultdict
from pathlib import Path
import re

from phytoflow.core.archive_data import json_object
from .bridge import unpack
from .family import TAXON, label
from .locus_io import clean, coding_models, read_genes, sequences
from .sequences import NAME, CODONS
from .tools import need, save, hash_file
from .variant_inputs import load


def stage(target,task,upload,promoter_bp):
    need(upload, "Supply a variant project ZIP / 请选择项目 ZIP")
    hap=task=="haplotype"
    base=target.parent/"project" if hap else target
    base.mkdir(exist_ok=True)
    optional={"motifs.tsv","traits.tsv"} if hap else {"targets.tsv","genotypes.tsv","expression.tsv"}
    allowed={"project.json",*optional}
    if hap:
        allowed.update({"targets.tsv","sequences.tsv"})
    else:
        allowed.update({"annotation.gff3","annotation.gff3.gz","variants.vcf","variants.vcf.gz","variants.bed","variants.bed.gz"})
    def accept(n):
        return n in allowed or hap and re.fullmatch(r"[A-Za-z][A-Za-z0-9_]{0,11}\.(?:gff|fna)\.gz",n)
    unpack(upload,base,accept)
    files={p.name for p in base.iterdir()}
    need("project.json" in files and (base/"project.json").stat().st_size<2**20,"Supply project.json at ZIP root / 根目录需要 project.json")
    meta=json_object((base/"project.json").read_bytes())
    need(meta.get("format")==f"phytoflow.{task}/1",f"Use phytoflow.{task}/1 / 项目格式不符")
    if not hap:
        need(set(meta)=={"format","assembly","source"}, "SV project requires format, assembly and source / 请给出组装版本与变异来源")
        for k in ("assembly","source"):
            clean(label(meta[k]))
        need(sum(n.startswith("annotation.") for n in files)==1 and sum(n.startswith("variants.") for n in files)==1,
             "Supply a single annotation.gff3 and variants.vcf or variants.bed / 各需一个注释与变异文件")
        return
    need(set(meta)=={"format","species","reference","source"},"Provide format, species, reference and source / 核对项目字段")
    clean(label(meta["source"]))
    taxa=meta["species"]
    need(isinstance(taxa,list) and 2<=len(taxa)<=128, "Use 2–128 distinct accessions / 需要 2–128 份不同材料")
    for taxon in taxa:
        need(isinstance(taxon,dict) and set(taxon)=={"code",*TAXON},"Check accession and versions / 核对材料与组装注释版本")
        for key in ("code",*TAXON):
            clean(label(taxon[key]))
        need(NAME.fullmatch(taxon["code"]),"Use a short material code / 材料代码不合法")
    codes=[t["code"] for t in taxa]
    need(len({t["species"].casefold() for t in taxa})==1 and len({t["accession"].casefold() for t in taxa})==len(taxa)
         and len(set(c.casefold() for c in codes))==len(taxa) and meta["reference"] in codes,
         "One species, distinct codes and accessions, one reference code / 需要同一物种、不重复的材料和有效参考")
    direct="sequences.tsv" in files
    expected={"project.json","sequences.tsv" if direct else "targets.tsv"}
    if not direct:
        expected.update(c+ext for c in codes for ext in [".gff.gz",".fna.gz"])
    need(files-optional==expected,"Supply sequences.tsv or targets.tsv with paired GFF3 and FASTA / 检查序列表或目标表和配套组装")
    by_locus=defaultdict(dict)
    rows=load(base,"sequences.tsv","hap_sequences") if direct else load(base,"targets.tsv","hap_targets")
    for r in rows:
        by_locus[r["locus_id"]][r["code"]]=r
    need(1<=len(by_locus)<=50 and all(set(items)==set(codes) for items in by_locus.values()),
         "Up to 50 loci. Include one row per accession at each locus, use NA for missing / 最多 50 个位点，各材料都要列出，缺测填 NA")
    if "traits.tsv" in files:
        traits=load(base,"traits.tsv","hap_traits")
        need({t["code"] for t in traits}<=set(codes),"Unknown phenotype accession / 表型材料代码错位")
    motifs=load(base,"motifs.tsv","hap_motifs") if "motifs.tsv" in files else []
    if not direct:
        for c in codes:
            extract(base,c,[v[c] for v in by_locus.values()],promoter_bp)
    sequences_by_locus={}
    audit=[]
    for i,(locus,samples) in enumerate(sorted(by_locus.items()),1):
        lid=f"H{i:04d}"
        entries={}
        for j,code in enumerate(codes,1):
            row=samples[code]
            name=f"S{j:04d}"
            seq,info=prepare(row,promoter_bp)
            audit.append(dict(analysis_id=lid,locus_id=locus,code=code,token=name,
                              gene_id=row["gene_id"],transcript_id=row["transcript_id"],**info))
            if seq:
                entries[name]=seq
        ref=f"S{codes.index(meta['reference'])+1:04d}"
        need(ref in entries and len(entries)>=2, f"{locus} · need a valid reference and another complete CDS / 需要可用参考和另一条完整 CDS")
        need(sum(len(e["cds"]) for e in entries.values())<=1000000,
             "Per-locus coding sequence limit is 1 Mb / 每位点 CDS 总长限 1 Mb")
        sequences_by_locus[lid]=dict(reference=ref,alleles=entries)
    if motifs:
        need(any("promoter" in e for v in sequences_by_locus.values() for e in v["alleles"].values()),
             "Motifs require complete upstream sequence / 没有可供扫描的完整上游序列")
        need(sum("promoter" in e for v in sequences_by_locus.values() for e in v["alleles"].values())
             *promoter_bp*len(motifs)<=30000000, "Narrow the motif panel / 请缩小基序或材料范围")
    # Only the anonymized, nominated sequences go to the alignment backend.
    save(target/"alignment.json",sequences_by_locus)
    save(target.parent/"selection.json",dict(samples=audit,mode="sequences" if direct else "genomic",
         project_sha256={f:hash_file(base/f) for f in sorted(files)}))


COMPLEMENT=str.maketrans("ACGTNRYKMSWBDHV","TGCANYRMKSWVHDB")


def oriented(dna,minus):
    return dna.translate(COMPLEMENT)[::-1] if minus else dna


def extract(base,code,rows,promoter_bp):
    path=base/(code+".gff.gz")
    genes,_=read_genes(path)
    wanted={r["gene_id"] for r in rows if r["gene_id"]!="NA"}
    need(wanted<=genes.keys(),f"{code} · unknown GFF3 gene / 基因 ID 不匹配")
    models=coding_models(path,genes,wanted)
    work=defaultdict(list)
    for r in rows:
        gid=r["gene_id"]
        if gid=="NA":
            continue
        g=genes[gid]
        matches=[v for tid,v in models.get(gid,[]) if tid==r["transcript_id"]]
        need(len(matches)==1 and not g["pseudogene"] and g["strand"] in {"+","-"},
             f"{gid} · transcript, phase, strand or coding model mismatch / 核对转录本归属、链、相位与 CDS 完整性")
        work[g["seqid"]].append((r,g,matches[0]))
    for chrom,dna in sequences(base/(code+".fna.gz")):
        for r,g,parts in work.pop(chrom,[]):
            need(g["end"]<=len(dna) and sum(b-a+1 for a,b in parts)<=30003,
                 "Gene outside reference or oversized CDS / 坐标越界或 CDS 过长")
            minus=g["strand"]=="-"
            r["cds"]="".join(oriented(dna[a-1:b],minus) for a,b in parts)
            a,b=(g["end"],g["end"]+promoter_bp) if minus else (g["start"]-1-promoter_bp,g["start"]-1)
            r["promoter"]=oriented(dna[max(0,a):b],minus)
            r.update(seqid=chrom,strand=g["strand"],start=g["start"],end=g["end"])
    need(not work, f"{code} · GFF3/FASTA sequence IDs disagree / 序列名称不一致")


def prepare(r,promoter_bp):
    dna=r.get("cds","NA")
    promoter=r.get("promoter","NA")
    pep=r.get("protein","NA")
    stop=None
    reason="eligible"
    if dna=="NA":
        reason="no_cds"
    elif not re.fullmatch("[ACGT]+",dna):
        reason="ambiguous_cds"
    elif len(dna)%3 or len(dna)<6:
        reason="incomplete_codon"
    elif not dna.startswith("ATG"):
        reason="nonstandard_start"
    else:
        protein="".join(CODONS[dna[i:i+3]] for i in range(0,len(dna),3))
        if protein.endswith("*"):
            stop=dna[-3:]
            dna=dna[:-3]
            protein=protein[:-1]
        if "*" in protein:
            reason="internal_stop"
        elif pep!="NA":
            need(pep==protein, f"{r['code']} · translated protein mismatch / CDS 与蛋白不匹配")
    seq=dict(cds=dna,protein=protein) if reason=="eligible" else None
    if not seq:
        state="coding_excluded"
    elif promoter=="NA":
        state="missing"
    elif len(promoter)<promoter_bp:
        state="truncated"
    elif not re.fullmatch("[ACGT]+",promoter[-promoter_bp:]):
        state="ambiguous"
    else:
        state="complete"
        seq["promoter"]=promoter[-promoter_bp:]
    info=dict(seqid=r.get("seqid"),start=r.get("start"),end=r.get("end"),strand=r.get("strand"),
              coding_status=reason,terminal_stop=stop,upstream_status=state,
              upstream_supplied_bp=len(promoter) if promoter!="NA" else None)
    return seq,info
