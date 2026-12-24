"""Identical contracts for the format inspector and comparative project import."""
from __future__ import annotations

import math
from pathlib import Path
import re

from .contracts import SCHEMA
from .locus_io import clean
from .sequences import AA, DNA, NAME
from .tools import need

LIMITS = {"hap_targets": 2000, "hap_sequences": 2000, "hap_motifs": 64, "hap_traits": 10000,
          "sv_targets": 50000, "sv_genotypes": 350000, "sv_expression": 350000}
FORMATS = set(LIMITS) | {"sv_vcf", "sv_bed"}
REFERENCE = re.compile(r"(?:https?://[a-z0-9.-]+\.[a-z]{2,}(?::[0-9]+)?/[^\s<>]+|(?:doi:\s*)?10\.\d{4,9}/\S+|PMID:\s*[1-9]\d{3,9})",re.I)
GT = re.compile(r"[01.](?:[/|][01.]){0,31}")


def call(gt):
    """Biallelic, any ploidy. Never use a partial, uncalled or absent genotype as reference."""
    if gt=="NA":
        return "unknown"
    need(GT.fullmatch(gt), "Expected biallelic GT / 仅接受双等位 GT " + gt[:40])
    if "." in gt:
        return "unknown"
    return "carrier" if "1" in gt else "reference"


def measured(s, nonnegative):
    if s=="NA":
        return None
    need(re.fullmatch(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?",s) and len(s)<=64,
         "Use a number or NA / 数值或 NA")
    v=float(s)
    need(math.isfinite(v) and abs(v)<=1e50 and (not nonnegative or v>=0)
         and (v!=0 or not re.search(r"[1-9]",s.lower().split("e")[0])),
         "Check measurement range / 数值越界")
    return v


def parse_table(kind, raw):
    spec=SCHEMA[kind]
    lines=iter(raw.removeprefix("\ufeff").splitlines())
    fields=next(lines,"").split("\t")
    required=set(spec["fields"])
    need(len(fields)==len(set(fields)) and required<=set(fields)<=required|set(spec.get("optional",[])),
         f"{kind} · check required, duplicate or extra columns / 核对表头 " + ", ".join(spec["fields"]))
    rows=[]
    seen=set()
    genes=set()
    transcripts=set()
    traits={}
    for i,line in enumerate(lines,2):
        cells=line.split("\t")
        need(len(rows)<LIMITS[kind] and len(cells)==len(fields) and
             all(s and s==s.strip() and not re.search(r"[\x00-\x1f\x7f]",s) for s in cells),
             f"{kind} L{i} · row limit, blank cell or wrong field count / 行数超限、空白或列数错误")
        r=dict(zip(fields,cells))
        key=tuple(r[k] for k in spec["key"])
        need(key not in seen, f"{kind} L{i} · duplicate key / 标识重复")
        seen.add(key)
        for k,v in r.items():
            if k in ("cds","protein","promoter","gt","value"):
                continue
            if k in {"gene_id","transcript_id"} and kind in {"hap_targets","hap_sequences"} and v=="NA":
                continue
            clean(v)
        if "code" in r:
            need(NAME.fullmatch(r["code"]),f"L{i} · check code / 材料代码不合法")
        if kind in {"hap_targets","hap_sequences"}:
            missing=r["gene_id"]=="NA"
            need(missing==(r["transcript_id"]=="NA"), "Specify both gene and transcript or two NA / 同时给出基因与转录本或均填 NA")
            if not missing:
                gene=(r["code"],r["gene_id"])
                need(gene not in genes, "A gene cannot represent multiple loci / 同一基因不能指派给多个位点")
                genes.add(gene)
                tid=(r["code"],r["transcript_id"])
                need(tid not in transcripts,"A transcript cannot represent multiple loci / 同一转录本不能指派给多个位点")
                transcripts.add(tid)
            if kind=="hap_sequences":
                for k,limit,alphabet in (("cds",30003,DNA),("protein",10001,AA),("promoter",2000,DNA)):
                    val=r.get(k,"NA")
                    if val=="NA":
                        continue
                    need(not missing and val.isascii() and len(val)<=limit,
                         f"L{i} · missing gene, invalid or oversized {k} / 序列字段或所属基因有误")
                    v=val.upper()
                    if k=="protein":
                        v=v.removesuffix("*")
                    need(alphabet.fullmatch(v), f"L{i} · check {k} alphabet / 序列字符有误")
                    r[k]=v
                need(r.get("protein","NA")=="NA" or r["cds"]!="NA","Protein requires CDS / 蛋白需要对应 CDS")
        elif kind=="hap_motifs":
            motif=r["consensus"].upper()
            need(r["consensus"].isascii() and DNA.fullmatch(motif) and 4<=len(motif)<=40 and
                 sum(b!="N" for b in motif)>=3, "Supply a specific 4–40 bp IUPAC DNA motif / 核对基序长度与字母")
            need(REFERENCE.fullmatch(r["source"]), "Cite a URL, DOI or PMID for each motif / 每个基序必须注明网址、DOI 或 PMID")
            r["consensus"]=motif
        elif kind=="hap_traits":
            info=(r["unit"],r["source"])
            need(traits.setdefault(r["trait"],info)==info and len(traits)<=30,
                 "One unit and source per trait, at most 30 traits / 每性状一个单位和来源，最多 30 个性状")
            measured(r["value"],False)
        elif kind=="sv_genotypes":
            call(r["gt"])
        elif kind=="sv_expression":
            need(r["unit"] in {"TPM","CPM","normalized_count"},"Use TPM, CPM or normalized_count / 只接受标明单位的标准化表达量")
            measured(r["value"],True)
        rows.append(r)
    need(rows,kind+" · no records / 表格为空")
    return fields,rows


def load(folder:Path, name:str, kind:str):
    f=folder/name
    need(0<f.stat().st_size<=48*1024**2,"TSV empty or over 48 MiB / 表格为空或超过 48 MiB")
    return parse_table(kind,f.read_text(encoding="utf-8-sig"))[1]


def check(kind, raw):
    if kind in ("sv_vcf","sv_bed"):
        from .sv_io import records
        n=sum(1 for _ in records(iter(raw.removeprefix("\ufeff").splitlines()),kind,{}))
        return n,SCHEMA[kind]["fields"]
    header, rows=parse_table(kind,raw)
    return len(rows),header
