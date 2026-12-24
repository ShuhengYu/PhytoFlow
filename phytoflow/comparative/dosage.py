"""Locus-resolved evidence, annotation and independent DNA depth; no expression imputation."""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
from itertools import combinations
import io
import json
import math
import re
from typing import Annotated

from pydantic import Field, StringConstraints
from phytoflow.evolution.models import Model
from .contracts import LOCUS_FORMATS
from .pack import asset
from .paralogs import classify, context
from .statistics import associations
from .tools import need

ID = ("accession", "locus_id", "gene_id")
STATES = ("present", "reliable_absence", "unknown", "conflict")
MISSING = {"", "na", "n/a", "nan", "null", ".", "unknown"}
INPUTS = {key:tuple(spec["fields"]) for key,spec in LOCUS_FORMATS.items()}
EXAMPLES = {
    "wrky":{"members":"wrky_reference.tsv", "expression":"linked_cpm.tsv", "deg":"linked_deg.tsv"},
    "flc":{"loci":"loci.tsv"},
    "dosage":{"depth":"depth.tsv","expression":"expression.tsv"},
}


class Analysis(Model):
    # A final tab represents an observed row with an empty last field. Strip only parsed cells.
    inputs: dict[str, Annotated[str, StringConstraints(strip_whitespace=False)]] = Field(default_factory=dict, max_length=5)
    example: str = Field(default="", max_length=16)
    alpha: float = Field(default=.05, gt=0, le=1)
    lfc: float = Field(default=1, ge=0, le=100)
    baseline: int | None = Field(default=None, ge=1, le=100)
    call_tolerance: float = Field(default=.25, ge=0, lt=.5)
    tandem_gap: int = Field(default=10, ge=0, le=200)
    subgenomes: list[str] = Field(default_factory=list,max_length=32)


def missing(v):
    return v is None or str(v).strip().casefold() in MISSING


def number(v, *, minimum=None, maximum=1e100, integer=False):
    if missing(v):
        return None
    try:
        x=float(v)
    except (ValueError,TypeError) as exc:
        raise ValueError(f"Expected numeric value or NA / 非法数值 {str(v)[:40]}") from exc
    need(math.isfinite(x) and (minimum is None or x>=minimum) and abs(x)<=maximum
         and (not integer or x.is_integer()), f"Check value and units / 请核对数值和单位 {str(v)[:40]}")
    if x == 0 and isinstance(v, str):
        # A nonzero measurement below floating-point range is never a measured zero.
        mantissa = v.casefold().split("e", 1)[0]
        need(not re.search(r"[1-9]", mantissa), "Value below numeric range / 非零值小于可表示范围")
    return int(x) if integer else x


def tsv(raw, required=(), limit=120000):
    need(0 < len(raw.encode("utf-8")) <= 48*1024**2, "Supply a nonempty TSV up to 48 MiB")
    reader=csv.reader(io.StringIO(raw.lstrip("\ufeff")),delimiter="\t",strict=True)
    headers=[x.strip() for x in next(reader,[])]
    need(headers and len(set(h.casefold() for h in headers))==len(headers) and len(headers)<=1500
         and all(0<len(h)<=180 and not re.search(r"[\x00-\x1f]",h) for h in headers),
         "Use unique non-empty column names / 请提供不重复的表头")
    need(set(required)<=set(headers), "Missing columns / 缺列 " + ", ".join(sorted(set(required)-set(headers))))
    out=[]
    for i,row in enumerate(reader,2):
        if not row or not any(v.strip() for v in row):
            continue
        need(len(row)==len(headers) and len(out)<limit and all(not re.search(r"[\x00-\x1f]",v) for v in row),
             f"Check TSV row or size limit / 核对列数、控制字符和行数限制 L{i}")
        out.append(dict(zip(headers,(v.strip() for v in row))))
    need(out,"Table has no data / 表格没有数据")
    return out


def identity(row, keys=ID):
    key=tuple(row.get(k) for k in keys)
    need(all(not missing(k) for k in key), "Missing identity / 缺少标识 " + ", ".join(keys))
    return key


def unique(rows, columns):
    seen=set()
    for r in rows:
        key=tuple(r.get(c,"") for c in columns)
        need(key not in seen, "Duplicate key / 键重复 " + " · ".join(key)[:160])
        seen.add(key)


def unique_records(rows, kind):
    spec=LOCUS_FORMATS[kind]
    columns=spec["key"]
    repeat=spec["repeat_key"]
    seen=defaultdict(set)
    for row in rows:
        key=tuple(row[k] for k in columns)
        label=row.get(repeat)
        if seen[key]:
            need(not missing(label) and None not in seen[key] and label not in seen[key],
                 f"Repeated keys require distinct {repeat} / 重复记录需提供可区分的 {repeat}")
        seen[key].add(None if missing(label) else label)


def membership(rows):
    unique(rows,("gene_id",))
    direct=set()
    group=set()
    records=[]
    for row in rows:
        gid,=identity(row,("gene_id",))
        d,g=not missing(row["protein_D"]),not missing(row["protein_G"])
        if d:
            direct.add(gid)
        if g:
            group.add(gid)
        support="both" if d and g else "direct" if d else "orthogroup" if g else "review"
        if row.get("support"):
            need(support==row["support"], "Protein accessions disagree with supplied evidence / 蛋白与证据类型冲突")
        records.append(dict(row,support=support,review=not d or (g and row["protein_G"]!=row["protein_D"])))
    return dict(direct=len(direct),orthogroup=len(group),both=len(direct&group),
                direct_only=sorted(direct-group),group_only=sorted(group-direct)),records


def loci(rows,tandem_gap):
    unique_records(rows,"loci")
    groups=defaultdict(list)
    for row in rows:
        groups[identity(row,ID[:2])].append(row)
        need(row["state"] in STATES, "Unknown locus state / 请核对位点状态")
        if row["state"]=="reliable_absence":
            need(not missing(row.get("source")) and any(not missing(row.get(k)) for k in ("event","evidence")),
                 "A reliable absence needs a cited deletion, replacement or independent assay / 可靠缺失需独立证据")
            need(missing(row["gene_id"]), "Do not attach a present gene to a reliable absence")
        if row["state"]=="present":
            identity(row)
        if not missing(row.get("annotation_copy_count")):
            n=number(row["annotation_copy_count"],minimum=0,integer=True)
            need(row["state"] in ("present","reliable_absence") and ((n>0)==(row["state"]=="present")),
                 "Missing or conflicting annotations need NA / 未知或冲突的注释不能填零")
    summary, duplicates = [],[]
    accessions=set(a for a,_ in groups)
    for (acc,loc),items in groups.items():
        states={r["state"] for r in items}
        state=next(iter(states)) if len(states)==1 else "conflict"
        copies=defaultdict(list)
        for r in items:
            if r["state"]=="present":
                copies[r.get("copy_id") if not missing(r.get("copy_id")) else r["gene_id"]].append(r)
        count=len(copies) if state=="present" else None
        reported={number(row["annotation_copy_count"],minimum=0,integer=True)
                  for row in items if not missing(row.get("annotation_copy_count"))}
        need(len(reported)<=1 and (not reported or next(iter(reported))>=len(copies)),
             "Annotation count and distinct copies disagree / 拷贝数与成员清单不一致")
        if state in {"present","reliable_absence"} and reported:
            # Only an explicit, independently documented absence may carry a zero.
            count=next(iter(reported))
        need(len(duplicates)+len(copies)*(len(copies)-1)//2<=120000, "Too many copy pairs. Narrow the locus panel.")
        for cid,gen in copies.items():
            alleles={r["allele_id"] for r in gen if not missing(r.get("allele_id"))}
            if len(alleles)>1:
                duplicates.append(dict(accession=acc,locus_id=loc,left=cid,right=cid,relation="allelic",
                                       evidence="shared copy_id and distinct allele_id",gene_gap=None))
        for (ka,ga),(kb,gb) in combinations(copies.items(),2):
            a,b=ga[0],gb[0]
            same=not missing(a.get("seqid")) and a.get("seqid")==b.get("seqid")
            ranks=[number(r.get("gene_order"),minimum=1,integer=True) for r in (a,b)]
            block=a.get("synteny_block")
            shared=block if not missing(block) and block==b.get("synteny_block") else None
            screened=all(r.get("synteny_screened")=="yes" and not missing(r.get("seqid")) for r in (a,b))
            mode,evidence,gap=classify(same,ranks,shared,screened,tandem_gap)
            duplicates.append(dict(accession=acc,locus_id=loc,left=ka,right=kb,relation=mode,
                                   evidence=evidence,gene_gap=gap))
        summary.append(dict(accession=acc,locus_id=loc,state=state,annotation_copy_count=count,
                            observed_copy_ids=len(copies) if state=="present" else None,
                            evidence="annotation_copy_count" if count is not None else "unverified"))
    spectrum=[]
    frequencies=defaultdict(Counter)
    for row in summary:
        frequencies[row["locus_id"]][row["state"]]+=1
    for loc,freq in sorted(frequencies.items()):
        no_record=len(accessions)-sum(freq.values())
        spectrum.append(dict(locus_id=loc,detected=freq["present"],total=len(accessions),
                             fraction=f'{freq["present"]}/{len(accessions)}',reliable_absence=freq["reliable_absence"],
                             conflict=freq["conflict"],unknown=freq["unknown"],no_record=no_record))
    return summary,duplicates,spectrum


def depths(rows,settings):
    if rows:
        need({"depth_ratio","log2_ratio"} & set(rows[0]) or {"mean_depth","reference_depth"} <= set(rows[0]),
             "Supply depth_ratio, log2_ratio or matched mean_depth and reference_depth")
    unique(rows,LOCUS_FORMATS["depth"]["key"])
    result={}
    for row in rows:
        key=identity(row)
        labels=[row.get(k,"") for k in ("matrix_type","dosage_basis","evidence","source")]
        need(not any(re.search(r"(?i)(?:^|[^A-Za-z])(?:PAV|presence[/ _-]+absence|binary[/ _-]+(?:calls?|matrix)|二元存在缺失)(?:$|[^A-Za-z])",v)
                     or v.casefold() in {"presence","binary","0/1"} for v in labels),
             "Presence calls cannot establish dose / 二元 PAV 不能作为独立读深证据")
        log=number(row.get("log2_ratio"),maximum=100)
        ratio=number(row.get("depth_ratio"),minimum=0)
        call=number(row.get("copy_number"),minimum=0,integer=True,maximum=100000)
        if ratio is None and log is not None:
            ratio=2.**log
        elif ratio is not None and log is not None:
            need(ratio > 0 and math.isclose(2.**log,ratio,rel_tol=1e-3), "Depth and log2 ratios disagree")
        mean=number(row.get("mean_depth"),minimum=0)
        ref=number(row.get("reference_depth"),minimum=0)
        if mean is not None and ref is not None:
            need(ref>0, "Mean depth needs a positive matched reference depth")
            derived=mean/ref
            need(math.isfinite(derived) and derived<=1e100 and (mean==0 or derived>0), "Check depth scale")
            if ratio is None:
                ratio=derived
            else:
                need(math.isclose(derived,ratio,rel_tol=1e-3), "Depth and matched means disagree")
        if log is None and ratio:
            log=math.log2(ratio)
        basis="reported" if call is not None else "unresolved"
        if call is None and ratio is not None and settings.baseline is not None:
            raw=settings.baseline*ratio
            need(raw<=100000, "Check coverage and baseline before calling a copy number")
            if abs(round(raw)-raw)<=settings.call_tolerance:
                call=round(raw)
                basis="explicit_baseline"
        if call is not None:
            need(not missing(row.get("source")) and row["source"].casefold()!="unknown" and ratio is not None,
                 "A depth call requires an independent ratio and source / 剂量需独立深度比及来源")
        result[key]=dict(row,copy_number=call,depth_ratio=ratio,log2_ratio=log,call_basis=basis,
                         evidence="depth_supported_cnv" if ratio is not None and not missing(row.get("source")) else "unverified",
                         direction="unresolved" if call is None or settings.baseline is None else
                         "reference" if call==settings.baseline else "gain" if call>settings.baseline else "loss")
    return result


def expressions(rows,depth):
    unique_records(rows,"expression")
    linked=[]
    for row in rows:
        key=identity(row)
        assay=depth.get(key,{})
        unit=row["unit"]
        need(unit in ("TPM","CPM"), "TPM or CPM required / 须明确区分 TPM 和 CPM")
        for k in ("subgenome","generation","line","transcript_id"):
            if k in assay and k in row:
                need(row[k]==assay[k], f"Mismatch in {k} for {'/'.join(key)}")
        value=number(row["expression"], minimum=0)
        need(not missing(row["condition"]) and not missing(row["tissue"]), "Specify tissue and condition")
        fields=dict(row,expression=value,copy_number=assay.get("copy_number"),depth_ratio=assay.get("depth_ratio"),
                    log2_ratio=assay.get("log2_ratio"),generation=row.get("generation") or assay.get("generation",""),
                    line=row.get("line") or assay.get("line",""),depth_source=assay.get("source",""),
                    wgs_file=assay.get("wgs_file","NA"),wgs_row=assay.get("wgs_row","NA"),
                    evidence=assay.get("evidence","unverified"))
        for name in ("line","generation"):
            if missing(fields[name]):
                fields[name]=""
        fields["paired"]=value is not None and fields["copy_number"] is not None
        linked.append(fields)
    return linked


def bias_labels(rows,expected=()):
    identities={}
    for r in rows:
        label=r["subgenome"]
        if missing(label) or label.casefold()=="unknown":
            continue
        key=tuple(r.get(k,"") for k in ID)
        need(identities.setdefault(key,label)==label,"Inconsistent subgenome for a gene / 同一基因的亚基因组标签不一致")
    found=set(identities.values())
    labels=list(expected) if expected else sorted(found)
    need(not expected or len(labels)>=2,"Declare at least two subgenomes / 请至少声明两个亚基因组")
    need(len(labels)<=32 and len({s.casefold() for s in labels})==len(labels) and
         all(not missing(s) and s.casefold()!="unknown" and not re.search(r"[\x00-\x1f\x7f,]",s)
             and not s.startswith(("=","+","-","@")) and len(s)<=80 for s in labels),
         "Use distinct subgenome labels / 亚基因组标签重复或无效")
    need(found<=set(labels),"Subgenome outside declared set / 发现未声明的亚基因组 " + ", ".join(sorted(found-set(labels))[:5]))
    return labels


def bias(rows,expected=()):
    """Keep one record per stratum. Expression and dosage have separate denominators."""
    labels=bias_labels(rows,expected)
    if not labels:
        return []
    strata=("accession","locus_id","sample_id","generation","line","tissue","condition","unit")
    by=defaultdict(lambda:defaultdict(list))
    for r in rows:
        by[tuple(r.get(k,"") for k in strata)][r["subgenome"]].append(r)
    need(len(by)*len(labels)<=400000, "Narrow the subgenome panel / 请缩小亚基因组组合范围")
    output=[]
    for key,sides in by.items():
        unique_sides=(len(labels)>=2 and set(sides)==set(labels) and all(len(s)==1 for s in sides.values()))
        rows_by_side=[sides[s][0] if len(sides.get(s,()))==1 else {} for s in labels]
        values=[r.get("expression") for r in rows_by_side]
        copies=[r.get("copy_number") for r in rows_by_side]
        total=sum(values) if unique_sides and None not in values else None
        dose=sum(copies) if unique_sides and None not in copies else None
        rec=dict(zip(strata,key))
        rec.update(status="incomplete_or_ambiguous" if total is None else "measured" if total else
                   "both_zero" if len(labels)==2 else "all_zero",
                   dose_status="incomplete_or_ambiguous" if dose is None else "measured" if dose else "all_zero",
                   expression_total=total,dose_total=dose)
        for i,(sub,v,d) in enumerate(zip(labels,values,copies),1):
            share=v/total if total else None
            fraction=d/dose if dose else None
            rec[f"sub{i}"]=sub
            rec[f"expression_{i}"]=v
            rec[f"expression_share_{i}"]=share
            rec[f"dose_{i}"]=d
            rec[f"dose_share_{i}"]=fraction
            rec[f"share_difference_{i}"]=share-fraction if share is not None and fraction is not None else None
        if len(labels)==2:
            rec.update(share_difference=rec["share_difference_1"],
                       expression_share_contrast=(values[0]-values[1])/total if total else None,
                       log2_sub1_sub2=math.log2(values[0])-math.log2(values[1]) if unique_sides and all(values) else None)
            # Preserve existing A/C exports for users of the earlier schema.
            if labels==["A","C"]:
                rec.update(A=values[0],C=values[1],A_share=rec["expression_share_1"],
                           dose_A_share=rec["dose_share_1"],log2_A_C=rec["log2_sub1_sub2"])
        output.append(rec)
    return output


def calls(rows,linked,req):
    unique(rows,LOCUS_FORMATS["deg"]["key"])
    matches=defaultdict(list)
    for r in linked:
        matches[identity(r)].append(r)
    output=[]
    for r in rows:
        key=identity(r)
        identity(r,("workflow","contrast"))
        fc=number(r["log2FoldChange"])
        padj=number(r["padj"],minimum=0,maximum=1)
        original=r.get("de_status","")
        untested=fc is None or padj is None
        if not missing(original):
            need((original.casefold()=="ok")== (not untested), "Inconsistent de_status / 检验状态与数据不符")
        state="untested" if untested else "other"
        if not untested and padj<req.alpha and abs(fc)>=req.lfc and fc!=0:
            state="up" if fc>0 else "down"
        output.append(dict(r,log2FoldChange=fc,padj=padj,state=state,
                           linked_samples=sum(m["expression"] is not None for m in matches[key]),
                           linked_units=",".join(sorted({m["unit"] for m in matches[key]}))))
    return output


def source_tables(req):
    need(bool(req.example) != bool(req.inputs), "Use one example or submit data tables / 请选示例或载入自己的数据表")
    if req.example:
        need(req.example in EXAMPLES, "Unknown example")
        return {key:asset(f).read_text(encoding="utf-8-sig") for key,f in EXAMPLES[req.example].items()}
    need(set(req.inputs)<=set(INPUTS), "Unexpected table")
    return req.inputs


def analyze(req):
    raw=source_tables(req)
    try:
        data={k:tsv(v,INPUTS[k]) for k,v in raw.items()}
    except csv.Error as exc:
        raise ValueError("Invalid TSV formatting / 表格分隔符或引号异常") from exc
    tables={}
    summary={}
    if "members" in data:
        summary["membership"],tables["members"]=membership(data["members"])
        if req.example=="wrky":
            summary["paralog_context"],tables["reference_pairs"]=context(data["members"],req.tandem_gap)
    if "loci" in data:
        annotations,duplications,spectrum=loci(data["loci"],req.tandem_gap)
        tables.update(loci=data["loci"],annotation=annotations,duplications=duplications,spectrum=spectrum)
        summary["detection"]=spectrum
    depth=depths(data.get("depth",[]),req)
    if depth:
        tables["depth"]=list(depth.values())
        summary["depth"]=dict(records=len(depth), missing_ratio=sum(r["depth_ratio"] is None for r in depth.values()),
                              reported=sum(r["call_basis"]=="reported" for r in depth.values()),
                              inferred=sum(r["call_basis"]=="explicit_baseline" for r in depth.values()),
                              unresolved=sum(r["copy_number"] is None for r in depth.values()))
    linked=expressions(data.get("expression",[]),depth)
    need(not req.subgenomes or linked,"Subgenome comparison needs expression / 亚基因组对比需要表达表")
    if linked:
        tables["expression"]=linked
        labels=bias_labels(linked,req.subgenomes)
        tables["bias"]=bias(linked,req.subgenomes)
        summary["bias"]=dict(labels=labels,declared=bool(req.subgenomes),
                             unlabelled=sum(r["subgenome"] not in labels for r in linked),
                             strata=len(tables["bias"]),
                             expression=dict(Counter(r["status"] for r in tables["bias"])),
                             dose=dict(Counter(r["dose_status"] for r in tables["bias"])),
                             method="One member per subgenome in each stratum. Separate measured denominators. "
                                    "Each share difference is expression share minus dose share. No pseudocounts. "
                                    "Automatic labels cover observed subgenomes only.")
        summary["expression"]=dict(records=len(linked), paired=sum(r["paired"] for r in linked),
                                   missing=sum(r["expression"] is None for r in linked),
                                   measured_zero=sum(r["expression"]==0 for r in linked),
                                   units=sorted({r["unit"] for r in linked}))
    if depth and linked:
        all_keys={identity(r) for r in linked}
        tables["unmatched_depth"]=[row for key,row in depth.items() if key not in all_keys]
        estimates,mw=associations(linked)
        tables["tests"],tables["pairwise"]=estimates,mw
        summary["inference"]=dict(strata=len(estimates), n_max=max((r["n"] for r in estimates),default=0),
                                  correlations=sum(r["spearman"] is not None for r in estimates),
                                  groups=sum(r["kruskal"] is not None for r in estimates),pairwise=len(mw),
                                  unmatched_depth=len(tables["unmatched_depth"]),
                                  method="Two-sided permutation correlations and permutation Kruskal–Wallis for n≤8. "
                                         "Exact rank permutations for Mann–Whitney when pair n≤12. "
                                         "BH separately by test across all defined strata or contrasts.",
                                  scaling="Compare through-origin and constant fits for positive doses. "
                                          "Smaller RMSE is descriptive, not mechanistic evidence.")
    if "deg" in data:
        tables["deg"]=calls(data["deg"],linked,req)
        summary["differential"]=dict(Counter(r["state"] for r in tables["deg"]))
    if depth or linked or "deg" in data:
        # A locus count is not a gene-level dosage. Only attach it to named,
        # matching members, retaining both evidence channels independently.
        annotation={(r["accession"],r["locus_id"]):r for r in tables.get("annotation",[])}
        mapped={}
        for row in data.get("loci",[]):
            if not missing(row.get("gene_id")):
                key=identity(row)
                mapped[key]=annotation[key[:2]]
                if key in depth:
                    need(depth[key]["subgenome"]==row["subgenome"],"Depth and annotation subgenomes disagree")
        genes=set(depth)|set(mapped)
        by_key=defaultdict(list)
        for row in linked:
            key=identity(row)
            by_key[key].append(row)
            genes.add(key)
        assessed=defaultdict(dict)
        named=[]
        for r in tables.get("deg",[]):
            key=identity(r)
            genes.add(key)
            label=(r["workflow"],r["contrast"])
            if label not in named:
                named.append(label)
            assessed[key][label]=r["state"]
        need(len(named)<=120 and len(named)*len(genes)<=3000000, "Narrow the set of contrasts")
        need(len({f"{w} / {c}" for w,c in named})==len(named), "Use distinct workflow and contrast labels")
        table=[]
        for key in sorted(genes):
            x=by_key[key]
            states={f"{w} / {c}":assessed[key].get((w,c),"absent") for w,c in named}
            assay=depth.get(key,{})
            annot=mapped.get(key,{})
            table.append(dict(**dict(zip(ID,key)),
                              locus_state=annot.get("state"),
                              annotation_copy_count=annot.get("annotation_copy_count"),
                              annotation_evidence=annot.get("evidence","unverified"),
                              copy_number=assay.get("copy_number"),
                              depth_ratio=assay.get("depth_ratio"),
                              depth_evidence=assay.get("evidence","unverified"),
                              measured_TPM_samples=sum(r["unit"]=="TPM" and r["expression"] is not None for r in x),
                              measured_CPM_samples=sum(r["unit"]=="CPM" and r["expression"] is not None for r in x),
                              **states))
        tables["linkage"]=table
    return dict(tables={k:v for k,v in tables.items() if v},summary=summary,
                parameters=req.model_dump(exclude={"inputs"}),sources=raw)
