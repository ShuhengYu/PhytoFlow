"""Desktop checks of every returned alignment, followed by coding and promoter summaries."""
from __future__ import annotations

from collections import Counter, defaultdict
import json
import re

from .hap_variants import differences, promoter_comparison, upstream_differences
from .sequences import alignment, CODONS
from .tools import hash_file, need, save
from .variant_inputs import load
from .variation_stats import diversity, export, save_traits, test_traits

QC="analysis_id locus_id code token gene_id transcript_id seqid start end strand coding_status terminal_stop upstream_status upstream_supplied_bp haplotype protein_group promoter_haplotype"
METRICS="analysis_id locus_id reference n alignment_bp callable_bp excluded_bp segregating_sites multiallelic_sites mean_pairwise_differences pi theta_w tajima_d tajima_status haplotypes variable_columns changes"
CHANGE="locus_id code kind aln_start aln_end ref_start ref_after alt_start ref alt aa_ref aa_alt codon_changes effect"
MARKERS="locus_id aligned_bp reference_bp reference_after reference_base code_order alleles"
MOTIF="locus_id motif_id consensus source code "
UP_CHANGE="locus_id code kind aln_start aln_end ref_offset alt_offset before_offset ref alt status"


def identities(entries,field,prefix):
    freq=Counter(e[field] for e in entries.values() if field in e)
    ordered=sorted(freq,key=lambda s:(-freq[s],s))
    return {s:f"{prefix}{i}" for i,s in enumerate(ordered,1)},freq


def markers(alignment,reference,codes,locus,table,upstream=False):
    out=[]
    rpos=0
    names=list(alignment)
    order=",".join(codes[t] for t in names)
    ref=alignment.get(reference)
    span=len(ref.replace("-","")) if ref and upstream else 0
    for col,values in enumerate(zip(*(alignment[t] for t in names)),1):
        x=ref[col-1] if ref else None
        if x and x!="-":
            rpos+=1
        if len(set(values))<=1:
            continue
        position=(rpos-span-1 if upstream else rpos) if x and x!="-" else None
        row=dict(locus_id=locus,aligned_bp=col,reference_bp=position,
                 reference_after=rpos if x=="-" else None,reference_base=x,
                 code_order=order,alleles="".join(values))
        table.append(row)
        out.append([col,position,row["reference_after"],row["alleles"]])
        need(len(table)<=250000, "Too many variable columns / 请缩小变异位点范围")
    return out


def add_differences(out,extract,alignment,ref,locus,codes):
    if ref not in alignment:
        return None
    before=len(out)
    for t,seq in alignment.items():
        if t!=ref:
            for change in extract(alignment[ref],seq):
                out.append(dict(locus_id=locus,code=codes[t],**{k:v if v!="" else "-" for k,v in change.items()}))
                need(len(out)<=250000,"Too many sequence differences / 请缩小位点范围")
    return len(out)-before


def checked(msa_dir,panel):
    entries=panel["alleles"]
    proteins={k:r["protein"] for k,r in entries.items()}
    cds={k:r["cds"] for k,r in entries.items()}
    aa=alignment(msa_dir/"protein.afa",proteins,proteins)
    bases=alignment(msa_dir/"codons.fa",cds,cds,codons=True)
    for key,seq in bases.items():
        need("".join(CODONS.get(seq[i:i+3],"-") for i in range(0,len(seq),3))==aa[key],
             "Returned codons do not translate to the aligned protein / 回译比对与蛋白不符")
    need(all(set(col)!={"-"} for col in zip(*aa.values())),"Empty alignment column / 比对全为空位")
    promoters={n:r["promoter"] for n,r in entries.items() if "promoter" in r}
    up={}
    if len(promoters)>=2:
        up=alignment(msa_dir/"promoter.afa",promoters,promoters)
        need(all(re.fullmatch("[ACGT-]+",s) for s in up.values()) and
             all(set(col)!={"-"} for col in zip(*up.values())),"Check promoter alignment / 检查上游比对")
    return bases,up


def analyze(root,stats,cancelled):
    base=root/"project";out=root/"outputs"
    selection=json.loads((root/"selection.json").read_bytes())
    need(selection["project_sha256"]=={f.name:hash_file(f) for f in base.iterdir()},
         "Project changed after selection / 项目在选取后改变")
    settings=json.loads((root/"settings.json").read_bytes())
    f=root/"inputs/alignment.json"
    need(hash_file(f)==settings["inputs"][f.name],"Input changed after alignment / 比对输入有变")
    panels=json.loads(f.read_bytes())
    traits=load(base,"traits.tsv","hap_traits") if (base/"traits.tsv").is_file() else []
    motifs=load(base,"motifs.tsv","hap_motifs") if (base/"motifs.tsv").is_file() else []
    by_id=defaultdict(list)
    for r in selection["samples"]:
        by_id[r["analysis_id"]].append(r)
    need(set(panels)==set(by_id), "Locus list mismatch / 位点清单不一致")
    metrics=[];changes=[];marker_list=[];haps=[];motif_counts=[];sites=[];calls=[];kw=[];mw=[]
    upstream_metrics=[];upstream_changes=[];upstream_markers=[];upstream_freq=[]
    for lid,group in by_id.items():
        need(not cancelled(),"Cancelled / 任务已停止")
        panel=panels[lid]
        entries=panel["alleles"]
        ref=panel["reference"]
        aln,up=checked(out/lid,panel)
        codes={r["token"]:r["code"] for r in group}
        locus=group[0]["locus_id"]
        # Group identity is the ungapped coding string, even in repeated regions with ambiguous gap placement.
        labels,freq=identities(entries,"cds","Hap")
        protein_labels,_=identities(entries,"protein","Prot")
        up_labels,up_freq=identities(entries,"promoter","Up")
        assign={}
        for row in group:
            rec=entries.get(row["token"],{})
            dna=rec.get("cds")
            row["haplotype"]=assign[row["code"]]=labels.get(dna)
            row["protein_group"]=protein_labels.get(rec.get("protein"))
            row["promoter_haplotype"]=up_labels.get(rec.get("promoter")) if up else None
        for s,h in labels.items():
            haps.append(dict(locus_id=locus,haplotype=h,observed=freq[s],called=len(entries),frequency=freq[s]/len(entries),
                             codes=",".join(c for c in assign if assign[c]==h),cds_bp=len(s)))
        names=list(aln)
        variable=markers(aln,ref,codes,locus,marker_list)
        n_changed=add_differences(changes,differences,aln,ref,locus,codes)
        metric=dict(analysis_id=lid,locus_id=locus,reference=codes[ref],**diversity(list(aln.values())),
                    haplotypes=len(freq),variable_columns=len(variable),changes=n_changed)
        metrics.append(metric)
        counts,found=promoter_comparison(locus,group,entries,up,ref,motifs)
        motif_counts.extend(counts);sites.extend(found)
        need(len(sites)<=200000, "Too many motif sites / 基序命中过多")
        need(len(mw)+len(freq)*(len(freq)-1)//2*len({t["trait"] for t in traits})<=30000,
             "Too many trait contrasts / 表型比较数超过 30000")
        obs,tests,pairs=test_traits(locus,assign,traits)
        calls.extend(obs);kw.extend(tests);mw.extend(pairs)
        view=dict(kind="haplotype",metric=metric,order=[codes[t] for t in names],
                  samples=[{k:r[k] for k in ("code","haplotype","protein_group","promoter_haplotype","coding_status","upstream_status")} for r in group],
                  variables=variable,upstream=counts,traits=obs,
                  sites=[[s["code"],s["motif_id"],s["start"],s["end"],s["strand"],s["change"]] for s in found])
        if up:
            for seq,h in up_labels.items():
                upstream_freq.append(dict(locus_id=locus,haplotype=h,observed=up_freq[seq],called=len(up),
                                         frequency=up_freq[seq]/len(up),promoter_bp=len(seq),
                                         codes=",".join(r["code"] for r in group if r["promoter_haplotype"]==h)))
            cols=markers(up,ref,codes,locus,upstream_markers,upstream=True)
            um=dict(analysis_id=lid,locus_id=locus,reference=codes[ref] if ref in up else None,
                    **diversity(list(up.values())),haplotypes=len(up_labels),variable_columns=len(cols),
                    changes=add_differences(upstream_changes,upstream_differences,up,ref,locus,codes))
            upstream_metrics.append(um)
            view["promoter"]=dict(metric=um,order=[codes[t] for t in up],variables=cols)
        save(out/(lid+".json"),view)
        need((out/(lid+".json")).stat().st_size<=12*1024**2,"Narrow the locus view / 位点过密，请缩小分析范围")
    export(out,"hap_members",selection["samples"],QC)
    export(out,"hap_diversity",metrics,METRICS)
    export(out,"hap_frequencies",haps,"locus_id haplotype observed called frequency codes cds_bp")
    export(out,"coding_changes",changes,CHANGE)
    export(out,"hap_markers",marker_list,MARKERS)
    if upstream_metrics:
        export(out,"promoter_markers",upstream_markers,MARKERS)
        export(out,"promoter_diversity",upstream_metrics,METRICS)
        export(out,"promoter_changes",upstream_changes,UP_CHANGE)
        export(out,"promoter_frequencies",upstream_freq,"locus_id haplotype observed called frequency codes promoter_bp")
    if traits:
        save_traits(out,calls,kw,mw)
        by_locus=defaultdict(list)
        for t in kw:
            by_locus[t["locus_id"]].append(t)
        for d in metrics:
            path=out/(d["analysis_id"]+".json")
            view=json.loads(path.read_bytes())
            view["omnibus"]=by_locus[d["locus_id"]]
            save(path,view)
            need(path.stat().st_size<=12*1024**2,"Narrow the trait view / 表型过多，请缩小范围")
    if motifs:
        export(out,"motif_comparison",motif_counts,MOTIF+"scanned_bp hits shared gain loss status")
        export(out,"motif_sites",sites,MOTIF+"start end strand match aln_start aln_end alignment_columns change")
    stats.update(mode=selection["mode"],loci=len(metrics),materials=len(next(iter(by_id.values()))),
                 coding_states=dict(Counter(r["coding_status"] for r in selection["samples"])),
                 changes=dict(Counter(r["effect"] for r in changes)),
                 defined_d=sum(r["tajima_d"] is not None for r in metrics),
                 aligned_promoters=len(upstream_metrics),promoter_d=sum(r["tajima_d"] is not None for r in upstream_metrics),
                 promoter_changes=dict(Counter(r["kind"] for r in upstream_changes if r["status"]!="window_edge")),
                 edge_gaps=sum(r["status"]=="window_edge" for r in upstream_changes),
                 motifs=len(motifs),sites=len(sites),traits=len({r["trait"] for r in traits}),
                 kw_tested=sum(r["p"] is not None for r in kw),mw_tested=sum(r["p"] is not None for r in mw))
    save(out/"variation_index.json",dict(task="haplotype",items=[dict(id=r["analysis_id"],label=r["locus_id"]) for r in metrics]))
    save(out/"summary.json",dict(stats=stats,
         coding="One nominated coding allele per accession and locus. Standard genetic code. Exact CDS groups exclude a terminal stop. Changes are relative to the nominated reference. For a multi-base codon, the effect compares whole codons.",
         coordinates="One-based coding and alignment positions. ref_after counts preceding reference bases, possibly zero. A dash is an aligned gap, never a missing accession.",
         diversity="Shared complete A/C/G/T columns only. pi = mean pairwise mismatches per callable base. Tajima D uses polymorphic columns once, n >= 4 and positive variance. No significance or selection claim.",
         upstream="From annotated gene boundary, in transcription orientation, last base -1. Overlapping IUPAC matches, both strands collapsed at the same site. Changes match identical alignment-column footprints and orientation. Sequence candidates only.",
         upstream_variation="Only complete promoters of eligible coding alleles. Separate exact upstream groups and diversity for loci with >=2 complete spans. Negative offsets are relative to the gene. reference_after counts ungapped bases from the upstream window start. Window-edge gaps may reflect clipping. No directional changes if the reference is missing. Trait tests use coding haplotypes only.",
         tests="One phenotype per accession. KW requires >=2 samples for every haplotype. Two-sided MW requires >=2 per compared group. Exact permutation through total 8 (KW) or 12 (MW). Separate BH families over all defined KW and all defined MW. Descriptive, unadjusted for population structure."))
