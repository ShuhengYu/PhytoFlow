"""Local gene-order anchors. A missing homology label is never an insertion/deletion call."""
from __future__ import annotations

from collections import Counter, defaultdict
from itertools import combinations
from html import escape
import json

from .locus_io import read_genes
from .sequences import read_table, table
from .tools import need, save


def ordered_pairs(a,b):
    """LCS of unambiguous ordered flank group labels. Index 0 is closest to the target."""
    pos={g:j for j,g in enumerate(b)}
    paths=[]
    for i,g in enumerate(a):
        if g in pos:
            j=pos[g]
            prefix=max((p for p in paths if p[-1][1]<j),key=len,default=[])
            paths.append(prefix+[(i,j,g)])
    return max(paths,key=len,default=[])


def evaluate(left,right,minimum):
    def sides(site):
        result={-1:[],1:[]}
        for sign in (-1,1):
            for gene in sorted(site["genes"],key=lambda x:abs(x["offset"])):
                if gene["offset"]*sign>0 and gene["support"]=="unique":
                    result[sign].append(gene)
        return result
    a,b=sides(left),sides(right)
    def match(orientation):
        pairs=[]
        for sign in (-1,1):
            x,y=a[sign],b[sign*orientation]
            for i,j,group in ordered_pairs([g["group_id"] for g in x],[g["group_id"] for g in y]):
                pairs.append((x[i],y[j],group))
        return pairs
    forward,reverse=match(1),match(-1)
    links=forward if len(forward)>=len(reverse) else reverse
    upstream=sum(x["offset"]<0 for x,_,_ in links)
    downstream=len(links)-upstream
    labels={x["group_id"] for side in (*a.values(),*b.values()) for x in side}
    informative=all(a.values()) and all(b.values())
    direction=("unresolved" if len(forward)==len(reverse) else
               "forward" if len(forward)>len(reverse) else "reverse")
    supported=informative and direction!="unresolved" and min(upstream,downstream)>=minimum
    score=len(links)/len(labels) if informative and labels else None
    def unpaired(site,other):
        # A censored or incompletely mapped counterpart cannot rule out a match.
        if not supported or other["boundary"] or other["missing_groups"]:
            return None
        their={g["group_id"] for g in other["genes"] if g["support"]!="unknown"}
        return [g["gene_id"] for g in site["genes"] if g["offset"] and
                g["support"]=="unique" and g["group_id"] not in their]
    xonly,yonly=unpaired(left,right),unpaired(right,left)
    note=("insufficient_homology" if not informative else "ambiguous_orientation" if direction=="unresolved"
          else "one_sided_or_broken" if not supported else "supported")
    return dict(left=left["id"],right=right["id"],family=left["family"],
                direction=direction,forward=len(forward),reverse=len(reverse),upstream=upstream,downstream=downstream,
                ordered_share=score,unique_union=len(labels),left_unpaired=xonly,right_unpaired=yonly,
                status=note,eligible=supported,links=links if supported else [])


def group_sites(sites,pairs):
    # Mutual unique best per accession, then complete linkage with consistent orientations.
    # This prevents an ambiguous copy bridging two distinct paralogs.
    by_id={s["id"]:s for s in sites}
    choices=defaultdict(list)
    for p in pairs:
        if p["eligible"]:
            for x,y in [(p["left"],p["right"]),(p["right"],p["left"])]:
                choices[x,by_id[y]["code"]].append(p)
    def score(p):
        return (p["ordered_share"],p["upstream"]+p["downstream"])
    wins=Counter()
    for options in choices.values():
        high=max(map(score,options))
        top=[p for p in options if score(p)==high]
        if len(top)==1:
            wins[top[0]["left"],top[0]["right"]]+=1
    edges={}
    for p in pairs:
        a,b=p["left"],p["right"]
        if p["eligible"] and wins[a,b]==2:
            edges[frozenset((a,b))]=1 if p["direction"]=="forward" else -1
        elif p["eligible"]:
            p["status"]="ambiguous_or_secondary_copy"
    clusters={s["id"]:{s["id"]:1} for s in sites}
    for p in sorted((p for p in pairs if p["status"]=="supported"),key=score,reverse=True):
        a,b=p["left"],p["right"]
        l,r=clusters[a],clusters[b]
        if l is r:
            continue
        multiplier=l[a]*r[b]*edges[frozenset((a,b))]
        if all(edges.get(frozenset((x,y)))==vx*vy*multiplier for x,vx in l.items() for y,vy in r.items()):
            l.update({y:v*multiplier for y,v in r.items()})
            for y in r:
                clusters[y]=l
        else:
            p["status"]="inconsistent_cluster"
    groups=[]
    for s in sites:
        c=clusters[s["id"]]
        if s["id"]!=min(c):
            continue
        label=f"L{len(groups)+1:04d}"
        group=[by_id[k] for k in sorted(c)]
        for g in group:
            g.update(locus_id=label,anchor_status="anchored" if len(c)>1 else "unresolved",
                     orientation=("forward" if c[g["id"]]==c[s["id"]] else "reverse") if len(c)>1 else "unknown")
        groups.append(group)
    return groups


def annotate_strands(sites, pairs):
    """Compare the target strand with the inferred flank order after clustering.

    A short rearrangement can flip a target while the flanking genes still run
    forward. Strand labels never contribute to anchor selection.
    """
    by_id = {s["id"]: s for s in sites}
    comparisons = defaultdict(set)
    for pair in pairs:
        left, right = (by_id[pair[side]] for side in ("left", "right"))
        pair["target_strands"] = pair["strand_vs_flanks"] = "unknown"
        if left["strand"] not in {"+", "-"} or right["strand"] not in {"+", "-"}:
            continue
        same = left["strand"] == right["strand"]
        pair["target_strands"] = "same" if same else "opposite"
        if (left["locus_id"] != right["locus_id"] or pair["status"] != "supported"
                or pair["direction"] not in {"forward", "reverse"}
                or left["target_group"] != right["target_group"]
                or any(s["genes"][s["left"]]["support"] != "unique" for s in (left, right))):
            continue
        consistent = same == (pair["direction"] == "forward")
        verdict = "concordant" if consistent else "discordant"
        pair["strand_vs_flanks"] = verdict
        for site in (left, right):
            comparisons[site["id"]].add(verdict)
    for site in sites:
        values = comparisons[site["id"]]
        site["strand_vs_flanks"] = "mixed" if len(values) > 1 else next(iter(values), "unknown")


def diagram(group,pairs,k):
    """One static vector view, also used directly in the interactive inspector."""
    index={s["id"]:i for i,s in enumerate(group)}
    w,h=max(880,224+(2*k+1)*34),160+len(group)*88
    step=(w-206)/(2*k+1)
    def x(offset):
        return 170+(k+.5+offset)*step
    def y(s):
        return 104+88*index[s]
    text=lambda s:escape(str(s),quote=True)
    title=group[0]["locus_id"]+" · "+group[0]["family"][:36]
    xml=[f'<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-label="{text(title)}" viewBox="0 0 {w} {h}" width="{w}" height="{h}" font-family="Arial, sans-serif">',
         f'<rect width="{w}" height="{h}" rx="12" fill="#f8faf8"/>',
         f'<text x="24" y="31" font-size="18" font-weight="bold" fill="#133932">{text(title)}</text>',
         f'<text x="24" y="54" font-size="12" fill="#455f59">Gene rank · ±{k} · {len(group)} material(s) · not to physical scale</text>']
    for pair in pairs:
        a,b=pair["left"],pair["right"]
        if a not in index or b not in index or abs(index[a]-index[b])!=1:
            continue
        col="#c76b52" if pair["direction"]=="reverse" else "#468c85"
        for p,q,name in pair["links"]:
            x0,x1=x(p["offset"]),x(q["offset"])
            y0,y1=y(a)+8,y(b)-8
            m=(y0+y1)/2
            xml.append(f'<path d="M{x0:.2f} {y0} C{x0:.2f} {m} {x1:.2f} {m} {x1:.2f} {y1}" '
                       f'fill="none" stroke="{col}" opacity=".35" stroke-width="5" data-hog="{text(name)}"><title>{text(name)}</title></path>')
    for s in group:
        cy=y(s["id"])
        mismatch=s["strand_vs_flanks"] in ("discordant","mixed")
        xml.append(f'<text x="24" y="{cy}" font-size="14" font-weight="bold" fill="#173b36">{text(s["code"])}</text>')
        xml.append(f'<text x="24" y="{cy+17}" font-size="11" fill="#516762">{text(s["orientation"])}</text>')
        xml.append(f'<path d="M170 {cy}H{w-36}" stroke="#afc9c3"/>')
        for sign,n in ((-1,s["left"]),(1,s["right"])):
            if n<k:
                edge=x(sign*(n+.5))
                xml.append(f'<path d="M{edge:.2f} {cy-12}v24" stroke="#c76b52" stroke-width="2" stroke-dasharray="4 2"><title>Contig boundary</title></path>')
        for g in s["genes"]:
            off=g["offset"]
            cx=x(off)
            radius=step*.39
            col=("#9a345f" if not off and mismatch else "#144e44" if not off else "#879391" if g["support"]=="unknown" else
                 "#ae6941" if g["tandem"] else "#8c71ab" if g["support"]=="repeated" else
                 "#d4a544" if g.get("unpaired") else "#53a497")
            sign=1 if g["strand"]=="+" else -1 if g["strand"]=="-" else 0
            tail=cx-(sign or 1)*radius
            nose=cx+(sign or 1)*radius
            tip=nose-sign*min(radius*.62,7)
            shape=f'M{tail:.2f} {cy-8} H{tip:.2f} L{nose:.2f} {cy} L{tip:.2f} {cy+8} H{tail:.2f}Z'
            desc=f'{s["accession"]} · {g["gene_id"]} · {g["seqid"]}:{g["start"]}-{g["end"]} ({g["strand"]}) · {g["group_id"]} · {g["support"]}'
            xml.append(f'<path d="{shape}" fill="{col}" tabindex="0" role="button" aria-label="{text(desc)}" '
                       f'data-site="{text(s["id"])}" data-gene="{text(g["gene_id"])}" data-hog="{text(g["group_id"])}"><title>{text(desc)}</title></path>')
            if off in (-k,0,k):
                tick = f"{off:+d}" if off else "0"
                xml.append(f'<text x="{cx:.2f}" y="{cy-15}" font-size="10" text-anchor="middle" fill="#425a56">{tick}</text>')
        gene=s["gene_id"]
        xml.append(f'<text x="{x(0):.2f}" y="{cy+28}" text-anchor="middle" fill="#133932" font-size="11">{text(gene[:38])}</text>')
    legends=[("#144e44","target"),("#53a497","mapped"),("#879391","unmapped"),("#ae6941","tandem?"),
             ("#8c71ab","repeated"),("#d4a544","unpaired"),("#c76b52","reversed"),("#9a345f","strand mismatch")]
    for n,(color,label) in enumerate(legends):
        xx=24+n*min(125,(w-78)//len(legends))
        xml.append(f'<circle cx="{xx}" cy="{h-30}" r="5" fill="{color}"/><text x="{xx+10}" y="{h-26}" font-size="12" fill="#304c46">{label}</text>')
    return "".join(xml)+"</svg>"


def micro(root,settings,cancelled):
    inputs=root/"inputs"
    out=root/"outputs"
    out.mkdir()
    info=json.loads((inputs/"project.json").read_bytes())
    need(info["format"]=="phytoflow.micro/1","Wrong micro-synteny project")
    k,minimum=settings["flank_genes"],settings["flank_support"]
    targets=defaultdict(list)
    mapping=defaultdict(dict)
    for r in read_table(inputs/"targets.tsv"):
        targets[r["code"]].append(r)
    for r in read_table(inputs/"homology.tsv"):
        mapping[r["code"]][r["gene_id"]]=r["group_id"]
    sites=[]
    for taxon in info["species"]:
        code=taxon["code"]
        genes,by_chr=read_genes(inputs/(code+".gff.gz"))
        need(not cancelled(),"Cancelled / 已取消")
        lookup=mapping[code]
        need(lookup.keys()<=genes.keys(),f"Unknown homology gene ID / 同源表基因 ID 不存在 {code}")
        for target in sorted(targets[code],key=lambda r:r["gene_id"]):
            gid=target["gene_id"]
            need(gid in genes and gid in lookup, "Target needs a GFF3 gene and homology assignment / 目标基因未匹配 "+gid)
            g=genes[gid]
            chrom=by_chr[g["seqid"]]
            index=g["rank"]
            ids=chrom[max(0,index-k):index+k+1]
            counts=Counter(lookup[q] for q in ids if q in lookup)
            window=[]
            for pos,q in enumerate(ids):
                label=lookup.get(q)
                offset=genes[q]["rank"]-index
                tandem=label is not None and any(0<=j<len(ids) and lookup.get(ids[j])==label for j in (pos-1,pos+1))
                support="unknown" if label is None else "unique" if counts[label]==1 else "repeated"
                window.append(dict(**genes[q],offset=offset,group_id=label or "NA",support=support,
                                   tandem=tandem if label is not None else None,unpaired=None))
            sites.append(dict(id=f"S{len(sites)+1:04d}",code=code,accession=taxon["accession"],family=target["family"],
                              gene_id=gid,seqid=g["seqid"],start=g["start"],end=g["end"],strand=g["strand"],
                              target_group=lookup[gid],left=min(index,k),right=min(len(chrom)-1-index,k),
                              missing_groups=sum(w["support"]=="unknown" for w in window),
                              boundary=len(ids)<2*k+1,tandem_candidate=any(w["tandem"] and w["offset"]==0 for w in window),
                              genes=window))
    eligible=[(a,b) for a,b in combinations(sites,2) if a["family"]==b["family"] and a["code"]!=b["code"]]
    need(eligible and len(eligible)<=25000, "Select shared families and ≤25,000 candidate pairs / 请核对共同家族或缩小配对范围")
    pairs=[]
    for i,(a,b) in enumerate(eligible):
        if i%100==0:
            need(not cancelled(),"Cancelled / 已取消")
        pairs.append(evaluate(a,b,minimum))
    groups=group_sites(sites,pairs)
    annotate_strands(sites,pairs)
    lookup={s["id"]:s for s in sites}
    links=[]
    for p in pairs:
        a,b=lookup[p["left"]],lookup[p["right"]]
        if a["locus_id"]==b["locus_id"]:
            for site,items in ((a,p["left_unpaired"]),(b,p["right_unpaired"])):
                for g in site["genes"]:
                    if items is not None and g["support"]=="unique" and g["offset"]:
                        g["unpaired"]=bool(g["unpaired"] or g["gene_id"] in items)
            for l,r,gid in p["links"]:
                links.append(dict(locus_id=a["locus_id"],left=a["id"],right=b["id"],group_id=gid,
                                  left_gene=l["gene_id"],right_gene=r["gene_id"],left_offset=l["offset"],
                                  right_offset=r["offset"],direction=p["direction"]))
    table(out/"sites.tsv",[{k:v for k,v in s.items() if k!="genes"} for s in sites])
    table(out/"flanks.tsv",[dict(site=s["id"],locus_id=s["locus_id"],code=s["code"],
                                  **{key:("NA" if v is None else v) for key,v in g.items()})
                            for s in sites for g in s["genes"]])
    table(out/"micro_links.tsv",links,
          "locus_id left right group_id left_gene right_gene left_offset right_offset direction".split())
    table(out/"micro_pairs.tsv",[{k:("NA" if v is None else json.dumps(v,ensure_ascii=False) if isinstance(v,list) else v)
                                   for k,v in p.items() if k!="links"} for p in pairs])
    gallery=[]
    for group in groups:
        label=group[0]["locus_id"]
        svg=diagram(group,pairs,k)
        (out/(label+".svg")).write_text(svg,encoding="utf-8")
        save(out/(label+".json"),group)
        strand_states={s["strand_vs_flanks"] for s in group}
        if len(strand_states)==1:
            strand_state=next(iter(strand_states))
        elif strand_states & {"discordant", "mixed"}:
            strand_state="mixed"
        else:
            strand_state="unknown"
        gallery.append(dict(id=label,family=group[0]["family"],target=group[0]["gene_id"],
                            strand_vs_flanks=strand_state,
                            materials=len(group),status=group[0]["anchor_status"]))
    return dict(sites=len(sites),anchored=sum(len(g)>1 for g in groups),links=len(links),
                unresolved=sum(len(g)==1 for g in groups),windows=gallery,
                method="Unique ordered homologs on both sides. Mutual best matches and orientation-consistent complete linkage. Compare target strands only after anchoring unique same-group targets. Gene-rank view. Inversions, tandem repeats and local gaps are candidates only.")
