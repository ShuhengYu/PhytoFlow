"""Small parser and classification controls, without relying on an installed BLAST+."""
from __future__ import annotations

import gzip
import hashlib
import io
import json
from xml.etree import ElementTree
import zipfile

import pytest

from phytoflow.comparative import bridge, jobs, locus_io, locus_search as review, microsynteny as ms, projects, tools
from phytoflow.comparative.pan_inputs import parse
from phytoflow.comparative.sequences import read_table

TARGETS="code\tlocus_id\tsubgenome\tquery_id\tseqid\tstart\tend\tgene_id\tevent\tsource\tevidence\n"
ROW="A\tloc\tnuclear\tQ\tchr\t1\t300\tNA\tNA\tNA\tNA"
QUERY="M"+"ACDEFGHIKLMNPQRSTVWY"*3
DELETION=dict(source="independent assay",event="assay_absence",evidence="negative with controls")
TARGET=dict(locus_id="locus",query_id="Q",seqid="chr",start="1",end="300",subgenome="nuclear")
SETTINGS=dict(min_coverage=.9,min_identity=.85,evalue=1e-5)
GENE=dict(gene_id="g",seqid="chr",start=1,end=300,strand="+",pseudogene=False)
HSP=dict(qseqid="Q",sseqid="S1",qlen=3,qstart=1,qend=3,sstart=1,send=9,sframe=1,length=3,nident=3,
         pident=100,evalue=1e-23,bitscore=50,qseq="MKA",sseq="MKA",seqid="chr",start=1,end=9,
         strand="+",coverage=1.0)


def call(hits=(),genes=None,target=None,gaps=0,cfg=None,seq="ATGAAAGCTTAA",query=QUERY):
    return review.decision({**TARGET,**(target or {})},hits,genes or {},{"S1":{"ambiguous_bp":gaps}},
                           "S1",cfg or SETTINGS,seq,query)


@pytest.mark.parametrize("target,gaps,cfg,query",[
    ({},0,SETTINGS,QUERY),
    (dict(DELETION,source="unknown"),0,SETTINGS,QUERY),
    (dict(DELETION,evidence="NA"),0,SETTINGS,QUERY),
    (dict(DELETION,event="not_found"),0,SETTINGS,QUERY),
    (dict(DELETION,end="180"),0,SETTINGS,QUERY),
    (DELETION,1,SETTINGS,QUERY),
    (DELETION,0,dict(SETTINGS,evalue=1e-12),QUERY),
    (DELETION,0,SETTINGS,"A"*100),
    (DELETION,0,SETTINGS,QUERY[:39]),
    (DELETION,0,SETTINGS,QUERY+"X"),
    (dict(DELETION,seqid="NA",start="NA",end="NA"),0,SETTINGS,QUERY),
])
def test_a_miss_without_sufficient_independent_evidence_remains_unknown(target,gaps,cfg,query):
    r=call(target=target,gaps=gaps,cfg=cfg,query=query)
    assert r["classification"]=="not_detected" and r["state"]=="unknown"
    assert r["query_coverage"] is r["evalue"] is r["identity"] is r["intact_orf"] is None
    assert r["gene_id"]=="NA" and r["hit_count"]==0


@pytest.mark.parametrize("event",sorted(review.INDEPENDENT))
def test_independent_absence_needs_all_conditions_and_never_beats_a_hit(event):
    declaration=dict(DELETION,event=event)
    r=call(target=declaration)
    assert r["classification"]=="true_absence" and r["state"]=="reliable_absence"
    assert r["source"]==DELETION["source"] and r["event"]==event and r["gene_id"]=="NA"
    assert call([HSP],target=declaration)["state"]=="conflict"
    assert call(genes={"g":GENE},target=declaration)["state"]=="conflict"


def test_orf_on_both_strands_must_have_start_and_terminal_stop():
    assert call([HSP])["classification"]=="unannotated_intact"
    assert call([HSP])["state"]=="unknown"
    rev=dict(HSP,start=4,end=12,strand="-",sframe=-1)
    assert call([rev],seq="TTAAGCTTTCAT")["classification"]=="unannotated_intact"
    for seq in ("ATGAAAGCT","ATGAAAGCTAAA","ATGNAAGCTTAA","ATAAAAGCTTAA","ATGTAAGCTTAA"):
        obs=call([HSP],seq=seq)
        assert not obs["intact_orf"] and obs["classification"]=="partial_hit"
    assert call([dict(HSP,nident=2,pident=66.667)])["classification"]=="partial_hit"


def test_annotation_disagreements_do_not_create_a_gene_or_a_dose():
    r=call([HSP],{"g":GENE},dict(gene_id="g"))
    assert r["classification"]=="annotated_present" and r["gene_id"]=="g" and r["state"]=="present"
    assert call(genes={"g":GENE},target=dict(gene_id="g"))["state"]=="conflict"
    for replacement in (dict(GENE,strand="-"),dict(GENE,start=5)):
        assert call([HSP],{"g":replacement})["state"]=="conflict"
    assert call([HSP],{"g":GENE,"h":dict(GENE,gene_id="h")},{"gene_id":"g"})["state"]=="conflict"
    rival=dict(HSP,start=88,end=96)
    assert call([HSP,rival])["state"]=="conflict"
    assert call([HSP,dict(HSP,seqid="other")])["state"]=="conflict"
    for genes in ({},{"g":dict(GENE,start=351,end=400)}):
        with pytest.raises(ValueError):
            call([HSP],genes,dict(gene_id="g"))


def test_internal_stop_and_frame_change_are_only_candidate_evidence():
    stop=dict(HSP,sseq="M*A",nident=2,pident=66.667)
    for r in (call([stop],cfg=dict(SETTINGS,min_identity=.6),seq="ATGTAAGCTTAA"),
              call([HSP],{"g":dict(GENE,pseudogene=True)})):
        assert r["classification"]=="pseudogene" and r["state"]=="unknown" and r["gene_id"]=="NA"
    part=dict(HSP,qend=2,end=6,nident=2,length=2,sseq="MK",coverage=2/3)
    next_part=dict(HSP,qstart=3,start=14,end=16,nident=1,length=1,sseq="A",sframe=2,coverage=1/3)
    r=call([part,next_part])
    assert r["classification"]=="partial_hit" and r["frame_change"] and r["segments"]==2
    assert r["query_coverage"]==1 and r["state"]=="unknown"
    assert len(review.chain([part,dict(next_part,strand="-")]))==1
    assert len(review.chain([part,dict(next_part,start=30001,end=30003)]))==1
    assert len(review.chain([part,dict(next_part,qstart=2)]))==1


@pytest.mark.parametrize("edit",[
    {"sseqid":"unknown"},{"qseqid":"different"},{"qseq":"MEA"},{"qlen":2},{"sstart":0},{"send":10},
    {"sframe":-1},{"sframe":2},{"evalue":float("nan")},{"bitscore":-1},{"pident":.5},{"length":5},
])
def test_raw_alignment_coordinates_and_scores_must_agree(tmp_path,edit):
    path=tmp_path/"raw.tsv"
    subjects={"S1":dict(seqid="chr",start=25,end=33)}
    def read(hit):
        path.write_text("\t".join(str(hit[k]) for k in review.COLUMNS.split())+"\n",encoding="ascii")
        return list(review.parse_hits(path,subjects,{"Q":"MKA"}))
    parsed,=read(HSP)
    assert (parsed["start"],parsed["end"],parsed["coverage"])==(25,33,1)
    with pytest.raises(ValueError):
        read({**HSP,**edit})


def gene(name,lo,hi,strand="+"):
    return f"chr\t.\tgene\t{lo}\t{hi}\t.\t{strand}\t.\tID={name}\n"


@pytest.mark.parametrize("strand",["+","-"])
@pytest.mark.parametrize("phase",["2","1","."])
def test_spliced_models_require_correct_phase_and_strand(tmp_path,strand,phase):
    path=tmp_path/"sample.gff"
    parts=[(1,4),(12,16)] if strand=="+" else [(13,16),(1,5)]
    body=gene("g",1,16,strand)+f"chr\t.\tmRNA\t1\t16\t.\t{strand}\t.\tID=t;Parent=g\n"
    body+="".join(f"chr\t.\tCDS\t{a}\t{b}\t.\t{strand}\t{v}\tParent=t\n"
                  for (a,b),v in zip(parts,("0",phase)))
    path.write_text(body,encoding="utf-8")
    genes,_=locus_io.read_genes(path)
    models=locus_io.coding_models(path,genes,{"g"})
    if phase=="2":
        assert models["g"]==[("t",parts)]
    else:
        assert not models
    path.write_text(body.replace("mRNA\t1\t16","mRNA\t1\t17"),encoding="utf-8")
    with pytest.raises(ValueError,match="Transcript"):
        locus_io.coding_models(path,genes,{"g"})


@pytest.mark.parametrize("bad",["",gene("g",2,1),gene("g",1,2)*2,gene("NA",1,2),
                                gene("unknown",1,3),gene("%0ag",3,5),gene("g",1,2,"!"),"chr\tgene\n"])
def test_invalid_annotation(tmp_path,bad):
    path=tmp_path/"genes.gff"
    path.write_text(bad,encoding="utf-8")
    with pytest.raises(ValueError):
        locus_io.read_genes(path)


@pytest.mark.parametrize("bad",["",">x\n",">x\nACT\n>x\nAG",">unknown\nACG",">x\nAC!",">x\nAC\n>\nTT"])
def test_invalid_sequence(tmp_path,bad):
    path=tmp_path/"assembly.fna"
    path.write_text(bad,encoding="utf-8")
    with pytest.raises(ValueError):
        list(locus_io.sequences(path))


def test_subject_coordinates_bounds_cancel_and_ambiguous_bases(tmp_path):
    genome=tmp_path/"assembly.fna"
    genome.write_text(">chr\nACGTNNACGT\n",encoding="utf-8")
    target=dict(TARGET,start="3",end="8")
    def stage(t,genes=None,stop=False):
        return review.stage_subject(tmp_path/"out.fna",genome,[t],genes or {},lambda:stop)
    subjects,ids=stage(target)
    assert subjects[ids["chr",3,8]]["ambiguous_bp"]==2
    assert (tmp_path/"out.fna").read_text().endswith("GTNNAC\n")
    with pytest.raises(ValueError):
        stage(TARGET)
    with pytest.raises(ValueError):
        stage(target,{"g":GENE})
    with pytest.raises(ValueError):
        stage(dict(target,seqid="chrX"))
    with pytest.raises(ValueError,match="Cancelled"):
        stage(target,stop=True)
    with pytest.raises(ValueError,match="decompressed"):
        list(locus_io.lines(genome,max_bytes=6))


@pytest.mark.parametrize("override",[
    {"task":"micro"},{"task":"absence"},{"task":"absence","source":"upload","min_identity":0},
    {"task":"micro","source":"upload","flank_support":5,"flank_genes":4},
    {"task":"absence","source":"upload","min_coverage":.01},
    {"task":"micro","source":"upload","backend":"wsl"},{"task":"family","family_mode":"within_species"},
    {"task":"expansion","source":"upload","family_mode":"within_species"},
])
def test_no_incompatible_modes(override):
    with pytest.raises(ValueError):
        jobs.Request(**override)


@pytest.mark.parametrize("row",[
    ROW.replace("chr\t1","NA\t1"),ROW.replace("1\t300","0\t300"),ROW.replace("1\t300","4\t3"),
    ROW.replace("\tQ\t","\tNA\t"),ROW.replace("\tnuclear\t","\tNA\t"),
    ROW.replace("NA\tNA\tNA\tNA","g\tassay_absence\tx\te"),
    ROW.replace("NA\tNA\tNA\tNA","NA\tindependent_deletion\tNA\te"),
    ROW.replace("NA\tNA\tNA\tNA","NA\tsyntenic_deletion\tx\tunknown"),ROW+"\n"+ROW,"",
])
def test_bad_target_coordinates_duplicates_and_evidence(row):
    with pytest.raises(ValueError):
        parse("absence_targets",TARGETS+row)


def test_too_many_loci_and_one_to_many_homology_rejected():
    with pytest.raises(ValueError,match="size limit"):
        parse("absence_targets",TARGETS+"\n".join(ROW.replace("loc",f"l{i}") for i in range(501)))
    with pytest.raises(ValueError,match="Duplicate"):
        parse("micro_homology","code\tgene_id\tgroup_id\nA\tgene\tG1\nA\tgene\tG2\n")


def panel(kind="micro",reverse=True,extra=None,missing=(),changes=None):
    """Small, declared unit controls. No BLAST output or example data are fabricated by the worker."""
    taxa=[dict(code=c,species="Species one",accession=c+" sample",assembly_version="1",annotation_version="2")
          for c in ("AB" if kind=="micro" else "A")]
    files={"project.json":json.dumps(dict(format="phytoflow."+kind+"/1",species=taxa))}
    targets="code\tgene_id\tfamily\n"
    groups="code\tgene_id\tgroup_id\n"
    for t in taxa:
        c=t["code"]
        order=list(range(1,6))
        if c=="B" and reverse:
            order.reverse()
        gff=""
        for i,q in enumerate(order):
            gid=f"{c}{q}"
            gff+=gene(gid,1+10*i,9+10*i)
            if gid not in missing:
                groups+=f"{c}\t{gid}\t{(changes or {}).get(gid,'H'+str(q))}\n"
        files[c+".gff.gz"]=gzip.compress(gff.encode())
        targets+=f"{c}\t{c}3\tF<&\n"
    if kind=="micro":
        files.update({"targets.tsv":targets,"homology.tsv":groups})
    else:
        files.update({"queries.faa":">Q\n"+QUERY,"A.fna.gz":gzip.compress(b">chr\n"+b"ACGT"*80),
                      "targets.tsv":TARGETS+ROW})
    out=io.BytesIO()
    with zipfile.ZipFile(out,"w") as archive:
        for k,v in {**files,**(extra or {})}.items():
            if v is not None:
                archive.writestr(k,v)
    return out.getvalue()


def run_local(tmp_path,payload,kind="micro",**kw):
    manager=jobs.Jobs(tmp_path,None)
    request=jobs.Request(task=kind,source="upload",flank_genes=2,**kw)
    task=manager.submit(request,payload)
    manager.pool.shutdown(wait=True)
    return manager,manager.status(task["key"])


def test_missing_tblastn_blocks_job_and_gives_install_command(monkeypatch,tmp_path):
    monkeypatch.setattr(tools.shutil,"which",lambda *a,**kw:None)
    monkeypatch.setattr(review,"search",lambda *a:pytest.fail("No analysis when BLAST is missing"))
    payload=panel("absence")
    jobs_,info=run_local(tmp_path,payload,"absence")
    assert info["status"]=="failed" and "tblastn -version" in info["error"]
    assert "ncbi-blast+" in info["preflight"]["tools"]["tblastn"]["repair"]
    with zipfile.ZipFile(jobs_.download(info["key"])) as z:
        assert json.loads(z.read("commands.json"))==[]
        assert not any(p.startswith("outputs/") for p in z.namelist())
        assert json.loads(z.read("run.json"))["upload_sha256"]==hashlib.sha256(payload).hexdigest()
    with pytest.raises(ValueError):
        jobs_.verified_locus_file(info["key"],"absence","loci.tsv")


@pytest.mark.parametrize("extra",[
    {"extra.txt":"x"},{"../other":"x"},{"project.json":"{}"},{"B.gff.gz":None},{"B.fna.gz":b"not allowed"},
    {"targets.tsv":""},{"homology.tsv":"code\tgene_id\tgroup_id\nX\tx\tg\n"},
])
def test_project_whitelist_and_material_alignment(tmp_path,extra):
    path=tmp_path/"invalid.zip"
    path.write_bytes(panel(extra=extra))
    work=tmp_path/"work"
    work.mkdir()
    with pytest.raises(ValueError):
        projects.stage(work,"micro",path)


def test_zip_limit_applies_before_extracting(tmp_path,monkeypatch):
    path=tmp_path/"input.zip"
    path.write_bytes(panel())
    monkeypatch.setattr(bridge,"MAX_BYTES",path.stat().st_size-1)
    work=tmp_path/"work"
    work.mkdir()
    with pytest.raises(ValueError,match="exceeds"):
        projects.stage(work,"micro",path)


@pytest.mark.parametrize("reverse",[False,True])
def test_pure_local_gene_order_orientation_and_hash_verified_transfer(tmp_path,reverse,monkeypatch):
    monkeypatch.setattr(tools.shutil,"which",lambda *a,**kw:pytest.fail("Local task must not invoke a tool"))
    manager,info=run_local(tmp_path,panel(reverse=reverse))
    assert info["status"]=="complete",info
    key=info["key"]
    assert info["stats"]["anchored"]==1 and info["stats"]["links"]==4
    group=json.loads(manager.verified_locus_file(key,"micro","L0001.json"))
    assert [s["orientation"] for s in group]==["forward","reverse" if reverse else "forward"]
    assert all(s["left"]==s["right"]==2 and not s["boundary"] for s in group)
    assert group[0]["genes"][2]["unpaired"] is None
    svg=manager.verified_locus_file(key,"micro","L0001.svg")
    assert "F&lt;&amp;" in svg
    dom=ElementTree.fromstring(svg)
    assert len(dom.findall(".//*[@data-gene]"))==10 and len(dom.findall(".//*[@data-hog]"))==14
    directory=manager.path(key)/"job/outputs"
    pair,=read_table(directory/"micro_pairs.tsv")
    assert pair["status"]=="supported" and float(pair["ordered_share"])==1
    assert pair["direction"]==("reverse" if reverse else "forward")
    assert pair["target_strands"]=="same"
    assert pair["strand_vs_flanks"]==("discordant" if reverse else "concordant")
    assert ("#9a345f" in {e.get("fill") for e in dom.findall(".//*[@data-gene]")}) is reverse
    with zipfile.ZipFile(manager.download(key)) as z:
        assert z.read("outputs/L0001.svg")==svg.encode()
        assert z.testzip() is None
    for name in ("../L0001.svg","sites.tsv","L0001.svg.zip","L0099.json"):
        with pytest.raises(ValueError):
            manager.verified_locus_file(key,"micro",name)
    (directory/"L0001.svg").write_text("<svg/>",encoding="utf-8")
    with pytest.raises(ValueError,match="changed"):
        manager.verified_locus_file(key,"micro","L0001.svg")


@pytest.mark.parametrize("strand,reverse,expected", [
    ("-", False, "discordant"), ("-", True, "concordant"),
    (".", False, "unknown"), ("?", True, "unknown")
])
def test_target_strand_is_compared_after_flank_clustering(tmp_path, strand, reverse, expected):
    order = range(5, 0, -1) if reverse else range(1, 6)
    b = "".join(gene(f"B{q}", 1 + 10*i, 9 + 10*i, strand if q == 3 else "+")
                for i, q in enumerate(order))
    payload = panel(reverse=reverse, extra={"B.gff.gz": gzip.compress(b.encode())})
    manager, info = run_local(tmp_path, payload)
    assert info["status"] == "complete" and info["stats"]["anchored"] == 1
    window, = info["stats"]["windows"]
    assert window["strand_vs_flanks"] == expected
    key = info["key"]
    pair, = read_table(manager.path(key)/"job/outputs/micro_pairs.tsv")
    assert pair["target_strands"] == ("opposite" if strand == "-" else "unknown")
    assert pair["strand_vs_flanks"] == expected
    assert pair["direction"] == ("reverse" if reverse else "forward")
    group = json.loads(manager.verified_locus_file(key, "micro", "L0001.json"))
    assert {s["strand_vs_flanks"] for s in group} == {expected}
    svg = manager.verified_locus_file(key, "micro", "L0001.svg")
    targets = [e for e in ElementTree.fromstring(svg).findall(".//*[@data-gene]") if e.get("data-gene") in ("A3","B3")]
    assert len(targets) == 2
    assert all((e.get("fill") == "#9a345f") == (expected == "discordant") for e in targets)


def test_strand_comparison_excludes_unknown_and_unresolved_pairs():
    sites = [dict(id=str(i), strand=strand, locus_id="L1", left=0,
                  target_group="group", genes=[dict(support="unique")])
             for i, strand in enumerate(["+", "+", "-", "?", "-"])]
    sites[-1]["locus_id"] = "L2"
    pairs = [dict(left="0", right=s["id"], status="supported", direction="forward") for s in sites[1:]]
    ms.annotate_strands(sites, pairs)
    assert [p["strand_vs_flanks"] for p in pairs] == ["concordant", "discordant", "unknown", "unknown"]
    assert [s["strand_vs_flanks"] for s in sites] == ["mixed", "concordant", "discordant", "unknown", "unknown"]
    sites[1]["target_group"] = "other"
    pairs[1]["status"] = "ambiguous_or_secondary_copy"
    ms.annotate_strands(sites, pairs)
    assert all(s["strand_vs_flanks"] == "unknown" for s in sites)


def test_missing_homology_and_tandem_labels_are_never_indel_proof(tmp_path):
    m,info=run_local(tmp_path,panel(missing=["B2"],changes={"A4":"H3"}),flank_support=1)
    assert info["status"]=="complete" and info["stats"]["anchored"]==1
    key=info["key"]
    group=json.loads(m.verified_locus_file(key,"micro","L0001.json"))
    a,b=group
    assert a["tandem_candidate"] and b["missing_groups"]==1
    assert a["strand_vs_flanks"]==b["strand_vs_flanks"]=="unknown"
    absent,=[g for g in b["genes"] if g["gene_id"]=="B2"]
    assert absent["support"]=="unknown" and absent["tandem"] is absent["unpaired"] is None
    assert all(g["unpaired"] is None for g in a["genes"])
    pair,=read_table(m.path(key)/"job/outputs/micro_pairs.tsv")
    assert pair["left_unpaired"]=="NA"


def test_gap_candidates_require_observable_other_window(tmp_path):
    manager,info=run_local(tmp_path,panel(changes={"B2":"new"}),flank_support=1)
    assert info["status"]=="complete" and info["stats"]["anchored"]==1
    a,b=json.loads(manager.verified_locus_file(info["key"],"micro","L0001.json"))
    assert {g["gene_id"] for s in (a,b) for g in s["genes"] if g["unpaired"]}=={"A2","B2"}
    b["boundary"]=True
    p=ms.evaluate(a,b,1)
    assert p["left_unpaired"] is None and p["right_unpaired"]==["B2"]


def test_unsupported_and_unmatched_targets_cannot_be_silently_anchored(tmp_path):
    m,info=run_local(tmp_path,panel(missing=["A1","A2"]))
    assert info["status"]=="complete" and info["stats"]["anchored"]==0
    assert info["stats"]["unresolved"]==2 and info["stats"]["links"]==0
    pair,=read_table(m.path(info["key"])/"job/outputs/micro_pairs.tsv")
    assert pair["ordered_share"]=="NA" and pair["status"]=="insufficient_homology"
    _,info=run_local(tmp_path,panel(missing=["A3"]))
    assert info["status"]=="failed" and "Target needs" in info["error"]


@pytest.mark.parametrize("tie,inconsistent",[(True,False),(False,True),(False,False)])
def test_complete_linkage_does_not_bridge_independent_paralogs(tie,inconsistent):
    sites=[dict(id=s,code="B" if tie and s=="c" else s.upper()) for s in "abc"]
    def link(a,b,orient="forward"):
        return dict(left=a,right=b,direction=orient,status="supported",eligible=True,
                    ordered_share=.8,upstream=2,downstream=2)
    pairs=[link("a","b"),link("a","c")]
    if inconsistent:
        pairs.append(link("b","c","reverse"))
    groups=ms.group_sites(sites,pairs)
    if tie:
        assert all(len(g)==1 for g in groups)
        assert {p["status"] for p in pairs}=={"ambiguous_or_secondary_copy"}
    else:
        assert sorted(map(len,groups))==[1,2] and any(p["status"]=="inconsistent_cluster" for p in pairs)
