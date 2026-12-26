"""Boundary, provenance and null-model checks on small interval contracts."""
from __future__ import annotations

import csv
import json
import zipfile

import numpy as np
import pytest

from phytoflow.comparative import formats, sv_io, sv_regions
from phytoflow.comparative.jobs import Request
from phytoflow.comparative.sv_analysis import analyze, exclusion
from phytoflow.comparative.sv_enrichment import circular_hits
from phytoflow.comparative.variant_inputs import call

HEADER = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
VALID = "c\t90\tD\tT\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=140;SVLEN=-50"
REGION = "##gff-version 3\n##sequence-region c 1 30000\n"
GENES = ("c\t.\tgene\t5001\t6000\t.\t+\t.\tID=g\n"
         "c\t.\tmRNA\t5001\t6000\t.\t+\t.\tID=m;Parent=g\n"
         "c\t.\texon\t5001\t5100\t.\t+\t.\tParent=m\n"
         "c\t.\texon\t5301\t6000\t.\t+\t.\tParent=m\n"
         "c\t.\tmRNA\t5001\t6000\t.\t+\t.\tID=n;Parent=g\n"
         "c\t.\texon\t5001\t5600\t.\t+\t.\tParent=n\n"
         "c\t.\texon\t5801\t6000\t.\t+\t.\tParent=n\n"
         "c\t.\tgene\t5201\t6000\t.\t-\t.\tID=r\n"
         "c\t.\tgene\t1\t25\t.\t+\t.\tID=edge\n"
         "c\t.\tgene\t11001\t12100\t.\t.\t.\tID=unstranded\n")
ANNOTATION = REGION+GENES
BED = ("c\t5110\t5210\tDEL\tA\nc\t5000\t5000\tINS\tB\t.\t.\t56\n"
       "c\t5010\t5010\tINS\tC\t.\t.\t61\nc\t5099\t5100\tTRA\tD\tc\t5599\n"
       "c\t10800\t11200\tINV\tE\nc\t4000\t4100\tDUP\tF\nc\t5009\t5013\tDEL\tshort\n")


def config(**changes):
    return Request(**dict({"task":"sv","source":"upload"},**changes)).portable()


def setup(root, *, annotation=ANNOTATION, bed=BED, vcf=None, tables=None):
    folder = root/"inputs"
    folder.mkdir(parents=True)
    fmt = dict(format="phytoflow.sv/1",assembly="ref",source="test")
    (folder/"project.json").write_text(json.dumps(fmt))
    (folder/"annotation.gff3").write_text(annotation)
    if vcf is not None:
        (folder/"variants.vcf").write_text(vcf)
    else:
        (folder/"variants.bed").write_text(bed)
    for k,t in (tables or {}).items():
        (folder/(k+".tsv")).write_text(t)
    return root


def table(root, k):
    with (root/"outputs"/f"sv_{k}.tsv").open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def test_symbolic_and_literal_coordinates():
    cases = [
        (VALID,"DEL",90,140,50),
        ("c\t90\tD\tGAC\tG\t49\tPASS\t.","DEL",90,92,2),
        ("c\t1\tD\tTGA\tA\t50\tPASS\t.","DEL",0,2,2),
        ("c\t1\tD\tA\tTGA\t50\tPASS\t.","INS",0,0,2),
        ("c\t91\tD\tA\tACC\t0.01\tPASS\t.","INS",91,91,2),
        ("c\t91\tD\tA\t<INS>\t1e2\tPASS\tSVLEN=55;END=91","INS",91,91,55),
        ("c\t91\tD\tA\t<DUP:TANDEM>\t.\tPASS\tSVLEN=200","DUP",91,291,200),
        ("c\t91\tD\tA\t<INV>\t.\tPASS\tEND=193;SVLEN=0","INV",91,193,102),
        ("c\t91\tD\tA\t<TRA>\t.\tPASS\tCHR2=other;POS2=1","TRA",90,91,None),
    ]
    for text,typ,a,b,n in cases:
        v=sv_io.vcf(text,3,[])
        assert (v["svtype"],v["start0"],v["end0"],v["length"]) == (typ,a,b,n)
    assert v["start2"] == 0
    assert formats.check("sv_vcf",HEADER+"\n"+VALID)["records"] == 1
    assert formats.check("sv_bed",BED)["records"] == 7


def test_bed_optional_ids_follow_file_line_numbers_and_cannot_collide():
    schema = formats.SCHEMA["sv_bed"]
    assert schema["key"] == [] and schema["optional"][0] == "variant_id"
    short = "chrom\tstart\tend\tsvtype\nc\t12\t20\tDEL"
    assert formats.check("sv_bed", short)["records"] == 1
    assert next(sv_io.records(short.splitlines(), "sv_bed", {}))["variant_id"] == "bed_2"
    explicit = "#source\nc\t12\t20\tDEL\t.\nc\t25\t50\tDUP\tE4"
    assert [e["variant_id"] for e in sv_io.records(explicit.splitlines(), "sv_bed", {})] == ["bed_2", "E4"]
    with pytest.raises(ValueError, match="duplicate variant"):
        formats.check("sv_bed", explicit.replace("E4", "bed_2"))


@pytest.mark.parametrize("change", [
    ("END=140","END=90"), ("SVLEN=-50","SVLEN=49"), ("SVLEN=-50","SVLEN=-50,-40"),
    ("SVTYPE=DEL","SVTYPE=INV"), ("END=140","END=140;END=141"), ("<DEL>","<DEL>,<INS>"),
    ("<DEL>","T]bad["), ("T\t<DEL>","X\t<DEL>"), ("END=140","END=140;CHR2=wrong"),
    ("90","0"), ("90","99999999999"), ("\t.\tPASS","\t1.2.4\tPASS"), ("\tD\t","\t=ID\t"),
])
def test_vcf_conflicts_fail(change):
    with pytest.raises(ValueError):
        formats.check("sv_vcf",HEADER+"\n"+VALID.replace(*change))


@pytest.mark.parametrize("text", [
    VALID, HEADER, HEADER+"\n"+VALID+"\n"+VALID, HEADER+"\tFORMAT\tA\tA\n"+VALID+"\tGT\t0/1\t0/0",
    HEADER+"\tFORMAT\tA\n"+VALID+"\tDP\t1",HEADER+"\tFORMAT\tA\n"+VALID+"\tGT\t2/0",
    HEADER+"\tFORMAT\tA\n"+VALID+"\tGT:DP\t1/1:3.2",HEADER+"\tFORMAT\tA\n"+VALID+"\tGT:\t0/0:1",
    HEADER+"\n"+VALID+"\tGT\t0/0", HEADER.replace("4.3","3.3")+"\n"+VALID,
])
def test_vcf_header_and_genotype_grammar(text):
    with pytest.raises(ValueError):
        formats.check("sv_vcf",text)


@pytest.mark.parametrize("text", [
    "c\t0\t0\tDEL", "c\t1\t10\tINS", "c\t0\t2\tTRA\ta\td\t0",
    "c\t0\t1\tTRA", "c\t0\t0\tINS\ti\tc\t0", "c\t1\t5\tINV\ta\t.\t.\t8",
    "c\t1\t5\tINV\ta\t.", "c\t1\t5\tOTHER", "c\t-1\t2\tDEL", "c\t1\t10\tDUP\ta\nc\t2\t3\tINV\ta",
    "chrom\tstart\tend\tsvtype\nc\t0\t1\tDEL\ta"
])
def test_bed_bad_coordinates_unknown_types_and_repeats(text):
    with pytest.raises(ValueError):
        formats.check("sv_bed",text)


def test_breakends_fold_at_reciprocal_mate_and_compare_both_gt():
    left="c\t4\tb1\tG\tG]q:7]\t.\tPASS\tSVTYPE=BND;MATEID=b2"
    right="q\t7\tb2\tT\tT]c:4]\t.\tPASS\tSVTYPE=BND;MATEID=b1"
    header=HEADER+"\tFORMAT\tA\tB\tC"
    records=[header,left+"\tGT\t0/1\t0/0\t1/1",right+"\tGT\t1|0\t./.\t0/1"]
    meta={}
    [r]=sv_io.records("\n".join(records).splitlines(),"sv_vcf",meta)
    assert (meta["events"],meta["paired_breakends"]) == (1,1)
    assert (r["svtype"],r["start0"],r["start2"],r["mate"]) == ("TRA",3,6,"b2")
    assert [v[1] for v in sv_io.genotypes(r,{})] == ["carrier","unknown","unknown"]
    singles=[s.split(";")[0] for s in [left,right]]
    for lines in ([left],[left,right.replace("c:4","c:5")],[left,right.replace("b1","b3")],singles):
        with pytest.raises(ValueError):
            formats.check("sv_vcf","\n".join([HEADER]+lines))


def test_explicit_filters_and_unsupported_calls():
    opts=config()
    v=sv_io.vcf(VALID,3,[])
    assert exclusion(v,opts) is None
    assert exclusion(dict(v,filter="."),opts)=="filter_not_assessed"
    assert exclusion(dict(v,filter="."),config(sv_allow_unfiltered=True)) is None
    assert exclusion(dict(v,filter="low"),config(sv_allow_unfiltered=True))=="failed_filter"
    assert exclusion(dict(v,length=None),opts)=="length_unknown"
    assert sv_io.vcf(VALID+";IMPRECISE",3,[])["reason"]=="uncertain_breakpoint"
    assert sv_io.vcf(VALID+";CIPOS=-1,1",3,[])["reason"]=="uncertain_breakpoint"
    assert sv_io.vcf("a\t1\tx\tG\tT\t.\tPASS\t.",1,[])["reason"]=="not_simple_indel"
    assert sv_io.vcf("a\t1\tx\tG\t<CNV>\t.\tPASS\t.",1,[])["reason"]=="unsupported_svtype"


# Region and expression evidence.
def test_strand_promoters_isoform_unions_and_boundaries(tmp_path):
    setup(tmp_path)
    index=sv_regions.Index(tmp_path/"inputs/annotation.gff3",None,config(),lambda:False)
    assert index.ranges["g"]==dict(body=[(5000,6000)],exon=[(5000,6000)],intron=[(5100,5300),(5600,5800)],
                                   promoter=[(4000,5000)],upstream=[(2000,4000)],downstream=[(6000,8000)])
    assert index.ranges["r"]["promoter"]==[(6000,7000)]
    assert index.ranges["r"]["upstream"]==[(7000,9000)]
    assert index.ranges["r"]["downstream"]==[(3200,5200)]
    assert index.ranges["r"]["exon"] is index.ranges["r"]["intron"] is None
    assert index.ranges["edge"]["promoter"]==[]
    assert index.ranges["unstranded"]["promoter"] is None
    hit=index.intersections(sv_io.bed("c\t5110\t5210\tDEL",1))
    assert hit["g"]["roles"]=={"body","exon","intron"}
    assert [hit["g"]["bp"][k] for k in ["body","exon","intron"]]==[100,100,100]
    assert hit["r"]["bp"]["body"]==10 and hit["r"]["bp"]["downstream"]==90
    cut=index.intersections(sv_io.bed("c\t5000\t5000\tINS",1))
    assert not cut["g"]["roles"] and cut["g"]["edges"]=={"promoter","body","exon"}
    assert cut["r"]["roles"]=={"downstream"}
    for wrong in ["other\t1\t3\tDEL","c\t29999\t30002\tINV"]:
        with pytest.raises(ValueError):
            index.intersections(sv_io.bed(wrong,1))


@pytest.mark.parametrize("permit", [False, True])
def test_run_receipt_distinguishes_filter_permission_from_eligible_records(tmp_path, permit):
    rows=[HEADER,VALID,VALID.replace("\tD\t","\tU\t").replace("PASS","."),
          VALID.replace("\tD\t","\tF\t").replace("PASS","low"),
          VALID.replace("\tD\t","\tS\t").replace("PASS",".").replace("140","132").replace("-50","-42")]
    stats=analyze(setup(tmp_path,vcf="\n".join(rows)),config(sv_allow_unfiltered=permit),lambda:False)
    assert stats["allow_unfiltered"] is permit
    assert stats["unassessed_included"]==int(permit)
    assert stats["included"]==1+int(permit)
    assert stats["excluded"]["failed_filter"]==1
    assert json.loads((tmp_path/"outputs/summary.json").read_bytes())["stats"]==stats


def test_bed_has_no_vcf_filter_receipt(tmp_path):
    stats=analyze(setup(tmp_path),config(sv_allow_unfiltered=True),lambda:False)
    assert "allow_unfiltered" not in stats and "unassessed_included" not in stats


def test_event_and_gene_counts_are_not_pseudoreplicates(tmp_path):
    stats=analyze(setup(tmp_path),config(sv_independent_targets=True),lambda:False)
    assert stats["included"]==6 and stats["excluded"]=={"below_minimum":1}
    assert stats["boundary_only"]==1 and stats["seed"]==731 and stats["region_tests"]==30
    calls={r["variant_id"]:r for r in table(tmp_path,"variants")}
    assert calls["A"]["target_genes"]=="2" and calls["A"]["unknown"]=="NA"
    counts={(r["svtype"],r["region"]):r for r in table(tmp_path,"enrichment")}
    assert counts["DEL","body"]["observed"]=="1"
    assert counts["TRA","body"]["observed"]=="1"
    assert counts["INS","body"]["observed"]=="1"
    for row in counts.values():
        assert row["permutations"]=="999"
        assert 0 < float(row["p"]) <= float(row["q"]) <= 1
    hits={(r["variant_id"],r["gene_id"]):r for r in table(tmp_path,"hits")}
    assert hits["D","g"]["body_bp"]=="2" and hits["D","g"]["sides"]=="1,2"
    assert hits["B","g"]["regions"]=="NA" and hits["C","g"]["body_bp"]=="0"
    assert hits["E","unstranded"]["intron_bp"]=="NA"
    genes={r["gene_id"]:r for r in table(tmp_path,"genes")}
    assert {i for (i,g),hit in hits.items() if g=="g" and hit["regions"]!="NA"}=={"A","C","D","F"}
    assert hits["F","g"]["regions"]=="promoter"
    assert genes["g"]["events"]=="4" and genes["g"]["boundaries"]=="1"
    assert genes["unstranded"]["promoter"]=="NA" and genes["edge"]["events"]=="0"


def test_circular_shifts_match_every_base_and_wrap():
    spans=[(0,2),(5,8)]
    pos=np.array([0,1,2,5,7,10,11])
    width=np.array([1,3,5,1,7,1,11])
    shifts=np.arange(11)
    hits=circular_hits(spans,pos,width,shifts,11)
    occupied={0,1,5,6,7}
    for off,masks in enumerate(hits):
        for start,n,mask in zip(pos,width,masks):
            assert bool(mask)==any((start+off+k)%11 in occupied for k in range(n))


@pytest.mark.parametrize("annotation,confirmed,status", [
    (ANNOTATION,False,"selection_unverified"),
    (GENES,True,"missing_bounds"),
    ("##sequence-region c 100 30000\n"+GENES.replace("gene\t1\t25","gene\t100\t125"),True,"missing_bounds")
])
def test_unidentified_background_has_counts_only(tmp_path,annotation,confirmed,status):
    stats=analyze(setup(tmp_path,annotation=annotation),config(sv_independent_targets=confirmed,sv_flank_bp=0),lambda:False)
    recs={(r["svtype"],r["region"]):r for r in table(tmp_path,"enrichment")}
    row=recs["DEL","body"]
    assert stats["permutations"]==0 and row["status"]==status
    assert row["p"]==row["fold"]==row["q"]==row["null_mean"]=="NA"
    assert row["observed"]=="1" and recs["DEL","upstream"]["observed"]=="NA"
    assert recs["DEL","downstream"]["status"]=="unassessed"


def test_shift_seed_and_tiny_null(tmp_path):
    def run(label, seed):
        d=tmp_path/label
        annotation="##sequence-region c 1 2000000000\nc\t.\tgene\t501\t501\t.\t+\t.\tID=a\n"
        analyze(setup(d,annotation=annotation,bed="c\t500\t550\tDEL\n"),config(seed=seed,sv_independent_targets=True),lambda:False)
        rec=next(r for r in table(d,"enrichment") if r["region"]=="body" and r["svtype"]=="DEL")
        assert rec["observed"]=="1" and rec["null_mean"]=="0.0" and rec["fold"]=="NA"
        assert rec["p"]=="0.001"
        return table(d,"shifts")
    assert run("one",11)==run("two",11)!=run("three",42)


def test_genotype_call_states_are_explicit():
    assert [call(c) for c in ("0","0/0","0|0|0","1","0/1","1|1","0/0/0/1")]==[
        "reference"]*3+["carrier"]*4
    assert all(call(c)=="unknown" for c in ("NA",".",".|1","0/.","./.","0|0|."))
    for c in ("","2","-1","1,0","0|2","present"):
        with pytest.raises(ValueError):
            call(c)
    event=dict(format_keys=["GT","DP","GQ","FT"],genotypes=[
        "0/0:0:20:PASS","1/0:6:19:PASS","1/1:5:20:PASS","0/0:5:20:q10",
        "./.:5:20:PASS","1:.:20:PASS","1:5:.:PASS","1:5:20:."])
    states=list(sv_io.genotypes(event,config(sv_min_gq=20,sv_min_dp=5)))
    assert [v[2] for v in states]==["low_DP","low_GQ",None,"sample_filter","uncalled","missing_DP","missing_GQ","sample_filter"]
    assert [v[1] for v in states].count("carrier")==1
    assert next(sv_io.genotypes(event,config()))[2]=="zero_depth"


# Group independent accessions and retain uncalled observations.
GT = "variant_id\taccession\tgt\tsource\n"
EX = "accession\tgene_id\tsample_id\ttissue\tcondition\tunit\tvalue\tsource\n"
TBL = {"genotypes":GT+"A\ta\t0/1\ttrial\n","expression":EX+"a\tg\tS\tleaf\tsun\tTPM\t1\tstudy\n"}


def test_replicate_mean_and_missing_samples(tmp_path):
    gt=GT+"".join(f"A\t{i}\t{call}\ttrial\n" for i,call in enumerate(
        ["1/1","1","1/0","0/0","0","0/0","0/0","1/."]))
    # Accession 8 is explicitly observed for a different variant only.
    gt+="F\t8\t1/1\ttrial\n"
    expr=EX+"".join(f"{i}\tg\tS{i}\tleaf\tsun\tTPM\t{x}\tstudy\n"
                    for i,x in enumerate([0,2,2,4,5,6,"NA",4,4]))
    expr+="0\tg\tS0b\tleaf\tsun\tTPM\t2\tstudy\n0\tg\tS0c\tleaf\tsun\tTPM\tNA\tstudy\n"
    expr+="0\tg\tS0x\troot\tsun\tTPM\t40\tstudy\n"
    stats=analyze(setup(tmp_path,tables={"genotypes":gt,"expression":expr}),config(),lambda:False)
    assert stats["expression_accessions"]==9 and stats["tested"]==1 and stats["compared"]==8
    tested=[r for r in table(tmp_path,"tests") if r["status"]=="tested"]
    [r]=tested
    assert (r["n_left"],r["n_right"],r["median_left"],r["median_right"])==("3","3","2.0","5.0")
    assert (r["unknown_gt"],r["no_value_with_gt"])==("2","1")
    assert r["method"]=="exact_permutation" and float(r["p"])==pytest.approx(.1)
    assert r["q"]==r["p"]
    assert all(t["q"]=="NA" for t in table(tmp_path,"tests") if t["status"]!="tested")
    obs={a["accession"]:a for a in table(tmp_path,"samples") if a["test_id"]==r["test_id"]}
    assert (obs["0"]["value"],obs["0"]["replicates"],obs["0"]["observed"])==("1.0","3","2")
    assert obs["7"]["state"]==obs["8"]["state"]=="unknown"
    assert obs["8"]["call_issue"]=="not_reported" and obs["8"]["included"]=="0"
    assert obs["6"]["included"]=="0" and obs["6"]["value"]=="NA"
    assert all(x["variant_id"]!="B" for x in table(tmp_path,"tests"))
    variants={a["variant_id"]:a for a in table(tmp_path,"variants")}
    assert variants["A"]["unknown"]=="2" and variants["D"]["unknown"]=="9"


@pytest.mark.parametrize("kw",[
    {"targets":"gene_id\nmissing\n"}, {"genotypes":GT+"x\ta\t0/1\ttrial\n"},
    {"expression":TBL["expression"]}, {**TBL,"expression":TBL["expression"].replace("\na\t","\nb\t")},
    {**TBL,"expression":TBL["expression"].replace("\tg\t","\tx\t")},
    {**TBL,"expression":TBL["expression"].replace("TPM","counts")},
    {**TBL,"expression":TBL["expression"].replace("TPM\t1","TPM\t-2")},
    {**TBL,"genotypes":TBL["genotypes"]+"A\ta\t0/0\ttrial\n"},
])
def test_refuse_invalid_joins_units_or_contradictory_calls(tmp_path,kw):
    with pytest.raises(ValueError):
        analyze(setup(tmp_path,tables=kw),config(),lambda:False)


def test_ambiguous_or_untestable_inputs_are_explicit(tmp_path):
    with pytest.raises(ValueError,match="VCF sample fields"):
        analyze(setup(tmp_path/"dp",tables=TBL),config(sv_min_dp=4),lambda:False)
    with pytest.raises(ValueError,match="not both"):
        analyze(setup(tmp_path/"conflict",vcf=HEADER+"\tFORMAT\ta\n"+VALID+"\tGT\t1/1",tables=TBL),
                config(),lambda:False)
    with pytest.raises(ValueError,match="reference"):
        header=HEADER.replace("#CHROM","##reference=other\n#CHROM")
        analyze(setup(tmp_path/"ref",vcf=header+"\n"+VALID),config(),lambda:False)
    with pytest.raises(ValueError,match="eligible"):
        analyze(setup(tmp_path/"dot",vcf=HEADER+"\n"+VALID.replace("PASS",".")),config(),lambda:False)
    assert table(tmp_path/"dot","excluded")[0]["reason"]=="filter_not_assessed"
    with pytest.raises(ValueError,match="Cancelled"):
        analyze(setup(tmp_path/"cancel"),config(),lambda:True)


@pytest.mark.parametrize("annotation",[
    ANNOTATION+REGION,ANNOTATION.replace("ID=r","ID=g"),
    ANNOTATION.replace("Parent=m","Parent=m;Parent=n"),ANNOTATION.replace("5301","5100"),
    ANNOTATION.replace("5001\t5100","4999\t5100"),ANNOTATION.replace("30000","6010"),
    ANNOTATION.replace("5001\t6000\t.\t+\t.\tID=m","5001\t6000\t.\t-\t.\tID=m")
])
def test_annotation_ambiguities_and_bounds(tmp_path,annotation):
    with pytest.raises(ValueError):
        analyze(setup(tmp_path,annotation=annotation),config(),lambda:False)


@pytest.mark.parametrize("args", [
    {"backend":"wsl"},{"backend":"ssh","profile_id":"row"},{"source":"example"},
    {"sv_min_size":0},{"sv_min_gq":-1},{"sv_min_dp":-1},{"sv_flank_bp":100001},
    {"seed":0},{"sv_independent_targets":"yes"},{"sv_allow_unfiltered":1}
])
def test_sv_parameters_are_bounded_and_local(args):
    with pytest.raises(ValueError):
        config(**args)


def test_local_job_api_validates_integrity_and_paths(tmp_path):
    from fastapi.testclient import TestClient
    from phytoflow.api.app import create_app

    setup(tmp_path)
    file=tmp_path/"panel.zip"
    with zipfile.ZipFile(file,"w") as z:
        for p in (tmp_path/"inputs").iterdir():
            z.write(p,p.name)
    app=create_app(data_dir=tmp_path/"store",api_token="sv-test")
    headers={"X-PhytoFlow-Token":"sv-test"}
    base="/api/comparative"
    with TestClient(app,headers=headers) as client:
        assert client.post(base+"/formats/sv_bed",json={"text":BED}).json()["records"]==7
        r=client.post(base+"/upload",content=file.read_bytes(),headers={
            "Content-Type":"application/octet-stream","X-PhytoFlow-Settings":json.dumps({"source":"upload","task":"sv"})})
        assert r.status_code==200
        key=r.json()["key"]
        app.state.comparative.pool.shutdown(wait=True)
        prefix=base+"/jobs/"+key
        assert client.get(prefix).json()["status"]=="complete"
        data=client.get(prefix+"/variation").json()
        assert data["task"]=="sv" and len(data["counts"])==5 and len(data["enrichment"])==30
        assert all(v["q"] is None for v in data["enrichment"])
        item=data["items"][0]["id"]
        def lookup(name):
            return client.get(prefix+"/variation",params={"item":name})
        assert lookup(item).json()["kind"]=="sv"
        assert lookup("H0001").status_code>=400 and lookup("../run").status_code>=400
        assert client.get(prefix+"/table/sv_hits?take=1").json()["total"]>1
        root=app.state.comparative.path(key)
        with zipfile.ZipFile(root/"results.zip") as z:
            assert z.testzip() is None
            assert "zero-based" in json.loads(z.read("manifest.json"))["coordinates"]
        (root/"job"/"outputs"/(item+".json")).write_text("{}")
        assert lookup(item).status_code>=400
        (root/"job"/"manifest.json").write_text("{}")
        assert client.get(prefix+"/variation").status_code>=400


def test_family_events_are_distinct_with_assessed_denominators(tmp_path):
    targets="gene_id\tfamily\ng\tpair\nr\tpair\nunstranded\tunresolved\nedge\tisolated\n"
    stats=analyze(setup(tmp_path,tables={"targets":targets}),config(),lambda:False)
    assert stats["families"]==3
    result={r["family"]:r for r in table(tmp_path,"families")}
    assert (result["pair"]["genes"],result["pair"]["hit_genes"])==("2","2")
    assert result["pair"]["DEL"]=="1"
    assert int(result["pair"]["event_gene_pairs"])>int(result["pair"]["events"])
    assert result["pair"]["intron_assessed"]=="1"
    assert result["unresolved"]["promoter_assessed"]=="0" and result["unresolved"]["promoter"]=="NA"
    assert result["isolated"]["events"]=="0"
