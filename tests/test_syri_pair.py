"""B4.2 deterministic coordinates. No external executable or study data are required."""
from __future__ import annotations

import gzip
import json
import zipfile

import pytest

from phytoflow.comparative import (pan_prep_io as io, syri_pair as pair, syri_pair_events as event,
                                    syri_pair_project as project, sv_io)
from phytoflow.comparative.tools import save


def paths(root, ref=">R\nAACGT\n", qry=">Q\nCATG\n", rows="P1\tR\tQ\t5\t4\t+\n"):
    inputs={k:root/k for k in ("ref","qry","pairs")}
    for k,value in (("ref",ref),("qry",qry),("pairs",io.tsv_line(io.PAIRS)+rows)):
        inputs[k].write_text(value,encoding="utf-8")
    return inputs


def test_complete_pairs_sorted_by_id_not_length(tmp_path):
    data=paths(tmp_path,">R\nAACGT\n>S\nCCC\n",">Q\nCATG\n>T\nTGT\n",
               "Z\tR\tQ\t5\t4\t+\nA\tS\tT\t3\t3\t+\n")
    counts,details=pair.inspect(data,tmp_path)
    assert counts["G"]==15 and details["pairs"][0]["ref_seqid"]=="S"
    assert [r["ratio"] for r in details["pairs"]]==[1,.8]


def test_missing_extra_and_wrong_length_include_bp(tmp_path):
    data=paths(tmp_path,rows="P1\tMissing\tQ\t7\t8\t+\n")
    with pytest.raises(io.Issue) as exc:
        pair.inspect(data,tmp_path)
    report=exc.value.report
    assert report["missing"]["ref"]==[{"name":"R","bp":5}]
    assert report["extra"]["ref"]==[{"name":"Missing","bp":7}]
    assert report["wrong_length"][0]["expected"]==4


def test_repeated_names_or_unknown_orientation(tmp_path):
    data=paths(tmp_path,rows="P1\tR\tQ\t5\t4\t+\np1\tR\tQ\t5\t4\t?\n")
    with pytest.raises(io.Issue) as exc:
        pair.inspect(data,tmp_path)
    assert len(exc.value.report["repeated"])==3 and exc.value.report["invalid_orientation"]==[3]


def test_length_ratio_threshold_inclusive(tmp_path):
    data=paths(tmp_path,qry=">Q\nCA\n",rows="P1\tR\tQ\t5\t2\t+\n")
    with pytest.raises(io.Issue):
        pair.inspect(data,tmp_path)
    data=paths(tmp_path,ref=">R\nAACG\n",qry=">Q\nCA\n",rows="P1\tR\tQ\t4\t2\t+\n")
    assert pair.inspect(data,tmp_path)[1]["pairs"][0]["ratio"]==.5


def test_duplicate_ambiguous_and_reserved_fasta_ids(tmp_path):
    for ref in (">R\nAACGT\n>r\nAACTG\n",">R\nNNNNN\n",">NA\nAACGT\n",">R\nAAA\n>S\nAAA\n"):
        with pytest.raises(ValueError):
            pair.inspect(paths(tmp_path,ref),tmp_path)


def test_reverse_query_copy_and_cut_roundtrip(tmp_path):
    data=paths(tmp_path,qry=">Q\nTGTA\n",rows="P1\tR\tQ\t5\t4\t-\n")
    with pair.open_pair(data,tmp_path) as p:
        assert p.interval("qry","C0001",0,3)==(1,4)
        assert p.interval("qry","C0001",3,3)==(1,1)
        p.materialize(tmp_path,tmp_path)
        assert (tmp_path/"qry.fa").read_bytes()==b">C0001\nTACA\n"
        assert pair.strand("-",True)=="+" and pair.strand("+",True)=="-"
        assert data["qry"].read_text()==">Q\nTGTA\n"


def test_extended_cigar_hard_clips_gaps_and_reverse_query():
    spans=list(pair.cigar_intervals("2H1S3=1X2I1D2=1S",4,20,12,True))
    assert spans==[((4,7),(6,9)),((7,8),(5,6)),((9,11),(1,3))]
    for malformed in ("5M","1H4=","*","5=oops"):
        with pytest.raises(ValueError):
            list(pair.cigar_intervals(malformed,0,4,4,False))


def test_union_removes_overlaps_without_double_counting():
    assert list(pair.union([(0,3),(1,6),(6,9),(12,16)]))==[(0,9),(12,16)]
    with pytest.raises(ValueError):
        list(pair.union([(1,5),(0,8)]))


def test_sam_supplementary_and_secondary_coverage(tmp_path):
    template="C0001\t{}\tC0001\t1\t60\t{}\t*\t0\t0\t*\t*\n"
    data=paths(tmp_path)
    sam=tmp_path/"align.sam"
    sam.write_text("@SQ\tSN:C0001\tLN:5\n"+template.format(0,"4=")+template.format(2048,"3=1H")+
                   template.format(256,"4="))
    with pair.open_pair(data,tmp_path) as p,io.database(tmp_path/"db") as db:
        results=pair.parse_sam(sam,p,db)
        cov=pair.coverage(tmp_path,p,db)
        assert results["secondary"]==results["supplementary"]==1
        assert cov["ref"]["unmapped"]==1 and cov["qry"]["unmapped"]==0


def test_thread_split_command_order_and_bam_guard(tmp_path):
    commands=pair.commands(4)
    assert [k for k,_ in commands]==["minimap2","samtools","samtools","samtools","syri"]
    assert [a[0] for _,a in commands[1:4]]==["sort","quickcheck","index"]
    assert "3" in commands[0][1] and commands[-1][1][-4:]==["-F","B","--nc","1"]
    with pytest.raises(ValueError):
        pair.commands(1)
    broken=tmp_path/"align.bam"
    broken.write_bytes(gzip.compress(b"BAM\1"))
    with pair.open_pair(paths(tmp_path),tmp_path) as p,pytest.raises(ValueError):
        pair.verify_bam(broken,p,1)


def roundtrip(variant, second=None):
    bed,vcf,notes=event.representations(variant,"V1","R",second,"A","PASS",evaluated=True)
    a=sv_io.bed(io.tsv_line(bed).strip(),1)
    b=sv_io.vcf(io.tsv_line(vcf).strip(),1,[])
    assert all(a[k]==b[k] for k in ("variant_id","svtype","chrom","start0","end0","length","chrom2","start2"))
    assert not notes
    return bed,vcf


def test_del_clipped_anchor_exact_reference_span():
    bed,vcf=roundtrip(("DEL",100,150,50,None,None))
    assert bed[1:3]==[100,150] and vcf[1]==100 and "END=150;SVLEN=-50" in vcf[7]


def test_insertion_is_one_cut_no_fake_interval():
    bed,vcf=roundtrip(("INS",100,100,50,None,None))
    assert bed[1:3]==[100,100] and vcf[1]==100 and "END=100;SVLEN=50" in vcf[7]


def test_inversion_has_one_parent_and_no_svlen():
    _,vcf=roundtrip(("INV",100,160,60,None,None))
    assert "SVLEN" not in vcf[7] and event.CHILDREN["INVAL"]=="INV"


def test_duplication_has_reference_span_and_no_implied_dosage():
    _,vcf=roundtrip(("DUP",5,20,15,None,None))
    assert len(vcf)==8 and vcf[7]=="SVTYPE=DUP;END=20"


def test_translocation_projects_only_unique_two_sided_reference_flanks(tmp_path):
    v=("TRA",5,6,None,"C0002",20)
    bed,vcf=roundtrip(v,"R2")
    assert bed[-3:]==["R2",20,"."] and vcf[1]==6 and "CHR2=R2;POS2=21" in vcf[7]
    assert event.signature(v,"R","R2")==event.signature(("TRA",20,21,None,"C0001",5),"R2","R")
    with io.database(tmp_path/"db") as db:
        db.execute("CREATE TABLE aligned(ref,qry,a,b,c,d,rev)")
        row=dict(qry="C0002",a=6,b=15,c=21,d=30)
        db.execute("INSERT INTO aligned VALUES('C0002','C0002',0,20,0,20,0)")
        assert event._project_recipient(db,row) is None
        db.execute("INSERT INTO aligned VALUES('C0002','C0002',20,50,30,60,0)")
        assert event._project_recipient(db,row)==("C0002",20)


def test_chromosome_start_bed_only_when_qc_passed():
    for v in (("DEL",0,50,50,None,None),("INS",0,0,50,None,None)):
        bed,vcf,reasons=event.representations(v,"x","R",None,None,"PASS",evaluated=True)
        assert bed and not vcf and "no_left_anchor" in reasons
        assert event.representations(v,"x","R",None,None,".",evaluated=False)[:2]==(None,None)


def test_unassessed_and_automatic_pass_cannot_be_promoted_by_bed():
    for source in (".","PASS"):
        bed,vcf,_=event.representations(("INV",2,21,19,None,None),"V","R",None,"A",source,evaluated=False)
        assert bed is None and vcf[6]=="."
    with pytest.raises(ValueError):
        event.representations(("DEL",1,2,1,None,None),"V","R",None,"A","FAIL",evaluated=True)


def syri_case(root, *, empty=False, conflict=False, bad_parent=False):
    ref="A"*100+"C"*50+"G"*150
    qry="A"*100+"G"*150+"T"*50
    files=paths(root,">R\n"+ref+"\n",">Q\n"+qry+"\n","p\tR\tQ\t300\t300\t+\n")
    files["ref_gff3"]=root/"genes"
    files["ref_gff3"].write_text("##gff-version 3\n##sequence-region R 1 300\nR\tT\tgene\t101\t160\t.\t+\t.\tID=g\n")
    out,raw=root/"outputs",root/"raw"
    out.mkdir()
    raw.mkdir()
    name="C0001"
    source=[(1,300,"-","-",1,300,"SYN1","-","SYN"),(1,300,"-","-",1,300,"SYNAL1","SYN1","SYNAL")]
    if not empty:
        source.extend([(100,150,"A"+"C"*50,"A",100,100,"DEL1","SYN1","DEL"),
                       (300,300,"G","G"+"T"*50,250,300,"INS1","MISSING" if bad_parent else "SYN1","INS"),
                       (75,75,"A","C",75,75,"SNP1","SYN1","SNP")])
    vcf="##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    rawtable=""
    for a,b,r,q,c,d,key,parent,kind in source:
        rawtable+=io.tsv_line([name,a,b,r,q,name,c,d,key,parent,kind,"-"])
        info=f"END={b};ChrB={name};StartB={c};EndB={d};Parent={'.' if parent=='-' else parent};DupType=."
        vcf+=io.tsv_line([name,a,key,r if r!="-" else "N",q if q!="-" else f"<{kind}>",".","PASS",info])
    (raw/"syri.out").write_text(rawtable)
    (raw/"syri.vcf").write_text(vcf.replace("END=150;","END=151;") if conflict else vcf)
    with pair.open_pair(files,root) as p,io.database(root/"db") as db:
        p.materialize(root,out)
        sam=root/"align.sam"
        sam.write_text("@SQ\tSN:C0001\tLN:300\nC0001\t0\tC0001\t1\t60\t100=50D150=50I\t*\t0\t0\t*\t*\n")
        pair.parse_sam(sam,p,db)
        summary=event.convert(raw,out,p,db,"RefV1")
        summary["coverage"]=pair.coverage(out,p,db)
        save(out/"summary.json",summary)
    settings=dict(reference={"assembly_id":"RefV1"})
    verified,handoff=project.verify(out,settings,root,files)
    return out,settings,files,verified,handoff


def test_indel_source_evidence_normalizes_one_anchor_and_excludes_snp(tmp_path):
    out,_,_,summary,handoff=syri_case(tmp_path)
    assert summary["parent_events"]==summary["child_blocks"]==1 and summary["normalized"]==2
    assert summary["excluded_types"]=={"SNP":1} and handoff["vcf"]["ready"]
    assert summary["coverage"]["qry"]["unmapped"]==50
    rows=list(io.rows(out/"event_map.tsv"))
    assert [(r["start0"],r["end0"]) for r in rows]==[("100","150"),("300","300")]


def test_empty_event_files_remain_header_only_and_disabled(tmp_path):
    out,_,_,summary,h=syri_case(tmp_path,empty=True)
    assert not summary["vcf"] and not h["bed"]["ready"] and not h["vcf"]["ready"]
    assert (out/"variants.vcf").read_text()==event.vcf_header("RefV1")
    assert not list(io.rows(out/"variants.bed"))


def test_conflicting_vcf_and_orphan_indel_are_audited(tmp_path):
    _,_,_,summary,_=syri_case(tmp_path,conflict=True,bad_parent=True)
    assert not summary["vcf"] and summary["reasons"]["source_conflict"]==1
    assert summary["reasons"]["unverified_indel_parent"]==1


def test_filtered_review_binds_options_to_identical_zip_bytes(tmp_path):
    out,settings,files,_,_=syri_case(tmp_path)
    checks=[]
    for i in (0,1):
        directory=tmp_path/str(i)
        directory.mkdir()
        opts=project.options({"sv_allow_unfiltered":bool(i)})
        archive,review,audit=project.project(out,directory,"f"*64,settings,files,"vcf",opts)
        checks.append((review,audit))
        with zipfile.ZipFile(archive) as z:
            assert set(z.namelist())=={"project.json","annotation.gff3.gz","variants.vcf"}
            assert set(json.loads(z.read("project.json")))=={"format","assembly","source"}
        assert review["total"]==2 and review["eligible"]==i*2
    assert checks[0][1]["zip_sha256"]==checks[1][1]["zip_sha256"]
    assert checks[0][0]["settings_sha256"]!=checks[1][0]["settings_sha256"]
    assert checks[0][0]["excluded_by_reason"]=={"filter_not_assessed":2}


def test_strict_options_fixed_no_samples_and_size_threshold(tmp_path):
    for opts in ({"sv_flank_bp":True},{"sv_min_size":0},{"sv_allow_unfiltered":1},
                 {"sv_min_dp":4},{"sv_independent_targets":True},{"promoter_bp":999}):
        with pytest.raises(ValueError):
            project.options(opts)
    out,*_=syri_case(tmp_path)
    opts=project.options({"sv_allow_unfiltered":True,"sv_min_size":51})
    assert opts["sv_min_gq"]==opts["sv_min_dp"]==0 and not opts["sv_independent_targets"]
    review=project.review(out/"variants.vcf","vcf",opts,"a"*64)
    assert review["eligible"]==0 and review["excluded_by_reason"]=={"below_minimum":2}


def test_only_verified_complete_region_can_repair_sequence_region(tmp_path):
    genome=io.Genome(paths(tmp_path)["ref"],tmp_path/"dna",pair=True)
    for i,record in enumerate(["R\tT\tgene\t1\t3\t.\t+\t.\tID=g\n",
                               "##sequence-region R 1 4\nR\tT\tgene\t1\t3\t.\t+\t.\tID=g\n",
                               "R\tT\tregion\t1\t5\t.\t+\t.\tID=r\nR\tT\tgene\t1\t3\t.\t+\t.\tID=g\n"]):
        folder=tmp_path/str(i)
        folder.mkdir()
        source,target=folder/"src",folder/"copy.gz"
        source.write_text(record)
        if i<2:
            with pytest.raises(io.Issue):
                project._annotation(source,target,genome,folder)
        else:
            audit=project._annotation(source,target,genome,folder)
            assert audit["added_regions"]==["R"] and b"##sequence-region R 1 5" in gzip.decompress(target.read_bytes())


def test_project_builder_preview_is_separate_from_filter_review(tmp_path):
    from phytoflow.comparative.project_builder import preview
    out,settings,files,_,_=syri_case(tmp_path)
    directory=tmp_path/"project"
    directory.mkdir()
    opts=project.options({})
    archive,review,audit=project.project(out,directory,"c"*64,settings,files,"vcf",opts)
    result=preview(tmp_path,dict(task="sv",**opts),archive.read_bytes())
    assert result["ready"] and result["sha256"]==audit["zip_sha256"]
    assert result["counts"]["variants"]==2 and not review["eligible"]


def test_memory_uses_combined_assembly_bases(tmp_path):
    from phytoflow.comparative import b4_streams

    files = paths(tmp_path)
    counts, _ = pair.inspect(files, tmp_path)
    counts["S"] = sum(p.stat().st_size for p in files.values())
    plan = b4_streams.resource_plan(b4_streams.SYRI, counts, 2)
    assert counts["G"] == 5 + 4
    assert plan["required_ram_bytes"] == 2 * io.GiB + 12 * (5 + 4)
