"""B4.1 membership conservation, missingness and handoff. Tool tables are hand written."""
from __future__ import annotations

from types import SimpleNamespace

import pytest

from phytoflow.comparative import (b4_streams, pan_inputs, pan_prep as prep, pan_prep_handoff as t1,
                                    pan_prep_io as io, pan_views)
from phytoflow.comparative.tools import hash_file

GFF = ("chr\ttest\tgene\t1\t9\t.\t+\t.\tID=g\nchr\ttest\tmRNA\t1\t9\t.\t+\t.\tID=m;Parent=g\n"
       "chr\ttest\tCDS\t1\t9\t.\t+\t0\tParent=m\n")
MM = "G003_000001\tG003_000001\nG001_000001\tG002_000001\nG001_000001\tG001_000001\n"
COUNTS = "Orthogroup\tB\tA\tC\tTotal\nOG0001\t1\t1\t0\t2\n"
MEMBERS = "Orthogroup\tA\tB\tC\nOG0001\tP000_000001\tP001_000001\t\n"
ALONE = "Orthogroup\tC\tB\tA\nOG0002\tP002_000001\t\t\n"


def batch(root, invalid=False, engine="mmseqs2"):
    inputs,out,work = root/"inputs",root/"outputs",root/"work"
    for path in (inputs,out,work):
        path.mkdir()
    materials = []
    for i,c in enumerate("ABC",1):
        genome,annotation = f"M{i:04d}.fa",f"M{i:04d}.gff3"
        (inputs/genome).write_text(">chr\nATGAAATAA\n")
        data = GFF + ("chr\ttest\tgene\t1\t9\t.\t+\t.\tID=failed\n" if c == "C" else "")
        (inputs/annotation).write_text(data.replace("\t0\t","\t.\t") if invalid and c == "A" else data)
        materials.append(dict(code=c,accession=c,species="Species",assembly_id="v1",annotation_id="v2",
                              ploidy=2,assembly_mode="primary",fasta_name=genome,gff3_name=annotation))
    settings = dict(materials=materials,cluster_engine=engine,selector="longest_cds",
                    inputs={p.name:hash_file(p) for p in inputs.iterdir()})

    def cluster(key,args,*,cwd,expect):
        assert key == "mmseqs2" and cwd == work and args == prep.mmseqs_args(2)
        assert hash_file(cwd/"representatives.faa") == hash_file(out/"representatives.faa")
        (cwd/expect[0]).write_text(MM)

    run=SimpleNamespace(inputs=inputs,out=out,threads=2,settings=settings,stats={},notify=lambda _:None,run=cluster)
    prep.execute(run,work,lambda:None)
    assert {p.name:hash_file(p) for p in inputs.iterdir()} == settings["inputs"]
    summary,handoff = t1.verify(out,settings,work)
    return out,settings,summary,handoff


def matrix(tmp_path,kind="copies",scope="strict",ack=False):
    out,_,summary,handoff=batch(tmp_path)
    data=t1.payload(out,"pp_"+"f"*24,"a"*64,kind,scope,ack,handoff,tmp_path)
    return out,summary,data


def member_index(db, engine="mmseqs2"):
    prep._member_index(db)
    for i,c in enumerate("ABC"):
        pid=f"G{i+1:03d}_000001"
        tid=f"P{i:03d}_000001" if engine=="orthofinder" else pid
        db.execute("INSERT INTO member VALUES(?,?,?,NULL,NULL)",(pid,c,tid))


def ortho(folder,counts=COUNTS,members=MEMBERS,single=ALONE):
    for name,text in zip(prep.OF_TABLES,(counts,members,single)):
        (folder/name).write_text(text)


def test_short_ids_are_global_even_for_repeated_local_names(tmp_path):
    out,_,s,_=batch(tmp_path)
    ids=list(io.rows(out/"id_map.tsv"))
    assert {r["gene_id"] for r in ids}=={"g"}
    assert [r["global_gene_id"] for r in ids]==["G001_000001","G002_000001","G003_000001"]
    assert s["columns"]==list("ABC") and s["group_method"]=="sequence_cluster"


def test_zero_valid_representatives_preserves_audit(tmp_path):
    with pytest.raises(io.Issue,match="representative"):
        batch(tmp_path,True)
    rows=list(io.rows(tmp_path/"outputs"/"materials.tsv"))
    assert [r["selected"] for r in rows]==["0","1","1"]
    assert not (tmp_path/"outputs"/"GeneCount.tsv").exists()


def test_mmseqs_stable_cluster_order_and_singleton(tmp_path):
    for i,text in enumerate([MM,"\n".join(reversed(MM.splitlines()))+"\n"]):
        with io.database(tmp_path/str(i)) as db:
            member_index(db)
            (tmp_path/"members").write_text(text)
            prep._mmseqs(db,tmp_path/"members",lambda:None)
            assert list(prep.grouped(db,list("ABC")))==[("MC0000001",[1,1,0]),("MC0000002",[0,0,1])]


def test_mmseqs_requires_total_and_unique_self_membership(tmp_path):
    for i,text in enumerate([MM+MM, MM.split("\n",1)[1],MM.replace("G003","G004"),
                             MM.replace("G003","G002",1).replace("G001","G003",1)]):
        with io.database(tmp_path/str(i)) as db,pytest.raises(ValueError):
            member_index(db)
            (tmp_path/"members").write_text(text)
            prep._mmseqs(db,tmp_path/"members",lambda:None)


def test_of_private_plain_and_compressed_proteomes(tmp_path,monkeypatch):
    def trace(run,args,*,cwd):
        assert args==prep.orthofinder_args(2) and cwd==tmp_path/"work"
        for i,c in enumerate("ABC"):
            assert (cwd/"derived"/(c+".faa.gz")).exists()
            assert (cwd/"proteomes"/(c+".faa")).read_text()==f">P{i:03d}_000001\nMK\n"
        ortho(cwd/"proteomes")
    monkeypatch.setattr(prep,"traced_orthofinder",trace)
    out,_,s,_=batch(tmp_path,engine="orthofinder")
    assert s["group_method"]=="orthogroup" and s["materials"]["C"]["unassigned"]==1
    assert list(io.rows(out/"assignments.tsv"))[-1]["orthogroup"]=="NA"
    assert s["groups"]==1 and len(list(io.rows(out/"pan_map.tsv")))==2


def test_orthofinder_count_total_and_column_set(tmp_path):
    for i,bad in enumerate([COUNTS.replace("\t2\n","\t3\n"),COUNTS.replace("B\t","D\t"),
                            COUNTS.replace("1\t1\t0","2\t0\t0")]):
        with io.database(tmp_path/str(i)) as db,pytest.raises(ValueError):
            member_index(db,"orthofinder")
            ortho(tmp_path,counts=bad)
            prep._orthogroups(db,tmp_path,list("ABC"),lambda:None)


def test_of_explicit_unassigned_does_not_excuse_missing_or_duplicate(tmp_path):
    for i,text in enumerate([ALONE.splitlines()[0]+"\n",ALONE.replace("P002","P001")]):
        with io.database(tmp_path/str(i)) as db,pytest.raises(ValueError):
            member_index(db,"orthofinder")
            ortho(tmp_path,single=text)
            prep._orthogroups(db,tmp_path,list("ABC"),lambda:None)
            prep._reconcile(db,{c:dict(selected=1) for c in "ABC"})


def test_orchestration_requires_all_real_dependency_traces():
    settings=dict(task="pan_prepare",cluster_engine="orthofinder",threads=2)
    tool={"version":"2.5.5","sha256":"a"*64}
    cmd=dict(tool="orthofinder",argv=["orthofinder",*prep.orthofinder_args(2)],seed=None,exit=0,**tool)
    calls=dict(diamond=2,mcl=1,fastme=1)
    b4_streams.verify_commands(settings,[cmd],{"orthofinder":tool},dict(dependency_trace=calls))
    for k in calls:
        with pytest.raises(ValueError):
            b4_streams.verify_commands(settings,[cmd],{"orthofinder":tool},dict(dependency_trace={**calls,k:0}))


def test_strict_count_column_missing_and_scope_separation(tmp_path):
    out,summary,d=matrix(tmp_path)
    assert d["inputs"]["primary"].splitlines()[1:]==["MC0000001\t1\t1\tNA","MC0000002\t0\t0\tNA"]
    assert summary["strict_complete"]=={"copies":0,"presence":1}
    assert d["provenance"]["matrix_sha256"]==hash_file(out/"GeneCount.tsv")
    assert set(d["inputs"])=={"analysis","primary","matrix_type","exclude","subset","soft"}
    assert d["provenance"]["occupancy"]=={"uncertain":2}


def test_presence_is_independent_of_missing_count(tmp_path):
    out,_,d=matrix(tmp_path,"presence")
    assert d["inputs"]["primary"].splitlines()[-1]=="MC0000002\t0\t0\t1"
    assert d["provenance"]["matrix_sha256"]==hash_file(out/"PAV.tsv")
    assert d["provenance"]["occupancy"]=={"private":1,"uncertain":1}


def test_eligible_requires_current_explicit_ack_and_preserves_strict_file(tmp_path):
    out,_,_,handoff=batch(tmp_path)
    before=hash_file(out/"GeneCount.tsv")
    with pytest.raises(io.Issue):
        t1.payload(out,"pp","m","copies","eligible_only",False,handoff,tmp_path)
    d=t1.payload(out,"pp","m","copies","eligible_only",True,handoff,tmp_path)
    assert d["inputs"]["primary"].splitlines()[1:]==["MC0000001\t1\t1\t0","MC0000002\t0\t0\t1"]
    assert d["provenance"]["scope"]=="eligible_only" and d["provenance"]["excluded_counts"]["C"]==1
    assert before==hash_file(out/"GeneCount.tsv")!=d["provenance"]["matrix_sha256"]


def test_eligible_recounts_members_and_rejects_tampered_observations(tmp_path):
    out,_,_,handoff=batch(tmp_path)
    observed=out/"observed_counts.tsv"
    observed.write_text(observed.read_text().replace("\t1\t1\t0","\t1\t1\t1"))
    with pytest.raises(ValueError,match="matrix mismatch"):
        t1.payload(out,"pp","m","presence","eligible_only",True,handoff,tmp_path)


def test_t1_capacity_disables_transfer_without_truncating_archives(tmp_path,monkeypatch):
    out,settings,_,h=batch(tmp_path)
    cap=h["strict"]["copies"]["bytes"]
    monkeypatch.setattr(t1,"LIMIT",cap-1)
    _,limited=t1.verify(out,settings,tmp_path)
    assert not limited["strict"]["copies"]["ready"] and limited["eligible_only"]["copies"]["ready"]
    assert len(list(io.rows(out/"GeneCount.tsv")))==2


def test_map_joins_assigned_ids_without_extra_columns(tmp_path):
    out,_,_=matrix(tmp_path)
    keys,parsed=pan_inputs.parse("pan_map",(out/"pan_map.tsv").read_text())
    assert keys==["gene_id","group_id"] and len(parsed)==3
    with pytest.raises(ValueError):
        pan_inputs.parse("pan_map","gene_id\tgroup_id\nG1\tA\nG1\tB\n")


def test_three_materials_cannot_fit_heaps_or_binary_bray_curtis():
    from phytoflow.research.genomes import _pan_analyses
    opts=SimpleNamespace(heaps=True,structure=False,features="",terms="",mapping="",distance="jaccard")
    args=({"binary":True,"classes":{"uncertain":0,"absent":0}},list("ABC"),[0,1,2],
          [["OG1","core",3,3,0]],[[1,1,1]],None)
    with pytest.raises(ValueError,match="Heaps"):
        _pan_analyses(opts,*args)
    opts.heaps,opts.structure,opts.distance=False,True,"bray_curtis"
    with pytest.raises(ValueError,match="Jaccard"):
        _pan_analyses(opts,*args)


def test_projection_accepts_only_actual_varying_scores():
    keys=["sample","axis1","axis2"]
    samples=[["A",0,0],["B",1,0],["C",0,1]]
    assert pan_views.validate("pan_scores",keys,samples)[0]==list("ABC")
    for bad in (samples[:2],samples[:2]+[["C",2,0]],samples[:2]+[["C",2,float("nan")]]):
        with pytest.raises(ValueError):
            pan_views.validate("pan_scores",keys,bad)


def test_projection_distances_require_order_symmetry_and_zero_diagonal():
    keys=["material","A","B","C"]
    good=[["A",0,1,1],["B",1,0,0],["C",1,0,0]]
    assert pan_views.validate("pan_distances",keys,good)[0]==list("ABC")
    for bad in (good[::-1], [["A",1,1,1],*good[1:]], [["A",0,.7,1],*good[1:]]):
        with pytest.raises(ValueError):
            pan_views.validate("pan_distances",keys,bad)


def test_projection_intersections_are_nonempty_unique_and_bounded():
    keys=["groups","A","B","C"]
    assert pan_views.validate("pan_intersections",keys,[[3,0,1,1]])[0]==[3]
    for bad in ([[1,0,0,0]], [[1,1,0,0],[2,1,0,0]], [[150001,1,0,0]], [[1,2,0,0]]):
        with pytest.raises(ValueError):
            pan_views.validate("pan_intersections",keys,bad)
