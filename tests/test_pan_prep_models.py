"""B4.1 transcript audit, hand-computed nuclear CDS fixtures."""
from __future__ import annotations

import gzip

import pytest

from phytoflow.comparative import pan_prep_io as io, pan_prep_models as models


def feature(kind, a, b, tags, phase=".", strand="+", seq="chr"):
    return f"{seq}\ttest\t{kind}\t{a}\t{b}\t.\t{strand}\t{phase}\t{tags}\n"


def tx(length=9, name="t", strand="+", parent="g"):
    return feature("mRNA", 1, length, f"ID={name};Parent={parent}", strand=strand)


def gene(length=9, strand="+", extra=""):
    return feature("gene", 1, length, "ID=g"+extra, strand=strand)


def cds(a=1, b=9, phase="0", parent="t", strand="+", seq="chr"):
    return feature("CDS", a, b, "Parent="+parent, phase, strand, seq)


def audit(tmp_path, features, dna="ATGAAATAA", selector="longest_cds"):
    (tmp_path/"genome").write_text(">chr description\n"+dna+"\n", encoding="utf-8")
    (tmp_path/"annotation").write_text(features, encoding="utf-8")
    genome = io.Genome(tmp_path/"genome", tmp_path/"dna")
    rows, parts, reps, excluded = [], [], [], []

    def rep(index, item):
        reps.append(item)
        return f"G001_{index:06d}"

    def record(*args, rank, score):
        row = dict(zip(io.AUDIT, map(str, args)))
        io.audit_record(row)
        rows.append(dict(row, rank=rank, score=score))

    with io.database(tmp_path/"db") as db:
        estimates = models.scan(tmp_path/"annotation", genome, db)
        stats = models.select(db, genome, "A", selector, lambda *r:parts.append(r), record, rep,
                              lambda *r:excluded.append(r))
    return stats, rows, parts, reps, excluded, estimates


def test_positive_cross_exon_phase(tmp_path):
    dna = "ATGACCAATAA"
    s,r,p,reps,_,estimate = audit(tmp_path, gene(11)+tx(11)+cds(7,11,"2")+cds(1,4), dna)
    assert [row[-2:] for row in p] == [("0",0),("2",2)]
    assert reps[0]["protein"] == "MK" and reps[0]["coding"] == "ATGAAA"
    assert r[0]["cds_bp"] == "9" and r[0]["score"] == 6 and s["selected"] == 1
    assert estimate["protein_bytes"] >= 3


def test_negative_cross_exon_phase(tmp_path):
    gff = gene(11,"-")+tx(11,strand="-")+cds(1,5,"2",strand="-")+cds(8,11,strand="-")
    _,rows,parts,reps,_,_ = audit(tmp_path, gff, "TTATTGGTCAT")
    assert [r[4] for r in parts] == [8,1]
    assert reps[0]["raw"] == "ATGAAATAA" and reps[0]["protein"] == "MK"
    assert rows[0]["strand"] == "-"


def test_missing_phase_is_not_zero(tmp_path):
    s,rows,parts,_,cells,_ = audit(tmp_path, gene()+tx()+cds(1,4)+cds(5,9,"."))
    assert parts[-1][-2:] == (".",2) and rows[0]["reasons"] == "phase_missing"
    assert s["selected"] == 0 and cells == [("A","*","unresolved_model",1)]


def test_wrong_phase_and_partial_first(tmp_path):
    _,rows,_,_,_,_ = audit(tmp_path, gene()+tx()+cds(1,4,"1")+cds(5,9,"0"))
    assert rows[0]["reasons"] == "partial_5prime,phase_mismatch"


def test_overlapping_and_mixed_strand_rejected(tmp_path):
    _,r,_,_,_,_ = audit(tmp_path, gene()+tx()+cds(1,5)+cds(5,9,"1",strand="-"))
    assert {"mixed_strand", "overlapping_cds"} <= set(r[0]["reasons"].split(","))


def test_separate_adjacent_stop(tmp_path):
    gff = gene()+tx()+cds(1,6)+feature("stop_codon",7,9,"Parent=t")
    _,rows,_,reps,_,_ = audit(tmp_path,gff)
    assert reps[0]["raw"] == "ATGAAA" and reps[0]["coding"] == "ATGAAA"
    assert rows[0]["terminal_stop"] == "TAA" and rows[0]["reasons"] == "stop_separate"


def test_stop_spans_splice_junction(tmp_path):
    gff = gene(13)+tx(13)+cds(1,6)+feature("exon",1,7,"Parent=t")+feature("exon",12,13,"Parent=t")
    gff += feature("stop_codon",7,7,"Parent=t")+feature("stop_codon",12,13,"Parent=t")
    _,rows,_,reps,_,_ = audit(tmp_path,gff,"ATGAAATCCCCAA")
    assert rows[0]["terminal_stop"] == "TAA" and reps[0]["protein"] == "MK"


def test_overlapping_terminal_declaration_counted_once(tmp_path):
    gff = gene()+tx()+cds()+feature("stop_codon",7,9,"Parent=t")
    _,rows,_,reps,_,_ = audit(tmp_path,gff)
    assert rows[0]["reasons"] == "NA" and reps[0]["coding"] == "ATGAAA"


def test_partial_stop_overlap_fails(tmp_path):
    gff = gene(10)+tx(10)+cds()+feature("stop_codon",8,10,"Parent=t")
    _,rows,_,_,_,_ = audit(tmp_path,gff,"ATGAAATAAA")
    assert rows[0]["reasons"] == "stop_unverified"


def test_no_inferred_downstream_stop(tmp_path):
    _,rows,_,_,_,_ = audit(tmp_path,gene()+tx()+cds(1,6))
    assert rows[0]["reasons"] == "partial_model" and rows[0]["terminal_stop"] == "NA"


def test_ambiguous_and_nonstandard_start(tmp_path):
    _,rows,_,_,_,_ = audit(tmp_path,gene()+tx()+cds(),"CTGANATAA")
    assert rows[0]["reasons"] == "ambiguous_cds,nonstandard_start"


def test_internal_stop_disqualifies_model(tmp_path):
    _,rows,_,_,_,_ = audit(tmp_path,gene()+tx()+cds(),"ATGTAGTAA")
    assert rows[0]["reasons"] == "internal_stop" and rows[0]["protein_id"] == "NA"


def test_complete_length_required(tmp_path):
    _,rows,_,_,_,_ = audit(tmp_path,gene()+tx()+cds(1,8))
    assert "frame_length" in rows[0]["reasons"]


def test_different_stop_conventions_tie_by_decoded_id(tmp_path):
    gff = gene()+tx(name="B")+cds(parent="B")+tx(name="%41")+cds(1,6,parent="A")
    gff += feature("stop_codon",7,9,"Parent=A")
    for mode in ("longest_cds","longest_protein"):
        d=tmp_path/mode
        d.mkdir()
        s,rows,_,_,_,_ = audit(d,gff,selector=mode)
        assert [r["transcript_id"] for r in rows] == ["A","B"]
        assert rows[1]["reasons"] == "id_tie" and (s["eligible"],s["selected"]) == (2,1)


def test_bad_model_does_not_shadow_valid_alternative(tmp_path):
    gff = gene()+tx()+cds(phase=".")+tx(name="u")+cds(parent="u")
    s,rows,_,_,exceptions,_ = audit(tmp_path,gff)
    assert s["excluded"] == 1 and s["unresolved"] == 0 and not exceptions
    assert rows[0]["transcript_id"] == "u" and rows[0]["selected"] == "1"


def test_orphan_and_empty_gene_keep_source_lines(tmp_path):
    s,rows,parts,_,_,_ = audit(tmp_path,gene()+cds(parent="missing"))
    assert s["unresolved"] == 2 and len(parts) == 1
    assert [r["source_lines"] for r in rows] == ["1","2"]
    assert rows[0]["cds_bp"] == "NA" and rows[1]["gene_id"] == "NA"


def test_pseudogene_out_of_scope(tmp_path):
    s,r,_,_,cells,_ = audit(tmp_path,gene(extra=";pseudo=true")+tx()+cds())
    assert "out_of_scope" in r[0]["reasons"] and not cells and not s["unresolved"]


def test_repeated_id_and_inconsistent_split_cds(tmp_path):
    for i,gff in enumerate([gene()+tx()+tx(),gene()+gene(),
                            gene()+tx()+feature("CDS",1,4,"ID=X;Parent=t","0")+
                            feature("CDS",5,9,"ID=X;Parent=v","2")]):
        folder=tmp_path/str(i)
        folder.mkdir()
        with pytest.raises(io.Issue,match="Conflicting"):
            audit(folder,gff)


def test_graph_cycle_blocks_before_translation(tmp_path):
    with pytest.raises(io.Issue,match="Cycle"):
        audit(tmp_path,gene(extra=";Parent=t")+tx()+cds())


def test_percent_decoding_once_and_parent_split(tmp_path):
    assert models.attributes("Parent=x%2Cy,z")[1] == ["x,y","z"]
    for attrs in ("ID=bad%09", "ID=bad%250A", "ID=bad%Q0", "ID=A;ID=B", "Parent=a,%61"):
        with pytest.raises(ValueError):
            models.attributes(attrs)
    s,_,_,reps,_,_ = audit(tmp_path,cds(parent="t%2C1")+tx(name="t%2C1")+gene())
    assert s["selected"] == 1 and reps[0]["audit"][4] == "t,1"


def test_shared_split_cds_counted_for_each_parent(tmp_path):
    gff = gene()+tx(name="x")+tx(name="y")+feature("CDS",1,4,"ID=c;Parent=x,y","0")
    gff += feature("CDS",5,9,"ID=c;Parent=y,x","2")
    s,r,parts,_,_,_ = audit(tmp_path,gff)
    assert len(parts) == 4 and s["eligible"] == 2 and r[1]["reasons"] == "id_tie"


def test_coordinate_errors_and_truncated_gzip(tmp_path):
    s,r,_,_,_,_ = audit(tmp_path,gene()+tx()+cds(1,12)+cds(1,9,seq="other"))
    assert s["unresolved"] == 1 and {"out_of_bounds","missing_seqid"} <= set(r[0]["reasons"].split(","))
    bad = tmp_path/"bad.gz"
    bad.write_bytes(gzip.compress(b">chr\nATGAAATAA\n")[:-5])
    with pytest.raises(EOFError):
        io.Genome(bad,tmp_path/"bad.idx")
