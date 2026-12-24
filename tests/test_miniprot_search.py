"""Declared parser controls, independent of installed search binaries."""
from pathlib import Path

import pytest

from phytoflow.comparative import locus_search, miniprot_search as mini, tools
from phytoflow.comparative.jobs import Request
from phytoflow.comparative.locus_io import sequences

CFG = Request(task="absence", source="upload", absence_backend="miniprot").portable()
SUBJECT = {"S1": dict(start=101, end=118, seqid="c", ambiguous_bp=0)}
TARGET = dict(query_id="Q1", locus_id="L", subgenome="U", seqid="c", start="101", end="118")
PROTEINS = {"Q1": "MKA"}
DNA = "ATGA" + "GTCCAG" + "AAGCTTAA"
MISS = "##PAF\tQ1\t3\t0\t0\t*\t*\t0\t0\t0\t0\t0\t0\n"


def control(minus=False, extend=True):
    """A phase-2 exon, explicit terminal stop and a nonzero genomic offset."""
    strand = "-" if minus else "+"
    pre = "##gff-version 3\n"
    start, end = (3, 18) if minus else (0, 15)
    pre += f"##PAF\tQ1\t3\t0\t3\t{strand}\tS1\t18\t{start}\t{end}\t9\t9\t0\tAS:i:20\tfs:i:0\tst:i:0\n"
    def record(kind, a, b, phase, tags):
        return f"S1\tminiprot\t{kind}\t{a}\t{b}\t20\t{strand}\t{phase}\t{tags}\n"
    pre += record("mRNA", 1, 18, ".", "ID=MP0001;Rank=1;Identity=1.0000;Target=Q1 1 3")
    pre += record("CDS", 15 if minus else 1, 18 if minus else 4, 0, "Parent=MP0001")
    lo, hi = ((1 if extend else 4), 8) if minus else (11, (18 if extend else 15))
    pre += record("CDS", lo, hi, 2, "Parent=MP0001")
    return pre + record("stop_codon", 1 if minus else 16, 3 if minus else 18, 0, "Parent=MP0001")


def parse(tmp_path, report):
    path = tmp_path / "hit.gff3"
    path.write_text(report)
    return list(mini.parse_hits(path, SUBJECT, PROTEINS))


def call(hits, *, dna=DNA, genes=None, target=TARGET, query="MKA", capped=False):
    return mini.decision(target, hits, genes or {}, SUBJECT, "S1", CFG,
                         "G"*100 + dna, query, capped=capped)


@pytest.mark.parametrize("minus", [True, False])
@pytest.mark.parametrize("extended", [True, False])
def test_spliced_orf_both_strands_and_stop_conventions(tmp_path, minus, extended):
    [h] = parse(tmp_path, control(minus, extended))
    dna = DNA.translate(locus_search.COMP)[::-1] if minus else DNA
    assert h["start"] == (104 if minus else 101) and h["end"] == (118 if minus else 115)
    assert h["coverage"] == h["identity"] == 1 and h["cds_blocks"] == 2
    result = call([h], dna=dna)
    assert result["classification"] == "unannotated_intact" and result["state"] == "unknown"
    assert result["intact_orf"] and result["gene_id"] == "NA"
    gene = dict(seqid="c", start=101, end=118, strand=h["strand"], gene_id="g", pseudogene=False)
    present = call([h], dna=dna, genes={"g": gene})
    assert present["state"] == "present" and present["gene_id"] == "g"


@pytest.mark.parametrize("before,after", [
    ("Q1\t3", "Q2\t3"), ("S1\t18", "S1\t19"), ("9\t9\t0", "10\t9\t0"),
    ("Identity=1.0000", "Identity=0.8"), ("Parent=MP0001", "Parent=MP0002"),
    ("Q1 1 3", "Q1 1 2"), ("fs:i:0", "fs:i:-1"), ("CDS\t11", "CDS\t4"),
    ("stop_codon\t16", "stop_codon\t17"), ("Rank=1", "Rank=0"),
])
def test_malformed_models_are_not_no_hits(tmp_path, before, after):
    with pytest.raises(ValueError):
        parse(tmp_path, control().replace(before, after))


def test_missing_truncated_or_contradictory_reports(tmp_path):
    assert parse(tmp_path, MISS) == []
    for report in ("", "##gff-version 3", control().split("\n")[1], control() + MISS, MISS + MISS):
        with pytest.raises(ValueError):
            parse(tmp_path, report)


def test_independent_evidence_miss_and_disruption_are_conservative(tmp_path):
    [h] = parse(tmp_path, control())
    assert call([])["state"] == "unknown"
    assert call([h], capped=True)["classification"] == "partial_hit"
    assert call([h], dna=DNA[:-3]+"AAA")["classification"] == "partial_hit"
    assert call([dict(h, blocks=[(101,104,0), (111,118,1)])])["classification"] == "partial_hit"
    for change in ({"frameshifts": 1}, {"internal_stops": 1}):
        r = call([dict(h, **change)])
        assert r["classification"] == "pseudogene" and r["state"] == "unknown" and not r["intact_orf"]
    assert call([h, dict(h, seqid="other")])["state"] == "conflict"
    event = dict(TARGET, event="independent_deletion", source="record", evidence="confirmed", end="600")
    assert call([h], target=event)["state"] == "conflict"
    query = "ACDEFGHIKLMNPQRSTVWY" * 3
    miss = call([], target=event, query=query)
    blast = locus_search.decision(event, [], {}, SUBJECT, "S1", CFG, query=query)
    assert miss["state"] == "unknown" and blast["state"] == "reliable_absence"
    row, side = mini.compare(blast, dict(miss, code="P", accession="line"))
    assert side["comparison"] == "independent_absence_both_missed"
    assert row["state"] == "reliable_absence"


@pytest.mark.parametrize("state,classification,location,expected", [
    ("unknown", "partial_hit", "c", "unknown"), ("present", "annotated_present", "d", "conflict"),
    ("conflict", "ambiguous_hit", "c", "conflict"), ("unknown", "pseudogene", "c", "conflict")])
def test_comparison_never_averages_scores_or_erases_original_calls(tmp_path, state, classification, location, expected):
    [h] = parse(tmp_path, control())
    m = dict(call([h]), code="P", accession="line", state="present", classification="annotated_present", gene_id="g")
    t = dict(m, state=state, classification=classification, seqid=location, identity=0.8)
    merged, side = mini.compare(t, m)
    assert merged["state"] == expected and merged["identity"] is None and merged["gene_id"] == "NA"
    assert side["tblastn_identity"] == 0.8 and side["miniprot_identity"] == 1
    assert side["tblastn_classification"] == classification and side["miniprot_terminal_stop"]
    assert m["identity"] == 1 and m["gene_id"] == "g"


def test_one_perfect_window_cannot_suppress_another(tmp_path):
    subject = tmp_path / "subject.fa"
    subject.write_text(">S1\nAAAG\n>S2\nCCT\n>S3\nTTAA\n")
    targets = [dict(TARGET, seqid="c", start="1", end="4"),
               dict(TARGET, seqid="c", start="3", end="5"),
               dict(TARGET, seqid="NA", start="NA", end="NA", query_id="Q2")]
    windows = {("c",1,4):"S1", ("c",3,5):"S2"}
    subjects = {k: {"full": k == "S3"} for k in ("S1", "S2", "S3")}
    seen = {}
    for sid, path, subset, names in mini.scopes(subject, subjects, windows, targets):
        assert isinstance(path, Path)
        assert set(subset) == set(dict(sequences(path)))
        seen[sid] = names
    assert seen == {"S1":{"Q1"}, "S2":{"Q1"}, None:{"Q2"}}


def test_explicit_dependencies_and_no_automatic_fallback(tmp_path, monkeypatch):
    from phytoflow.comparative import runtime
    assert Request().absence_backend == "tblastn"
    for mode, expected in [("tblastn", ("tblastn",)), ("miniprot", ("miniprot",)), ("both", ("tblastn", "miniprot"))]:
        group = tools.dependency_group(dict(CFG, absence_backend=mode))
        assert tools.REQUIRES[group] == expected
    with pytest.raises(ValueError):
        Request(absence_backend="miniprot")
    for override in [{"absence_backend": "auto"}, {"backend": "ssh", "profile_id": "p", "threads": 9}]:
        with pytest.raises(ValueError):
            Request(task="absence", source="upload", **override)
    (tmp_path / "inputs").mkdir()
    (tmp_path / "inputs" / "placeholder").write_text("test")
    monkeypatch.setattr(tools.shutil, "which", lambda *a, **k: None)
    monkeypatch.setattr(mini, "search", lambda *_: pytest.fail("Missing dependencies"))
    cfg = dict(CFG, absence_backend="both", inputs=runtime.fingerprints(tmp_path / "inputs"))
    result = runtime.execute(tmp_path, cfg, lambda *_: None, lambda: False)
    assert result["status"] == "failed" and "tblastn" in result["error"] and "miniprot" in result["error"]
