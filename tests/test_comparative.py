"""Portable contract checks. These fixtures do not claim an external program ran."""
from __future__ import annotations

import gzip
import hashlib
import json
import threading
import zipfile

import pytest
from pydantic import ValidationError

from phytoflow.comparative import bridge, jobs, pack, projects, runtime, tools
from phytoflow.comparative.sequences import codon_reason
from phytoflow.comparative.family import KEY, reference_status
from phytoflow.comparative.results import intervals
from phytoflow.comparative.species import assignments, proteome


def test_reference_labels_require_a_local_verified_source():
    record = {"reference_check": "matched"}
    assert reference_status({"origin": "verified_example"}, record) == "matched"
    assert reference_status({"origin": "user_supplied"}, record) == "unverified"
    assert reference_status({}, record) == "unverified"


@pytest.mark.parametrize("spans", [
    [[0, 10]], [[8, 11]], [[3, 2]], [[2, 5], [5, 7]], [[2, 2.5]], [[True, 3]], [1, 2],
])
def test_structure_tracks_need_valid_gene_intervals(spans):
    row = dict(member_id="m", start=1, end=10, exons=spans)
    with pytest.raises(ValueError):
        intervals(row, "exons")
    assert intervals(dict(row, exons=[]), "exons") == []
    assert intervals(dict(row, exons=[[6, 8], [2, 3]]), "exons") == [[2, 3], [6, 8]]


def archive(tmp_path, entries):
    path = tmp_path / "project.zip"
    with zipfile.ZipFile(path, "w") as z:
        for name, value in entries:
            z.writestr(name, value)
    return path


@pytest.mark.parametrize("name", [
    "../project.json", "/a", "a//b", "a\\b", "CON.json", "A:x", "./a", "inputs/bad.",
    "x/../b", "file ", "aux.txt", "a\rb", "z/?", "",
])
def test_names_are_portable(name):
    with pytest.raises(ValueError):
        bridge.checked_name(name)


@pytest.mark.parametrize("name", ["a.py", "models/x.fna.gz", "run.json", "workspace.cmd", "settings.json"])
def test_upload_allows_only_declared_data(tmp_path, name):
    path = archive(tmp_path, [(name, "unrecognized")])
    with pytest.raises(ValueError):
        bridge.unpack(path, tmp_path, projects.allowed)


@pytest.mark.parametrize("links", [True, False])
def test_reject_links_and_case_collisions(tmp_path, links):
    f = zipfile.ZipInfo("X.jsonl.gz")
    f.external_attr = (0o120777 if links else 0o100600) << 16
    path = archive(tmp_path, [(f, "x"), ("x.jsonl.gz", "y")])
    with pytest.raises(ValueError):
        bridge.unpack(path, tmp_path, projects.allowed)


def project_zip(tmp_path, *, code="B", species="second species", digest=None, extra=()):
    taxa = [
        dict(code=c, species=sp, accession="one", assembly_version="1", annotation_version="2")
        for c, sp in [("A", "first species"), (code, species)]
    ]
    if digest:
        taxa[0]["records_sha256"] = digest
    project = dict(format="phytoflow.family/1", species=taxa, origin="verified_example")
    return archive(tmp_path, [("project.json", json.dumps(project)), ("family.hmm", ""),
                              ("A.jsonl.gz", b"input1"), ("B.jsonl.gz", b"input2"), *extra])


@pytest.mark.parametrize("kwargs", [
    {"code": "a"}, {"species": "first species"}, {"digest": "0"*64},
    {"extra": [("A.fna.gz", b"dna")]}, {"extra": [("X.jsonl.gz", b"other")]},
])
def test_identity_and_checksum_are_required(tmp_path, kwargs):
    f = project_zip(tmp_path, **kwargs)
    projects_folder = tmp_path / "stage"
    projects_folder.mkdir()
    with pytest.raises(ValueError):
        projects.stage(projects_folder, "family", f)


def test_upload_cannot_label_itself_as_the_verified_example(tmp_path):
    f = project_zip(tmp_path)
    work = tmp_path / "stage"
    work.mkdir()
    projects.stage(work, "family", f)
    obj = json.loads((work / "inputs" / "project.json").read_bytes())
    assert obj["origin"] == "user_supplied"
    assert KEY == ("species", "accession", "assembly_version", "annotation_version", "gene_id")
    assert obj["species"][0]["records_sha256"] == hashlib.sha256(b"input1").hexdigest()


@pytest.mark.parametrize("options", [
    {"backend":"other"}, {"backend":"ssh"}, {"threads":0}, {"seed":0}, {"task":"arbitrary"},
    {"bin_dirs":["x\ny"]}, {"evalue":-1}, {"samples":199}, {"source":"upload"}, {"cmd":"anything"},
])
def test_settings_are_not_commands(options):
    with pytest.raises(ValidationError):
        jobs.Request(**options)


@pytest.mark.parametrize(("dna", "result"), [
    ("ATGTAA", "eligible"), ("ATG", "eligible"), ("", "missing_cds"), ("ATGT", "incomplete_codon"),
    ("ATGTAGGGT", "internal_stop"), ("ATGNNN", "ambiguous_codon"), ("ATGAAT", "translation_mismatch"),
])
def test_codon_screen(dna, result):
    assert codon_reason(dna, "M") == result


def test_missing_tools_block_run_and_leave_auditable_archive(monkeypatch, tmp_path):
    monkeypatch.setattr(tools.shutil, "which", lambda *a, **kw: None)
    monkeypatch.setattr(runtime, "family", lambda *a: pytest.fail("Unexpected analysis"))
    manager = jobs.Jobs(tmp_path, None)
    cfg = jobs.Request(source="upload", task="family")
    task = manager.submit(cfg, project_zip(tmp_path).read_bytes())
    manager.pool.shutdown(wait=True)
    info = manager.status(task["key"])
    assert task["status"] == "queued" and info["status"] == "failed"
    assert "Unavailable tools" in info["error"]
    assert set(info["preflight"]["tools"]) == set(tools.SPECS)
    assert len(tools.SPECS) == 25
    assert "tblastn" in info["preflight"]["tools"] and tools.REQUIRES["absence"]==("tblastn",)
    assert all(r["state"] == "missing" and r["repair"] for r in info["preflight"]["tools"].values())
    target = manager.download(info["key"])
    with zipfile.ZipFile(target) as z:
        manifest = json.loads(z.read("manifest.json"))["files"]
        assert set(z.namelist()) == set(manifest) | {"manifest.json"}
        assert all(hashlib.sha256(z.read(k)).hexdigest() == v["sha256"] for k,v in manifest.items())
        assert not any(p.startswith("outputs/") for p in manifest)
        assert json.loads(z.read("commands.json")) == []
        state = json.loads(z.read("run.json"))
        assert state["task"] == "family" and state["key"] == info["key"]
        assert state["settings"]["inputs"]["A.jsonl.gz"] == hashlib.sha256(b"input1").hexdigest()
        assert state["upload_sha256"] == hashlib.sha256((tmp_path/"project.zip").read_bytes()).hexdigest()
    target.write_bytes(b"modified")
    with pytest.raises(ValueError):
        manager.download(info["key"])


def test_queued_task_can_be_cancelled_and_history_reopens(monkeypatch, tmp_path):
    started, done = threading.Event(), threading.Event()

    def wait(*a):
        started.set()
        assert done.wait(10)
        return {"status":"complete"}

    monkeypatch.setattr(jobs, "bridge", wait)
    m = jobs.Jobs(tmp_path, None)
    try:
        a = m.submit(jobs.Request())
        assert started.wait(10)
        b = m.submit(jobs.Request())
        m.cancel(b["key"])
        with pytest.raises(ValueError):
            m.submit(jobs.Request())
    finally:
        done.set()
        m.pool.shutdown(wait=True)
    restored = jobs.Jobs(tmp_path, None)
    assert restored.status(a["key"])["status"] == "complete"
    assert restored.status(b["key"])["status"] == "cancelled"
    assert len(restored.history()) == 2
    with pytest.raises(ValueError):
        restored.path("../comparison")


def test_no_data_pack_does_not_generate_a_replacement(monkeypatch, tmp_path):
    monkeypatch.setattr(pack, "folder", lambda: tmp_path)
    assert not pack.available()
    with pytest.raises(ValueError):
        pack.asset("missing")
    (tmp_path / "index.json").write_text("{}", encoding="utf8")
    with pytest.raises(ValueError):
        pack.index()


def test_tool_lists_cover_every_dependency():
    assert set(tools.SPECS) == set().union(*tools.REQUIRES.values())
    assert set(tools.REQUIRES["family"]) == {
        "hmmsearch", "mafft", "trimal", "blastp", "FastTree", "iqtree",
        "pal2nal", "yn00", "diamond", "MCScanX",
    }
    assert {"mcl", "fastme", "orthofinder", "diamond", "mcmctree", "cafe5"} <= set(tools.REQUIRES["species"])


def test_protein_upload_is_complete_and_independent_of_dating(tmp_path):
    data=gzip.compress(b">A|x reference\nma*\n>y\nGK\n")
    meta=json.dumps(dict(format="phytoflow.orthology/1",taxa={k:{} for k in "ABC"}))
    full=archive(tmp_path,[("project.json",meta)]+[(k+".faa.gz",data) for k in "ABC"])
    job=tmp_path/"protein"
    job.mkdir()
    projects.stage(job,"orthology",full)
    staged=job/"inputs"
    assert json.loads((staged/"project.json").read_bytes())["orthology_input"]=="proteomes"
    assert list(proteome(staged/"A.faa.gz"))==[("A|x","MA"),("y","GK")]
    assert not (staged/"orthologs.tsv").exists()
    short=archive(tmp_path,[("project.json",meta),("A.faa.gz",data)])
    incomplete=tmp_path/"partial"
    incomplete.mkdir()
    with pytest.raises(ValueError,match="every species"):
        projects.stage(incomplete,"orthology",short)


def test_reconcile_assigned_and_unassigned_without_losing_original_ids(tmp_path):
    header="Orthogroup\tA\tB\n"
    (tmp_path/"Orthogroups.tsv").write_text(header+"OG1\tp1, p2\tp3\n",encoding="utf8")
    missing=tmp_path/"Orthogroups_UnassignedGenes.tsv"
    missing.write_text(header+"OG2\t\tp4\n",encoding="utf8")
    index={("A","p1"):"abc",("A","p2"):"cde",("B","p3"):"abc",("B","p4"):"d"}
    counts=[dict(Orthogroup="OG1",A="2",B="1")]
    target=tmp_path/"assignments.tsv"
    assert assignments(tmp_path,{"A","B"},index,counts,target)==3
    assert target.read_text().splitlines()[-1]=="B\td\tp4\tunassigned\tNA"
    for row in ("","OG2\t\tp3\n","OG2\t\tp9\n"):
        missing.write_text(header+row,encoding="utf8")
        with pytest.raises(ValueError):
            assignments(tmp_path,{"A","B"},index,counts,target)
