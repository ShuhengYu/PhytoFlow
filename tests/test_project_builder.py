"""Data-only controls for the four project wizards and optional digest binding."""
import gzip
import hashlib
import io
import json
from types import SimpleNamespace
from urllib.parse import quote
import zipfile

from fastapi import FastAPI
from fastapi.testclient import TestClient
import pytest

from phytoflow.api.comparative import install_comparative
from phytoflow.comparative import project_builder
from phytoflow.comparative.jobs import Request


GFF = ("##gff-version 3\n##sequence-region c 1 90\n"
       "c\t.\tgene\t1\t9\t.\t+\t.\tID=g\n"
       "c\t.\tmRNA\t1\t9\t.\t+\t.\tID=t;Parent=g\n"
       "c\t.\tCDS\t1\t9\t.\t+\t0\tParent=t\n")
DNA = ">c\nATGAAATAA" + "A" * 81 + "\n"
TAXA = [dict(code=c, species="Plant control", accession=c + " line", assembly_version="1",
             annotation_version="v2") for c in "AB"]
TARGETS = "code\tlocus_id\tsubgenome\tquery_id\tseqid\tstart\tend\tgene_id\nA\tL\tN\tQ\tc\t1\t90\tg\n"
PREFIX = "/api/comparative"


def archive(task, *, genomic=False, changes=None):
    meta = dict(format="phytoflow." + task + "/1")
    files = {}
    if task == "sv":
        meta.update(assembly="ref", source="test")
        files.update({"annotation.gff3": GFF, "variants.bed": "c\t0\t60\tDEL\tE\n"})
    else:
        meta["species"] = TAXA[:1] if task == "absence" else TAXA
        if task != "haplotype" or genomic:
            for taxon in meta["species"]:
                code = taxon["code"]
                files[code + ".gff.gz"] = gzip.compress(GFF.encode())
                if task != "micro":
                    files[code + ".fna.gz"] = gzip.compress(DNA.encode())
        if task == "absence":
            files.update({"queries.faa": ">Q\nMKLGFVGKLWDDDST\n", "targets.tsv": TARGETS})
        elif task == "micro":
            files.update({"targets.tsv": "code\tgene_id\tfamily\nA\tg\tF\nB\tg\tF\n",
                          "homology.tsv": "code\tgene_id\tgroup_id\nA\tg\tOG1\nB\tg\tOG1\n"})
        else:
            meta.update(reference="A", source="test")
            heading = "code\tlocus_id\tgene_id\ttranscript_id"
            if genomic:
                files["targets.tsv"] = heading + "\nA\tL\tg\tt\nB\tL\tg\tt\n"
            else:
                files["sequences.tsv"] = heading + "\tcds\nA\tL\tg\tt\tATGAAATAA\nB\tL\tg\tt\tATGCAATAA\n"
    files["project.json"] = json.dumps(meta)
    result = io.BytesIO()
    with zipfile.ZipFile(result, "w") as z:
        for name, content in {**files, **(changes or {})}.items():
            if content is not None:
                z.writestr(name, content)
    return result.getvalue()


@pytest.fixture
def client(tmp_path, monkeypatch):
    app = FastAPI()
    app.state.profile_store = SimpleNamespace(list_profiles=lambda: [])
    install_comparative(app, tmp_path)
    monkeypatch.setattr(app.state.comparative, "submit", lambda *a: pytest.fail("Unexpected job"))
    with TestClient(app) as c:
        yield c


@pytest.mark.parametrize("task,genomic,name", [
    ("micro", False, "targets.tsv"), ("absence", False, "targets.tsv"),
    ("haplotype", True, "targets.tsv"), ("haplotype", False, "sequences.tsv"),
    ("sv", False, "variants.bed")])
def test_local_preview_only(client, tmp_path, task, genomic, name):
    data = archive(task, genomic=genomic)
    result = client.post(PREFIX + "/project-builder/preview", params={"task": task}, content=data)
    assert result.status_code == 200, result.text
    report = result.json()
    assert report["ready"] and report["sha256"] == hashlib.sha256(data).hexdigest()
    assert report["project"]["format"] == "phytoflow." + task + "/1"
    assert report["tables"][0]["name"] == name
    assert report["tables"][0]["values"] and report["counts"]["targets"] > 0
    if task == "sv":
        assert report["warnings"]
    assert list((tmp_path / "comparative").iterdir()) == []


@pytest.mark.parametrize("task,changes", [
    ("absence", {"targets.tsv": TARGETS.replace("90", "91")}),
    ("absence", {"targets.tsv": TARGETS.replace("\tg\n", "\tmissing\n")}),
    ("absence", {"queries.faa": ">other\nMKKKKKKKKKKKKKKKK\n"}),
    ("absence", {"A.fna.gz": gzip.compress(DNA.replace(">c", ">chr").encode())}),
    ("absence", {"A.fna.gz": b"\x1f\x8b\x08"}),
    ("micro", {"homology.tsv": "code\tgene_id\tgroup_id\nA\tg\tH\nB\tz\tH\n"}),
    ("micro", {"targets.tsv": "code\tgene_id\tfamily\nA\tg\tF\nB\tg\tG\n"}),
    ("micro", {"../unexpected": ""}),
    ("haplotype", {"targets.tsv": "code\tlocus_id\tgene_id\ttranscript_id\nA\tL\tg\tj\nB\tL\tg\tt\n"}),
    ("haplotype", {"B.fna.gz": gzip.compress(b">other\nATGAAATAA\n")}),
    ("sv", {"targets.tsv": "gene_id\nother\n"}),
    ("sv", {"variants.bed": "unknown\t0\t60\tDEL\tv\n"}),
    ("sv", {"variants.bed": "c\t50\t120\tDEL\tv\n"}),
    ("sv", {"genotypes.tsv": "variant_id\taccession\tgt\tsource\nx\tA\t0/1\tpanel\n"}),
    ("sv", {"variants.bed": None, "variants.vcf":
            "##fileformat=VCFv4.2\n##reference=wrong\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "c\t1\tD\tT\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=72\n"}),
])
def test_project_cross_checks(client, tmp_path, task, changes):
    result = client.post(PREFIX + "/project-builder/preview", params={"task": task},
                         content=archive(task, genomic=True, changes=changes))
    assert result.status_code == 400, result.text
    assert list((tmp_path / "comparative").iterdir()) == []


def test_unchanged_blob_and_legacy_upload(client, monkeypatch):
    data = archive("micro")
    cfg = quote(json.dumps({"task": "micro", "source": "upload"}))
    headers = {"X-PhytoFlow-Settings": cfg, "X-PhytoFlow-Preview": hashlib.sha256(data).hexdigest()}
    error = client.post(PREFIX + "/upload", headers=headers, content=data + b"x")
    assert error.status_code == 400 and "preview" in error.json()["detail"]
    calls = []
    monkeypatch.setattr(client.app.state.comparative, "submit", lambda req, body: calls.append((req.task, body)))
    assert client.post(PREFIX + "/upload", headers=headers, content=data).status_code == 200
    del headers["X-PhytoFlow-Preview"]
    assert client.post(PREFIX + "/upload", headers=headers, content=data).status_code == 200
    assert calls == [("micro", data), ("micro", data)]


def test_invalid_zip_and_unsupported_task(tmp_path):
    with pytest.raises(ValueError, match="project"):
        project_builder.preview(tmp_path, Request().portable(), b"x")
    with pytest.raises(ValueError, match="truncated"):
        project_builder.preview(tmp_path, Request(task="sv", source="upload").portable(), b"not an archive")
