"""Contracts for the integrated analysis workspace (synthetic fixtures only)."""
import csv
import hashlib
import io
import itertools
import json
import math
import types
import zipfile

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

from phytoflow.api.app import _resolve_safe_job_file, create_app
from phytoflow.api.research import ANALYSES, install_research
from phytoflow.research import resources
from phytoflow.research.tables import Inputs, Report


def preview(kind, primary, **kwargs):
    return ANALYSES[kind](Inputs(primary=primary, **kwargs), Report())


def archive(kind, primary, **kwargs):
    report = Report(True)
    inp = Inputs(primary=primary, **kwargs)
    out = ANALYSES[kind](inp, report)
    return zipfile.ZipFile(io.BytesIO(report.finish(kind, inp, out)))


def rows(z, key, sep="\t"):
    return list(csv.DictReader(io.StringIO(z.read(key).decode()), delimiter=sep))


A = "assembly,sequence,length,GC_bp,ACGT_bp,N_bp\nA,x,5,1,3,2\nA,y,3,2,3,0\nA,z,2,0,2,0\nB,x,10,,,"
P = "Orthogroup\tA\tB\tC\tX\n1\t1\t2\t2\t0\n2\t0\t1\t1\t1\n3\t1\t0\t0\t0\n4\t0\t0\t0\t1\n5\tNA\t1\t0\t2"
F = "species,gene_id,length_aa,pi,mw_kda,chrom\nA,001,120,6.8,12,1\nB,001,125,,11,1"
D = "sample,condition\na,C\nb,C\nc,T\nd,T\ne,H"
R = "gene,a,b,c,d,e\n0001,2,2,89,102,2\n0002,41,39,3,2,3\n0003,0,0,0,0,0"
W = "gene_id,module,GS,MM,log2FC,family\nG1,blue,-0.92,0.88,-3,WRKY\nG2,blue,0.8,0.92,0,NA\nG3,grey,1,1,2,MYB\nG4,red,NA,1,2,MYB"
E = "Source,Target,Weight\nG1,G2,0.5\nG2,G3,0.25"


def test_assembly_lengths_qc_and_ambiguity():
    report = preview("assembly", A, secondary="assembly,genes,annotated,BUSCO_C,BUSCO_D\nA,10,9,98,31")
    assert report["rows"][0][:10] == ["A", 3, 10, 5, 1, 2, 3, 5, 37.5, 2]
    assert report["rows"][0][-1] == 90
    assert report["rows"][1][8:10] == [None, None]
    with archive("assembly", A) as z:
        assert rows(z, "Nx.tsv")[0]["N50"] == "5"
        assert rows(z, "Nx.tsv")[0]["N51"] == "3"
        assert rows(z, "Nx.tsv")[0]["N100"] == "2"


def test_pan_unknown_outgroup_and_exact_expectation():
    data = preview("pan", P, exclude="X", soft=0.66)
    assert [r[1] for r in data["rows"]] == ["core", "soft", "private", "absent", "uncertain"]
    assert data["rows"][-1][-1] is None
    members = [{1, 3}, {1, 2}, {1, 2}]
    for m, pan, core in data["plot"]["curve"]:
        combos = list(itertools.combinations(members, m))
        assert pan == pytest.approx(sum(len(set.union(*c)) for c in combos) / len(combos), abs=1e-5)
        assert core == pytest.approx(sum(len(set.intersection(*c)) for c in combos) / len(combos), abs=1e-5)
    with archive("pan", P, exclude="X", subset="4\n5") as z:
        assert rows(z, "materials.tsv")[0]["set_PAV"] == "NA"
        assert rows(z, "materials.tsv")[1]["set_PAV"] == "1"
        assert rows(z, "materials.tsv")[2]["set_copies"] == "0"
        assert rows(z, "PAV.tsv")[1]["A"] == "NA"
        assert rows(z, "copy_number.tsv")[1]["X"] == "2"
        assert rows(z, "materials.tsv")[-1]["role"] == "outgroup"


def test_pan_total_validated_before_exclusion_and_subsetting():
    text = "OG,A,B,O,Total\na,1,1,2,4\nb,0,0,1,1"
    assert preview("pan", text, exclude="O")["rows"][0][-1] == 2
    with pytest.raises(ValueError):
        preview("pan", text.replace(",2,4", ",2,2"), subset="b", exclude="O")


def test_family_literal_id_zero_and_species():
    data = preview("family", F, secondary="C", exclude="B")
    assert data["rows"][1][1] == "outgroup" and data["rows"][2][2] == 0
    with archive("family", F.replace("001", "=ID")) as z:
        assert rows(z, "members.tsv")[0]["gene_id"] == "'=ID"
        assert json.loads(z.read("inputs.json"))["primary"].find("=ID") >= 0


def test_rna_shared_control_global_bh_and_no_replicates():
    with archive("rna", R, secondary=D, control="C", source="denovo") as z:
        effects = rows(z, "effects.tsv")
        assert len(effects) == 6
        assert {r["gene_id"] for r in effects} == {"0001", "0002", "0003"}
        for r in effects:
            if r["condition"] == "H" or r["gene_id"] == "0003":
                assert not r["padj_global"] and not r["pvalue"]
            else:
                assert float(r["padj_global"]) == pytest.approx(float(r["padj_pair"]))
        assert json.loads(z.read("manifest.json"))["selection"]["reference"] == "denovo"


def test_global_bh_uses_all_tested_rows():
    from scipy.stats import false_discovery_control

    data = "gene,a,b,c,d,e,f\nG,20,22,24,19,5,6\nH,3,5,110,93,4,5\nI,0,0,0,0,1,1"
    with archive("rna", data, secondary=D + "\nf,H", control="C") as z:
        fit = [r for r in rows(z, "effects.tsv") if r["pvalue"]]
        expected = false_discovery_control([float(r["pvalue"]) for r in fit])
        assert [float(r["padj_global"]) for r in fit] == pytest.approx(expected)


def test_wgcna_import_undirected_export_and_isolates():
    report = preview("network", W, secondary=E, weight=0.5, groups="7,8")
    assert report["metrics"] == dict(nodes=4, candidates=1, edges=1, isolates=2)
    assert report["plot"]["exploratory"]
    assert not preview("network", W, secondary=E, groups="8,8")["plot"]["exploratory"]
    with archive("network", W, secondary=E, module="blue") as z:
        assert len(rows(z, "nodes.csv", ",")) == 2
        assert rows(z, "edges.csv", ",")[0]["Type"] == "Undirected"
        assert rows(z, "nodes.csv", ",")[0]["log2FC"] == "-3.0"
        assert z.testzip() is None


@pytest.mark.parametrize("kind,text,kwargs", [
    ("assembly", A, dict(secondary="assembly,genes,annotated\nA,9,10")),
    ("assembly", A, dict(secondary="assembly,BUSCO_C,BUSCO_D\nA,90,91")),
    ("assembly", A.replace("1,3,2", "1,5,2"), {}),
    ("assembly", A + "\nA,x,1,,,", {}),
    ("pan", P + "\n1\t1\t0\t1\t0", {}),
    ("pan", P, dict(exclude="A\nB\nC")),
    ("pan", P, dict(exclude="Bad")),
    ("pan", P, dict(subset="9")),
    ("pan", "ID,A,B\n1,1,-1", {}),
    ("pan", "ID,A,A\n1,0,1", {}),
    ("family", F + "\nA,001,150,,11,2", {}),
    ("family", F, dict(secondary="A")),
    ("rna", R.replace("89", "8.9"), dict(secondary=D, control="C")),
    ("rna", R, dict(secondary=D, control="CK")),
    ("rna", R, dict(secondary=D + "\nf,H", control="C")),
    ("network", W, dict(secondary=E + "\nG2,G1,0.1")),
    ("network", W, dict(secondary=E + "\nG2,G2,0.1")),
    ("network", W, dict(secondary=E + "\nG1,Z,0.1")),
    ("network", W, dict(secondary=E.replace("0.5", "nan"))),
])
def test_invalid_inputs(kind, text, kwargs):
    with pytest.raises(ValueError):
        preview(kind, text, **kwargs)


def test_token_preview_download_replay_and_resources(tmp_path):
    client = TestClient(create_app(data_dir=tmp_path, api_token="research"))
    url = "/api/research/pan"
    assert client.post(url, json={}).status_code == 401
    assert client.get("/api/research/resources").status_code == 401
    client.headers["X-PhytoFlow-Token"] = "research"
    assert "disk" in client.get("/api/research/resources").json()
    data = dict(primary=P, exclude="X", synthetic=True)
    pre = client.post(url, json=data)
    assert pre.status_code == 200, pre.text
    assert client.post(url, json={**data, "extra": "bad"}).status_code == 422
    download = client.post(url + "?export=true", json=data)
    with zipfile.ZipFile(io.BytesIO(download.content)) as z:
        payload = z.read("inputs.json")
        meta = json.loads(z.read("manifest.json"))
        assert hashlib.sha256(payload).hexdigest() == meta["sha256"]
        assert meta["synthetic"] and z.read("inputs/primary.txt").decode() == P
        assert client.post(url, content=payload).json() == pre.json()
        assert client.post("/api/research/family", content=payload).status_code == 422


def test_registered_member_import_and_limits(tmp_path, monkeypatch):
    directory = tmp_path / "results"
    directory.mkdir()
    target = directory / "physicochemical_table.tsv"
    target.write_text("gene_id\tlength_aa\n001\t150\n", encoding="utf8")
    job = types.SimpleNamespace(config=types.SimpleNamespace(plugin_id="plant-gene-family", input_type="fastq"),
                                status="completed", local_work_dir=str(tmp_path))
    manager = types.SimpleNamespace(get_job=lambda k: job if k == "job" else None)
    app = FastAPI()
    install_research(app, manager, _resolve_safe_job_file, tmp_path)
    client = TestClient(app)
    assert client.get("/api/research/family/job?species=SpA").json()["rows"].startswith("SpA\t001\t150")
    job.status = "failed"
    assert client.get("/api/research/family/job?species=SpA").status_code == 404
    monkeypatch.setattr("phytoflow.api.research.LIMIT", 12)
    assert client.post("/api/research/pan", json={"primary": P}).status_code == 413
    monkeypatch.setattr(resources, "memory", lambda: (_ for _ in ()).throw(OSError()))
    assert resources.snapshot(tmp_path)["available"] is None
