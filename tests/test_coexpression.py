"""Bounded, session-local WGCNA and cross-analysis transfer tests. No research data."""
import csv
import hashlib
import io
import json
import math
import os
import threading
import zipfile
from types import SimpleNamespace

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

from phytoflow.api.app import _resolve_safe_job_file, create_app
from phytoflow.api.research import install_research
from phytoflow.research import wgcna
from phytoflow.research.expression import network
from phytoflow.research.tables import Inputs, Report


def tables(n=24):
    names = [f"S{i:02}" for i in range(n)]
    rows = ["\t".join(["gene_id", *names])]
    for g in range(120):
        values = [round(100 + 56 * math.sin(i * .76 + 1.57 * (g // 30)) + 5 * math.sin(g * i + .1)) for i in range(n)]
        rows.append("\t".join([f"{g:05}", *map(str, values)]))
    return dict(expression="\n".join(rows), traits="sample\tcondition\thours\n" + "\n".join(
        f"{k}\tC{i//8}\t{i}" for i, k in reversed(list(enumerate(names)))),
        min_size=10, max_genes=100, target="hours", weight=0.0, edge_limit=175, power=6, synthetic=True)


def test_validated_portable_kit(tmp_path):
    obj = wgcna.Fit(**tables())
    manifest = wgcna.prepare(obj, tmp_path)
    assert manifest["groups"] == {"C0": 8, "C1": 8, "C2": 8}
    assert manifest["traits"] == ["hours", "C0", "C1", "C2"]
    with zipfile.ZipFile(io.BytesIO(wgcna.package(tmp_path, False))) as z:
        assert set(z.namelist()) == set(wgcna.INPUTS)
        assert z.read("expression.tsv").splitlines()[1].startswith(b"00000\t")
        assert z.read("traits.tsv").splitlines()[1] == b"S00\t0.0\t1\t0\t0"
        assert all(hashlib.sha256(z.read(k)).hexdigest() == v for k, v in manifest["sha256"].items())
        assert b"pickSoftThreshold" in z.read("fit.R")


@pytest.mark.parametrize("edit", [
    {"power": 31}, {"max_genes": 3501}, {"engine": "shell"}, {"target": "time; foo"},
    {"edge_limit": 50001}, {"min_size": 51}, {"hub": float("nan")}, {"cmd": "custom"},
    {"traits": "sample\tx\nS00\t1"}, tables(14),
])
def test_limits(tmp_path, edit):
    with pytest.raises(ValueError):
        wgcna.prepare(wgcna.Fit(**{**tables(), **edit}), tmp_path)


@pytest.mark.parametrize(("field", "before", "after"), [
    ("expression", "00001\t", "00000\t"), ("expression", "00001\t", "=unsafe\t"),
    ("expression", "00001\t", "00001\t0.1"), ("traits", "S02\t", "S01\t"),
    ("traits", "S23\t", "other\t"), ("traits", "\t23\n", "\tNA\n"), ("traits", "hours", "C0"),
])
def test_validate_data(tmp_path, field, before, after):
    data = tables()
    assert before in data[field]
    data[field] = data[field].replace(before, after, 1)
    with pytest.raises(ValueError):
        wgcna.prepare(wgcna.Fit(**data), tmp_path)


def test_header_only_edges_and_provenance():
    d = dict(primary="gene_id\tmodule\tGS\tMM\nA\tgrey\t1\tNA\nB\tblue\t.9\t.9",
             secondary="Source\tTarget\tWeight\n", weight=.3,
             fit_origin=dict(rule="manual", power=6, trait="hours", min_weight=.25, passing=0, exported=0))
    res = network(Inputs(**d), Report())
    assert res["metrics"] == dict(nodes=2, candidates=1, edges=0, isolates=2)
    with pytest.raises(ValueError):
        network(Inputs(**{**d, "weight": .2}), Report())


def test_auth_cancel_exclusive_and_kit(tmp_path, monkeypatch):
    prefix = "/api/coexpression/"

    entered, release = threading.Event(), threading.Event()
    runner = []

    def wait(engine, root, poll):
        runner.append(threading.current_thread())
        entered.set()
        assert release.wait(10)
        if poll("tom"):
            raise ValueError("stop")
        raise AssertionError("cancel missed")

    monkeypatch.setattr(wgcna, "invoke", wait)
    with TestClient(create_app(data_dir=tmp_path, api_token="coexp")) as c:
        assert c.get(prefix+"engines").status_code in (401, 403)
        c.headers["X-PhytoFlow-Token"] = "coexp"
        assert c.get(prefix+"status/other").status_code == 404
        assert c.post(prefix+"kit", json={**tables(), "engine": "shell"}).status_code == 422
        assert c.post(prefix+"kit", json=tables()).content.startswith(b"PK")
        job = c.post(prefix+"start", json=tables()).json()["id"]
        assert c.post(prefix+"start", json=tables()).status_code == 429
        assert c.get(prefix+"result/"+job).status_code == 409
        assert entered.wait(10)
        assert c.post(prefix+"cancel/"+job).is_success
        release.set()
        runner[0].join(10)
        assert not runner[0].is_alive()
        res = c.get(prefix+"status/"+job).json()
        assert res["state"] == "cancelled" and not res["result"]
        assert not list(tmp_path.glob("fit-*"))


def test_evidence_and_job_flow(tmp_path):
    app = FastAPI()
    data = tables()
    root = tmp_path / "job"
    cfg = SimpleNamespace(plugin_id="plant-rnaseq", input_type="matrix", control_group="C0")
    job = SimpleNamespace(status="completed", config=cfg, local_work_dir=str(root))
    install_research(app, SimpleNamespace(get_job=lambda _: job), _resolve_safe_job_file, tmp_path)
    result = root / "results"
    result.mkdir(parents=True)
    (result / "counts_matrix.tsv").write_text(data["expression"], encoding="utf8")
    (result / "sample_groups.json").write_text(json.dumps({f"S{i:02}":f"C{i//8}" for i in range(24)}))
    c = TestClient(app)
    rna = c.get("/api/research/rna/abc").json()
    assert not rna.pop("demo")
    assert rna["control"] == "C0" and "S05\tC0" in rna["secondary"]
    payload = dict(rna=rna, condition="C2", species="B",
                   family=dict(primary="species\tgene_id\tlength_aa\nA\t00001\t200\nB\t00002\t300\nB\tZ\t71"))
    path = "/api/research-transfer/evidence"
    reply = c.post(path, json=payload).json()
    assert reply["matched"] == 1 and reply["total"] == 2 and reply["count"] == 120
    assert "00002" in reply["family"] and "00001" not in reply["family"]
    archive = c.post("/api/research/rna?export=true", json=rna)
    with zipfile.ZipFile(io.BytesIO(archive.content)) as z:
        effects = list(csv.DictReader(io.StringIO(z.read("effects.tsv").decode()), delimiter="\t"))
    bh = {r["gene_id"]:float(r["padj_global"]) for r in effects if r["condition"] == "C2"}
    assert {r["gene_id"]:float(r["padj"]) for r in csv.DictReader(io.StringIO(reply["fit"]), delimiter="\t")} == bh
    payload["family"]["primary"] = payload["family"]["primary"].replace("00002", "other")
    assert c.post(path, json=payload).status_code == 422
    payload["family"]["synthetic"] = True
    assert c.post(path, json=payload).status_code == 422
    job.status = "failed"
    assert c.get("/api/research/rna/abc").status_code == 404


@pytest.mark.skipif(not os.getenv("PHYTOFLOW_TEST_WGCNA"), reason="Optional local R/WGCNA integration")
def test_r_engine(tmp_path):
    engine = os.environ["PHYTOFLOW_TEST_WGCNA"]
    fit = wgcna.Fit(**tables(), engine=engine)
    meta = wgcna.prepare(fit, tmp_path)
    wgcna.invoke(engine, tmp_path, lambda _: False)
    out = wgcna.read_results(tmp_path, meta)
    s = out["summary"]
    assert s["modules"] >= 2 and s["retained"] == 100 and s["power"] == 6
    assert len(out["associations"]) == s["modules"] * 4
    assert s["passing_edges"] >= s["exported_edges"] == 175
    assert s["passing_isolates"] == s["exported_isolates"] == 0
    assert all(0 <= float(r["padj"]) <= 1 for r in out["associations"])
    assert "000" in out["primary"]
    with zipfile.ZipFile(io.BytesIO(wgcna.package(tmp_path, True))) as z:
        assert "fit/sessionInfo.txt" in z.namelist()

def test_evolution_copies_and_multiple_outgroups(tmp_path):
    client = TestClient(create_app(data_dir=tmp_path, api_token="evolution"),
                        headers={"X-PhytoFlow-Token":"evolution"})
    path = "/api/evolution/"
    text = "Orthogroup\tA\tB\tC\tD\tTotal\nOG1\t1\t0\t1\t1\t3\nOG2\t1\t1\t1\t1\t4\nOG3\t0\t0\t1\t1\t2\n"
    src = client.post(path+"source?name=Orthogroups.GeneCount.tsv", content=text.encode()).json()
    r = client.post(path+"analyse", json={"project":{"orthogroups":src["token"]}, "view":{"outgroups":["C","D"]}})
    assert r.is_success, r.text[:300]
    data = client.get(path+r.json()["id"]+"/pan").json()
    assert not data.pop("demo") and data["exclude"] == "C\nD"
    res = client.post("/api/research/pan", json=data).json()
    assert res["metrics"]["ingroup"] == 2
    assert [r[1] for r in res["rows"]] == ["private","core","absent"]


def test_wsl_fit_excludes_interpreter_from_portable_kit(tmp_path):
    path = "/opt/my-r/bin/Rscript"
    obj = wgcna.Fit(**tables(), engine="wsl", rscript_path=path)
    meta = wgcna.prepare(obj, tmp_path)
    assert "rscript_path" not in meta["settings"]
    with zipfile.ZipFile(io.BytesIO(wgcna.package(tmp_path, False))) as z:
        assert all(path.encode() not in z.read(k) for k in z.namelist())


def test_wsl_start_checks_executable_before_worker(tmp_path, monkeypatch):
    def missing(path):
        raise ValueError("Rscript missing")
    monkeypatch.setattr(wgcna, "check_wsl_rscript", missing)
    with TestClient(create_app(data_dir=tmp_path, api_token="fit")) as c:
        c.headers["X-PhytoFlow-Token"] = "fit"
        for engine, path in [("native", "/opt/bin/Rscript"), ("wsl", "/opt/../Rscript"),
                             ("wsl", "/opt/bin/Rscript")]:
            r = c.post("/api/coexpression/start", json=dict(tables(), engine=engine, rscript_path=path))
            assert r.status_code == 422
        assert "Rscript missing" in r.text
        assert not list(tmp_path.glob("fit-*"))
