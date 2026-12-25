"""R bridge contracts use numeric fixture receipts. Real Bioconductor fits are a separate QA gate."""
import hashlib
import io
import json
import subprocess
import threading
import zipfile

from fastapi import FastAPI
from fastapi.testclient import TestClient
import numpy as np
import pytest
from scipy.stats import norm, t as student

from phytoflow.api.rna_analysis import install_rna_analysis
from phytoflow.research import design_r, wgcna

INPUT = dict(unit="counts",control="C",contrast="T",
             counts="gene_id\ts6\ts5\ts4\ts3\ts2\ts1\nz\t11\t10\t9\t8\t7\t6\nb\t5\t8\t2\t7\t1\t9\n"
                    "na_gene\t2\t2\t2\t2\t1\t1\nzero\t0\t0\t0\t0\t0\t0",
             design="sample_id\tcondition\tbatch\ns1\tC\tA\ns2\tT\tA\ns3\tC\tA\ns4\tC\tB\ns5\tT\tB\ns6\tT\tB")
URL = "/api/rna-analysis/design"


@pytest.fixture
def client():
    app = FastAPI()
    install_rna_analysis(app,threading.BoundedSemaphore(1),24*1024**2)
    with TestClient(app) as c:
        yield c


def fixture(root,method,engine):
    assert (root/"method.txt").read_text().strip()==method
    script = design_r.get_bundle_root() / "phytoflow/research/design.R"
    assert (root/"design.R").read_bytes()==script.read_text(encoding="utf-8").encode("utf-8")
    assert np.loadtxt(root/"counts.tsv",dtype=int)[0].tolist()==[6,7,8,9,10,11]
    assert np.loadtxt(root/"design.tsv",dtype=int)[:,-1].tolist()==[0,1,0,0,1,1]
    assert np.loadtxt(root/"retained.txt",dtype=int).tolist()==[1,2,3]
    for f in root.iterdir():
        assert "na_gene" not in f.read_text() and "s6\t" not in f.read_text()
    de = method=="deseq2"
    fit = "parametric" if de else "voom"
    df = "NA" if de else "21.5"
    dist = norm if de else student(21.5)
    p1,p2 = 2*dist.sf([3.,1.])
    lines = ["\t".join(design_r.HEADER), f"1\t1\t1.5\t0.5\t3\t{p1}\t{2*p1}\t{df}",
             f"2\t1\t-0.25\t0.25\t-1\t{p2}\t{p2}\t{df}", "3\t0"+"\tNA"*6]
    (root/"fit.tsv").write_text("\n".join(lines)+"\n")
    (root/"factors.tsv").write_text("index\tfactor\n"+"".join(f"{i}\t1\n" for i in range(1,7)))
    (root/"finish.txt").write_text(f"{method}\n{fit}\n0\n")
    (root/"versions.tsv").write_text("package\tversion\nR\t4.3.0\nlimma\t3.56.0\nedgeR\t3.42.0\nDESeq2\t1.40.0\n")


@pytest.mark.parametrize("method,stat", [("deseq2","wald"),("limma_voom","moderated_t")])
@pytest.mark.parametrize("engine",["native","wsl"])
def test_r_results_ci_rank_and_replay(client,monkeypatch,method,stat,engine):
    monkeypatch.setattr(design_r,"_invoke",fixture)
    params = dict(**INPUT,method=method,engine=engine)
    result = client.post(URL,json=params).json()
    assert result["columns"][4]==stat and result["ranking"]==[["z",3.],["b",-1.]]
    assert result["statuses"]==dict(ok=2,r_not_tested=1,all_zero=1)
    assert result["r_backend"]["engine"]==engine
    quantile = norm.ppf(.975) if method=="deseq2" else student.ppf(.975,21.5)
    assert result["rows"][0][-1]==pytest.approx(1.5+quantile*.5)
    response = client.post(URL+"?export=true",json=params)
    with zipfile.ZipFile(io.BytesIO(response.content)) as z:
        data = json.loads(z.read("manifest.json"))
        assert data["r_backend"]==result["r_backend"]
        assert data["r_backend"]["script_sha256"]==hashlib.sha256(z.read("r/design.R")).hexdigest()
        assert all(hashlib.sha256(z.read(k)).hexdigest()==v for k,v in data["sha256"].items())
        assert b"na_gene\tr_not_tested\tNA\tNA" in z.read("effects.tsv")
        assert b"sample_id" in z.read("normalization.tsv")


def test_r_warnings_are_visible_without_local_diagnostic_text(client,monkeypatch):
    def warn(root,*args):
        fixture(root,*args)
        (root/"finish.txt").write_text("limma_voom\nvoom\n2\n")
        (root/"warnings.txt").write_text("Variance and weights diagnostic local_detail_42\n")
    monkeypatch.setattr(design_r,"_invoke",warn)
    params = dict(INPUT,method="limma_voom")
    result = client.post(URL,json=params).json()
    assert result["r_backend"]["warning_topics"]==["variance","weights"]
    assert any("2 warnings" in pair[1] for pair in result["warnings"])
    with zipfile.ZipFile(io.BytesIO(client.post(URL+"?export=true",json=params).content)) as z:
        assert json.loads(z.read("manifest.json"))["r_backend"]==result["r_backend"]
        assert all(b"local_detail_42" not in z.read(k) for k in z.namelist())


@pytest.mark.parametrize("bad",["index","p","df","adj","se","factor","label","missing","stat","NA","text"])
def test_refuse_corrupt_model_output(client,monkeypatch,bad):
    def corrupt(root,*args):
        fixture(root,*args)
        name = root/"fit.tsv"
        lines = name.read_text().splitlines()
        if bad=="missing":
            name.unlink()
        elif bad=="factor":
            (root/"factors.tsv").write_text("index\tfactor\n1\t-1")
        elif bad=="label":
            (root/"finish.txt").write_text("deseq2\nparametric\n0\n")
        else:
            row = lines[1].split("\t")
            key = "tested" if bad=="NA" else "padj" if bad=="adj" else bad
            if bad=="text":
                row[3]="local_detail_42"
            else:
                row[design_r.HEADER.index(key)]="0"
            lines[1]="\t".join(row)
            name.write_text("\n".join(lines))
    monkeypatch.setattr(design_r,"_invoke",corrupt)
    res = client.post(URL,json=dict(INPUT,method="limma_voom"))
    assert res.status_code==422 and "R output" in res.text
    assert "local_detail_42" not in res.text


@pytest.mark.parametrize("opts",[dict(method="limma; echo"),dict(method="deseq2",engine="ssh"),
                                 dict(engine="wsl"),dict(method="deseq2",profile_id="x"),
                                 dict(method="deseq2",formula="~ condition * batch"),dict(script="custom.R")])
def test_no_freeform_model_command(client,monkeypatch,opts):
    monkeypatch.setattr(design_r,"_invoke",lambda *a:pytest.fail("should not launch R"))
    assert client.post(URL,json={**INPUT,**opts}).status_code==422


@pytest.mark.parametrize("method",["limma_voom","deseq2"])
def test_missing_r_or_packages_never_runs_python_fallback(client,monkeypatch,method):
    monkeypatch.setattr(wgcna.shutil,"which",lambda name:None)
    res = client.post(URL,json=dict(INPUT,method=method))
    assert res.status_code==422 and "Rscript" in res.text
    monkeypatch.setattr(design_r,"local_r_command",lambda *a:["Rscript","--vanilla","design.R"])
    def missing(argv,**kw):
        assert argv==["Rscript","--vanilla","design.R"]
        (kw["cwd"]/"missing.txt").write_text(design_r.PACKAGES[method][0]+"\n")
        return subprocess.CompletedProcess(argv,3)
    monkeypatch.setattr(design_r.subprocess,"run",missing)
    res = client.post(URL+"?export=true",json=dict(INPUT,method=method))
    assert res.status_code==422 and design_r.PACKAGES[method][0] in res.text
    assert client.post(URL,json=INPUT).status_code==200


CUSTOM = "/opt/envs/plant-r_4.4/bin/Rscript"


@pytest.mark.parametrize("path", [
    "Rscript", "", "bin/Rscript", "/tmp/../Rscript", "/a/./Rscript", "//bin/Rscript",
    "/a//Rscript", "/a b/Rscript", "/env/Rscript.exe", "/env/rscript", "/tmp/Rscript ",
    "/tmp/Rscript\n", "/a\nb/Rscript", "/a;true/Rscript", "/$(pwd)/Rscript", "/a|b/Rscript",
    "/env/Rscript --help", "/a*/Rscript", "/tmp\\Rscript", "/tmp/\0/Rscript", "/~x/Rscript",
    "/" + "x"*700 + "/Rscript", 123, True,
])
def test_custom_interpreter_invalid_before_launch(client, monkeypatch, path):
    monkeypatch.setattr(design_r, "_invoke", lambda *a: pytest.fail("invalid path reached R"))
    response = client.post(URL, json=dict(INPUT, method="deseq2", engine="wsl", rscript_path=path))
    assert response.status_code == 422


@pytest.mark.parametrize("method,engine", [("ols", "native"), ("ols", "wsl"), ("deseq2", "native")])
def test_custom_interpreter_wsl_r_only(client, method, engine):
    assert client.post(URL, json=dict(INPUT, method=method, engine=engine, rscript_path=CUSTOM)).status_code == 422


def windows_stub(monkeypatch):
    from types import SimpleNamespace
    monkeypatch.setattr(wgcna, "sys", SimpleNamespace(platform="win32"))
    monkeypatch.setattr(wgcna.shutil, "which", lambda name: name)


@pytest.mark.parametrize("script", ["design.R", "fit.R"])
def test_default_and_custom_r_argv(monkeypatch, tmp_path, script):
    windows_stub(monkeypatch)
    calls = []

    def test(argv, **kw):
        assert kw["shell"] is False and 0 < kw["timeout"] <= 15
        calls.append(argv)
        return subprocess.CompletedProcess(argv, 0)

    monkeypatch.setattr(wgcna.subprocess, "run", test)
    assert wgcna.local_r_command("native", tmp_path, script) == ["Rscript", "--vanilla", script]
    default = wgcna.local_r_command("wsl", tmp_path, script)
    assert default[-3:] == ["/usr/bin/Rscript", "--vanilla", script] and not calls
    argv = wgcna.local_r_command("wsl", tmp_path, script, CUSTOM)
    assert argv == ["wsl.exe", "--cd", str(tmp_path.resolve()), "--exec", "/usr/bin/env",
                    "OMP_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1", "MKL_NUM_THREADS=1",
                    CUSTOM, "--vanilla", script]
    assert calls == [["wsl.exe", "--exec", "/usr/bin/test", flag, CUSTOM] for flag in ("-f", "-x")]


@pytest.mark.parametrize("failure", ["-f", "-x", "timeout", "unavailable", "package"])
def test_custom_execution_failure_keeps_model(client, monkeypatch, failure):
    windows_stub(monkeypatch)

    def run(argv, **kw):
        if "/usr/bin/test" in argv:
            if failure == "timeout":
                raise subprocess.TimeoutExpired(argv, 15)
            if failure == "unavailable":
                raise OSError("no WSL")
            return subprocess.CompletedProcess(argv, int(failure in argv))
        assert failure == "package" and argv[-3:] == [CUSTOM, "--vanilla", "design.R"]
        (kw["cwd"] / "missing.txt").write_text("DESeq2\n")
        return subprocess.CompletedProcess(argv, 3)

    monkeypatch.setattr(wgcna.subprocess, "run", run)
    res = client.post(URL, json=dict(INPUT, method="deseq2", engine="wsl", rscript_path=CUSTOM))
    assert res.status_code == 422 and CUSTOM not in res.text
    assert ("DESeq2" if failure == "package" else "Rscript") in res.text


def test_custom_r_export_excludes_local_path(client, monkeypatch):
    def fake(root, method, engine, path):
        assert path == CUSTOM
        fixture(root, method, engine)

    monkeypatch.setattr(design_r, "_invoke", fake)
    params = dict(INPUT, method="limma_voom", engine="wsl", rscript_path=CUSTOM)
    result = client.post(URL, json=params)
    assert result.json()["r_backend"]["custom_wsl_rscript"] is True
    assert CUSTOM not in result.text
    with zipfile.ZipFile(io.BytesIO(client.post(URL+"?export=true", json=params).content)) as z:
        assert all(CUSTOM.encode() not in z.read(k) for k in z.namelist())
