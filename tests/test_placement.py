"""Data placement, resource uncertainty and session recovery. No external SSH access."""
import copy
import hashlib
import io
import json
from pathlib import Path
import subprocess
import time
import zipfile

from fastapi.testclient import TestClient
import pytest

from phytoflow.api.app import create_app
from phytoflow.config import ServerProfile
from phytoflow.research import compute_node as node
from phytoflow.research import placement, remote_fit, resources, wgcna

PATH = "/api/coexpression/"


def matrix():
    keys = [f"r{x}" for x in range(15)]
    return dict(
        expression="\t".join(["id", *keys]) + "\n" + "\n".join(
            str(g).zfill(4) + "\t" + "\t".join(str((s * g + 1) % 5) for s in range(15)) for g in range(50)),
        traits="sample\tcondition\tfastq_1\n" + "\n".join(f"{k}\tC{i%2}\t/private/file{i}" for i, k in enumerate(keys)),
        min_size=10, max_genes=50, synthetic=True, power=6, edge_limit=20,
    )


def profile():
    return ServerProfile(id="x", name="Demo server", user="demo", host="node.invalid", remote_work_root="/tmp/plant test")


def host():
    return dict(total=8*1024**3, available=6*1024**3, disk=100*1024**3, writable=True, cpus=4,
                r="4.3.1", packages={k:"1.2" for k in node.PACKAGES}, rscript="/usr/bin/Rscript",
                issue="", approximate=False, basis="available")


def example_output(root):
    """Construct a minimal *format* fixture for the archive reader, including an isolated node."""
    m = wgcna.prepare(wgcna.Fit(**matrix()), root)
    d = root / "fit"
    d.mkdir()

    def table(key, cols, rows):
        (d / (key + ".tsv")).write_bytes(
            (cols.replace(" ", "\t") + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n").encode())

    ids = [f"{n:04}" for n in range(50)]
    table("filter", "gene_id variance decision", ((k, 1, "retained") for k in ids))
    table("samples", "sample library_size mean_distance order", ((f"r{i}", 10, 1, i+1) for i in range(15)))
    table("eigengenes", "sample MEblue", ((f"r{i}", (i-7)/20) for i in range(15)))
    table("membership", "gene_id order initial module", ((k, i+1, "blue", "blue") for i,k in enumerate(ids)))
    table("power", "power R2 slope mean_k selected",
          ((i, .7, -1, 2, int(i==6)) for i in list(range(1,11))+list(range(12,31,2))))
    table("associations", "module trait r pvalue padj n", (("blue", k, .5, .1, .2, 15) for k in ("C0","C1")))
    table("nodes","gene_id module GS MM within_TOM GS_pvalue GS_padj candidate passing_degree exported_degree",
          ((k,"blue",.1,.2,.5,.8,.9,0,int(i<2),int(i<2)) for i,k in enumerate(ids)))
    table("edges", "Source Target Weight", [("0000","0001",.5)])
    table("summary", "samples genes usable retained power rule modules grey candidates passing_edges exported_edges "
          "passing_isolates exported_isolates engine R", [(15,50,50,50,6,"manual",1,0,0,1,1,48,48,"1.70.3","4.1.2")])
    (d / "sessionInfo.txt").write_bytes(b"Test data\n")
    return m


def tamper(blob, key, before, after, change_hash=False):
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        data = {f: z.read(f) for f in z.namelist()}
    assert before in data[key]
    data[key] = data[key].replace(before, after, 1)
    if change_hash:
        hashes = json.loads(data["checksums.json"])
        hashes[key] = hashlib.sha256(data[key]).hexdigest()
        data["checksums.json"] = json.dumps(hashes).encode()
    stream = io.BytesIO()
    with zipfile.ZipFile(stream, "w") as z:
        for k, v in data.items():
            z.writestr(k, v)
    return stream.getvalue()


@pytest.fixture()
def api(tmp_path):
    app = create_app(tmp_path, "session")
    app.state.profile_store.upsert(profile())
    with TestClient(app, headers={"X-PhytoFlow-Token":"session"}) as c:
        yield c


@pytest.fixture()
def sandbox(monkeypatch):
    log = []
    pulse = {"state": "running", "stage":"tom", "elapsed":21}

    def call(p, cmd, timeout=35):
        import shlex
        assert p.id == "x"
        words = shlex.split(cmd)
        assert words[:3] == ["python3","-I","-c"]
        code = words[3]
        if code == placement.node_source():
            assert words[4:6] == ["probe", p.remote_work_root]
            assert "r14" not in code and "/private/file" not in cmd
            log.append("probe")
            return host()
        assert words[4].startswith("/tmp/plant test/wc_")
        if code == remote_fit.remote.CREATE:
            log.append("create")
            return {}
        if code == remote_fit.LAUNCH:
            log.append("launch")
            assert set(json.loads(words[7])) == set(node.STAGED)
            if pulse["state"] == "lost":
                raise ValueError("Unavailable")
            return {"started": True}
        assert code == remote_fit.STATUS
        log.append(words[5])
        return pulse

    def upload(p, command, local_paths, timeout):
        log.append("upload")
        assert set(local_paths) == {*node.STAGED, "node.py"}
        assert all(b"/private/file" not in k.read_bytes() for k in local_paths.values())
        assert local_paths["node.py"].read_bytes() == placement.node_source().encode()

    monkeypatch.setattr(remote_fit.remote, "call", call)
    monkeypatch.setattr(remote_fit.remote_ssh, "upload_bundle", upload)
    return log, pulse


def checked(c):
    req = dict(fit=matrix(), location="ssh", profile_id="x")
    response = c.post(PATH+"plan", json=req)
    assert response.status_code == 200 and response.json()["ticket"]
    return dict(**req, ticket=response.json()["ticket"], acknowledged=True)


def test_memory_and_planning(tmp_path):
    proc = tmp_path / "group"
    proc.write_text("0::/a/b\n")
    for k, cap, used in [("a", 500, 450), ("a/b", 200, 20)]:
        leaf = tmp_path / k
        leaf.mkdir()
        (leaf / "memory.max").write_text(str(cap))
        (leaf / "memory.current").write_text(str(used))
    assert node._cgroup_memory(10000, 5000, tmp_path, proc) == (200, 50)
    meta = {"samples":30,"genes":100919,"settings":dict(max_genes=1800,edge_limit=30000)}
    budget = resources.fit_budget(meta, 12345, host())
    assert budget["pairs"] == 1619100 and budget["one_matrix"] == 25920000 and budget["verdict"] == "ready"
    low = {**host(), "available":1, "disk":123}
    a = resources.fit_budget(meta, 12345, low)
    assert a["cap"] == 1800 and a["verdict"] == "unavailable" and "ram_pressure" in a["warnings"]
    assert a["cap_at_headroom"] == 0 and budget["cap_at_headroom"]==1800
    between = resources.fit_budget(meta, 12, {**host(), "available":1800*1024**2})
    assert 50 <= between["cap_at_headroom"] < 1800 and between["cap"] == 1800
    assert resources.fit_budget(meta, 12, {**host(),"available":None})["verdict"] == "review"


def test_no_ssh_before_review(api, sandbox):
    log, _ = sandbox
    assert api.get(PATH+"history").json() == []
    request = dict(location="ssh", fit=matrix(), profile_id="x")
    for invalid in ({"profile_id":"bad"}, {"command":"env"}, {"fit":{**matrix(),"engine":"ssh"}},
                    {"fit":{**matrix(),"expression":""}}, {"location":"native"}):
        assert api.post(PATH+"plan",json={**request, **invalid}).status_code == 422
    assert api.post(PATH+"ssh/start",json=request).status_code == 422
    assert log == []
    req = checked(api)
    assert api.post(PATH+"ssh/start",json={**req,"acknowledged":False}).status_code == 422
    changed = copy.deepcopy(req)
    changed["fit"]["power"] = 7
    assert api.post(PATH+"ssh/start",json=changed).status_code == 422
    assert api.post(PATH+"ssh/start",json=req).status_code == 422
    assert log == ["probe"]


def test_unready_environment_never_issues_ticket(api, monkeypatch, sandbox):
    monkeypatch.setattr(placement, "probe", lambda *a: {**host(), "issue": "missing_packages"})
    response = api.post(PATH+"plan",json=dict(location="ssh", fit=matrix(), profile_id="x")).json()
    assert not response["ticket"] and response["budget"]["errors"] == ["missing_packages"]


def test_ssh_one_use_restart_unknown_changed_profile(api, sandbox, tmp_path):
    log, state = sandbox
    req = checked(api)
    state["state"] = "lost"
    result = api.post(PATH+"ssh/start",json=req).json()
    key = result["id"]
    assert result["state"] == "unknown" and log == ["probe","create","upload","launch"]
    assert api.post(PATH+"ssh/start",json=req).status_code == 422
    assert api.post(PATH+"ssh/start",json=checked(api)).status_code == 422
    route = PATH+"ssh/"+key+"/"
    state["state"] = "running"
    with TestClient(create_app(tmp_path,"test"),headers={"X-PhytoFlow-Token":"test"}) as second:
        count=len(log)
        assert second.get(PATH+"history").json()[0]["id"] == key and len(log)==count
        assert second.post(route+"refresh").json()["stage"]=="tom"
        modified=profile()
        modified.host="changed.invalid"
        second.app.state.profile_store.upsert(modified)
        assert second.post(route+"cancel").status_code == 422 and "stop" not in log
        second.app.state.profile_store.upsert(profile())
        state["state"] = "cancelling"
        assert second.post(route+"cancel").json()["state"]=="cancelling"
        state["state"] = "cancelled"
        assert second.post(route+"refresh").json()["state"]=="cancelled"
        assert second.post(route+"open").status_code == 422
        assert log.count("launch")==1 and log.count("stop")==1


def test_restore_local_check_rejects_bad_data(api,tmp_path):
    example_output(tmp_path)
    raw=wgcna.package(tmp_path,True)
    restored=api.post(PATH+"restore",content=raw)
    assert restored.status_code==200,restored.text[:130]
    first=restored.json()["id"]
    assert restored.json()["result"]["origin"]=="imported"
    for key,old,new,change in (
        ("fit.R", b"library",b"other",True),
        ("fit/summary.tsv",b"manual",b"unknown",True),
        ("fit/edges.tsv",b"0001",b"0000",True),
        ("fit/nodes.tsv",b"blue",b"red",True),
        ("fit/associations.tsv",b"C1",b"C0",True),
        ("fit/edges.tsv",b"0.5",b"0.8",False),
        ("fit/power.tsv",b"6\t0.7",b"<invalid>\t0.7",True),
    ):
        assert api.post(PATH+"restore",content=tamper(raw,key,old,new,change)).status_code==422
    assert api.get(PATH+"result/"+first).content.startswith(b"PK")
    assert api.post(PATH+"restore",content=wgcna.package(tmp_path,False)).status_code==422


@pytest.mark.parametrize("all_files", [False, True])
def test_ssh_receive_verify_and_offline_cache(api,sandbox,tmp_path,monkeypatch,all_files):
    log,status=sandbox
    folder=tmp_path/"fixture"
    folder.mkdir()
    example_output(folder)
    blob=io.BytesIO()
    with zipfile.ZipFile(blob,"w") as z:
        for name in node.REQUIRED:
            z.write(folder/"fit"/name, name)
        if all_files:
            # Both PNGs and hclust coordinates must fit together, even after an app restart.
            demo = Path(__file__).resolve().parents[1] / "build/test-inputs/fit.zip"
            with zipfile.ZipFile(demo) as src:
                for key in ("sample_tree.png", "modules.png"):
                    z.writestr(key, src.read("fit/"+key))
            rows = ["tree\tleft\tright\theight"]
            for group, n in (("samples", 15), ("genes", 50)):
                for i in range(1, n):
                    rows.append(f"{group}\t{-1 if i == 1 else i-1}\t{-i-1}\t{i/n}")
            z.writestr("trees.tsv", "\n".join(rows)+"\n")
    content=blob.getvalue()
    job=api.post(PATH+"ssh/start",json=checked(api)).json()
    route=PATH+"ssh/"+job["id"]+"/"
    status.update(state="completed",size=len(content),sha256="bad")
    assert api.post(route+"refresh").status_code==422
    status.update(sha256=hashlib.sha256(content).hexdigest(),stage="complete")
    assert api.post(route+"refresh").json()["state"]=="completed"
    monkeypatch.setattr(remote_fit,"_receive",lambda *a: b"truncated")
    assert api.post(route+"open").status_code==422
    assert api.get(PATH+"history").json()[0]["cached"] is False
    monkeypatch.setattr(remote_fit,"_receive",lambda *a: content)
    response = api.post(route+"open")
    assert response.status_code == 200, response.text[:160]
    data = response.json()
    assert data["result"]["origin"] == "ssh"
    assert bool(data["result"]["trees"]) is all_files
    native = api.get(PATH+"result/"+data["id"]+"?native=true").json()
    assert native["format"] == "zip" and native["name"] == "PhytoFlow_WGCNA_results.zip"
    assert api.get(native["file"]).content == api.get(PATH+"result/"+data["id"]).content
    monkeypatch.setattr(remote_fit,"_receive",lambda *a:pytest.fail("cached run reconnected"))
    api.app.state.profile_store.delete("x")
    count=len(log)
    assert api.post(route+"open").is_success and len(log)==count


def test_unauthenticated_no_access(tmp_path):
    with TestClient(create_app(tmp_path,"abc")) as c:
        for path in ("restore","plan","ssh/start","ssh/example/open","ssh/example/cancel"):
            assert c.post(PATH+path,content=b"{}").status_code==401
        assert c.get(PATH+"history").status_code==401


def test_capacity_requires_explicit_saved_profile(api,monkeypatch):
    import shlex
    calls=[]
    path="/api/research-transfer/capacity"

    def snapshot(p, cmd, timeout):
        assert p.id=="x" and 0 < timeout < 30
        assert shlex.split(cmd)==["python3","-I","-c",placement.node_source(),"capacity",p.remote_work_root]
        calls.append("snapshot")
        return {**host(), "unrelated": "do not expose"}

    monkeypatch.setattr(remote_fit.remote, "call", snapshot)
    assert api.get("/api/research/resources").is_success
    assert api.get(path).status_code==405
    for obj in ({"profile_id":"x","path":"/tmp"},{"profile_id":"bad"},{"profile_id":""}):
        assert api.post(path,json=obj).status_code==422
    assert calls==[]
    probe=api.post(path,json={"profile_id":"x"})
    assert probe.status_code==200,probe.text[:150]
    assert calls==["snapshot"]
    assert probe.json()["limit"]==profile().max_threads and probe.json()["cpus"]==4
    assert all(k not in probe.json() for k in ("packages","rscript","unrelated"))
    assert probe.headers["cache-control"]=="no-store"
    monkeypatch.setattr(remote_fit.remote, "call", lambda *a,**k: {**host(),"cpus":True})
    assert api.post(path,json={"profile_id":"x"}).status_code==422


def test_remote_status_read_race_and_stale_state(tmp_path,monkeypatch):
    """Use only the trusted status reader in a synthetic task folder."""
    import os
    import sys
    from contextlib import redirect_stdout
    original = Path.open
    q=tmp_path/"state.json"
    q.write_text(json.dumps({"state":"running","stage":"loading"}))
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys,"argv",["status",str(tmp_path),"read"])
    attempts=[]

    def patch_open(self,*args,**kw):
        if self.name=="state.json":
            attempts.append(1)
            if len(attempts)==1:
                raise IsADirectoryError()
        return original(self,*args,**kw)

    monkeypatch.setattr(Path,"open",patch_open)

    def read():
        dst=io.StringIO()
        with redirect_stdout(dst):
            exec(remote_fit.STATUS,{})
        return json.loads(dst.getvalue())["state"]

    assert read()=="running" and len(attempts)==2
    old = time.time() - 360
    os.utime(q, (old, old))
    assert read()=="unknown"
    q.write_text("incomplete")
    assert read()=="unknown"
    q.write_text(json.dumps({"state":"completed"}))
    assert read()=="completed" and not (tmp_path/"STOP").exists()


def test_restore_previous_wgcna_version(api, tmp_path, monkeypatch):
    with monkeypatch.context() as ctx:
        ctx.setattr(wgcna, "__version__", "0.9.5a1")
        example_output(tmp_path)
        raw = wgcna.package(tmp_path, True)
    restored = api.post(PATH + "restore", content=raw)
    assert restored.status_code == 200, restored.text[:130]
    assert restored.json()["result"]["origin"] == "imported"


def test_wsl_probe_receives_only_checked_executable(tmp_path, monkeypatch):
    from types import SimpleNamespace
    path = "/opt/micromamba/envs/r/bin/Rscript"
    monkeypatch.setattr(placement, "sys", SimpleNamespace(platform="win32"))
    monkeypatch.setattr(placement.shutil, "which", lambda name: name)
    seen = []
    monkeypatch.setattr(wgcna, "check_wsl_rscript", lambda value: seen.append(value))

    def probe(argv, **kwargs):
        assert seen == [path] and argv[-3:] == ["probe", ".", path]
        return subprocess.CompletedProcess(argv, 0, stdout=json.dumps(host()).encode())

    monkeypatch.setattr(placement.subprocess, "run", probe)
    fit = wgcna.Fit(**matrix(), engine="wsl", rscript_path=path)
    result = placement.probe(SimpleNamespace(location="wsl", fit=fit), tmp_path, None)
    assert result["packages"] == host()["packages"]
