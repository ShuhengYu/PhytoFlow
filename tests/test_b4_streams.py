"""B4 API, framing and resource boundaries. No WSL, SSH or production binary is invoked."""
from __future__ import annotations

import asyncio
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
from pathlib import Path
import shutil
import subprocess
import sys
import threading
import zipfile

from fastapi import FastAPI
from fastapi.testclient import TestClient
import pytest

from phytoflow.api.pan_prep import install_pan_prep
from phytoflow.api.syri_pair import install_syri_pair
from phytoflow.comparative import b4_streams as w, bridge, pan_prep_io as data, pan_prep_jobs as j
from phytoflow.comparative.tools import hash_file, save

CAP=dict(writable=True,cpus=8,disk=500*data.GiB,available=80*data.GiB,total=100*data.GiB,
         approximate=False,basis="available")
PAN="/api/comparative/pan-prep"
PAIR="/api/comparative/syri-pair"


def test_syri_prefix_metadata_is_exclusive(tmp_path):
    libs = tmp_path/"lib/python3.11/site-packages"
    (tmp_path/"bin").mkdir()
    (tmp_path/"bin/python3").write_bytes(b"test interpreter")

    def metadata(folder, package, version):
        file = libs/folder
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_text(f"Name: {package}\nVersion: {version}\n\n", encoding="ascii")
        return file

    def probe():
        info = dict(state="ready", tool="syri", path=str(tmp_path/"bin/syri"))
        w._dependencies(info)
        return info

    metadata("numpy-2.3.5.dist-info/METADATA", "numpy", "2.3.5")
    metadata("pandas-3.1.2.dist-info/METADATA", "pandas", "3.1.2")
    assert probe()["state"] == "incompatible"
    egg = "pysam-0.24.1-py3.11.egg-info/PKG-INFO"
    metadata(egg, "pysam", "0.24.0")
    assert probe()["state"] == "incompatible"
    metadata(egg, "unrelated", "0.24.1")
    assert probe()["state"] == "incompatible"
    metadata(egg, "pysam", "0.24.1")
    assert probe()["state"] == "ready" and probe()["support_versions"]["pysam"] == "0.24.1"
    metadata("pysam-0.24.0.dist-info/METADATA", "pysam", "0.24.0")
    assert probe()["state"] == "incompatible"


@pytest.fixture
def app(tmp_path,monkeypatch):
    monkeypatch.setattr(j,"capacity",lambda _:CAP.copy())
    app=FastAPI()
    app.state.profile_store=None
    install_pan_prep(app,tmp_path)
    install_syri_pair(app,tmp_path)
    with TestClient(app) as client:
        yield client,app.state.b4_jobs
    app.state.b4_jobs.close()


def settings(probe=False):
    files={"ref.fa":b"abc","qry.fa":b"xyz","pairs.tsv":b"p1"}
    config=dict(b4_version=1,task=w.SYRI,backend="wsl",threads=2,seed=731,
                input_streams={k:len(v) for k,v in files.items()},inputs={k:data.digest(v) for k,v in files.items()},
                reference=dict(code="R",assembly_id="V1"),query=dict(code="Q",assembly_id="V2"),
                budget=dict(S=8,U=8,P=0,N=0,G=6,F=0,E=1),tool_identity={},bin_dirs=[],
                stream_protocol=w.PROTOCOL,workers={k:"a"*64 for k in w.WORKERS})
    if probe:
        for k in ("reference","query","tool_identity"):
            config.pop(k)
        config.update(task=w.PROBE,probe_task=w.SYRI,inputs={},input_streams={})
    return config,files


def test_12_13_128_pairs_and_shared_257th_item(app):
    _,jobs=app
    for i in range(1,129):
        for role in ("genome","annotation"):
            jobs.uploads.reserve(w.PAN,role,1)
        if i in (12,13,128):
            assert len(jobs.uploads.pending)==2*i
    with pytest.raises(j.Failure) as err:
        jobs.uploads.reserve(w.SYRI,"ref_fasta",1)
    assert err.value.status==413


def test_session_budget_and_single_stream_limit(app):
    _,jobs=app
    for task,role,n in [(w.PAN,"genome",16*data.GiB),(w.SYRI,"qry_fasta",8*data.GiB)]:
        jobs.uploads.reserve(task,role,n)
    with pytest.raises(j.Failure):
        jobs.uploads.reserve(w.SYRI,"pairs",1)
    with pytest.raises(j.Failure):
        jobs.uploads.reserve(w.PAN,"annotation",16*data.GiB+1)


def test_upload_rollback_and_locked_release(app):
    client,jobs=app

    async def chunks():
        yield b">x"
        yield b"\nA\n"

    for size in (1,6):
        with pytest.raises(j.Failure):
            asyncio.run(jobs.uploads.put(w.PAN,"genome",size,chunks()))
        assert not jobs.uploads.pending and not list(jobs.uploads.root.iterdir())
    response=client.post(PAN+"/inputs?role=genome",content=b">x\nA\n").json()
    h=response["file_id"]
    with jobs.uploads.using(w.PAN,{h:"genome"}):
        assert client.delete(PAN+"/inputs/"+h).status_code==409
    assert client.delete(PAIR+"/inputs/"+h).status_code==404
    assert client.delete(PAN+"/inputs/"+h).status_code==204


def test_probe_is_empty_and_has_no_terminator(tmp_path):
    cfg,_=settings(True)
    w.validate(cfg)
    request=tmp_path/"control"
    request.write_bytes(b"zip")
    buf=io.BytesIO()
    w.send_frame(buf.write,request,cfg,tmp_path,lambda:None,lambda n:None)
    assert buf.getvalue()==(3).to_bytes(8,"big")+b"zip"
    cfg["inputs"]["ref.fa"]="0"*64
    with pytest.raises(ValueError):
        w.validate(cfg)


def test_stream_budget_and_protocol_reject_nested_or_mixed_traffic():
    cfg,_=settings()
    cfg["input_streams"]["ref.fa"]+=16*data.GiB-8
    cfg["budget"]["S"]=16*data.GiB
    w.validate(cfg)
    cfg["input_streams"]["ref.fa"]+=1
    cfg["budget"]["S"]+=1
    with pytest.raises(ValueError):
        w.validate_streams(cfg)
    for patch in (dict(stream_protocol="b4/2"),dict(depth_streams={}),dict(inputs={"input":dict(bytes=7)}),
                  dict(input_streams={"ref.fa":False})):
        base,_=settings()
        with pytest.raises(ValueError):
            w.validate({**base,**patch})


def test_sorted_short_reads_and_fixed_marker_without_eof(tmp_path):
    cfg,files=settings()
    request=tmp_path/"request.zip"
    request.write_bytes(b"zip")
    for name,value in files.items():
        (tmp_path/name).write_bytes(value)
    output=io.BytesIO()
    w.send_frame(lambda b:output.write(b[:2]),request,cfg,tmp_path,lambda:None,lambda n:None)
    assert output.getvalue()==(3).to_bytes(8,"big")+b"zipp1xyzabc"+w.MARKER
    stream=io.BytesIO(output.getvalue()[11:]+b"!")
    target=tmp_path/"received"
    target.mkdir()
    w.receive(lambda n:stream.read(min(1,n)),target,cfg,lambda:None)
    assert stream.read()==b"!" and {f.name:f.read_bytes() for f in target.iterdir()}==files


def test_truncation_flip_reorder_marker_and_midstream_cancel(tmp_path):
    cfg,_=settings()
    for i,body in enumerate([b"p1xy",b"p1xyZabc"+w.MARKER,b"abcxyzp1"+w.MARKER,b"p1xyzabcPF_B4_END_V9"]):
        dest=tmp_path/str(i)
        dest.mkdir()
        with pytest.raises(ValueError):
            w.receive(io.BytesIO(body).read,dest,cfg,lambda:None)
    def stop():
        raise w.Cancelled()
    with pytest.raises(w.Cancelled):
        w.receive(io.BytesIO(b"p1xyzabc"+w.MARKER).read,tmp_path,cfg,stop)


def test_control_channel_distinguishes_idle_eof_and_extra_byte(monkeypatch):
    monkeypatch.setattr(w.select,"select",lambda *args:([],[],[]))
    assert w.control(1) is False
    monkeypatch.setattr(w.select,"select",lambda *args:([1],[],[]))
    monkeypatch.setattr(w.os,"read",lambda *args:b"")
    with pytest.raises(w.Cancelled):
        w.control(1)
    monkeypatch.setattr(w.os,"read",lambda *args:b"!")
    with pytest.raises(ValueError,match="trailing"):
        w.control(1)


def test_cpu_disk_and_ram_independent_remaining_budgets():
    plan=w.resource_plan(w.PAN,dict(S=100,U=200,N=3,F=3,G=0,P=30,E=1),2)
    assert plan["required_free_bytes"]==100+400+360+144+3*data.GiB
    ram=2*data.GiB+120+1536+144+512*data.MiB
    assert plan["required_ram_bytes"]==ram
    base=dict(CAP,disk=plan["required_free_bytes"],available=ram)
    w.capacity_check(base,plan,2,used=100)
    for bad in [base,dict(CAP,available=ram-1),dict(CAP,cpus=1),dict(CAP,writable=False),dict(CAP,available=None)]:
        with pytest.raises(data.Issue):
            w.capacity_check(bad,plan,2)


def test_load_uses_visible_system_count_and_saved_server_ratio(tmp_path,monkeypatch):
    cfg,_=settings()
    plan=w.validate(cfg)
    monkeypatch.setattr(w,"capacity",lambda _:CAP.copy())
    monkeypatch.setattr(w.os,"cpu_count",lambda:8)
    monkeypatch.setattr(w.os,"getloadavg",lambda:(8,0,0),raising=False)
    with pytest.raises(data.Issue,match="Local"):
        w._guard(tmp_path,cfg,plan,0)
    monkeypatch.setattr(w.os,"getloadavg",lambda:(6,0,0),raising=False)
    w._guard(tmp_path,cfg,plan,0)
    monkeypatch.setattr(w.os,"getpriority",lambda *args:10,raising=False)
    monkeypatch.setattr(w.os,"PRIO_PROCESS",0,raising=False)
    with pytest.raises(data.Issue,match="SSH"):
        w._guard(tmp_path,dict(cfg,backend="ssh",load_guard_ratio=.75),plan,0)


def test_flat_worker_import_uses_only_allowlisted_modules(tmp_path):
    modules=bridge.workers()
    for name in w.WORKERS:
        path=modules.get(name,Path(w.__file__).with_name(name))
        shutil.copyfile(path,tmp_path/name)
    cmd="import sys; sys.path.insert(0,sys.argv[1]); import b4_streams as w; import runtime; print(w.PROTOCOL)"
    result=subprocess.run([sys.executable,"-I","-B","-c",cmd,str(tmp_path)],cwd=tmp_path,capture_output=True,
                          timeout=25,check=True)
    assert result.stdout.strip()==b"b4/1"
    compile(w.BOOTSTRAP,"bootstrap","exec")


def test_worker_manifest_rejects_even_path_safe_tampering(tmp_path):
    cfg,_=settings(True)
    sha=data.digest(data.canonical(cfg))
    (tmp_path/"outputs").mkdir()
    save(tmp_path/"run.json",dict(task="preflight",status="complete",settings_sha256=sha))
    save(tmp_path/"commands.json",[])
    save(tmp_path/"preflight.json",{})
    index=w.entries(tmp_path,["run.json","commands.json","preflight.json"])
    save(tmp_path/w.WORKER_MANIFEST,dict(format=w.PROTOCOL,task="preflight",settings_sha256=sha,files=index))
    assert w.verify_worker(tmp_path,cfg)["status"]=="complete"
    (tmp_path/"preflight.json").write_text('{"unexpected":true}')
    with pytest.raises(ValueError,match="hash"):
        w.verify_worker(tmp_path,cfg)
    (tmp_path/"outputs"/"align.sam").write_bytes(b"test")
    with pytest.raises(ValueError,match="manifest"):
        w.verify_worker(tmp_path,cfg)



@pytest.fixture
def synthetic(app,monkeypatch,tmp_path):
    """Inject a desktop-loopback adapter and hand-authored member table, retaining real audit and packaging."""
    client,service=app
    control=dict(probes=0,runs=0,gate=threading.Event(),started=threading.Event())
    control["gate"].set()
    file=tmp_path/"binary"
    file.write_bytes(b"fixture")

    def environment(self,obj):
        return (dict(b4_version=1,backend="wsl",threads=2,seed=obj["seed"],bin_dirs=[],stream_protocol=w.PROTOCOL,
                     cluster_engine=obj["cluster_engine"],workers={k:"0"*64 for k in w.WORKERS}),None,"1"*64)

    def probe(root,cfg):
        info=dict(path=str(file),state="ready",tool="mmseqs2",sha256=hash_file(file),exit=0,version="20.ae60e")
        return dict(platform="Linux",python="3",capacity=CAP.copy(),tools={"mmseqs2":info},missing={"test":[]})

    def run(self,key,args,*,cwd,expect):
        self.commands.append(dict(tool=key,argv=[key,*args],seed=None,version="20.ae60e",sha256=hash_file(file),
                                  exit=0,stdout="logs/001_mmseqs2.stdout",stderr="logs/001_mmseqs2.stderr"))
        (cwd/expect[0]).write_text("".join(f"G001_000001\tG00{i}_000001\n" for i in (1,2,3)))

    def loopback(work,cfg,profile,notify,stopped):
        probe=cfg["task"]==w.PROBE
        if probe:
            assert not cfg["input_streams"] and not any(k in cfg for k in ("materials","selector","reference"))
            control["probes"]+=1
        else:
            control["runs"]+=1
            control["started"].set()
            assert control["gate"].wait(10)
        result=w.execute_b4(work,cfg,notify,stopped)
        if result["status"]=="cancelled":
            raise w.Cancelled()
        files=data.unique_json((work/w.WORKER_MANIFEST).read_bytes())["files"]
        packed=work/"response.zip"
        w.seal_zip(work,packed,[*files,w.WORKER_MANIFEST])
        dest=work/"received"
        dest.mkdir()
        bridge.unpack(packed,dest)
        return w.verify_worker(dest,cfg)

    monkeypatch.setattr(j.Jobs,"_environment",environment)
    monkeypatch.setattr(bridge,"bridge",loopback)
    monkeypatch.setattr(w,"_guard",lambda *args:None)
    monkeypatch.setattr(w,"_probe",probe)
    monkeypatch.setattr(w,"dependency_group",lambda _: "test")
    monkeypatch.setattr(w.Recorder,"run",run)

    def upload(role,data):
        return client.post(PAN+"/inputs?role="+role,content=data).json()["file_id"]

    materials=[]
    for code in "ABC":
        fasta=upload("genome",b">chr\nATGAAATAA\n")
        gff=upload("annotation",b"chr\tt\tgene\t1\t9\t.\t+\t.\tID=g\n"
                   b"chr\tt\tmRNA\t1\t9\t.\t+\t.\tID=t;Parent=g\nchr\tt\tCDS\t1\t9\t.\t+\t0\tParent=t\n")
        materials.append(dict(code=code,accession=code,species="Ar",assembly_id="a",annotation_id="b",
                              ploidy=2,assembly_mode="primary",fasta_id=fasta,gff3_id=gff))
    obj=dict(task=w.PAN,backend="wsl",cluster_engine="mmseqs2",materials=materials)
    view=client.post(PAN+"/preflight",json=obj).json()
    assert view["ready"],view
    payload={**obj,"plan_sha256":view["plan_sha256"],"acknowledged":[e["id"] for e in view["warnings"]],
             "submission_id":"a"*32}
    try:
        yield client,service,control,payload
    finally:
        control["gate"].set()


def test_queued_cancel_waits_for_running_worker_and_recovers(synthetic):
    client,jobs,control,payload=synthetic
    control["gate"].clear()
    key=jobs.submit(w.PAN,payload)["key"]
    assert control["started"].wait(10)
    other=jobs.submit(w.PAN,dict(payload,submission_id="b"*32))["key"]
    assert jobs.cancel(w.PAN,other)["status"]=="cancelled"
    assert jobs.cancel(w.PAN,key)["cancel_requested"]
    assert not jobs.wait(key,.01)
    assert client.get(PAIR+"/jobs/"+key+"?wait_seconds=120").status_code==404
    assert client.get(PAN+"/jobs/"+key+"?wait_seconds=121").status_code==422
    assert client.get(PAN+"/jobs/"+key+"?wait_seconds=1.0").status_code==422
    with ThreadPoolExecutor(max_workers=1) as pool:
        pending=pool.submit(client.get,PAN+"/jobs/"+key+"?wait_seconds=10")
        control["gate"].set()
        assert pending.result(timeout=15).json()["status"]=="cancelled"
    assert jobs.wait(key,10) and jobs.cancel(w.PAN,key)["status"]=="cancelled"
    assert control["runs"]==1


def test_request_rejects_cross_prefix_unknown_keys_duplicate_json_and_wrong_types(app):
    client,jobs=app
    for data in (b'{"task":"pan_prepare","task":"syri_pair"}',b'{"task":"pan_prepare","backend":"wsl","threads":true}',
                 b'{"task":"pan_prepare","backend":"wsl","command":"false"}',b'[]'):
        assert client.post(PAN+"/preflight",content=data).status_code==422
    assert client.get(PAIR+"/jobs/pp_"+"0"*24).status_code==404
    assert client.get(PAN+"/jobs").headers["cache-control"]=="no-store"
    assert client.post(PAIR+"/inputs?role=ref_fasta&role=qry_fasta",content=b"x").status_code==422
    assert client.get(PAIR+"/jobs/no/table/events?limit=501").status_code==422


def test_simultaneous_retries_only_create_one_job(synthetic):
    client,jobs,control,payload=synthetic
    with ThreadPoolExecutor(max_workers=2) as pool:
        keys=[item["key"] for item in pool.map(lambda _:jobs.submit(w.PAN,payload),range(2))]
    assert keys[0]==keys[1] and jobs.wait(keys[0],10)
    assert control["probes"]==2 and control["runs"]==1
    assert client.post(PAN+"/jobs",json=dict(payload,seed=733)).status_code==409
    assert len(client.get(PAN+"/jobs").json())==1


def test_stale_plan_warnings_and_changed_original_fail_closed(synthetic):
    client,jobs,control,payload=synthetic
    assert payload["acknowledged"]
    for patch in (dict(acknowledged=[]),dict(plan_sha256="0"*64),dict(seed=123)):
        assert client.post(PAN+"/jobs",json={**payload,**patch}).status_code==409
    h=payload["materials"][0]["fasta_id"]
    jobs.uploads.files[h]["path"].write_bytes(b">chr\nATGTTTTAA\n")
    assert client.post(PAN+"/jobs",json=payload).status_code==409
    assert not control["runs"] and not jobs.jobs


def test_two_layers_handoff_paging_and_release_keep_verified_download(synthetic):
    client,jobs,_,payload=synthetic
    res=client.post(PAN+"/jobs",json=payload)
    assert res.status_code==202,res.json()
    key=res.json()["key"]
    assert jobs.wait(key,10)
    status=jobs.status(w.PAN,key)
    assert status["status"]=="complete",status
    url=PAN+"/jobs/"+key
    page=client.get(url+"/table/counts?offset=0&limit=1").json()
    assert page["total"]==1 and page["rows"]==[["MC0000001","1","1","1"]]
    data=dict(matrix_type="copies",manifest_sha256=status["manifest_sha256"])
    assert client.post(url+"/pan-input",json=data).json()["inputs"]["primary"].endswith("\t1\t1\t1\n")
    assert client.post(url+"/pan-input",json={**data,"scope":"eligible_only"}).status_code==409
    h=payload["materials"][0]["fasta_id"]
    assert client.delete(PAN+"/inputs/"+h).status_code==204
    assert not client.get(url).json()["importable"]
    assert client.post(url+"/pan-input",json=data).status_code==409
    archive=client.get(PAN+"/file/"+key+"/results.zip").content
    assert data_digest(archive)==status["archive_sha256"]
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        assert {"manifest.json",w.WORKER_MANIFEST,"outputs/id_map.tsv"}<=set(z.namelist())
        assert not any(name.startswith(("inputs/","private-")) for name in z.namelist())
        assert h not in z.read("manifest.json").decode()


def data_digest(raw):
    return hashlib.sha256(raw).hexdigest()


def test_no_progress_timeout_stops_blocked_writer(tmp_path,monkeypatch):
    cfg,_=settings(True)
    request=tmp_path/"request"
    request.write_bytes(b"test")
    release=threading.Event()

    class Process:
        stdin=io.BytesIO()
        stderr=io.BytesIO()
        returncode=None

        def wait(self,timeout=None):
            if timeout is not None:
                raise subprocess.TimeoutExpired("fixture",timeout)
            return self.returncode

        def poll(self):
            return self.returncode

        def kill(self):
            self.returncode=1
            release.set()

    process=Process()
    monkeypatch.setattr(w.subprocess,"Popen",lambda *args,**kwargs:process)
    monkeypatch.setattr(w,"send_frame",lambda *args:release.wait(5))
    monkeypatch.setattr(w,"MAX_IDLE",-1)
    with pytest.raises(w.Interrupted):
        w._process([],request,tmp_path/"result",cfg,tmp_path,lambda _:None,lambda:False)
    assert release.is_set() and process.returncode==1


def test_exclusive_missing_tool_environment_and_version_controls(tmp_path,monkeypatch):
    cfg,_=settings(True)
    cfg["bin_dirs"]=[str(tmp_path)]
    monkeypatch.setattr(w,"dependency_group",lambda _:"pair_test")
    monkeypatch.setitem(w.REQUIRES,"pair_test",("syri",))
    monkeypatch.setitem(w.SPECS,"syri",(["syri"],["--version"],r"(.*)","syri"))
    monkeypatch.setattr(w,"inventory",lambda *args,**kwargs:pytest.fail("must not use PATH fallback"))
    assert w._probe(tmp_path,cfg)["missing"]=={"pair_test":["syri"]}
    assert w.VERSIONS["minimap2"]=="2.31-r1302" and w.VERSIONS["syri"]=="1.8.2"


def test_command_evidence_checks_subcommand_and_order():
    cfg,_=settings()
    tools={k:dict(version=v,sha256=k) for k,v in w.VERSIONS.items()}
    rows=[dict(tool=k,argv=[k,*args],exit=0,seed=None,**tools[k]) for k,args in w.syri_pair.commands(2)]
    w.verify_commands(cfg,rows,tools,{})
    for replacement in ([rows[0],rows[2],rows[1],*rows[3:]],rows[:-1],[dict(rows[0],exit=1),*rows[1:]]):
        with pytest.raises(ValueError):
            w.verify_commands(cfg,replacement,tools,{})


@pytest.mark.parametrize("bases,tier", [(280_000, "small"), (50_000_000, "small"),
                                        (50_000_001, "large"), (1_000_000_000, "large")])
@pytest.mark.parametrize("threads", [2, 8])
def test_pair_capacity_boundaries(bases, tier, threads):
    budget = dict(S=100, U=200, N=0, F=0, G=bases, P=0, E=1)
    plan = w.resource_plan(w.SYRI, budget, threads)
    base, per_thread = (1536, 256) if tier == "small" else (4096, 512)
    ram = (base + threads * per_thread) * data.MiB + 12 * bases
    assert plan["required_ram_bytes"] == ram
    assert plan["required_free_bytes"] == 100 + 400 + 24 * bases + 3 * data.GiB
    w.capacity_check(dict(CAP, available=ram), plan, threads)
    for available in (ram - 1, None, 0):
        with pytest.raises(data.Issue, match="memory"):
            w.capacity_check(dict(CAP, available=available), plan, threads)


def test_small_pair_still_requires_two_cpus():
    plan = w.resource_plan(w.SYRI, dict(S=100, U=200, N=0, F=0, G=280000, P=0, E=1), 2)
    with pytest.raises(data.Issue, match="CPU"):
        w.capacity_check(dict(CAP, cpus=1), plan, 2)
