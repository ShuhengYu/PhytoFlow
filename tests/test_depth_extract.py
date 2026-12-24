"""Deterministic interval and API controls. Binary integration uses real tools separately."""
import gzip
import hashlib
import io
import json
import math
import shlex
import struct
import threading
from types import SimpleNamespace
import zipfile
import zlib

from fastapi import FastAPI
from fastapi.testclient import TestClient
import pytest

from phytoflow.api.comparative_depth import install_depth
from phytoflow.comparative import bridge, depth_extract as depth, depth_jobs, dosage, formats, runtime, tools
from phytoflow.comparative.results import seal
from phytoflow.comparative.sequences import table

TARGETS = "c\t0\t6\tL\tg\tA\nc\t3\t8\tL\tg\tA\nc\t10\t12\tL\tg\tA\nc\t12\t20\tL\th\tA\n"
REF = "c\t20\t25\nc\t23\t30\n"
SAMPLE = dict(accession="line1", assembly_id="ref", source="unit control", bam_id="a"*32, index_id="b"*32)
PATH = "/api/comparative/depth"


def header(length=100, order="coordinate", checksum=None, binary=None):
    """A single empty BGZF/BAM header for parser tests, with no measured reads."""
    text = f"@HD\tVN:1.6\tSO:{order}\n@SQ\tSN:c\tLN:{length}"
    if checksum:
        text += "\tM5:" + checksum
    header = (text + "\n").encode()
    payload = b"BAM\1" + struct.pack("<I", len(header)) + header + struct.pack("<II2sI", 1, 2, b"c\0", binary or length)
    raw = zlib.compress(payload)[2:-4]
    return (b"\x1f\x8b\x08\x04" + b"\0"*6 + b"\x06\0BC\x02\0" + struct.pack("<H", len(raw)+25)
            + raw + struct.pack("<II", zlib.crc32(payload), len(payload)))


BAI = b"BAI\1" + struct.pack("<III", 1, 0, 0)
CSI = gzip.compress(b"CSI\1" + struct.pack("<IIIII", 14, 5, 0, 1, 0))


def windows(targets=TARGETS, reference=REF):
    return depth.regions(depth.parse("depth_targets_bed", targets)[1],
                         depth.parse("depth_reference_bed", reference)[1], {"c":100})


def test_union_length_weighting_and_zero_handling():
    wins, merged = windows()
    assert merged == 2 and [(a, b) for _, a, b, _ in wins.values()] == [(0,8), (10,12), (12,20), (20,30)]
    counts = dict(zip(wins, [8, 12, 0, 30]))
    g, h = depth.summarize(SAMPLE, wins, counts, "samtools")
    assert g["reference_depth"] == 3 and g["mean_depth"] == 2
    assert g["depth_ratio"] == 2/3 and g["log2_ratio"] == math.log2(2/3)
    assert h["depth_ratio"] == 0 and h["log2_ratio"] == "NA"
    assert "copy_number" not in g
    counts["R4"] = 0
    with pytest.raises(ValueError, match="reference"):
        list(depth.summarize(SAMPLE, wins, counts, "samtools"))


def test_depth_columns_and_optional_bed_header():
    raw = "#region list\n#chrom\tstart\tend\tlocus_id\tgene_id\tsubgenome\n" + TARGETS
    assert windows(raw) == windows()
    assert windows(reference="chrom\tstart\tend\n"+REF) == windows()
    # Sharing bases across two different genes is legitimate. The baseline remains separate.
    assert len(windows(TARGETS+"c\t0\t4\tK\tother\tB\n")[0]) == 5
    assert depth.POLICIES.keys() == {"samtools", "mosdepth", "bedtools"}
    assert formats.check("depth_targets_bed",raw)["records"]==4
    assert formats.check("depth_reference_bed",REF)["records"]==2
    req=depth_jobs.Request(samples=[SAMPLE],targets_id="c"*32,reference_id="d"*32)
    assert formats.check("depth_bams",req.sample_table())["records"]==1
    with pytest.raises(ValueError):
        formats.check("depth_targets_bed",REF)


@pytest.mark.parametrize("data", [
    "c\t1\t1\tL\tg\tA\n", "c\t-2\t1\tL\tg\tA\n", "c\t1.0\t4\tL\tg\tA\n",
    "c\t0\t101\tL\tg\tA\n", "x\t0\t5\tL\tg\tA\n", "c\t0\t5\tL\tg\n",
    "c\t0\t5\tL\tg\tNA\n", "c\t0\t5\tL\tg\tA\nc\t0\t5\tL\tg\tA\n",
    TARGETS + "c\t0\t5\tL\tg\tB\n", "c\t0\t10\t=cmd\tg\tN\n",
    "c\t20\t21\tL\tg\tA\n", "c\t19\t26\tL\tg\tA\n", "c\t27\t35\tL\tg\tA\n",
])
def test_bounds_duplicates_and_independent_baseline(data):
    with pytest.raises(ValueError):
        windows(data)


@pytest.mark.parametrize("override", [
    {"threads": 9}, {"threads": 0}, {"threads": True}, {"depth_engine":"other"},
    {"backend":"ssh"}, {"samples":[dict(SAMPLE, bam_id="path/to/file")]},
    {"samples":[SAMPLE, dict(SAMPLE, accession="line2")]},
    {"samples":[SAMPLE, dict(SAMPLE, bam_id="1"*32, index_id="2"*32, accession="LINE1")]},
    {"samples":[SAMPLE, dict(SAMPLE, bam_id="1"*32, index_id="2"*32, accession="line2",assembly_id="diff")]},
    {"samples":[dict(SAMPLE, source="a\tb")]}, {"samples":[dict(SAMPLE, source="#")] , "input_path":"test"},
])
def test_depth_request_schema(override):
    with pytest.raises(ValueError):
        depth_jobs.Request(**{**dict(samples=[SAMPLE], targets_id="c"*32, reference_id="d"*32), **override})


def test_header_and_index_cross_checks(tmp_path):
    bam, idx = tmp_path / "temp.bam", tmp_path / "temp.bai"
    for raw in [b"x", header(order="queryname"), header(binary=30), header(checksum="bad")]:
        bam.write_bytes(raw)
        with pytest.raises(ValueError):
            depth.bam_header(bam)
    bam.write_bytes(header(checksum="a"*32))
    assert depth.bam_header(bam) == ({"c":100}, {"c":"a"*32})
    for data, role in [(BAI,"bai"), (CSI,"csi")]:
        idx.write_bytes(data)
        depth.check_index(idx,1,role)
        with pytest.raises(ValueError):
            depth.check_index(idx,2,role)
        with pytest.raises(ValueError):
            depth.check_index(idx,1,"csi" if role == "bai" else "bai")
    other = tmp_path/"temp2.bam"
    req = depth_jobs.Request(samples=[SAMPLE,dict(SAMPLE,accession="other",bam_id="1"*32,index_id="2"*32)],
                             targets_id="c"*32,reference_id="d"*32)
    for raw in [header(checksum="b"*32), header(length=200)]:
        other.write_bytes(raw)
        with pytest.raises(ValueError, match="dictionaries"):
            depth.inspect(req.sample_table(),TARGETS,REF,[(bam,idx,"csi"),(other,idx,"csi")])


@pytest.mark.parametrize("engine,rows", [
    ("samtools","c\t0\t4\tR1\t5\n"),
    ("bedtools","c\t0\t4\tR1\t1\t3\t4\t0.75\nc\t0\t4\tR1\t2\t1\t4\t0.25\nall\t2\t1\t4\t0.25\n"),
    ("mosdepth","c\t0\t4\tR1\t1.25\n")])
def test_totals_are_depth_not_breadth(tmp_path,engine,rows):
    path=tmp_path/"result"
    path.write_text(rows)
    w={"R1":("c",0,4,None)}
    assert depth.read_depths(path,w,engine)=={"R1":5}
    with pytest.raises(ValueError):
        depth.read_depths(path,dict(w,R2=("c",4,6,None)),engine)
    path.write_text(rows+rows)
    with pytest.raises(ValueError):
        depth.read_depths(path,w,engine)
    path.write_text(rows.replace("c\t0\t4","c\t1\t4"))
    with pytest.raises(ValueError):
        depth.read_depths(path,w,engine)


@pytest.fixture
def client(tmp_path):
    app = FastAPI()
    app.state.profile_store = None
    install_depth(app, tmp_path)
    with TestClient(app) as c:
        yield c
    app.state.depth_jobs.pool.shutdown(wait=True)
    if app.state.depth_jobs.uploads.area:
        app.state.depth_jobs.uploads.area.cleanup()


def request_files(c):
    def upload(role,data):
        r=c.post(PATH+"/inputs",params={"role":role},content=data)
        assert r.status_code==200,r.text
        assert r.json()["sha256"]==hashlib.sha256(data).hexdigest() and r.json()["bytes"]==len(data)
        return r.json()["file_id"]
    return dict(task="depth_extract", depth_engine="bedtools", threads=1,
                targets_id=upload("targets",TARGETS.encode()),reference_id=upload("reference",REF.encode()),
                samples=[dict(SAMPLE,bam_id=upload("bam",header()),index_id=upload("bai",BAI))])


def test_file_roles_and_explicit_tool_failures(client,monkeypatch):
    c=client
    assert c.post(PATH+"/inputs?role=path",content=b"x").status_code==400
    assert c.post(PATH+"/inputs?role=bam",content=b"").status_code==400
    req=request_files(c)
    assert c.post(PATH+"/preflight",json=dict(req,targets_id=req["reference_id"])).status_code==400
    monkeypatch.setattr(tools.shutil,"which",lambda *a,**kw:None)
    for engine,required in [("samtools",{"samtools"}), ("bedtools",{"samtools","bedtools"}), ("mosdepth",{"samtools","mosdepth"})]:
        r=c.post(PATH+"/preflight",json=dict(req,depth_engine=engine))
        assert r.status_code==200,r.text
        assert not r.json()["ready"] and set(r.json()["missing"])==required
        assert all("conda install" in hint for hint in r.json()["errors"][:len(required)])
    assert c.get(PATH+"/jobs").json()==[]
    r=c.post(PATH+"/jobs",json=req)
    assert r.status_code==200,r.text
    k=r.json()["key"]
    c.app.state.depth_jobs.pool.shutdown(wait=True)
    state=c.get(PATH+"/jobs/"+k).json()
    assert state["status"]=="failed" and "bedtools" in state["error"]
    assert c.post(PATH+"/jobs",json=req).status_code==400  # Consumed IDs never resolve twice.
    assert c.get(PATH+"/jobs/"+k+"/depth-input").status_code==400
    blob=c.get(PATH+"/file/"+k+"/results.zip").content
    assert hashlib.sha256(blob).hexdigest()==state["archive_sha256"]
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        assert json.loads(z.read("commands.json"))==[]
        assert not any(name.endswith((".bam",".bai",".csi")) for name in z.namelist())


def test_stop_waits_for_worker_and_never_allows_transfer(client,monkeypatch):
    started=threading.Event()
    release=threading.Event()
    def hold(work,settings,profile,report,stopped,python):
        started.set()
        assert release.wait(10) and stopped()
        return {"status":"cancelled"}
    monkeypatch.setattr(depth_jobs,"bridge",hold)
    c=client
    req=request_files(c)
    key=c.post(PATH+"/jobs",json=req).json()["key"]
    try:
        assert started.wait(10)
        assert c.post(PATH+"/jobs/"+key+"/cancel").status_code==200
        assert key in c.app.state.depth_jobs.active
    finally:
        release.set()
    c.app.state.depth_jobs.pool.shutdown(wait=True)
    assert c.get(PATH+"/jobs/"+key).json()["status"]=="cancelled"
    assert c.get(PATH+"/jobs/"+key+"/depth-input").status_code==400
    assert c.post(PATH+"/jobs/"+key+"/cancel").status_code==400
    assert c.get(PATH+"/jobs").json()[0]["key"]==key


def test_modified_upload_stops_before_backend(client,monkeypatch):
    req=request_files(client)
    manager=client.app.state.depth_jobs
    file=manager.uploads.entries[req["samples"][0]["index_id"]].path
    file.write_bytes(BAI[:-1]+b"\x01")
    monkeypatch.setattr(depth_jobs,"bridge",lambda *a:pytest.fail("Must stop before transfer"))
    item=client.post(PATH+"/jobs",json=req).json()
    manager.pool.shutdown(wait=True)
    assert "Modified upload" in manager.status(item["key"])["error"]


def test_verified_table_transfer_and_tamper_detection(tmp_path):
    jobs=depth_jobs.DepthJobs(tmp_path,None)
    key="depth_"+"3"*24
    folder=jobs.root/key
    work=folder/"job"
    out=work/"outputs"
    out.mkdir(parents=True)
    w,_=windows()
    rows=list(depth.summarize(SAMPLE,w,dict(zip(w,[8,12,0,30])),"samtools"))
    table(out/"depth.tsv",rows,depth.DEPTH_COLUMNS)
    state={"key":key,"task":"depth_extract","status":"complete"}
    tools.save(folder/"state.json",dict(state,**seal(work,state,folder/"results.zip")))
    data=jobs.depth_input(key)
    assert data["sha256"]==hashlib.sha256(data["text"].encode()).hexdigest()
    assert dosage.analyze(dosage.Analysis(inputs={"depth":data["text"]}))["summary"]["depth"]["unresolved"]==2
    (out/"depth.tsv").write_text(data["text"].replace("line1","line2"),encoding="utf-8")
    with pytest.raises(ValueError,match="Changed depth"):
        jobs.depth_input(key)


def test_ssh_argv_and_thread_guards_without_connecting(tmp_path,monkeypatch):
    profile=SimpleNamespace(ssh_alias="saved", remote_work_root="/allowed/test root", max_threads=3, load_guard_ratio=0.7)
    monkeypatch.setattr(bridge.remote_ssh,"_ssh_base_cmd",lambda *a,**k:["inert"])
    args=shlex.split(bridge.command_for("ssh",profile)[-1])
    assert args[:7]==["nice","-n","10","python3","-I","-B","-c"]
    assert args[7]==bridge.BOOTSTRAP and args[8:]==["/allowed/test root","3","0.7"]
    assert {"admission.py","depth_extract.py","miniprot_search.py"}<=bridge.workers().keys()
    with pytest.raises(ValueError,match="profile"):
        bridge.bridge(tmp_path,{"backend":"ssh","threads":4},profile,lambda *_:None,lambda:False)
    with pytest.raises(ValueError):
        bridge.command_for("ssh",profile,"/bin/../bin/python3")
    profile.remote_work_root="/"
    with pytest.raises(ValueError):
        bridge.command_for("ssh",profile)


def test_overloaded_probe_reports_and_blocks_before_command(tmp_path,monkeypatch):
    (tmp_path/"inputs").mkdir()
    cfg=dict(task="preflight",backend="ssh",bin_dirs=[],threads=1,seed=731,load_guard_ratio=0.8)
    def busy(settings):
        raise ValueError("Server busy")
    monkeypatch.setattr(runtime,"check_ssh_load",busy)
    monkeypatch.setattr(tools.shutil,"which",lambda *a,**kw:None)
    state=runtime.execute(tmp_path,cfg,lambda *_:None,lambda:False)
    assert state["status"]=="complete"
    pf=json.loads((tmp_path/"preflight.json").read_bytes())
    assert pf["admission_error"]=="Server busy"
    pf["tools"]["samtools"].update(state="ready",path=str(tmp_path/"run.json"),
                                   sha256=tools.hash_file(tmp_path/"run.json"))
    recorder=tools.Recorder(tmp_path,cfg,pf,lambda *_:None,lambda:False)
    monkeypatch.setattr(tools,"check_ssh_load",busy)
    monkeypatch.setattr(tools.subprocess,"Popen",lambda *a,**k:pytest.fail("No command may start"))
    with pytest.raises(ValueError,match="Server busy"):
        recorder.run("samtools",["--version"])
    assert not recorder.commands
