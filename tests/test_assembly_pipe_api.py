"""Assembly API and the M1 seam. Build fixture receipts, never execute registered tools."""
import hashlib
import io
import json
from pathlib import Path
import threading
import time
import zipfile

import pytest
from fastapi.testclient import TestClient

from phytoflow.api.app import create_app
from phytoflow.assembly_pipe import asm_analysis, asm_worker, node, receipts, transport
from phytoflow.comparative.tools import hash_file, save
from phytoflow.genome_qc.engine import BUNDLE

PREFIX = "/api/assembly-pipe"
TOKEN = "local-assembly-test-token"
INPUT = b">chr\nACGTACGT\n"
HEADER = ("# BUSCO version is: 6.1.0\n"
          "# The lineage dataset is: plant_odb10 (Creation date: 2024-02-03, number of genomes: 23, number of BUSCOs: 1)\n")
SHORT = HEADER + (
    "# BUSCO was run in mode: euk_genome_min\n"
    "C:100.0%[S:100.0%,D:0.0%],F:0.0%,M:0.0%,n:1,E:100.0%\n"
    "\t1\tComplete BUSCOs (C)\t(of which 1 contain internal stop codons)\n"
)
FULL = HEADER + (
    "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\n"
    "1at10\tComplete\tchr\t1\t8\t+\t45.5\t2\n"
)
QUAST = "Assembly\tassembly\n# contigs\t1\nLargest contig\t8\nTotal length\t8\nN50\t8\n"
ANNOTATION = ("chr\tfixture\tgene\t1\t8\t.\t+\t.\tID=g1\n"
              "chr\tfixture\tmRNA\t1\t8\t.\t+\t.\tID=t1;Parent=g1\n"
              "chr\tfixture\texon\t1\t8\t.\t+\t.\tParent=t1\n"
              "chr\tfixture\tCDS\t2\t7\t.\t+\t.\tParent=t1\n")


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def build_fixture(work, settings, *, conflict=False):
    out = work / "outputs"
    out.mkdir(parents=True)
    (out / "assembly.fa").write_bytes(INPUT)
    (out / "short_summary.txt").write_text(SHORT)
    (out / "full_table.tsv").write_text(FULL)
    (out / "report.tsv").write_text(QUAST)
    keys = asm_worker.required(settings)
    stats = dict(assembly=dict(length=8, longest=8, contigs=1, n50=8, fasta_sha256=digest(INPUT)),
                 quast={"Total length":8, "Largest contig":8, "# contigs":1, "N50":8},
                 busco=dict(lineage="plant_odb10", n=1, offline=True, opt_out=True, mode="genome"))
    if "hifiasm" in keys:
        gfa = out / "primary.gfa"
        gfa.write_bytes(b"S\tchr\tACGTACGT\n")
        stats["assembly"].update(gfa_sha256=hash_file(gfa), links=0)
    if settings["liftoff"]:
        ref = work.parent / "ref.gff3"
        ref.write_text(ANNOTATION.replace("\t+\t.\tParent=t1", "\t+\t0\tParent=t1"))
        mapped = out / "mapped.gff3"
        mapped.write_text(ANNOTATION.replace("ID=g1", "ID=g1;coverage=1;sequence_ID=1"))
        missing = out / "unmapped_features.txt"
        missing.write_text("g1\n" if conflict else "")
        stats["liftoff"] = asm_analysis.transfer_audit(ref, mapped, missing, out, .5, .5)
        save(out / "liftoff_audit.json", stats["liftoff"])
    (work / "logs").mkdir()
    tools, commands = {}, []
    for key in keys:
        path = "/fixture/bin/" + key
        version = "6.1.0" if key=="busco" else "1.2.3"
        ident = digest(path.encode())
        tools[key] = {"path":path, "version":version, "sha256":ident, "state":"ready", "opt_out":True}
        argv = [path]
        if key == "busco":
            argv += ["--offline", "--miniprot", "--opt-out-run-stats"]
        (work / "logs" / key).write_text("Fixture receipt")
        commands.append(dict(tool=key, exit=0, argv=argv, version=version, sha256=ident,
                             stdout="logs/"+key, stderr="logs/"+key))
    save(work / "preflight.json", dict(tools=tools, ready=True, required=keys,
                                       lineage={"name":"plant_odb10"}))
    save(work / "commands.json", commands)
    state = dict(key=work.parent.name, settings=settings, stats=stats, status="complete")
    save(work / "run.json", state)
    return state


class FixtureBridge:
    """Substitute only the Linux connection. The real archive and desktop checks still run."""
    def __init__(self, tmp_path):
        self.root = tmp_path / "node"
        self.actions = []
        self.data = b""
        self.disconnect = False
        self.blocked = False
        self.conflict = False

    def __call__(self, folder, backend, profile, action, *, envelope=None, dest=None, files=None, stopped=None):
        self.actions.append(action)
        if envelope:
            with zipfile.ZipFile(envelope) as z:
                settings = json.loads(z.read("job/settings.json"))
                for name, expected in settings["workers"].items():
                    assert digest(z.read("code/"+name)) == expected
                entries = [name for name in z.namelist() if name.startswith("job/inputs/")]
                assert not any("private" in name for name in z.namelist())
                assert not entries
                if action == "probe":
                    assert not files and settings["input_streams"] == {}
                    return dict(ready=not self.blocked, blockers=["missing BUSCO"] if self.blocked else [],
                                resources=settings["resources"], tools={})
                assert settings["input_streams"] == {k: f.size for k, f in files.items()}
                wire = io.BytesIO()
                transport._write_streams(wire, envelope, files, stopped)
                raw = envelope.read_bytes()
                assert wire.getvalue() == raw + b"".join(files[name].path.read_bytes() for name in sorted(files))
                inbound = self.root / (folder.name + "-incoming")
                inbound.mkdir(parents=True)
                wire.seek(0)
                node.receive(inbound, action, len(raw), digest(raw), src=wire)
                for name, meta in settings["inputs"].items():
                    assert hash_file(inbound/"job/inputs"/name) == meta["sha256"]
            work = self.root / folder.name / "job"
            build_fixture(work, settings, conflict=self.conflict)
            buf = io.BytesIO()
            with zipfile.ZipFile(buf, "w") as z:
                for file in work.rglob("*"):
                    if file.is_file():
                        z.write(file, file.relative_to(work).as_posix())
            self.data = buf.getvalue()
            return {"key":folder.name, "status":"running"}
        if action == "fetch":
            dest.write_bytes(self.data)
            return
        if self.disconnect:
            self.disconnect = False
            raise transport.ConnectionLost("test disconnect")
        return dict(status="complete", result=dict(bytes=len(self.data),sha256=digest(self.data)))


@pytest.fixture(scope="module")
def client(tmp_path_factory):
    app = create_app(data_dir=tmp_path_factory.mktemp("assembly"), api_token=TOKEN)
    with TestClient(app,headers={"X-PhytoFlow-Token":TOKEN}) as c:
        yield c


def upload(client, role, raw, name="private.fa"):
    res = client.post(PREFIX+"/inputs", params={"role":role,"name":name}, content=raw)
    assert res.status_code == 200, res.text
    info = res.json()
    assert "private" not in res.text and info["sha256"] == digest(raw)
    return info["file_id"]


def payload(client, task="asm_qc", liftoff=False):
    files = [upload(client, "assembly" if task=="asm_qc" else "reads", INPUT)]
    if liftoff:
        files += [upload(client,"reference",INPUT), upload(client,"annotation",ANNOTATION.encode(),"ref.gff3")]
    return dict(task=task, files=files, backend="wsl", lineage="plant_odb10", liftoff=liftoff,
                expected_bp=8 if task=="asm_hifi" else None)


def wait_for(client, key):
    deadline = time.monotonic() + 30
    while time.monotonic() < deadline:
        status = client.get(PREFIX+"/jobs/"+key).json()
        if status["status"] not in {"queued","running"}:
            return status
        time.sleep(.02)
    pytest.fail("assembly fixture timed out")


def test_authorization_size_and_scripts(client):
    auth = {"X-PhytoFlow-Token":""}
    url = PREFIX+"/inputs"
    params = dict(role="assembly", name="a.fa")
    assert client.post(url, params=params, headers=auth, content=INPUT).status_code == 401
    assert client.post(url, params=params, content=b"").status_code == 413
    assert client.post(url, params=params, content=b"N").status_code == 400
    assert client.post(url, params=params, headers={"Content-Length":"99"}, content=INPUT).status_code == 400
    assert client.post(url, params=dict(role="assembly", name="../f.fa"), content=INPUT).status_code == 400
    assert client.get(PREFIX+"/jobs", headers=auth).status_code == 401
    assert client.get(PREFIX+"/jobs/nonsense").status_code == 400
    assert client.post(PREFIX+"/preflight",json=dict(task="asm_qc", files=["../a.fa"])).status_code == 422
    data = {"steps":["edta"],"scheduler":"slurm"}
    res = client.post(PREFIX+"/bundles", json=data)
    assert res.headers["X-PhytoFlow-Status"] == "generated_only"
    native = client.post(PREFIX+"/bundles?native=true", json=data).json()
    assert native["format"] == "zip" and client.get(native["file"]).content == res.content
    assert client.post(PREFIX+"/bundles",headers=auth, json=data).status_code == 401
    assert client.post(PREFIX+"/bundles",json={**data,"steps":["arbitrary"]}).status_code == 422


@pytest.mark.parametrize("task,liftoff", [("asm_qc",False), ("asm_hifi",True)])
def test_submit_verify_import_m1_and_reject_changed_output(client,tmp_path,monkeypatch,task,liftoff):
    bridge = FixtureBridge(tmp_path)
    monkeypatch.setattr(transport, "control", bridge)
    req = payload(client,task,liftoff)
    checked = client.post(PREFIX+"/preflight",json=req)
    assert checked.json()["ready"] and bridge.actions == ["probe"]
    res = client.post(PREFIX+"/jobs",json=req).json()
    assert res["status"] == "queued" and res["task"] == task
    key = res["key"]
    job = wait_for(client,key)
    assert job["status"] == "complete", job
    assert job["stats"]["busco"]["internal_stops"] == 1
    assert "internal stops" in job["warnings"][0]
    assert job["outputs"]["outputs/assembly.fa"]["sha256"] == digest(INPUT)
    assert bridge.actions == ["probe","probe","launch","poll","fetch"]
    assert any(s["key"]==key for s in client.get(PREFIX+"/jobs").json())
    path=PREFIX+"/jobs/"+key
    file=PREFIX+"/file/"+key+"/results.zip"
    readonly={"X-PhytoFlow-Token":""}
    token=client.app.state.file_token
    assert client.get(file,headers=readonly).status_code == 401
    assert client.post(path+"/export-native",headers=readonly,params={"token":token}).status_code == 401
    z = client.get(file,headers=readonly,params={"token":token})
    assert digest(z.content) == job["archive_sha256"]
    native = client.post(path+"/export-native").json()
    assert client.get(native["file"]).content == z.content
    with zipfile.ZipFile(io.BytesIO(z.content)) as archive:
        assert digest(archive.read("manifest.json")) == job["manifest_sha256"]
        assert all(file_id.encode() not in archive.read("settings.json") for file_id in req["files"])
        assert not any(name.startswith("inputs/") for name in archive.namelist())
    for item in req["files"]:
        assert client.delete(PREFIX+"/inputs/"+item).json()["released"]
    imported = client.post(path+"/import-m1")
    assert imported.is_success, imported.text
    output = imported.json()
    m1 = output["result"]
    assert output["source_job"] == key and not output["snapshot"]
    assert m1["external"]["busco"][0]["n"] == 1
    assert m1["external"]["busco_stops"][0][1] == 1
    assert key in m1["options"]["source"] and job["manifest_sha256"] in m1["options"]["source"]
    assert m1["inputs"]["assembly"]["sha256"] == digest(INPUT)
    assert ("annotation" in m1["inputs"]) is liftoff
    if liftoff:
        assert "Missing CDS phase" in m1["options"]["source"]
    asset = client.get("/api/genome-qc/"+output["key"]+"/asset/"+BUNDLE)
    assert asset.is_success
    with zipfile.ZipFile(io.BytesIO(asset.content)) as z:
        assert z.testzip() is None
    folder = client.app.state.assembly_pipe.folder(key)
    (folder / "job/outputs/assembly.fa").write_bytes(b">chr\nACGTACGA\n")
    assert client.post(path+"/import-m1").status_code == 422
    (folder / "results.zip").write_bytes(b"changed")
    assert client.get(file).status_code == 400


def test_unavailable_tool_blocks_launch_and_reimport(client,monkeypatch,tmp_path):
    bridge = FixtureBridge(tmp_path)
    bridge.blocked = True
    monkeypatch.setattr(transport, "control", bridge)
    req = payload(client)
    info = client.post(PREFIX+"/preflight",json=req).json()
    assert not info["ready"]
    key = client.post(PREFIX+"/jobs",json=req).json()["key"]
    status = wait_for(client,key)
    assert status["status"] == "failed" and "BUSCO" in status["error"]
    assert bridge.actions == ["probe","probe"]
    assert client.post(PREFIX+"/jobs/"+key+"/import-m1").status_code == 422


def test_reconnect_without_resubmission(client,monkeypatch,tmp_path):
    bridge = FixtureBridge(tmp_path)
    bridge.disconnect = True
    monkeypatch.setattr(transport, "control", bridge)
    key = client.post(PREFIX+"/jobs",json=payload(client)).json()["key"]
    path = PREFIX+"/jobs/"+key
    assert wait_for(client,key)["status"] == "interrupted"
    assert client.post(path+"/import-m1").status_code == 422
    assert client.post(path+"/reattach").is_success
    assert wait_for(client,key)["status"] == "complete"
    assert bridge.actions.count("launch") == 1
    assert client.post(path+"/reattach").status_code == 400


def test_cancel_bounded_slot_during_preflight(client,monkeypatch):
    gate = threading.Event()
    probing = threading.Event()

    def hold(*args, **kwargs):
        probing.set()
        assert gate.wait(10)
        return {"ready":True}

    monkeypatch.setattr(transport, "send", hold)
    req = payload(client)
    key = client.post(PREFIX+"/jobs",json=req).json()["key"]
    try:
        assert probing.wait(5)
        assert client.post(PREFIX+"/jobs",json=req).status_code == 400
        assert client.post(PREFIX+"/jobs/"+key+"/cancel").is_success
        assert client.delete(PREFIX+"/inputs/"+req["files"][0]).status_code == 400
    finally:
        gate.set()
    assert wait_for(client,key)["status"] == "cancelled"
    assert client.post(PREFIX+"/jobs/"+key+"/import-m1").status_code == 422


@pytest.mark.parametrize("problem",["version","counts","mode","quast","tool","offline","optout","graph"])
def test_desktop_verification_rejects_contradictions(tmp_path,problem):
    work = tmp_path / "job"
    state = build_fixture(work, dict(task="asm_hifi",liftoff=False,lineage="plant_odb10"))
    out = work / "outputs"
    if problem == "version":
        (out/"full_table.tsv").write_text(FULL.replace("6.1.0","5.8.2"))
    elif problem == "counts":
        (out/"full_table.tsv").write_text(FULL.replace("Complete","Fragmented"))
    elif problem == "mode":
        (out/"short_summary.txt").write_text(SHORT.replace("euk_genome_min","proteins"))
    elif problem == "quast":
        (out/"report.tsv").write_text(QUAST.replace("N50\t8","N50\t7"))
    elif problem == "graph":
        (out/"primary.gfa").write_bytes(b"S\tchr\tCCGTACGT\n")
    else:
        commands = json.loads((work/"commands.json").read_bytes())
        if problem == "tool":
            commands[-1]["exit"] = 1
        else:
            commands[-1]["argv"].remove("--offline" if problem=="offline" else "--opt-out-run-stats")
        save(work/"commands.json",commands)
    with pytest.raises(ValueError):
        receipts.verify(work,state)


def test_upload_content_length_accepts_eleven_digits_within_bound(client,monkeypatch):
    from contextlib import contextmanager

    @contextmanager
    def accept(role, name, size):
        yield lambda chunk: None, lambda: {"bytes":size}

    monkeypatch.setattr(client.app.state.assembly_pipe.uploads,"upload",accept)
    for n in (2**30+1,10_000_000_000,16*2**30,16*2**30+1):
        result = client.post(PREFIX+"/inputs", params=dict(role="reads", name="a.fq"),
                             headers={"Content-Length":str(n)},content=INPUT)
        if n <= 16*2**30:
            assert result.json()["bytes"] == n
        else:
            assert result.status_code == 413


@pytest.mark.parametrize("threads", [0, 32, 64, 256, 257, "2; x"])
def test_offline_threads_api(client, threads):
    data = dict(steps=["eggnog_mapper"], scheduler="slurm", threads=threads)
    response = client.post(PREFIX+"/bundles",json=data)
    if threads in (32,64,256):
        assert response.is_success
        with zipfile.ZipFile(io.BytesIO(response.content)) as z:
            assert json.loads(z.read("manifest.json"))["threads"] == threads
    else:
        assert response.status_code == 422
    assert client.post(PREFIX+"/bundles",json={**data,"script":"input"}).status_code == 422


def test_conflict_keeps_raw_annotation_and_imports_only_qc(client,tmp_path,monkeypatch):
    bridge = FixtureBridge(tmp_path)
    bridge.conflict = True
    monkeypatch.setattr(transport, "control", bridge)
    req = payload(client,"asm_hifi",True)
    key = client.post(PREFIX+"/jobs",json=req).json()["key"]
    job = wait_for(client,key)
    assert job["status"] == "complete", job
    assert any("withheld" in msg and "冲突" in msg for msg in job["warnings"])
    audit = job["stats"]["liftoff"]
    assert audit["conflict"] == 1 and audit["mapped"] == 0 and audit["annotation_importable"] is False
    archive = client.get(PREFIX+"/file/"+key+"/results.zip")
    with zipfile.ZipFile(io.BytesIO(archive.content)) as z:
        assert b"ID=g1" in z.read("outputs/mapped.gff3")
        assert json.loads(z.read("outputs/liftoff_audit.json")) == audit
        for name in ("gene_audit", "low_support"):
            assert b"g1\tconflict" in z.read("outputs/"+name+".tsv")
    api = PREFIX+"/jobs/"+key+"/import-m1"
    result = client.post(api).json()["result"]
    assert set(result["inputs"]) == set(receipts.M1)
    source = result["options"]["source"]
    assert "Liftoff conflicts 1" in source and "mapped.gff3 withheld" in source
    folder = client.app.state.assembly_pipe.folder(key)
    (folder/"job/outputs/mapped.gff3").write_bytes(b"tampered")
    assert client.post(api).status_code == 422
    for item in req["files"]:
        assert client.delete(PREFIX+"/inputs/"+item).is_success


@pytest.mark.parametrize("defect",["conflict","annotation_importable","missing","ledger","low","counterfeit","type"])
def test_liftoff_conflict_audit_must_match_all_records(tmp_path,defect):
    work = tmp_path / "job"
    state = build_fixture(work, dict(task="asm_qc",liftoff=True,lineage="plant_odb10"),conflict=True)
    audit = state["stats"]["liftoff"]
    out = work/"outputs"
    if defect in ("ledger","low"):
        (out/("gene_audit.tsv" if defect=="ledger" else "low_support.tsv")).write_bytes(b"")
    elif defect=="missing":
        (out/"unmapped_features.txt").write_bytes(b"")
    elif defect=="counterfeit":
        audit.update(conflict=0,mapped=1,annotation_importable=True)
    elif defect=="type":
        audit["annotation_importable"] = 0
    else:
        audit[defect] = 0 if defect=="conflict" else True
    if defect not in ("ledger","low","missing"):
        save(out/"liftoff_audit.json",audit)
    with pytest.raises(ValueError,match="Liftoff"):
        receipts.verify(work,state)
