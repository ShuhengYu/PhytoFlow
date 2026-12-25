"""Exercise the assembly wire format independently of SSH and of wall-clock resources."""
from contextlib import nullcontext
import hashlib
import io
import json
import threading
from types import SimpleNamespace
import zipfile

import pytest

from phytoflow.assembly_pipe import inputs, jobs, models, node, transport

READ = b"@r1\nACG\n+\nABC\n"
NAME = "reads_00.fq"


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def envelope(name=NAME, size=len(READ), change=None, code=b"pass\n", extra=None):
    meta = dict(role="reads", bytes=size, sha256=sha(READ))
    settings = dict(workers={k: sha(b"pass\n") for k in node.CODE}, inputs={name: meta},
                    input_streams={name: size})
    if change:
        change(settings)
    out = io.BytesIO()
    with zipfile.ZipFile(out, "w") as z:
        for key in node.CODE:
            z.writestr("code/" + key, code)
        z.writestr("job/settings.json", json.dumps(settings))
        if extra:
            z.writestr(extra, b"unsupported")
    return out.getvalue()


@pytest.mark.parametrize("name", ["../reads_00.fq", "/assembly.fa", "reference.fq", "annotation.gff",
                                  "reads_1.fq", "reads_00.fq/evil", "reads_99.fq.gz\n", "reads_００.fq"])
def test_input_name_allowlist(tmp_path, name):
    kit = envelope(name)
    with pytest.raises(ValueError, match="name"):
        node.receive(tmp_path, "launch", len(kit), sha(kit), src=io.BytesIO(kit + READ))
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("defect", ["short", "extra", "digest", "missing", "declared", "role", "float",
                                    "truncated-kit", "bad-kit", "worker", "embedded", "oversize", "disk"])
def test_no_partial_jobs(tmp_path, monkeypatch, defect):
    def corrupt(cfg):
        if defect == "missing":
            del cfg["input_streams"]
        if defect == "declared":
            cfg["input_streams"][NAME] += 1
        if defect == "float":
            cfg["input_streams"][NAME] = float(len(READ))
        if defect == "role":
            cfg["inputs"][NAME]["role"] = "reference"

    size = 16 * inputs.GIB + 1 if defect == "oversize" else len(READ)
    if defect == "disk":
        size = 4 * inputs.GIB
        monkeypatch.setattr(node.shutil, "disk_usage", lambda _: SimpleNamespace(free=2*size+64*inputs.MIB))
    kit = envelope(size=size, change=corrupt, code=b"other\n" if defect=="worker" else b"pass\n",
                   extra="job/inputs/"+NAME if defect == "embedded" else None)
    payload = dict(short=READ[:-1], extra=READ+b"\0", digest=READ[:-1]+b"X").get(defect, READ)
    raw = kit[:-1] if defect == "truncated-kit" else kit + payload
    with pytest.raises(ValueError):
        node.receive(tmp_path, "launch", len(kit), sha(kit) if defect != "bad-kit" else "0"*64,
                     src=io.BytesIO(raw))
    assert not list(tmp_path.iterdir())


def test_stream_manifest_boundaries_and_per_session_cap(tmp_path, monkeypatch):
    n = inputs.MAX_TRANSFER
    row = f"role\tfile_id\tbytes\tsha256\nreads\t{'a'*32}\t{n}\t{'b'*64}\n"
    assert inputs.check_manifest(row)[0] == 1
    with pytest.raises(ValueError):
        inputs.check_manifest(row.replace(str(n), str(n+1)))
    cfg = dict(inputs={NAME:dict(role="reads", bytes=n, sha256="b"*64)}, input_streams={NAME:n})
    assert node._stream_plan(cfg, "launch") == [(NAME,n)]
    cfg["inputs"]["reads_01.fa.gz"] = dict(role="reads", bytes=1, sha256="a"*64)
    cfg["input_streams"]["reads_01.fa.gz"] = 1
    with pytest.raises(ValueError, match="16 GiB"):
        node._stream_plan(cfg, "launch")
    staged = [models.Staged(k*32,"reads",tmp_path,".fq",amount,k*64,dict(bases=3),{})
              for k,amount in (("a",n),("b",1))]
    req = models.Submission(files=[s.key for s in staged], task="asm_hifi", expected_bp=10,
                            lineage="plant_odb10", backend="wsl")
    assert "16 GiB" in models.plan(req, staged)[2][0]
    uploads = jobs.Uploads(tmp_path)
    uploads.items["a"*32] = staged[0]
    monkeypatch.setattr(jobs.shutil,"disk_usage",lambda _:SimpleNamespace(free=100*inputs.GIB))
    with uploads.upload("reads", "short.fq", 8*inputs.GIB):
        pass
    for size in (8*inputs.GIB+1, n+1):
        with pytest.raises(ValueError, match="24 GiB"):
            with uploads.upload("reads","long.fq",size):
                pass


def test_copy_more_than_gib_with_bounded_buffers():
    block = b"N" * node.BLOCK
    expected = hashlib.sha256()
    for _ in range(1025):
        expected.update(block)

    class Stream:
        sent = 0

        def read(self, n):
            assert n == node.BLOCK
            return block

        def open(self, mode):
            assert mode == "xb"
            return nullcontext(self)

        def write(self, data):
            self.sent += len(data)

    target = Stream()
    node._copy_exact(target, target, 1025 * node.BLOCK, expected.hexdigest(), "input")
    assert target.sent == inputs.GIB + inputs.MIB


def test_sender_stops_mid_file_and_rejects_changed_bytes(tmp_path):
    kit, data = tmp_path/"kit.zip", tmp_path/"reads.fq"
    kit.write_bytes(b"kit")
    raw = b"N" * (2*node.BLOCK+1)
    data.write_bytes(raw)
    staged = {NAME: SimpleNamespace(path=data, size=len(raw), digest=sha(raw))}
    pipe = io.BytesIO()
    with pytest.raises(ValueError, match="Cancelled"):
        transport._write_streams(pipe, kit, staged, lambda: pipe.tell() > node.BLOCK)
    assert pipe.tell() == len(b"kit") + node.BLOCK
    data.write_bytes(raw[:-1]+b"X")
    with pytest.raises(ValueError, match="changed"):
        transport._write_streams(io.BytesIO(), kit, staged, lambda: False)


def test_launch_in_canonical_order_and_probe_without_payload(tmp_path):
    rows = {"reference.fa.gz": b"ref", NAME: READ, "annotation.gff3": b"anno"}
    files = {}
    for name, data in rows.items():
        path = tmp_path/name
        path.write_bytes(data)
        files[name] = SimpleNamespace(path=path, size=len(data), digest=sha(data))

    def config(obj):
        obj["inputs"] = {
            name: dict(role=name.split(".")[0].split("_")[0], bytes=len(data), sha256=sha(data))
            for name, data in rows.items()
        }
        obj["input_streams"] = {name: len(data) for name, data in rows.items()}

    kit = envelope(change=config)
    path = tmp_path/"request.zip"
    path.write_bytes(kit)
    sent = io.BytesIO()
    transport._write_streams(sent, path, files, lambda: False)
    assert sent.getvalue() == kit + b"anno" + READ + b"ref"
    with pytest.raises(ValueError, match="streams"):
        node.receive(tmp_path, "probe", len(kit), sha(kit), src=io.BytesIO(kit))
    sent.seek(0)
    node.receive(tmp_path, "launch", len(kit), sha(kit), src=sent)
    assert {p.name:p.read_bytes() for p in (tmp_path/"job/inputs").iterdir()} == rows


@pytest.mark.parametrize("defect", ["duplicate", "symlink"])
def test_reject_ambiguous_settings_and_link_entries(tmp_path, defect):
    raw = io.BytesIO()
    with zipfile.ZipFile(io.BytesIO(envelope())) as original, zipfile.ZipFile(raw, "w") as rebuilt:
        for member in original.infolist():
            body = original.read(member)
            if member.filename == "job/settings.json":
                if defect == "duplicate":
                    body = b'{"inputs":{},' + body[1:]
                else:
                    member.external_attr = 0o120777 << 16
            rebuilt.writestr(member, body)
    kit = raw.getvalue()
    with pytest.raises(ValueError, match="Duplicate|Invalid job entry"):
        node.receive(tmp_path, "launch", len(kit), sha(kit), src=io.BytesIO(kit + READ))
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("cancel", [True, False])
def test_blocked_writer_shutdown_on_cancel_or_timeout(tmp_path, monkeypatch, cancel):
    """A stalled peer cannot prevent cancellation. Use a clock with no real sleep."""
    blocked, released = threading.Event(), threading.Event()
    envelope_path = tmp_path/"kit"
    envelope_path.write_bytes(b"kit")

    class Pipe(io.BytesIO):
        def write(self, data):
            blocked.set()
            assert released.wait(10)
            raise BrokenPipeError()

    class Peer:
        stdin = Pipe()
        returncode = None

        def poll(self):
            return self.returncode

        def wait(self, timeout=None):
            if timeout is not None:
                raise transport.subprocess.TimeoutExpired("peer", timeout)
            return self.returncode

        def kill(self):
            self.returncode = -1
            released.set()

    peer = Peer()
    clock = iter([1, 2, 9] if cancel else [1, 4*3600+2])

    def now():
        value = next(clock)
        if value > 1:
            assert blocked.wait(5)
        return value

    monkeypatch.setattr(transport, "time", SimpleNamespace(monotonic=now))
    monkeypatch.setattr(transport.subprocess, "Popen", lambda *a, **k:peer)
    with (tmp_path/"reply").open("wb") as reply, pytest.raises(
            ValueError if cancel else transport.ConnectionLost, match="Cancelled" if cancel else "timed out"):
        transport._run(["peer"],tmp_path,"launch",envelope_path,reply,stopped=lambda:cancel and blocked.is_set())
    assert released.is_set() and peer.stdin.closed
