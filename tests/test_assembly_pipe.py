"""Track A library tests use small synthetic fixtures and never call a compute node."""
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import zipfile

import pytest
from pydantic import ValidationError

from phytoflow.assembly_pipe import asm_analysis, asm_worker, inputs, models, transport
from phytoflow.assembly_pipe.bundles import Bundle, RECIPES, generate
from phytoflow.assembly_pipe.jobs import Uploads
from phytoflow.comparative import admission, formats, tools


def test_liftoff_multiline_version_and_exit_status(monkeypatch, tmp_path):
    binary = tmp_path / "liftoff"
    binary.write_bytes(b"test fixture")
    monkeypatch.setattr(tools.shutil, "which", lambda *a, **kw: str(binary))
    warning = b"run_liftoff.py:45: SyntaxWarning: invalid escape sequence\n  pattern = 'v2.3.4'\n"
    assert not re.search(tools.SPECS["liftoff"][2], warning.decode(), re.I)
    for line, code, ready in [(b"v1.6.3\n", 0, True), (b"Liftoff: v1.6.3\r\n", 0, True),
                              (b"v1.6.3\n", 2, False), (b"version 1.6.3 failed", 0, False)]:
        monkeypatch.setattr(tools.subprocess, "run", lambda argv, **kw:
                            subprocess.CompletedProcess(argv, code, warning + line))
        item = tools.detect("liftoff", {"PATH": ""}, tmp_path, "wsl")
        assert (item["state"] == "ready") == ready
        if ready:
            assert item["version"] == "1.6.3"
            assert item["argv"][1:] == ["-V"]


@pytest.mark.parametrize("version,advertises,blocked", [
    ("5.5.0", False, False), ("5.6.0", False, True), ("5.6.0", True, False),
    ("5.8.3", False, True), ("5.8.3", True, False), ("6.0.0", False, True),
    ("6.1.0", False, True), ("6.1.0", True, False)
])
def test_busco_help_and_opt_out(monkeypatch, tmp_path, version, advertises, blocked):
    (tmp_path / "probe").mkdir()
    tool = {"version": version, "path": "busco"}
    settings = {"bin_dirs": [], "threads": 2}
    flags = b"--miniprot --offline --download_path" + (b" --opt-out-run-stats" if advertises else b"")

    def run(argv, **kwargs):
        assert argv == ["busco", "--help"]
        return subprocess.CompletedProcess(argv, 0, flags)

    monkeypatch.setattr(asm_worker.subprocess, "run", run)
    if blocked:
        with pytest.raises(ValueError, match="telemetry"):
            asm_worker._busco_options(tmp_path, settings, tool)
    else:
        asm_worker._busco_options(tmp_path, settings, tool)
        assert tool["opt_out"] is advertises


@pytest.mark.parametrize("raw", [
    b"@id\nACG\n+\nAA\n", b"@id\nAX\n+\n!!\n", b"@id\nACGT\n+\n",
    b"@id\nAG\n+x\nAB\n", b"@id\nAG\n+\n!\x7f\n", b"@id\nAG\n+\n! \n", b""
])
def test_fastq_rejects_broken_records(raw):
    with pytest.raises(ValueError):
        inputs.check_reads(io.BytesIO(raw))


def test_preview_and_full_stream_checks(tmp_path, monkeypatch):
    valid = b"@r1 info\r\nACGN\r\n+r1\r\n@+12\r\n@r2\nAC\n+\n!!\n"
    assert formats.check("asm_hifi_fastq", valid.decode())["records"] == 2
    path = tmp_path / "reads.fq.gz"
    path.write_bytes(gzip.compress(valid))
    assert inputs.inspect_file(path, "reads", path.name)[0] == dict(records=2, bases=6)
    with pytest.raises(ValueError):
        inputs.inspect_file(path, "reads", "reads.fq")
    path.write_bytes(path.read_bytes()[:-3])
    with pytest.raises(ValueError, match="gzip"):
        inputs.inspect_file(path, "reads", path.name)
    with pytest.raises(ValueError, match="limit"):
        inputs.check_reads(io.BytesIO(valid), limit=11)
    monkeypatch.setattr(inputs, "MAX_LINE", 5)
    seq = tmp_path / "chr.fa"
    seq.write_bytes(b">a\nACGTACGTACGTACG\n>b\nCC\n")
    assert inputs.inspect_file(seq, "assembly", seq.name)[1] == {"a":15, "b":2}
    seq.write_bytes(b">a\nACGTA>b\nTT\n")
    with pytest.raises(ValueError):
        inputs.inspect_file(seq, "assembly", seq.name)


def test_file_manifest_and_roles():
    header = "\t".join(inputs.MANIFEST) + "\n"
    row = lambda role, tag: f"{role}\t{tag*32}\t42\t{tag*64}\n"
    assembly = row("assembly", "a")
    reads = row("reads", "d")
    pair = row("reference", "b") + row("annotation", "c")
    for valid in (assembly, reads + row("reads", "e"), assembly + pair, reads + pair):
        assert formats.check("asm_files", header + valid)["records"] == valid.count("\n")
    for invalid in ("", assembly + reads, assembly + assembly, reads + reads,
                    reads + row("reference","f"), row("annotation","b"), assembly.replace("42", "0"),
                    assembly.replace("a" * 32, "../data"), assembly.replace("assembly", "tool")):
        with pytest.raises(ValueError):
            formats.check("asm_files", header + invalid)


def stage(up, role, name, raw):
    with up.upload(role, name, len(raw)) as (write, finish):
        write(raw[:2])
        write(raw[2:])
        item = finish()
    assert item["sha256"] == hashlib.sha256(raw).hexdigest()
    return item["file_id"]


def request(files, **kwargs):
    return models.Submission(**dict(dict(files=files, backend="wsl", task="asm_qc", lineage="plant_odb10"),
                                    **kwargs))


def test_session_capabilities_coordinates_and_plan(tmp_path):
    up = Uploads(tmp_path)
    ref = b">chr1\nACGT\n"
    for name in ("../a.fa", "a.fa/f.fa", "C:\\data.fa", "a.fa\n", "a.exe"):
        with pytest.raises(ValueError):
            stage(up, "assembly", name, ref)
    with pytest.raises(ValueError, match="Incomplete"):
        with up.upload("assembly", "target.fa", 100) as (write, finish):
            write(ref)
            finish()
    assert not up.items and not list(Path(up.temp.name).iterdir())
    aid = stage(up, "assembly", "target.fa", ref)
    rid = stage(up, "reference", "ref.fa", ref)
    annotation = b"chr1\texample\tgene\t1\t4\t.\t+\t.\tID=g1\n"
    gid = stage(up, "annotation", "ref.gff3", annotation)
    out = stage(up, "annotation", "wrong.gff3", annotation.replace(b"\t4\t", b"\t5\t"))
    with pytest.raises(ValueError, match="outside"):
        with up.acquire(request([aid, rid, out], liftoff=True)):
            pass
    with pytest.raises(ValueError, match="Liftoff"):
        with up.acquire(request([aid, rid, gid])):
            pass
    with up.acquire(request([aid, rid, gid], liftoff=True)) as (params, files, blockers):
        assert not blockers and params["resources"]["assembly_bp"] == 4
        assert not any(key in json.dumps(params) for key in [aid, rid, gid])
        assert set(files) == {"assembly.fa", "reference.fa", "annotation.gff3"}
        assert asm_worker.required(params) == ["quast", "busco", "liftoff", "minimap2"]
        with pytest.raises(ValueError, match="in use"):
            up.discard(aid)
    up.discard(aid)
    with pytest.raises(ValueError, match="expired"):
        with up.acquire(request([aid])):
            pass


@pytest.mark.parametrize("options", [
    {"task":"asm_hifi"}, {"threads":9}, {"threads":True}, {"seed":0}, {"backend":"ssh"},
    {"profile_id":"local"}, {"bin_dirs":["bin"]}, {"bin_dirs":["/wrong/../bin"]},
    {"bin_dirs":["/opt/x;id/bin"]}, {"lineage":"../../plant_odb10"}, {"min_coverage":1.3},
    {"shell_argv":"tool"}, {"purge_level":4}, {"ploidy":0}, {"min_identity":float("nan")}
])
def test_rejected_requests(options):
    with pytest.raises(ValidationError):
        request(["a"*32], **options)


def test_reads_limits_and_no_launch_on_restricted_jobs(tmp_path):
    up = Uploads(tmp_path)
    rid = stage(up, "reads", "plant.fastq", b"@id\nACGT\n+\n@@@@\n")
    for bp, ploidy, purge, ok in [(2,2,3,True), (2,1,0,True), (2,1,2,False),
                                   (2,4,0,False), (500000001,2,1,False)]:
        req = request([rid], task="asm_hifi", expected_bp=bp, ploidy=ploidy, purge_level=purge)
        with up.acquire(req) as (params, files, blockers):
            assert (not blockers) is ok
            assert params["resources"]["input_coverage"] == 4 / bp
            assert params["resources"]["memory_bytes"] > 2*inputs.GIB
            assert asm_worker.required(params) == ["hifiasm", "quast", "busco"]


def test_gfa_graph_stats_and_quast_recount(tmp_path):
    graph = tmp_path / "primary.gfa"
    fasta = tmp_path / "assembly.fa"
    graph.write_bytes(b"H\tVN:Z:1.0\nS\ta\tACTG\tLN:i:4\nS\tb\tACG\nL\ta\t+\tb\t-\t1M\n")
    stats = asm_analysis.convert_gfa(graph, fasta)
    assert (stats["contigs"], stats["links"], stats["length"], stats["n50"]) == (2,1,7,4)
    assert stats["fasta_sha256"] == tools.hash_file(fasta)
    report = tmp_path / "report.tsv"
    valid = b"Assembly\tassembly\n# contigs\t2\nLargest contig\t4\nTotal length\t7\nN50\t4\n"
    report.write_bytes(valid)
    assert asm_analysis.quast_report(report, stats)["Total length"] == 7
    report.write_bytes(valid.replace(b"N50\t4", b"N50\t3"))
    with pytest.raises(ValueError, match="mismatch"):
        asm_analysis.quast_report(report, stats)
    for i, row in enumerate((b"S\ta\t*\n", b"S\ta\tCCC\tLN:i:5\n", b"S\ta\tA\nS\ta\tC\n", b"L\ta\t+\n")):
        graph.write_bytes(row)
        with pytest.raises(ValueError):
            asm_analysis.convert_gfa(graph, tmp_path / f"bad{i}.fa")


def test_transfer_keeps_low_unmapped_unreported_and_phase(tmp_path):
    ref, mapped, missing = [tmp_path/name for name in ("ref.gff3", "mapped.gff3", "unmapped.txt")]
    row = "chr\tx\tgene\t1\t10\t.\t+\t.\tID="
    cds = "chr\tx\tCDS\t3\t8\t.\t+\t2\tParent=a\n"
    ref.write_text("".join(row+g+"\n" for g in "abcd")+cds)
    mapped.write_text(row + "a;coverage=0.7;sequence_ID=1\n" +
                      row.replace("\t10\t","\t9\t") + "b;coverage=1;sequence_ID=0.2\n" +
                      cds.replace("\t2\t","\t.\t"))
    missing.write_text("c\n")
    before = tools.hash_file(mapped)
    audit = asm_analysis.transfer_audit(ref, mapped, missing, tmp_path, .5, .5, same_assembly=True)
    assert [audit[k] for k in ("mapped", "review", "unmapped", "unreported")] == [1]*4
    assert audit["reference_missing_phase"] == 0 and audit["target_missing_phase"] == 1
    assert audit["boundary_changes"] == 1 and len(audit["warnings"]) == 2
    assert tools.hash_file(mapped) == before
    assert "b\treview" in (tmp_path/"low_support.tsv").read_text()
    assert "d\tunreported" in (tmp_path/"gene_audit.tsv").read_text()


def test_server_guard_and_command_scope(monkeypatch):
    monkeypatch.setattr(admission.os, "cpu_count", lambda: 10)
    monkeypatch.setattr(admission.os, "getloadavg", lambda: (5,0,0), raising=False)
    assert admission.capacity_guard(.6, 8)["ceiling"] == 6
    for ratio, threads in [(.5,8), (.9,9), (.9,False), (float("nan"),1), (3,1)]:
        with pytest.raises(ValueError):
            admission.capacity_guard(ratio, threads)
    profile = type("Profile", (), dict(remote_work_root="/srv/example/jobs"))()
    monkeypatch.setattr(transport.remote, "validate", lambda p,_: p)
    monkeypatch.setattr(transport, "_ssh_base_cmd", lambda p, **kw: ["ssh", "example.local"])
    argv = transport.command("ssh", profile, "poll", "asm_"+"1"*32)
    assert argv[-1].startswith("nice -n 10 python3 -I -B -c ")
    assert "/srv/example/jobs poll" in argv[-1] and "/tmp/" not in argv[-1]
    with pytest.raises(ValueError):
        transport.command("ssh", profile, "poll", "../etc")


@pytest.mark.parametrize("scheduler", ["bash","slurm"])
def test_scripts_are_reproducible_and_never_submitted(scheduler, monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail("generation must not spawn a child")

    monkeypatch.setattr(subprocess, "Popen", forbidden)
    req = Bundle(steps=list(RECIPES), scheduler=scheduler, threads=6, memory_gib=48)
    data = generate(req)
    assert data == generate(req)
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        assert z.testzip() is None and not any(name.startswith("inputs/") for name in z.namelist())
        manifest = json.loads(z.read("manifest.json"))
        assert manifest["submitted"] is False and manifest["status"] == "generated_only"
        assert manifest["steps"] == list(RECIPES)
        for name, digest in manifest["sha256"].items():
            assert hashlib.sha256(z.read(name)).hexdigest() == digest
        for row in z.read("SHA256SUMS").decode().splitlines():
            digest, name = row.split("  ")
            assert hashlib.sha256(z.read(name)).hexdigest() == digest
        run = z.read("run.sh")
        assert (b"#SBATCH --cpus-per-task=6" in run) == (scheduler == "slurm")
        assert b"mode=verify" in z.read("verify.sh") and b"outputs.sha256" in run
        assert b"sbatch " not in run and b"curl " not in run
    with pytest.raises(ValidationError):
        Bundle(steps=["yahs","yahs"])
    with pytest.raises(ValidationError):
        Bundle(steps=["edta; echo x"])
