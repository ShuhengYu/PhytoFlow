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


@pytest.mark.parametrize("threads", [1, 8, 32, 64, 256, 0, 257, -1, "32", False, 2.0])
def test_offline_threads_separate_from_shared_server(threads):
    if type(threads) is not int or not 1 <= threads <= 256:
        with pytest.raises(ValidationError):
            Bundle(steps=["yahs"], threads=threads)
        return
    assert Bundle(steps=["yahs"]).threads == 8
    req = Bundle(steps=["eggnog_mapper"], scheduler="slurm", threads=threads)
    with zipfile.ZipFile(io.BytesIO(generate(req))) as z:
        man = json.loads(z.read("manifest.json"))
        assert man["overrides"]["PF_INPUT_HASH_MODE"]["default"] == "full"
        assert man["overrides"]["PF_ALLOW_INPUT_SYMLINKS"]["default"] == "0"
        assert man["overrides"]["PF_EGGNOG_DATA_DIR"]["files"] == RECIPES["eggnog_mapper"]["inputs"][1:]
        for script in ("run.sh", "verify.sh"):
            body = z.read(script).decode()
            assert 'sha256sum --strict --check SHA256SUMS' in body
            assert '--data_dir "$db_dir"' in body
            assert "10#$threads -le 256" in body
        assert f"#SBATCH --cpus-per-task={threads}" in z.read("run.sh").decode()
    if threads > 8:
        with pytest.raises(ValidationError):
            request(["a"*32], threads=threads)


def test_all_copies_of_duplicate_gene_are_quarantined(tmp_path):
    from phytoflow.assembly_pipe import receipts
    source, mapped, missing = [tmp_path / n for n in ("source","mapped.gff3","unmapped_features.txt")]
    row = "chr\tx\tgene\t1\t10\t.\t+\t.\tID={};coverage=1;sequence_ID=1\n"
    source.write_text(row.format("a")+row.format("b"))
    mapped.write_text(row.format("a")*2+row.format("b"))
    missing.write_text("foreign\n")
    before = tools.hash_file(mapped)
    audit = asm_analysis.transfer_audit(source,mapped,missing,tmp_path,.5,.5)
    assert audit["mapped"] == 1 and audit["conflict"] == 2 and audit["reported_genes"] == 2
    assert audit["target_gene_rows"] == 3 and audit["annotation_importable"] is False
    assert "annotation" not in receipts.roles(dict(liftoff=audit))
    assert (tmp_path/"low_support.tsv").read_text().count("a\tconflict") == 2
    assert "a\tmapped" not in (tmp_path/"gene_audit.tsv").read_text()
    assert tools.hash_file(mapped) == before
    tools.save(tmp_path/"liftoff_audit.json",audit)
    receipts._verify_transfer(tmp_path,audit)


@pytest.mark.parametrize("size", [10_000_000, 135_000_000, 500_000_000])
def test_small_genome_hifi_command_and_primary_graph(tmp_path, size):
    from types import SimpleNamespace

    def run(tool, args, *, cwd, timeout):
        assert tool == "hifiasm" and args[args.index("-t")+1] == 3
        assert args[args.index("-f")+1] == "0" and "--primary" in args
        assert args[-1] == "reads_00.fq"
        (cwd/"primary.p_ctg.gfa").write_bytes(b"S\tctg1\tACGT\n")

    scratch = tmp_path/"scratch"
    scratch.mkdir()
    rec = SimpleNamespace(run=run, out=tmp_path, threads=3, stats={}, notify=lambda stage:None,
                          settings=dict(task="asm_hifi", expected_bp=size, ploidy=2, purge_level=3))
    target = asm_analysis._stage_assembly(rec,scratch,{"reads":["reads_00.fq"]})
    assert target.read_bytes().splitlines() == [b">ctg1", b"ACGT"]
    assert rec.stats["assembly"]["length"] == 4


def test_empty_annotation_withheld_with_no_conflict(tmp_path):
    from phytoflow.assembly_pipe import receipts
    source, mapped, missing = [tmp_path / n for n in ("source","mapped.gff3","unmapped_features.txt")]
    source.write_text("chr\tx\tgene\t1\t10\t.\t+\t.\tID=a\n")
    mapped.write_text("##gff-version 3\n")
    missing.write_text("a\n")
    audit = asm_analysis.transfer_audit(source,mapped,missing,tmp_path,.5,.5)
    assert audit["conflict"] == audit["reported_genes"] == 0 and audit["annotation_importable"] is False
    assert set(receipts.roles(dict(liftoff=audit))) == set(receipts.M1)
    tools.save(tmp_path/"liftoff_audit.json",audit)
    receipts._verify_transfer(tmp_path,audit)


def _fake_node(monkeypatch, tmp_path, pin=None, priority=10):
    from types import SimpleNamespace
    visible = {1,3,5,7,9,11}
    order = []
    def apply(pid, cpus):
        order.append("apply")
        visible.clear()
        visible.update(cpus)
    fake = SimpleNamespace(sched_getaffinity=lambda pid:visible.copy(),sched_setaffinity=apply,
                           environ={} if pin is None else {"PF_PIN_CPUS":pin}, chdir=lambda _:None,
                           getpriority=lambda *a:priority, PRIO_PROCESS=0, umask=lambda _:None)
    monkeypatch.setattr(asm_worker,"os",fake)
    monkeypatch.setattr(asm_worker.tempfile,"tempdir",str(tmp_path))
    def inventory(folder,settings,required):
        order.append("inventory")
        cap = dict(writable=True,disk=10**12,cpus=len(visible),available=10**12)
        return dict(tools={k:dict(state="ready") for k in required},capacity=cap)
    monkeypatch.setattr(asm_worker,"inventory",inventory)
    lineage = tmp_path/"plant_odb10"
    lineage.mkdir()
    (lineage/"dataset.cfg").write_text("name=plant_odb10")
    monkeypatch.setattr(asm_worker,"_lineage",lambda *a:lineage)
    monkeypatch.setattr(asm_worker,"_busco_options",lambda *a:None)
    work = tmp_path/"job"
    (work/"inputs").mkdir(parents=True)
    cfg = dict(backend="native",bin_dirs=[],threads=2,inputs={},seed=1,task="asm_qc",liftoff=False,
               resources={"memory_bytes":10**6,"disk_bytes":10**6})
    tools.save(work/"settings.json",cfg)
    return fake, visible, order


@pytest.mark.parametrize("pin",[None,"3,9", "9,9,3"])
def test_preflight_before_compute_affinity(monkeypatch,tmp_path,pin):
    node,visible,order = _fake_node(monkeypatch,tmp_path,pin)
    report = asm_worker.probe(tmp_path)
    assert report["ready"] and report["capacity"]["cpus"] == 6
    assert not report["cpu_affinity"]["applied"] and order == ["inventory"]
    assert node.environ["OMP_NUM_THREADS"] == "2" and node.environ["OPENBLAS_NUM_THREADS"] == "1"
    if pin is not None:
        node.environ["PF_PIN_CPUS"] = pin
    def compute(rec,*args):
        order.append("compute")
        for k in asm_worker.required(rec.settings):
            rec.commands.append({"tool":k,"exit":0})
    monkeypatch.setattr(asm_worker.asm_analysis,"run",compute)
    asm_worker.run(tmp_path)
    receipt = json.loads((tmp_path/"job/run.json").read_bytes())
    assert receipt["status"] == "complete", receipt
    checked = json.loads((tmp_path/"job/preflight.json").read_bytes())
    assert checked["capacity"]["cpus"] == 6
    assert checked["cpu_affinity"]["applied"] is (pin is not None)
    assert order == ["inventory","inventory"] + (["apply"] if pin is not None else []) + ["compute"]
    assert visible == ({3,9} if pin is not None else {1,3,5,7,9,11})


@pytest.mark.parametrize("pin",["","0,1","3,3","7","1, 3","01,3","-1,3","3,9,","1;id","1,9999999"])
def test_bad_explicit_pin_blocks_without_affinity_change(tmp_path,monkeypatch,pin):
    _,visible,order = _fake_node(monkeypatch,tmp_path,pin)
    report = asm_worker.probe(tmp_path)
    assert not report["ready"] and "PF_PIN_CPUS" in report["blockers"][0]
    assert order == ["inventory"] and len(visible)==6


def test_nice_and_active_thread_limit_are_unconditional(tmp_path,monkeypatch):
    _fake_node(monkeypatch,tmp_path,priority=9)
    with pytest.raises(ValueError,match="nice"):
        asm_worker._environment(tmp_path,dict(backend="ssh",threads=1))
    for n in [0,9,True]:
        with pytest.raises(ValueError,match="threads"):
            asm_worker._environment(tmp_path,dict(backend="ssh",threads=n))
