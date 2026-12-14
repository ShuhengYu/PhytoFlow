"""Local-only tool contracts, job import, project recovery and session isolation."""

from __future__ import annotations

import hashlib
import io
import json
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from phytoflow.api.app import create_app
from phytoflow.evolution import jobs, report, worker
from phytoflow.evolution.models import Project, View
from phytoflow.evolution.study import Source, Study

TREE = "((((A:1,B:1):1,C:2):1,O1:3):1,O2:4);"
MATRIX = "Desc\tFamily ID\tA\tB\tC\tO2\tO1\nx\tF1\t7\t2\t1\t3\t0\ny\tF2\t0\t0\t0\t1\t2\n"


def hash_of(blob):
    return hashlib.sha256(blob).hexdigest()


def bundle(files):
    out = io.BytesIO()
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
        for k, v in files.items():
            z.writestr(k, v)
    return out.getvalue()


def unzip(blob):
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        return {k: z.read(k) for k in z.namelist()}


def dating_job():
    data = {"chain1_FigTree.tre": TREE.encode(), "chain2_FigTree.tre": TREE.replace("1,B:1", "1.0,B:1.0").encode()}
    log = dict(
        schema="phytoflow.analysis/1",
        engine="dates",
        parameters={},
        stats={"taxa": 5, "rhat_flagged": 1},
        notes=["Check split R-hat."],
        outputs={k: hash_of(v) for k, v in data.items()},
    )
    return {"result.json": json.dumps(log), **{"outputs/" + k: v for k, v in data.items()}}


@pytest.fixture
def client(tmp_path):
    app = create_app(tmp_path, api_token="evolution-test")
    with TestClient(app, headers={"X-PhytoFlow-Token": "evolution-test"}) as c:
        yield c
    app.state.chart_manager.close()


@pytest.mark.parametrize(
    "engine,bad",
    [
        ("wgdi", {"method": "mean"}),
        ("wgdi", {"threads": 1.5}),
        ("wgdi", {"score": True}),
        ("wgdi", {"self": 1}),
        ("cafe", {"threads": 33}),
        ("dates", {"model": "4"}),
        ("dates", {"burnin": 1}),
        ("dates", {"thin": -3}),
        ("cafe", {"option": "other"}),
        ("unknown", {}),
    ],
)
def test_fixed_tool_arguments(engine, bad):
    with pytest.raises(ValueError):
        worker.options({"engine": engine, "parameters": bad})


def test_wgdi_required_inputs():
    name, opts = worker.options({"engine": "wgdi"})
    assert worker.requirements(name, opts, ["a.gff", "b.gff", "hits.tsv"]) == ["wgdi"]
    assert worker.requirements(name, opts, ["a.gff", "b.gff", "all.pep", "all.cds"]) == [
        "wgdi",
        "makeblastdb",
        "blastp",
        "mafft",
        "pal2nal.pl",
        "yn00",
    ]
    for bad in [
        ["a.gff", "all.pep"],
        ["a.gff", "b.gff", "other"],
        ["a.gff", "b.gff", "all.cds", "hits.tsv"],
        ["a.gff", "b.gff", "all.pep", "all.cds", "pairs.ks"],
    ]:
        with pytest.raises(ValueError):
            worker.requirements(name, opts, bad)
    opts["self"] = True
    assert worker.requirements(name, opts, ["a.gff", "hits.tsv"]) == ["wgdi"]
    with pytest.raises(ValueError):
        worker.requirements(name, opts, ["a.gff", "b.gff", "hits.tsv"])


def test_ingroup_fitting_is_explicit_and_matches_input_matrix():
    payload = {"time.nwk": TREE, "families.tsv": MATRIX}
    req = jobs.Task(engine="cafe", inputs={k: k for k in payload}, scale=100)

    def fetch(k):
        return Source(k, payload[k].encode())

    settings, original = jobs.prepare(req, fetch)
    assert "O1:300" in original["time.nwk"].decode()
    assert original["families.tsv"] == MATRIX.encode()
    assert settings["selection"]["excluded"] == []
    req.outgroups = ["O1", "O2"]
    settings, inputs = jobs.prepare(req, fetch)
    assert inputs["time.nwk"] == b"((A:100,B:100):100,C:200);\n"
    assert inputs["families.tsv"] == b"Desc\tFamily ID\tA\tB\tC\nx\tF1\t7\t2\t1\n"
    assert settings["selection"]["zero_rows_removed"] == 1
    assert settings["selection"]["input_hashes"]["time.nwk"] == hash_of(TREE.encode())
    assert jobs.ingroup_counts(inputs["families.tsv"], inputs["time.nwk"], req.outgroups)[1] == 0
    with pytest.raises(ValueError, match="monophyletic"):
        jobs.prepare(req.model_copy(update={"outgroups": ["A"]}), fetch)
    with pytest.raises(ValueError, match="columns"):
        jobs.ingroup_counts(MATRIX.replace("\tB\t", "\tD\t").encode(), inputs["time.nwk"], req.outgroups)
    with pytest.raises(ValueError, match="Confirm Ma"):
        jobs.plain_tree(TREE.encode(), None)
    with pytest.raises(ValueError):
        jobs.plain_tree(b"(A:1,B:1,C:1);", 1)
    with pytest.raises(ValueError):
        jobs.prepare(jobs.Task(engine="dates", template=True, outgroups=["A"]), fetch)


def test_gff_ranks_and_lengths(tmp_path):
    f = tmp_path / "a.gff"
    raw = "A1\tg1\t10\t12\t+\t1\nA1\tg2\t14\t20\t-\t2\n"
    f.write_text(raw, encoding="utf8")
    assert worker.validate_gff(tmp_path, "a") == ({"g1": "A1", "g2": "A1"}, True)
    assert worker.validate_gff(tmp_path, "a")[1] is False
    assert (tmp_path / "a.lens").read_text() == "A1\t20\t2\n"
    (tmp_path / "a.lens").write_text("A1\t11\t1")
    with pytest.raises(ValueError):
        worker.validate_gff(tmp_path, "a")
    for x in (raw.replace("g2", "g1"), raw.replace("\t2\n", "\t1\n"), raw.replace("g1", "1")):
        f.write_text(x, encoding="utf8")
        with pytest.raises(ValueError, match="a.gff L"):
            worker.validate_gff(tmp_path, "a")


GFF = b"""##gff-version 3
A\t.\tgene\t2\t115\t.\t-\t.\tID=g1
A\t.\tmRNA\t3\t110\t.\t-\t.\tParent=g1;ID=t2
A\t.\tCDS\t4\t10\t.\t-\t0\tParent=t1,t2,t3
A\t.\tCDS\t23\t51\t.\t-\t2\tParent=t1,t3
A\t.\tCDS\t88\t101\t.\t-\t2\tParent=t2
A\t.\tmRNA\t4\t55\t.\t-\t.\tID=t1;Parent=g1
A\t.\tmRNA\t4\t55\t.\t-\t.\tID=t3;Parent=g1
A\t.\ttranscript\t3\t88\t.\t-\t.\tID=t4;Parent=g1
##FASTA
>A
NNN
"""


def test_ncbi_protein_annotation_and_assembly_filter(tmp_path):
    src = tmp_path / "input"
    src.write_bytes(
        GFF.replace(b"t1,t2,t3", b"t1,t2,t3;protein_id=XP_1.1")
        .replace(b"t1,t3\n", b"t1,t3;protein_id=XP_1.1\n")
        .replace(b"Parent=t2\n", b"Parent=t2;protein_id=XP_1.1\n")
        .replace(b"##FASTA", b"pt\t.\tCDS\t3\t19\t.\t+\t.\tParent=unknown\n##FASTA")
    )
    (tmp_path / "a.seqids").write_text(
        "# Sequence-Name\tSequence-Role\tAssigned-Molecule\n"
        "chr2\tassembled-molecule\tA02\tChromosome\tGB\t=\tA\tPrimary Assembly\t8998\tna\n"
        "pt\tassembled-molecule\tPltd\tChloroplast\tGBp\t=\tpt\tnon-nuclear\t323\tna\n"
    )
    worker.convert_annotation(src, tmp_path, "a", "gff3-protein")
    assert worker.validate_gff(tmp_path, "a") == ({"XP_1.1": "A02"}, False)
    assert (tmp_path / "a.lens").read_bytes() == b"A02\t8998\t1\n"
    (tmp_path / "b.seqids").write_text("A\tA02\t20\n")
    worker.convert_annotation(src, tmp_path, "b", "gff3-protein")
    with pytest.raises(ValueError, match="exceeds"):
        worker.validate_gff(tmp_path, "b")
    src.write_bytes(b">lcl|abc_x [gene=g] [protein_id=XP_1.1]\nATGTTT\n")
    assert list(worker.fasta(src, protein_id=True)) == [("XP_1.1", "ATGTTT")]


def test_convert_and_check_annotation(tmp_path):
    import gzip

    src = tmp_path / "input"
    src.write_bytes(gzip.compress(GFF.replace(b"g1", b"gene-SULTR1%3B3")))
    stats = worker.convert_annotation(src, tmp_path, "a", "gff3-cds")
    assert stats == dict(input_features=4, dropped=3, tied_genes=1)
    assert (tmp_path / "a.gff").read_bytes() == b"A\tt1\t4\t55\t-\t1\n"
    assert b"\t36\tkeep" in (tmp_path / "a.selection.tsv").read_bytes()
    assert b"gene-SULTR1%3B3" in (tmp_path / "a.selection.tsv").read_bytes()
    assert b"\tNA\tno_CDS" in (tmp_path / "a.selection.tsv").read_bytes()
    src.write_bytes(gzip.compress(GFF))
    worker.convert_annotation(src, tmp_path, "b", "gff3-gene")
    assert (tmp_path / "b.gff").read_bytes() == b"A\tg1\t2\t115\t-\t1\n"


@pytest.mark.parametrize(
    "bad",
    [
        GFF.replace(b"t1,t2,t3", b"t1,t2,absent"),
        GFF.replace(b"23\t51", b"8\t51"),
        GFF.replace(b"23\t51", b"23\t72"),
        GFF.replace(b"Parent=g1;ID=t2", b"ID=t2"),
        b"\x1f\x8b",
    ],
)
def test_broken_annotation(tmp_path, bad):
    src = tmp_path / "input"
    src.write_bytes(bad)
    with pytest.raises(ValueError):
        worker.convert_annotation(src, tmp_path, "a", "gff3-cds")


def test_api_coordinates_without_tools(client):
    import gzip

    def upload(data):
        return client.post("/api/evolution/source?annotation=true", content=data).json()["token"]

    params = {
        "engine": "wgdi",
        "parameters": {"format_a": "gff3-cds", "format_b": "bed6"},
        "inputs": {"a.gff": upload(gzip.compress(GFF)), "b.gff": upload(b"X\t0\t70\tz\t0\t+\n")},
    }
    url = "/api/evolution/tasks/coordinates"
    data = client.post(url, json=params).json()
    assert [s["genes"] for s in data["stats"]] == [1, 1]
    result = unzip(client.get(data["file"]["file"]).content)
    assert result["b.gff"] == b"X\tz\t1\t70\t+\t1\n" and result["a.lens"] == b"A\t55\t1\n"
    assert json.loads(result["audit.json"]) == data["stats"]
    params["inputs"]["b.gff"] = upload(b"X\t0\t70\tt1\t0\t+\n")
    assert client.post(url, json=params).status_code == 400


@pytest.mark.parametrize(
    "fault,attempts,ok", [("once", 2, True), ("busy", 3, False), ("space", 1, False), ("denied", 1, False)]
)
def test_coordinates_retries_only_transient_storage_faults(client, monkeypatch, fault, attempts, ok):
    import errno
    from phytoflow.api import evolution

    token = client.post("/api/evolution/source?annotation=true", content=b"X\t0\t70\tz\t0\t+\n").json()["token"]
    params = {"engine": "wgdi", "parameters": {"format_a": "bed6", "self": True}, "inputs": {"a.gff": token}}
    visited = []
    original = evolution.annotation_preview

    def locked(req, fetch, folder, stats):
        assert not stats
        visited.append(folder)
        output = original(req, fetch, folder, stats)
        if fault == "once" and len(visited) > 1:
            return output
        err = OSError(
            {"space": errno.ENOSPC, "denied": errno.EACCES}.get(fault, errno.EBUSY), "private path", "secret.gff"
        )
        if fault == "once":
            err = OSError(errno.EACCES, "private path", "secret.gff")
            err.winerror = 32
        raise err

    monkeypatch.setattr(evolution, "annotation_preview", locked)
    response = client.post("/api/evolution/tasks/coordinates", json=params)
    assert len(set(visited)) == len(visited) == attempts
    assert response.status_code == (200 if ok else 400)
    if ok:
        assert len(response.json()["stats"]) == 1
        assert client.get(response.json()["file"]["file"]).status_code == 200
    else:
        assert {"space": "ENOSPC", "busy": "EBUSY", "denied": "EACCES"}[fault] in response.json()["detail"]
    assert all(not folder.exists() for folder in (visited[:-1] if ok else visited))
    assert "private path" not in response.text and "secret.gff" not in response.text


def test_diagnostic_skips_extra_first_row_and_flags_constant_traces(tmp_path):
    files = []
    for k in range(2):
        f = tmp_path / f"m{k}"
        gen = list(range(2, 402, 2))
        if not k:
            gen.insert(0, 1)
        f.write_text(
            "Gen\tt_n1\tt_n2\tt_n3\n" + "".join(f"{g}\t{1 + k * 20 + g % 6}\t3\t{2 + (g % 4)}\n" for g in gen)
        )
        files.append(f)
    result = worker.split_diagnostic(files, 200, 2)
    assert result["t_n1"] > 1.05
    assert result["t_n2"] is None and 0.98 < result["t_n3"] < 1.01
    files[0].write_text(files[0].read_text().replace("\n20\t", "\n21\t"))
    with pytest.raises(ValueError, match="spacing"):
        worker.split_diagnostic(files, 200, 2)


def test_result_archive_member_filtering():
    files = dating_job()
    record, data = jobs.extract_result(bundle(files), 2)
    assert record["chain"] == 2 and data["tree"].data == files["outputs/chain2_FigTree.tre"]
    with pytest.raises(ValueError):
        jobs.extract_result(bundle(files), 3)
    with pytest.raises(ValueError):
        jobs.extract_result(bundle({**files, "outputs/chain1_FigTree.tre": "changed"}))
    with pytest.raises(ValueError):
        jobs.extract_result(bundle({**files, "../a": "invalid"}))
    with pytest.raises(ValueError):
        jobs.extract_result(bundle({"result.json": '{"schema":"x","schema":"y"}'}))
    with pytest.raises(ValueError):
        jobs.extract_result(b"not a valid zip")


def test_job_kit_uses_fixed_sources_and_files(tmp_path):
    for engine in ("dates", "wgdi", "cafe"):
        task, payload = jobs.prepare(jobs.Task(engine=engine, template=True), lambda k: None)
        f = jobs.kit(tmp_path, task, payload)
        data = unzip(f.read_bytes())
        assert data["run_analysis.py"] == jobs.worker_path().read_bytes()
        assert set(data) == {"task.json", "run_analysis.py", "README.txt", "inputs/"}
    with pytest.raises(ValueError):
        jobs.prepare(jobs.Task(engine="wgdi", template=True, inputs={"a.gff": "anything"}), lambda k: None)


def test_authenticated_job_and_project_api(client, tmp_path, monkeypatch):
    c = client

    def post(url, **kw):
        return c.post("/api/evolution/" + url, **kw)

    assert post("demo", headers={"X-PhytoFlow-Token": ""}).status_code == 401
    assert post("demo", headers={"X-PhytoFlow-Token": "other"}).status_code == 401
    assert post("source?name=t", content=b"").status_code == 400
    assert post("source?name=t", content=b"\0").status_code == 400
    assert post("source", headers={"content-length": str(56 * 1024 * 1024)}, content=b"ok").status_code == 413
    assert post("none/view", json={}).status_code == 410
    assert post("tasks/prepare", json={"engine": "cafe", "parameters": {"threads": 99}}).status_code == 400
    assert post("tasks/prepare?run=true", json={"engine": "dates", "template": True}).status_code == 400
    task = post("tasks/prepare", json={"engine": "dates", "template": True}).json()
    data = unzip(c.get(task["file"]).content)
    assert "run_analysis.py" in data
    assert post("tasks/missing/status").status_code == 400
    assert post("tasks/import?chain=0", content=b"x").status_code == 422

    # Neither loading a project nor reading user-supplied results starts any program.
    def deny(*args, **kwargs):
        raise AssertionError("No process allowed")

    monkeypatch.setattr(jobs.LocalJobs, "start", deny)
    payload = dating_job()
    assert post("tasks/import?chain=2", content=bundle(payload)).status_code == 200
    log = json.loads(payload["result.json"])
    log["toolchain"] = {"python": "3.10.12", "mcmctree": "a" * 64, "not-allowed": "b" * 64}
    payload["result.json"] = json.dumps(log)
    assert post("tasks/import?chain=2", content=bundle(payload)).status_code == 400
    del log["toolchain"]["not-allowed"]
    payload["result.json"] = json.dumps(log)
    response = post("tasks/import?chain=2", content=bundle(payload))
    assert response.status_code == 200
    value = response.json()
    tree = value["files"]["tree"]["token"]
    cfg = dict(name="Tree", tree=tree, scale=100, receipts=[value["receipt"]])
    s = post("analyse", json={"project": cfg, "view": {"outgroups": ["O2", "O1"]}}).json()
    assert s["summary"]["receipts"][0]["chain"] == 2 and "mcmc_review" in s["summary"]["warnings"]
    assert s["summary"]["receipts"][0]["toolchain"] == log["toolchain"]
    assert "CHECK FIT" in s["svg"]
    assert post(s["id"] + "/view", json={"outgroups": ["A"]}).status_code == 400
    assert post(s["id"] + "/blocks?sort=bogus").status_code == 422
    assert post(s["id"] + "/export", json={"fmt": "bin"}).status_code == 422
    for fmt in ("svg", "table", "zip"):
        f = post(s["id"] + "/export", json={"fmt": fmt}).json()
        response = c.get(f["file"], params={"download": 1})
        assert response.status_code == 200 and response.content
    z = unzip(response.content)
    assert "results/analyses.json" in z and b"mcmc_review" in z["results/statistics.json"]
    z["results/current.svg"] = b"ignored"
    z["reproduce.py"] = b'raise RuntimeError("must not execute")'
    restored = post("open", content=bundle(z))
    assert restored.status_code == 200 and restored.json()["summary"] == s["summary"]
    assert restored.json()["svg"] == s["svg"]
    z["inputs/input_001.txt"] += b"changed"
    assert post("open", content=bundle(z)).status_code == 400
    z["project.json"] += b" "
    assert post("open", content=bundle(z)).status_code == 400
    r = post("source?name=new.nwk", content=TREE.encode())
    cfg.update(tree=r.json()["token"])
    refreshed = post("analyse", json={"project": cfg}).json()["summary"]
    assert not refreshed["receipts"] and "mcmc_review" not in refreshed["warnings"]


def test_independent_project_replay(tmp_path):
    p = Project(name="roundtrip", tree="t")
    s = Study(p, {"t": Source("tree.nwk", TREE.encode())}).analyse(View(outgroups=["O2", "O1"]))
    z = report.save(s, tmp_path, "zip")
    d = tmp_path / "independent"
    with zipfile.ZipFile(z) as a:
        a.extractall(d)
    process = subprocess.run([sys.executable, "-I", "reproduce.py"], cwd=d, capture_output=True, timeout=120)
    assert process.returncode == 0, process.stderr[-600:]
    for f in (d / "results").iterdir():
        assert f.read_bytes() == (d / "reproduced" / f.name).read_bytes()


def test_real_wgdi_missing_estimates_are_explicit_and_auditable(tmp_path):
    from phytoflow.evolution.wgdi import WGDI_KS, pair_values
    from phytoflow.evolution.worker import audit_ks

    src = tmp_path / "pairs.ks"
    header = "\t".join(WGDI_KS) + "\n"
    src.write_bytes((header + "a\tb\n" + "d\tc\t0\t0\t0\t-1\n" + "e\tf\t0\tNaN\t0\t0.3\n").encode())
    notes = []
    parsed, n = pair_values(src.read_bytes(), "ks_NG86", False, notes)
    assert n == 0 and parsed == {("a", "b"): None, ("d", "c"): 0.0, ("e", "f"): None}
    assert notes == ["ks_unestimated"]
    stats = audit_ks(src, "ks_NG86", {("a", "b"), ("c", "d"), ("e", "f"), ("g", "h")})
    assert stats == dict(
        valid_Ks_rows=1, collinear_pairs=4, estimated_pairs=1, unestimated_pairs=3, partial_Ks_rows=1
    )
    rows = (tmp_path / "missing_ks.tsv").read_text().splitlines()
    assert len(rows) == 4 and rows[1].endswith("no_estimate") and rows[-1].endswith("not_in_table")
    with pytest.raises(ValueError, match="Zero usable"):
        audit_ks(src, "ks_NG86", {("g", "h")})
    for bad in ("id1\tid2\tks_NG86\na\tb\n", header + "a\tb\t0\n"):
        src.write_bytes(bad.encode())
        with pytest.raises(ValueError, match="field count"):
            pair_values(src.read_bytes(), "ks_NG86", False)
        with pytest.raises(ValueError, match="field count"):
            audit_ks(src, "ks_NG86", {("a", "b")})


def test_replay_manifest_includes_all_static_and_lazy_internal_imports():
    """Both PyInstaller and portable exports must include dormant figure layers."""
    import ast
    from importlib.util import resolve_name

    from phytoflow.evolution.runtime import RUNTIME

    root = Path(__file__).resolve().parents[1]
    modules = {path.replace("/", ".").removesuffix(".py").removesuffix(".__init__") for path in RUNTIME}
    for name in RUNTIME:
        package = name.replace("/", ".").rsplit(".", 2)[0]
        for node in ast.walk(ast.parse((root / name).read_bytes())):
            if isinstance(node, ast.ImportFrom):
                mod = resolve_name("." * node.level + (node.module or ""), package)
                imported = [mod] if node.module else [mod + "." + item.name for item in node.names]
            elif isinstance(node, ast.Import):
                imported = [item.name for item in node.names]
            else:
                continue
            for module in imported:
                if module.startswith("phytoflow."):
                    assert module in modules, f"Missing independent runtime import {module} from {name}"


def test_standalone_replay_of_integrated_tree(tmp_path):
    from phytoflow.evolution.demo import simulated

    d = simulated()
    view = d.view.model_copy(update={"tree_details": True, "tree_ks": "H1", "tree_paint": "reference"})
    s = d.study.analyse(view)
    path = report.save(s, tmp_path, "zip")
    folder = tmp_path / "review"
    with zipfile.ZipFile(path) as z:
        assert "results/tree_ks.tsv" in z.namelist()
        z.extractall(folder)
    run = subprocess.run(
        [sys.executable, "-I", "reproduce.py", "--exact"], cwd=folder, capture_output=True, timeout=120
    )
    assert run.returncode == 0, run.stderr[-1800:]
    verification = json.loads((folder / "reproduced" / "verification.json").read_bytes())
    assert verification["passed"] and verification["exact"] == verification["total"] > 8
    for src in (folder / "results").iterdir():
        assert src.read_bytes() == (folder / "reproduced" / src.name).read_bytes(), src.name
