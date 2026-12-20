"""Resume only intact batches and keep Ks extensions separate from structural runs."""

import json
from zipfile import ZipFile

import pytest

from phytoflow.evolution import jobs, refine, report
from phytoflow.evolution.family_cli import checksum, collect, digest, encode
from phytoflow.evolution.study import Source, Study


def simple_job(home):
    p = jobs.FamilyPlan(
        name="Recovery", ingroup=["A"], outgroups=["B"], formats={"A": "wgdi", "B": "wgdi"}, pairs=[("A", "B")]
    )
    plan = p.manifest()
    with ZipFile(jobs.family_kit(home, p)) as z:
        assert {"extend_ks.py", "build_markers.py"} <= set(z.namelist())
        assert b"extend_ks.py" in z.read("README_zh.txt")
    for sp in "AB":
        folder = home / "inputs" / sp
        folder.mkdir(parents=True)
        for name, seq in (("proteins.fa", "MA"), ("cds.fa", "ATGGCT")):
            (folder / name).write_text("".join(f">{sp}{i}\n{seq}\n" for i in (1, 2, 3)))
    files = {
        "a.lens": b"a\t100\t3\n",
        "b.lens": b"b\t100\t3\n",
        "blocks.collinearity": (
            b"# Alignment 1: score=6 pvalue=0.02 N=2 a&b plus\nA1 1 B1 1 1\nA2 2 B2 2 1\n"
            b"# Alignment 2: score=4 pvalue=0.10 N=2 a&b plus\nA2 2 B2 2 1\nA3 3 B3 3 1\n"
        ),
    }
    info = dict(
        inputs={},
        parameters=dict(plan["parameters"], self=False),
        stats={"blocks": 2},
        notes=[],
        outputs={k: checksum(v) for k, v in files.items()},
    )
    zpath = home / "results.zip"
    with ZipFile(zpath, "w") as z:
        for name, data in files.items():
            z.writestr("outputs/" + name, data)
    return plan, ("A", "B", info, zpath)


def output(pairs):
    return (
        refine.HEADER
        + b"\n"
        + b"".join(
            f"{h}\t{g}".encode() + (b"\n" if h == "B1" else b"\t0.1\t0.5\t0.4\t0.6\n") for g, h in reversed(pairs)
        )
    )


def test_checkpoint_and_file_binding(tmp_path, monkeypatch):
    plan, job = simple_job(tmp_path)
    monkeypatch.setattr(refine, "BATCH_SIZE", 2)
    dest, identity, meta, needed, targets = refine.scan(tmp_path, plan, 1, job, 0)
    assert len(targets) == 3
    dest.mkdir(parents=True)
    sequences = refine.sequences(tmp_path, plan, needed, meta["inputs"])
    assert sequences["pep"]["B2"] == "MA"
    tools = {name: "a" * 64 for name in ("wgdi", "mafft", "pal2nal.pl", "yn00")}
    tools["version"] = "0.75"
    calls = []

    def estimate(folder, subset, seqs, cancel):
        calls.append(subset)
        if len(calls) == 2:
            raise ValueError("interruption")
        (folder / "analysis.log").write_bytes(b"test")
        raw = output(subset)
        (folder / "pairs.ks").write_bytes(raw)
        return raw

    monkeypatch.setattr(refine, "estimate", estimate)

    def run():
        return refine.run_batches(tmp_path, dest, checksum(encode(identity)), tools, targets, sequences, 1)

    with pytest.raises(ValueError, match="interruption"):
        run()
    assert (dest / "batch_00001" / "batch.json").exists()
    assert not (dest / "batch_00002").exists()
    chunks = run()
    assert len(calls) == 3 and calls[1] == calls[2] and run() == chunks and len(calls) == 3
    pair, receipt = refine.joined(dest, identity, tools, chunks, meta)
    s = report.restore(collect(tmp_path, plan, [job], overlays={1: (pair, receipt)}).read_bytes())
    assert s.current.pair.extension["valid"] == 2
    assert not s.current.pair.subset and "ks_sampled" not in s.warnings
    assert s.study.receipts[0].job_sha256 == digest(job[-1])
    assert s.summary() == report.restore(report.save(s, tmp_path, "zip").read_bytes()).summary()
    key = s.study.project.pairs[0].ks_sample
    for k, bad in (
        ("method", "ks_YN00"),
        ("batches", 1),
        ("archive", "1" * 64),
        ("selection", "0" * 64),
        ("tools", {}),
        ("statistics", {}),
    ):
        changed = json.loads(receipt)
        changed["extension"][k] = bad
        with pytest.raises(ValueError, match="extension"):
            Study(s.study.project, {**s.study.sources, key: Source("sample.json", encode(changed))})
    tools["version"] = "changed"
    with pytest.raises(ValueError, match="Batch differs"):
        run()
    tools["version"] = "0.75"
    (dest / "batch_00001" / "pairs.ks").write_bytes(b"changed")
    with pytest.raises(ValueError, match="Batch differs"):
        run()


def test_no_reuse_after_input_changes(tmp_path):
    plan, job = simple_job(tmp_path)
    d1 = refine.scan(tmp_path, plan, 1, job, 0)[0]
    d2 = refine.scan(tmp_path, plan, 1, job, 1)[0]
    cds = tmp_path / "inputs" / "B" / "cds.fa"
    cds.write_bytes(cds.read_bytes() + b"\n")
    d3 = refine.scan(tmp_path, plan, 1, job, 0)[0]
    assert len({d1, d2, d3}) == 3
    job[2]["inputs"]["all.pep"] = "b" * 64
    with pytest.raises(ValueError, match="Peptide"):
        refine.scan(tmp_path, plan, 1, job, 0)


@pytest.mark.parametrize(
    "lines",
    [
        b"A\tB\nB\tA\n",
        b"A\tC\n",
        b"",
        b"A\tB\tbad\t1\t0\t0\n",
        b"A\tB\t0\n",
    ],
)
def test_invalid_results(lines):
    with pytest.raises(ValueError):
        refine.row_map(refine.HEADER + b"\n" + lines, [("A", "B")])


def test_publish_retry_only_transient_windows_errors(tmp_path, monkeypatch):
    stage = tmp_path / "progress"
    final = tmp_path / "result"
    stage.mkdir()
    calls = []
    real = type(stage).rename

    def replacement(self, other):
        calls.append(other)
        if len(calls) < 3:
            exc = PermissionError()
            exc.winerror = 32
            raise exc
        return real(self, other)

    monkeypatch.setattr(type(stage), "rename", replacement)
    refine._publish(stage, final)
    assert final.exists() and not stage.exists() and calls == [final] * 3
    stage.mkdir()
    with pytest.raises(ValueError, match="Output already exists"):
        refine._publish(stage, final)
    assert stage.exists() and final.exists()


def extension_fixture(home):
    plan, job = simple_job(home)
    tools = {name: "b" * 64 for name in ("wgdi", "mafft", "pal2nal.pl", "yn00")}
    tools["version"] = "0.75"
    before = collect(home, plan, [job]).read_bytes()
    overlays = []
    for n in (1, 0):
        dest, identity, meta, _, targets = refine.scan(home, plan, 1, job, n)
        dest.mkdir(parents=True)
        chunk = output(targets).split(b"\n", 1)[1]
        result = refine.joined(dest, identity, tools, [chunk], meta)
        overlays.append(collect(home, plan, [job], overlays={1: result}).read_bytes())
    return before, *overlays


def test_extend_subset_retains_unrelated_study_layers(tmp_path):
    from phytoflow.evolution import extensions
    from phytoflow.evolution.models import Event, View

    base, limited, full = extension_fixture(tmp_path)
    initial = report.restore(base)
    project = initial.study.project.model_copy(update={"name": "Mine", "tree": "my_tree", "scale": 100})
    src = {**initial.study.sources, "my_tree": Source("dated.nwk", b"((A:0.12,C:0.12):0.5,B:0.62);")}
    v = View(chart="atlas", outgroups=["B"], events=[Event(name="trial", branch="A|C", evidence="literature")])
    original = Study(project, src).analyse(v)
    pending, result = extensions.preview(original, limited)
    assert result["updates"][0]["after"] == 1
    partial = extensions.apply(original, pending)
    assert original.current.fit["n"] == 0 and partial.current.fit["n"] == 1
    pending, result = extensions.preview(partial, full)
    assert result["updates"][0]["before"] == 1
    finished = extensions.apply(partial, pending)
    assert finished.current.fit["n"] == 2 and finished.study.name == "Mine"
    assert finished.view == original.view and finished.study.sources["my_tree"] == src["my_tree"]
    assert finished.events == original.events
    assert report.restore(report.save(finished, tmp_path, "zip").read_bytes()).summary() == finished.summary()
    with pytest.raises(ValueError, match="superset"):
        extensions.preview(finished, limited)
    with pytest.raises(ValueError, match="additional"):
        extensions.preview(finished, full)
    with pytest.raises(ValueError, match="extended WGDI"):
        extensions.preview(original, report.save(finished, tmp_path, "zip").read_bytes())
    changed = project.model_copy(deep=True)
    changed.receipts[0].job_sha256 = "0" * 64
    with pytest.raises(ValueError, match="structural"):
        extensions.preview(Study(changed, src).analyse(v), limited)


def test_preview_is_bound_to_the_original_view_and_single_use(tmp_path):
    from fastapi.testclient import TestClient

    from phytoflow.api.app import create_app

    base, _, full = extension_fixture(tmp_path)
    app = create_app(tmp_path / "runtime", api_token="extension-test")
    api = "/api/evolution"
    try:
        with TestClient(app, headers={"X-PhytoFlow-Token": "extension-test"}) as c:
            key = c.post(api + "/open", content=base).json()["id"]
            prefix = f"{api}/{key}"
            check = c.post(prefix + "/extend", content=full)
            assert check.status_code == 200, check.text
            ticket = check.json()["ticket"]
            another = c.post(prefix + "/view", json={}).json()
            assert another["summary"]["series"][0]["n"] == 0
            assert c.post(api + "/" + another["id"] + "/extend/" + ticket).status_code == 410
            result = c.post(prefix + "/extend/" + ticket)
            assert result.json()["summary"]["series"][0]["n"] == 2
            assert c.post(prefix + "/extend/" + ticket).status_code == 410
    finally:
        app.state.chart_manager.close()
