"""Portable family kits, cache identity, offline integration and exact re-import."""

from __future__ import annotations

import gzip
import json
import zipfile
from hashlib import sha256

import pytest

from phytoflow.evolution import family_cli as batch
from phytoflow.evolution import jobs, report, worker

BASIC = dict(
    name="Example",
    ingroup=["A", "B"],
    outgroups=["O"],
    reference="O",
    formats={"A": "bed6", "B": "wgdi", "O": "gff3-cds"},
    pairs=[["A", "O"], ["O", "B"]],
)


@pytest.mark.parametrize(
    "params",
    [
        dict(pairs=[["A", "B"], ["A", "O"], ["O", "A"]]),
        dict(pairs=[["A", "B"]]),
        dict(reference="Z"),
        dict(ingroup=["A", "O"]),
        dict(outgroups=["o", "O"]),
        dict(ingroup=["A", "../B"]),
        dict(formats={"A": "wgdi"}),
        dict(parameters={"threads": -1}),
        dict(parameters={"search": "custom"}),
    ],
)
def test_reject_invalid_matrix(params):
    with pytest.raises(ValueError):
        jobs.FamilyPlan(**{**BASIC, **params}).manifest()


def test_split_proteins_and_gzip_input_preparation(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(worker.shutil, "which", lambda c: "/usr/bin/" + c)
    d = tmp_path / "inputs"
    d.mkdir()
    for t in ("a", "b"):
        (d / (t + ".gff")).write_bytes(f"X\t{t}g\t3\t12\t+\t1\n".encode())
        (d / (("all" if t == "a" else t) + ".pep")).write_bytes(gzip.compress(f">{t}g\nMVL".encode()))
    run = worker.Runner({"engine": "wgdi", "parameters": {"search": "diamond"}})
    run.prepare()
    assert list(worker.fasta(tmp_path / "work" / "all.pep")) == [("ag", "MVL"), ("bg", "MVL")]
    assert worker.requirements("wgdi", run.cfg, run.inputs) == ["wgdi", "diamond"]
    with pytest.raises(ValueError):
        worker.requirements("wgdi", run.cfg, [*run.inputs, "b.cds"])
    with pytest.raises(ValueError):
        worker.requirements("wgdi", dict(run.cfg, self=True), ["a.gff", "hits.tsv", "b.seqids"])


def test_family_kit_handoff_and_cache(tmp_path):
    kit = jobs.family_kit(tmp_path, jobs.FamilyPlan(**BASIC))
    with zipfile.ZipFile(kit) as z:
        assert {"run_family.py", "run_analysis.py", "build_markers.py", "README.txt", "inputs/pairs/01/"} <= set(
            z.namelist()
        )
        z.extractall(tmp_path)
    plan = batch.validated(json.loads((tmp_path / "plan.json").read_bytes()))
    inputs = tmp_path / "inputs"
    (inputs / "tree.nwk").write_text("((A:1,B:1):1,O:2);")
    for sp in "ABO":
        d = inputs / sp
        (d / "genes.gff").write_bytes(b"data " + sp.encode())
        (d / "proteins.fa").write_bytes(b">" + sp.encode() + b"\nAAAA\n")
    fold = tmp_path / "runs"
    script = tmp_path / "run_analysis.py"
    for i, (a, b) in enumerate(plan["pairs"], 1):
        task, files = batch.configure(inputs, plan, i)
        assert task["parameters"]["format_a"] == plan["formats"][a]
        hashes = {k: batch.digest(path) for k, path in files.items()}
        key = batch.checksum(batch.encode([a, b, task, hashes, batch.digest(script)]))
        d = fold / f"{i:02d}_{a}_{b}_{key[:16]}"
        d.mkdir(parents=True)
        out = d / "results.zip"
        payload = {
            "a.lens": f"{a}\t100\t10\n".encode(),
            "b.lens": f"{b}\t100\t10\n".encode(),
            "blocks.collinearity": f"# Alignment 1: score=9 pvalue=0.1 N=1 {a}&{b} plus\nX 1 Y 2 1\n".encode(),
            "blockinfo.csv": f"id,chr1,chr2,start1,end1,start2,end2,length\n1,{a},{b},1,1,2,2,1\n".encode(),
        }
        info = dict(
            **task,
            inputs=hashes,
            stats={"blocks": 1, "anchor_rows": 1},
            notes=[],
            outputs={k: sha256(v).hexdigest() for k, v in payload.items()},
        )
        with zipfile.ZipFile(out, "w") as z:
            z.writestr("result.json", batch.encode(info))
            for k, v in payload.items():
                z.writestr("outputs/" + k, v)
        (d / "terminal.json").write_bytes(
            batch.encode(dict(status="completed", sha256=batch.digest(out), bytes=out.stat().st_size))
        )
    with pytest.raises(ValueError, match="Legacy receipt"):
        batch.run_pair(tmp_path, plan, 1, "run")
    tasks = [batch.run_pair(tmp_path, plan, i, "collect") for i in (1, 2)]
    for compact in (False, True):
        bundle = batch.collect(tmp_path, plan, tasks, compact)
        assert bundle == batch.collect(tmp_path, plan, tasks, compact)
        with zipfile.ZipFile(bundle) as z:
            assert not any(name.endswith((".py", ".fa", ".gff")) for name in z.namelist())
        study = report.restore(bundle.read_bytes())
        assert study.out == {"O"} and study.depth.reference == "O"
        assert len(study.study.receipts) == 2 and len(study.projection.rows) == 2
        assert all((s.pair.source == "BlockInfo") == compact for s in study.samples.values())
        replay = report.save(study, tmp_path, "zip")
        assert report.restore(replay.read_bytes()).summary() == study.summary()
    mapping = dict(enumerate(tasks, 1))
    (inputs / "species.tsv").write_text("id\tlabel\nA\tfirst\nO\tcontrol\nB\tsecond\n")
    parts = batch.collect_volumes(tmp_path, plan, mapping, max_pairs=1)
    assert len(parts) == 2
    import csv

    with next(tmp_path.glob("PhytoFlow_index_*.tsv")).open(encoding="utf-8-sig") as f:
        listed = list(csv.DictReader(f, delimiter="\t"))
    from phytoflow.evolution.volumes import Directory

    file = next(tmp_path.glob("PhytoFlow_index_*.tsv"))
    index = Directory(file.read_bytes(), file.name)
    actual = index.open(2, parts[1].read_bytes())
    assert actual.view.chart == "dots" and actual.view.comparison == "O × B"
    assert actual.out == {"O"}
    with pytest.raises(ValueError, match="Wrong volume"):
        index.open(1, parts[1].read_bytes())
    mismatched = file.read_bytes().replace(b"1\tA\tO\t0\t1", b"1\tA\tO\t1\t1")
    with pytest.raises(ValueError, match="outgroup roles"):
        Directory(mismatched).open(2, parts[1].read_bytes())
    mismatched = file.read_bytes().replace(listed[0]["job_sha256"].encode(), b"c" * 64)
    with pytest.raises(ValueError, match="Mismatched comparison"):
        Directory(mismatched).open(1, parts[0].read_bytes())
    for i, path in enumerate(parts):
        row = listed[i]
        assert row["plan_row"] == str(i + 1) and row["project_sha256"] == batch.digest(path)
        s = report.restore(path.read_bytes(), family_only=True)
        assert set(s.tree.tips) == {"A", "B", "O"} and s.out == {"O"} and "1 of 2" in s.study.scope
        assert s.study.project.pairs[0].left == row["left"] and s.current.pair.right == row["right"]
    (inputs / "tree.nwk").unlink()
    subset = batch.collect_volumes(tmp_path, plan, {2: tasks[1]})[0]
    single = report.restore(subset.read_bytes(), family_only=True)
    assert single.study.labels == {"O": "control", "B": "second"} and single.out == {"O"}
    assert single.current.pair.left == "O" and single.current.pair.right == "B"
    with pytest.raises(ValueError, match="1–48"):
        batch.partitions(tmp_path, mapping, max_pairs=49)
    (inputs / "A" / "genes.gff").write_bytes(b"changed")
    with pytest.raises(ValueError, match="Missing job"):
        batch.run_pair(tmp_path, plan, 1, "collect")
    tasks[-1][-1].write_bytes(b"tampered")
    with pytest.raises(ValueError, match="digest"):
        batch.run_pair(tmp_path, plan, 2, "collect")


def test_maximal_multispecies_grid_and_volume_boundaries(tmp_path):
    from itertools import combinations_with_replacement

    names = [f"sp{i}" for i in range(48)]
    grid = list(combinations_with_replacement(names, 2))
    plan = jobs.FamilyPlan(
        name="Grid", ingroup=names[:-2], outgroups=names[-2:], formats=dict.fromkeys(names, "wgdi"), pairs=grid
    )
    assert len(plan.manifest()["pairs"]) == batch.MAX_PLAN == 1176
    with zipfile.ZipFile(jobs.family_kit(tmp_path, plan)) as z:
        assert len(z.read("comparisons.tsv").splitlines()) == 1177
        assert "inputs/pairs/1176/" in z.namelist()
    fake = tmp_path / "run.zip"
    files = {"a.lens": b"a", "b.lens": b"b", "blocks.collinearity": b"raw"}
    with zipfile.ZipFile(fake, "w") as z:
        for k, v in files.items():
            z.writestr("outputs/" + k, v)
    stats = dict(blocks=1, anchor_rows=1)
    info = dict(parameters={}, stats=stats, outputs={k: batch.checksum(v) for k, v in files.items()})
    records = {i: (a, b, info, fake) for i, (a, b) in enumerate(grid, 1)}
    parts = batch.partitions(tmp_path, records)
    assert list(map(len, parts)) == [48] * 24 + [24]
    assert [i for p in parts for i in p] == list(records)
    stats["anchor_rows"] = 500000
    first = {i: records[i] for i in (1, 2, 3)}
    assert batch.partitions(tmp_path, first) == [[1, 2], [3]]
    stats["anchor_rows"] = 500001
    with pytest.raises(ValueError, match="oversized WGDI"):
        batch.partitions(tmp_path, first)
    stats["anchor_rows"] = 1
    overlays = {i: (bytes([i]) * 600000, b"common sample") for i in first}
    assert batch.partitions(tmp_path, first, overlays=overlays, max_mib=1) == [[1], [2], [3]]
