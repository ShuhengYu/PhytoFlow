"""Environment checks are explicit and never launch tools on collection or import."""

import sys

import pytest

from phytoflow.evolution import family_cli as batch
from phytoflow.evolution import worker


def test_executable_change_blocks_reuse(tmp_path, monkeypatch):
    script = tmp_path / "run_analysis.py"
    names = {"wgdi", "diamond"}
    files = {name: tmp_path / name for name in names}
    for tool, path in files.items():
        path.write_bytes(tool.encode())
    monkeypatch.setenv("PHYTOFLOW_TOOLS_BIN", str(tmp_path))
    monkeypatch.setattr(worker.shutil, "which", lambda k, **kw: files[k])
    saved = worker.toolchain(names)
    assert saved == {"python": sys.version.split()[0], **{k: batch.digest(f) for k, f in files.items()}}
    info = {"stats": {"wgdi": "0.75"}, "toolchain": saved}
    monkeypatch.setattr(batch, "_version", lambda *a: "0.75")
    batch.check_reuse(script, names, info)
    monkeypatch.setattr(batch, "_version", lambda *a: "0.76")
    with pytest.raises(ValueError, match="version changed"):
        batch.check_reuse(script, names, info)
    files["diamond"].write_bytes(b"new program")
    with pytest.raises(ValueError, match="Changed diamond"):
        batch.check_reuse(script, names, info)
    assert worker.toolchain(names) != saved
    with pytest.raises(ValueError, match="Unexpected program"):
        worker.toolchain(["arbitrary"])


def test_cross_node_compatibility_never_probes_a_program(monkeypatch):
    def fail(*a, **kw):
        raise AssertionError("No execution during collection")

    monkeypatch.setattr(batch.shutil, "which", fail)
    monkeypatch.setattr(batch.subprocess, "check_output", fail)
    a = {"toolchain": {"python": "3.10.12", "wgdi": "a" * 64}, "stats": {"wgdi": "0.75"}}
    b = {**a, "toolchain": {**a["toolchain"], "diamond": "b" * 64}}
    batch.consistent_tools([a, b])
    batch.consistent_tools([{}, {}])
    for change in (
        {"toolchain": {**a["toolchain"], "wgdi": "d" * 64}},
        {"stats": {"wgdi": "0.76"}},
        {"toolchain": {}},
    ):
        with pytest.raises(ValueError, match="Different environments"):
            batch.consistent_tools([a, {**b, **change}])


@pytest.mark.parametrize(
    "hits,search,cds", [(False, "blastp", True), (False, "diamond", False), (True, "diamond", True)]
)
def test_family_and_worker_check_same_tools(hits, search, cds):
    engine, params = worker.options({"engine": "wgdi", "parameters": {"search": search}})
    supplied = {"a.gff", "b.gff", "all.pep"}
    if hits:
        supplied.add("hits.tsv")
    if cds:
        supplied.add("all.cds")
    assert batch.programs({"parameters": params}, supplied) == set(worker.requirements(engine, params, supplied))
