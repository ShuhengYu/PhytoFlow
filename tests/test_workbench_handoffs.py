"""A transfer preserves the selected observations, not a fitted evolutionary model."""
import hashlib
import json

import pytest

from phytoflow.api.evolution import from_pan
from phytoflow.evolution.figures import draw
from phytoflow.evolution.report import restore, save

TABLE = "group\tO1\tA\tB\tTotal\nG1\t3\t0\t2\t5\nG2\t1\t2\t8\t11\n"


def transfer(**changes):
    data = dict(primary=TABLE, exclude="O1", analysis="pan", matrix_type="copies")
    data.update(changes)
    return from_pan(json.dumps(data).encode("utf8"))


def test_pan_copies_keep_scope_without_tree_and_roundtrip(tmp_path):
    a = transfer(subset="G1")
    assert a.study.observed.names == ["O1", "A", "B"]
    assert a.study.observed.ids == ["G1"]
    assert a.study.observed.values.tolist() == [[3, 0, 2]]
    assert a.out == {"O1"}
    assert not a.study.tree and not a.study.demo
    assert not a.study.atlas and not a.study.public_study
    assert a.summary()["charts"] == ["copies"]
    assert hashlib.sha256(TABLE.encode()).hexdigest() in a.study.project.scope
    assert "G1" in draw(a).svg(True)
    other = restore(save(a, tmp_path, "zip").read_bytes())
    assert other.out == a.out and other.study.project.scope == a.study.project.scope
    assert other.study.observed.values.tolist() == [[3, 0, 2]]


def test_output_cannot_masquerade_as_a_measured_project():
    a = transfer(synthetic=True)
    assert a.study.demo and a.summary()["demo"]
    assert a.study.observed.ids == ["G1", "G2"]
    assert "G2" in draw(a).svg(True)


@pytest.mark.parametrize("changes", [
    dict(analysis="rna"), dict(public_case="pan"), dict(matrix_type="presence"),
    dict(primary="group\tO1\tA\tB\nG\tNA\t0\t2\n"),
    dict(primary="group\tO1\tA\tB\nG\t1\t?\t2\n"),
    dict(primary="group\tO1\tA\tB\nG\t1\t\t2\n"),
    dict(primary=TABLE.replace("\t5\n", "\t4\n")),
    dict(primary=TABLE.replace("\tA\t", "\tA C\t")),
    dict(subset="unknown"), dict(exclude="A\nB"),
    dict(primary=TABLE.replace("G2", "G1")),
    dict(primary="group\tO1\tA\tB\nG\t1\t2\t1000000\n"),
])
def test_pan_handoff_refuses_ambiguous_or_incomplete_data(changes):
    with pytest.raises(ValueError):
        transfer(**changes)


def test_incomplete_rows_must_be_excluded_explicitly():
    primary = "group\tO1\tA\tB\nG1\t1\t0\t2\nG2\t0\tNA\t1\n"
    with pytest.raises(ValueError, match="G2 · A"):
        transfer(primary=primary)
    a = transfer(primary=primary, subset="G1")
    assert a.study.observed.values.tolist() == [[1, 0, 2]]
