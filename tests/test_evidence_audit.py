"""The portable project audit must work with only an isolated Python interpreter."""

import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import zipfile

import pytest

from phytoflow.evidence.analysis import Inputs, Settings, Study
from phytoflow.evidence.demo import demonstration
from phytoflow.evidence.inputs import parse_source
from phytoflow.evidence.report import export_project
from phytoflow.evidence.view import View
from scripts.audit_evidence import audit


@pytest.fixture(scope="module")
def example(tmp_path_factory):
    return export_project(Study(*demonstration()), tmp_path_factory.mktemp("audit"), View())


def test_isolated_interpreter_can_recount_project(example, tmp_path):
    script = Path(__file__).resolve().parents[1] / "scripts" / "audit_evidence.py"
    result = subprocess.run([sys.executable, "-I", "-S", str(script), str(example)], cwd=tmp_path,
                            text=True, capture_output=True, check=True)
    data = json.loads(result.stdout)
    assert data["status"] == "PASS"
    assert (data["rows"], data["common_tested"], data["union"], data["shared"]) == (36, 32, 29, 8)
    assert (data["omitted"], data["opposing"], data["heat_values_per_table"]) == (4, 2, 60)
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("n", [1, 2])
def test_audit_literal_ids_and_exact_cutoffs_without_matrix(n, tmp_path):
    header = "gene_id\tlog2FoldChange\tpadj\n"
    a = "NA\t1\t.049999999999999996\n001\t1\t.05\n=1\t-1\t.001\na\tNA\tNA\n"
    b = "NA\t-1\t0\nA\t1\t.01\n001\t.9999999999999999\t.001\n"
    fits = tuple(parse_source("fit", "t.tsv", (header + x).encode()) for x in (a, b)[:n])
    study = Study(Inputs(fits), Settings(labels=["a", "b"][:n]))
    info = audit(export_project(study, tmp_path, View()))
    assert info["heat_rows"] == info["omitted"] == 0
    assert info["rows"] == 3 + n and info["union"] == n + 1
    assert info["shared"] == 3 - n and info["opposing"] == n - 1


@pytest.mark.parametrize(("name", "field", "value", "rehashed", "error"), [
    ("evidence.tsv", "pattern", "000", False, "SHA-256"),
    ("evidence.tsv", "pattern", "000", True, "Call mismatch"),
    ("evidence.tsv", "A_padj", "0.002", True, "Statistic mismatch"),
    ("evidence.tsv", "displayed", "True", True, "Selection mismatch"),
    ("heat_input.tsv", "Mock_1", "1.23", True, "value mismatch"),
    ("heat_row_z.tsv", "Mock_1", "1.23", True, "value mismatch"),
    ("combinations.tsv", "common", "9", True, "combination mismatch"),
    ("summary.json", "union", 30, True, "Summary count mismatch"),
])
def test_detects_inconsistent_exports_even_with_updated_manifest(
    example, tmp_path, name, field, value, rehashed, error
):
    with zipfile.ZipFile(example) as source:
        files = {k: source.read(k) for k in source.namelist()}
    if name.endswith(".json"):
        doc = json.loads(files[name])
        doc[field] = value
        files[name] = json.dumps(doc).encode()
    else:
        rows = list(csv.reader(io.StringIO(files[name].decode("utf-8-sig")), delimiter="\t"))
        rows[1][rows[0].index(field)] = value
        text = io.StringIO(newline="")
        csv.writer(text, delimiter="\t").writerows(rows)
        files[name] = text.getvalue().encode("utf-8-sig")
    if rehashed:
        files["SHA256SUMS.txt"] = "".join(
            hashlib.sha256(v).hexdigest() + "  " + k + "\n"
            for k, v in files.items() if k != "SHA256SUMS.txt"
        ).encode()
    path = tmp_path / "changed.zip"
    with zipfile.ZipFile(path, "w") as modified:
        for key, data in files.items():
            modified.writestr(key, data)
    with pytest.raises(ValueError, match=error):
        audit(path)
