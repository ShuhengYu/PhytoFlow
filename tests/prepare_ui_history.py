"""Construct *test-only* historical data in a new temporary QA workspace.

No program in this file is part of the application. These past project and
job imports exercise compatibility, not external-tool or scientific validation.
"""
from pathlib import Path
import json
import shutil
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def prepare(root):
    import pytest
    from legacy_inputs import generate_synthetic_brassicaceae_demo
    from test_gene_family import test_local_gene_family_fixture_via_api
    from phytoflow.evidence.analysis import Study
    from legacy_evidence import demonstration
    from phytoflow.evidence.report import export_project
    from legacy_evolution import simulated
    from phytoflow.evolution.report import save

    if not root.is_dir() or any(root.iterdir()) or root.is_symlink():
        raise ValueError("Use an empty temporary test directory.")
    tests = root / "legacy"
    tests.mkdir()
    shutil.copyfile(ROOT / "build/test-inputs/fit.zip", tests / "fit.zip")
    export_project(Study(*demonstration()), tests)
    save(simulated(), tests, "zip")
    paths = generate_synthetic_brassicaceae_demo(tests / "matrix")
    inputs = {k:paths[k] for k in ("sample_sheet","annotation_table","counts_matrix")}
    (tests / "inputs.json").write_text(json.dumps(inputs), encoding="utf8")
    for _ in range(2):
        with pytest.MonkeyPatch.context() as patch:
            test_local_gene_family_fixture_via_api(root, patch)
    states = list((root / "jobs").glob("*/job_state.json"))
    assert len(states) == 2
    for i, f in enumerate(states):
        record = json.loads(f.read_bytes())
        assert record["status"] == "completed" and record["summary_metrics"]["family_members"] == 24
        record["config"].update(input_type="demo", job_name=f"WRKY archived UI fixture {i+1}")
        f.write_text(json.dumps(record,ensure_ascii=False), encoding="utf8")


if __name__ == "__main__":
    destination = Path(sys.argv[1]).resolve()
    if "--native" in sys.argv[2:]:
        import subprocess
        destination.mkdir(parents=True,exist_ok=False)
    prepare(destination)
    if "--native" in sys.argv[2:]:
        legacy = destination / "legacy"
        panel = subprocess.check_output(
            ["node", "-p", "JSON.stringify(require('./scripts/ui_fixtures.cjs').example('panfamily'))"],
            cwd=ROOT,
        )
        (legacy / "panel.json").write_bytes(panel)
