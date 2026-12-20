"""Inference handoffs. No external binaries, GUI, network or private data required."""

import io
import json
import zipfile

import numpy as np
import pytest

from phytoflow.evolution import jobs, report, worker
from phytoflow.evolution.figures import draw
from phytoflow.evolution.mcmc import diagnose, read
from phytoflow.evolution.models import Project, View
from phytoflow.evolution.study import Study


def test_multilocus_matrix_preserves_order_and_balanced_partitions(tmp_path):
    f = tmp_path / "seq.tsv"
    f.write_text("locus\ttaxon\tsequence\nb\tB\tU-G\nb\tA\tGTN\na\tA\tCG\na\tB\tTC\nb\tC\tACN\na\tC\tAT\n")
    ids, n, k = worker.dna_matrix(f, tmp_path)
    assert (ids, n, k) == (["B", "A", "C"], 5, 2)
    assert (tmp_path / "matrix.phy").read_text() == "3 5\nB  T-GTC\nA  GTNCG\nC  ACNAT\n"
    assert "charset L2 = 4-5;" in (tmp_path / "partitions.nex").read_text()
    assert "L1\tb\t1\t3" in (tmp_path / "loci.tsv").read_text()


@pytest.mark.parametrize(
    "raw", ["3 4\nA  GCTT\nB  GG-T\nC  CCTC\n", ">A description\nGC\nTT\n>B\nGG-T\n>C\nCCTC\n"]
)
def test_pre_aligned_fasta_and_phy(tmp_path, raw):
    f = tmp_path / "input"
    f.write_text(raw)
    assert worker.dna_matrix(f, tmp_path) == (["A", "B", "C"], 4, 1)
    assert "B  GG-T" in (tmp_path / "matrix.phy").read_text()


@pytest.mark.parametrize(
    "raw",
    [
        "3 3\nA ACT\nB ACT\nB TCA\n",
        "3 3\nA ACT\nB ACT\nC CT\n",
        ">X\n---\n>B\nGCT\n>C\nACT",
        "locus\ttaxon\tsequence\na\tX\tACT\na\tY\tACT\na\tZ\tTAC\nb\tZ\tGCT",
        ">A\nXX\n>B\nGT\n>C\nTC\n",
        ">A\nGT\n>a\nGT\n>C\nTC\n",
        ">AA\nGCT\n>B\nAC\n>C\nAA",
    ],
)
def test_invalid_dna_is_not_padded_or_guessed(tmp_path, raw):
    src = tmp_path / "seq"
    src.write_text(raw)
    with pytest.raises(ValueError):
        worker.dna_matrix(src, tmp_path)


def test_rank_diagnostics_against_independent_arviz_stats_1_3_3():
    x = np.random.default_rng(5784).normal(size=(2, 200))
    expected = [1.002816472509699, 357.9681276440102, 334.03023875389283]
    r = diagnose(x)
    assert [r[k] for k in ("rhat", "bulk", "tail")] == pytest.approx(expected, rel=1e-9)
    assert r["review"]
    x[1] += 1
    r = diagnose(x)
    assert [r[k] for k in ("rhat", "bulk", "tail")] == pytest.approx(
        [1.1618083927942766, 9.68211325671774, 120.55506749958735], rel=1e-9
    )
    assert diagnose(np.ones((2, 200))) == dict(rhat=None, bulk=None, tail=None, review=True)
    assert not diagnose(np.random.default_rng(523).normal(size=(2, 8000)))["review"]


def dated_job(same=False, numbered=None, prior=False, copied=False):
    rng = np.random.default_rng(4123)

    def chain():
        return (
            "Gen\tt_n4\tt_n5\tlnL\n1\t1\t1\t-10\n"
            + "".join(f"{i * 2}\t{rng.normal(2, 0.07):.8f}\t{rng.normal(1, 0.1):.8f}\t-2\n" for i in range(1, 801))
        ).encode()

    a = chain()
    outputs = {
        "chain1_FigTree.tre": b"((A:1,B:1):1,O:2);",
        "chain1_mcmc.txt": a,
        "chain2_mcmc.txt": a if same else chain(),
    }
    if numbered:
        outputs["paml_nodes.nwk"] = numbered
    if prior:
        outputs.update({"prior1_mcmc.txt": a if copied else chain(), "prior2_mcmc.txt": chain()})
    info = dict(
        schema="phytoflow.analysis/1",
        engine="dates",
        parameters={"thin": 2, "samples": 800},
        stats={"time_parameters": 2, "rhat_flagged": 0},
        notes=[],
        outputs={k: report.digest(v) for k, v in outputs.items()},
    )
    if prior:
        info["parameters"]["prior_check"] = True
    if numbered:
        info["stats"]["numbered_tree"] = 1
    f = io.BytesIO()
    with zipfile.ZipFile(f, "w") as z:
        z.writestr("result.json", json.dumps(info))
        for k, v in outputs.items():
            z.writestr("outputs/" + k, v)
    raw = f.getvalue()
    meta, data = jobs.extract_result(raw)
    fields = {k: k for k in data}
    receipt = dict(
        **meta, outputs={k: report.digest(v.data) for k, v in data.items()}, job_sha256=report.digest(raw)
    )
    return Project(**fields, receipts=[receipt]), data


def test_full_trace_integrity_and_independent_replay(tmp_path):
    project, src = dated_job()
    s = Study(project, src).analyse(View(chart="chains", outgroups=["O"]))
    assert s.study.diagnostics.flags == 0 and s.view.chart == "chains"
    assert s.study.diagnostics.n == 800 and s.view.parameter == "t_n4"
    assert "time-trace" in [item[0] for item in draw(s).targets]
    assert "MCMCTree" in draw(s).svg()
    raw = report.save(s, tmp_path, "zip").read_bytes()
    restored = report.restore(raw)
    assert restored.summary() == s.summary()
    assert dict(report.results(restored))["mcmc_diagnostics.tsv"] == report.save(s, tmp_path, "table").read_bytes()
    with pytest.raises(ValueError, match="matching chains"):
        Study(project, {**src, "chain2": src["chain1"]})
    with pytest.raises(ValueError, match="generation spacing"):
        read(src["chain1"].data, 800, 3)


def test_identical_chains_are_flagged_even_with_small_rhat():
    project, src = dated_job(same=True)
    s = Study(project, src).analyse()
    assert s.study.diagnostics.same and "mcmc_review" in s.warnings
    assert "CHECK IDENTICAL" in draw(s, "chains").svg()


def test_orthofinder_hog_and_counts_are_verified_before_taxon_selection():
    hog = "HOG\tOG\tGene Tree Parent Clade\tA\tB\tO\nN0.HOG0001\tOG1\t-\tA.a, A.b\t\tO.a\nN0.HOG0002\tOG2\t-\t\t\tO.b\n"
    cnt = "Orthogroup\tA\tB\tO\tTotal\nN0.HOG0001\t2\t0\t1\t3\nN0.HOG0002\t0\t0\t1\t1\n"
    from phytoflow.evolution.study import Source

    tree = Source("t", b"((A:1,B:1):1,O:2);")
    req = jobs.Task(engine="cafe", scale=1, outgroups=["O"], inputs={"families.tsv": "f", "time.nwk": "t"})
    for data, layout in ((hog, "N0"), (cnt, "GeneCount")):
        task, files = jobs.prepare(req, {"f": Source("f", data.encode()), "t": tree}.get)
        assert task["selection"]["zero_rows_removed"] == 1
        assert task["selection"]["matrix_type"] == layout
        assert files["families.tsv"] == b"Desc\tFamily ID\tA\tB\n(null)\tN0.HOG0001\t2\t0\n"
    for raw in [
        hog.replace("O.b", "O.a"),
        hog.replace("N0.", "N1."),
        hog.replace("A.b", "A.a"),
        cnt.replace("\t3\n", "\t2\n"),
        cnt.replace("\t2\t", "\t-1\t"),
    ]:
        with pytest.raises(ValueError):
            worker.family_counts(io.StringIO(raw), io.StringIO())


def test_family_tests_adjust_before_filtering_and_verify_every_parent_child_pair():
    from phytoflow.evolution.study import Source

    def source(**overrides):
        data = dict(
            tree="((A:1,B:1):1,O:2);",
            report="(O<3>,(A<1>,B<2>)<4>)<5>;",
            cafe="Taxon_ID\tIncrease\tDecrease\nA<1>\t1\t0\nB<2>\t0\t1\n",
            changes="FamilyID\tA<1>\tB<2>\t<4>\tO<3>\t<5>\nF1\t2\t0\t0\t0\t0\nF2\t0\t-1\t0\t0\t0\n",
            counts="FamilyID\t<4>\t<5>\tB<2>\tO<3>\tA<1>\nF2\t2\t2\t1\t2\t2\nF1\t1\t1\t1\t1\t3\n",
            tests="#FamilyID\tpvalue\tSignificant at 0.05\nF2\t0.04\ty\nF1\t0.01\ty\n",
        )
        data.update(overrides)
        return Study(Project(**{k: k for k in data}), {k: Source(k, v.encode()) for k, v in data.items()})

    study = source()
    matrix = study.matrix
    assert matrix.adjusted == [0.02, 0.04]
    assert matrix.page("A", sign="gain", bh_only=True)["rows"] == [
        dict(family="F1", change=2, parent=1, child=3, p=0.01, adjusted=0.02)
    ]
    view = study.analyse(View(family="F2"))
    assert view.copy_counts["B"] == 1 and view.trajectory["B"] == -1
    assert view.summary()["observed_page"] == 1 and view.copies.data.kind == "CAFE5 counts"
    assert view.copies.data.linked == {"F1", "F2"}
    observed = "Orthogroup\tO\tA\tB\nF2\t2\t2\t1\nF3\t3\t5\t0\n"
    assert source(orthogroups=observed).observed.linked == {"F2"}
    with pytest.raises(ValueError, match="Conflicting observed"):
        source(orthogroups=observed.replace("F2\t2", "F2\t4"))
    assert view.summary()["bh_families"] == 2
    assert dict(report.results(view))["family_tests.tsv"]
    for key, value in [
        ("counts", study.sources["counts"].data.decode().replace("\t3\n", "\t2\n")),
        ("tests", "#FamilyID\tpvalue\nF2\t0.04\n"),
        ("tests", "#FamilyID\tpvalue\nF2\t1.5\nF1\t0.1\n"),
    ]:
        with pytest.raises(ValueError):
            source(**{key: value})


def test_calibration_authoring_keeps_nested_outgroups_and_scales_units_explicitly():
    from phytoflow.evolution.models import Calibration
    from phytoflow.evolution.study import Source

    raw = b"[&U] (A:1,B:3,(C:4,(O1:6,O2:8)82:1)91:2);"
    root = Calibration(clade="A|B|C|O1|O2", lower=55, upper=65, source="simulation")
    crown = Calibration(clade="A|B|C", lower=23, upper=26, source="simulation 2")
    task = jobs.Task(
        engine="dates",
        scale=100,
        root_on=["O2"],
        outgroups=["O1", "O2"],
        calibrations=[root, crown],
        inputs={"calibrated.tre": "tree", "aligned.phy": "seq"},
    )
    cfg, data = jobs.prepare(task, {"tree": Source("tree", raw), "seq": Source("seq", b"example")}.get)
    assert cfg["selection"]["tree_sha256"] == report.digest(raw)
    assert cfg["selection"]["outgroups"] == ["O1", "O2"]
    tree = data["calibrated.tre"].decode()
    assert tree.startswith("5 1\n") and tree.endswith("'B(0.55,0.65)';\n")
    assert "B(0.23,0.26)" in tree and "O1" in tree and "O2" in tree and "82" not in tree
    for change in (
        {"outgroups": ["O1"]},
        {"scale": None},
        {"calibrations": [crown]},
        {"calibrations": [root, root]},
        {"calibrations": [root, Calibration(clade="A|B", lower=65, upper=68, source="impossible")]},
    ):
        with pytest.raises(ValueError):
            jobs.calibrated_tree(raw, task.model_copy(update=change))


def test_unrooted_likelihood_receipt_requires_explicit_root():
    from phytoflow.evolution.study import Source

    data = b"(A:1,B:1,(O1:1,O2:1)98/100:0);"
    receipt = dict(
        engine="ml",
        parameters={"supports": True},
        stats={},
        notes=[],
        outputs={"tree": report.digest(data)},
        job_sha256="b" * 64,
    )
    cfg = Project(tree="tree", receipts=[receipt])
    with pytest.raises(ValueError, match="rooting split"):
        Study(cfg, {"tree": Source("ml.treefile", data)})
    cfg.root_on = ["O2"]
    analysis = Study(cfg, {"tree": Source("ml.treefile", data)}).analyse(View(outgroups=["O1", "O2"]))
    assert analysis.ingroup.key == "A|B"


def test_prior_posterior_age_map_and_replay(tmp_path):
    raw = "((1_A, 2_B) 5 , 3_O) 4 ;"
    assert worker.paml_node_ids(io.StringIO("Species tree for FigTree.  Branch lengths\n" + raw + "\n")) == raw
    assert not worker.paml_node_ids(io.StringIO(raw + "\n"))
    p, src = dated_job(numbered=raw.encode(), prior=True)
    s = Study(p, src).analyse(View(chart="chains", outgroups=["O"], prior_clock=True))
    assert s.study.diagnostics.rows["t_n5"]["clade"] == "A|B"
    assert s.study.prior.rows["t_n4"]["clade"] == "A|B|O"
    assert s.study.prior.n == s.study.diagnostics.n == 800
    assert s.study.prior.rows["t_n4"]["quantiles"] != s.study.diagnostics.rows["t_n4"]["quantiles"]
    svg = draw(s).svg()
    assert "prior only" in svg and "Effective prior" in svg and "Posterior" in svg
    r = dict(report.results(s))
    assert r["prior_diagnostics.tsv"] == report.save(s, tmp_path, "table").read_bytes()
    assert len(r["node_time_intervals.tsv"].splitlines()) == 9
    again = report.restore(report.save(s, tmp_path, "zip").read_bytes())
    assert again.summary() == s.summary()
    assert again.view.prior_clock
    omitted = p.model_copy(update={"prior1": "", "prior2": ""})
    reduced = Study(omitted, src).analyse(View(chart="chains", prior_clock=True))
    assert not reduced.view.prior_clock and "prior_omitted" in reduced.warnings


@pytest.mark.parametrize(
    "wrong",
    [
        b"((1_A,2_O)5,3_B)4;",
        b"((1_A,2_B)4,3_O)5;",
        b"((1_A,2_B)5,1_O)4;",
        b"((1_A,2_B)9,3_O)4;",
        b"((1_A,2_B)5,3_O)5;",
        b"((1_A,2_B)5,3_X)4;",
    ],
)
def test_never_guess_paml_mapping(wrong):
    p, src = dated_job(numbered=wrong)
    with pytest.raises(ValueError):
        Study(p, src)


def test_reject_duplicated_prior_or_partial_packet():
    p, src = dated_job(prior=True, copied=True)
    with pytest.raises(ValueError, match="duplicates"):
        Study(p, src)
    with pytest.raises(ValueError, match="prior-only"):
        Study(p.model_copy(update={"prior1": ""}), src)
    with pytest.raises(ValueError, match="posterior"):
        Study(p.model_copy(update={"chain2": ""}), src)
