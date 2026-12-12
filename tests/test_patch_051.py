"""Scientific and execution contracts added after the v0.5.0 review."""
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pandas as pd
import pytest

from phytoflow.charts.engine import auto_map_columns
from phytoflow.charts.io_parser import parse_delimited_text
from phytoflow.charts.specs import CHART_SPEC_MAP
from phytoflow.charts.renderers_omics import _validate_sig_column
from phytoflow.config import ServerProfile
from phytoflow.core import worker_contract as wc
from phytoflow.core.gene_family import extract_plant_proteome_and_structures
from phytoflow.core.gf_report_builder import plot_linked_expression_heatmap
from phytoflow.core.local_engine import run_hypergeometric_enrichment, run_local_rnaseq_job
from phytoflow.core.models import JobConfig
from phytoflow.core.preflight import _parse_gff_attrs, normalize_plant_gene_id
from phytoflow.core.remote_ssh import download_directory


@pytest.mark.parametrize("record", [
    "g,1", "g,1,1,1", "g,1,-0.4", "g,1,0.4", "g,1,NaN", "g,1,inf",
    "g,0,1", "g,1,2\ng,2,1", ",1,2", "g,1,2147483648",
])
def test_bad_counts(tmp_path, record):
    p = tmp_path / "counts"
    p.write_text("gene_id,A,B\n" + record)
    with pytest.raises(ValueError):
        wc.read_counts(p, ["A", "B"])


def test_matrix_and_group_bijection(tmp_path):
    p = tmp_path / "m"
    p.write_text("gene_id,A,B,C\ng,1,2,3")
    with pytest.raises(ValueError):
        wc.read_counts(p, ["A", "B"])
    for names, groups in ((["A", "A"], ["c", "t"]), (["A", "B"], ["c", "c"])):
        with pytest.raises(ValueError):
            wc.validate_samples(names, groups, "c", "t")
    with pytest.raises(ValueError):
        wc.validate_samples(["A", "B"], ["c", "c"], "c", "c")


def test_scaled_abundance():
    x = {"a": {"s": 4}, "b": {"s": 6}}
    wc.scaled_tpm(x, {"a": {"s": 400}, "b": {"s": 100}}, ["s"])
    assert [r["s"] for r in x.values()] == [8, 2]


def test_fourth_pair_rejected(tmp_path):
    lines = ["sample,condition,fastq_1,fastq_2"]
    for i in range(4):
        a, b = tmp_path / f"{i}_R1.fq", tmp_path / f"{i}_R2.fq"
        a.write_text("@x/1\nACGT\n+\nIIII\n")
        b.write_text("@x/2\nACGT\n+\nIIII\n" if i < 3 else "")
        lines.append(f"S{i},{'Control' if i < 2 else 'Treatment'},{a},{b}")
    sheet = tmp_path / "samples.csv"
    sheet.write_text("\n".join(lines))
    cfg = JobConfig(job_name="guard", input_type="fastq", sample_sheet=str(sheet))
    with pytest.raises((RuntimeError, ValueError), match="S3|mate"):
        run_local_rnaseq_job(job_id="test", config=cfg, work_dir=tmp_path, log=lambda *_: None, on_step=lambda *_: None)


@pytest.mark.parametrize("methods", [
    {"de_method": "deseq2"}, {"aligner": "salmon"}, {"auto_clean_gff": False},
    {"plugin_id": "plant-gene-family", "tree_method": "iqtree"},
    {"plugin_id": "plant-gene-family", "seed_protein_fasta": "abc.fa"},
])
def test_reject_unsupported_local_methods(methods):
    with pytest.raises(RuntimeError):
        JobConfig(job_name="no", input_type="fastq", **methods).validate_methods()


GFF = ("A\t.\tmRNA\t1\t100\t.\t+\t.\tID=t;Parent=g;exons=3;model_size=94\n"
       "A\t.\tCDS\t6\t80\t.\t+\t0\tParent=t\n"
       "A\t.\tfive_prime_UTR\t1\t5\t.\t+\t.\tParent=t\n"
       "A\t.\tthree_prime_UTR\t90\t100\t.\t+\t.\tParent=t\n")


def test_m1_remote_and_m2_local_exon_union(tmp_path):
    genome, gff = tmp_path / "g.fa", tmp_path / "g.gff"
    genome.write_text(">A\n" + "A"*100 + "\n")
    gff.write_text(GFF)
    script = Path("plugins/plant-rnaseq/scripts/run_rnaseq_remote.py")
    spec = importlib.util.spec_from_file_location("rna", script)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    gtf, _, _, lens = mod.clean_gff_and_extract_transcripts(genome, gff, tmp_path / "rna")
    info = extract_plant_proteome_and_structures(genome, gff, tmp_path / "family")["genes"]["g"]
    intervals = [tuple(map(int, l.split("\t")[3:5])) for l in gtf.read_text().splitlines()]
    assert intervals == info["exon_intervals"] == [(1, 80), (90, 100)]
    assert lens == {"g": 91}
    assert info["exon_source"] == "cds_utr_union"
    assert info["metadata_conflicts"] == "exons,model_size"


@pytest.mark.parametrize("extra", [
    "B\t.\texon\t1\t100\t.\t+\t.", "A\t.\texon\t1\t100\t.\t-\t.",
    "A\t.\texon\t1\t99\t.\t+\t.", "A\t.\texon\t0\t100\t.\t+\t.",
])
def test_mixed_gff_rejected(extra):
    with pytest.raises(ValueError):
        wc.parse_models((GFF + extra + "\tParent=t").splitlines(), {"A": range(100), "B": range(100)},
                        _parse_gff_attrs, normalize_plant_gene_id)


@pytest.mark.parametrize("col", ["unadj_p", "not_padj", "log10_FDR", "pvalue"])
def test_no_raw_p_inference(col):
    df = pd.DataFrame({"gene": ["g", "h"], "log2FC": [1, 2], col: [.01, .2]})
    parsed = parse_delimited_text(df.to_csv(sep="\t", index=False), filename="p.tsv")
    assert not auto_map_columns(CHART_SPEC_MAP["volcano_plot"], parsed).get("padj")
    with pytest.raises(ValueError):
        _validate_sig_column(df, col, "padj")


def test_term_metadata_and_zero_hit_universe(tmp_path):
    p = tmp_path / "terms"
    p.write_text("gene_id\tterm_id\tterm_name\na\t1\tX\nb\t2\tY\nc\t3\tZ\n")
    df = run_hypergeometric_enrichment(["a"], ["a", "b"], p, all_terms=True)
    assert sorted(df["count"]) == [0, 1] and set(df["M"]) == {2}
    p.write_text(p.read_text() + "a\t2\tZ\n")
    with pytest.raises(ValueError):
        run_hypergeometric_enrichment(["a"], ["a"], p)


def test_link_thresholds_and_no_match(tmp_path):
    m, d = tmp_path / "tpm", tmp_path / "deg"
    m.write_text("gene_id\tA\tB\ng\t0\t1\n")
    d.write_text("gene_id\tpadj\tlog2FoldChange\ng\t0.07\t0.99996\n")
    (tmp_path / "reproducibility_bundle.json").write_text(json.dumps(
        {"parameters": {"log2fc_threshold": 0.5, "padj_threshold": 0.1}}))
    mem = pd.DataFrame({"gene_id": ["g"], "family_name": ["x"]})
    for genes in (["h"], ["g", "h"]):
        _, stats = plot_linked_expression_heatmap(m, d, {}, mem, genes, tmp_path / "p")
        assert stats["linked"] == ("g" in genes)
        assert stats["unmatched_genes"] == 1
        if stats["linked"]:
            assert stats["family_deg_up"] == 1


def test_failed_download_preserves_good_copy(tmp_path):
    old = tmp_path / "results"
    old.mkdir()
    (old / "keep").write_text("original")
    profile = ServerProfile(id="test", name="test", host="example.org", user="user")
    with patch("phytoflow.core.remote_ssh.subprocess.run", return_value=SimpleNamespace(returncode=1, stderr="lost")):
        with pytest.raises(RuntimeError):
            download_directory(profile, "/data/results", tmp_path)
    assert (old / "keep").read_text() == "original"


@pytest.mark.parametrize("version,missing", [
    ("0.5.1", False), ("0.5.1", True), ("0.5.2", True), ("0.10.0", True)
])
def test_manifest_rejects_corrupt_results(tmp_path, version, missing):
    def corrupt(args, **kwargs):
        incoming = Path(args[-1]) / "results"
        incoming.mkdir()
        (incoming / "reproducibility_bundle.json").write_text(json.dumps({"app_version": version}))
        if missing:
            return SimpleNamespace(returncode=0)
        data = incoming / "deg_results.tsv"
        data.write_text("complete")
        wc.write_result_manifest(incoming)
        data.write_text("partial")
        return SimpleNamespace(returncode=0)

    old = tmp_path / "results"
    old.mkdir()
    (old / "keep").write_text("previous")
    profile = ServerProfile(id="test", name="test", host="example.org", user="user")
    with patch("phytoflow.core.remote_ssh.subprocess.run", side_effect=corrupt):
        with pytest.raises(RuntimeError, match="manifest"):
            download_directory(profile, "/data/results", tmp_path)
    assert (old / "keep").read_text() == "previous"


def test_upload_only_sheet_libraries(tmp_path):
    from phytoflow.core.job_manager import stage_rna_upload
    for f in ("a", "b", "unrelated", "ref", "gff"):
        (tmp_path / f).touch()
    s = tmp_path / "samples.csv"
    s.write_text("sample,condition,fastq_1\n001,Control,a\n002,Treatment,b\n")
    cfg = JobConfig(job_name="uploads", input_type="fastq", execution_mode="remote_ssh",
                    sample_sheet=str(s), genome_fasta=str(tmp_path/"ref"), annotation_gff=str(tmp_path/"gff"))
    paths, files, texts = {}, {}, {}
    stage_rna_upload(cfg, "/tmp/job", paths, files, texts)
    assert {p.name for p in files.values()} == {"a","b","ref","gff"}
    assert "001,Control,/tmp/job/inputs/fastq/0/fastq_1/a" in texts["inputs/samples.csv"]


def test_raw_request_rejected_before_creating_a_job(tmp_path):
    from fastapi.testclient import TestClient
    from phytoflow.api.app import create_app
    client = TestClient(create_app(data_dir=tmp_path))
    res = client.post("/api/jobs", json={"job_name":"invalid", "input_type":"matrix", "de_method":"edger"})
    assert res.status_code == 422 and not list((tmp_path/"jobs").glob("*/job_state.json"))


def test_threshold_boundary_preserved(tmp_path):
    from phytoflow.core.report_builder import build_all_plots_and_report
    genes = ["below", "negative", "equal", "fdr_equal"]
    pd.DataFrame({"gene_id": genes, "padj": [.001,.001,.001,.05], "baseMean": [9.9996]*4,
                  "log2FoldChange": [.99996, -.99996, 1, 2]}).to_csv(
        tmp_path/"deg_results.tsv",sep="\t",index=False)
    pd.DataFrame({"gene_id":genes, "a":[1,2,3,4], "b":[3,4,1,2]}).to_csv(
        tmp_path/"counts_matrix.tsv",sep="\t",index=False)
    info = build_all_plots_and_report(tmp_path, "thresholds", "demo", {"a":"A","b":"B"}, "A","B")
    assert info["counts"] == {"up":1,"down":0}


def test_frozen_receipts():
    d = Path("docs/review_v0.5.1")
    v, r, w = [json.loads((d/f).read_text(encoding="utf8")) for f in
               ("validation.json","replay.json","worker_checks.json")]
    assert len(v["de"]) == 9 and len(r) == 13
    for k, row in v["de"].items():
        assert row["up"]+row["down"] == row["sig"] == r[k]["DEGs"]
        assert r[k]["same_de_bytes"] and r[k]["de_sha256"] == v["refit"]["jobs"][k]["de_sha256"]
        if k + "-raw" in r:
            assert row["raw"] == r[k+"-raw"]["DEGs"]
    assert r["e75a3e"]["same_go_bytes"] and r["e75a3e"]["significant"] == v["ora"]["ok"]["sig"]
    for k in ("7c7a66","c7b73b"):
        for h in ("counts_sha256","de_sha256"):
            assert w[k][h] == v["refit"]["jobs"][k][h]
    assert w["4455d5"]["same_members"] and w["4455d5"]["new_mismatch"] == 0
    for p in v["compare"]:
        total = sum(v["de"][p[x]]["sig"] for x in ("a","b"))
        assert total == p["shared"]+p["union"]
        assert p["j"] == pytest.approx(p["shared"]/p["union"])


def test_gene_id_fidelity_and_round_trip(tmp_path):
    from phytoflow.core.de_table import read_de_table, significant
    path = tmp_path / "genes.tsv"
    path.write_text("gene_id\tlog2FoldChange\tpadj\n001\t0.9999999999999999\t0.01\n"
                    "NA\t1\t0.01\n002\t-1\t\n003\t0\t0.01\n")
    df = read_de_table(path)
    assert list(df.gene_id) == ["001","NA","002","003"]
    assert list(df[significant(df, 1, .05)].gene_id) == ["NA"]
    assert list(df[significant(df, 0, .05)].gene_id) == ["001","NA"]


def test_no_network_retry_after_ambiguous_launch():
    from subprocess import TimeoutExpired
    from phytoflow.core.remote_ssh import launch_detached_remote_pipeline
    profile = ServerProfile(id="test", name="test", host="example.org", user="user")
    with patch("phytoflow.core.remote_ssh.run_ssh_command", side_effect=[
        TimeoutExpired("launcher", 60), (0, "7859\n", "")
    ]) as run:
        assert launch_detached_remote_pipeline(profile, "/tmp/demo", "worker.py","cfg.json") == 7859
        assert run.call_count == 2
        assert run.call_args_list[0].kwargs["retries"] == 1
        assert run.call_args_list[1].args[1] == "cat /tmp/demo/runner.pid"
