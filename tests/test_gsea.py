"""Independent score calculations, chart parity, exclusion and API contracts for ranked RNA analyses."""
from itertools import combinations
import csv
import hashlib
import io
import json
import threading
import zipfile

from fastapi import FastAPI
from fastapi.testclient import TestClient
import matplotlib.pyplot as plt
import numpy as np
import pytest

from phytoflow.api.app import create_app
from phytoflow.api.rna_analysis import install_rna_analysis
from phytoflow.charts.engine import ALL_RENDERERS
from phytoflow.charts.io_parser import parse_delimited_text
from phytoflow.charts.style import publication_rc
from phytoflow.comparative import formats
from phytoflow.research import gsea
from phytoflow.research.tables import Report

RANKS = "gene_id\tmetric\nZ\t-4\nC\t1\nB\t2\nA\t3\nD\t-1\nE\t-2\n"
SETS = "set_id\tgene_id\npos\tB\nneg\tZ\npos\tA\nneg\tE\nmixed\tA\nmixed\tD\nmixed\tX\n"
DATA = dict(ranks=RANKS, sets=SETS, weight="abs", min_size=2, max_size=5, permutations=500, seed=712)
PATH = "/api/rna-analysis/gsea"


def run(**kw):
    return gsea.analyse(gsea.GseaInput(**{**DATA, **kw}), Report())


def keyed(result):
    return {row["set_id"]: row for row in result["rows"]}


def render(result, name, weight, **opts):
    selected = set(keyed(result)[name]["hit_ranks"])
    matrix = "gene_id\tmetric\thit\n" + "".join(
        f"{g}\t{v}\t{int(i in selected)}\n" for i, (g, v) in enumerate(result["ranking"], 1))
    ds = parse_delimited_text(matrix)
    with publication_rc():
        fig, st = ALL_RENDERERS["rank_enrichment"](ds.df, {k: k for k in ds.df}, {"weight": weight, **opts})
        try:
            plotted = list(csv.DictReader(io.StringIO(st["_table"]), delimiter="\t"))
            assert [p["gene_id"] for p in plotted] == [r[0] for r in result["ranking"]]
            assert [int(p["rank"]) for p in plotted if p["hit"] == "1"] == sorted(selected)
            return st
        finally:
            plt.close(fig)


@pytest.mark.parametrize("weight", ["abs", "equal"])
def test_preranked_scores_tails_normalization_bh_and_core(weight):
    result = run(weight=weight)
    rec = keyed(result)
    assert list(g for g, v in result["ranking"]) == ["A", "B", "C", "D", "E", "Z"]
    assert result["metrics"]["null_sizes"] == 1
    assert rec["mixed"]["unmatched"] == 1 and rec["mixed"]["size"] == 2
    assert rec["pos"]["ES"] == 1 and rec["pos"]["leading_ranks"] == [1, 2]
    assert rec["neg"]["ES"] == -1 and rec["neg"]["leading_ranks"] == [6, 5]
    assert rec["mixed"]["ES"] == (.75 if weight == "abs" else .5)
    for row in result["rows"]:
        assert row["NES"] == row["ES"] / row["null_mean_abs"]
        assert 0 < row["same_sign"] <= 500
        assert row["pvalue"] == (row["tail_count"] + 1) / (row["same_sign"] + 1)
    ordered = sorted(result["rows"], key=lambda r: r["pvalue"])
    for i, row in enumerate(ordered):
        bh = min([1] + [r["pvalue"] * len(ordered) / (j + 1) for j, r in enumerate(ordered) if j >= i])
        assert row["padj"] == pytest.approx(bh)


@pytest.mark.parametrize("weight", ["abs", "equal"])
def test_complete_rank_transfer_matches_chart_including_tied_input(weight):
    result = run(weight=weight, ranks=RANKS.replace("C\t1", "C\t2"))
    assert result["metrics"]["tied_scores"] == 1 and result["warnings"]
    assert [k for k, v in result["ranking"]][:3] == ["A", "B", "C"]
    st = render(result, "mixed", weight, peak_rule="first")
    row = keyed(result)["mixed"]
    assert st["ES"] == row["ES"] and st["peak_rank"] == row["peak_rank"]


def test_opposite_peaks_keep_first_for_gsea_and_keep_exact_maximum_for_old_charts():
    ranks = "gene_id\tmetric\nA\t5\nB\t4\nC\t3\nD\t2\nE\t1\n"
    result = run(weight="equal", ranks=ranks, sets="set_id\tgene_id\nS\tB\nS\tD\n")
    row = keyed(result)["S"]
    assert row["opposite_peaks"] and any("fgsea" in pair[1] for pair in result["warnings"])
    assert row["peak_rank"] == 1 and row["ES"] == pytest.approx(-1 / 3)
    assert row["leading_ranks"] == [4, 2]
    chart = render(result, "S", "equal", peak_rule="first")
    assert chart["peak_rank"] == 1 and chart["ES"] == row["ES"]
    strict = render(result, "S", "equal")
    assert strict["peak_rank"] == 4 and strict["ES"] == pytest.approx(1 / 3)
    sparse = gsea.sampled_scores(np.ones(5), np.array([[1, 3]]))
    assert sparse[0] == pytest.approx(row["ES"])


def test_near_equal_peaks_keep_the_first_value_in_permutations():
    weights = np.array([1., 1e-13, 0., 0.])
    members = np.array([0, 1])
    es, rank, _, _ = gsea.observed(weights, members)
    assert rank == 1 and es < 1
    assert gsea.sampled_scores(weights, members[None, :])[0] == es
    assert not len(gsea.sampled_scores(weights, np.array([[2, 3]])))


@pytest.mark.parametrize("n", [3, 4, 5, 6, 7, 8, 9])
@pytest.mark.parametrize("uniform", [False, True])
def test_sparse_permutations_match_independent_enumeration(n, uniform):
    weights = np.ones(n) if uniform else np.abs(np.arange(n) - n // 2)
    for size in range(1, n):
        sets = np.array(list(combinations(range(n), size)))
        expected = []
        for members in sets:
            total = sum(weights[i] for i in members)
            if total:
                walk = np.cumsum([weights[i] / total if i in members else -1 / (n - size) for i in range(n)])
                peak = next(x for x in walk if abs(x) >= max(abs(walk)) - 1e-12)
                expected.append(peak)
                assert gsea.observed(weights, members)[0] == pytest.approx(peak)
        np.testing.assert_allclose(gsea.sampled_scores(weights, sets), expected, atol=1e-12)


def test_fixed_seed_and_size_stream_do_not_depend_on_input_order():
    def reverse_lines(text):
        first, *body = text.splitlines()
        return "\n".join([first, *reversed(body)])

    first = run()
    reversed_result = run(ranks=reverse_lines(RANKS), sets=reverse_lines(SETS))
    assert reversed_result == first
    for key in ("same_sign", "tail_count", "pvalue", "NES"):
        assert keyed(run(sets=SETS + "other\tA\nother\tC\nother\tE\n"))["pos"][key] == keyed(first)["pos"][key]
    assert run(seed=33) != first


def test_zero_hit_weight_no_overlap_full_match_and_size_exclusions():
    rank = RANKS.replace("C\t1", "C\t0").replace("B\t2", "B\t0")
    sets = SETS + "zero\tB\nzero\tC\nsmall\tD\nmissing\tY\nbig\tB\nbig\tD\nbig\tC\n"
    sets += "".join(f"all\t{gene}\n" for gene in "ABCDEZ")
    result = run(ranks=rank, sets=sets, max_size=2)
    rec = keyed(result)
    assert result["metrics"]["tested"] == 3 and rec["pos"]["invalid_draws"] > 0
    for name, status in {"small": "too_small", "missing": "no_overlap", "big": "too_large",
                         "all": "all_hits", "zero": "zero_hit_weight"}.items():
        assert rec[name]["status"] == status
        assert all(rec[name][k] is None for k in ("ES", "NES", "padj", "pvalue", "same_sign", "peak_rank"))
    assert keyed(run(ranks=rank, sets=sets, weight="equal"))["zero"]["status"] == "tested"
    none = run(sets="set_id\tgene_id\nunused\tY")
    assert not none["metrics"]["tested"] and none["warnings"]


def test_one_sided_null_missing_never_fills_zero(monkeypatch):
    monkeypatch.setattr(gsea, "null_distribution", lambda *a: np.ones(500))
    result = run()
    negative = keyed(result)["neg"]
    assert negative["status"] == "no_same_sign_null"
    assert negative["same_sign"] == 0 and negative["ES"] == -1
    assert negative["NES"] is negative["pvalue"] is negative["padj"] is None
    assert result["metrics"]["tested"] == 2


@pytest.mark.parametrize("bad", [
    dict(ranks=RANKS + "B\t1"), dict(ranks=RANKS + "I\tNA"), dict(ranks=RANKS + "I\tNaN"),
    dict(ranks=RANKS + "I\t-Inf"), dict(ranks=RANKS + "I\t1e-500"), dict(ranks=RANKS + "I\t1e20"),
    dict(ranks=RANKS + "I\t1e-9999999999999999999999999999"),
    dict(ranks="gene_id,metric\na,1\nb,1"), dict(ranks=RANKS.replace("gene_id", "ID")),
    dict(sets=SETS + "pos\tB"), dict(sets=SETS + "blank\t"), dict(sets=SETS + "NA\tE"),
    dict(max_size=1), dict(min_size=0), dict(seed=True), dict(weight="signed"), dict(permutations=11),
    dict(permutations=100000), dict(command="unused"), dict(sets="set_id\tgene_id\n")
])
def test_rejects_ambiguous_unbounded_or_invalid_inputs(bad):
    with pytest.raises(ValueError):
        run(**bad)


def test_size_budget_checked_before_sampling(monkeypatch):
    ranks = "gene_id,metric\n" + "".join(f"g{i},{i}\n" for i in range(80))
    sets = "set_id,gene_id\n" + "".join(f"S{q},g{i}\n" for q in range(3, 21) for i in range(q))
    monkeypatch.setattr(gsea, "null_distribution", lambda *a: pytest.fail("unchecked allocation"))
    with pytest.raises(ValueError, match="budget"):
        run(ranks=ranks, sets=sets, max_size=60, permutations=65536)


@pytest.mark.parametrize("kind,good,bad,count", [
    ("gsea_ranks", RANKS, "A\t4", 6),
    ("gsea_sets", SETS, "mixed\tX", 7),
    ("rna_design", "sample_id\tcondition\ttime\ns1\tC\t0\n", "s2\tT\tnan", 1),
    ("rna_design", "sample_id\tcondition\tbatch\ns1\tC\tB\n", "s1\tT\tB", 1),
])
def test_registry_reuses_content_validation(kind, good, bad, count):
    checked = formats.check(kind, good)
    assert checked["records"] == count and checked["scope"] == "format_only"
    if kind == "rna_design":
        assert checked["conditions"] == ["C"]
    with pytest.raises(ValueError):
        formats.check(kind, good + bad)


def test_authenticated_preview_full_export_and_untrusted_identifiers(tmp_path):
    secret = "local-session"
    body = {**DATA, "sets": SETS.replace("pos", "=formula")}
    app = create_app(data_dir=tmp_path, api_token=secret)
    with TestClient(app) as client:
        assert client.post(PATH, json=body).status_code == 401
        client.headers.update({"X-PhytoFlow-Token": secret})
        preview = client.post(PATH, json=body)
        assert preview.status_code == 200 and preview.headers["cache-control"] == "no-store"
        result = preview.json()
        assert keyed(result)["=formula"]["ES"] == 1
        assert result["input_sha256"]["sets"] == hashlib.sha256(body["sets"].encode()).hexdigest()
        response = client.post(PATH + "?export=true", json=body)
        assert response.headers["content-type"] == "application/zip"
        with zipfile.ZipFile(io.BytesIO(response.content)) as z:
            meta = json.loads(z.read("manifest.json"))
            assert meta["parameters"] == result["parameters"] and meta["metrics"] == result["metrics"]
            assert json.loads(z.read("inputs.json")) == body
            assert set(meta["sha256"]) | {"manifest.json"} == set(z.namelist())
            assert all(hashlib.sha256(z.read(p)).hexdigest() == v for p, v in meta["sha256"].items())
            assert b"'=formula" in z.read("leading_edge.tsv")
            assert b"mixed\tX" in z.read("unmatched.tsv")
            assert b"same_sign" in z.read("gsea.tsv")
        native = client.post(PATH + "?export=true&native=true", json=body)
        assert native.status_code == 200
        bridge = native.json()
        assert bridge["format"] == "zip" and bridge["name"] == "PhytoFlow_gsea.zip"
        dest = app.state.chart_manager.resolve_render_file(bridge["render_id"], "zip")
        assert dest is not None and dest.name == bridge["name"]
        with zipfile.ZipFile(dest) as z:
            assert json.loads(z.read("inputs.json")) == body
        assert client.post(PATH, json={**body, "weight": "other"}).status_code == 422
        assert client.get(PATH).status_code == 405


def test_limit_busy_and_recovery():
    app = FastAPI()
    slot = threading.BoundedSemaphore(1)
    install_rna_analysis(app, slot, 4096)
    with TestClient(app) as client:
        with slot:
            assert client.post(PATH, json=DATA).status_code == 429
        assert client.post(PATH, content=b"X" * 4097).status_code == 413
        assert client.post(PATH, content=b"{").status_code == 422
        assert client.post(PATH, content=b"").status_code == 400
        assert client.post(PATH, json=DATA).status_code == 200
