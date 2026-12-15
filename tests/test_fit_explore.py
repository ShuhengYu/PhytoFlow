"""Orthogonal statistical and topological checks on the built-in teaching archive."""
import copy
import csv
import io
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient
from scipy.stats import pearsonr, rankdata

from phytoflow.api.app import create_app
from phytoflow.research import fit_explore, fit_review

DEMO = Path(__file__).resolve().parents[1] / "frontend" / "wgcna-example.zip"
PATH = "/api/coexpression/"


@pytest.fixture()
def demo(tmp_path):
    return fit_review.restore(DEMO.read_bytes(), tmp_path)


def test_exact_trees_and_coordinates(demo):
    assert demo["meta"]["synthetic"] is True and demo["meta"]["samples"] == 24
    assert demo["meta"]["genes"] == 180 and demo["summary"]["retained"] == 160
    assert demo["summary"]["modules"] == 4 and demo["summary"]["exported_edges"] == 650
    assert demo["summary"]["candidates"] == 90
    for name, n in (("samples", 24), ("genes", 160)):
        tree = demo["trees"][name]
        assert len(tree["merges"]) == n-1
        assert sorted(tree["order"]) == list(range(1, n+1))
        active = {-(i+1): [v] for i, v in enumerate(tree["order"])}
        for k, (x, y, height) in enumerate(tree["merges"], 1):
            assert height >= 0
            active[k] = active.pop(x) + active.pop(y)
        assert active == {n-1: list(range(1, n+1))}


def test_statistics_and_trait_selection(demo):
    original = demo["primary"]
    check = fit_explore.review(DEMO.read_bytes(), demo, "index_value")
    assert check["candidates"] == 90 and max(check["max_absolute_error"].values()) < 1e-10
    derived = fit_explore.review(DEMO.read_bytes(), demo, "B")
    assert derived["primary"] != original and demo["primary"] == original
    nodes = list(csv.DictReader(io.StringIO(derived["primary"]), delimiter="\t"))
    rows = list(csv.DictReader(io.StringIO(original), delimiter="\t"))
    for node, source in zip(nodes, rows):
        for key in ("gene_id", "module", "MM", "exported_degree", "passing_degree", "within_TOM"):
            assert source[key] == node[key]
    # Use an independent reader, raw library totals and scipy's scalar Pearson.
    import zipfile
    with zipfile.ZipFile(DEMO) as z:
        matrix = z.read("expression.tsv").decode().splitlines()
    lines = [line.split("\t") for line in matrix[1:]]
    total = np.asarray([v[1:] for v in lines], dtype=int).sum(axis=0)
    lookup = {v[0]: np.log2(1. + 1e6 * np.asarray(v[1:], float) / total) for v in lines}
    for node in nodes[::17]:
        r, p = pearsonr(lookup[node["gene_id"]], demo["scores"]["traits"]["B"])
        assert float(node["GS"]) == pytest.approx(r, abs=1.e-12)
        assert float(node["GS_pvalue"]) == pytest.approx(p, abs=1.e-12)
    ps = np.array([float(row["GS_pvalue"]) for row in nodes])
    order = np.argsort(ps)
    bh = np.minimum.accumulate((ps * len(ps)/rankdata(ps, method="max"))[order][::-1])[::-1]
    np.testing.assert_allclose(np.array([float(row["GS_padj"]) for row in nodes])[order], np.minimum(1, bh))


def test_review_detects_changed_coordinates_and_stats(demo):
    for field in ["r", "pvalue", "padj"]:
        bad = copy.deepcopy(demo)
        bad["associations"][0][field] = "0.62"
        with pytest.raises(ValueError, match="correlations"):
            fit_explore.review(DEMO.read_bytes(), bad, "B")
    bad = copy.deepcopy(demo)
    bad["scores"]["traits"]["index_value"].reverse()
    with pytest.raises(ValueError, match="correlations"):
        fit_explore.review(DEMO.read_bytes(), bad, "index_value")
    with pytest.raises(ValueError, match="Unknown trait"):
        fit_explore.review(DEMO.read_bytes(), demo, "unknown")


@pytest.mark.parametrize("merges", [
    [(-1, -1, .5), (1, -3, .8)], [(-1, -2, .5), (1, 2, .8)], [(-2, -1, .5), (1, -3, .8)],
    [(-1, -2, .9), (1, -3, .8)], [(-1, -2, .1), (1, -3, float("inf"))],
])
def test_bad_trees(merges):
    with pytest.raises(ValueError):
        fit_explore._tree([dict(left=a, right=b, height=c) for a, b, c in merges], ["x","y","z"], [1,2,3])


def test_review_api_session_and_integrity(tmp_path):
    with TestClient(create_app(tmp_path, "r"), headers={"X-PhytoFlow-Token": "r"}) as client:
        saved = client.post(PATH+"restore", content=DEMO.read_bytes()).json()
        source = PATH+"result/"+saved["id"]
        initial = client.get(source).content
        route = PATH+"review/"+saved["id"]
        assert client.post(route, json={"trait": "B"}).json()["original"] == "index_value"
        assert client.get(source).content == initial
        assert client.post(route, json={"trait": "bad"}).status_code == 422
        assert client.post(route, json={"trait": "A", "ignored": True}).status_code == 422
        assert client.post(route, content=b"X"*4100).status_code == 413
        client.post(PATH+"restore", content=DEMO.read_bytes())
        assert client.post(route, json={"trait": "A"}).status_code == 404
