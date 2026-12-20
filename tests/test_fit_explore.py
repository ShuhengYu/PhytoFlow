"""Orthogonal statistical and topological checks on the historical teaching archive."""
import copy
import csv
import hashlib
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient
from scipy.stats import pearsonr, rankdata

from phytoflow.api.app import create_app
from phytoflow.research import fit_explore, fit_review

DEMO = Path(__file__).resolve().parents[1] / "build/test-inputs/fit.zip"
PATH = "/api/coexpression/"


@pytest.fixture()
def demo(tmp_path):
    return fit_review.restore(DEMO.read_bytes(), tmp_path)


@pytest.mark.parametrize("version, valid", [("0.9.0a1", True), ("99.0.0", False)])
def test_versioned_network_restore(tmp_path, version, valid):
    """A recognised earlier archive keeps its source identity and all input checks."""
    with zipfile.ZipFile(DEMO) as source:
        files = {key: source.read(key) for key in source.namelist()}
    meta = json.loads(files["manifest.json"])
    meta["version"] = version
    files["manifest.json"] = json.dumps(meta).encode()
    checks = json.loads(files["checksums.json"])
    checks["manifest.json"] = hashlib.sha256(files["manifest.json"]).hexdigest()
    files["checksums.json"] = json.dumps(checks).encode()
    blob = io.BytesIO()
    with zipfile.ZipFile(blob, "w") as archive:
        for key, data in files.items():
            archive.writestr(key, data)
    if valid:
        fit_review.restore(blob.getvalue(), tmp_path)
        restored = json.loads((tmp_path / "manifest.json").read_bytes())
        assert restored["source_version"] == version
        assert restored["synthetic"] is True
    else:
        with pytest.raises(ValueError, match="Inconsistent WGCNA"):
            fit_review.restore(blob.getvalue(), tmp_path)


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


def test_gene_inspection_recovers_exact_libraries_and_validates_scope(demo):
    from zipfile import ZipFile

    data = fit_explore.GeneProfiles(DEMO.read_bytes(), demo)
    records = list(csv.DictReader(io.StringIO(demo["primary"]), delimiter="\t"))
    focal = max(records, key=lambda r: int(r["exported_degree"]))
    alternate = "B"
    gene = focal["gene_id"]
    a = data.inspect(gene, "index_value")
    assert a["passing"] >= a["exported"] >= len(a["neighbors"]) == 10
    edges = list(csv.DictReader(io.StringIO(demo["secondary"]), delimiter="\t"))
    expected = sorted([(float(r["Weight"]), r["Target"] if gene == r["Source"] else r["Source"])
                       for r in edges if gene in (r["Source"], r["Target"])], key=lambda p: (-p[0], p[1]))
    assert [(n["weight"], n["gene"]) for n in a["neighbors"]] == expected[:10]
    with ZipFile(DEMO) as z:
        rows = list(csv.reader(io.StringIO(z.read("expression.tsv").decode()), delimiter="\t"))
    counts = {r[0]: np.asarray(r[1:], dtype=int) for r in rows[1:]}
    total = np.sum(list(counts.values()), axis=0)
    assert len(counts) > demo["summary"]["retained"]
    assert rows[0][1:] == a["samples"] and len(a["conditions"]) == len(a["samples"])
    assert total.tolist() == a["libraries"] and counts[gene].tolist() == a["counts"]
    for row in [a, *a["neighbors"]]:
        y = np.log2(1. + counts[row["gene"]] * 1e6 / total)
        np.testing.assert_allclose(y, row["expression"], atol=1.e-12, rtol=0)
        assert pearsonr(a["values"], y)[0] == pytest.approx(row["GS"], abs=1.e-12)
    b = data.inspect(gene, alternate)
    assert b["fitted_trait"] == a["trait"] and b["trait"] == alternate
    assert b["GS"] == pytest.approx(pearsonr(b["values"], a["expression"])[0])
    assert b["expression"] == a["expression"] and b["MM"] == a["MM"]
    assert data.inspect(gene, "index_value") == a
    with pytest.raises(ValueError):
        data.inspect("unknown", alternate)


def test_gene_log_scale_and_isolated_gene(demo):
    from zipfile import ZipFile

    raw = io.BytesIO()
    names = demo["scores"]["samples"]
    labels = list(csv.DictReader(io.StringIO(demo["primary"]), delimiter="\t"))
    gene = labels[0]["gene_id"]
    source = fit_explore.GeneProfiles(DEMO.read_bytes(), demo)
    rows = ["gene_id\t" + "\t".join(names)] + [
        k + "\t" + "\t".join(str(x) for x in source.x[index]) for k, index in source.positions.items()]
    with ZipFile(raw, "w") as z:
        z.writestr("expression.tsv", "\n".join(rows))
    fit = copy.deepcopy(demo)
    fit["meta"]["settings"]["scale"] = "log"
    fit["meta"]["groups"] = {}
    fit["secondary"] = "Source\tTarget\tWeight\n"
    labels[0]["exported_degree"] = "0"
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(labels[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(labels)
    fit["primary"] = buf.getvalue()
    d = fit_explore.GeneProfiles(raw.getvalue(), fit).inspect(gene, "index_value")
    assert d["neighbors"] == d["conditions"] == [] and d["exported"] == 0
    assert d["counts"] is d["libraries"] is None
    assert d["expression"] == source.x[0].tolist()


def test_session_gene_api_requires_current_job(tmp_path):
    with TestClient(create_app(tmp_path, "r"), headers={"X-PhytoFlow-Token": "r"}) as client:
        data = client.post(PATH+"restore", content=DEMO.read_bytes()).json()
        url = PATH+"gene/"+data["id"]
        gene = data["result"]["primary"].splitlines()[1].split("\t")[0]
        query = {"gene": gene, "trait": "index_value"}
        res = client.post(url, json=query)
        assert res.status_code == 200 and res.headers["cache-control"] == "no-store"
        assert res.json()["gene"] == gene and "archive" not in res.json()
        for changes in [{"gene": ""}, {"trait": "missing"}, {"gene": [gene]}, {"extra": ""}]:
            assert client.post(url, json={**query, **changes}).status_code == 422
        assert client.post(PATH+"restore", content=DEMO.read_bytes()).status_code == 200
        assert client.post(url, json=query).status_code == 404
        client.headers.pop("X-PhytoFlow-Token")
        assert client.post(url, json=query).status_code == 401
