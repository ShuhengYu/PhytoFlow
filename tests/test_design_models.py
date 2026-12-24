"""Known-design controls for local additive models, count provenance and time profiles."""
from __future__ import annotations

import csv
import io
import json
import threading
import zipfile

from fastapi import FastAPI
from fastapi.testclient import TestClient
import numpy as np
import pytest
from scipy import stats

from phytoflow.api.rna_analysis import install_rna_analysis
from phytoflow.research.design_models import DesignInput, TrendInput, analyse_design, analyse_trends
from phytoflow.research.tables import Report


def counts(rows, total=1000000):
    n = len(next(iter(rows.values())))
    matrix = dict(rows)
    matrix["background"] = [total - sum(x) for x in zip(*rows.values())]
    return "\n".join("\t".join(map(str, row)) for row in [
        ["gene_id", *(f"s{i + 1}" for i in range(n))], *([g] + v for g, v in matrix.items())])


def sheet(cols, groups):
    return "sample_id\tcondition\t" + cols + "\n" + "\n".join(
        f"s{i}\t{g}\t{b}" for i, (g, b) in enumerate(groups, 1))


COUNTS = counts({"g1": [20, 18, 32, 35, 200, 188, 415, 435], "g2": [110, 89, 5, 65, 133, 71, 88, 49],
                 "low": [1] + [0] * 7, "zero": [0] * 8, "perfect": [12, 12, 33, 33, 12, 12, 33, 33]})
SHEET = sheet("batch", zip("CCTTCCTT", "AAAABBBB"))
DESIGN = dict(counts=COUNTS, design=SHEET, control="C", contrast="T", unit="counts")
TREND_COUNTS = counts({"up": [8, 9, 61, 55, 512, 482], "late": [5, 5, 32, 35, 500, 702],
                      "down": [300, 290, 56, 48, 10, 7], "low": [1, 0, 0, 0, 0, 0],
                      "zero": [0] * 6, "flat": [100] * 6})
TIME = sheet("time", zip("AAAAAA", [0, 0, 8, 8, 35, 35]))
TRENDS = dict(counts=TREND_COUNTS, design=TIME, clusters=2, seed=101, unit="counts")


def design(**kwargs):
    return analyse_design(DesignInput(**{**DESIGN, **kwargs}), Report())


def trends(**kwargs):
    return analyse_trends(TrendInput(**{**TRENDS, **kwargs}), Report())


def read(z, key):
    return list(csv.DictReader(io.StringIO(z.read(key).decode()), delimiter="\t"))


def test_balanced_ols_matches_independent_within_batch_calculation():
    fit = design()
    assert fit["metrics"]["rank"] == 3 and fit["metrics"]["residual_df"] == 5
    assert fit["metrics"]["tested"] == 3 and not fit["warnings"]
    assert fit["replicates"] == [{"batch": b, "contrast": 2, "control": 2} for b in "AB"]
    assert fit["statuses"] == {"ok": 3, "all_zero": 1, "low_expression": 1, "zero_residual_variance": 1}
    data = {r[0]: dict(zip(fit["columns"], r)) for r in fit["rows"]}
    row = data["g1"]
    y = np.log2(np.array([20, 18, 32, 35, 200, 188, 415, 435]) + .5)
    # Balanced 2x2, n=2 per cell. Difference in treatment means averaged over batches.
    control = y[[0, 1, 4, 5]].mean()
    treated = y[[2, 3, 6, 7]].mean()
    fitted = np.repeat([y[:4].mean(), y[4:].mean()], 4) + np.tile(
        [control, control, treated, treated], 2) - y.mean()
    effect = treated - control
    se = np.sqrt(np.sum((y - fitted) ** 2) / 5 * (1 / 4 + 1 / 4))
    assert row["effect"] == pytest.approx(effect)
    assert row["se"] == pytest.approx(se)
    assert row["t"] == pytest.approx(effect / se)
    assert row["pvalue"] == pytest.approx(2 * stats.t.cdf(-abs(effect / se), 5))
    assert row["ci95_low"] == pytest.approx(effect - se * stats.t.ppf(.975, 5))
    assert row["ci95_high"] == pytest.approx(effect + se * stats.t.ppf(.975, 5))
    assert dict(fit["ranking"]) == {k: r["t"] for k, r in data.items()}
    ordered = sorted(data.values(), key=lambda r: r["pvalue"])
    for i, r in enumerate(ordered):
        expected = min([1.] + [v["pvalue"] * len(ordered) / (j + 1)
                               for j, v in enumerate(ordered) if j >= i])
        assert r["padj"] == pytest.approx(expected)


def test_swap_reference_reverses_effect_and_preserves_two_sided_probability():
    first = {r[0]: r for r in design()["rows"]}
    second = {r[0]: r for r in design(contrast="C", control="T")["rows"]}
    for gene, row in first.items():
        assert second[gene][2] == pytest.approx(-row[2])
        assert second[gene][4] == pytest.approx(-row[4])
        assert second[gene][5:7] == pytest.approx(row[5:7])


def test_unbalanced_additive_model_and_partial_overlap():
    # B has only treated samples. Only A contributes to the condition estimate.
    data = sheet("batch", zip("CCTTTTTT", "AAAABBBB"))
    result = design(design=data)
    assert result["warnings"] and result["replicates"][1]["control"] == 0
    a = np.log2(np.array([20, 18, 32, 35]) + .5)
    assert next(r for r in result["rows"] if r[0] == "g1")[2] == pytest.approx(a[2:].mean() - a[:2].mean())


def test_all_genes_untestable_leaves_no_imputed_pvalues():
    mat = counts({"constant": [5] * 8, "all_zero": [0] * 8})
    result = design(counts=mat)
    assert result["metrics"]["tested"] == 0
    assert result["statuses"] == {"all_zero": 1, "zero_residual_variance": 2}
    assert not result["ranking"] and not result["rows"] and result["warnings"]


@pytest.mark.parametrize("args,reason", [
    ({"design": sheet("batch", zip("CCCCTTTT", "AAAABBBB"))}, "confounded"),
    ({"design": sheet("batch", zip("CCCCCCCT", "AAAABBBB"))}, "replicates"),
    ({"design": sheet("batch", zip("CCTTCCTT", "AAAAAAAB"))}, "per batch"),
    ({"design": sheet("batch", zip("CCTTCCTT", "AAAAAAAA"))}, "batch levels"),
    ({"design": sheet("batch", zip("CTCT", "AABB"))}, "degrees"),
    ({"design": SHEET.replace("batch", "time")}, "Invalid value"),
    ({"design": SHEET.replace("s1", "s4")}, "Duplicate"),
    ({"design": SHEET.replace("s1", "s10")}, "Count columns"),
    ({"design": SHEET.replace("s1\tC\tA", "s1\tC\tNA")}, "Missing ID"),
    ({"design": SHEET.replace("C\tA", "C\t")}, "Invalid ID"),
    ({"design": SHEET.replace("batch", "subject")}, "Unknown"),
    ({"design": SHEET.replace("s1\tC", "s1\tOther")}, "labels"),
    ({"formula": "~ batch * condition"}, "formula"),
    ({"formula": "batch + condition + time"}, "formula"),
    ({"contrast": "C"}, "labels"),
    ({"control": "Unknown"}, "labels"),
    ({"unit": "CPM"}, "unit"),
    ({"unit": "TPM"}, "unit"),
    ({"counts": COUNTS.replace("gene_id", "Gene")}, "Required"),
    ({"counts": COUNTS.replace("g2", "g1")}, "Duplicate gene"),
    ({"counts": COUNTS.replace("s3", "s4")}, "duplicate columns"),
    ({"counts": COUNTS.splitlines()[0] + "\nx\t" + "\t".join(["0"] * 8)}, "Zero-count"),
])
def test_invalid_design_rejected(args, reason):
    with pytest.raises(ValueError, match=reason):
        design(**args)


@pytest.mark.parametrize("bad", ["NA", "", "-1", "2.0", "2.7", "1e2", "NaN", "inf", "2147483648"])
def test_raw_units_required_for_both_workflows(bad):
    with pytest.raises(ValueError):
        design(counts=COUNTS.replace("g1\t20", "g1\t" + bad))
    with pytest.raises(ValueError):
        trends(counts=TREND_COUNTS.replace("up\t8", "up\t" + bad))


def reverse(text):
    head, *data = text.splitlines()
    return "\n".join([head, *data[::-1]])


def test_declared_sample_identity_and_order_invariance():
    def shuffled(matrix):
        return "\n".join("\t".join([parts[0], *parts[:0:-1]]) for parts in
                         [r.split("\t") for r in matrix.splitlines()])
    assert design(counts=shuffled(COUNTS), design=reverse(SHEET)) == design()
    assert trends(counts=reverse(shuffled(TREND_COUNTS)), design=reverse(TIME)) == trends()


def test_time_centers_labels_scaling_and_distances():
    res = trends()
    assert res == trends()
    assert res["times"] == [0., 8., 35.] and res["replicates"] == [2, 2, 2]
    assert res["statuses"] == {"ok": 4, "low_expression": 1, "flat": 1, "all_zero": 1}
    assert res["metrics"]["clustered"] == 4 and res["metrics"]["converged"] >= 1
    assert sum(c["count"] for c in res["centers"]) == 4
    assert all(abs(sum(c["values"])) < 1e-9 for c in res["centers"])
    first, last = res["centers"]
    assert "down" in first["representatives"] and "up" in last["representatives"]
    assert np.argmax(first["values"]) == 0 and np.argmax(last["values"]) == 2


@pytest.mark.parametrize("args,reason", [
    ({"design": TIME.replace("s1\tA", "s1\tB")}, "condition"),
    ({"design": TIME.replace("\t35", "\t8")}, "three times"),
    ({"design": TIME.replace("s1\tA\t0", "s1\tA\t10")}, "replicates"),
    ({"design": TIME.replace("s1\tA\t0", "s1\tA\t2h")}, "Invalid value"),
    ({"design": TIME.replace("time", "batch")}, "numeric time"),
    ({"design": TIME.replace("s1", "s6")}, "Duplicate"),
    ({"design": TIME.replace("s1", "s10")}, "Count columns"),
    ({"counts": counts({"x": [1] * 6})}, "Fewer"),
    ({"clusters": 1}, "clusters"), ({"clusters": 13}, "clusters"),
    ({"clusters": 5}, "Fewer"),
    ({"seed": "1"}, "seed"),
    ({"unit": "tpm"}, "unit")
])
def test_invalid_time_data(args, reason):
    with pytest.raises(ValueError, match=reason):
        trends(**args)


def test_duplicate_profiles_do_not_fill_an_extra_cluster():
    up = [2, 2, 4, 4, 8, 8]
    mat = counts({"a": up, "b": up, "c": up})
    with pytest.raises(ValueError, match="distinct profiles"):
        trends(counts=mat, clusters=3)


@pytest.fixture
def client():
    app = FastAPI()
    install_rna_analysis(app, threading.BoundedSemaphore(1), 24 * 1024**2)
    with TestClient(app) as c:
        yield c


def test_counts_must_be_declared_and_formulas_never_executed(client):
    for kind, data in (("trends", TRENDS), ("design", DESIGN)):
        path = "/api/rna-analysis/" + kind
        assert client.post(path, json={k: v for k, v in data.items() if k != "unit"}).status_code == 422
        assert client.post(path, json={**data, "formula": "~ batch + condition + other"}).status_code == 422
        assert client.post(path, json={**data, "profile_id": "wrong"}).status_code == 422
        assert client.post(path, json=data).status_code == 200


def test_design_zip_includes_unavailable_rows_and_auditable_model(client):
    result = client.post("/api/rna-analysis/design?export=true", json=DESIGN)
    assert result.status_code == 200
    with zipfile.ZipFile(io.BytesIO(result.content)) as z:
        assert z.testzip() is None
        rows = {r["gene_id"]: r for r in read(z, "effects.tsv")}
        for key in ("zero", "perfect", "low"):
            assert rows[key]["pvalue"] == rows[key]["padj"] == rows[key]["effect"] == "NA"
        assert len(rows) == 6
        assert {r["library_size"] for r in read(z, "samples.tsv")} == {"1000000"}
        assert read(z, "model_matrix.tsv")[6] == {
            "sample_id": "s7", "intercept": "1", "batch=B": "1", "condition=T": "1"}
        assert json.loads(z.read("manifest.json"))["parameters"]["formula"] == "~ batch + condition"


def test_cluster_export_agrees_with_every_returned_profile(client):
    uri = "/api/rna-analysis/trends"
    preview = client.post(uri, json=TRENDS).json()
    z = zipfile.ZipFile(io.BytesIO(client.post(uri + "?export=true", json=TRENDS).content))
    table = {r["gene_id"]: r for r in read(z, "trajectories.tsv")}
    assert len(table) == 7
    assert table["zero"]["cluster"] == table["low"]["cluster"] == table["flat"]["cluster"] == "NA"
    labels = ["z_at_" + str(t) for t in preview["times"]]
    centers = np.array([c["values"] for c in preview["centers"]])
    selected = {int(c["cluster"]): [] for c in preview["centers"]}
    total = 0
    for r in table.values():
        if r["status"] != "ok":
            continue
        x = np.array([float(r[k]) for k in labels])
        assert x.std() == pytest.approx(1)
        dist = np.linalg.norm(centers - x, axis=1)
        assert int(r["cluster"]) == dist.argmin() + 1 and float(r["distance"]) == pytest.approx(dist.min())
        total += dist.min()**2
        selected[int(r["cluster"])].append(x)
    assert total == pytest.approx(preview["metrics"]["within_ss"])
    for k, values in selected.items():
        np.testing.assert_allclose(np.mean(values, axis=0), centers[k - 1])
    y = np.log2(np.array([8, 9, 61, 55, 512, 482]) + .5).reshape(3, 2).mean(axis=1)
    np.testing.assert_allclose([float(table["up"][k]) for k in labels], (y - y.mean()) / y.std())
