"""Check the aggregate-only candidate cutoff export independently of the browser."""
from pathlib import Path
from zipfile import ZipFile
import csv
import io
import math

from fastapi.testclient import TestClient
import pytest
from pydantic import ValidationError

from phytoflow.api.app import create_app
from phytoflow.research import fit_explore, fit_review, fit_sensitivity as cs

DEMO = Path(__file__).resolve().parents[1] / "frontend" / "wgcna-example.zip"
PATH = "/api/coexpression/"
REQUEST = dict(module="turquoise", trait="index_value", cutoff=0.95,
               module_hits=11, total_hits=18, lang="zh")


def test_strict_ties_grey_exclusion_and_rounded_fit_flags():
    tsv = ("module\tGS\tMM\tcandidate\n"
           "red\t-0.8\t0.90\t1\n"  # rounded boundary in imported table
           "red\t0.81\t-0.80\t0\n"
           "red\t-0.81\t-0.82\t1\n"
           "red\t-1\t1\t1\n"
           "grey\t0.99\tNA\t0\n"
           "blue\t0.91\t0.95\t1\n"
           "blue\t0\t0.7\t0\n")
    d = cs.summarize(tsv, "red", .8, .8123)
    assert d["grey"] == 1 and d["discordant"] == 1
    assert d["sizes"] == (4, 6)
    assert d["active"] == (.8123, 1, 2) and d["active"] in d["options"]
    assert d["reference"] == (.8, 2, 3)
    assert d["curve"][0] == (0, 4, 5)
    assert d["curve"][80] == (.8, 2, 3)
    assert d["curve"][100] == (1, 0, 0)
    for module in ["grey", "absent"]:
        with pytest.raises(ValueError):
            cs.summarize(tsv, module, .8, .85)


def test_curve_matches_direct_table_scan():
    with ZipFile(DEMO) as archive:
        primary = archive.read("fit/nodes.tsv").decode()
    rows = list(csv.DictReader(io.StringIO(primary), delimiter="\t"))
    for name in {r["module"] for r in rows} - {"grey"}:
        data = cs.summarize(primary, name, .8, .95)
        assert len(data["curve"]) == 101
        for t, subset, total in data["curve"]:
            keep = [r for r in rows if r["module"] != "grey" and abs(float(r["MM"])) > t
                    and abs(float(r["GS"])) > t]
            assert total == len(keep)
            assert subset == sum(r["module"] == name for r in keep)
        assert data["active"] == data["curve"][95]
        assert data["reference"] == data["curve"][80]


@pytest.mark.parametrize("value", [math.nan, math.inf, True, -.001, 1.001, ".9"])
def test_invalid_cutoffs(value):
    with pytest.raises(ValidationError):
        cs.Choice(**{**REQUEST, "cutoff": value})


def test_aggregate_page_escapes_labels_and_discloses_rounding():
    trait = "heat & <b>time</b>"
    fit = {
        "meta": {"traits": [trait], "settings": {"target": trait, "hub": .8}, "synthetic": False},
        "scores": {"modules": {"red": []}},
        "summary": {"samples": 20, "power": 16, "rule": "exploratory_fallback", "engine": "1.7"},
        "primary": "gene_id\tmodule\tGS\tMM\tcandidate\nExample001\tred\t-0.8\t0.94\t1\n",
    }
    query = cs.Choice(module="red", trait=trait, cutoff=1, lang="en", module_hits=0, total_hits=0)
    data = cs.export(b"", fit, query).decode()
    assert "heat &amp; &lt;b&gt;time&lt;/b&gt;" in data
    assert "Example001" not in data and "<b>time" not in data
    assert "exploratory fallback" in data and "table precision 1" in data
    assert "Synthetic" not in data


def test_interactive_file_never_mutates_the_fit_or_exposes_gene_tables(tmp_path):
    with TestClient(create_app(tmp_path, "s"), headers={"X-PhytoFlow-Token": "s"}) as api:
        result = api.post(PATH+"restore", content=DEMO.read_bytes()).json()
        url = PATH+"sensitivity/"+result["id"]
        source = PATH+"result/"+result["id"]
        start = api.get(source)
        assert start.is_success
        response = api.post(url, json=REQUEST)
        assert response.is_success, response.text
        assert "no-store" in response.headers["cache-control"]
        file = response.json()
        assert file["format"] == "html" and file["name"] == "PhytoFlow_Candidate_Cutoffs.html"
        html = api.get(file["file"]).content.decode()
        assert "合成示例" in html and "<td>0.95</td><td>11</td><td>18</td>" in html
        assert "default-src 'none'" in html and ":checked" in html
        assert html.count(" checked>") == 1
        assert not any(x in html for x in ("<script", "Demo093", "X-PhytoFlow-Token", "file_token",
                                           "expression.tsv", "sample_id", "<img", "<form", "href="))
        for patch in [dict(module="grey"), dict(trait="no trait"), dict(total_hits=19), dict(module_hits=12),
                      dict(primary="not a table"), dict(lang="de"), dict(total_hits=True), dict(cutoff="0.95")]:
            assert api.post(url, json={**REQUEST, **patch}).status_code == 422
        assert api.post(url, content=b"a"*4200).status_code == 413
        assert api.get(source).content == start.content
        api.post(PATH+"restore", content=DEMO.read_bytes())
        assert api.post(url, json=REQUEST).status_code == 404
        api.headers.pop("X-PhytoFlow-Token")
        assert api.post(url, json=REQUEST).status_code == 401


def test_alternate_trait_uses_reviewed_scores(tmp_path):
    raw = DEMO.read_bytes()
    fit = fit_review.restore(raw, tmp_path)
    before = fit["primary"]
    reviewed = fit_explore.review(raw, fit, "A")
    rows = csv.DictReader(io.StringIO(reviewed["primary"]), delimiter="\t")
    hits = [r["module"] for r in rows if r["module"] != "grey" and abs(float(r["GS"])) > .71
            and abs(float(r["MM"])) > .71]
    q = cs.Choice(module="blue", trait="A", cutoff=.71, lang="en", module_hits=hits.count("blue"),
                  total_hits=len(hits))
    html = cs.export(raw, fit, q).decode()
    assert "GS was recalculated" in html
    assert f'<td>0.71</td><td>{hits.count("blue")}</td><td>{len(hits)}</td>' in html
    assert fit["primary"] == before
