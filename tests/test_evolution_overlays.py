"""Curve selection is a display setting and cannot change structural evidence."""

import csv
from io import StringIO
from zipfile import ZipFile

import pytest

from phytoflow.evolution import figures, report
from phytoflow.evolution.demo import simulated


@pytest.fixture(scope="module")
def project():
    return simulated()


@pytest.mark.parametrize(
    "settings, names",
    [
        ({"ks_overlay": "only"}, ["Bra × Bra"]),
        ({"ks_overlay": "species", "ks_taxon": "Bol"}, ["Bra × Bra", "Bol × Bol", "Cle × Bol", "Cpa × Bol"]),
        ({"ks_overlay": "species", "ks_taxon": "Cle", "show_outgroups": False}, ["Bra × Bra"]),
        ({"ks_overlay": "self"}, ["Bra × Bra", "Bol × Bol", "Bni × Bni", "Ath × Ath"]),
        (
            {"ks_overlay": "custom", "ks_custom": ["Bra × Cpa", "Ath × Ath"]},
            ["Bra × Bra", "Ath × Ath", "Bra × Cpa"],
        ),
        ({"ks_overlay": "custom", "ks_custom": ["Bra × Cpa"], "show_outgroups": False}, ["Bra × Bra"]),
        (
            {"ks_overlay": "all", "show_outgroups": False},
            ["Bra × Bra", "Bol × Bol", "Bni × Bni", "Bra × Rsa", "Ath × Ath"],
        ),
    ],
)
def test_display_independent_of_analysis(project, settings, names):
    s = project.study.analyse(project.view.model_copy(update={"chart": "ks", **settings}))
    assert s.summary()["ks_series"] == names
    assert report.metrics(s) == report.metrics(project)
    assert list(report.ks_rows(s)) == list(report.ks_rows(project))
    svg = figures.draw(s).svg()
    for k in s.samples:
        assert (k in svg) == (k in names)


def test_active_outgroup_and_round_trip(project, tmp_path):
    v = project.view.model_copy(
        update=dict(
            chart="ks",
            comparison="Bra × Cle",
            ks_overlay="custom",
            ks_custom=["Ath × Ath", "Cpa × Bol"],
            show_outgroups=False,
        )
    )
    s = project.study.analyse(v)
    z = report.save(s, tmp_path, "zip")
    with ZipFile(z) as fd:
        reader = csv.DictReader(StringIO(fd.read("results/ks_visibility.tsv").decode("utf-8-sig")), delimiter="\t")
        flags = {i["comparison"]: (i["active"], i["displayed"]) for i in reader}
        assert len(flags) == 11 and flags["Bra × Cle"] == ("1", "1") and flags["Ath × Ath"] == ("0", "1")
        assert flags["Cpa × Bol"] == ("0", "0")
        assert b"The active Ks series" in fd.read("results/methods.txt")
    assert report.restore(z.read_bytes()).summary() == s.summary()


@pytest.mark.parametrize(
    "invalid",
    [
        {"ks_taxon": "unknown", "ks_overlay": "species"},
        {"ks_custom": ["unknown"]},
        {"ks_custom": ["Bra × Bra", "Bra × Bra"]},
    ],
)
def test_unknown_series_rejected(project, invalid):
    with pytest.raises(ValueError, match="overlay"):
        project.study.analyse(project.view.model_copy(update=invalid))
