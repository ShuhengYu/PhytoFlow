"""Rooted-trio adjustment and native ksrates tables. No empirical ages here."""

from __future__ import annotations

import math

import pytest

from phytoflow.evolution.demo import simulated
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import Project, View
from phytoflow.evolution.report import restore, save
from phytoflow.evolution.study import Source, Study

TRIO = "Node Focal_Species Sister_Species Out_Species Adjusted_Mode Adjusted_Mode_SD Original_Mode Original_Mode_SD Ks_Focal Ks_Sister Ks_Out"
CONS = (
    "Node Focal_Species Sister_Species Adjusted_Mode_Mean Adjusted_Mode_Mean_SD Ks_Focal_Mean Ks_Sister_Mean "
    "Adjusted_Mode_Best Adjusted_Mode_Best_SD Ks_Focal_Best Ks_Sister_Best Original_Mode Original_Mode_SD"
)
THREE = "Focal_Species Sister_Species Out_Species AB AB_SD AO AO_SD BO BO_SD"


def study(columns, rows, **options):
    data = "\n".join([columns, *rows]).replace(" ", "\t").replace("Arabidopsis^thaliana", "Arabidopsis thaliana")
    src = {"tree": "(((A,B),C),D);", "species": "id\tlabel\nA\tArabidopsis thaliana\n", "rates": data}
    x = Study(Project(**{k: k for k in src}), {k: Source(k, v.encode()) for k, v in src.items()})
    return x.analyse(View(chart="rates", outgroups=["D"], **options))


def test_trio_distances_are_converted_once_and_ids_map_to_tree(tmp_path):
    s = study(THREE, ["Arabidopsis^thaliana B C .65 .03 1.1 .04 .8 .06", "A B D .65 .03 1.7 .06 1.5 .06"])
    x = s.rates.rows[0]
    assert x["focal"] == "A" and x["clade"] == "A|B" and x["outgroup"] == "C"
    assert x["adjusted"] == pytest.approx(0.95)
    assert x["sd"] == pytest.approx(math.sqrt(0.03**2 + 0.04**2 + 0.06**2))
    assert x["ksrates_sd"] == pytest.approx(math.sqrt((0.03**2 + 0.04**2 + 0.06**2) / 2))
    assert x["ka"] + x["kb"] == pytest.approx(0.65)
    assert x["ko"] + x["kb"] == pytest.approx(0.8)
    assert [r[3] for r in list(s.rates.records())[1:]] == [False, True]
    assert not x["flags"]
    assert "OUT" in draw(s).svg()
    assert restore(save(s, tmp_path, "zip").read_bytes()).rates.info() == s.rates.info()


def test_unusable_rate_estimates_stay_signed_and_flagged():
    s = study(THREE, ["A B D .25 .01 .7 .02 1.2 .02"])
    x = s.rates.rows[0]
    assert x["adjusted"] == pytest.approx(-0.25) and x["flags"] == ["negative"]
    assert "rate_invalid" in s.warnings
    assert "QC flagged" in draw(s).svg()


@pytest.mark.parametrize("columns", [CONS, CONS.replace("_Mean_SD", "_SD_Mean").replace("_Best_SD", "_SD_Best")])
def test_ksrates_consensus_versions_do_not_invent_missing_outgroups(columns):
    s = study(columns, ["20 A B .4 .02 .2 .45 .36 .03 .18 .47 .65 .01"])
    assert [r["mode"] for r in s.rates.rows] == ["Mean", "Best"]
    assert not any(r["outgroup"] or r["flags"] for r in s.rates.rows)
    assert all(r[3] is None for r in list(s.rates.records())[1:])
    assert s.rates.info()["count"] == 2 and not s.rates.info()["raw"]


def test_native_raw_and_discrepant_ksrates_records():
    s = study(TRIO, ["30 A B C .46 .02 .65 .01 .23 .42 .83", "30 A B D .41 .02 .65 .01 .205 .445 .9"])
    assert s.rates.info()["raw"] and not s.rates.info()["manual"]
    assert not s.rates.info()["flags"] and s.rates.rows[0]["node"] == "30"
    bad = study(TRIO, ["1 A B C .66 .02 .65 .01 .23 .42 .83"])
    assert bad.rates.rows[0]["flags"] == ["inconsistent"]


@pytest.mark.parametrize(
    "rows",
    [
        ["A C B .4 .02 .8 .09 .6 .03"],
        ["A A B .4 .02 .8 .09 .6 .03"],
        ["A B K .4 .02 .8 .09 .6 .03"],
        ["A B D .4 .02 nan .09 .6 .03"],
        ["A B D .4 .02 .8 .09 .6 .03"] * 2,
        ["A B C .4 .02 .8 .09 .6 .03", "A B D .5 .02 .9 .02 1.1 .03"],
    ],
)
def test_malformed_or_incompatible_ortholog_peaks_fail(rows):
    with pytest.raises(ValueError):
        study(THREE, rows)


def test_view_cannot_overlay_a_different_species_or_a_between_species_curve():
    d = simulated()
    for k in ("Bol × Bol", "Bra × Cpa", "unknown"):
        s = d.study.analyse(View(chart="rates", rate_focal="Bra", rate_series=k))
        assert not s.view.rate_series
        assert s.rates.info()["series"] == ["Bra × Bra"]
    assert d.view.rate_series == "Bra × Bra"


def test_diagnostic_brackets_never_pick_an_event(tmp_path):
    from phytoflow.evolution.rates import branch_order, position
    from phytoflow.evolution.tree import Tree

    t = Tree(b"((((A,B),C),D),E);")

    def row(clade, ks, flags=()):
        return dict(focal="A", clade=clade, adjusted=ks, sd=0.1, flags=flags)

    rows = [row("A|B", 0.2), row("A|B|C", 0.85), row("A|B|C|D", 1.6)]
    test = branch_order(t, "A", rows, (0.4, 0.55))
    assert [r["status"] for r in test] == ["conflict", "between", "conflict", "conflict"]
    assert test[1]["conflict"] == [] and test[0]["conflict"] == [1]
    assert position((0.2, 0.3), row("A|B", 0.4)) == "overlap"
    rows.append(row("A|B", 1.2, ["negative"]))
    assert branch_order(t, "A", rows, (0.4, 0.55)) == test
    rows.append(row("A|B", 1.2))
    test = branch_order(t, "A", rows, (0.4, 0.55))
    assert test[1]["child_order"] == "mixed" and all(r["status"] == "conflict" for r in test)
    d = simulated()
    assert d.rates.order and d.rates.window_hits
    assert "FOCAL Ks ORDER" in draw(d, "rates").svg()
    assert "H1" in {r[0] for r in d.rates.order_records(d.events)}
    new = d.study.analyse(d.view.model_copy(update={"chart": "rates", "window": (15, 19)}))
    assert new.rates.window_hits == 0 and new.rates.order == []
    assert d.events == new.events and new.view.events == d.view.events
    b = d.study.analyse(d.view.model_copy(update={"chart": "rates", "comparison": "Bol × Bol"}))
    assert not b.rates.order and b.rates.window_hits is None


def test_tied_or_unknown_separation_is_not_bracketing():
    from phytoflow.evolution.rates import branch_order
    from phytoflow.evolution.tree import Tree

    t = Tree(b"(((A,B),C),D);")
    rows = [
        dict(focal="A", clade="A|B", adjusted=0.2, sd=0.05, flags=[]),
        dict(focal="A", clade="A|B|C", adjusted=0.6, sd=0.1, flags=[]),
    ]
    assert all(r["status"] != "between" for r in branch_order(t, "A", rows, (0.25, 0.5)))
    assert all(r["status"] != "between" for r in branch_order(t, "A", rows[:1], (0.3, 0.45)))
