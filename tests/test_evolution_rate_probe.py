import json
from zipfile import ZipFile

import numpy as np

from phytoflow.evolution import rate_probe as probe
from phytoflow.evolution import report
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import Pair, Project, View
from phytoflow.evolution.ortholog_ks import HEADER
from phytoflow.evolution.study import Source, Study


def fixture(ignore_d=False):
    rows = [HEADER]
    for i in range(46):
        ab = 0.063 + i * 0.0016
        ac = 0.425 + i * 0.0022
        ad = 0.798 + i * 0.003
        for b, o, x, y, z in (("B", "C", ab, ac, ac), ("B", "D", ab, ad, ad), ("C", "D", ac, ad, ad)):
            if ignore_d and o == "D":
                y = z = "NA"
            rows.append("\t".join(map(str, (f"L{i}", "A", b, o, 80, x, y, z, "8" * 64))))
    p = Project(tree="t", rates="r", pairs=[Pair(name="AA", left="A", right="A", ks="k")])
    s = Study(
        p,
        {
            "t": Source("tree", b"(((A,B),C),D);"),
            "r": Source("trios", ("\n".join(rows) + "\n").encode()),
            "k": Source("ks", b"id1\tid2\tks_NG86\nx\ty\t0.26\n"),
        },
    )
    return s.analyse(
        View(
            chart="rates",
            rate_series="AA",
            window=(0.2, 0.3),
            rate_focal="A",
            outgroups=["D"],
            rate_probe=True,
            rate_probe_page=31,
            rate_edge="Old",
        )
    )


def test_omit_only_the_outgroup_role_and_replay(tmp_path):
    s = fixture()
    assert s.view.rate_edge == "A|B" and s.view.rate_probe_page == 1
    assert s.rates.info()["probe"]["edge"] == 1
    parent, ingroup, external = s.rates.probe.info()["trials"]
    assert parent["trios"] == 3 and parent["between"] == 400
    assert not ingroup["outgroup"] and ingroup["omit"] == "C"
    assert ingroup["child"] == ingroup["parent"] == 1
    assert ingroup["between"] == 400 and ingroup["changed"] == 0
    assert external["outgroup"] and external["omit"] == "D" and external["lost"] == [2]
    assert external["open"] == external["paired"] == external["changed"] == 400
    assert external["cross"][0][1] == 400
    assert "Divergence order" in draw(s).svg()
    assert len([k for _, k in report.book_views(s) if k == "rates"]) == 2
    data = report.save(s, tmp_path, "zip").read_bytes()
    assert report.restore(data).summary() == s.summary()
    assert json.dumps(s.summary(), allow_nan=False)
    with ZipFile(tmp_path / "PhytoFlow_Evolution.zip") as z:
        raw = z.read("results/rate_draws.tsv")
        assert len(raw.splitlines()) == 1201
        rec = z.read("results/rate_probe.tsv")
        assert len(rec.splitlines()) == 10
        assert report.save(s, tmp_path, "table").read_bytes() == rec
        assert "局部外群敏感性" in z.read("results/review.html").decode()
    for change in ({"window": None}, {"window": (0.4, 0.6)}, {"rate_series": ""}):
        alt = s.study.analyse(s.view.model_copy(update=change))
        assert not alt.view.rate_probe and alt.rates.probe is None
    alt = s.study.analyse(s.view.model_copy(update={"rate_edge": "A"}))
    assert alt.rates.probe.info()["trials"][0]["conflict"] == 400
    assert s.rates.probe.info()["trials"][0]["conflict"] == 0


def test_no_eligible_outgroup_after_omission():
    s = fixture(True)
    t = s.rates.probe
    assert t.flagged == 2
    baseline, missing = t.info()["trials"]
    assert baseline["open"] == 400 and baseline["invalid"] == 0
    assert missing["trios"] == missing["paired"] == missing["changed"] == 0
    assert missing["invalid"] == 400 and missing["negative"] == 0
    assert missing["lost"] == [1]
    assert not any(sum(x) for x in missing["cross"])


def test_mixed_signal_touching_boundaries_and_paired_invalid_draws():
    data = fixture().study.rates
    table = data.draws
    for k, v in [
        (("A", "B"), 0.1),
        (("A", "C"), 0.5),
        (("B", "C"), 0.5),
        (("A", "D"), 0.7),
        (("B", "D"), 0.7),
        (("C", "D"), 0.7),
    ]:
        table[k] = np.full(400, v)
    # At one split, two outgroups can disagree. A contrary order anywhere
    # on the path takes precedence over an otherwise complete bracket.
    table["A", "B"][0] = 0.5
    table["A", "B"][1] = 0.2
    table["B", "D"][2] = 1.2
    table["B", "C"][3] = np.nan
    table["C", "D"][4] = 0.9
    table["C", "D"][5] = 1.5
    table["A", "B"][6] = 0.26
    table["B", "D"][6] = 0.62
    order = [{"branch": a, "parent": b} for a, b in zip(("A", "A|B", "A|B|C"), ("A|B", "A|B|C", "A|B|C|D"))]
    outcomes = probe.evaluate(data, data, order, (0.2, 0.3))
    meta, rows = outcomes[0]
    assert meta["empty"] == 1 and meta["negative"] == 2
    assert [rows[1][k] for k in probe.STATES] == [393, 2, 2, 3]
    for _, r in outcomes:
        assert sum(r[1][k] for k in probe.STATES) == 400
        assert sum(sum(c) for c in r[1]["cross"]) == r[1]["paired"] == 397
    assert outcomes[2][1][1]["cross"][2][1] == 1
    assert outcomes[1][0]["empty"] == 0 and outcomes[2][0]["negative"] == 0
