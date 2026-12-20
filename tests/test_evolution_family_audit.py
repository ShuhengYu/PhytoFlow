"""Family selection is independent of inferred copy changes and fitted P values."""

import csv
from hashlib import sha256

import pytest

from phytoflow.evolution.jobs import Task, prepare
from phytoflow.evolution.study import Source
from phytoflow.evolution.worker import cafe_screen, check_time_tree, family_routes, options

TREE = "((A:1,B:1):1,C:2);"
MATRIX = "Desc\tFamily ID\tC\tB\tA\nx\tabsent\t0\t0\t0\nx\tfirst\t1\t3\t2\nx\tsecond\t0\t2\t0\nx\twide\t6\t1\t3\n"


def test_family_selection_keeps_boundary_and_provenance(tmp_path):
    f = tmp_path / "families.tsv"
    f.write_text(MATRIX, encoding="utf8")
    submitted, audit, m = cafe_screen(f, TREE, 2, ["pruned"])
    assert check_time_tree(TREE, split=True) == ({"A", "B"}, {"C"})
    assert submitted == {"first", "second"} and audit["first"] == (1, 3, 2, 1, "submitted")
    assert m == dict(
        original_families=5,
        input_families=2,
        both_root_sides=1,
        all_zero_removed=1,
        spread_removed=1,
        largest_spread=2,
    )
    report = tmp_path / "routes.tsv"
    family_routes(report, audit, {"first"})
    rows = {r["family"]: r["status"] for r in csv.DictReader(report.open(), delimiter="\t")}
    assert rows == dict(
        first="reconstructed", second="no_reconstruction", pruned="ingroup_zero", absent="all_zero", wide="spread"
    )
    assert [r[1] for r in list(csv.reader(f.open(), delimiter="\t"))[1:]] == ["first", "second"]


def test_root_presence_veto_and_unbounded_default(tmp_path):
    f = tmp_path / "families.tsv"
    f.write_text(MATRIX)
    cap = options({"engine": "cafe"})[1]["max_spread"]
    assert cap == 0 and "wide" in cafe_screen(f, TREE, cap)[0]
    f.write_text("D\tID\tC\tB\tA\n-\tA1\t0\t1\t3\n-\tC1\t2\t0\t0\n")
    with pytest.raises(ValueError, match="both sides"):
        cafe_screen(f, TREE, 0)
    with pytest.raises(ValueError, match="max_spread"):
        options({"engine": "cafe", "parameters": {"max_spread": 1.1}})


def test_removed_ids_always_correspond_to_exact_ingroup_zeros():
    inp = {"time.nwk": TREE, "families.tsv": MATRIX}
    req = Task(engine="cafe", inputs={k: k for k in inp}, scale=1, outgroups=["C"])
    spec, files = prepare(req, lambda k: Source(k, inp[k].encode()))
    assert files["removed_ids.txt"] == b"absent\n"
    assert spec["selection"]["removed_sha256"] == sha256(files["removed_ids.txt"]).hexdigest()
    assert spec["selection"]["zero_rows_removed"] == 1
    assert "absent" not in files["families.tsv"].decode()
    assert "wide" in files["families.tsv"].decode()
