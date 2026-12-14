from hashlib import sha256
from zipfile import ZipFile

import pytest

from phytoflow.evolution import report
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import Project, Receipt, View
from phytoflow.evolution.study import Source, Study


def compare(left, right, out=(), **kwargs):
    p = Project(tree="main", alt_tree="ref", **kwargs)
    study = Study(p, {"main": Source("a.tre", left.encode()), "ref": Source("b.tre", right.encode())})
    return study.analyse(View(chart="topology", outgroups=list(out)))


def test_root_grade_exact_id_and_rotations():
    x = compare("((((A,B),D),O1),O2);", "((O2,O1),(D,(B,A)));", ("O2", "O1"))
    m = x.topology.metrics
    assert m["full"]["rooted"]["rf"] == 2 and m["full"]["root_only"]
    assert m["full"]["unrooted"]["rf"] == 0 and m["alternative_monophyly"]
    assert m["ingroup"]["rooted"]["rf"] == 0 and m["ingroup"]["unrooted"]["relative"] is None
    assert x.topology.right["O1|O2"] == "conflict" and x.topology.left["A|B"] == "shared"
    assert x.topology.scope.trees[0].tips == x.topology.scope.trees[1].tips
    y = x.study.analyse(x.view.model_copy(update={"ingroup_only": True, "topology_focus": "O1|O2"}))
    assert y.view.topology_focus == "" and y.topology.metrics == m
    assert b"Induced ingroup" in draw(y).svg().encode()


def test_unresolved_vs_conflict_and_two_tip_outgroups():
    a = compare("((A,B),(C,D));", "(A,B,C,D);")
    assert a.topology.left == {"A|B": "unresolved", "C|D": "unresolved"}
    assert a.topology.metrics["full"]["unrooted"]["rf"] == 1
    assert a.topology.metrics["full"]["unrooted"]["relative"] == 1
    b = compare("((A,B),(C,D));", "((A,C),(B,D));", ("C", "D"))
    assert not b.topology.monophyletic and "comparison_ingroup" in b.warnings
    assert b.topology.metrics["full"]["unrooted"]["rf"] == 2
    assert b.topology.metrics["full"]["rooted"]["rf"] == 4
    assert b.topology.right["A|C"] == "conflict"
    c = b.study.analyse(b.view.model_copy(update={"ingroup_only": True}))
    assert c.topology.rows == [] and "comparison_ingroup" in c.warnings
    assert c.topology.metrics["ingroup"]["rooted"]["relative"] is None
    assert "does not recover" in draw(c).svg()
    assert len(list(c.topology.records())) == 9


def test_mismatches_and_unrooted_rejected():
    for other in ("(A,B,X);", "(A,B);", "(A,A,C);", "[&U](A,B,C);"):
        with pytest.raises(ValueError):
            compare("((A,B),C);", other)
    for p in (Project(alt_tree="ref"), Project(tree="ref", alt_root_on=["C"])):
        with pytest.raises(ValueError):
            Study(p, {"ref": Source("c.nwk", b"(A,B,C);")})
    with pytest.raises(ValueError, match="age intervals"):
        compare("((A,B),C);", "((A,B)[&95%HPD={2,5}],C);", alt_root_on=["C"])


def test_topology_does_not_modify_clock_or_assign_dates(tmp_path):
    second = "[&U](A:0.01,B:0.2,(C:0.1,D:0.3)98:0.5);"
    primary = "(((A:1,B:1):1,C:2):1,D:3);"
    r = Receipt(
        engine="ml",
        outputs={"tree": sha256(second.encode()).hexdigest()},
        job_sha256="1" * 64,
        stats={},
        parameters={},
        notes=[],
    )
    with pytest.raises(ValueError, match="rooting split"):
        compare(
            primary,
            second[4:],
            receipts=[r.model_copy(update={"outputs": {"tree": sha256(second[4:].encode()).hexdigest()}})],
        )
    x = compare(primary, second, ("C", "D"), alt_root_on=["D"], scale=10, receipts=[r])
    assert x.study.receipts == [r]
    assert x.topology.metrics["full"]["rooted"]["rf"] == 0
    assert x.tree.dated and x.tree.root.age == 30
    assert all(n.length is None and n.age == 0 for root in x.topology.scope.trees for n in root.walk())
    assert b"98" not in x.study.alt_rooted
    y = x.study.analyse(x.view.model_copy(update={"topology_focus": "A|B"}))
    assert "Highlight" in draw(y).svg()
    archive = report.save(y, tmp_path, "zip")
    with ZipFile(archive) as z:
        assert z.read("results/comparison_rooted.nwk") == x.study.alt_rooted
        assert b"unrooted" in z.read("results/topology.tsv")
        assert z.read("runtime/phytoflow/evolution/topology.py")
    z = report.restore(archive.read_bytes())
    assert z.view == y.view and z.topology.metrics == y.topology.metrics
    assert z.study.sources[z.study.project.alt_tree].data == second.encode()
    assert report.save(z, tmp_path, "table").read_text("utf-8-sig").startswith("scope\t")
