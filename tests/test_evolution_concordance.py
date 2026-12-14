import hashlib
from zipfile import ZipFile

import pytest

from phytoflow.evolution import report
from phytoflow.evolution.figures import draw
from phytoflow.evolution.models import Project, Receipt, View
from phytoflow.evolution.study import Source, Study


def study(genes, tree="((A,B),(C,D));", **kwargs):
    return Study(
        Project(tree="tree", gene_trees="g", **kwargs),
        {"tree": Source("main.nwk", tree.encode()), "g": Source("genes.treefile", genes.encode())},
    )


def test_suppress_root_and_distinguish_missing_unresolved_and_nni(tmp_path):
    data = study(
        "locus\tnewick\nMatch\t[&U]((B,A),C,D);\nFlip\t((C,A),(D,B));\nFlip2\t((C,B),A,D);\n"
        "Maybe\t(A,B,C,D);\nNoD\t(A,B,C);\n"
    )
    cf = data.concordance
    assert len(cf.rows) == 1
    r = cf.rows[0]
    assert set(r["branches"]) == {"A|B", "C|D"}
    assert r["groups"] == list("ABCD")
    assert r["counts"] == [1, 1, 1, 1, 1]
    assert r["gcf"] == 25 and r["n"] == 4
    assert cf.partial == cf.unresolved == 1
    s = data.analyse(View(chart="concordance", concordance_edge="C|D", gene_index=5))
    assert cf.info(s.view)["vote"] == "missing"
    assert "gCF" in draw(s).svg()
    assert "AC" in next(row for row in cf.vote_rows() if row[1] == "Flip")
    path = report.save(s, tmp_path, "zip")
    with ZipFile(path) as z:
        assert b"missing" in z.read("results/gene_tree_votes.tsv")
        assert b"gCF_percent" in z.read("results/concordance.tsv")
    t = report.restore(path.read_bytes())
    assert t.study.concordance.rows == cf.rows and t.view == s.view
    assert report.save(t, tmp_path, "table").read_text(encoding="utf-8-sig").startswith("edge\t")


def test_one_representative_per_group_is_enough():
    # Outgroup can be a grade. Removing D while keeping E loses only the split between D and E.
    data = study("((A,B),C,E);\n[&U](B,A,(C,E));", "((((A,B),C),D),E);")
    cf = data.concordance
    ab = cf.rows[cf.lookup["A|B"]]
    assert ab["n"] == 2 and ab["gcf"] == 100
    deep = cf.rows[cf.lookup["A|B|C"]]
    assert deep["n"] == 0 and deep["gcf"] is None and deep["counts"][-1] == 2
    s = data.analyse(View(outgroups=["E", "D"], ingroup_only=True, chart="concordance"))
    assert s.study.concordance.metrics == cf.metrics and "all taxa" in draw(s).svg()


def test_root_independence_and_manual_multifurcation():
    genes = "((A,B),(C,D));\n(A,B,(D,C));"
    for ref in ("((A,B),(C,D));", "(B,A,(C,D));", "(((A,B),C),D);"):
        assert study(genes, ref).concordance.rows[0]["gcf"] == 100
    with pytest.raises(ValueError, match="resolved"):
        study(genes, "(A,B,C,D);")
    s = study(genes, "((A,B),C,(D,E,F));").analyse()
    assert "unresolved_edges" in s.warnings
    assert s.study.concordance.skipped == 1


@pytest.mark.parametrize(
    "bad",
    [
        "(A,B,X);",
        "(A,B,C,C);",
        "(A,B,C,D)",
        "locus\tnewick\n",
        "locus\tnewick\nR\t(A,B,C);\nR\t(A,B,D);",
        "(A,B);(B,C);",
    ],
)
def test_malformed_input(bad):
    with pytest.raises(ValueError):
        study(bad)


def test_support_links_only_to_hashed_bipartitions():
    newick = "(A:0.5,B:0.7,(C:0.2,D:0.4)98.1/100:0.3);"
    g = "(A,B,(C,D));"
    data = study(g, newick, root_on=["D"])
    assert not data.concordance.rows[0]["support"]
    hashes = {k: hashlib.sha256(v.encode()).hexdigest() for k, v in (("tree", newick), ("gene_trees", g))}
    receipt = Receipt(
        engine="ml",
        parameters={"supports": True, "gene_trees": True},
        stats={},
        notes=[],
        outputs=hashes,
        job_sha256="1" * 64,
    )
    data = study(g, newick, root_on=["D"], receipts=[receipt])
    assert data.concordance.rows[0]["support"] == "98.1/100"
    assert not study(g + "\n", newick, root_on=["D"], receipts=[receipt]).receipts
    # Tree labels are looked up by split after dating, not by node number.
    data = Study(
        Project(tree="t", alt_tree="ml", alt_root_on=["D"], gene_trees="g", receipts=[receipt]),
        {
            "t": Source("dates.nwk", b"(((A:1,B:1):1,C:2):1,D:3);"),
            "ml": Source("ml.nwk", newick.encode()),
            "g": Source("genes", g.encode()),
        },
    )
    assert data.concordance.rows[0]["support"] == "98.1/100"
    assert data.concordance.ml_source == "alt_tree"
    s = data.analyse(View(chart="concordance", outgroups=["D"], gene_index=100))
    assert s.view.gene_index == 1
