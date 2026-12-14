"""Hash sampling should not change genomic structure or leak Ks through overlaps."""

import json
from hashlib import sha256
from zipfile import ZipFile

import pytest

from phytoflow.evolution import report, worker
from phytoflow.evolution.family_cli import configure
from phytoflow.evolution.figures import draw
from phytoflow.evolution.jobs import FamilyPlan
from phytoflow.evolution.models import Pair, Project, View
from phytoflow.evolution.study import Source, Study

H1 = b"# Alignment 1: score=5 pvalue=0.01 N=2 a&b plus\nA 1 X 1 1\nB 2 Y 2 1\n"
H2 = b"# Alignment 2: score=8 pvalue=0.17 N=2 a&b plus\nA 1 X 1 1\nC 3 Z 3 1\n"
REVERSE = b"# Alignment 3: score=5 pvalue=0.09 N=2 b&a plus\nY 2 B 2 1\nX 1 A 1 1\n"


def fixture(tmp_path, self=True, n=1):
    path = tmp_path / "blocks.collinearity"
    path.write_bytes(H1 + H2 + (REVERSE if self else b""))
    labels = ["Bra", "Bra" if self else "Bol"]
    meta, target = worker.sample_targets(path, n, self, labels)
    ks = b"id1\tid2\tks_NG86\n" + b"".join(f"{x}\t{y}\t0.{i}\n".encode() for i, (x, y) in enumerate(target))
    meta["ks_sha256"] = sha256(ks).hexdigest()
    project = Project(
        pairs=[
            Pair(
                name="first",
                left=labels[0],
                right=labels[1],
                blocks="raw",
                ks="ks",
                ks_sample="manifest",
                lens1="lens",
                lens2="lens",
            )
        ]
    )
    data = {
        "raw": Source("complete", path.read_bytes()),
        "ks": Source("ks", ks),
        "manifest": Source("sample.json", json.dumps(meta).encode()),
        "lens": Source("lens", b"a\t20\t3\nb\t20\t3\n"),
    }
    return project, data, meta


@pytest.mark.parametrize("self", [False, True])
def test_overlap_and_replay(tmp_path, self):
    project, data, meta = fixture(tmp_path, self)
    st = Study(project, data)
    s = st.analyse(View(chart="ks", window=(0, 0.2)))
    a = s.current
    assert len(a.blocks) == 2 and a.in_sample == 1
    assert a.pair.sampled == a.hit == set(meta["selected"])
    assert a.fit["n"] == 1 and a.fit["median"] == pytest.approx(0.05)
    assert a.anchors == 4 and a.missing == 0
    other = next(iter(a.blocks.keys() - a.pair.sampled))
    assert a.blocks[other].ks is None and all(g.ks is None for g in a.blocks[other].anchors)
    b = st.analyse(View(mode="anchors", window=(0, 0.2))).current
    assert b.fit["n"] == 2 and not b.missing and b.hit == a.hit
    assert "Hash-sampled Ks" in draw(s).svg()
    assert st.analyse(View(max_p=0.001)).current.in_sample == 0
    if self:
        assert a.blocks["1"].filter_p == 0.09
        assert not st.analyse(View(max_p=0.05)).current.blocks
    path = report.save(s, tmp_path, "zip")
    replay = report.restore(path.read_bytes())
    assert replay.summary() == s.summary()
    with ZipFile(path) as z:
        tab = z.read("results/blocks.tsv").decode("utf-8-sig").splitlines()
        assert tab[0].endswith("sampled_for_Ks") and {row[-1] for row in tab[1:]} == {"1", "0"}
        assert b"SHA-256 rank" in z.read("results/methods.txt")


def test_deterministic_cap_and_reordered_self(tmp_path):
    project, data, meta = fixture(tmp_path, n=250)
    assert meta["sampled"] == meta["population"] == 2 and meta["raw_alignments"] == 3
    assert Study(project, data).analyse().current.in_sample == 2
    path = tmp_path / "other"
    path.write_bytes(REVERSE + H2 + H1)
    rotated, other = worker.sample_targets(path, 250, True, ["Bra", "Bra"])
    assert len(other) == 3 and set(rotated["selected"].values()) == set(meta["selected"].values())
    assert rotated["source"] != meta["source"]


@pytest.mark.parametrize(
    "kind", ["source", "left", "selected", "population", "raw_alignments", "ks_sha256", "foreign"]
)
def test_sample_metadata_is_checked(tmp_path, kind):
    project, data, meta = fixture(tmp_path)
    if kind == "foreign":
        raw = data["ks"].data + b"F\tG\t0.7\n"
        data["ks"] = Source("other", raw)
        meta["ks_sha256"] = sha256(raw).hexdigest()
    else:
        meta[kind] = None
    data["manifest"] = Source("sample.json", json.dumps(meta).encode())
    with pytest.raises(ValueError):
        Study(project, data)


def test_ks_limit_only_on_requested_pairs(tmp_path):
    cfg = worker.options({"engine": "wgdi", "parameters": {"self": True, "ks_limit": 40}})[1]
    with pytest.raises(ValueError, match="block limit"):
        worker.requirements("wgdi", cfg, ["a.gff", "hits.tsv"])
    for name in ["A", "B"]:
        d = tmp_path / name
        d.mkdir()
        for f in ["genes.gff", "cds.fa", "proteins.fa"]:
            (d / f).write_text("x")
    config = dict(
        name="Test",
        ingroup=["A"],
        outgroups=["B"],
        formats={"A": "wgdi", "B": "wgdi"},
        pairs=[("A", "A"), ("A", "B")],
        parameters={"ks_limit": 40},
    )
    with pytest.raises(ValueError, match="Enable Ks"):
        FamilyPlan(**config).manifest()
    plan = FamilyPlan(**config, ks="self").manifest()
    one, files = configure(tmp_path, plan, 1)
    assert one["selection"]["sample_taxa"] == ["A", "A"] and "all.cds" in files
    two, files = configure(tmp_path, plan, 2)
    assert not two["parameters"]["ks_limit"] and "all.cds" not in files
