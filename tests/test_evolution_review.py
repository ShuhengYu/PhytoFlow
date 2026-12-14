"""The one-file review is script-free, deterministic and independent of input paths."""

from base64 import b64decode
from html.parser import HTMLParser
from zipfile import ZipFile

from phytoflow.evolution import report, review
from phytoflow.evolution.demo import simulated
from phytoflow.evolution.models import Pair, Project, View
from phytoflow.evolution.study import Source, Study


class Audit(HTMLParser):
    image = None
    protected = False

    def handle_starttag(self, tag, attrs):
        assert tag not in {"a", "embed", "script", "iframe", "base", "object", "link", "form"}
        params = dict(attrs)
        assert all(not k.startswith("on") for k in params)
        if tag == "img":
            assert not self.image
            prefix, data = params["src"].split(",")
            assert prefix == "data:image/svg+xml;base64"
            self.image = b64decode(data, validate=True)
        else:
            assert "src" not in params
        if params.get("http-equiv") == "Content-Security-Policy":
            assert params["content"] == review.POLICY
            self.protected = True


def test_snapshot_and_replay_are_identical(tmp_path):
    s = simulated()
    page = report.save(s, tmp_path, "html").read_bytes()
    with ZipFile(report.save(s, tmp_path, "zip")) as z:
        assert page == z.read("results/review.html")
        assert z.read("results/methods.txt") == review.methods(s).encode()
        assert "runtime/phytoflow/evolution/review.py" in z.namelist()
        assert b"SIMULATION" in page
        assert b"Cle, Cpa" in page
        assert b"91 / 142" in page
        assert b"UFBoot" in page
        assert b"Robinson" in z.read("results/methods.txt")
        audit = Audit()
        audit.feed(page.decode())
        assert audit.image == z.read("results/current.svg")
        assert audit.protected
    restored = report.restore((tmp_path / "PhytoFlow_Evolution.zip").read_bytes())
    assert report.save(restored, tmp_path, "html").read_bytes() == page


def test_report_escapes_user_strings_and_keeps_roles(tmp_path):
    project = Project(
        name="</title><script>alert(1)</script>",
        scope="<img src=x onerror=y>",
        tree="t",
        root_on=["C"],
        pairs=[Pair(name="<>", left="A", right="A", ks="k")],
    )
    data = {
        "t": Source("unrelated_raw_filename.nwk", b"(A,B,C);"),
        "k": Source("gene.ks", b"id1\tid2\tks_NG86\na\tb\t0\n"),
    }
    s = Study(project, data).analyse(View(chart="ks", outgroups=["C"]))
    out = report.save(s, tmp_path, "html").read_text(encoding="utf8")
    audit = Audit()
    audit.feed(out)
    assert audit.protected and audit.image
    assert "unrelated_raw_filename" not in out
    assert "&lt;script&gt;" in out and "&lt;img" in out
    assert "the split at C" in out and "input gene pairs" in out
    assert "SIMULATION" not in out and "CAFE5" not in out
    assert "外类群" in out and "内群" in out


def test_unassigned_tree_does_not_invent_times():
    s = Study(Project(tree="t"), {"t": Source("data", b"(A,B);")}).analyse()
    snapshot = review.render(s, b"<svg/>").decode("utf8")
    assert "未指定外类群" in snapshot
    assert "topology" in snapshot and "calibration " not in snapshot.lower()
    assert "Gaussian" not in snapshot
