"""Publications, offline portability, native save and non-execution boundaries."""
import base64
import io
import json
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile

import pytest
from fastapi.testclient import TestClient

from phytoflow.api.app import create_app
from phytoflow.research import figure_book as books
from phytoflow.research.figure_svg import static_svg

API = "/api/figures/"
SVG = """<svg xmlns="http://www.w3.org/2000/svg" width="400pt" height="230pt">
  <metadata>unnecessary author info</metadata>
  <defs><path id="gene" d="M0,0L11,0Z" /><clipPath id="frame"><rect width="8" height="8"/></clipPath></defs>
  <g clip-path="url(#frame)"><use href="#gene" style="fill: #abc;stroke: none;"/></g>
  <text x="34" y="10">Test &lt;X&gt; <tspan>β</tspan> &amp; α</text></svg>"""


def project():
    return dict(title='Example "植物" <panel>', intro="Wash & check", lang="en", columns=2, items=[
        dict(name="G1 <1>", source="Genomes", caption="A&B\n<caption>", svg=SVG, full=True, demo=True),
        dict(name="G2", source="Network", svg=SVG, demo=False, method="Software version"),
        dict(name="复核", source="Charts", svg=SVG)])


@pytest.fixture()
def api(tmp_path):
    with TestClient(create_app(tmp_path, "token123"), headers={"X-PhytoFlow-Token":"token123"}) as c:
        yield c


def test_panel_id_isolation_and_replay(tmp_path):
    p = books.Book.model_validate(project())
    raw = books.plate(p)
    root = ET.fromstring(raw)
    ns = "{http://www.w3.org/2000/svg}"
    a, b, c = root.findall(ns+"svg")
    assert float(a.get("width")) > 2*float(b.get("width"))
    assert float(a.get("y")) < float(b.get("y")) == float(c.get("y"))
    assert float(b.get("x")) < float(c.get("x"))
    for letter, elem in zip("ABC", (a,b,c)):
        xml = ET.tostring(elem)
        assert f"url(#{letter}_frame)".encode() in xml and f"#{letter}_gene".encode() in xml
        assert "β & α" in "".join(elem.itertext())
    assert b"author info" not in raw
    assert b"Synthetic" in raw and b"Verify origin" in raw
    path = books.write_book(p, tmp_path, "zip")
    q = books.reopen(path.read_bytes())
    assert books.plate(q) == raw
    with ZipFile(path) as z:
        assert z.testzip() is None and len(z.namelist()) == 8
        assert json.loads(z.read("manifest.json"))["schema"] == "phytoflow-book-1"
        for f in ("Report.html", "Slides.html"):
            content = z.read(f)
            assert b"<script" not in content and b"<img" in content
            assert b"data:image/svg+xml;base64," in content
            assert b"Content-Security-Policy" in content and b"default-src 'none'" in content
            assert b"&lt;caption&gt;" in content and b"User data" in content


@pytest.mark.parametrize("element",[
    "<script/>", "<foreignObject/>", '<image href="file:test"/>', '<g onclick="ignored"/>',
    '<use href="https://example.invalid/s.svg"/>', '<path style="fill:url(#resource)"/>',
    '<path fill="url(external)"/>', '<path clip-path="url(#gone)"/>', '<use href="#gone"/>',
    '<g id="n"><use href="#n"/></g>', '<path id="dup"/><g id="dup"/>', '<g>'*40+'</g>'*40,
    '<image href="data:image/png;base64,Zm9v"/>', '<image href="data:image/svg+xml;base64,Zm9v"/>',
    '<animate attributeName="x"/>', '<g transform="not-a-transform"/>',
])
def test_nonpassive_not_accepted(element):
    with pytest.raises(ValueError):
        static_svg('<svg viewBox="0 0 100 100">'+element+"</svg>")


@pytest.mark.parametrize("raw", [
    '<svg width="0" height="2"/>', '<svg viewBox="0 0 1 nan"/>', '<svg viewBox="0 0 1 inf"/>',
    '<!DOCTYPE svg><svg viewBox="0 0 1 1"/>', "<html/>", "<svg>", ""])
def test_invalid_figure(raw):
    with pytest.raises(ValueError):
        static_svg(raw)


def test_reopen_does_not_open_bundled_html(api):
    meta = api.post(API+"zip", json=project()).json()
    blob = api.get(meta["file"]).content
    with ZipFile(io.BytesIO(blob)) as z:
        files = {k: z.read(k) for k in z.namelist()}

    def reopen(changes):
        buf = io.BytesIO()
        with ZipFile(buf, "w") as z:
            for k, v in {**files, **changes}.items():
                z.writestr(k, v)
        return api.post(API+"reopen", content=buf.getvalue())

    assert reopen({"figure_book.json":files["figure_book.json"]+b" "}).status_code == 422
    assert reopen({"figures/A.svg":files["figures/B.svg"]+b" "}).status_code == 422
    assert reopen({"../other":b"ignored"}).status_code == 422
    good = reopen({"Report.html":b"ignore-me", "Figure.svg":b"ignore-me"})
    assert good.status_code == 200 and b"ignore-me" not in good.content
    for item in good.json()["items"]:
        assert len(item["hash"]) == 64 and not item["raster"]


def test_artifact_registration_and_limits(api, monkeypatch):
    for action, fmt in [("zip","zip"), ("slides","html"), ("html","html"), ("svg","svg")]:
        response = api.post(API+action, json=project())
        assert response.is_success, response.text
        meta = response.json()
        assert meta["format"] == fmt and meta["name"].endswith("."+fmt)
        assert "no-store" in response.headers["cache-control"]
        path = api.app.state.chart_manager.resolve_render_file(meta["render_id"], fmt)
        assert api.get(meta["file"]).content == path.read_bytes()
    assert api.post(API+"single", content=SVG).json()["format"] == "svg"
    assert api.post(API+"table", content="gene\tgroup\ng\tF1\n").json()["format"] == "table"
    assert api.post(API+"table", content=b"no table").status_code == 422
    assert api.post(API+"webm", content=b"no video").status_code == 422
    assert api.post(API+"mp4", content=b"no video").status_code == 422
    assert api.post(API+"another", json={}).status_code == 404
    for values in ({"items":[]}, {"columns":4}, {"items":project()["items"]*7},
                   {"columns":True}, {"title":"x"*181}, {"title":"\x00"}):
        assert api.post(API+"zip", json={**project(), **values}).status_code == 422
    monkeypatch.setattr(books, "MAX_BYTES", 3)
    for action in ["zip", "svg", "slides", "html"]:
        assert api.post(API+action, json=project()).status_code == 422
    api.headers.pop("X-PhytoFlow-Token")
    assert api.post(API+"zip", json=project()).status_code == 401


@pytest.mark.parametrize("value, expected",[
    ("", ""), (None,""), ([], ""), ((),""), (["/a/b"], "/a/b"), (("/tmp/示例",),"/tmp/示例"),
    ("/Users/demo/项目.tsv", "/Users/demo/项目.tsv"), (Path("foo.tsv"),"foo.tsv")])
def test_dialog_path(value, expected):
    from phytoflow.main import _chosen_path
    assert _chosen_path(value) == expected


def test_research_and_wgcna_native_zip(api):
    inp = dict(primary="group_id\tone\ttwo\ng1\t2\t1\ng2\t0\t1", synthetic=True)
    result = api.post("/api/research/pan?export=true&native=true", json=inp)
    assert result.is_success, result.text[:140]
    meta = result.json()
    assert meta["name"] == "PhytoFlow_pan_demo.zip"
    with ZipFile(io.BytesIO(api.get(meta["file"]).content)) as z:
        assert json.loads(z.read("inputs.json"))["synthetic"] is True
    demo = Path(__file__).resolve().parents[1] / "frontend" / "wgcna-example.zip"
    with ZipFile(demo) as z:
        body = {**json.loads(z.read("manifest.json"))["settings"], "expression":z.read("expression.tsv").decode(),
                "traits":z.read("design.txt").decode(), "synthetic":True}
    result = api.post("/api/coexpression/kit?native=true", json=body)
    assert result.is_success, result.text[:180]
    kit = result.json()
    assert kit["name"] == "PhytoFlow_WGCNA_kit.zip"
    with ZipFile(io.BytesIO(api.get(kit["file"]).content)) as z:
        assert {"manifest.json", "fit.R", "expression.tsv"} <= set(z.namelist())


@pytest.mark.parametrize("mode",["focus","portrait","compare"])
@pytest.mark.parametrize("count",range(1,5))
def test_summary_sheet_geometry_and_roundtrip(tmp_path,mode,count):
    request = project()
    request["items"].append(request["items"][1])
    request["brief"] = dict(panels=[0,3,1,2][:count], notes=["a", "b", "c", "d"],
                            scope="Real text · β · A < B", result="Only a demonstration", layout=mode)
    book = books.Book.model_validate(request)
    over = books.brief_svg(book, preview=True)
    assert over["width"] == (1240 if mode=="portrait" else 1680)
    assert len(over["slots"]) == count and not over["shortened"]
    for i, a in enumerate(over["slots"]):
        assert a["x"]>0 and a["y"]>0 and a["w"]>0 and a["h"]>0
        assert a["x"]+a["w"]<over["width"] and a["y"]+a["h"]<over["height"]
        for b in over["slots"][i+1:]:
            assert (a["x"]+a["w"]<b["x"] or b["x"]+b["w"]<a["x"] or
                    a["y"]+a["h"]<b["y"] or b["y"]+b["h"]<a["y"])
    raw = books.brief_svg(book)
    assert b"A &lt; B" in raw and b"Synthetic" in raw and b"Only a demonstration" in raw
    assert b"panel_A_frame" in raw and (b"panel_D_frame" in raw)==(count>=2)
    data = books.write_book(book, tmp_path, "zip").read_bytes()
    with ZipFile(io.BytesIO(data)) as z:
        assert z.read("Brief.svg")==raw
        report = z.read("Report.html")
        assert b'class="cover"' in report and b"counter(page)" in report
        cover = report.split(b'class="cover"', 1)[1].split(b'base64,', 1)[1].split(b'"', 1)[0]
        assert base64.b64decode(cover) == raw
        assert b'class="cover"' not in z.read("Slides.html")
    assert books.brief_svg(books.reopen(data))==raw


def test_brief_api_keeps_panels_bound(api):
    doc=project()
    brief=dict(notes=["", "", "end"],panels=[1,2],title="X"*180)
    doc["brief"]=brief
    assert api.post(API+"layout",json=doc).json()["shortened"]
    raw = api.get(api.post(API+"brief",json=doc).json()["file"]).content
    assert b"panel_C_frame" in raw and b"panel_A_frame" not in raw
    for fault in ({"notes":[]},{"panels":[1,1]},{"panels":[-1]},{"panels":[3]}, {"palette":"other"}):
        assert api.post(API+"brief",json={**doc,"brief":{**brief,**fault}}).status_code==422
    assert api.post(API+"image",content=b"unrecognized").status_code==422


@pytest.mark.parametrize("cap", ["MAX_ZIP", "MAX_EXPANDED", "MAX_SVG"])
def test_oversized_export_never_returns_unreadable_book(tmp_path, monkeypatch, cap):
    monkeypatch.setattr(books, cap, 1)
    with pytest.raises(ValueError):
        books.write_book(books.Book.model_validate(project()), tmp_path, "zip")


def test_device_drafts_are_opt_in_versioned_and_passive(tmp_path):
    import sqlite3
    url = API+"drafts"
    path = tmp_path/"report-drafts"/"reports.sqlite3"
    hdr = {"X-PhytoFlow-Token": "reports"}
    with TestClient(create_app(tmp_path, "reports"), headers=hdr) as c:
        send = lambda op, **params: c.post(url, json={"operation": op, **params})
        assert send("list").json()["items"] == [] and not path.exists()
        assert c.post(API+"zip", json=project()).status_code == 200 and not path.exists()
        doc = project()
        doc["brief"] = dict(notes=["x", "y", "z"], panels=[1], result="Conclusion")
        saved = send("save", project=doc)
        assert saved.status_code == 200 and "no-store" in saved.headers["cache-control"]
        ref = {k: saved.json()[k] for k in ("key", "revision")}
        with sqlite3.connect(path) as db:
            data = db.execute("SELECT content FROM drafts").fetchone()[0]
            with ZipFile(io.BytesIO(data)) as z:
                assert not any(name.endswith(".html") for name in z.namelist())
                assert len(z.namelist()) == 5
        db.close()
    with TestClient(create_app(tmp_path, "reports"), headers=hdr) as c:
        response = send("list").json()
        assert response["total"] == 1 and "content" not in response["items"][0]
        recovered = send("open", **ref).json()
        assert recovered["brief"]["notes"] == ["x", "y", "z"] and all("hash" in item for item in recovered["items"])
        doc["title"] = "Another window"
        updated = send("save", project=doc, **ref).json()
        assert updated["revision"] == 2
        assert send("save", project=project(), **ref).status_code == 422
        assert send("open", **ref).status_code == 422
        assert send("remove", **ref).status_code == 422
        ref["revision"] = 2
        assert send("open", **ref).json()["title"] == "Another window"
        assert send("remove", **ref).json()["removed"]
        assert send("list").json()["total"] == 0
        assert send("save", project=doc, **ref).status_code == 422
        assert send("open", key="../escape", revision=1).status_code == 422
        assert send("save", key=ref["key"], project=doc).status_code == 422
        c.headers.pop("X-PhytoFlow-Token")
        assert send("list").status_code == 401
        assert send("save", project=doc).status_code == 401


def test_drafts_reject_invalid_data_and_paginate(api, monkeypatch):
    from phytoflow.research import figure_drafts
    monkeypatch.setattr(figure_drafts, "PAGE", 2)
    url = API+"drafts"
    for i in range(3):
        assert api.post(url, json=dict(operation="save", project={**project(), "title": str(i)})).status_code == 200
    result = api.post(url, json=dict(operation="list", page=1)).json()
    assert result["page"] == 1 and len(result["items"]) == 1
    doc = project()
    doc["items"][0]["svg"] = '<svg width="10" height="10"><script/></svg>'
    assert api.post(url, json=dict(operation="save", project=doc)).status_code == 422
    assert api.post(url, json=dict(operation="list")).json()["total"] == 3


def test_optional_talk_is_separate_roundtrip_and_safe(tmp_path):
    raw = project()
    raw["items"][0]["talk"] = "Keep short <img src=x> & α"
    book = books.Book.model_validate(raw)
    path = books.write_book(book, tmp_path, "zip")
    with ZipFile(path) as z:
        data = json.loads(z.read("figure_book.json"))
        assert data["items"][0]["talk"] == raw["items"][0]["talk"]
        assert "talk" not in data["items"][1]
        report, slides = z.read("Report.html"), z.read("Slides.html")
        assert b"&lt;caption&gt;" in report and b"Keep short" not in report
        assert b"Keep short &lt;img src=x&gt; &amp;" in slides
        assert b"&lt;caption&gt;" not in slides and b"<img src=x>" not in slides
    reopened = books.reopen(path.read_bytes())
    assert reopened.items[0].talk == raw["items"][0]["talk"]
    assert reopened.items[0].caption == raw["items"][0]["caption"]
    assert reopened.items[1].talk == ""
    assert books.plate(book) == books.plate(books.Book.model_validate(project()))


@pytest.mark.parametrize("value", ["\x01not-allowed", "a"*321, ["not text"], None])
def test_talk_length_and_plain_text(value):
    data = project()
    data["items"][1]["talk"] = value
    with pytest.raises(ValueError):
        books.Book.model_validate(data)


def test_empty_presentation_text_uses_full_caption():
    data = project()
    data["items"][0]["talk"] = " \t "
    book = books.Book.model_validate(data)
    assert b"&lt;caption&gt;" in books.html_book(book, book.figures(), slides=True)
