"""C3 acceptance matrix. Fixed synthetic geometry, local chart engine, no network."""

from __future__ import annotations

from copy import deepcopy
from io import BytesIO
import json
import math
import stat
import threading
import xml.etree.ElementTree as ET
from zipfile import ZipFile, ZipInfo

from fastapi import FastAPI
from fastapi.testclient import TestClient
from PIL import Image
import pytest

from phytoflow.api.panel_composer import install_panel_composer
from phytoflow.charts import engine
from phytoflow.charts.composer import bundle, fonts, layout, output, sources, svg
from phytoflow.charts.composer.policy import (FORMAT, MIB, PT, REQUEST_CANCELLED, ComposerError,
                                             canonical, fingerprint)
from phytoflow.charts.composer.service import Composer
from phytoflow.core.archive_data import digest

SAMPLE = b'''<svg viewBox="-10 -20 200 100" width="2in" height="72pt">
<defs><clipPath id="c"><rect x="-10" y="-20" width="200" height="100"/></clipPath>
<path id="mark" d="M 5 0 L 70 20" fill="none" stroke="green"/></defs>
<g clip-path="url(#c)"><use href="#mark" x="5" y="10"/></g>
<text x="4" y="55" font-family="DejaVu Sans" font-size="9px">Leaf area</text></svg>'''
SECOND = b'''<svg viewBox="20 10 100 80"><circle cx="50" cy="34" r="12" fill="#325678"/>
<text x="24" y="70" style="font-family: DejaVu Sans; font-size: 8px">Expression</text></svg>'''


def plan(handles=None):
    ids = handles or [f"ps_{i:024x}" for i in range(4)]
    return dict(format=FORMAT, revision=4,
                page=dict(preset="double", width_mm=180, height_mm=140, max_height_mm=230),
                grid=dict(rows=2, cols=2, row_weights=[1, 1], col_weights=[2, 1],
                          margins_mm=[5]*4, gap_x_mm=4, gap_y_mm=4),
                labels=dict(font_family="DejaVu Sans", size_pt=8, band_mm=5, align="left", weight="bold"),
                panels=[dict(panel_id=f"cell{i+1}", source_id=s, row=i//2, col=i%2) for i, s in enumerate(ids)])


def geometry(model):
    checked = layout.normalize(model)
    local = [sources.static(SAMPLE if i % 2 == 0 else SECOND) for i in range(len(checked["panels"]))]
    return layout.geometry(checked, local, layout.measure(checked, fonts.Fonts()))


def installed(folder):
    manager = engine.BioChartManager(folder)
    if not hasattr(manager, "snapshot_chart"):
        # Track-only fixture for the frozen engine. Integrated tests use D's
        # actual lease and fingerprint implementation without patching it.
        def snapshot(render_id):
            files = manager._renders[render_id]
            return {key: files[key].read_bytes() for key in ("svg", "recipe", "zip", "table") if key in files}
        manager.snapshot_chart = snapshot
    return manager


def render_pair(manager):
    chart = "rank_enrichment"
    raw = "gene_id\tmetric\thit\nL1\t3\t1\nL3\t1\t0\nL2\t1\t1\nL4\t-1\t0\nL5\t-2\t0\nL6\t-3\t1\n"
    table = manager.parse_upload(chart_id=chart, filename="private-name.tsv", content_text=raw)
    out = []
    for extra in ({}, dict(style_schema=2, width_mm=180, height_mm=140,
                           font_family="DejaVu Sans", peak_rule="first", weight="equal")):
        result = manager.render_chart(chart_id=chart, dataset_id=table["dataset_id"], mapping=table["suggested_mapping"],
                                      options=dict(dpi=120, **extra))
        out.append({key: result[key] for key in ("render_id", "input_sha256")})
    return out


@pytest.fixture(scope="module")
def charts(tmp_path_factory):
    instance = installed(tmp_path_factory.mktemp("composer_charts"))
    pair = render_pair(instance)
    yield instance, pair
    instance.close()


@pytest.fixture
def session(tmp_path):
    manager = installed(tmp_path)
    service = Composer(manager)
    yield service
    service.close()
    manager.close()


def add_pair(session, pair=(SAMPLE, SECOND)):
    return [session.add_svg(data)["source_id"] for data in pair]


def bind(p):
    return {key: p[key] for key in ("preview_id", "recipe_sha256", "revision")}


def export_request(preview, fmt, **opts):
    warnings = [w["warning_id"] for w in preview["audit"] if w["severity"] == "warning"]
    return dict(bind(preview), format=fmt, acknowledged=warnings, **opts)


def exported(session, preview, fmt, **opts):
    result = session.export(export_request(preview, fmt, **opts))
    data = session.charts.resolve_render_file(result["render_id"], fmt).read_bytes()
    assert digest(data) == result["sha256"] and len(data) == result["bytes"]
    return data


def stacked_files(raw):
    with ZipFile(BytesIO(raw)) as z:
        return {name: z.read(name) for name in z.namelist()}


def packed(files):
    out = BytesIO()
    with ZipFile(out, "w") as z:
        for key, val in files.items():
            z.writestr(key, val)
    return out.getvalue()


def rehash(files, name):
    manifest = json.loads(files["manifest.json"])
    manifest["files"][name].update(bytes=len(files[name]), sha256=digest(files[name]))
    files["manifest.json"] = canonical(manifest)


# 16 physical layout, ordering and lettering checks.


def test_single_column_bounds():
    for w in (85, 87, 89, 84.99, 89.01):
        model = plan()
        model["page"].update(preset="single", width_mm=w)
        if 85 <= w <= 89:
            assert geometry(model)["page_mm"][0] == w
        else:
            with pytest.raises(ComposerError):
                layout.normalize(model)


def test_double_column_bounds():
    for w in (178, 180, 183, 177.99, 183.01):
        model = plan()
        model["page"]["width_mm"] = w
        if 178 <= w <= 183:
            assert geometry(model)["page_mm"][0] == w
        else:
            with pytest.raises(ComposerError):
                layout.normalize(model)


def test_custom_upper_and_lower_limits():
    model = plan()
    model["page"].update(preset="custom", width_mm=406.4, height_mm=355.6, max_height_mm=355.6)
    assert geometry(model)["page_pt"] == pytest.approx([1152, 1008])
    model["page"].update(width_mm=45, height_mm=35)
    assert layout.normalize(model)["page"]["width_mm"] == 45
    for w in (44.99, 406.41):
        model["page"]["width_mm"] = w
        with pytest.raises(ComposerError):
            layout.normalize(model)


def test_no_silent_page_height_reduction():
    for height, cap in [(34.99, 230), (120, 119.99), (231, 231), (230, 355.6)]:
        model = plan()
        model["page"].update(height_mm=height, max_height_mm=cap)
        with pytest.raises(ComposerError) as error:
            layout.normalize(model)
        assert error.value.detail["field"].startswith("page.")


def test_physical_fields_reject_bool_nonfinite_and_excess_digits():
    for value in (True, 179.999, float("nan"), float("inf"), "180", None):
        model = plan()
        model["page"]["width_mm"] = value
        with pytest.raises(ComposerError):
            layout.normalize(model)
    model = plan()
    model["grid"]["gap_y_mm"] = .001
    with pytest.raises(ComposerError):
        layout.normalize(model)


def test_grid_and_panel_counts_are_explicit():
    for key, val in (("rows", 5), ("cols", 0), ("rows", True), ("gap_x_mm", 20.01), ("margins_mm", [0]*3)):
        model = plan()
        model["grid"][key] = val
        with pytest.raises(ComposerError):
            layout.normalize(model)
    for ids in (["ps_" + "a"*24], ["ps_" + "a"*24]*17):
        with pytest.raises(ComposerError):
            layout.normalize(plan(ids))


def test_distinct_panel_names_and_nonoverlapping_cells():
    for updates in (dict(panel_id="cell1"), dict(panel_id="../p"), dict(panel_id="9file"),
                    dict(panel_id="x"*33), dict(row=0, col=0), dict(row=-1), dict(col=2)):
        model = plan()
        model["panels"][1].update(updates)
        with pytest.raises(ComposerError):
            layout.normalize(model)


def test_grid_weights_have_exact_lengths_and_ranges():
    for weights in ([0, 1], [.099, 1], [100.01, 1], [1, False], [1], [1, 2, 3], [1, math.nan]):
        model = plan()
        model["grid"]["row_weights"] = weights
        with pytest.raises(ComposerError):
            layout.normalize(model)
    model = plan()
    model["grid"]["row_weights"] = [.1, 100]
    assert layout.normalize(model)["grid"]["row_weights"] == [.1, 100]


def test_contract_weighted_grid_and_physical_units():
    geo = geometry(plan())
    assert geo["col_widths_mm"] == pytest.approx([110.66666666667, 55.33333333333])
    assert geo["row_heights_mm"] == [63, 63]
    assert geo["panels"][0]["content_pt"][3]/PT == pytest.approx(58)
    assert geo["page_pt"][0] == pytest.approx(510.23622047)
    assert geo["css_pixels"][0] == pytest.approx(680.31496063)


def test_negative_and_nonzero_origins_are_mapped_once():
    a, b, *_ = geometry(plan())["panels"]
    for xy, expected in [((-10,-20), (5,11.33333333)), ((190,80), (115.66666667,66.66666667))]:
        assert [(n*a["scale"] + t)/PT for n, t in zip(xy,(a["tx"],a["ty"]))] == pytest.approx(expected)
    assert b["view_box"][:2] == [20, 10]
    assert 20*b["scale"] + b["tx"] == pytest.approx(b["content_pt"][0] + b["padding_pt"][3])


def test_reordering_reassigns_letters_in_reading_order():
    model = plan()
    model["panels"].reverse()
    assert [p["panel_id"] for p in layout.normalize(model)["panels"]] == ["cell1","cell2","cell3","cell4"]
    model["panels"][0]["row"], model["panels"][-1]["row"] = 0, 1
    model["panels"][0]["col"], model["panels"][-1]["col"] = 0, 1
    assert layout.normalize(model)["panels"][0]["panel_id"] == "cell4"
    assert "".join(p["letter"] for p in geometry(model)["panels"]) == "ABCD"


def test_empty_cells_keep_area_without_consuming_letters():
    model = plan()
    model["panels"] = model["panels"][1:3]
    a, b = geometry(model)["panels"]
    assert a["letter"] == "A" and a["col"] == 1
    assert b["letter"] == "B" and b["row"] == 1 and b["cell_mm"][0] == 5


def test_labels_fit_measured_shared_band():
    model = plan()
    model["labels"].update(size_pt=14, band_mm=1)
    geo = geometry(model)
    a, b, *_ = geo["panels"]
    assert a["baseline_pt"] == b["baseline_pt"]
    assert a["band_mm"] > 1 and a["label"]["font-size"] == "14"
    assert (a["baseline_pt"]-geo["metrics"]["ascent_pt"])/PT >= 5.5 - 1e-8
    assert a["baseline_pt"] + geo["metrics"]["descent_pt"] <= a["content_pt"][1] - .5*PT + 1e-8


def test_too_dense_or_colliding_grid_is_blocked():
    for updates in (dict(margins_mm=[40]*4, gap_y_mm=20), dict(col_weights=[.1, 100])):
        model = plan()
        model["grid"].update(updates)
        with pytest.raises(ComposerError) as error:
            geometry(model | {"labels": dict(model["labels"], band_mm=15)})
        assert error.value.detail["code"] == "too_small"


def test_horizontal_label_alignment_and_insets():
    for alignment, expected in [("left", 6), ("center", 5+166/3), ("right", 4+332/3)]:
        model = plan()
        model["labels"]["align"] = alignment
        caption = geometry(model)["panels"][0]["label"]
        assert float(caption["x"])/PT == pytest.approx(expected)
        assert caption["font-size"] == "8" and caption["font-weight"] == "bold"
    for k, v in [("size_pt", 5), ("size_pt", 15), ("align", "justify"), ("weight", "normal"), ("band_mm", 16)]:
        model = plan()
        model["labels"][k] = v
        with pytest.raises(ComposerError):
            layout.normalize(model)


def test_fingerprint_omits_handles_and_normalizes_numbers():
    a = plan()
    b = deepcopy(a)
    b.update(revision=900)
    for p in b["panels"]:
        p.update(source_id="ps_" + "a"*24, panel_id="changed" + str(p["row"]) + str(p["col"]))
    materials = [sources.static(SAMPLE)] * 4
    comp = layout.composition(a, materials)
    assert fingerprint(comp) == fingerprint(layout.composition(b, materials))
    assert b"ps_" not in canonical(comp) and b"revision" not in canonical(comp)
    assert canonical([1., 1e-7, -0., .50]) == b"[1,0.0000001,0,0.5]"
    b["grid"]["col_weights"] = [1, 1]
    assert fingerprint(comp) != fingerprint(layout.composition(b, materials))


# 18 source-grammar, resource, snapshot and session checks.


def rejected(*fragments):
    for fragment in fragments:
        with pytest.raises(ComposerError):
            svg.clean(('<svg viewBox="0 0 100 100">' + fragment + "</svg>").encode())


def test_xml_declaration_entities_and_trusted_dtd_exception():
    assert svg.clean(b'<?xml version="1.0" encoding="utf-8"?>' + SAMPLE).data
    for header in ["<!DOCTYPE svg>", "<?target test?>", "<!DOCTYPE svg [<!ENTITY x 'x'>]>",
                   '<?xml version="1.0" encoding="iso-8859-1"?>']:
        for own in (True, False):
            with pytest.raises(ComposerError):
                svg.clean(header.encode() + SAMPLE, registered=own)
    registered = svg._MPL_DOC.encode() + SAMPLE
    assert svg.clean(registered, registered=True).data == svg.clean(SAMPLE).data
    with pytest.raises(ComposerError):
        svg.clean(registered)


def test_svg_encoding_and_uncompressed_size_limits():
    for raw in (b"\xff" + SAMPLE, b"\0" + SAMPLE, b"\x1f\x8b" + SAMPLE, SAMPLE.decode().encode("utf-16")):
        with pytest.raises(ComposerError):
            svg.clean(raw)
    with pytest.raises(ComposerError) as error:
        svg.clean(b" "*(10*MIB+1))
    assert error.value.status == 413


def test_real_viewbox_and_absolute_dimensions_are_mandatory():
    for attributes in ['width="1in"', 'viewBox="0 0 -1 6"', 'viewBox="0 0 0 8"', 'viewBox="0 0 1000 1"',
                       'viewBox="0 0 1 100"', 'viewBox="150001 0 1 1"', 'viewBox="0 0 NaN 20"',
                       'viewBox="0 0 20 20" width="100%"', 'viewBox="0 0 20 20" preserveAspectRatio="none"']:
        with pytest.raises(ComposerError):
            svg.clean(("<svg " + attributes + "/>").encode())
    assert svg.clean(SAMPLE).dimensions == pytest.approx((50.8, 25.4))
    assert svg.clean(SECOND).dimensions == (None, None)


def test_no_namespaced_or_mixed_case_events():
    rejected('<g onClick="x"/>', '<g ONLOAD="x"/>', '<text xmlns:x="urn:other" x:onclick="x"/>',
             '<g xmlns:x="http://www.w3.org/1999/xlink" x:onload="x"/>',
             '<g xmlns:p="http://www.w3.org/2001/XInclude"><p:include href="a"/></g>')
    with pytest.raises(ComposerError):
        svg.clean(b'<svg viewBox="0 0 1 1"><metadata><script/></metadata></svg>', registered=True)


def test_active_elements_and_even_inline_images_are_blocked():
    rejected("<script/>", "<foreignObject/>", "<animate/>", "<set/>", "<iframe/>", "<svg/>", "<filter/>")
    for ref in ("data:image/png;base64,AA==", "file:///example.png", "https://invalid.test/item.png"):
        with pytest.raises(ComposerError) as error:
            svg.clean(f'<svg viewBox="0 0 10 10"><image href="{ref}"/></svg>'.encode())
        assert error.value.detail["code"] == "bitmap" and ref not in str(error.value.detail)


def test_style_validation_and_own_rules_only():
    rejected('<style>text{fill:red}</style>', '<g style="stroke:url(#foreign)"/>',
             '<g style="opacity:calc(2)"/>', '<text font-size="1.2em"/>',
             '<text style="font:8px Arial"/>', '<text font-family="Some Uploaded Font"/>',
             '<g style="fill:red;unknown:44"/>', '<g clip-path="url(%23a)"/>')
    normalized = svg.clean(SECOND)
    assert b'style=' not in normalized.data and b'font-size="8"' in normalized.data
    own = b'''<svg viewBox="0 0 10 10"><text style="font: 700 8px 'Arial'">A</text></svg>'''
    assert b'font-weight="700"' in svg.clean(own, registered=True).data


def test_path_and_affine_grammars_consume_every_character():
    for d in ("Z", "M 0", "M 1 1C 1 2", "M 1 , , 1", "M1 1X2 4", "M1 1A1 1 0 2 1 2 2", "M1 1L1e309 3"):
        rejected(f'<path d="{d}"/>')
    for tr in ("matrix(1 1 1 1 0 0)", "rotate(1,2)", "scale(0)", "translate(4%)", "bad(1)"):
        rejected(f'<g transform="{tr}"/>')
    art = b'<svg viewBox="0 0 100 90"><path transform="translate(3,2) scale(2)" d="M1 2Q2 3 5 4T7 6Z"/></svg>'
    assert svg.clean(art).data == svg.clean(svg.clean(art).data).data


def test_duplicate_dangling_wrong_type_and_external_references():
    rejected('<g id="a"/><g id="a"/>', '<use href="#missing"/>', '<use href="a.svg#x"/>',
             '<g id="x"/><use href="#x"/>', '<g clip-path="url(#a)"/><path id="a" d="M 0 1"/>',
             '<use href="javascript:void(0)"/>', '<use href="#a" xmlns:x="http://www.w3.org/1999/xlink" x:href="#b"/>')


def test_recursive_use_or_clip_references_are_impossible():
    rejected('<use id="a" href="#a"/>', '<use id="a" href="#b"/><use id="b" href="#a"/>',
             '<clipPath id="c"><rect width="10" height="10" clip-path="url(#c)"/></clipPath>',
             '<clipPath id="c"><use href="#a"/></clipPath><path id="a" d="M0 0L2 2"/>',
             '<clipPath id="a" clip-path="url(#a)"><rect width="1" height="2"/></clipPath>')


def test_canonical_ids_each_receive_one_prefix(session):
    first = svg.clean(SAMPLE)
    assert svg.clean(first.data).data == first.data
    key = session.add_svg(SAMPLE)["source_id"]
    preview = session.preview(plan([key,key]))
    data = session.preview_bytes(preview["preview_id"])
    root = ET.fromstring(data)
    ids = [n.attrib["id"] for n in root.iter() if "id" in n.attrib]
    assert len(ids) == len(set(ids))
    for i, group in enumerate(root, 1):
        assert "transform" not in group[1].attrib and group[1].attrib["preserveAspectRatio"] == "xMidYMid meet"
        for node in group.iter():
            if "href" in node.attrib:
                assert node.attrib["href"] == node.attrib[f"{{{svg.XLINK}}}href"]
                assert node.attrib["href"].startswith(f"#p{i:02d}_v")
    with pytest.raises(ComposerError):
        svg.clean(data)


def test_depth_instance_and_shelf_limits(session, monkeypatch):
    rejected("<g>"*36 + "</g>"*36)
    key = session.add_svg(SAMPLE)["source_id"]
    monkeypatch.setattr(layout, "MAX_INSTANCES", 2*svg.clean(SAMPLE).elements-1)
    with pytest.raises(ComposerError) as error:
        session.preview(plan([key,key]))
    assert error.value.status == 413 and not session._previews
    monkeypatch.setattr("phytoflow.charts.composer.service.MAX_CACHE", 1)
    with pytest.raises(ComposerError) as error:
        session.add_svg(SECOND)
    assert error.value.status == 413 and len(session._sources) == 1


def test_expanded_clip_content_is_charged_per_instance():
    shapes = '<rect width="5" height="2"/>'*700
    long = ('<svg viewBox="0 0 5 5"><clipPath id="clip">' + shapes + "</clipPath>" +
            '<path d="M0 0L1 2" clip-path="url(#clip)"/>'*430 + "</svg>")
    with pytest.raises(ComposerError) as error:
        svg.clean(long.encode())
    assert error.value.status == 413 and error.value.detail["field"] == "references"


def test_routes_reject_wrong_media_duplicate_json_and_unbounded_bodies(tmp_path):
    app = FastAPI()
    install_panel_composer(app, installed(tmp_path))
    with TestClient(app) as client:
        base = "/api/panel-composer/"
        declared = app.openapi()["paths"]
        assert sum(len(actions) for name, actions in declared.items() if name.startswith(base)) == 8
        assert client.get(base + "presets").json()["format"] == FORMAT
        assert client.post(base + "sources/svg", content=SAMPLE).status_code == 422
        reply = client.post(base + "sources/svg", content=SAMPLE, headers={"Content-Type": "image/svg+xml"})
        assert reply.status_code == 200
        for raw, status in ((b'{"x":1,"x":2}',422), (b"{" + b" " * MIB, 413)):
            response = client.post(base + "preview", content=raw, headers={"Content-Type":"application/json"})
            assert response.status_code == status and "reason" in response.json()["detail"]
        key = reply.json()["source_id"]
        assert client.delete(base + "sources/" + key).status_code == 204
        assert client.delete(base + "sources/" + key).status_code == 404


def test_session_source_limit_and_deletion_invalidate_preview(session):
    ids = [session.add_svg(SECOND)["source_id"] for _ in range(24)]
    with pytest.raises(ComposerError) as exc:
        session.add_svg(SAMPLE)
    assert exc.value.status == 413
    preview = session.preview(plan(ids[:2]))
    session.delete(ids[0])
    assert session.preview_bytes(preview["preview_id"]) is None
    assert session.add_svg(SAMPLE)["source_id"] not in ids


def test_only_two_previews_and_no_cross_session_handles(session):
    model = plan(add_pair(session))
    first, second, third = [session.preview(dict(model, revision=i)) for i in range(3)]
    assert session.preview_bytes(first["preview_id"]) is None
    assert all(session.preview_bytes(p["preview_id"]) for p in (second,third))
    foreign = Composer(session.charts)
    assert foreign.preview_bytes(third["preview_id"]) is None
    for call in (lambda: foreign.preview(model), lambda: foreign.export(export_request(third,"svg"))):
        with pytest.raises(ComposerError) as err:
            call()
        assert err.value.status == 404
    assert not session.charts._renders
    session.close()
    assert session.preview_bytes(third["preview_id"]) is None


def test_serial_work_and_busy_source_release_fail_immediately(session):
    ids = add_pair(session)
    model = plan(ids)
    with session._operation():
        session._material(model)
        with pytest.raises(ComposerError) as exc:
            session.delete(ids[0])
        assert exc.value.status == 409
        with pytest.raises(ComposerError) as exc:
            session.preview(model)
        assert exc.value.status == 429
    stopped = threading.Event()
    token = REQUEST_CANCELLED.set(stopped)
    try:
        with session._operation():
            session._material(model)
            stopped.set()
            with pytest.raises(ComposerError) as exc:
                session._commit({"new":sources.static(SECOND)})
            assert exc.value.detail["code"] == "cancelled" and "new" not in session._sources
    finally:
        REQUEST_CANCELLED.reset(token)
    assert session.preview(model)["preview_id"]


def test_only_registered_chart_and_matching_input_accepted(charts):
    manager, pair = charts
    session = Composer(manager)
    for render_id in ("ev_" + "a"*24, "pv_" + "b"*24, "ch_" + "A"*16, "../a", "ch_" + "a"*16):
        with pytest.raises(ComposerError):
            session.add_chart(dict(pair[0], render_id=render_id))
    with pytest.raises(ComposerError):
        session.add_chart(dict(pair[0], input_sha256="0"*64))
    snap = manager.snapshot_chart(pair[0]["render_id"])
    other = manager.snapshot_chart(pair[1]["render_id"])
    for key in ("svg", "zip", "recipe", "table"):
        with pytest.raises(ComposerError):
            sources.chart_snapshot(dict(snap, **{key:other[key]}), pair[0]["input_sha256"])
    assert not session._sources


def test_same_input_different_renders_survive_shared_cache_eviction(tmp_path):
    manager = installed(tmp_path)
    pair = render_pair(manager)
    session = Composer(manager)
    a, b = [session.add_chart(item) for item in pair]
    assert a["input_sha256"] == b["input_sha256"] and a["clean_sha256"] != b["clean_sha256"]

    def writer(folder):
        path = folder / "evidence.svg"
        path.write_bytes(SECOND)
        return path

    for _ in range(41):
        manager.export_report("svg", writer)
    with pytest.raises(ComposerError) as error:
        session.add_chart(pair[0])
    assert error.value.status == 404
    composition = session.preview(plan([a["source_id"], b["source_id"]]))
    assert composition["geometry"]["panels"][0]["view_box"] != composition["geometry"]["panels"][1]["view_box"]


# 18 style, verified output, data-only package and replay checks.


def test_local_px_pt_and_text_transform_reach_final_print_sizes(session):
    data = b'''<svg viewBox="0 0 200 100">
        <text x="2" y="18" font-size="6pt">ABC</text>
        <text transform="translate(5 45) scale(2)" font-size="8px">X<tspan dy="1">y</tspan></text>
        </svg>'''
    p = session.preview(plan(add_pair(session,(data,SECOND))))
    g = p["geometry"]
    s = g["panels"][0]["scale"]
    obs = g["observed"][0]
    assert obs["text_size_pt"] == pytest.approx([8*s, 16*s])
    assert obs["text_runs"] == 3 and b"<tspan" in session.preview_bytes(p["preview_id"])


def test_lost_glyphs_text_overflow_and_missing_clips_are_blockers(session):
    for content in ('<text x="99" y="50">outside</text>', '<text x="1" y="1">too high</text>',
                    '<text x="5" y="30">&#x10FFFF;</text>', '<path d="M1 1 L110 110"/>'):
        data = ('<svg viewBox="0 0 100 90">' + content + '</svg>').encode()
        with pytest.raises(ComposerError) as exc:
            session.preview(plan(add_pair(session,(data,SECOND))))
        assert exc.value.detail["panel_id"] == "cell1"
    assert not session._previews


def test_warning_ids_are_exact_and_bound_to_each_preview(session):
    model = plan(add_pair(session))
    old, new = session.preview(model), session.preview(model)
    request = export_request(new,"svg")
    ids = request["acknowledged"]
    info = next(w["warning_id"] for w in new["audit"] if w["severity"] == "info")
    for supplied in ([], ids + [info], ids + [ids[0]], export_request(old,"svg")["acknowledged"]):
        with pytest.raises(ComposerError) as exc:
            session.export(dict(request, acknowledged=supplied))
        assert exc.value.detail["field"] == "acknowledged"
    for invalid in (dict(revision=99),dict(recipe_sha256="0"*64)):
        with pytest.raises(ComposerError) as exc:
            session.export(request | invalid)
        assert exc.value.status == 409


def test_audit_preserves_colors_and_warns_on_type_line_and_contrast(session):
    data = b'''<svg viewBox="0 0 200 100"><path d="M1 1 L 10 40" stroke="yellow" stroke-width="4"/>
        <text x="3" y="50" font-family="DejaVu Serif" font-size="2">A</text></svg>'''
    preview = session.preview(plan(add_pair(session, (SAMPLE, data))))
    assert {"small_type", "font_mix", "contrast", "stroke_variation", "unknown_provenance"} <= {
        row["code"] for row in preview["audit"]}
    assert b'stroke="#ffff00"' in session.preview_bytes(preview["preview_id"])
    assert all(set(row) == {"warning_id","severity","code","panel_ids","field","observed","expected",
                            "unit","remediation"} for row in preview["audit"])


def test_exported_svg_is_exact_editable_master_and_rechecks_fonts(session, monkeypatch):
    p = session.preview(plan(add_pair(session)))
    raw = exported(session, p, "svg")
    assert raw == session.preview_bytes(p["preview_id"])
    root = ET.fromstring(raw)
    assert root.get("width") == "180mm" and root.get("height") == "140mm"
    assert [n.attrib["id"] for n in root] == ["panel-A","panel-B"]
    assert [group[0].text for group in root] == ["A","B"]
    assert b"<image" not in raw and b"Leaf area" in raw
    monkeypatch.setattr(fonts, "current", lambda _:False)
    with pytest.raises(ComposerError) as exc:
        exported(session, p, "svg")
    assert exc.value.status == 409


def test_vector_pdf_is_one_page_with_text_and_paths_no_images(session):
    p = session.preview(plan(add_pair(session)))
    if not output.available("pdf"):
        assert not p["exportable"]["pdf"]["available"]
        return
    from pypdf import PdfReader
    from pypdf.generic import DictionaryObject, NameObject
    result = session.export(export_request(p,"pdf"))
    inspection = result["inspection"]
    assert inspection["images"] == 0 and inspection["paths"] == 2 and inspection["text_runs"] == 4
    assert inspection["page_mm"] == pytest.approx([180,140], abs=.01)
    reader = PdfReader(session.charts.resolve_render_file(result["render_id"],"pdf"), strict=True)
    assert len(reader.pages) == 1
    page = reader.pages[0]
    assert "Leaf area" in page.extract_text() and "Expression" in page.extract_text()
    resources = page["/Resources"]
    image = DictionaryObject({NameObject("/Subtype"):NameObject("/Image")})
    # The only image in this test is a rejected independent resource descriptor.
    resources[NameObject("/XObject")] = DictionaryObject({NameObject("/Injected"):image})
    with pytest.raises(ComposerError):
        output._inspect_resources(reader, resources, set())


def test_unverified_or_unsupported_backends_do_not_disable_svg_or_zip(session, monkeypatch):
    monkeypatch.setattr(output, "available", lambda name: name != "pdf")
    p = session.preview(plan(add_pair(session)))
    assert not p["exportable"]["pdf"]["available"] and p["exportable"]["png"]["available"]
    with pytest.raises(ComposerError) as exc:
        exported(session,p,"pdf")
    assert exc.value.status == 409
    assert exported(session,p,"svg") and exported(session,p,"zip")
    data = b'<svg viewBox="0 0 100 80"><text x="10" y="22" transform="scale(1 2)">ABC</text></svg>'
    q = session.preview(plan(add_pair(session,(SAMPLE,data))))
    assert q["exportable"]["svg"]["available"] and not q["exportable"]["png"]["available"]
    assert q["exportable"]["png"]["reasons"][0]["panel_id"] == "cell2"


def test_png_is_exact_rounded_size_with_dpi_and_pixel_guards(session):
    p = session.preview(plan(add_pair(session)*2))
    raw = exported(session,p,"png")
    with Image.open(BytesIO(raw)) as image:
        assert image.size == (2126, 1654) and image.format == "PNG"
    for dpi in (119, 601, True, 120.5):
        with pytest.raises(ComposerError):
            exported(session,p,"png",dpi=dpi)
    with pytest.raises(ComposerError) as exc:
        output.pixels({"page_mm":[406.4,355.6]}, 600)
    assert exc.value.status == 413
    assert output.pixels(p["geometry"], 120) == (850, 661)


def test_fill_and_stroke_opacity_is_composited_once(session):
    art = b'''<svg viewBox="0 0 90 115"><rect width="90" height="115" fill="#fff"/>
        <rect x="10" y="10" width="70" height="80" fill="red" stroke="blue" stroke-width="10" opacity=".5"/></svg>'''
    model = plan(add_pair(session,(art,art)))
    model["grid"].update(rows=1, row_weights=[1], col_weights=[1,1], gap_x_mm=0, margins_mm=[0]*4)
    model["page"]["height_mm"] = 120
    p = session.preview(model)
    with Image.open(BytesIO(exported(session,p,"png"))) as image:
        for mm in (7, 13):
            assert image.getpixel((round(mm*300/25.4),500))[:3] == pytest.approx((128,128,255), abs=1)
        assert image.getpixel((round(20*300/25.4),500))[:3] == pytest.approx((255,128,128), abs=1)
    if output.available("pdf"):
        from pypdf import PdfReader
        page = PdfReader(BytesIO(exported(session,p,"pdf")), strict=True).pages[0]
        forms = list(page["/Resources"]["/XObject"].values())
        assert len(forms) == 2
        assert all(f.get_object()["/Group"]["/S"] == "/Transparency" for f in forms)


def test_static_package_reopens_with_new_handles_and_cannot_redraw(session):
    model = plan(add_pair(session))
    p = session.preview(model)
    archive = exported(session,p,"zip")
    fresh = Composer(session.charts)
    result = fresh.reopen(archive)
    q = result["preview"]
    assert p["recipe_sha256"] == q["recipe_sha256"]
    assert {s["source_id"] for s in result["sources"]}.isdisjoint(p["source_id"] for p in model["panels"])
    assert session.preview_bytes(p["preview_id"]) == fresh.preview_bytes(q["preview_id"])
    assert not q["rerender"] and not q["tables"]
    with pytest.raises(ComposerError) as exc:
        fresh.replay(dict(bind(q),mode="rerender"))
    assert exc.value.status == 409
    replay = fresh.replay(dict(bind(q), mode="compose"))
    assert [s["status"] for s in replay["panels"]] == ["static_only", "static_only"]


def test_mixed_replay_redraws_only_verified_charts_and_keeps_old_preview(charts):
    manager, pair = charts
    service = Composer(manager)
    model = plan([service.add_chart(pair[1])["source_id"], service.add_svg(SAMPLE)["source_id"]])
    p = service.preview(model)
    archive = exported(service,p,"zip",include_inputs=True)
    fresh = Composer(manager)
    reopened = fresh.reopen(archive)["preview"]
    before = fresh.preview_bytes(reopened["preview_id"])
    result = fresh.replay(dict(bind(reopened),mode="rerender"))
    assert [row["status"] for row in result["panels"]] == ["rerendered","static_only"]
    assert all(not row["data_changed"] for row in result["panels"])
    assert fresh.preview_bytes(reopened["preview_id"]) == before
    assert result["preview"]["preview_id"] != reopened["preview_id"]


def test_chart_pair_preserves_legacy_and_physical_layouts(charts):
    manager, pair = charts
    session = Composer(manager)
    original = [session.add_chart(item) for item in pair]
    preview = session.preview(plan([s["source_id"] for s in original]))
    assert {s["style"]["style_schema"] for s in original} == {1,2}
    with pytest.raises(ComposerError) as error:
        exported(session,preview,"zip")
    assert error.value.detail["field"] == "include_inputs"
    archive = exported(session,preview,"zip",include_inputs=True)
    files = stacked_files(archive)
    assert all(b"private-name.tsv" not in v for v in files.values())
    assert files["panels/p01/input_data.tsv"] == files["panels/p02/input_data.tsv"]
    assert files["panels/p01/source.svg"] != files["panels/p02/source.svg"]
    assert Composer(manager).reopen(archive)["preview"]["recipe_sha256"] == preview["recipe_sha256"]


def test_rank_profile_preserves_sign_ties_weight_peak_and_exact_derived_bytes(charts):
    manager, pair = charts
    for i, token in enumerate(pair):
        files = manager.snapshot_chart(token["render_id"])
        src = sources.chart_snapshot(files,token["input_sha256"])
        opts = src.recipe["options"]
        assert opts["weight"] == ("abs" if i == 0 else "equal")
        assert opts["peak_rule"] == ("strict" if i == 0 else "first")
        assert src.table.startswith(b"\xef\xbb\xbf") and src.table == files["table"]
        rows = [line.split("\t") for line in src.table.decode("utf-8-sig").splitlines()[1:]]
        assert [r[1] for r in rows][:3] == ["L1","L3","L2"]
        assert [float(r[2]) for r in rows] == [3,1,1,-1,-2,-3]
        assert [int(r[3]) for r in rows] == [1,0,1,0,0,1] and sum(int(r[6]) for r in rows) == 1
        assert "r_backend" not in src.recipe and "NES" not in src.recipe
        assert b"\r\n" in src.inputs and not src.inputs.startswith(b"\xef\xbb\xbf")


def test_derived_table_is_required_under_exact_name_with_bom_and_digest(charts):
    manager, pair = charts
    src = sources.chart_snapshot(manager.snapshot_chart(pair[0]["render_id"]),pair[0]["input_sha256"])
    name = "rank_enrichment_plot_data.tsv"
    for change in ("missing","rename","strip","edit"):
        items = src.members()
        raw = items.pop(name)
        if change == "rename":
            items["plot_data.tsv"] = raw
        elif change == "strip":
            items[name] = raw[3:]
        elif change == "edit":
            items[name] = raw + b"\n"
        with pytest.raises(ComposerError):
            sources.from_members(items)
    with pytest.raises(ComposerError):
        bundle.read(manager.snapshot_chart(pair[0]["render_id"])["zip"])


def test_unknown_members_symlinks_duplicate_case_and_rehashed_tampering_rejected(session):
    p = session.preview(plan(add_pair(session)))
    original = stacked_files(exported(session,p,"zip"))
    symlink = ZipInfo("linked")
    symlink.create_system = 3
    symlink.external_attr = (stat.S_IFLNK | 0o777) << 16
    for extra in ("README.TXT","../outside","panels/p01/extra.py","foo.zip",symlink):
        with pytest.raises(ComposerError):
            session.reopen(packed(original | {extra:b"unused"}))
    count = len(session._sources)
    for name, modified in (("figure.svg", b"<svg/>"), ("panels/p01/source.svg", SECOND),
                           ("panels/p02/source.svg", b'<svg viewBox="0 0 1 1"><script/></svg>'),
                           ("composition.json", b'{"a":0,"a":1}')):
        files = original | {name:modified}
        rehash(files,name)
        with pytest.raises(ComposerError):
            session.reopen(packed(files))
    assert len(session._sources) == count and session.preview_bytes(p["preview_id"])
    with pytest.raises(ComposerError) as exc:
        bundle.read(b"PK", slots=0)
    assert exc.value.status == 422


def test_minimal_zip_manifest_has_no_runtime_or_session_paths(session):
    model = plan(add_pair(session))
    p = session.preview(model)
    files = stacked_files(exported(session,p,"zip"))
    manifest = json.loads(files["manifest.json"])
    assert set(manifest["files"]) == set(files) - {"manifest.json"}
    assert digest(files["composition.json"]) == manifest["recipe_sha256"] == p["recipe_sha256"]
    for name, entry in manifest["files"].items():
        assert entry["bytes"] == len(files[name]) and entry["sha256"] == digest(files[name])
        assert not name.endswith((".py",".exe",".png",".pdf",".zip"))
        assert not any(handle.encode() in files[name] for handle in [p["preview_id"],model["panels"][0]["source_id"]])
        assert b"/api/charts/" not in files[name]
    audit = json.loads(files["audit.json"])
    assert sorted(export_request(p,"zip")["acknowledged"]) == audit["acknowledged"]


def test_failed_redraw_is_atomic_and_never_allows_roundoff(charts, monkeypatch):
    manager, pair = charts
    session = Composer(manager)
    p = session.preview(plan([session.add_chart(item)["source_id"] for item in pair]))
    before = session.preview_bytes(p["preview_id"])
    snapshots = list(session._sources)
    original = engine.reproduce_from_bundle
    calls = []

    def fail_second(*args, **kwargs):
        calls.append(kwargs["allow_derived_roundoff"])
        if len(calls) > 1:
            raise ValueError("plot table mismatch")
        return original(*args,**kwargs)

    monkeypatch.setattr(engine, "reproduce_from_bundle", fail_second)
    with pytest.raises(ComposerError) as exc:
        session.replay(dict(bind(p),mode="rerender"))
    assert calls == [False,False] and exc.value.detail["panel_id"] == "cell2"
    assert list(session._sources) == snapshots and session.preview_bytes(p["preview_id"]) == before
    assert not list(manager.root.glob("composer_*"))
    assert exported(session,p,"svg") == before


def test_legacy_methods_and_source_flags_survive_while_filenames_are_removed():
    raw = b"a\tb\tc\r\n1\t2\t3\r\n2\t1\t3\r\n"
    options = dict(width=7, height=5, dpi=120, font_size=10, _job_chrom_lengths={"Chr1":120})
    recipe = dict(chart_id="corr_heatmap",phytoflow_version="0.9.3a2",options=options,
                  mapping={"features":["a","b","c"]},source_kind="demo",table_shape=[2,3],
                  source_meta=dict(rank_only=True,self_comparison=True,untrusted="discard"),
                  input_sha256=digest(raw),dpi=120,font_size=10,source_filename="secret.tsv")
    data = json.loads(sources._validate(recipe,raw,b"")[0])
    assert data["options"]["p_adjust"] == "raw" and data["options"]["_job_chrom_lengths"] == {"Chr1":120}
    assert data["source_meta"] == dict(rank_only=True,self_comparison=True)
    assert data["source_kind"] == "demo" and data["source_filename"] == "input_data.tsv"
    volcano = recipe | dict(chart_id="volcano_plot",mapping=dict(gene="a",lfc="b",padj="c"))
    assert json.loads(sources._validate(volcano,raw,b"")[0])["volcano_log10"] == engine.volcano_log_method(volcano)
    plotted = b"\xef\xbb\xbf" + raw
    network = recipe | dict(chart_id="interaction_network", mapping=dict(source="a",target="b"),
                            options=dict(options,directed=True), source_meta={"wgcna":True}, plot_data_sha256=digest(plotted))
    with pytest.raises(ComposerError):
        sources._validate(network,raw,plotted)
