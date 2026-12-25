"""Closed data-only package. Never extract, execute or display a received file."""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timezone
from io import BytesIO
import re
import stat
import struct
from zipfile import ZIP_DEFLATED, ZipFile

import matplotlib
import fontTools
from PIL import Image

from phytoflow import __version__
from phytoflow.core.archive_data import DataArchive, digest
from . import layout, sources, svg
from .policy import (FORMAT, MAX_BUNDLE, MAX_CACHE, MAX_EXPANDED, MAX_MASTER, MAX_SVG, MIB, POLICY, SHA,
                     ComposerError, budget, canonical, check_private, checkpoint, fingerprint, keys, metadata, number,
                     require)

_README = """PhytoFlow · 多面板矢量拼图 / Multi-panel composition

在绘图工坊打开拼图，使用“重开配方 ZIP”，核对原始摘要与新预览。无需解压。
Open the panel composer, reopen this ZIP and inspect the new preview and checksums.

figure.svg 是编辑母版。字体与版本见 geometry.json 和 manifest.json。
The editable master is figure.svg. Match local fonts and versions listed in geometry.json and manifest.json.

重组使用已净化矢量源。重画只使用本机已安装引擎，保留纯静态面板。
Compose uses sanitized artwork. Redraw uses installed BioChart renderers and keeps static panels.
重画不重复上游统计检验。摘要可检出不一致，不能证明来源。
Redraw does not repeat upstream statistics. Checksums do not authenticate provenance.

分享前检查图中文字、规范输入及派生表，确认数据权利与隐私。
Review lettering, normalized inputs, derived tables and permissions before sharing.
""".encode("utf-8")
_FIXED = {"composition.json": ("composition", MIB), "geometry.json": ("geometry", MIB),
          "audit.json": ("audit", MIB), "figure.svg": ("master", MAX_MASTER), "README.txt": ("guide", 32*1024)}
_LOCAL = {"source.svg": ("vector", MAX_SVG), "source.json": ("source", MIB),
          "recipe.json": ("chart_recipe", 2*MIB), "input_data.tsv": ("input", 64*MIB)}
_INVALID = "拼图 ZIP 成员、配方或审核记录不一致 / Invalid or inconsistent composition archive."


def versions():
    try:
        import pypdf
        pdf = pypdf.__version__
    except ImportError:
        pdf = "unavailable"
    return dict(matplotlib=matplotlib.__version__, fonttools=fontTools.__version__, pillow=Image.__version__, pypdf=pdf)


@dataclass
class Received:
    manifest: dict
    layout: dict
    sources: dict
    geometry: dict
    original_audit_sha256: str


def _verify(ok, field="manifest.json"):
    require(ok, field, "bundle", _INVALID)


def _role(name):
    if name in _FIXED:
        return _FIXED[name]
    match = re.fullmatch(r"panels/(p(?:0[1-9]|1[0-6]))/([a-z0-9_]+\.[a-z]+)", name)
    _verify(match)
    base = match[2]
    if base in _LOCAL:
        return _LOCAL[base]
    _verify(base.endswith("_plot_data.tsv"))
    return "plotted_table", 48*MIB


def _meta(arc, name):
    raw = arc.read(name, MIB)
    info = metadata(raw, name)
    _verify(canonical(info) == raw, name)
    check_private(info, name)
    return info


def _validate_manifest(manifest, members):
    keys(manifest, {"format", "phytoflow_version", "created_utc", "policy_version", "renderer_versions",
                    "recipe_sha256", "panels", "files"}, field="manifest.json")
    _verify(manifest["format"] == FORMAT and manifest["policy_version"] == POLICY and
            isinstance(manifest["recipe_sha256"], str) and SHA.fullmatch(manifest["recipe_sha256"]))
    keys(manifest["renderer_versions"], {"matplotlib", "fonttools", "pillow", "pypdf"}, field="renderer_versions")
    for version in [manifest["phytoflow_version"], *manifest["renderer_versions"].values()]:
        _verify(isinstance(version, str) and re.fullmatch(r"[a-zA-Z0-9.+_-]{1,48}", version))
    _verify(datetime.fromisoformat(manifest["created_utc"]).utcoffset().total_seconds() == 0)
    listed = manifest["files"]
    _verify(isinstance(listed, dict) and set(listed) == members - {"manifest.json"} and _FIXED.keys() <= listed.keys())
    for name, item in listed.items():
        role, limit = _role(name)
        keys(item, {"role", "bytes", "sha256"}, field="manifest.json")
        _verify(item["role"] == role and type(item["bytes"]) is int and 0 < item["bytes"] <= limit and
                isinstance(item["sha256"], str) and SHA.fullmatch(item["sha256"]))


def _check_audit(record, recipe_sha, refs):
    keys(record, {"items", "recipe_sha256", "acknowledged"}, field="audit.json")
    _verify(record["recipe_sha256"] == recipe_sha and isinstance(record["items"], list))
    warnings, seen = [], set()
    for entry in record["items"]:
        keys(entry, {"warning_id", "severity", "code", "panel_ids", "field", "observed", "expected", "unit",
                     "remediation"}, field="audit.json")
        wid = entry["warning_id"]
        _verify(isinstance(wid, str) and re.fullmatch("w_[0-9a-f]{20}", wid) and wid not in seen and
                isinstance(entry["panel_ids"], list) and set(entry["panel_ids"]) <= refs and
                entry["severity"] in ("warning", "info"))
        seen.add(wid)
        if entry["severity"] == "warning":
            warnings.append(wid)
    _verify(sorted(warnings) == record["acknowledged"], "acknowledged")


def _geometry(receipt, normalized, local):
    metrics = receipt.get("metrics")
    keys(metrics, {"ascent_pt", "descent_pt", "width_pt", "font", "requested"}, field="metrics")
    keys(metrics["font"], {"family", "face", "sha256", "pdf_allowed", "variable"}, field="font")
    font = metrics["font"]
    _verify(font["family"] in svg.FONT_NAMES and metrics["requested"] == normalized["labels"]["font_family"] and
            isinstance(font["sha256"], str) and SHA.fullmatch(font["sha256"]) and
            isinstance(font["face"], str) and len(font["face"]) <= 128 and
            type(font["pdf_allowed"]) is bool and type(font["variable"]) is bool, "font")
    for key in ("ascent_pt", "width_pt", "descent_pt"):
        number(metrics[key], 0 if key == "descent_pt" else .1, 32, key)
    expected = layout.geometry(normalized, local, metrics)
    measured = receipt.get("observed")
    _verify(isinstance(measured, list) and len(measured) == len(local), "geometry.json")
    for i, obs in enumerate(measured):
        keys(obs, {"ref", "fonts", "substitutions", "text_size_pt", "stroke_width_pt", "colors",
                   "manual_clip_check", "text_runs", "paths", "format_limits", "text_sha256"}, field="observed")
        _verify(obs["ref"] == f"p{i+1:02d}" and isinstance(obs["fonts"], list) and
                isinstance(obs["text_sha256"], str) and SHA.fullmatch(obs["text_sha256"]), "observed")
    _verify(canonical(expected | {"observed": measured}) == canonical(receipt), "geometry.json")
    return expected


def _directory(raw):
    """Bound allocations before ZipFile constructs a ZipInfo for each entry.

    A composer writer never needs ZIP64, spanning, entry comments or extra
    fields. The central directory must follow the complete data immediately.
    """
    budget(len(raw) <= MAX_BUNDLE, "zip")
    _verify(len(raw) >= 22 and raw.startswith(b"PK\x03\x04") and raw[-22:-18] == b"PK\x05\x06", "zip")
    disk, first, on_disk, count, size, offset, comment = struct.unpack_from("<4H2IH", raw, len(raw)-18)
    budget(count <= 128 and size <= 128*(46+320), "zip")
    _verify(not (disk or first or comment) and on_disk == count and offset + size == len(raw)-22, "zip")
    expanded = 0
    for _ in range(count):
        _verify(raw[offset:offset+4] == b"PK\x01\x02", "zip")
        length, name, extra, annotation = struct.unpack_from("<IHHH", raw, offset+24)
        expanded += length
        budget(expanded <= MAX_EXPANDED, "zip")
        _verify(0 < name <= 320 and not (extra or annotation), "zip")
        offset += 46 + name
    _verify(offset == len(raw) - 22, "zip")


def _read(raw, *, remaining=MAX_CACHE, slots=24):
    _directory(raw)
    with DataArchive(raw, MAX_EXPANDED, 128) as arc:
        members = set(arc.zip.namelist())
        _verify("manifest.json" in members and not arc.zip.comment, "manifest.json")
        for item in arc.zip.infolist():
            _verify(not item.is_dir() and not item.comment and not item.extra and
                    stat.S_IFMT(item.external_attr >> 16) in (0, stat.S_IFREG), "zip")
        manifest = _meta(arc, "manifest.json")
        _validate_manifest(manifest, members)
        files = manifest["files"]
        for name, entry in files.items():
            checkpoint()
            _verify(arc.zip.getinfo(name).file_size == entry["bytes"])
            # Verify every entry before interpreting even a claimed source kind.
            content = arc.read(name, entry["bytes"], entry["sha256"])
            _verify(not content.startswith(b"PK\x03\x04"), "zip")
            del content
        _verify(arc.read("README.txt", _FIXED["README.txt"][1]) == _README, "README.txt")
        comp = _meta(arc, "composition.json")
        keys(comp, {"format", "page", "grid", "labels", "panels"}, field="composition.json")
        _verify(isinstance(comp["panels"], list) and 2 <= len(comp["panels"]) <= 16 and
                manifest["recipe_sha256"] == fingerprint(comp) and manifest["panels"] == comp["panels"], "panels")
        unique, by_ref, panels = {}, {}, []
        expected = set(_FIXED)
        for i, item in enumerate(comp["panels"], 1):
            checkpoint()
            ref = f"p{i:02d}"
            _verify(item["ref"] == ref, "ref")
            prefix = f"panels/{ref}/"
            names = [n for n in files if n.startswith(prefix)]
            expected.update(names)
            # Repeated artwork may share stored bytes, never an SVG ID prefix.
            identity = tuple(sorted((n[len(prefix):], files[n]["sha256"]) for n in names))
            if identity not in unique:
                kept = sum(files[n]["bytes"] for n in names if not n.endswith("/source.json"))
                budget(len(unique) < slots and kept <= remaining, "sources")
                local = {n[len(prefix):]: arc.read(n, files[n]["bytes"], files[n]["sha256"]) for n in names}
                _verify({"source.svg", "source.json"} <= local.keys(), "source")
                unique[identity] = sources.from_members(local)
                remaining -= unique[identity].size
            by_ref[ref] = unique[identity]
            panels.append(dict(panel_id=ref, source_id=f"ps_{i:024x}", row=item["row"], col=item["col"]))
        _verify(expected == set(files))
        normalized = layout.normalize(dict(comp, revision=0, panels=panels))
        ordered = list(by_ref.values())
        _verify(canonical(layout.composition(normalized, ordered)) == canonical(comp), "composition.json")
        receipt = _meta(arc, "geometry.json")
        geo = _geometry(receipt, normalized, ordered)
        audit = _meta(arc, "audit.json")
        _check_audit(audit, manifest["recipe_sha256"], set(by_ref))
        # A received master cannot grant itself permission to nest arbitrary SVG.
        # Derive the exact expected output, compare bytes, then reparse that output.
        svg.master(normalized["page"], geo, [s.vector for s in ordered],
                   expected=arc.read("figure.svg", MAX_MASTER, files["figure.svg"]["sha256"]))
        return Received(manifest, normalized, by_ref, receipt, fingerprint(audit))


def read(raw, **limits):
    try:
        return _read(raw, **limits)
    except ComposerError:
        raise
    except Exception as exc:
        raise ComposerError("bundle", "zip", _INVALID) from exc


def write(preview, acknowledged):
    archive = {
        "composition.json": canonical(preview.composition), "geometry.json": canonical(preview.geometry),
        "audit.json": canonical(dict(items=preview.audit, recipe_sha256=preview.sha, acknowledged=sorted(acknowledged))),
        "figure.svg": preview.data, "README.txt": _README,
    }
    for i, src in enumerate(preview.sources, 1):
        require(not src.private, "input_data.tsv", "private", _INVALID, 409)
        for base, raw in src.members().items():
            archive[f"panels/p{i:02d}/{base}"] = raw
    entries = {}
    for name, value in archive.items():
        role, limit = _role(name)
        budget(len(value) <= limit, name)
        entries[name] = dict(role=role, sha256=digest(value), bytes=len(value))
    manifest = dict(format=FORMAT, phytoflow_version=__version__, created_utc=datetime.now(timezone.utc).isoformat(),
                    policy_version=POLICY, renderer_versions=versions(), recipe_sha256=preview.sha,
                    files=entries, panels=preview.composition["panels"])
    archive["manifest.json"] = canonical(manifest)
    budget(len(archive) <= 128 and sum(map(len, archive.values())) <= MAX_EXPANDED, "zip")
    buf = BytesIO()
    with ZipFile(buf, "w", compression=ZIP_DEFLATED, allowZip64=False) as zf:
        for name, raw in archive.items():
            checkpoint()
            zf.writestr(name, raw)
            budget(buf.tell() <= MAX_BUNDLE, "zip")
    data = buf.getvalue()
    verified = read(data)
    _verify(verified.manifest == manifest)
    return data
