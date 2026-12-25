"""A bounded, session-owned source shelf and two immutable preview versions."""

from __future__ import annotations

from collections import OrderedDict
from contextlib import contextmanager
from copy import deepcopy
from dataclasses import dataclass
import re
import secrets
import threading

from phytoflow import __version__
from phytoflow.charts import layouts
from phytoflow.core.archive_data import digest
from phytoflow.core.mpl_lock import MPL_RENDER_LOCK
from . import audit, bundle, fonts, layout, output, scene, sources, svg
from .policy import (BUSY, FORMAT, MAX_CACHE, MAX_PIXELS, MAX_PREVIEWS, MAX_SOURCES, MISSING,
                     POLICY, SHA, STALE, ComposerError, budget, checkpoint, fingerprint, keys, number, require)


def presets():
    return dict(format=FORMAT, version=__version__, policy_version=POLICY, page=layout.PRESETS,
                min_height_mm=35, max_rows=4, max_cols=4, max_panels=16, max_sources=MAX_SOURCES,
                max_pixels=MAX_PIXELS, publication=layouts.catalog(),
                formats={fmt: output.available(fmt) for fmt in ("svg", "pdf", "png", "zip")})


def _conflict(ok, field):
    require(ok, field, "stale", STALE, 409)


def _found(obj, field):
    require(obj is not None, field, "missing", MISSING, 404)
    return obj


def _details(geo, observed):
    geo["observed"] = [o.describe() | {"text_sha256": fingerprint(o.letters)} for o in observed]


def _same_files(files):
    try:
        return fonts.current(files)
    except OSError:
        return False


def _fresh(layout_data, materials, old=None):
    with MPL_RENDER_LOCK:
        installed = fonts.Fonts()
        metrics = layout.measure(layout_data, installed)
        geo = layout.geometry(layout_data, materials, metrics)
        data, root = svg.master(layout_data["page"], geo, [s.vector for s in materials],
                                expected=None if old is None else old.data)
        observed = scene.visit(root, geo, layout_data["panels"], installed)
        _details(geo, observed)
    return installed, geo, observed, data, root


@dataclass
class Preview:
    id: str
    layout: dict
    sources: tuple
    composition: dict
    sha: str
    geometry: dict
    data: bytes
    audit: list
    exportable: dict
    files: dict

    @classmethod
    def make(cls, normalized, materials):
        materials = tuple(materials)
        comp = layout.composition(normalized, materials)
        installed, geo, observed, data, _ = _fresh(normalized, materials)
        return cls("pv_" + secrets.token_hex(12), normalized, materials, comp, fingerprint(comp), geo,
                   data, audit.inspect(geo, materials, observed), audit.capabilities(materials, observed, len(data)),
                   installed.files())

    def recheck(self):
        _conflict(_same_files(self.files), "font-family")
        _conflict(fingerprint(layout.composition(self.layout, self.sources)) == self.sha, "recipe_sha256")
        try:
            installed, fresh, _, _, root = _fresh(self.layout, self.sources, self)
        except ComposerError as exc:
            if exc.detail["code"] == "cancelled":
                raise
            raise ComposerError("stale", exc.detail["field"], STALE, 409, exc.detail["panel_id"]) from exc
        _conflict(fresh == self.geometry, "geometry")
        return installed, root

    def public(self):
        mapping = {p["ref"]: s["panel_id"] for p, s in zip(self.composition["panels"], self.layout["panels"])}
        # The persisted audit references stable p01, p02 etc. UI row identifiers
        # need not be stable when a user drags a panel to a different cell.
        items = [dict(row, panel_ids=[mapping[n] for n in row["panel_ids"]]) for row in self.audit]
        formats = deepcopy(self.exportable)
        for info in formats.values():
            for reason in info["reasons"]:
                reason["panel_id"] = mapping.get(reason["panel_id"])
        tables = []
        for i, src in enumerate(self.sources, 1):
            if src.params:
                tables.append(dict(panel_id=mapping[f"p{i:02d}"], name="input_data.tsv", bytes=len(src.inputs)))
                if src.table:
                    tables.append(dict(panel_id=mapping[f"p{i:02d}"], name=src.recipe["chart_id"] + "_plot_data.tsv",
                                       bytes=len(src.table)))
        return dict(preview_id=self.id, revision=self.layout["revision"], recipe_sha256=self.sha,
                    geometry=self.geometry, audit=items, exportable=formats, tables=tables,
                    preview_file="/api/charts/file/" + self.id + "/svg", rerender=bool(tables))


def _differences(before, after):
    def fonts_of(geo):
        return [geo["metrics"]["font"]] + [p["fonts"] for p in geo["observed"]]
    return dict(geometry_changed=before["panels"] != after["panels"],
                fonts_changed=fonts_of(before) != fonts_of(after),
                text_changed=[p["text_sha256"] for p in before["observed"]] !=
                             [p["text_sha256"] for p in after["observed"]])


class Composer:
    def __init__(self, charts):
        self.charts = charts
        self._lock = threading.Lock()
        self._work = threading.Lock()
        self._sources = {}
        self._previews = OrderedDict()
        self._held = set()
        self._closed = False

    def close(self):
        with self._work, self._lock:
            self._closed = True
            self._previews.clear()
            self._sources.clear()

    @contextmanager
    def _operation(self):
        require(self._work.acquire(blocking=False), "session", "busy", BUSY, 429)
        try:
            require(not self._closed, "session", "missing", MISSING, 404)
            checkpoint()
            yield
        finally:
            with self._lock:
                self._held.clear()
            self._work.release()

    def preview_bytes(self, render_id):
        # Hand the protected GET route an immutable buffer. It remains valid
        # throughout that response even when either cached entry is evicted.
        with self._lock:
            candidate = self._previews.get(render_id)
            return candidate.data if candidate else None

    def _budget(self):
        with self._lock:
            return MAX_SOURCES - len(self._sources), MAX_CACHE - sum(s.size for s in self._sources.values())

    def _commit(self, new, preview=None, preserve=None):
        with self._lock:
            checkpoint()
            budget(len(self._sources) + len(new) <= MAX_SOURCES and
                   sum(s.size for s in self._sources.values()) + sum(s.size for s in new.values()) <= MAX_CACHE,
                   "sources")
            if preview is not None:
                while len(self._previews) >= MAX_PREVIEWS:
                    oldest = next((k for k in self._previews if k != preserve), None)
                    require(oldest is not None, "preview", "busy", BUSY, 429)
                    self._previews.pop(oldest)
                self._previews[preview.id] = preview
            self._sources.update(new)

    def _material(self, normalized):
        with self._lock:
            result = []
            for panel in normalized["panels"]:
                key = panel["source_id"]
                require(key in self._sources, "source_id", "missing", MISSING, 404, panel["panel_id"])
                self._held.add(key)
                result.append(self._sources[key])
            return result

    def _bound(self, request):
        number(request["revision"], 0, 2**53-1, "revision", integer=True)
        name = request["preview_id"]
        require(isinstance(name, str) and re.fullmatch(r"pv_[0-9a-f]{24}", name), "preview_id")
        with self._lock:
            preview = _found(self._previews.get(name), "preview_id")
            self._held.update(p["source_id"] for p in preview.layout["panels"])
        _conflict(request["revision"] == preview.layout["revision"], "revision")
        _conflict(request["recipe_sha256"] == preview.sha, "recipe_sha256")
        return preview

    def add_svg(self, raw):
        with self._operation():
            slots, remaining = self._budget()
            budget(slots and remaining > 0, "sources")
            item = sources.static(raw)
            key = "ps_" + secrets.token_hex(12)
            self._commit({key: item})
            return item.summary(key)

    def add_chart(self, request):
        keys(request, {"render_id", "input_sha256"})
        name, sha = request["render_id"], request["input_sha256"]
        require(isinstance(name, str) and re.fullmatch(r"ch_[0-9a-f]{16}", name), "render_id")
        require(isinstance(sha, str) and SHA.fullmatch(sha), "input_sha256")
        with self._operation():
            slots, remaining = self._budget()
            budget(slots and remaining > 0, "sources")
            try:
                files = self.charts.snapshot_chart(name)
            except KeyError as exc:
                raise ComposerError("missing", "render_id", MISSING, 404) from exc
            except (OSError, ValueError) as exc:
                raise ComposerError("snapshot", "render_id",
                                    "图件已更改或缺失，请重新绘制 / Render files changed or missing. Render again.") from exc
            item = sources.chart_snapshot(_found(files, "render_id"), sha)
            key = "ps_" + secrets.token_hex(12)
            self._commit({key: item})
            return item.summary(key)

    def delete(self, source_id):
        with self._lock:
            _found(self._sources.get(source_id), "source_id")
            require(source_id not in self._held, "source_id", "in_use", BUSY, 409)
            expired = [name for name, item in self._previews.items()
                       if any(p["source_id"] == source_id for p in item.layout["panels"])]
            for key in expired:
                self._previews.pop(key)
            del self._sources[source_id]

    def preview(self, request):
        with self._operation():
            normalized = layout.normalize(request)
            item = Preview.make(normalized, self._material(normalized))
            self._commit({}, item)
            return item.public()

    def export(self, request):
        keys(request, {"preview_id", "revision", "recipe_sha256", "format", "acknowledged"}, {"dpi", "include_inputs"})
        fmt = request["format"]
        require(fmt in ("zip", "pdf", "svg", "png"), "format")
        require(fmt == "png" or "dpi" not in request, "dpi")
        require(fmt == "zip" or "include_inputs" not in request, "include_inputs")
        with self._operation():
            preview = self._bound(request)
            if not preview.exportable[fmt]["available"]:
                first = preview.public()["exportable"][fmt]["reasons"][0]
                raise ComposerError("unavailable", fmt, first["reason"], 409, first["panel_id"])
            acknowledged = request["acknowledged"]
            required = sorted(e["warning_id"] for e in preview.audit if e["severity"] == "warning")
            require(isinstance(acknowledged, list) and all(isinstance(v, str) for v in acknowledged) and
                    sorted(acknowledged) == required, "acknowledged", "acknowledge",
                    "请逐项确认当前预览中的警告 / Acknowledge each current warning.")
            if fmt == "zip" and any(s.params for s in preview.sources):
                require(request.get("include_inputs") is True, "include_inputs", "consent",
                        "ZIP 包含原始输入和派生表，请明确确认 / Confirm inclusion of input and derived tables.")
            if fmt == "png":
                output.pixels(preview.geometry, request.get("dpi", 300))
            installed, root = preview.recheck()
            inspection = {}
            if fmt == "zip":
                raw = bundle.write(preview, required)
            elif fmt == "svg":
                raw = preview.data
            else:
                try:
                    raw, inspection = output.render(fmt, root, preview.geometry, preview.layout["panels"],
                                                    installed, request.get("dpi", 300))
                except ComposerError as exc:
                    if exc.status == 409 and exc.detail["code"] != "cancelled":
                        preview.exportable[fmt] = dict(available=False,
                            reasons=[dict(panel_id=None, reason=exc.detail["reason"])])
                    raise
            digest_before = digest(raw)

            def write(folder):
                checkpoint()
                path = folder / ("PhytoFlow_panels." + fmt)
                with path.open("xb") as out:
                    out.write(raw)
                _conflict(path.stat().st_size == len(raw) and digest(path.read_bytes()) == digest_before, "file")
                checkpoint()
                return path

            result = self.charts.export_report(fmt, write)
            return dict(result, sha256=digest_before, bytes=len(raw), acknowledged=required,
                        recipe_sha256=preview.sha, inspection=inspection)

    def reopen(self, raw):
        with self._operation():
            slots, remaining = self._budget()
            budget(slots and remaining > 0, "sources")
            received = bundle.read(raw, remaining=remaining, slots=slots)
            recovered = received.layout
            new, handles = {}, {}
            for panel in recovered["panels"]:
                src = received.sources[panel["panel_id"]]
                handle = handles.setdefault(id(src), "ps_" + secrets.token_hex(12))
                panel["source_id"] = handle
                new[handle] = src
            preview = Preview.make(recovered, (new[p["source_id"]] for p in recovered["panels"]))
            _conflict(preview.sha == received.manifest["recipe_sha256"], "recipe_sha256")
            before = received.manifest["renderer_versions"]
            now = bundle.versions()
            diff = _differences(received.geometry, preview.geometry)
            diff.update(versions_changed=before != now or received.manifest["phytoflow_version"] != __version__,
                        saved_versions=before, current_versions=now)
            response = dict(layout=recovered, sources=[v.summary(k) for k, v in new.items()],
                            source_map={p["panel_id"]: p["source_id"] for p in recovered["panels"]},
                            differences=diff, original_audit_sha256=received.original_audit_sha256,
                            preview=preview.public())
            self._commit(new, preview)
            return response

    def replay(self, request):
        keys(request, {"preview_id", "revision", "recipe_sha256", "mode"})
        mode = request["mode"]
        require(mode in ("compose", "rerender"), "mode")
        with self._operation():
            prev = self._bound(request)
            editable = {p["source_id"]: s for p, s in zip(prev.layout["panels"], prev.sources) if s.params}
            require(mode == "compose" or editable, "mode", "static_only",
                    "纯静态材料只能重组 / Static-only artwork supports composition only.", 409)
            normalized = deepcopy(prev.layout)
            normalized["revision"] += 1
            number(normalized["revision"], 0, 2**53-1, "revision", integer=True)
            slots, available = self._budget()
            new, remapped, statuses, materials = {}, {}, [], []
            if mode == "rerender":
                budget(len(editable) <= slots and sum(s.size for s in editable.values()) <= available, "sources")
            for p, src in zip(normalized["panels"], prev.sources, strict=True):
                checkpoint()
                original = p["source_id"]
                if mode == "rerender" and src.params:
                    if original not in remapped:
                        try:
                            updated = sources.rerender(src, self.charts.root)
                        except ComposerError as exc:
                            raise exc.at(p["panel_id"])
                        available -= updated.size
                        budget(available >= 0, "sources")
                        name = "ps_" + secrets.token_hex(12)
                        remapped[original] = name
                        new[name] = updated
                    p["source_id"] = remapped[original]
                    current, status = new[p["source_id"]], "rerendered"
                else:
                    current, status = src, "composed" if src.params else "static_only"
                materials.append(current)
                statuses.append(dict(panel_id=p["panel_id"], status=status,
                                     data_changed=src.inputs != current.inputs or src.table != current.table,
                                     artwork_changed=src.vector.sha != current.vector.sha,
                                     plot_data_sha256=current.bindings().get("plot_data_sha256")))
            item = Preview.make(normalized, materials)
            diff = _differences(prev.geometry, item.geometry)
            for idx, entry in enumerate(statuses):
                old = prev.geometry["observed"][idx]
                new_obs = item.geometry["observed"][idx]
                entry.update(text_changed=old["text_sha256"] != new_obs["text_sha256"],
                             fonts_changed=old["fonts"] != new_obs["fonts"],
                             geometry_changed=prev.geometry["panels"][idx] != item.geometry["panels"][idx])
            response = dict(layout=normalized, sources=[v.summary(k) for k, v in new.items()], panels=statuses,
                            preview=item.public(), differences=diff, previous_preview_id=prev.id)
            self._commit(new, item, preserve=prev.id)
            return response
