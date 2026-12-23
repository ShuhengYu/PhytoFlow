"""Recompute deterministic chart probes independently of the desktop builder.

Only the format probes already defined in tests/gallery_inputs.py are processed.
Collect PNGs, plot tables and portable metadata in a single encrypted artifact.
"""
from __future__ import annotations

import hashlib
import importlib.metadata
import io
import json
import os
from pathlib import Path
import platform
import re
import runpy
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from phytoflow.charts.engine import BioChartManager  # noqa: E402


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def collect():
    probes = runpy.run_path(str(ROOT / "tests/gallery_inputs.py"))["probes"]()
    check(len(probes) == 60, "Unexpected number of probe charts")
    output = io.BytesIO()
    versions = {k: importlib.metadata.version(k) for k in (
        "numpy", "scipy", "pandas", "matplotlib", "pillow", "contourpy", "fonttools", "kiwisolver",
    )}
    manifest = dict(python=platform.python_version(), os=sys.platform,
                    arch=platform.machine(), versions=versions, charts={})
    plotted = 0
    with tempfile.TemporaryDirectory() as tmp, zipfile.ZipFile(output, "w", zipfile.ZIP_DEFLATED) as bundle:
        manager = BioChartManager(Path(tmp))
        for chart_id, text in sorted(probes.items()):
            check(re.fullmatch("[a-z0-9_]+", chart_id), "Invalid chart name")
            content = text.replace("\n", "\r\n")
            data = manager.parse_upload(chart_id=chart_id, content_text=content, source_kind="paste")
            settings = dict(layout_preset="nature", style_schema=2, width_mm=183.0, height_mm=131.8,
                            dpi=300, palette_mode="okabe_ito", font_size=6.0,
                            title="Trial 017" if chart_id == "pca_score" else "")
            result = manager.render_chart(chart_id=chart_id, dataset_id=data["dataset_id"],
                                          mapping=data["suggested_mapping"], options=settings)
            check(result["input_sha256"] == digest(content.encode("utf8")), "Changed chart input")
            check(result["chart_id"] == chart_id and not result.get("missing_glyphs"), "Wrong chart or glyphs")
            row = {"input": result["input_sha256"], "mapping": data["suggested_mapping"]}
            for fmt in ("png", "table"):
                if fmt == "table" and not result.get("plot_data_sha256"):
                    continue
                path = manager.resolve_render_file(result["render_id"], fmt)
                check(path.is_file() and not path.is_symlink() and path.resolve().is_relative_to(Path(tmp).resolve()),
                      "Expected local output")
                raw = path.read_bytes()
                row[fmt] = digest(raw)
                check(0 < len(raw) < 5000000, "Unexpected result size")
                if fmt == "table":
                    check(row[fmt] == result["plot_data_sha256"] and b"\t" in raw, "Plot table mismatch")
                    plotted += 1
                else:
                    check(raw.startswith(b"\x89PNG\r\n\x1a\n"), "Expected PNG")
                bundle.writestr(chart_id + "." + fmt, raw)
            manifest["charts"][chart_id] = row
            print("Verified", chart_id, flush=True)
        check(plotted == 37, "Unexpected count of plot tables")
        bundle.writestr("summary.json", json.dumps(manifest, sort_keys=True).encode("utf8"))
    return output.getvalue()


def main():
    sys.path.insert(0, str(ROOT / "scripts"))
    from ci_handoff import seal

    raw = collect()
    encrypted = seal(raw, os.environ["PUBLIC_CERTIFICATE"])
    with Path("chart-results.der").open("xb") as stream:
        stream.write(encrypted)
    print("Collected 60 chart outputs and 37 plot tables", digest(raw), flush=True)


if __name__ == "__main__":
    main()
