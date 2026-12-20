"""Render and verify the local synthetic case collection using production BioChart code.

Example: python scripts/build_plant_cases.py --out build/plant-cases --thumbnails frontend/plant_cases
The output is a standalone gallery. Only downscaled synthetic previews belong in frontend/.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
from concurrent.futures import ProcessPoolExecutor
import json
import shutil
import sys
import tempfile
import traceback
from pathlib import Path
from zipfile import ZipFile

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from phytoflow import __version__
from phytoflow.api.chart_restore import restore_chart
from phytoflow.charts.case_library import CASES, case_options
from phytoflow.charts.engine import (
    ALL_RENDERERS,
    auto_map_columns,
    BioChartManager,
    reproduce_from_bundle,
)
from phytoflow.charts.replay_files import SOURCES
from phytoflow.charts.specs import CHART_SPEC_MAP
from phytoflow.research.figure_svg import static_svg


def digest(data):
    return hashlib.sha256(data).hexdigest()


def render(manager, case_id, root, thumbs, dpi):
    item = CASES[case_id]
    chart = item["chart_id"]
    spec = CHART_SPEC_MAP[chart]
    opened = manager.load_case(case_id)
    dataset = opened["dataset"]
    result = manager.render_chart(
        chart_id=chart,
        dataset_id=dataset["dataset_id"],
        mapping=dataset["suggested_mapping"],
        options=dict(opened["options"], dpi=dpi),
    )
    if result.get("missing_glyphs"):
        raise ValueError(f"Missing glyphs: {result['missing_glyphs']}")
    bundle = manager.resolve_render_file(result["render_id"], "zip")
    restored = restore_chart(bundle.read_bytes(), manager)
    if restored["dataset"]["source_meta"].get("case_id") != case_id:
        raise ValueError("Reopened input no longer matches its built-in case.")
    with ZipFile(bundle) as z:
        recipe = json.loads(z.read("recipe.json"))
        if z.testzip() or digest(z.read("input_data.tsv")) != recipe["input_sha256"]:
            raise ValueError("Corrupt package or input digest.")
        original = z.read(chart + ".png")
        svg = static_svg(z.read(chart + ".svg").decode())
        if static_svg(svg.xml().decode()).xml() != svg.xml():
            raise ValueError("SVG not stable for plate assembly.")
        if not z.read(chart + ".pdf").startswith(b"%PDF-"):
            raise ValueError("Missing PDF header.")
    replay = reproduce_from_bundle(bundle.parent / "input_data.tsv", recipe, bundle.parent / "replay")
    if Path(replay["png"]).read_bytes() != original:
        raise ValueError("Replayed PNG differs from original.")
    folder = root / "cases" / case_id
    folder.mkdir(parents=True, exist_ok=True)
    for fmt in ("svg", "pdf", "png", "zip", "recipe", "table"):
        if fmt not in result["files"]:
            continue
        source = manager.resolve_render_file(result["render_id"], fmt)
        filename = {"table": "plot_data.tsv", "recipe": "recipe.json", "zip": "replay.zip"}.get(
            fmt, "figure." + fmt
        )
        shutil.copyfile(source, folder / filename)
    (folder / "input.tsv").write_bytes(b"\xef\xbb\xbf" + (bundle.parent / "input_data.tsv").read_bytes())
    with Image.open(folder / "figure.png") as img:
        img.thumbnail((540, 330), Image.Resampling.LANCZOS)
        img.convert("RGB").save(folder / "thumb.webp", "WEBP", quality=91, method=5)
    if thumbs:
        thumbs.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(folder / "thumb.webp", thumbs / (case_id + ".webp"))
    return dict(
        **item,
        chart_zh=spec.name_zh,
        chart_en=spec.name_en,
        guide_zh=spec.guide_zh,
        guide_en=spec.guide_en,
        tags=list(spec.tags),
        rows=dataset["rows"],
        cols=dataset["cols"],
        columns=[p["name"] for p in dataset["columns"]],
        mapping=recipe["mapping"],
        input_sha256=recipe["input_sha256"],
        plot_data_sha256=recipe.get("plot_data_sha256"),
        png_sha256=digest(original),
        replay_same=True,
        dpi=dpi,
    )


def assemble(root, entries):
    expected = {case["chart_id"] for case in CASES.values()}
    if set(entries) != set(CASES) or expected != set(CHART_SPEC_MAP) or expected != set(ALL_RENDERERS):
        raise ValueError("Incomplete case or chart coverage.")
    ordered = [entries[k] for k in CASES]
    runtime = {f"runtime/{src}": (ROOT / src).read_bytes() for src in SOURCES}
    for key, item in entries.items():
        case_dir = root / "cases" / key
        recipe = json.loads((case_dir / "recipe.json").read_text(encoding="utf-8"))
        if (
            any(item.get(k) != value for k, value in CASES[key].items())
            or recipe["phytoflow_version"] != __version__
            or item["input_sha256"]
            != digest((case_dir / "input.tsv").read_bytes().removeprefix(b"\xef\xbb\xbf"))
            or item["png_sha256"] != digest((case_dir / "figure.png").read_bytes())
        ):
            raise ValueError(f"Stale or corrupt case {key}. Rebuild before assembling.")
        with ZipFile(case_dir / "replay.zip") as archive:
            files = {
                "input_data.tsv": "input.tsv",
                "recipe.json": "recipe.json",
                **{f"{item['chart_id']}.{fmt}": f"figure.{fmt}" for fmt in ("svg", "pdf", "png")},
            }
            if item.get("plot_data_sha256"):
                files[f"{item['chart_id']}_plot_data.tsv"] = "plot_data.tsv"
            for name, local in files.items():
                raw = (case_dir / local).read_bytes()
                if local == "input.tsv":
                    raw = raw.removeprefix(b"\xef\xbb\xbf")
                if archive.read(name) != raw:
                    raise ValueError(f"Replay and standalone {local} differ in {key}.")
            bundled = {n for n in archive.namelist() if n.startswith("runtime/")}
            if bundled != runtime.keys() or any(archive.read(n) != raw for n, raw in runtime.items()):
                raise ValueError(f"Stale replay code in {key}. Render all cases again after code changes.")
    studies = root / "studies"
    studies.mkdir(exist_ok=True)
    for study in sorted({item["study"] for item in ordered if item.get("study")}):
        path = studies / f"PhytoFlow_{study}_inputs.zip"
        path.write_bytes(BioChartManager.study_archive(study))
        with ZipFile(path) as files:
            for field in json.loads(files.read("inputs.json"))["inputs"]:
                case_file = root / "cases" / field["id"] / "input.tsv"
                if files.read(field["filename"]) != case_file.read_bytes():
                    raise ValueError(f"Mismatched series input {field['id']}.")
    for field in ("input_sha256", "png_sha256"):
        if len({entry[field] for entry in ordered}) != len(ordered):
            raise ValueError(f"Cases have duplicate {field}.")
    (root / "manifest.json").write_text(json.dumps(ordered, indent=2, ensure_ascii=False), encoding="utf-8")
    with (root / "catalog.tsv").open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "id",
                "area_zh",
                "study_zh",
                "step",
                "title_zh",
                "chart_zh",
                "chart_id",
                "tip_zh",
                "title_en",
                "tip_en",
                "rows",
                "cols",
                "dpi",
                "synthetic",
                "input_sha256",
                "png_sha256",
                "replay_same",
            ],
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(ordered)
    template = Path(__file__).with_name("plant_gallery_offline.html").read_text(encoding="utf-8")
    html = template.replace("__CASE_JSON__", json.dumps(ordered, ensure_ascii=False).replace("<", r"\u003c"))
    (root / "index.html").write_text(html, encoding="utf-8")
    print(f"Verified {len(ordered)} distinct inputs and {len(expected)} chart types.", flush=True)


def preview(task):
    """Render a gallery illustration using the same source data and layout as the workbench."""
    import matplotlib.pyplot as plt
    from phytoflow.charts.style import publication_rc, style_options
    from phytoflow.charts.renderers_omics import VOLCANO_LOG10

    key, dest, dpi = task
    table = BioChartManager.case_table(key)
    chart = table.source_meta["chart_id"]
    mapping = auto_map_columns(CHART_SPEC_MAP[chart], table)
    opts = dict(case_options(key), dpi=dpi)
    opts.update(style_options(opts))
    if chart == "volcano_plot":
        opts["_volcano_log10"] = VOLCANO_LOG10
    if chart == "corr_heatmap":
        opts.setdefault("p_adjust", "bh")
    with publication_rc(options=opts):
        before = set(plt.get_fignums())
        try:
            fig, _ = ALL_RENDERERS[chart](table.df, mapping, opts)
            png = io.BytesIO()
            fig.savefig(png, format="png", dpi=dpi, bbox_inches=fig.bbox_inches.frozen())
        finally:
            for number in set(plt.get_fignums()) - before:
                plt.close(number)
    png.seek(0)
    target = dest / (key + ".webp")
    with Image.open(png) as img:
        img.thumbnail((540, 330), Image.Resampling.LANCZOS)
        img.convert("RGB").save(target, "WEBP", quality=91, method=5)
    return key, digest(target.read_bytes())


def gallery(args):
    if args.thumbnails is None or args.only or args.assemble_only:
        raise SystemExit("Use --previews-only with --thumbnails and the entire gallery")
    dest = args.thumbnails.resolve()
    dest.mkdir(parents=True, exist_ok=True)
    tasks = [(key, dest, args.dpi) for key in CASES]
    with ProcessPoolExecutor(max_workers=args.workers) as workers:
        results = {}
        for i, (key, sha) in enumerate(workers.map(preview, tasks), 1):
            results[key] = sha
            if i % 30 == 0:
                print(f"{i}/{len(tasks)} previews", flush=True)
    if results.keys() != CASES.keys() or len(set(results.values())) != len(CASES):
        raise ValueError("Missing or repeated plant previews")
    (args.out / "preview_sha256.json").write_text(json.dumps(results, indent=2), encoding="utf-8")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--thumbnails", type=Path)
    ap.add_argument("--dpi", type=int, default=300, choices=[120, 180, 300])
    ap.add_argument(
        "--only", nargs="+", choices=list(CASES), help="Rebuild listed cases into an existing collection"
    )
    ap.add_argument("--assemble-only", action="store_true")
    ap.add_argument("--previews-only", action="store_true", help="Build the desktop gallery without exporting case archives")
    ap.add_argument("--workers", type=int, default=2, choices=range(1, 9), help="Parallel preview rendering processes")
    args = ap.parse_args()
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=True)
    if args.previews_only:
        return gallery(args)
    cache = root.parent / (root.name + "_checks")
    cache.mkdir(exist_ok=True)
    bad = []
    if not args.assemble_only:
        with tempfile.TemporaryDirectory(dir=cache) as work:
            manager = BioChartManager(Path(work), max_renders=3)
            for idx, key in enumerate(args.only or CASES, 1):
                try:
                    info = render(manager, key, root, args.thumbnails, args.dpi)
                    (cache / (key + ".json")).write_text(
                        json.dumps(info, ensure_ascii=False), encoding="utf-8"
                    )
                    print(idx, key, "OK", flush=True)
                except Exception:  # noqa: BLE001 - report every failing case before exiting nonzero.
                    traceback.print_exc()
                    print("FAILED", key, flush=True)
                    bad.append(key)
    if bad:
        raise SystemExit(f"Failed cases {bad}")
    entries = {k: json.loads((cache / (k + ".json")).read_text(encoding="utf-8")) for k in CASES}
    assemble(root, entries)


if __name__ == "__main__":
    main()
