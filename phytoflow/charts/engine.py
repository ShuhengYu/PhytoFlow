"""BioChart Gallery orchestration engine: DatasetStore, smart column auto-mapping, rendering, and reproducibility."""

from __future__ import annotations

import hashlib
import io
import json
import os
import stat
import re
import secrets
import shutil
import tempfile
import threading
from collections import OrderedDict
from contextlib import contextmanager
from typing import NamedTuple
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import matplotlib.pyplot as plt
import pandas as pd

from phytoflow import __version__
from phytoflow.charts.demo_data import get_demo_tsv
from phytoflow.charts.case_library import CASE_EDITION, CASES, case_data, case_options
from phytoflow.charts.io_parser import ParsedTable, parse_delimited_text, parse_local_file, parse_uploaded_payload
from phytoflow.charts.renderers_advanced import ADVANCED_RENDERERS
from phytoflow.charts.renderers_basic import BASIC_RENDERERS
from phytoflow.charts.renderers_omics import OMICS_RENDERERS, VOLCANO_LOG10, volcano_log_method
from phytoflow.charts.specs import CHART_SPEC_MAP, CHART_SPECS, ChartSpec
from phytoflow.charts import layouts
from phytoflow.charts.categories import CATEGORIES, check_catalog
from phytoflow.charts.style import JOURNAL_PALETTES, THEMES, publication_rc, save_figure_bundle, style_options
from phytoflow.charts.table_check import DERIVED, LIMIT as DIAGNOSTIC_LIMIT, derived_difference, replay_recipe
from phytoflow.charts.studio_common import STUDIO_RENDERERS, options as studio_options
from phytoflow.charts import synteny, circos, networks, profiles as _profile_charts  # noqa: F401 (register renderers)
from phytoflow.charts import plant_family, plant_genome, plant_omics, plant_links, plant_traits  # noqa: F401
from phytoflow.charts.plant_import import TREE_LIMIT, TREE_SUFFIXES, newick_table
from phytoflow.charts.anchor_import import join_anchors
from phytoflow.core.mpl_lock import MPL_RENDER_LOCK

RendererFn = Callable[[pd.DataFrame, Dict[str, object], Dict[str, object]], Tuple[plt.Figure, Dict[str, object]]]

ALL_RENDERERS: Dict[str, RendererFn] = {
    **BASIC_RENDERERS,
    **ADVANCED_RENDERERS,
    **OMICS_RENDERERS,
    **STUDIO_RENDERERS,
}
check_catalog(ALL_RENDERERS)

# Maps compatible PhytoFlow job result filenames to default chart recommendations
JOB_ARTIFACT_CHARTS: Dict[str, List[str]] = {
    "deg_results.tsv": ["volcano_plot", "ma_plot", "hist_kde", "scatter_reg"],
    "enrichment_results.tsv": ["enrich_bubble"],
    "tpm_matrix.tsv": ["cluster_heatmap", "corr_heatmap", "radial_heatmap"],
    "counts_matrix.tsv": ["cluster_heatmap", "corr_heatmap", "radial_heatmap"],
    "cpm_matrix.tsv": ["cluster_heatmap", "corr_heatmap", "radial_heatmap"],
    "physicochemical_table.tsv": ["hist_kde", "box_jitter", "violin_box", "raincloud", "scatter_reg", "chrom_map", "genome_circos"],
    "kaks_pairs.tsv": ["scatter_reg", "box_jitter", "violin_box", "hist_kde"],
    "cis_elements_summary.tsv": ["cluster_heatmap", "corr_heatmap"],
    "cis_elements_canonical_sites.tsv": ["cis_track"],
    "cis_elements_hits.tsv": ["cis_track"],
    "phylogeny.nwk": ["annotated_tree"],
    "family_members.tsv": ["chrom_map", "genome_circos"],
}


def auto_map_columns(spec: ChartSpec, table: ParsedTable) -> Dict[str, object]:
    """Heuristically suggest best column mappings from column names + numeric/categorical profiles."""
    profiles = table.column_profiles()
    num_cols = [str(p["name"]) for p in profiles if p["type"] == "numeric"]
    cat_cols = [str(p["name"]) for p in profiles if p["type"] != "numeric"]
    all_cols = [str(p["name"]) for p in profiles]

    mapping: Dict[str, object] = {}
    used: set[str] = set()

    for role in spec.roles:
        if spec.strict_mapping:
            # A gene rank, another chromosome's length or raw P must never
            # silently fill a physical or adjusted-probability role.
            if role.kind == "multi_any":
                mapping[role.key] = [] if mapping.get("group") and mapping.get("member") else all_cols
                if mapping[role.key]:
                    mapping["group"] = mapping["member"] = ""
            elif spec.id == "cis_track" and role.key == "tracks":
                # Raw motif tables may have several numeric metadata columns.
                # Never treat a count, a coordinate or a scan span as expression.
                mapping[role.key] = [col for col in num_cols if col not in used
                                     and col.casefold().startswith(("expr_", "tpm_", "signal_"))]
            elif spec.id == "ancestry_q" and role.key == "values":
                # Never infer a Q vector from arbitrary numeric metadata such as
                # coordinates, collection years or sample serial numbers.
                mapping[role.key] = [
                    col for col in all_cols if col not in used
                    and re.fullmatch(r"(?:[qk]|ancestry|cluster|component)[ _-]?\d+", col, re.I)
                ]
            elif role.kind == "multi_numeric":
                mapping[role.key] = [col for col in num_cols if col not in used]
            else:
                chosen = next((col for hint in role.hints for col in all_cols
                               if col not in used and col.casefold() == hint.casefold()), "")
                mapping[role.key] = chosen
                used.add(chosen)
            continue
        if role.kind == "multi_numeric":
            picks = [c for c in num_cols if c not in used]
            # Heatmaps must never silently drop samples from the selected matrix.
            if spec.id not in ("corr_heatmap", "cluster_heatmap"):
                picks = picks[:35]
            mapping[role.key] = picks
            used.update(picks)
            continue
        if role.kind == "multi_any":
            picks = [c for c in all_cols if c not in used]
            mapping[role.key] = picks if len(picks) <= 8 else []
            used.update(mapping[role.key])
            continue

        # Numeric chromosome names are identifiers. Guessing a raw probability
        # from a position, allele frequency or adjusted P changes the analysis.
        if spec.id in ("gwas_manhattan", "gwas_qq") or role.key == "chrom":
            aliases = [h.casefold().replace("_", "") for h in role.hints]
            if role.key == "pval":
                aliases += ["rawp", "praw", "rawpvalue"]
            chosen = next((c for hint in aliases for c in all_cols
                           if c not in used and c.lstrip("#").casefold().replace("_", "").replace("-", "") == hint), "")
            mapping[role.key] = chosen
            if chosen:
                used.add(chosen)
            continue
        pool = num_cols if role.kind == "numeric" else (cat_cols if role.kind == "categorical" else all_cols)
        if not pool:
            pool = all_cols

        chosen: Optional[str] = None
        # 1a. Exact case-insensitive match first (so hint "p" matches "P", not "BP")
        for hint in role.hints:
            h = hint.lower()
            for col in pool:
                if col not in used and col.lower() == h:
                    chosen = col
                    break
            if chosen:
                break
        # 1b. Substring match for hints with length >= 2
        if chosen is None and role.key != "padj":
            for hint in role.hints:
                h = hint.lower()
                if len(h) < 2:
                    continue
                for col in pool:
                    if col not in used and h in col.lower():
                        chosen = col
                        break
                if chosen:
                    break
        # 2. Fallback to first unused column of matching kind — EXCEPT strict semantic roles (e.g. padj/FDR)
        #    so raw 'pvalue' is NEVER silently masqueraded as FDR-adjusted 'padj'!
        strict_semantic_roles = {"padj"}
        if chosen is None and role.required and role.key not in strict_semantic_roles:
            for col in pool:
                if col not in used:
                    chosen = col
                    break
        if chosen is None and role.required and role.key not in strict_semantic_roles and all_cols:
            chosen = all_cols[0]

        mapping[role.key] = chosen or ""
        if chosen:
            used.add(chosen)
    return mapping


_SNAPSHOT_LIMITS = {"svg": 10 << 20, "recipe": 2 << 20, "zip": 48 << 20, "table": 48 << 20}
_FORMATS = frozenset(("png", "svg", "pdf", "zip", "recipe", "table", "html", "webm", "mp4"))


class _RegisteredFile(NamedTuple):
    path: Path
    identity: tuple
    sha256: str


def _identity(info):
    if not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
        raise ValueError("Expected a regular render file")
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns


def _inspect(path, folder):
    if (path.parent != folder or folder.is_symlink() or folder.resolve(strict=True) != folder
            or path.is_symlink() or path.resolve(strict=True) != path):
        raise ValueError("Invalid render path")
    return _identity(path.lstat())


def _read_registered(entry, limit):
    size = entry.identity[2]
    if not 0 < size <= limit:
        raise ValueError("Render file outside snapshot limits")
    with entry.path.open("rb") as stream:
        if _identity(os.fstat(stream.fileno())) != entry.identity:
            raise ValueError("Changed render file")
        raw = stream.read(size + 1)
    if (len(raw) != size or hashlib.sha256(raw).hexdigest() != entry.sha256 or
            _inspect(entry.path, entry.path.parent) != entry.identity):
        raise ValueError("Render bytes changed")
    return raw


class BioChartManager:
    """Thread-safe manager for parsed datasets and rendered BioChart vector artifacts."""

    def __init__(self, data_dir: Path, max_datasets: int = 24, max_renders: int = 40, *, session=False) -> None:
        self.root = (data_dir / "biocharts").resolve()
        self.root.mkdir(parents=True, exist_ok=True)
        # Desktop downloads can contain the entire input table. Each running
        # instance owns a private cache. Never sweep other sessions or job folders.
        self._session = None
        if session:
            self._session = tempfile.TemporaryDirectory(prefix="session_", dir=self.root, ignore_cleanup_errors=True)
            self.root = Path(self._session.name)
        self.max_datasets = max_datasets
        self.max_renders = max_renders
        self._lock = threading.Lock()
        self._render_lock = MPL_RENDER_LOCK
        self._datasets: OrderedDict[str, ParsedTable] = OrderedDict()
        self._references: OrderedDict[str, tuple[str, str, bytes]] = OrderedDict()
        self._renders: OrderedDict[str, Dict[str, _RegisteredFile]] = OrderedDict()
        self._readers: Dict[str, int] = {}
        self._retired = set()
        self._closed = False

    def close(self) -> None:
        """Release only this instance's temporary exports once serving has stopped."""
        with self._lock:
            self._datasets.clear()
            self._references.clear()
            self._renders.clear()
            self._closed = True
            if self._readers:
                # The last reader owns session cleanup, even across a second close().
                return
            session, self._session = self._session, None
        if session is not None:
            session.cleanup()

    def get_catalog(self) -> Dict[str, object]:
        from .purposes import gallery_spec

        return {
            "version": __version__,
            "total": len(CHART_SPECS),
            "publication": layouts.catalog(),
            "palettes": list(JOURNAL_PALETTES.keys()),
            "palette_colors": JOURNAL_PALETTES,
            "theme_colors": {key: preset.colors for key, preset in THEMES.items()},
            "categories": [group.to_dict() for group in CATEGORIES],
            "all_charts": {"id": "all", "label_zh": "全部图表", "label_en": "All charts", "count": len(CHART_SPECS)},
            "charts": [gallery_spec(c) for c in CHART_SPECS],
            "plant_cases": list(CASES.values()),
            "case_edition": CASE_EDITION,
            "job_artifact_charts": JOB_ARTIFACT_CHARTS,
        }

    def store_dataset(self, table: ParsedTable, chart_id: Optional[str] = None, *,
                      reference: Optional[bytes] = None) -> Dict[str, object]:
        if chart_id in STUDIO_RENDERERS and table.warnings:
            raise ValueError("Input would be incomplete. Subset it first. " + " ".join(table.warnings))
        ds_id = "ds_" + secrets.token_hex(8)
        ref = None
        if chart_id in DERIVED and reference and len(reference) <= DIAGNOSTIC_LIMIT:
            ref = (chart_id, hashlib.sha256(reference).hexdigest(), reference)
        with self._lock:
            self._datasets[ds_id] = table
            if ref:
                self._references[ds_id] = ref
                while sum(len(r[2]) for r in self._references.values()) > DIAGNOSTIC_LIMIT:
                    self._references.popitem(last=False)
            while len(self._datasets) > self.max_datasets:
                # Browsing examples should not evict the most recent imported draft.
                expired = next(iter(self._datasets))
                if table.source_kind == "demo" and self.max_datasets > 1:
                    latest = next((k for k in reversed(self._datasets)
                                   if self._datasets[k].source_kind != "demo"), None)
                    if expired == latest:
                        expired = next(k for k in self._datasets if k != latest)
                del self._datasets[expired]
                self._references.pop(expired, None)
        suggested = auto_map_columns(CHART_SPEC_MAP[chart_id], table) if (chart_id and chart_id in CHART_SPEC_MAP) else {}
        return {
            "dataset_id": ds_id,
            "filename": table.filename,
            "encoding": table.encoding,
            "delimiter": table.delimiter,
            "sheet_name": table.sheet_name,
            "available_sheets": table.available_sheets,
            "rows": int(table.df.shape[0]),
            "cols": int(table.df.shape[1]),
            "columns": table.column_profiles(),
            "preview": table.preview_records(limit=20),
            "warnings": table.warnings,
            "source_kind": table.source_kind,
            "source_meta": table.source_meta,
            **({"tree_tsv": table.df.to_csv(sep="\t", index=False, lineterminator="\n")}
               if chart_id == "annotated_tree" and table.source_meta.get("newick_sha256") else {}),
            "suggested_mapping": suggested,
        }

    def load_anchors(self, fmt: str, links: str, coordinates: str) -> Dict[str, object]:
        return self.store_dataset(join_anchors(fmt, links, coordinates), "synteny_atlas")

    @staticmethod
    def case_table(case_id: str) -> ParsedTable:
        data = case_data(case_id)
        key = CASES[case_id]["chart_id"]
        return parse_delimited_text(
            data, filename=f"{case_id}_simulated.tsv", encoding="utf-8", delimiter="\t", source_kind="demo",
            source_meta={"chart_id": key, "case_id": case_id, "case_edition": CASE_EDITION,
                         "synthetic": True, "demo": True},
        )

    def load_case(self, case_id: str) -> Dict[str, object]:
        table = self.case_table(case_id)
        key = table.source_meta["chart_id"]
        return {"chart_id": key, "dataset": self.store_dataset(table, key), "options": case_options(case_id)}

    @classmethod
    def study_archive(cls, study: str) -> bytes:
        """Export a curated data collection. Paths come only from the local catalogue."""
        items = [x for x in CASES.values() if x.get("study") and x["study"] == study]
        if not items:
            raise ValueError("未找到专题 / Unknown teaching series.")
        header = items[0]
        info = [f"PhytoFlow {__version__} · {header['study_zh']} / {header['study_en']}",
                "模拟教学数据。请解压并按目录选图、打开对应 TSV。此包只包含各图输入与说明。",
                "Synthetic teaching data. Extract the files and open each TSV with its listed chart.",
                "", header["method_zh"], header["method_en"], ""]
        target = io.BytesIO()
        entries = []
        with ZipFile(target, "w") as package:
            def put(name, body):
                package.writestr(ZipInfo(name), body, compress_type=ZIP_DEFLATED)

            for item in items:
                key, chart = item["id"], item["chart_id"]
                source = cls.case_table(key)
                data = source.df.to_csv(sep="\t", index=False, lineterminator="\r\n").encode("utf-8-sig")
                filename = f"{item['step']:02d}_{key}.tsv"
                put(filename, data)
                spec = CHART_SPEC_MAP[chart]
                entries.append(dict(id=key, chart_id=chart, filename=filename,
                                    file_sha256=hashlib.sha256(data).hexdigest(),
                                    mapping=auto_map_columns(spec, source), options=case_options(key)))
                info.extend([f"{filename}   {spec.name_zh} / {spec.name_en}",
                             item["title_zh"] + "   " + item["title_en"], item["tip_zh"], item["tip_en"], ""])
            put("README.txt", "\r\n".join(info).encode("utf-8-sig"))
            manifest = dict(study=study, edition=CASE_EDITION, synthetic=True, inputs=entries)
            put("inputs.json", json.dumps(manifest, ensure_ascii=False, indent=2).encode())
        return target.getvalue()

    def load_demo(self, chart_id: str) -> Dict[str, object]:
        if chart_id not in CHART_SPEC_MAP:
            raise ValueError(f"Unknown chart id '{chart_id}'.")
        tsv = get_demo_tsv(chart_id)
        table = parse_delimited_text(
            tsv,
            filename=f"{chart_id}_plant_demo.tsv",
            encoding="utf-8",
            delimiter="\t",
            source_kind="demo",
            source_meta={"chart_id": chart_id},
        )
        return self.store_dataset(table, chart_id=chart_id)

    def parse_upload(
        self,
        *,
        chart_id: Optional[str] = None,
        filename: str = "table.tsv",
        content_text: Optional[str] = None,
        content_b64: Optional[str] = None,
        encoding: str = "auto",
        delimiter: str = "auto",
        sheet_name: Optional[str] = None,
        source_kind: str = "upload",
        wgcna: bool = False,
    ) -> Dict[str, object]:
        if chart_id == "annotated_tree" and (
            filename.lower().endswith(TREE_SUFFIXES)
            or (content_text or "").lstrip().startswith("(")
        ):
            table = newick_table(filename, content_text=content_text, content_b64=content_b64, source=source_kind)
            return self.store_dataset(table, chart_id=chart_id)
        table = parse_uploaded_payload(
            filename=filename,
            content_text=content_text,
            content_b64=content_b64,
            encoding=encoding,
            delimiter=delimiter,
            sheet_name=sheet_name,
            source_kind=source_kind,
            source_meta={"wgcna": True} if wgcna and chart_id == "interaction_network" else None,
        )
        return self.store_dataset(table, chart_id=chart_id)

    def import_job_file(
        self,
        *,
        job_id: str,
        job_name: str,
        file_path: Path,
        chart_id: Optional[str] = None,
    ) -> Dict[str, object]:
        meta: Dict[str, object] = {"job_id": job_id, "job_name": job_name, "artifact": file_path.name}
        if chart_id == "annotated_tree" and file_path.name == "phylogeny.nwk":
            if file_path.stat().st_size > TREE_LIMIT:
                raise ValueError("Newick exceeds 2 MiB.")
            table = newick_table(file_path.name, raw=file_path.read_bytes(), source="job", meta=meta)
            return self.store_dataset(table, chart_id=chart_id)
        # Reuse verified chromosome lengths from structure_metadata.json when importing M2 gene-family tables
        if file_path.name in ("family_members.tsv", "physicochemical_table.tsv"):
            struct_meta_path = file_path.parent / "structure_metadata.json"
            if (struct_meta_path.is_file() and not struct_meta_path.is_symlink()
                    and struct_meta_path.resolve().parent == file_path.resolve().parent
                    and struct_meta_path.stat().st_size <= 32 * 1024 * 1024):
                try:
                    sm = json.loads(struct_meta_path.read_text(encoding="utf-8"))
                    lengths = sm.get("chrom_lengths") if isinstance(sm, dict) else None
                    if isinstance(lengths, dict) and lengths and all(
                        type(v) is int and 0 < v <= 10**15 for v in lengths.values()
                    ):
                        meta["chrom_lengths"] = lengths
                except (OSError, ValueError):
                    pass
        table = parse_local_file(
            file_path,
            source_kind="job",
            source_meta=meta,
        )
        return self.store_dataset(table, chart_id=chart_id)

    def get_dataset(self, ds_id: str) -> Optional[ParsedTable]:
        with self._lock:
            return self._datasets.get(ds_id)

    def render_chart(
        self,
        *,
        chart_id: str,
        dataset_id: str,
        mapping: Dict[str, object],
        options: Dict[str, object],
    ) -> Dict[str, object]:
        spec = CHART_SPEC_MAP.get(chart_id)
        if not spec:
            raise ValueError(f"Unknown chart id '{chart_id}'.")
        renderer = ALL_RENDERERS.get(chart_id)
        if not renderer:
            raise RuntimeError(f"Renderer not implemented for '{chart_id}'.")
        table = self.get_dataset(dataset_id)
        if not table:
            raise ValueError("Dataset expired or not found; please re-load data.")

        # Validate required column roles cleanly
        effective_map = dict(mapping or {})
        auto_map = auto_map_columns(spec, table)
        for role in spec.roles:
            val = effective_map.get(role.key)
            if spec.strict_mapping:
                if role.key not in effective_map:
                    effective_map[role.key] = auto_map[role.key]
            elif role.required and (val is None or val == "" or val == []):
                effective_map[role.key] = auto_map.get(role.key, "")

        clean_opts = dict(options or {})
        clean_opts.update(style_options(clean_opts))
        # This is a recipe version, not an editable plotting option.
        clean_opts.pop("_volcano_log10", None)
        # A preview may be truncated. No figure or archive should be.
        if table.warnings:
            raise ValueError("Incomplete input / 导入表被截断。请明确选取需要的行、列后再导入。 " + " ".join(table.warnings))
        if chart_id == "corr_heatmap":
            clean_opts.setdefault("p_adjust", "bh")
        if chart_id == "interaction_network" and table.source_meta.get("wgcna"):
            if clean_opts.get("directed"):
                raise ValueError("WGCNA co-expression edges are undirected / WGCNA 共表达边没有调控方向。")
            clean_opts["directed"] = False
        if spec.strict_mapping:
            clean_opts.pop("_job_chrom_lengths", None)
            if chart_id == "synteny_atlas" and (
                table.source_meta.get("rank_only") or not all(effective_map.get(f"length_{s}") for s in "ab")
            ):
                clean_opts.setdefault("scale", "rank")
            clean_opts = studio_options(spec, clean_opts)
            if chart_id == "network_venn":
                fmt = clean_opts["format"]
                if fmt == "wide" or (fmt == "auto" and not (effective_map["group"] and effective_map["member"])):
                    effective_map["group"] = effective_map["member"] = ""
                else:
                    effective_map["sets"] = []
        if isinstance(table.source_meta.get("chrom_lengths"), dict) and "_job_chrom_lengths" not in clean_opts:
            clean_opts["_job_chrom_lengths"] = table.source_meta["chrom_lengths"]
        dpi = max(120, min(int(clean_opts.get("dpi", 300)), 600))
        if layouts.modern(clean_opts):
            font_size = clean_opts["font_size"]
        else:
            font_size = max(7.0, min(float(clean_opts.get("font_size", 10.0)), 18.0))
            clean_opts["width"] = max(4.0, min(float(clean_opts.get("width", 7.6)), 16.0))
            clean_opts["height"] = max(3.2, min(float(clean_opts.get("height", 5.2)), 14.0))
        clean_opts.update(dpi=dpi, font_size=font_size)

        render_id = "ch_" + secrets.token_hex(8)
        out_dir = self.root / render_id
        data_tsv = table.df.to_csv(sep="\t", index=False, lineterminator="\r\n")
        recipe = {
            "input_sha256": hashlib.sha256(data_tsv.encode("utf-8")).hexdigest(),
            "table_shape": list(table.df.shape),
            "import_warnings": list(table.warnings),
            "phytoflow_version": __version__,
            "rendered_at_utc": datetime.now(timezone.utc).isoformat(),
            "chart_id": chart_id,
            "source_filename": table.filename,
            "source_kind": table.source_kind,
            "source_meta": table.source_meta,
            "mapping": effective_map,
            "options": clean_opts,
            "dpi": dpi,
            "font_size": font_size,
        }

        if layouts.modern(clean_opts):
            recipe["style_schema"] = layouts.SCHEMA
        render_opts = clean_opts
        if chart_id == "volcano_plot":
            method = volcano_log_method(table.source_meta) if table.source_kind == "bundle" else VOLCANO_LOG10
            recipe["volcano_log10"] = method
            render_opts = dict(clean_opts, _volcano_log10=method)

        with self._render_lock:
            with publication_rc(font_size=font_size, theme=clean_opts["theme"], options=clean_opts):
                existing = set(plt.get_fignums())
                try:
                    fig, stats_meta = renderer(table.df, effective_map, render_opts)
                    inspector = stats_meta.pop("_inspect", None)
                    plot_tsv = stats_meta.pop("_table", None)
                    if spec.strict_mapping:
                        recipe["summary"] = stats_meta
                    # Export COMPLETE input table into reproducible bundle (never truncate at 50,000 rows!)
                    files = save_figure_bundle(
                        fig=fig,
                        out_dir=out_dir,
                        chart_id=chart_id,
                        dpi=dpi,
                        recipe=recipe,
                        data_tsv=data_tsv,
                        plot_tsv=plot_tsv,
                    )
                except Exception:
                    for number in set(plt.get_fignums()) - existing:
                        plt.close(number)
                    shutil.rmtree(out_dir, ignore_errors=True)
                    raise

        try:
            self._register_files(render_id, files)
        except Exception:
            self._remove_render(render_id)
            raise

        delta = None
        with self._lock:
            ref = self._references.get(dataset_id)
        if (ref and ref[0] == chart_id and plot_tsv and ref[1] != recipe.get("plot_data_sha256")
                and recipe["input_sha256"] == table.source_meta.get("restored_input")):
            delta = derived_difference(chart_id, ref[2], plot_tsv)
        return {
            "render_id": render_id,
            "chart_id": chart_id,
            **({"derived_comparison": delta} if delta else {}),
            "stats": stats_meta,
            "inspector": inspector,
            "missing_glyphs": recipe.get("missing_glyphs", []),
            "layout": recipe.get("layout"),
            "mapping": effective_map,
            "plot_data_sha256": recipe.get("plot_data_sha256"),
            "input_sha256": recipe["input_sha256"],
            "files": {
                "png": f"/api/charts/file/{render_id}/png",
                "svg": f"/api/charts/file/{render_id}/svg",
                "pdf": f"/api/charts/file/{render_id}/pdf",
                "zip": f"/api/charts/file/{render_id}/zip",
                "recipe": f"/api/charts/file/{render_id}/recipe",
                **({"table": f"/api/charts/file/{render_id}/table"} if "table" in files else {}),
            },
        }

    def _remove_render(self, render_id):
        folder = self.root / render_id
        if (folder.parent == self.root and not folder.is_symlink()
                and folder.resolve() == folder and folder.is_dir()):
            shutil.rmtree(folder, ignore_errors=True)

    def _register_files(self, render_id, files):
        if not re.fullmatch(r"(?:ch_[0-9a-f]{16}|ev_[0-9a-f]{24})", render_id):
            raise ValueError("Invalid render ID")
        chart = render_id.startswith("ch_")
        if not files or not files.keys() <= _FORMATS or chart and not {"svg", "recipe", "zip"} <= files.keys():
            raise ValueError("Incomplete render")
        # Hash the finished chart outside the non-reentrant registry lock.
        entries = {}
        for fmt, path in files.items():
            info = _inspect(path, self.root / render_id)
            digest = ""
            if chart and fmt in _SNAPSHOT_LIMITS:
                h = hashlib.sha256()
                with path.open("rb") as stream:
                    if info != _identity(os.fstat(stream.fileno())):
                        raise ValueError("Render changed during registration")
                    for chunk in iter(lambda: stream.read(1024 ** 2), b""):
                        h.update(chunk)
                if _inspect(path, self.root / render_id) != info:
                    raise ValueError("Render changed during registration")
                digest = h.hexdigest()
            entries[fmt] = _RegisteredFile(path, info, digest)
        expired = []
        with self._lock:
            if self._closed or render_id in self._renders or render_id in self._retired:
                raise ValueError("Unavailable render session")
            self._renders[render_id] = entries
            while len(self._renders) > self.max_renders:
                old_id, _ = self._renders.popitem(last=False)
                if old_id in self._readers:
                    self._retired.add(old_id)
                else:
                    expired.append(old_id)
        for old in expired:
            self._remove_render(old)

    @contextmanager
    def _hold(self, render_id, fmt=None):
        # Acquire all requested entries together. Never parse, stream or call a
        # second manager method while holding this lock.
        with self._lock:
            record = self._renders.get(render_id)
            if not record or fmt is not None and fmt not in record:
                raise KeyError(render_id)
            entries = {fmt: record[fmt]} if fmt else {k: v for k, v in record.items() if k in _SNAPSHOT_LIMITS}
            for item in entries.values():
                if _inspect(item.path, self.root / render_id) != item.identity:
                    raise ValueError("Render changed since registration")
            self._readers[render_id] = self._readers.get(render_id, 0) + 1
        try:
            yield entries
        finally:
            expired, session = False, None
            with self._lock:
                self._readers[render_id] -= 1
                if not self._readers[render_id]:
                    del self._readers[render_id]
                    if render_id in self._retired:
                        self._retired.remove(render_id)
                        expired = True
                if self._closed and not self._readers:
                    session, self._session = self._session, None
            if session is not None:
                session.cleanup()
            elif expired:
                self._remove_render(render_id)

    @contextmanager
    def borrow_file(self, render_id: str, fmt: str):
        """Keep the registered directory alive for the full read or native save."""
        if fmt not in _FORMATS:
            yield None
            return
        from contextlib import ExitStack
        with ExitStack() as stack:
            try:
                entries = stack.enter_context(self._hold(render_id, fmt))
            except (KeyError, ValueError, OSError, RuntimeError):
                yield None
                return
            yield entries[fmt].path

    def snapshot_chart(self, render_id: str) -> Dict[str, bytes]:
        """Read the original bytes of one registration, or return nothing on any mismatch."""
        if not re.fullmatch(r"ch_[0-9a-f]{16}", render_id):
            raise KeyError(render_id)
        try:
            with self._hold(render_id) as entries:
                return {k: _read_registered(entry, _SNAPSHOT_LIMITS[k]) for k, entry in entries.items()}
        except (OSError, RuntimeError) as exc:
            raise ValueError("Unreadable render material") from exc

    def export_evidence(self, fmt, writer):
        """Use the same download and native Save As paths as chart exports."""
        if fmt not in ("zip", "pdf", "table", "svg"):
            raise ValueError("Unknown report format.")
        return self.export_report(fmt, writer)

    def export_report(self, fmt, writer):
        """Register one trusted writer's output for both download bridges."""
        if fmt not in ("zip", "pdf", "table", "png", "svg", "html", "webm", "mp4"):
            raise ValueError("Unknown report format.")
        key = "ev_" + secrets.token_hex(12)
        folder = self.root / key
        folder.mkdir(mode=0o700)
        try:
            output = writer(folder)
            if output.is_symlink() or output.resolve().parent != folder or not output.is_file():
                raise ValueError("Invalid export.")
            self._register_files(key, {fmt:output})
        except Exception:
            shutil.rmtree(folder, ignore_errors=True)
            raise
        return {"render_id":key, "format":fmt, "name":output.name, "file":f"/api/charts/file/{key}/{fmt}"}

    def resolve_render_file(self, render_id: str, fmt: str) -> Optional[Path]:
        """Resolve a current path. Use borrow_file() for operations spanning eviction."""
        with self.borrow_file(render_id, fmt) as file:
            return file


def reproduce_from_bundle(data_tsv_path: Path, recipe: Dict[str, object], out_dir: Path, *,
                          allow_derived_roundoff: bool = False) -> Dict[str, str]:
    """Standalone helper used by exported `reproduce_chart.py` scripts."""
    if recipe.get("import_warnings"):
        raise ValueError("Incomplete source table. Re-export the chart from the complete input.")
    chart_id = str(recipe["chart_id"])
    renderer = ALL_RENDERERS[chart_id]
    # This is the normalized export, not the original upload. In particular a
    # compressed XLSX can expand past the text upload limit. Never truncate it
    # or interpret gene identifiers, empty strings or "NA" as missing values.
    if "input_sha256" in recipe:
        raw = data_tsv_path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != recipe["input_sha256"]:
            raise ValueError("input_data.tsv has changed. Restore the table from the original ZIP.")
        import io
        df = pd.read_csv(io.BytesIO(raw), sep="\t", dtype=str, keep_default_na=False, skip_blank_lines=False)
        if list(df.shape) != recipe["table_shape"]:
            raise ValueError("Input dimensions do not match recipe.json.")
        data_tsv = raw.decode("utf-8")
    else:
        table = parse_local_file(data_tsv_path, encoding="utf-8", delimiter="tab", source_kind="reproduce")
        if table.warnings:
            raise ValueError("Incomplete source table. " + " ".join(table.warnings))
        df, data_tsv = table.df, table.to_tsv(max_rows=None)
    layouts.check_recipe(recipe)
    opts = dict(recipe.get("options") or {})
    opts.update(style_options(opts))
    recipe = dict(recipe, options=opts)
    if chart_id == "volcano_plot":
        opts = dict(opts, _volcano_log10=volcano_log_method(recipe))
    dpi = int(recipe.get("dpi", 300))
    font_size = float(recipe.get("font_size", 10.0))
    with MPL_RENDER_LOCK:
        with publication_rc(font_size=font_size, theme=opts["theme"], options=opts):
            fig, stats = renderer(df, dict(recipe.get("mapping") or {}), opts)
            try:
                plot_tsv = stats.get("_table")
                checked = replay_recipe(data_tsv_path.parent, chart_id, recipe, plot_tsv, allow_derived_roundoff)
                files = save_figure_bundle(fig, out_dir, chart_id, dpi, checked, data_tsv, plot_tsv)
            except Exception:
                plt.close(fig)
                raise
    return {k: str(v) for k, v in files.items()}
