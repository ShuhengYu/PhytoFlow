"""Small, escaped public input notes for offline local job reports."""

from __future__ import annotations

import hashlib
import json
from html import escape
from pathlib import Path

from phytoflow.plant_studies import CITATIONS


def link_hashes(directory: Path) -> dict[str, str]:
    """The exported public RNA tables are small and version-specific."""
    return {
        name: hashlib.sha256((directory / name).read_bytes()).hexdigest()
        for name in ("cpm_matrix.tsv", "deg_results.tsv", "sample_groups.json")
    }


def verified_leaf_link(
    job_id: str, matrix: Path | None, deg: Path | None, groups
) -> dict:
    """Keep the study label only for intact outputs from the selected public RNA job."""
    if (
        not job_id
        or matrix is None
        or matrix.name != "cpm_matrix.tsv"
        or deg is None
        or deg.name != "deg_results.tsv"
    ):
        return {}
    folder = matrix.parent
    try:
        data = json.loads((folder / "reproducibility_bundle.json").read_text("utf-8"))
        if (
            not isinstance(data, dict)
            or data.get("job_id") != job_id
            or not study_note(data, "leaves")
        ):
            return {}
        params = data["parameters"]
        if params.get("linked_table_sha256") != link_hashes(folder):
            return {}
        if json.loads((folder / "sample_groups.json").read_text("utf-8")) != groups:
            return {}
        if deg.parent != folder:
            # A replot keeps the original expression matrix, with a verified
            # copy of the same test rows beside its current view thresholds.
            if deg.parent.parent != folder / "replots" or deg.parent.is_symlink():
                return {}
            copy = json.loads(
                (deg.parent / "reproducibility_bundle.json").read_text("utf-8")
            )
            if (
                not isinstance(copy, dict)
                or copy.get("replot_of") != job_id
                or copy.get("job_id") != job_id
                or not study_note(copy, "leaves")
                or copy["parameters"].get("linked_table_sha256")
                != params["linked_table_sha256"]
                or copy.get("tool_versions") != data.get("tool_versions")
            ):
                return {}
            for name in ("deg_results.tsv", "sample_groups.json"):
                if (
                    hashlib.sha256((deg.parent / name).read_bytes()).hexdigest()
                    != params["linked_table_sha256"][name]
                ):
                    return {}
    except (ValueError, OSError):
        return {}
    return {
        "linked_public_study": {
            "input_type": "public",
            "public_study": params["public_study"],
            "linked_table_sha256": params["linked_table_sha256"],
            "de_engine": (data.get("tool_versions") or {}).get("de_engine_executed"),
        }
    }


def study_note(bundle, case: str) -> str:
    """Only display the known local study text. Never render external paths as links."""
    if not isinstance(bundle, dict):
        return ""
    params = bundle.get("parameters")
    if not isinstance(params, dict) or params.get("input_type") != "public":
        return ""
    meta = params.get("public_study")
    record = CITATIONS[case]
    if not isinstance(meta, dict) or meta.get("name") != record.name:
        return ""
    extra = {
        "tcp": "GCF_000001735.4 · PF03634.21 · HMMER and MAFFT outputs imported",
        "leaves": "Control = WT 25 d · Treatment = WT 45 d · CPM · 3 + 3",
    }[case]
    refs = "".join(f"<p><code>{escape(url)}</code></p>" for url in record.links)
    return (
        '<section class="card study-note"><h2>公开数据 / Public inputs　'
        + escape(record.name)
        + "</h2><strong>"
        + escape(extra)
        + "</strong><p>"
        + escape(record.zh)
        + "</p><p>"
        + escape(record.en)
        + "</p>"
        + "<details><summary>数据来源 / Source URLs</summary>"
        + refs
        + "</details></section>"
    )


STUDY_STYLE = """
.study-note { font-size:14px; overflow-wrap:anywhere }
.study-note p { margin:5px 0 }
.study-note summary { cursor:pointer; color:#075d50 }
.hero { overflow-wrap:anywhere }
.card { min-width:0; overflow-x:auto }
@media(max-width:660px){
  .hero { padding:22px 16px }
  .hero h1 { font-size:20px }
  .wrap { padding:0 12px 24px }
  .card { padding:16px 12px }
  .grid2 { grid-template-columns:minmax(0,1fr) }
}
"""
