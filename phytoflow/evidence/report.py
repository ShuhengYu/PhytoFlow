"""Portable evidence report: static vector figures, tables and a data-only project."""

from __future__ import annotations

import base64
import csv
import html
import io
import json
import re
from dataclasses import replace
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

import matplotlib
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.font_manager import fontManager
from matplotlib.patches import Rectangle

from phytoflow import __version__
from phytoflow.charts.style import publication_rc
from phytoflow.core.archive_data import DataArchive, digest, json_object
from phytoflow.core.mpl_lock import MPL_RENDER_LOCK
from phytoflow.evidence.analysis import Inputs, Settings, Study
from phytoflow.evidence.inputs import MAX_FILE, parse_source, safe_name
from phytoflow.evidence.view import View

PROJECT = "phytoflow.evidence/1"
MIB = 1024 * 1024
MAX_PROJECT = 96 * MIB
MAX_INPUT = 64 * MIB
TEAL, INK, MUTED, BG = "#087b72", "#18384d", "#546d7b", "#e6edef"


def _labels(settings):
    return [f"{'ABC'[i]}   {n}" for i, n in enumerate(settings.labels)]


def figure(study, folder):
    """The two independent denominators are reported separately, even for a one-fit view."""
    s = study.summary
    opts = study.settings
    rows = s["patterns"]
    groups = [g for g in s["breakdown"] if g["total"] or g["group"] in ("called", "other")]
    heat = bool(study.profile)
    full = s["union"]
    common = s["common_union"]
    multiple = study.n > 1
    top = (106 + len(rows) * 26) if multiple else 110
    label_top = top + 98 + 23 * len(groups)
    height = label_top + 29 + 14 * study.n
    with MPL_RENDER_LOCK, publication_rc(9), matplotlib.rc_context({"text.parse_math": False}):
        installed = {font.name for font in fontManager.ttflist}
        fonts = [
            font
            for font in (
                "DejaVu Sans",
                "Microsoft YaHei",
                "PingFang SC",
                "Heiti TC",
                "Noto Sans CJK SC",
                "Noto Sans CJK JP",
                "SimHei",
                "WenQuanYi Zen Hei",
            )
            if font in installed
        ] or ["sans-serif"]
        fig = Figure(figsize=(8.6, height / 72), dpi=112, facecolor="white")
        ax = fig.subplots()
        fig.subplots_adjust(0, 0, 1, 1)
        ax.set(xlim=(0, 620), ylim=(height, 0))
        ax.axis("off")

        def text(x, y, value, size=9, colour=INK, weight="normal", align="left"):
            ax.text(x, y, value, color=colour, fontsize=size, fontweight=weight, va="center", ha=align)

        def bar(x, y, w, value, total, color):
            ax.add_patch(Rectangle((x, y - 4), w, 8, fc=BG, lw=0))
            if total and value:
                ax.add_patch(Rectangle((x, y - 4), w * value / total, 8, fc=color, lw=0))

        text(
            18,
            19,
            "A   Exact combinations of differential calls" if multiple else "A   Differential calls",
            13,
            INK,
            "bold",
        )
        if "demo" in s["warnings"]:
            text(598, 19, "SIMULATED", 9, "#984718", "bold", "right")
        text(
            18,
            40,
            f"Adjusted P < {opts.alpha:g}   /   |log2 FC| ≥ {opts.lfc:g}   /   nonzero effect",
            9,
            MUTED,
        )
        if multiple:
            for j in range(study.n):
                text(32 + j * 31, 66, "ABC"[j], 9, INK, "bold", "center")
            text(135, 66, f"All calls   ·   {full:,} in union", 9, TEAL, "bold")
            text(369, 66, f"Tested in every fit   ·   {common:,} in union", 9, "#465e9c", "bold")
            for k, entry in enumerate(rows):
                y = 91 + k * 26
                dots = [32 + j * 31 for j, val in enumerate(entry["pattern"]) if val == "1"]
                ax.plot([min(dots), max(dots)], [y, y], lw=1.5, color=INK, zorder=1)
                for j, val in enumerate(entry["pattern"]):
                    ax.scatter(
                        32 + j * 31,
                        y,
                        s=40,
                        fc=INK if val == "1" else "#d9e3e6",
                        ec="white",
                        lw=0.6,
                        zorder=3,
                    )
                for x, val, total, c in [
                    (135, entry["count"], full, TEAL),
                    (369, entry["common"], common, "#465e9c"),
                ]:
                    bar(x, y, 132, val, total, c)
                    text(x + 141, y, f"{val:,}", 9, c, "bold")
                    text(x + 226, y, f"{val / total:.1%}" if total else "–", 8, MUTED, "normal", "right")
            text(
                18,
                top - 5,
                f"Filled dots mark calls. In the full set, pale dots include untested and absent genes. Opposing calls: {s['opposing']:,}.",
                8,
                MUTED,
            )
        else:
            f = s["fits"][0]
            text(
                18,
                68,
                f"Tested   {f['tested']:,}       Higher   {f['up']:,}       Lower   {f['down']:,}       Untested   {f['untested']:,}",
                10,
                TEAL,
                "bold",
            )
            text(18, 90, "Only analysis A was provided. No method comparison was made.", 8, MUTED)
        text(
            18,
            top + 22,
            "B   Heatmap selection and test status" if heat else "B   Test status in analysis A",
            13,
            INK,
            "bold",
        )
        context = "Family list" if study.inputs.family else "Genes in analysis A"
        subtitle = f"{context}   ·   n = {s['pool']:,}"
        if heat:
            unit = "log2(x + 1)" if opts.log else "raw values"
            subtitle += f"   /   {s['retained']:,} of {s['primary_hits']:,} calls shown   /   ranked by variance of {unit}"
        text(18, top + 43, subtitle, 9, MUTED)
        names = {
            "called": "Met both cutoffs",
            "other": "Other tested",
            "independent_filtered": "Independently filtered",
            "all_zero": "All counts zero",
            "untested": "Other untested",
            "absent": "Absent from analysis A",
        }
        text(18, top + 66, "Status in A", 9, INK, "bold")
        if heat:
            text(414, top + 66, "Shown", 9, TEAL, "bold", "right")
            text(507, top + 66, "Omitted", 9, INK, "bold", "right")
        text(598, top + 66, "Total", 9, INK, "bold", "right")
        for j, entry in enumerate(groups):
            y = top + 89 + 23 * j
            text(18, y, names[entry["group"]])
            if heat:
                bar(170, y, 182, entry["displayed"], entry["total"], TEAL)
                text(414, y, f"{entry['displayed']:,}", 9, TEAL, "bold", "right")
                text(507, y, f"{entry['remaining']:,}", 9, INK, "normal", "right")
            else:
                bar(170, y, 325, entry["total"], s["pool"], TEAL)
            text(598, y, f"{entry['total']:,}", 9, INK, "bold", "right")
        ax.plot([18, 598], [label_top - 10] * 2, lw=0.65, color="#c8d9dd")
        for i, fit in enumerate(s["fits"]):
            y = label_top + 3 + 14 * i
            text(18, y, fit["tag"], 9, TEAL, "bold")
            ax.text(36, y, fit["label"], color=INK, fontsize=8.5, va="center", fontfamily=fonts)
            text(598, y, f"{fit['called']:,} calls   /   {fit['tested']:,} tested", 8, INK, "normal", "right")
        endnote = f"{s['common_tested']:,} genes tested in every fit. " if multiple else ""
        text(18, height - 13, endnote + "Existing results only. No model was refitted.", 8, MUTED)
        text(600, height - 13, "PhytoFlow " + __version__, 8, MUTED, "bold", "right")
        for ext in ("svg", "png", "pdf"):
            fig.savefig(folder / f"Membership.{ext}", dpi=320)
        fig.clear()


def _safe_cell(x):
    if isinstance(x, str) and x.lstrip().startswith(("=", "+", "-", "@")):
        return "'" + x
    return x


def table_bytes(table: pd.DataFrame) -> bytes:
    """Use a separate spreadsheet-safe display export. Project inputs keep original identifiers."""
    out = io.StringIO(newline="")
    writer = csv.writer(out, delimiter="\t", lineterminator="\r\n")
    writer.writerow([_safe_cell(k) for k in table.columns])
    cols = [i for i, c in enumerate(table.columns) if not pd.api.types.is_numeric_dtype(table[c])]
    for row in table.astype(object).where(table.notna(), "").itertuples(index=False, name=None):
        line = list(row)
        for i in cols:
            line[i] = _safe_cell(line[i])
        writer.writerow(line)
    return out.getvalue().encode("utf-8-sig")


def _json(data):
    return (json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8")


def _report_html(study, svg, view):
    s = study.summary
    labels = "".join(f"<li>{html.escape(label)}</li>" for label in _labels(study.settings))
    fits = "".join(
        f"<tr><th>{f['tag']}</th>"
        + "".join(f"<td>{f[k]:,}</td>" for k in ("rows", "tested", "up", "down", "untested"))
        + "</tr>"
        for f in s["fits"]
    )
    flag = "模拟数据 · Simulated example" if "demo" in s["warnings"] else "已拟合结果 · Existing fits"
    scope = "家族名单 / Family list" if study.inputs.family else "分析 A / Analysis A"
    marked = ""
    if view.notes:
        marked = (
            f"<h2>人工标记 · Candidate notes ({len(view.notes)})</h2>"
            "<p>这些标记不改变统计结果。Manual annotations do not affect the analysis. "
            '<a href="candidates.tsv">candidates.tsv</a></p>'
            "<div><table><tr><th>Gene ID</th><th>Note</th></tr>"
            + "".join(
                f"<tr><td>{html.escape(key)}</td><td>{html.escape(text)}</td></tr>"
                for key, text in sorted(view.notes.items())
            )
            + "</table></div>"
        )
    heat = (
        (
            f"<p>{s['profile']['available']:,} profiles available · {s['profile']['missing']:,} missing · "
            f"{s['profile']['selected']:,} selected · {s['omitted']:,} calls omitted · {s['extra']:,} other tested profiles shown.</p>"
        )
        if s["profile"]
        else ""
    )
    return f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src data:; style-src 'unsafe-inline'">
<title>PhytoFlow · Gene evidence</title><style>
body{{margin:24px auto;padding:0 16px;max-width:930px;font:15px/1.55 system-ui,sans-serif;color:#18384d;overflow-wrap:anywhere}}
h1,h2,strong{{color:#10685c}}img,table{{width:100%}}td,th{{padding:.5em;text-align:right;border-bottom:1px solid #cedce0}}
div{{overflow-x:auto}}h2{{margin:1.5em 0 .4em;font-size:1.25em}}ul{{display:flex;flex-wrap:wrap;gap:1em;list-style:none;padding:0}}
@media print{{img,table{{break-inside:avoid}}body{{font-size:11pt}}}}</style>
<strong>PhytoFlow {__version__}　/　{flag}</strong><h1>基因证据 · Gene evidence</h1>
<ul>{labels}</ul><img src="data:image/svg+xml;base64,{base64.b64encode(svg).decode("ascii")}" alt="Membership, eligibility and display selection">
<h2>检验与阈值 · Test status</h2><div><table><tr><th>Fit</th><th>Rows</th><th>Tested</th><th>Higher</th><th>Lower</th><th>Untested</th></tr>{fits}</table></div>
<p>所有拟合均有有效检验的基因共 {s["common_tested"]:,} 个。不同拟合中有 {s["opposing"]:,} 个基因达到阈值且方向相反。请核对比较方向与参考版本。</p>
<p>{s["common_tested"]:,} genes tested in every fit. {s["opposing"]:,} have qualifying effects of opposite signs. Check the contrast direction and reference in each input.</p>
<h2>图 B 的范围 · {scope}</h2><p>{s["matched"]:,} / {s["pool"]:,} IDs present in analysis A.</p>{heat}
<p>名单不限制图 A 的比较。热图按有变化行的样本方差降序选择，同方差时按基因 ID 排序。未检验与未提供的 ID 单独保留。此报告仅核对已有结果。</p>
<p>The membership table covers all fits. Variable profiles are ranked by sample variance with lexical ID order for ties. Untested and absent genes are distinct. No model was fitted here.</p>
<p>{("Expression unit · " + study.inputs.matrix.metadata["unit"]) if study.inputs.matrix else ""}</p>
<p>{"Both chart exports are locked to the displayed intersection." if study.settings.lock_rows else "Network calls and heatmap rows are selected independently."}</p>
{marked}<p>数据与参数 · <a href="evidence.tsv">evidence.tsv</a>　<a href="summary.json">summary.json</a>　<a href="Membership.pdf">PDF</a></p></html>"""


def export_project(study: Study, folder: Path, view: View | None = None) -> Path:
    from phytoflow.plant_studies import CITATIONS, EVIDENCE_TSV
    view = view or View()
    study.indices(**view.parameters(study))
    files, sources = {}, {}
    total = 0
    for key, src in study.inputs.sources().items():
        text = src.frame.to_csv(sep="\t", lineterminator="\n", na_rep="")
        buf = text.encode("utf-8")
        total += len(buf)
        if len(buf) > MAX_FILE or total > MAX_INPUT:
            raise ValueError("导出输入过大，请缩小范围 / Reduce data before saving a portable project.")
        path = f"inputs/{key}.tsv"
        files[path] = buf
        if key == "matrix" and EVIDENCE_TSV.get(key) == digest(buf) and src.metadata["unit"] == "TPM":
            raise ValueError("The reference matrix is CPM / 公共表达量矩阵单位是 CPM")
        sources[key] = {
            "name": src.name,
            "sha256": digest(buf),
            "original": src.metadata.get("original", src.sha256),
            "contrast": src.metadata.get("contrast", ""),
            "demo": bool(src.metadata.get("demo")),
            "method": src.metadata.get("method", ""),
            **({"unit": src.metadata["unit"]} if key == "matrix" else {}),
            "encoding": src.metadata.get("original_encoding", src.metadata.get("encoding")),
        }
    files["project.json"] = _json(
        {
            "format": PROJECT,
            "version": __version__,
            "settings": study.settings.model_dump(),
            "sources": sources,
            **({"study": CITATIONS["evidence"]._asdict()}
               if {k: d["sha256"] for k, d in sources.items()} == EVIDENCE_TSV else {}),
        }
    )
    files["summary.json"] = _json(study.summary)
    if study.profile:
        files["row_selection.json"] = _json({
            "lock_rows": study.settings.lock_rows,
            "network_intersection": study.summary["shared"],
            "selection": study.profile,
            "heatmap_ids": study.ids[study.ranked[:study.settings.top]].tolist(),
            "rule": ("Both chart exports use the same shared, varying profiles in variance order."
                     if study.settings.lock_rows else
                     "Network membership follows each fit. Heatmap uses variable profiles ranked by variance."),
        })
    files["workspace.json"] = _json(view.model_dump())
    if view.notes:
        files["candidates.tsv"] = table_bytes(view.table(study, marked=True))
    files["evidence.tsv"] = table_bytes(study.table.reset_index())
    files["combinations.tsv"] = table_bytes(pd.DataFrame(study.summary["patterns"]))
    if study.profile and study.profile["selected"]:
        x = study.heat_values()
        files["heat_input.tsv"] = table_bytes(x.reset_index())
        z = x.sub(x.mean(axis=1), axis=0).div(x.std(axis=1, ddof=0), axis=0)
        files["heat_row_z.tsv"] = table_bytes(z.reset_index())
    figure(study, folder)
    for fmt in ("svg", "pdf", "png"):
        key = "Membership." + fmt
        files[key] = (folder / key).read_bytes()
    files["report.html"] = _report_html(study, files["Membership.svg"], view).encode("utf-8")
    files["README.txt"] = (
        """PhytoFlow | 基因证据 / Gene evidence
完整解压后打开 report.html。要继续编辑，在基因证据页打开整个原始 ZIP。
保留 inputs 中所有纳入的原始 ID 和数值，workspace.json 还包含检索词、筛选和手工备注。
不要公开未经授权的材料。请在分享前检查备注、ID 和样本信息。
Open report.html after extracting the entire ZIP. To edit, open the original ZIP
in Gene evidence. The app checks the manifest, project.json, workspace.json
and the input tables. It ignores precomputed results when reopening. It
recomputes the results with the installed version. No analyses are refitted.
The saved workspace includes the search term, filters, page and candidate notes.
Check permissions before sharing. Manual marks in candidates.tsv, if present,
do not change model results, overlap counts, heatmap ranks or the PDF.
The original file hashes refer to the imported bytes. The inputs/ hashes refer
to the normalized columns saved in this project. These tables retain literal IDs.
Use a text editor for inputs/. Treat IDs and patterns as text in spreadsheets.
In the exported result tables only, formula-like text receives a leading apostrophe.
A, B and C follow the fit labels in summary.json. Bits in pattern use this order.
1 means a qualifying call and 0 means any other state. Inspect *_state to tell
an absent ID from an untested or a tested record. A call requires adjusted P
strictly below alpha and nonzero absolute log2FC at or above the cutoff.
Heat input values use log2(x+1) only if log is true. Ranks use sample variance.
Row z scores use population standard deviation. The family list limits only
the display pool. Genes absent in A can still have an expression profile.
No per-gene correction or re-estimation is performed by this comparison.
"""
    ).encode()
    files["SHA256SUMS.txt"] = "".join(digest(v) + "  " + k + "\n" for k, v in files.items()).encode()
    output = folder / "PhytoFlow_Evidence.zip"
    with ZipFile(output, "w", compression=ZIP_DEFLATED, compresslevel=4) as z:
        for name, buf in files.items():
            z.writestr(name, buf)
    if output.stat().st_size > MAX_PROJECT:
        raise ValueError("项目超过回开限制，请缩小输入 / Project too large to reopen. Reduce inputs first.")
    return output


def restore_project(raw: bytes):
    from phytoflow.plant_studies import EVIDENCE_TSV, evidence_source
    if len(raw) > MAX_PROJECT:
        raise ValueError("项目超过 96 MiB / Project exceeds 96 MiB.")
    with DataArchive(raw, max_entries=32, max_bytes=384 * MIB) as arc:
        manifest = arc.read("SHA256SUMS.txt", 8192).decode("utf-8")
        sums = {}
        for line in manifest.splitlines():
            checksum, sep, name = line.partition("  ")
            if not sep or name in sums or len(checksum) != 64:
                raise ValueError("无效的摘要清单 / Invalid checksum manifest.")
            sums[name] = checksum
        if not {"project.json", "workspace.json"} <= sums.keys():
            raise ValueError("项目缺少校验值 / Missing project checksum.")
        record = json_object(arc.read("project.json", 64 * 1024, sums["project.json"]))
        if record.get("format") != PROJECT or not isinstance(record.get("sources"), dict):
            raise ValueError("请选择基因证据项目 / Expected a Gene evidence ZIP.")
        config = Settings.model_validate(record.get("settings"))
        view = View.model_validate(json_object(arc.read("workspace.json", 2 * MIB, sums["workspace.json"])))
        keys = [f"fit_{i + 1}" for i in range(len(config.labels))]
        entries = record["sources"]
        if not set(keys) <= set(entries) <= set(keys) | {"family", "matrix"}:
            raise ValueError("项目输入与拟合数不一致 / Missing or unexpected input table.")
        sources = {}
        total = 0
        for key, desc in entries.items():
            path = f"inputs/{key}.tsv"
            if (
                not isinstance(desc, dict)
                or not isinstance(desc.get("name"), str)
                or not isinstance(desc.get("contrast", ""), str)
                or len(desc.get("contrast", "")) > 512
                or not isinstance(desc.get("method", ""), str)
                or len(desc.get("method", "")) > 128
                or desc.get("encoding") not in ("UTF-8", "GB18030", "UTF-16", "XLSX", None)
                or not isinstance(desc.get("original"), str)
                or not re.fullmatch(r"[0-9a-f]{64}", desc["original"])
                or not isinstance(desc.get("demo"), bool)
                or path not in sums
                or sums[path] != desc.get("sha256")
            ):
                raise ValueError("无效的项目来源记录 / Invalid input manifest.")
            buf = arc.read(path, MAX_FILE, desc["sha256"])
            total += len(buf)
            if total > MAX_INPUT:
                raise ValueError("项目输入超过 64 MiB / Project inputs exceed 64 MiB.")
            meta = {
                "original": desc["original"],
                "contrast": desc.get("contrast", ""),
                "demo": desc["demo"],
                "project": True,
                "method": desc.get("method", ""),
                "original_encoding": desc.get("encoding"),
                **({"source": evidence_source(key)} if EVIDENCE_TSV.get(key) == desc["sha256"] and not desc["demo"] else {}),
            }
            if key == "matrix":
                known_cpm = EVIDENCE_TSV.get(key) == desc["sha256"] and not desc["demo"]
                meta["unit"] = desc.get("unit", "CPM" if known_cpm else "unspecified")
                if known_cpm and meta["unit"] == "TPM":
                    raise ValueError("Reference expression unit mismatch / 公共矩阵单位不符")
            # Project inputs are canonical TSV even if the original upload was XLSX.
            src = parse_source(
                "fit" if key.startswith("fit") else key, key + ".tsv", buf, meta, encoding="utf-8-sig"
            )
            sources[key] = replace(src, name=safe_name(desc["name"]))
        inputs = Inputs(tuple(sources[k] for k in keys), sources.get("family"), sources.get("matrix"))
    return inputs, config, view
