"""Candidate sensitivity on a fixed co-expression fit.

Read only the active run. Export a script-free HTML page with discretized
counts. Gene identifiers, observations and score lists stay out of the page.
"""
from __future__ import annotations

from bisect import bisect_right
import csv
from html import escape
import io
import math
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from phytoflow import __version__
from . import fit_explore
from .tables import check


class Choice(BaseModel):
    model_config = ConfigDict(strict=True, extra="forbid")
    module: str = Field(min_length=1, max_length=160)
    trait: str = Field(min_length=1, max_length=160)
    lang: Literal["zh", "en"]
    cutoff: float = Field(ge=0, le=1, allow_inf_nan=False)
    module_hits: int = Field(ge=0, le=3500)
    total_hits: int = Field(ge=0, le=3500)


def _label(x):
    return f"{x:.2f}" if round(x, 2) == x else str(x)


def summarize(primary, module, reference, selected):
    """Both inequalities are strict. Use archived precision, even at the boundary."""
    subset, assigned = [], []
    grey = discordant = 0
    for row in csv.DictReader(io.StringIO(primary), delimiter="\t", quoting=csv.QUOTE_NONE):
        if row["module"] == "grey":
            grey += 1
            continue
        gs, mm = abs(float(row["GS"])), abs(float(row["MM"]))
        check(max(gs, mm) <= 1 and math.isfinite(gs + mm), "Invalid GS or MM")
        score = min(gs, mm)
        if (score > reference) != bool(int(row["candidate"])):
            discordant += 1
        assigned.append(score)
        if row["module"] == module:
            subset.append(score)
    check(bool(subset), "Unknown module / 未找到这个模块")
    subset.sort()
    assigned.sort()

    def point(x):
        return (x, len(subset)-bisect_right(subset, x), len(assigned)-bisect_right(assigned, x))

    return dict(sizes=(len(subset), len(assigned)), grey=grey, discordant=discordant,
                curve=[point(i/100) for i in range(101)],
                options=[point(x) for x in sorted({0.7, 0.8, 0.9, 0.95, reference, selected})],
                active=point(selected), reference=point(reference))


def export(archive, fit, choice):
    meta = fit["meta"]
    settings = meta["settings"]
    check(choice.module in fit["scores"]["modules"] and choice.trait in meta["traits"],
          "Select a fitted module and trait / 请从当前拟合中选择模块和性状")
    # Never accept correlations, tables or HTML from the caller.
    primary = fit["primary"]
    if choice.trait != settings["target"]:
        primary = fit_explore.review(archive, fit, choice.trait)["primary"]
    report = summarize(primary, choice.module, settings["hub"], choice.cutoff)
    check(report["active"][1:] == (choice.module_hits, choice.total_hits),
          "Preview differs from the active fit / 试算与当前结果不符，请重新打开拟合结果")
    return _html(choice, report, meta, fit["summary"]).encode("utf-8")


def _plot(report, label):
    # Draw connected samples at intervals of 0.01. Selected points are
    # recomputed exactly and may lie between these samples.
    x = lambda t: 52 + 520*t
    y = lambda fraction: 205 - 170*fraction
    data = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 600 252" role="img" aria-label="{label}">']
    for i in range(5):
        h = y(i / 4)
        data.append(f'<path d="M52 {h}H572" stroke="#dce6e1"/>'
                    f'<text x="44" y="{h + 5}" text-anchor="end">{25*i}%</text>')
    for i in range(6):
        data.append(f'<text x="{x(i / 5)}" y="229" text-anchor="middle">{i/5:.1f}</text>')
    for i, color in [(2, "#b35325"), (1, "#087461")]:
        d = "L".join(f"{x(p[0]):.2f} {y(p[i]/report['sizes'][i-1]):.2f}" for p in report["curve"])
        data.append(f'<path d="M{d}" stroke="{color}" stroke-width="3.4" fill="none"'
                    + (' stroke-dasharray="7 5"' if i == 2 else '') + '/>')
    for i, (t, m, n) in enumerate(report["options"]):
        xm, ym, ya = x(t), y(m/report["sizes"][0]), y(n/report["sizes"][1])
        data.append(f'<g class="pick v{i}"><path d="M{xm:.2f} 29V208" stroke="#213e37" stroke-width="1.5"/>'
                    f'<rect x="{xm-6:.2f}" y="{ya-6:.2f}" width="12" height="12" fill="#b35325" stroke="white"/>'
                    f'<circle cx="{xm:.2f}" cy="{ym:.2f}" r="4.8" fill="#087461" stroke="white"/></g>')
    data.append('</svg>')
    return "".join(data)


_STYLE = """
*{box-sizing:border-box}
:root{color-scheme:light;--pine:#103e36;--teal:#087461;--orange:#a4461e;--line:#d8e4de}
body{background:#f3f7f4;color:#153c34;margin:0;font:16px/1.6 -apple-system,BlinkMacSystemFont,"Segoe UI","Microsoft YaHei",sans-serif;font-variant-numeric:tabular-nums}
main{max-width:930px;padding:32px 28px;margin:auto}
header,footer,.pair{display:flex;justify-content:space-between;align-items:baseline;flex-wrap:wrap;gap:6px 18px}
header{border-bottom:2px solid var(--pine);padding-bottom:12px;font-size:14px}
header strong{font-size:21px;letter-spacing:-.8px}
header span{font-size:12px;color:var(--teal);letter-spacing:.8px;font-weight:700}
h1{margin:24px 0 4px;font-size:clamp(25px,4vw,37px);line-height:1.25;letter-spacing:-.03em}
p{margin:6px 0;overflow-wrap:anywhere}
.context,footer,.note{color:#506860;font-size:14px}
.context b{color:var(--pine)}
.warn{border-left:3px solid #d18331;background:#fff5e4;color:#7d3c13;padding:9px 14px;margin:14px 0;font-size:14px}
fieldset{min-width:0;border:0;background:white;border-radius:18px;margin:22px 0 16px;padding:24px;box-shadow:0 3px 14px #1a42360c}
.prompt{font-weight:650;font-size:15px}
.helper{display:block;font-size:14px;color:#47625a;margin-bottom:12px}
fieldset>input{width:1px;height:1px;position:absolute;clip-path:inset(50%);overflow:hidden}
label{display:inline-block;padding:7px 18px;border:1px solid #99b7a9;border-radius:24px;margin:0 7px 8px 0;cursor:pointer;font-weight:600;overflow-wrap:anywhere;max-width:100%}
label:hover{border-color:var(--pine);background:#edf8ef}
input:checked+label{background:var(--pine);color:white;border-color:var(--pine)}
input:focus-visible+label{outline:3px solid #3273bc;outline-offset:2px}
.pick{display:none}
.grid{display:grid;grid-template-columns:minmax(0,2.45fr) minmax(178px,1fr);gap:22px;margin:12px 0 6px;align-items:center}
.figure,.result{min-width:0}
.result{display:grid;gap:12px}
.result article{background:#eff8f4;border-radius:12px;padding:14px 16px;min-width:0}
.result article+article{background:#fcf4ec}
.metric{font-size:14px;font-weight:600;overflow-wrap:anywhere;color:var(--teal)}
article+article .metric{color:var(--orange)}
strong.num{font-size:clamp(24px,3.4vw,34px);line-height:1.27;letter-spacing:-.04em;color:var(--pine)}
.metric::before{content:"●";margin-right:7px}
article+article .metric::before{content:"■"}
.ratio{font-size:14px;color:#536b62;margin-left:5px}
.change{font-size:13px;overflow-wrap:anywhere}
svg{display:block;width:100%;font:14px "Segoe UI",sans-serif;fill:#3a5851}
.axis{text-align:center;color:#3a5851;font-size:14px}
.note{margin-top:12px}
details{border-top:1px solid var(--line);padding:12px 0 0;margin-top:16px}
summary{font-size:15px;font-weight:650;cursor:pointer}
table{border-collapse:collapse;width:100%;font-size:14px;margin-top:8px;table-layout:fixed}
td,th{padding:6px 8px;border-bottom:1px solid var(--line);text-align:right;overflow-wrap:anywhere}
td:first-child,th:first-child{text-align:left}
footer{border-top:1px solid #c9dbd4;padding-top:12px;margin-top:20px}
@media(max-width:700px){main{padding:16px}fieldset{padding:16px}.grid{grid-template-columns:1fr;gap:14px}.result{grid-template-columns:repeat(2,minmax(0,1fr));gap:8px}.result article{padding:10px}.metric,.note,td,th{font-size:13px}label{padding:6px 13px}svg{font-size:16px}.ratio{display:block;margin:0}.change{font-size:12px}}
@media print{body{background:white}main{padding:0}fieldset{border:1px solid var(--line);box-shadow:none;break-inside:avoid}.grid{grid-template-columns:minmax(0,2fr) minmax(168px,1fr)}label,input,.helper{display:none}.result{grid-template-columns:1fr}.pick{print-color-adjust:exact}}
"""


def _html(choice, data, meta, summary):
    def tr(zh, en):
        return zh if choice.lang == "zh" else en

    # Only generated numbers are used in selectors and element IDs.
    name, trait = escape(choice.module), escape(choice.trait)
    title = tr("候选基因的数量有多依赖门槛？", "How sensitive is the candidate count to the cutoff?")
    base = data["reference"]
    mod = tr("所选模块", "Selected module")
    total = tr("全部已分配基因", "All assigned genes")
    names = [mod, total]
    labels, css, rows = [], [], []
    metrics = [[], []]
    chosen = []
    for i, (t, m, n) in enumerate(data["options"]):
        tag = _label(t)
        checked = ' checked' if t == choice.cutoff else ''
        labels.append(f'<input type="radio" name="cut" id="t{i}"{checked}><label for="t{i}">{tag}</label>')
        css.append(f'#t{i}:checked~.grid .v{i}'+'{display:block}')
        css.append(f'#t{i}:checked~.table .r{i}'+'{background:#e3f4e9;font-weight:700}')
        chosen.append(f'<span class="pick v{i}">t = {tag}</span>')
        rows.append(f'<tr class="r{i}"><td>{tag}</td><td>{m:,}</td><td>{n:,}</td></tr>')
        for k, hits in enumerate([m, n]):
            size = data["sizes"][k]
            delta = hits - base[k+1]
            diff = f"{delta:+,}" if delta else "0"
            metrics[k].append(
                f'<div class="pick v{i}"><strong class="num">{hits:,}</strong>'
                f'<span class="ratio">/ {size:,}</span><div class="change">{100*hits/size:.1f}% · Δ {diff}</div></div>')
    cards = ''.join(f'<article><div class="metric">{heading}</div>{"".join(values)}</article>'
                    for heading, values in zip(names, metrics))
    flags = []
    if meta['synthetic']:
        flags.append(tr("合成示例，仅供练习。", "Synthetic example for practice."))
    if summary['rule'] == 'exploratory_fallback':
        flags.append(tr("软阈值未达预设拟合条件，采用探索性回退。",
                        "No soft power met the fit criteria. An exploratory fallback was used."))
    if choice.trait != meta["settings"]["target"]:
        flags.append(tr("已按所选性状重新计算 GS，模块与网络固定。", "GS was recalculated for this trait on the fixed network."))
    if data["discordant"]:
        flags.append(tr("在原门槛处，按表中精度重算与原有标记不一致的基因数",
                        "Genes whose flags differ when recalculated at the original cutoff using table precision")
                     + f' {data["discordant"]:,}')
    warning = f'<p class="warn">{" ".join(flags)}</p>' if flags else ""
    y_label = tr("通过比例", "Fraction passing")
    base_text = tr("Δ 表示相对原门槛的数量变化。", "Δ is the count change from the original cutoff.")
    boundary = tr("任一绝对值等于门槛时不计入。全部已分配基因包含所选模块，排除未分配的灰色基因。",
                  "Ties are excluded. The assigned set includes the selected module and excludes unassigned grey genes.")
    grid = tr("折线每 0.01 取一个值，标记及计数按所选门槛计算。", "Lines sample 0.01 steps. Markers and counts use the selected cutoff.")
    return f"""<!doctype html><html lang="{choice.lang}"><head><meta charset="utf-8">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>PhytoFlow · {title}</title><style>{_STYLE}{"".join(css)}</style></head>
<body><main><header><strong>PhytoFlow</strong><span>WGCNA &nbsp; / &nbsp; {tr("阈值试算", "CUTOFF EXPLORER")}</span></header>
<h1>{title}</h1>
<p class="context">{tr("模块", "Module")} <b>{name}</b> &nbsp;·&nbsp; {tr("性状", "Trait")} <b>{trait}</b>
 &nbsp;·&nbsp; n = {int(summary["samples"])} &nbsp;·&nbsp; β = {float(summary["power"]):g}
 &nbsp;·&nbsp; <span style="display:inline-block">{tr("原门槛", "Original cutoff")} <b>{_label(base[0])}</b></span></p>
{warning}
<fieldset aria-labelledby="label"><div class="prompt" id="label">{tr("同时要求", "Require both")} |GS| &gt; t &nbsp; {tr("和", "and")} &nbsp; |MM| &gt; t</div>
<span class="helper">{tr("选择门槛，比较同一份拟合中的候选数。", "Choose a cutoff to compare counts on this fixed fit.")}</span>
{"".join(labels)}
<div class="grid"><div class="figure"><div class="context">{y_label}</div>
{_plot(data,y_label)}<div class="axis">{"".join(chosen)}</div></div><div class="result" aria-live="polite">{cards}</div></div>
<p class="note">{grid} {base_text} {boundary} {tr("灰色基因数", "Grey genes")} {data["grey"]:,}{tr("。", ".")}</p>
<details class="table" open><summary>{tr("各门槛下的通过数", "Counts at each cutoff")}</summary>
<table><thead><tr><th scope="col">{tr("门槛", "Cutoff")} t</th><th scope="col">{mod}</th><th scope="col">{total}</th></tr></thead>
<tbody>{"".join(rows)}</tbody></table></details></fieldset>
<p class="note">{tr("GS 为基因与性状的相关，MM 为基因与所属模块特征基因的相关。试算使用表中数值，固定模块、TOM 和检验结果。不同门槛下的候选数来自同一批样本，不能证明调控关系。",
"GS measures gene–trait correlation. MM measures correlation with the gene’s own module eigengene. This comparison uses tabulated scores with fixed modules, TOM and test results. The same samples underlie all cutoffs. Passing does not establish regulation.")}</p>
<footer><span>PhytoFlow {escape(__version__)} · WGCNA {escape(str(summary['engine']))}</span>
<span>{tr("离线汇总页 · 无样本表或基因清单", "Offline summary · No sample table or gene list")}</span></footer></main></body></html>"""
