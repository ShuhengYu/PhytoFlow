"""Build the standalone, synthetic BioChart study gallery from the current application."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import shutil
import sys
from html import escape
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from phytoflow import __version__
from phytoflow.charts.anchor_import import join_anchors
from phytoflow.charts.engine import BioChartManager
from phytoflow.charts.studio_catalog import STUDIO_SPECS
from phytoflow.charts.studio_demo import demo_table

VIEWS = {
    "synteny_atlas": [
        ("ribbons", "染色体连带", "三套示意基因组，12 个区块共 84 对锚点。"),
        ("dots", "锚点矩阵", "在两个比较中定位区块 B02，橙色为选中的 7 对锚点。"),
        ("local", "局部基因方向", "同一 B02 区块的 7 对基因。对照表格中的两侧基因名、位置与链。"),
    ],
    "genome_circos": [
        (
            "tracks",
            "多轨道圈图",
            "8 条染色体，16 条连线。热图与柱形轨道分别表示模拟表达量和密度。金点标出 WRKY1、WRKY5。",
        )
    ],
    "network_venn": [
        ("petals", "成员归属", "大点代表集合。154 个成员中，130 个特有，24 个至少属于两组。"),
        ("matrix", "精确交集", "依次检查 7 个互斥组合。橙色一列的 5 个成员同时属于三组，包含 Gene001。"),
    ],
    "interaction_network": [
        ("force", "力导向布局", "24 个节点、28 条有向边。节点大小对应度数，虚线表示负权重。"),
        ("ring", "环形布局", "保持边表不变，追踪 WRKY18 及其相邻节点。"),
        ("layers", "分层布局", "来源、兼有出入边的节点和目标分层显示。示例只含来源与目标。"),
    ],
    "radial_heatmap": [
        ("half", "半圆热图", "按基因家族比较 24 行表达模式。环从内向外对应右侧 6 个样品。"),
        ("full", "整圆热图", "观察同一矩阵换成整圆后的组间边界。下载数据表可核对行标准化结果。"),
    ],
    "sample_map": [
        ("fit", "采样范围", "57 份模拟材料分布在 15 个坐标，12 个地点有多份样品。扇区表示组别。"),
        ("world", "全球概览", "用于交代空间位置。相近点可能重叠，细节请在采样范围视图核对。"),
    ],
    "module_trait": [
        ("cells", "相关系数矩阵", "7 个模块与 5 个性状的 35 对模拟结果。13 对满足输入的校正 P ≤ 0.05。"),
        ("bubbles", "气泡矩阵", "气泡面积编码相关系数的绝对值。星号沿用输入的校正 P 值。"),
    ],
}

STYLE = """
*{box-sizing:border-box}html{scroll-behavior:smooth}body{margin:0;background:#f6f8f5;color:#152f31;font:15px/1.65 system-ui,"Microsoft YaHei",sans-serif}
main,nav,.inside{max-width:1170px;margin:auto;padding:0 28px}header{background:#113f39;color:#fff;padding:32px 0 34px;border-bottom:4px solid #e9ae6b}
.kicker{font-size:13px;font-weight:700;letter-spacing:.13em;color:#9ddfc5}
h1{margin:12px 0 4px;font-size:clamp(26px,4vw,42px);line-height:1.35}
p{margin:6px 0;color:#4a6360}header p{color:#d3ebe3;max-width:760px}
a{color:#0b6255;text-decoration-thickness:1px;text-underline-offset:4px}a:hover{color:#a04816}
nav,.actions,.title{display:flex;gap:8px 15px;align-items:center;flex-wrap:wrap}
nav{padding-block:20px;border-bottom:1px solid #d8e1dc}nav a{font-size:14px;text-decoration:none;font-weight:600}
section{padding-top:32px}.title{justify-content:space-between}h2,h3{margin:0;line-height:1.5}h2{font-size:22px}small{color:#087668;letter-spacing:.08em;margin-right:12px}
.title>a,.actions a,.extra a{display:inline-block;text-decoration:none;padding:5px 11px;border-radius:7px;border:1px solid #c8dad4;background:#fff;font-weight:600;font-size:13px}
.grid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:16px;margin-top:14px}
article{background:white;border:1px solid #d8e3de;border-radius:14px;padding:18px;display:flex;flex-direction:column;box-shadow:0 4px 19px #163c3006}
article:only-child{grid-column:1/-1;display:grid;grid-template-columns:1fr 1fr;align-items:center;gap:22px}
article img{display:block;width:100%;height:334px;object-fit:contain;margin-bottom:14px}article p{min-height:3.5em;font-size:14px}
article:only-child img{margin-bottom:0;height:375px}.actions{gap:6px;margin-top:12px}.actions a:first-child{background:#0b6255;color:#fff;border-color:#0b6255}
.extra{margin-top:14px;padding:12px 18px;border-inline-start:3px solid #329781;background:#e9f2ed;border-radius:0 8px 8px 0}.extra a{margin:4px 4px 0 0}
footer{padding:24px 0 40px;margin-top:30px;border-top:1px solid #d8e1dc}
@media(max-width:860px){.grid,article:only-child{display:grid;grid-template-columns:minmax(0,1fr)}article img,article:only-child img{height:auto;max-height:380px}main,nav,.inside{padding-inline:15px}}
@media print{article{break-inside:avoid}.actions,nav,.title a,.extra a{display:none}body{background:white}}
"""


def write_anchor_examples(folder):
    folder.mkdir()
    df = demo_table("synteny_atlas")
    coords = ["gene\tgenome\tchr\tlength\tstart\tend\tstrand"]
    links = {"mcscanx": [], "jcvi": [], "wgdi": []}
    for i, (_, part) in enumerate(df.groupby("block", sort=False)):
        links["mcscanx"].append(f"## Alignment {i}: N={len(part)}")
        links["jcvi"].append("###")
        links["wgdi"].append(f"# Alignment {i + 1}: N={len(part)}")
        for j, row in enumerate(part.to_dict(orient="records")):
            for side in "ab":
                coords.append("\t".join(str(row[col + "_" + side]) for col in coords[0].split("\t")))
            a, b = row["gene_a"], row["gene_b"]
            links["mcscanx"].append(f"{i:3d}-{j:3d}:\t{a}\t{b}\t1e-20")
            links["jcvi"].append(f"{a}\t{b}\t80")
            links["wgdi"].append(f"{a}\t{row['start_a']}\t{b}\t{row['start_b']}\t{row['strand_b']}")
    table = "\n".join(dict.fromkeys(coords)) + "\n"
    (folder / "coordinates.tsv").write_bytes(table.encode())
    for fmt, filename in (
        ("mcscanx", "MCScanX.collinearity"),
        ("jcvi", "JCVI.anchors"),
        ("wgdi", "WGDI.collinearity"),
    ):
        text = "\n".join(links[fmt]) + "\n"
        joined = join_anchors(fmt, text, table).df
        for col in df:
            if col != "block" and list(df[col].astype(str)) != list(joined[col]):
                raise ValueError(f"Join mismatch: {fmt} {col}")
        (folder / filename).write_bytes(text.encode())


def make_gallery(base, manager):
    base.mkdir(parents=True, exist_ok=False)
    write_anchor_examples(base / "anchors")
    index = {spec.id: spec for spec in STUDIO_SPECS}
    if set(index) != set(VIEWS):
        raise ValueError("Update the gallery to cover all research charts")
    manifest = {}
    nav = "".join(f'<a href="#{key}">{escape(index[key].name_zh)}</a>' for key in VIEWS)
    parts = [
        f"""<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>PhytoFlow · 研究专题图册</title><style>{STYLE}</style></head><body>
<header id="top"><div class="inside"><div class="kicker">PHYTOFLOW　/　{__version__}　 ·　 离线试用</div>
<h1>植物研究绘图工坊</h1>
<p>7 个研究专题，15 种视图。点击图形放大，下载输入表在工坊中试画。全部示例使用模拟数据，不表达真实生物学结论。</p>
</div></header><nav>{nav}</nav><main>"""
    ]
    for n, (key, views) in enumerate(VIEWS.items(), 1):
        folder = base / key
        folder.mkdir()
        ds = manager.load_demo(key)
        data = manager.get_dataset(ds["dataset_id"])
        data.df.to_csv(folder / "input.tsv", sep="\t", encoding="utf-8-sig", index=False)
        heading = escape(index[key].name_zh)
        parts.append(
            f'<section id="{key}"><div class="title"><h2><small>{n:02}</small>{heading}</h2><a href="{key}/input.tsv" download>下载输入表 TSV</a></div><div class="grid">'
        )
        for mode, title, caption in views:
            opts = {"dpi": 180, "palette": "plant_green"}
            if mode != "tracks":
                opts["view"] = mode
            if mode in ("dots", "local"):
                opts["focus"] = "B02"
            if mode == "matrix":
                opts["focus"] = "Gene001"
            if mode == "tracks":
                opts["genes"] = "WRKY1, WRKY5"
            if mode == "ring":
                opts["focus"] = "WRKY18"
            res = manager.render_chart(
                chart_id=key, dataset_id=ds["dataset_id"], mapping=ds["suggested_mapping"], options=opts
            )
            dest = folder / mode
            dest.mkdir()
            links = []
            for ext, txt in (
                ("svg", "编辑 SVG"),
                ("pdf", "PDF"),
                ("png", "PNG"),
                ("table", "图中数据"),
                ("zip", "复现包"),
            ):
                src = manager.resolve_render_file(res["render_id"], ext)
                target = dest / src.name
                shutil.copyfile(src, target)
                if ext == "svg" and b"<text" not in target.read_bytes():
                    raise ValueError("Missing editable SVG labels")
                if ext == "zip":
                    with ZipFile(target) as z:
                        if (
                            z.testzip()
                            or z.read(key + "_plot_data.tsv")
                            != (dest / (key + "_plot_data.tsv")).read_bytes()
                        ):
                            raise ValueError("Invalid replay archive")
                        recipe = json.loads(z.read("recipe.json"))
                        manifest[key + "/" + mode] = {
                            k: recipe[k] for k in ("summary", "input_sha256", "plot_data_sha256")
                        }
                if ext == "table":
                    with target.open("r", encoding="utf-8-sig", newline="") as fh:
                        if sum(1 for _ in csv.DictReader(fh, delimiter="\t")) < 1:
                            raise ValueError("Empty plotted data")
                links.append(f'<a href="{target.relative_to(base).as_posix()}" download>{txt}</a>')
            image = f"{key}/{mode}/{key}.png"
            parts.append(
                f'<article><a href="{image}"><img src="{image}" alt="{title}"></a><div><h3>{title}</h3><p>{caption}</p><div class="actions">{"".join(links)}</div></div></article>'
            )
            print(key, mode, flush=True)
        parts.append("</div>")
        if key == "synteny_atlas":
            parts.append(
                '<div class="extra"><b>试用双文件导入</b><p>选择一种锚点文件，搭配同一份坐标表。三种格式都对应上方 84 对锚点，区块编号遵循各自格式。文件为格式示例，分数仅作占位。</p>'
            )
            for name in ("coordinates.tsv", "MCScanX.collinearity", "JCVI.anchors", "WGDI.collinearity"):
                parts.append(f'<a href="anchors/{name}" download>{name}</a>')
            parts.append("</div>")
        parts.append("</section>")
    parts.append("""<footer><a href="#top">返回目录 ↑</a>
<p>复现包内含完整输入表、配置、源码和依赖清单。解压后请阅读 README.txt。导入 Excel 时把基因 ID 列设为文本。</p>
<p>地图仅展示采样点位置。陆地轮廓取自 Natural Earth 1:110m，随包离线提供。</p>
</footer></main></body></html>""")
    (base / "index.html").write_text("\n".join(parts), encoding="utf-8")
    (base / "examples.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    checks = [
        hashlib.sha256(p.read_bytes()).hexdigest() + "  " + p.relative_to(base).as_posix()
        for p in sorted(base.rglob("*"))
        if p.is_file()
    ]
    (base / "SHA256SUMS.txt").write_text("\n".join(checks) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New directory, must not exist")
    with TemporaryDirectory() as tmp:
        make_gallery(parser.parse_args().output, BioChartManager(Path(tmp)))
