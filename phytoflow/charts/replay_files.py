"""Files needed to replay a chart without installing the PhytoFlow desktop app."""
import sys
from pathlib import Path
from zipfile import ZipFile

import matplotlib
import numpy
import pandas
import scipy

SOURCES = (
    "LICENSE", "phytoflow/__init__.py", "phytoflow/core/__init__.py",
    "phytoflow/core/mpl_lock.py", "phytoflow/charts/land_110m.json",
    "phytoflow/comparative/__init__.py", "phytoflow/comparative/contracts.py",
    "phytoflow/comparative/schema.json", "phytoflow/comparative/pan_views.py",
    *(f"phytoflow/charts/{s}.py" for s in (
        "__init__", "demo_data", "engine", "io_parser", "renderers_advanced",
        "renderers_basic", "renderers_omics", "specs", "style", "replay_files",
        "schema", "categories", "purposes", "layouts", "legacy/__init__", "studio_catalog", "studio_demo", "studio_common", "anchor_import",
        "synteny", "circos", "networks", "profiles", "table_check",
        "plant_catalog", "plant_art", "plant_common", "plant_family", "plant_import",
        "plant_genome", "plant_examples", "plant_omics", "plant_links", "plant_traits",
        "case_legacy", "case_library", "series_common", "series_catalog", "series_data",
        "series_traits", "series_omics", "series_genomes", "series_notes",
    )),
)

DRIVER = '''"""Replay a trusted PhytoFlow export with its bundled chart code."""
import argparse
import json
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
runtime = here / "runtime"
if not (runtime / "phytoflow/charts/engine.py").is_file():
    raise SystemExit("Extract the entire archive, including runtime/, before running this script.")
sys.path.insert(0, str(runtime))
try:
    from phytoflow.charts.engine import reproduce_from_bundle
except ModuleNotFoundError as exc:
    raise SystemExit(f"Missing {exc.name}. See README.txt and install requirements.txt.") from exc

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--allow-derived-roundoff", action="store_true",
                        help="Report tightly bounded display differences separately. See README.txt.")
    args = parser.parse_args()
    recipe = json.loads((here / "recipe.json").read_text(encoding="utf-8"))
    if not recipe.get("input_sha256"):
        raise SystemExit("Missing input checksum. Restore recipe.json from the original ZIP.")
    folder = "reproduced_roundoff" if args.allow_derived_roundoff else "reproduced"
    try:
        reproduce_from_bundle(here / "input_data.tsv", recipe, here / folder,
                              allow_derived_roundoff=args.allow_derived_roundoff)
    except ValueError as exc:
        raise SystemExit(str(exc)) from exc
    result = json.loads((here / folder / "recipe.json").read_text(encoding="utf-8"))
    if result.get("plot_data_sha256") != recipe.get("plot_data_sha256"):
        print("WARNING: derived table hashes differ. See derived_comparison in the new recipe.json.")
    print(f"Reproduced in the {folder}/ folder next to this script.")
'''

GUIDE = """PhytoFlow BioChart   {version}   /   {chart}

请先完整解压。此包包含绘图时使用的输入表、绘图配置、图片和绘图模块源码。
对外分享前请核对 input_data.tsv 及 recipe.json。只运行来源可信的脚本。
研究专题和火山图另含 *_plot_data.tsv，记录图中数值或成员归属。复现脚本核对它的 SHA-256。
默认严格复现。图中表摘要不一致时脚本会停止。若提示只有显示值存在微小差异，
可另行运行 python reproduce_chart.py --allow-derived-roundoff，在 reproduced_roundoff 生成副本。
仅允许火山图纵坐标、环形热图的 z 分数或对数值出现同号非零的微小差异。
限原图中表不超过 24 MiB，同时要求绝对差不超过 1e-12、相对差不超过 1e-10。
ID、行序、原始效应值、P 值、检验判定、标记和其余字段必须一致。原始表和输入的校验仍严格执行。
若有差异，新 recipe.json 的 derived_comparison 记录两份摘要与最大差异。请保留原包。
为保留前导零，请用文本模式导入表格。结果表中疑似公式的文本会加单引号，输入表保留原值。
共线性双文件导入复现从合并后的表格开始。样品地图含原始经纬度，分享前请核实权限。
复现无需安装 PhytoFlow。原环境使用 Python {python}。请选用兼容版本，并在解压目录打开终端。
推荐在新虚拟环境中执行下列命令。首次安装依赖需要联网或本地软件包。
已有所需依赖后可完全离线重绘。结果位于 reproduced 目录，原图不变。
在 Windows 上可用 py -m venv .venv 创建环境，后续把 python 换成 .venv\\Scripts\\python.exe。
在 macOS 或 Linux 上可用 python3 -m venv .venv，后续把 python 换成 .venv/bin/python。
表格是导入处理后的数据。若导入时截断过行列，本包无法恢复原始文件。
可在 recipe.json 查看 table_shape 和 import_warnings。脚本校验输入表 SHA-256。
请勿用 Excel 另存、修改换行符或改写输入表。换数据请在应用中重新导入和导出。
字体、系统和库版本可能影响外观。PDF 和 SVG 的文件摘要也可能因元数据而异。
火山图的 volcano_log10 标明显示纵坐标算法。decimal24-v1 对原值取 24 位有效数字的十进制对数。
旧图包沿用 numpy-v1。新旧算法都直接用原始效应与所选 P 值列判定，不用显示坐标判定。

Extract all files. Review the full plotting table and recipe before sharing.
Research views and volcano plots include a checked *_plot_data.tsv. Import IDs as text. The derived table
prefixes formula-like labels with an apostrophe. The input table preserves original values.
Anchor replay begins at the joined table. Sample maps include the submitted coordinates.
Run only trusted scripts. No PhytoFlow checkout, server or desktop installation is needed.
Use a fresh virtual environment. The original Python was {python}. From the extracted folder run

    python -m pip install -r requirements.txt
    python reproduce_chart.py

An offline installation requires matching local wheels for the packages and their dependencies.
To prepare for offline use, run the first command below on a connected computer with the same
Python, OS and architecture. Copy wheels/ beside requirements.txt and use the second command
instead of the online install, then run the reproduction script as above.

    python -m pip download --only-binary=:all: -r requirements.txt -d wheels
    python -m pip install --no-index --find-links wheels -r requirements.txt

After installation, regeneration is offline. Look in reproduced/ for new PNG, PDF and SVG files.
Check table_shape and import_warnings in recipe.json. The script checks the exact SHA-256
of the normalized table. Keep it unchanged, including line endings. Reimport new data in the app.
Fonts, dependencies and metadata can affect appearance and file hashes.

For volcano plots, volcano_log10 records the display algorithm. decimal24-v1 uses a 24-digit
decimal logarithm on the parsed value. Older recipes retain numpy-v1. Both use the original
effect and selected probability column for calls. Display coordinates never set the calls.

The default replay stops on a plot table digest mismatch. If the diagnostic names only
small display differences, a separate run is possible with

    python reproduce_chart.py --allow-derived-roundoff

The separate reproduced_roundoff/ folder records both hashes and observed differences
in recipe.json under derived_comparison when they differ. Keep the original ZIP.
Only nonzero, same-sign volcano Y or radial heatmap z/log values may differ, with
absolute difference <= 1e-12 AND relative difference <= 1e-10 using the smaller magnitude.
The saved plot table must be at most 24 MiB. Input and saved table checksums remain strict.
IDs, order, effect sizes, P values, calls, markers and all other fields must match.
"""


def add_runtime(zf: ZipFile, recipe: dict) -> None:
    base = Path(__file__).resolve().parents[2]
    if getattr(sys, "frozen", False):
        base = Path(sys._MEIPASS) / "chart_sources"
    for name in SOURCES:
        # Reproducible tarballs and some unpackers use 1970 timestamps. ZIP
        # cannot encode those. Carry the exact source bytes without filesystem metadata.
        zf.writestr("runtime/"+name, (base/name).read_bytes())
    packages = [numpy, scipy, pandas, matplotlib]
    zf.writestr("requirements.txt", "".join(f"{m.__name__}=={m.__version__}\n" for m in packages))
    zf.writestr("README.txt", GUIDE.format(version=recipe["phytoflow_version"], chart=recipe["chart_id"],
                                          python=sys.version.split()[0]))
