# -*- mode: python ; coding: utf-8 -*-
"""Cross-platform PyInstaller build spec for PhytoFlow (Windows / macOS / Linux)."""

import os
import sys
from pathlib import Path
from PyInstaller.utils.hooks import collect_submodules

sys.path.insert(0, SPECPATH)
from phytoflow.charts.replay_files import SOURCES
from phytoflow.evolution.runtime import RUNTIME
from scripts import desktop_notices

block_cipher = None

# A locally staged GTK stack can be visible to gi during analysis, but frozen
# programs replace GI_TYPELIB_PATH. Preserve the explicitly staged bindings.
staged_gi = []
if sys.platform.startswith("linux"):
    for folder in filter(None, os.environ.get("GI_TYPELIB_PATH", "").split(os.pathsep)):
        for version, soup in (("4.1", "3.0"), ("4.0", "2.4")):
            bindings = [Path(folder) / f"{name}-{v}.typelib" for name, v in (
                ("WebKit2", version), ("JavaScriptCore", version), ("Soup", soup)
            )]
            if all(p.is_file() for p in bindings):
                staged_gi = [(str(p), "gi_typelibs") for p in bindings]
                break
        if staged_gi:
            break

hiddenimports = (
    collect_submodules("uvicorn")
    + collect_submodules("fastapi")
    + collect_submodules("webview")
    + collect_submodules("phytoflow.charts")
    + [
        "matplotlib.backends.backend_svg",
        "matplotlib.backends.backend_agg",
        "matplotlib.backends.backend_pdf",
        "openpyxl",
    ]
)

a = Analysis(
    ["phytoflow/main.py"],
    pathex=["."],
    binaries=[],
    datas=[
        *staged_gi,
        ("frontend", "frontend"),
        ("plugins", "plugins"),
        ("phytoflow/research/fit.R", "phytoflow/research"),
        ("phytoflow/research/compute_node.py", "phytoflow/research"),
        ("phytoflow/core/worker_contract.py", "phytoflow/core"),
        ("phytoflow/evolution/worker.py", "phytoflow/evolution"),
        ("phytoflow/evolution/family_cli.py", "phytoflow/evolution"),
        ("phytoflow/evolution/markers.py", "phytoflow/evolution"),
        ("phytoflow/evolution/refine.py", "phytoflow/evolution"),
        ("phytoflow/evolution/ortholog_ks.py", "phytoflow/evolution"),
        ("LICENSE", "."),
        ("THIRD_PARTY_LICENSES.md", "."),
        ("LICENSE", "evolution_sources"),
        *((src, str(Path("evolution_sources") / Path(src).parent)) for src in RUNTIME),
        *((src, str(Path("chart_sources") / Path(src).parent)) for src in SOURCES),
    ],
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=["tkinter", "IPython", "jupyter", "pytest", "_pytest", "readline",
              "apport", "apport_python_hook", "botocore", "PyInstaller"],
    cipher=block_cipher,
    noarchive=False,
)

a.datas = [item for item in a.datas if "__pycache__" not in item[0] and not item[0].endswith(".pyc")]
# Select desktop assets before assembling or signing the application.
a.binaries = [item for item in a.binaries if desktop_notices.allowed(item[0])]
a.datas = [item for item in a.datas if desktop_notices.allowed(item[0])]
a.datas += desktop_notices.build(a, Path(workpath) / "legal")
pyz = PYZ(a.pure, a.zipped_data, cipher=block_cipher)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="PhytoFlow",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=True,
    console=False,
)

coll = COLLECT(
    exe,
    a.binaries,
    a.zipfiles,
    a.datas,
    strip=False,
    upx=True,
    upx_exclude=[],
    name="PhytoFlow",
)

# macOS .app bundle target (Darwin only)
if sys.platform == "darwin":
    from phytoflow import __version__
    import re

    marketing_version = re.match(r"\d+\.\d+\.\d+", __version__).group()
    app = BUNDLE(
        coll,
        name="PhytoFlow.app",
        bundle_identifier="org.phytoflow.workbench",
        version=marketing_version,
        info_plist={"CFBundleVersion": __version__, "CFBundleDisplayName": "PhytoFlow"},
    )
