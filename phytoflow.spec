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
from phytoflow import __version__, plant_studies
from phytoflow.comparative import pack as comparative_pack

# Package only the fixed, validated public files. Never glob research workspaces.
example_data = [(str(Path(SPECPATH) / "phytoflow/evolution/brassicaceae.pfatlas"), "phytoflow/evolution")]
example_index = plant_studies.root() / "index.json"
if os.environ.get("PHYTOFLOW_LOCAL_STUDY_PACK") == "1":
    example_data.append((str(example_index), "plant_studies"))
    example_data.extend(
        (str(plant_studies.asset(name)), "plant_studies")
        for name in sorted(plant_studies.verified_index())
    )

# The local assessment pack is never implicit in a public build.
if os.environ.get("PHYTOFLOW_LOCAL_COMPARATIVE_PACK") == "1":
    example_data.append((str(comparative_pack.folder() / "index.json"), "validated_studies"))
    for entry in sorted(comparative_pack.index()["files"]):
        kind, name = entry.split("/")
        example_data.append((str(comparative_pack.asset(name, kind)), "validated_studies/" + kind))

block_cipher = None

# A locally staged GTK stack can be visible to gi during analysis, but frozen
# programs replace GI_TYPELIB_PATH. Preserve the explicitly staged bindings.
staged_gi = []
if sys.platform.startswith("linux"):
    import sysconfig

    # An Ubuntu install normally leaves GI_TYPELIB_PATH unset. PyInstaller
    # collects Gtk itself, but WebKit is a late-bound GI namespace. Include
    # the matching WebKit, JS and Soup metadata with the desktop runtime.
    folders = list(filter(None, os.environ.get("GI_TYPELIB_PATH", "").split(os.pathsep)))
    multiarch = sysconfig.get_config_var("MULTIARCH")
    if multiarch:
        folders.append(f"/usr/lib/{multiarch}/girepository-1.0")
    folders.extend(("/usr/lib64/girepository-1.0", "/usr/lib/girepository-1.0"))
    for folder in dict.fromkeys(folders):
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
        "fontTools.svgLib.path",
        "fontTools.ttLib",
        "pypdf",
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
        ("phytoflow/assembly_pipe/asm_worker.py", "phytoflow/assembly_pipe"),
        ("phytoflow/assembly_pipe/node.py", "phytoflow/assembly_pipe"),
        ("phytoflow/comparative/admission.py", "phytoflow/comparative"),
        ("phytoflow/assembly_pipe/asm_analysis.py", "phytoflow/assembly_pipe"),
        *example_data,
        *((f"phytoflow/comparative/{module}.py", "phytoflow/comparative")
          for module in ("tools", "family", "species", "sequences", "runtime", "locus_io", "locus_search", "hap_alignment",
                         "miniprot_search", "depth_extract", "b4_streams", "pan_prep", "pan_prep_io",
                         "pan_prep_models", "syri_pair", "syri_pair_events")),
        ("plugins", "plugins"),
        ("phytoflow/research/fit.R", "phytoflow/research"),
        ("phytoflow/research/design.R", "phytoflow/research"),
        ("phytoflow/comparative/schema.json", "phytoflow/comparative"),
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

a.datas = [item for item in a.datas if "__pycache__" not in item[0]
           and not item[0].endswith((".pyc", "wgcna-example.zip"))]
# Select desktop assets before assembling or signing the application.
a.binaries = [item for item in a.binaries if desktop_notices.allowed(item[0])]
a.datas = [item for item in a.datas if desktop_notices.allowed(item[0])]
a.datas += desktop_notices.build(a, Path(workpath) / "legal")
pyz = PYZ(a.pure, a.zipped_data, cipher=block_cipher)

# Use the package version for the native file properties as well as the app title.
version_options = {}
if sys.platform == "win32":
    from PyInstaller.utils.win32 import versioninfo as vi

    numeric = tuple(int(n) for n in __version__.split(".")) + (0,)
    fields = {"FileDescription": "PhytoFlow", "ProductName": "PhytoFlow",
              "OriginalFilename": "PhytoFlow.exe", "FileVersion": __version__,
              "ProductVersion": __version__}
    version_options["version"] = vi.VSVersionInfo(
        ffi=vi.FixedFileInfo(filevers=numeric, prodvers=numeric, fileType=1),
        kids=[vi.StringFileInfo([vi.StringTable("040904B0", [
            vi.StringStruct(k, v) for k, v in fields.items()])]),
              vi.VarFileInfo([vi.VarStruct("Translation", [1033, 1200])])])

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
    **version_options,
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
    import re

    marketing_version = re.match(r"\d+\.\d+\.\d+", __version__).group()
    app = BUNDLE(
        coll,
        name="PhytoFlow.app",
        bundle_identifier="org.phytoflow.workbench",
        version=marketing_version,
        info_plist={"CFBundleVersion": __version__, "CFBundleDisplayName": "PhytoFlow"},
    )
