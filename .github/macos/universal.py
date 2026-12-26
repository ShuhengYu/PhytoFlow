"""Build universal2 from matched macOS wheels in a disposable Intel CI venv.

Only dependency Mach-O files are combined. PyInstaller builds the executable
itself with target_arch=universal2, including a single shared application archive.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import platform
import re
import shutil
import struct
import subprocess
import sys
import sysconfig
import tempfile
from textwrap import indent
from urllib.request import urlopen
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MACHINES = {"x86_64": 0x01000007, "arm64": 0x0100000C}
REPORTS = {"numpy/__config__.py", "scipy/__config__.py", "contourpy/util/_build_config.py"}
BUILD_ONLY = {
    "numpy/_core/include/numpy/_numpyconfig.h",
    "numpy/_core/lib/libnpymath.a",
    "numpy/random/lib/libnpyrandom.a",
}
MACHO = {b"\xcf\xfa\xed\xfe", b"\xca\xfe\xba\xbe", b"\xca\xfe\xba\xbf"}


def require(valid, message):
    if not valid:
        raise RuntimeError(message)


def run(*args):
    subprocess.run(args, check=True)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def architectures(data):
    """Inspect both the fat directory and the underlying 64-bit Mach-O headers."""
    if data[:4] == b"\xcf\xfa\xed\xfe":
        return {struct.unpack_from("<I", data, 4)[0]}
    require(data[:4] in MACHO, "Missing Mach-O header")
    count, = struct.unpack_from(">I", data, 4)
    require(1 <= count <= 2, "Unexpected number of binary slices")
    fmt = ">IIQQII" if data[3] == 191 else ">IIIII"
    end = 8 + count * struct.calcsize(fmt)
    records = struct.iter_unpack(fmt, data[8:end])
    slices = set()
    for cpu, _, offset, size, *_ in sorted(records, key=lambda r: r[2]):
        require(end <= offset and 32 <= size <= len(data) - offset, "Invalid Mach-O extent")
        require(cpu not in slices and data[offset:offset + 4] == b"\xcf\xfa\xed\xfe", "Bad Mach-O slice")
        require(struct.unpack_from("<I", data, offset + 4)[0] == cpu, "Inconsistent Mach-O CPU")
        end = offset + size
        slices.add(cpu)
    require(len(slices) == count, "Incomplete architecture table")
    return slices


def check_dual(path):
    require(architectures(path.read_bytes()) == set(MACHINES.values()), f"Missing slice in {path.name}")


def config(name, intel, apple):
    # Preserve the correct build report (e.g., NumPy configuration) for each CPU.
    require(name in REPORTS, "Unexpected architecture-dependent Python file")
    future = "from __future__ import annotations\n"
    first, second = intel.decode(), apple.decode()
    for value in first, second:
        require(value.count(future) == int(name.startswith("contourpy/")), "Changed config preamble")
    prefix = future if future in first else ""
    body = (prefix + "if __import__('platform').machine() == 'arm64':\n"
            + indent(second.replace(future, ""), "    ") + "\nelse:\n"
            + indent(first.replace(future, ""), "    ") + "\n")
    compile(body, name, "exec")
    return body.encode()


def wheel_files(archive):
    names = archive.namelist()
    require(len(names) == len(set(names)) and not archive.testzip(), "Invalid wheel")
    for name in names:
        require(not PurePosixPath(name).is_absolute() and ".." not in PurePosixPath(name).parts
                and "\\" not in name and ":" not in name, "Invalid wheel path")
    return {n for n in names if not n.endswith("/") and not n.endswith((".dist-info/RECORD", ".dist-info/WHEEL"))}


def inspect_pair(intel, apple, universal):
    names = wheel_files(intel)
    require(names == wheel_files(apple), "The wheel file sets differ")
    for name in sorted(names):
        left, right = intel.read(name), apple.read(name)
        if name.endswith((".so", ".dylib")):
            if universal:
                require(left == right and architectures(left) == set(MACHINES.values()), name)
            else:
                require(architectures(left) == {MACHINES["x86_64"]} and
                        architectures(right) == {MACHINES["arm64"]}, name)
            yield name, left, right
        elif left != right:
            if name in REPORTS:
                yield name, left, config(name, left, right)
            else:
                require(name in BUILD_ONLY or name.endswith(".dist-info/sboms/pydantic-core.cyclonedx.json"),
                        f"Review resource difference in {name}")


def download(cache):
    pins = json.loads((HERE / "wheels.json").read_bytes())
    pairs = []
    for key, item in pins.items():
        version = item["version"]
        require(re.fullmatch("[a-z0-9-]+", key) and re.fullmatch("[0-9.]+", version), "Invalid package")
        with urlopen(f"https://pypi.org/pypi/{key}/{version}/json", timeout=60) as remote:
            urls = {row["filename"]: row for row in json.load(remote)["urls"] if not row["yanked"]}
        files = []
        for filename, expected in item["wheels"].items():
            require(re.fullmatch(r"[A-Za-z0-9._-]+\.whl", filename), filename)
            row = urls[filename]
            require(row["url"].startswith("https://files.pythonhosted.org/packages/") and
                    row["digests"]["sha256"] == expected and 0 < row["size"] < 40 * 1024**2, filename)
            with urlopen(row["url"], timeout=120) as response:
                data = response.read(row["size"] + 1)
            require(len(data) == row["size"] and digest(data) == expected, filename)
            path = cache / filename
            with path.open("xb") as f:
                f.write(data)
            files.append(path)
        require(len(files) in (1, 2), "Invalid wheel pair")
        if len(files) == 2:
            files.sort(key=lambda p: p.name.endswith("_arm64.whl"))
            require(files[0].name.endswith("_x86_64.whl") and files[1].name.endswith("_arm64.whl"), key)
        else:
            require(files[0].name.endswith("_universal2.whl"), key)
        pairs.append((files[0], files[-1]))
    return pairs


def prepare():
    temp = Path(os.environ["RUNNER_TEMP"]).resolve()
    site = Path(sysconfig.get_path("platlib")).resolve()
    require(sys.platform == "darwin" and platform.machine() == "x86_64" and sys.version_info[:2] == (3, 11),
            "Use the dedicated Intel build host")
    require(sys.prefix != sys.base_prefix and Path(sys.prefix).resolve() == temp / "mac-build"
            and site.is_relative_to(temp / "mac-build"), "Refusing to edit a shared installation")
    check_dual(Path(sys.executable).resolve())
    with tempfile.TemporaryDirectory(dir=temp) as folder:
        cache = Path(folder)
        pairs = download(cache)
        run(sys.executable, "-m", "pip", "install", "--no-index", "--force-reinstall",
            "--no-deps", *(left for left, _ in pairs))
        reports = set()
        binaries = 0
        for a, b in pairs:
            with ZipFile(a) as left, ZipFile(b) as right:
                for name, expected, second in inspect_pair(left, right, a == b):
                    target = site / name
                    require(not target.is_symlink() and target.resolve().is_relative_to(site)
                            and target.read_bytes() == expected, name)
                    if name in REPORTS:
                        target.write_bytes(second)
                        reports.add(name)
                        continue
                    if a != b:
                        arm = cache / "arm"
                        out = cache / "paired"
                        arm.write_bytes(second)
                        run("lipo", "-create", target, arm, "-output", out)
                        run("codesign", "--force", "--sign", "-", "--timestamp=none", out)
                        out.chmod(target.stat().st_mode)
                        out.replace(target)
                    check_dual(target)
                    binaries += 1
            print("Checked", a.name, b.name, flush=True)
        require(reports == REPORTS and binaries == 223, "Unexpected native dependency count")
    run(sys.executable, "-m", "pip", "check")
    print("Verified both architectures in", binaries, "wheel binaries", flush=True)


def freeze():
    spec = (ROOT / "phytoflow.spec").read_text(encoding="utf-8")
    require(digest(spec.encode()) == "f981146eb3e9c19a5e9bbfd19b6d4b7cce9dc71baee0176704e53cfc4c1dd29f",
            "Review the changed build specification")
    require(spec.count("console=False,") == 1 and spec.count("pyz = PYZ(") == 1, "Unexpected specification")
    extra = """
import json
# Exclude the optional print icons before PyInstaller assembles and signs the bundle.
def print_icon(name):
    path = Path(name)
    return path.parent.as_posix() == "matplotlib/mpl-data/images" and path.suffix[1:].lower() == "pdf"

before = len(a.datas)
a.datas = [item for item in a.datas if not print_icon(item[0])]
print("Excluded print icons:", before - len(a.datas), flush=True)
for name, *_ in a.datas + a.binaries:
    if Path(name).suffix[1:].lower() in {"pdf", "docx", "pptx", "doc", "ppt"}:
        raise RuntimeError("Unexpected document in desktop payload")
metadata_file = Path(workpath) / "legal" / "RUNTIME_COMPONENTS.json"
details = json.loads(metadata_file.read_bytes())
details["build_machine"] = details["machine"]
details["machine"] = "universal2"
details["architectures"] = ["x86_64", "arm64"]
metadata_file.write_text(json.dumps(details, indent=2) + "\\n", encoding="utf8")
"""
    generated = spec.replace("console=False,", 'console=False, target_arch="universal2",')
    generated = generated.replace("pyz = PYZ(", extra + "\npyz = PYZ(")
    path = ROOT / "mac-universal.spec"
    with path.open("x", encoding="utf-8") as stream:
        stream.write(generated)
    run(sys.executable, "-m", "PyInstaller", "--clean", "--noconfirm", path)


def stage_history():
    """Run the unmodified smoke driver in a disposable checkout with its pytest fixture bound."""
    stage = ROOT / "build" / "ui-check"
    stage.mkdir()
    for directory in ("frontend", "phytoflow", "plugins", "tests", "scripts"):
        shutil.copytree(ROOT / directory, stage / directory,
                        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    for name in ("LICENSE", "THIRD_PARTY_LICENSES.md", "pyproject.toml", "requirements.txt",
                 "build/test-inputs/fit.zip"):
        (stage / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / name, stage / name)
    helper = stage / "tests" / "prepare_ui_history.py"
    source = helper.read_text(encoding="utf8")
    old = "test_local_gene_family_fixture_via_api(root, patch)"
    require(source.count(old) == 1, "Unexpected historical input adapter")
    bound = "test_local_gene_family_fixture_via_api(root, patch, observe_jobs.__wrapped__(patch))"
    source = "from conftest import observe_jobs\n" + source.replace(old, bound)
    compile(source, str(helper), "exec")
    helper.write_text(source, encoding="utf8")
    run("git", "diff", "--exit-code", "HEAD", "--", "tests", "scripts", "phytoflow", "frontend")
    print("Bound the existing job observer for standalone history generation", flush=True)


def archive():
    run(sys.executable, "scripts/package_desktop.py", "x86_64")
    bundle = ROOT / "build/release-check/PhytoFlow.app"
    check_dual(bundle / "Contents/MacOS/PhytoFlow")
    count = 0
    for path in bundle.rglob("*"):
        if not path.is_file() or path.is_symlink():
            continue
        with path.open("rb") as stream:
            magic = stream.read(4)
        if magic in MACHO or path.suffix in (".dylib", ".so"):
            check_dual(path)
            count += 1
    require(count >= 260, "Too few checked Mach-O files")
    run("codesign", "--verify", "--deep", "--strict", "--all-architectures", bundle)
    print("codesign --verify --deep --strict --all-architectures passed", flush=True)
    source = ROOT / "PhytoFlow-macOS-x86_64.zip"
    with ZipFile(source) as z:
        for info in z.infolist():
            suffix = PurePosixPath(info.filename).suffix[1:].lower()
            require(suffix not in {"pdf", "docx", "pptx", "doc", "ppt", "p12", "key", "pfx", "der"},
                    "Unexpected file type in archive")
            with z.open(info) as item:
                require(not item.read(1024).lstrip().startswith(b"%PDF-"), "Unexpected document data")
    source.rename(ROOT / "PhytoFlow-macOS-universal2.zip")
    print("Verified the Intel and arm64 slices in", count, "Mach-O files after extraction.", flush=True)


if __name__ == "__main__":
    {"prepare": prepare, "freeze": freeze, "archive": archive, "stage-history": stage_history}[sys.argv[1]]()
