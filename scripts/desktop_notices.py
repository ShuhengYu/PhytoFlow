"""Generate offline notices from the actual PyInstaller analysis, before macOS signing."""
from __future__ import annotations

import hashlib
import importlib.metadata as metadata
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import sysconfig
import tarfile

HERE = Path(__file__).resolve().parent
TEXT = HERE / "license_texts"
LEGAL = re.compile(r"^(?:.*[_\-.])?(?:licen[cs]e|notice|copying|copyright|authors|third_party_licenses)(?:[_\-.].*)?$", re.I)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def target_machine():
    """A restricted Windows process can lack PROCESSOR_ARCHITECTURE."""
    machine = platform.machine()
    if not machine and sys.platform == "win32":
        machine = {"win-amd64": "AMD64", "win-arm64": "ARM64", "win32": "x86"}.get(
            sysconfig.get_platform(), ""
        )
    if not machine:
        raise ValueError("Cannot identify the target architecture.")
    return machine


def allowed(name):
    name = name.replace("\\", "/").lower()
    # PEP 610 records can contain a local wheel directory or private VCS URL.
    # Keep version metadata and licenses, but never ship the installer origin.
    if name.rsplit("/", 1)[-1] == "direct_url.json" or name.endswith(".egg-link"):
        return False
    # The GTK hook collects the runner's entire icon store, including
    # unrelated commercial browsers and application logos. Use host themes.
    if sys.platform.startswith("linux") and "/share/icons/" in "/" + name:
        return False
    if name.endswith(".jar") or "libreadline.so" in name:
        return False
    if "/webview/lib/" in "/" + name:
        if sys.platform != "win32":
            return False
        # pywebview 6.2.1 resolves all three loader directories before choosing the host.
        if name.endswith(".x86.dll"):
            return False
    return True


def dpkg_documents(paths):
    """Match actual library source paths to installed Ubuntu binary and source packages."""
    paths = {Path(p).resolve() for p in paths if p and Path(p).is_file()}
    names = {p.name for p in paths}
    owners = {}
    for listing in Path("/var/lib/dpkg/info").glob("*.list"):
        for line in listing.read_text(errors="replace").splitlines():
            if line.rsplit("/", 1)[-1] in names and Path(line).resolve() in paths:
                owners.setdefault(listing.stem, set()).add(line)
    for package in sorted(owners):
        fmt = "|".join("$" + "{" + field + "}" for field in ("Version", "source:Package", "source:Version"))
        version, src, srcver = subprocess.check_output(
            ["dpkg-query", "-W", "-f=" + fmt, package], text=True
        ).split("|")
        copyright_file = Path("/usr/share/doc") / package.split(":")[0] / "copyright"
        if not copyright_file.is_file():
            raise ValueError(f"No copyright for {package}")
        yield package, version, f"https://launchpad.net/ubuntu/+source/{src}/{srcver}", copyright_file


def staged_documents(paths, directory):
    """Match locally staged Ubuntu bindings to the actual package and its copyright text.

    Native CI uses installed packages. A local build can also use typelibs
    unpacked without root. These have no entry in the system dpkg database.
    Read the original .debs as data, without installing them or running scripts.
    """
    pending = {p.resolve() for p in paths}
    if not pending:
        return
    if not directory:
        raise ValueError("Set PHYTOFLOW_STAGED_DEBS to the directory of original Ubuntu packages.")
    for deb in sorted(Path(directory).glob("*.deb")):
        fields = subprocess.check_output(
            ["dpkg-deb", "--show", "--showformat=${Package}|${Version}|${Source}", str(deb)],
            text=True,
        ).strip().split("|")
        name, version, src = fields
        src_name = src.partition(" ")[0] or name
        src_version = src.partition("(")[2].rstrip(")") or version
        matched = set()
        copyright_bytes = None
        with subprocess.Popen(["dpkg-deb", "--fsys-tarfile", str(deb)], stdout=subprocess.PIPE) as child:
            with tarfile.open(fileobj=child.stdout, mode="r|") as archive:
                for member in archive:
                    if not member.isfile():
                        continue
                    item = member.name.removeprefix("./")
                    candidates = [p for p in pending if p.as_posix().endswith("/" + item)]
                    is_notice = item == f"usr/share/doc/{name}/copyright"
                    if not (candidates or is_notice):
                        continue
                    if not 0 < member.size <= 32 * 1024 * 1024:
                        raise ValueError("Invalid staged runtime file size.")
                    data = archive.extractfile(member).read()
                    if is_notice:
                        copyright_bytes = data
                    matched.update(p for p in candidates if p.read_bytes() == data)
            child.stdout.read()
            if child.wait():
                raise ValueError(f"Cannot read {deb.name}")
        if not matched:
            continue
        notice = next(p for p in next(iter(matched)).parents if p.name == "usr") / "share/doc" / name / "copyright"
        if not copyright_bytes or not notice.is_file() or notice.read_bytes() != copyright_bytes:
            raise ValueError(f"Missing or inconsistent staged notice for {name}")
        pending.difference_update(matched)
        yield name, version, f"https://launchpad.net/ubuntu/+source/{src_name}/{src_version}", notice
        if not pending:
            return
    if pending:
        raise ValueError("No matching staged package for " + ", ".join(sorted(p.name for p in pending)))


def build(analysis, output):
    """Keep paths relative, record versions, and fail on missing distribution notices."""
    output.mkdir(parents=True, exist_ok=True)
    records, texts = [], {}
    sources = {Path(src).resolve() for _, src, kind in
               (*analysis.pure, *analysis.binaries, *analysis.datas)
               if src and kind != "SYMLINK" and Path(src).is_file()}
    roots = {name.split(".")[0] for name, _, _ in analysis.pure}
    blocked = roots.intersection({"apport", "botocore", "pytest", "_pytest", "readline"})
    if blocked or any(not allowed(n) for n, _, _ in (*analysis.binaries, *analysis.datas)):
        raise ValueError(f"Unexpected desktop payload: {sorted(blocked)}")

    def add(name, version, source, paths):
        entries = []
        for path in sorted(set(paths)):
            data = path.read_bytes()
            if not data:
                continue
            h = digest(data)
            texts.setdefault(h, data.decode("utf-8-sig"))
            entries.append({"name": path.name, "sha256": h})
        if not entries:
            raise ValueError(f"Missing upstream license text for {name} {version}")
        records.append({"component": name, "version": version, "source": source, "texts": entries})

    for dist in metadata.distributions():
        name = dist.metadata["Name"]
        if not name:
            continue
        key = re.sub(r"[-_.]+", "-", name).lower()
        files = list(dist.files or ())
        if key != "pyinstaller" and not any(
            Path(dist.locate_file(f)).resolve() in sources for f in files if f.suffix.lower() in
            {".py", ".pyd", ".so", ".dll", ".dylib", ".ttf", ".pem", ".pyc"}
        ):
            continue
        docs = [Path(dist.locate_file(f)) for f in files
                if ("licenses" in f.parts or LEGAL.match(f.name))
                and f.suffix.lower() not in {".py", ".pyc", ".so", ".dll"}
                and Path(dist.locate_file(f)).is_file()]
        fallback = TEXT / f"{key}-{dist.version}"
        if fallback.is_dir():
            docs += list(fallback.glob("*.txt"))
        if not any("author" not in path.name.lower() for path in docs):
            raise ValueError(f"Check upstream terms for {name} {dist.version}")
        add(name, dist.version, f"https://pypi.org/project/{name}/{dist.version}/", docs)
    required = {"fastapi", "pywebview", "uvicorn", "numpy", "scipy", "matplotlib", "pandas", "openpyxl",
                "pillow", "fonttools", "pypdf"}
    missing = required - {r["component"].lower() for r in records}
    if missing:
        raise ValueError(f"Unmapped runtime distributions: {sorted(missing)}")
    version = platform.python_version()
    pylicense = Path(sys.base_prefix) / "LICENSE.txt"
    if not pylicense.is_file():
        pylicense = Path(sys.base_prefix) / "lib" / f"python{sys.version_info.major}.{sys.version_info.minor}" / "LICENSE.txt"
    if not pylicense.is_file():
        pylicense = TEXT / f"cpython-{version}" / "LICENSE.txt"
    if pylicense.is_file():
        add("CPython", version, f"https://github.com/python/cpython/tree/v{version}", [pylicense])
    elif not sys.platform.startswith("linux"):
        raise ValueError("Missing CPython license")
    add("Additional runtime notices", "see text", "See bundled source attributions", (TEXT / "runtime").glob("*.txt"))
    if sys.platform == "win32":
        add("WebView2 SDK", "1.0.3856.49", "https://www.nuget.org/packages/Microsoft.Web.WebView2/1.0.3856.49",
            (TEXT / "webview2").glob("*.txt"))
        expected = json.loads((TEXT / "webview2.json").read_text(encoding="utf8"))
        for name, src, kind in (*analysis.binaries, *analysis.datas):
            if kind != "SYMLINK" and "webview2" in name.lower() and name.lower().endswith(".dll"):
                if digest(Path(src).read_bytes()) not in expected:
                    raise ValueError(f"Review new WebView2 SDK terms before bundling {name}")
    if sys.platform.startswith("linux"):
        system = [path for path in sources if str(path).startswith(("/usr/", "/lib/")) and "/site-packages/" not in str(path)]
        for name, ver, url, path in dpkg_documents(system):
            add(name, ver, url, [path])
        staged = [p for p in sources if not p.as_posix().startswith(("/usr/", "/lib/"))
                  and "/usr/lib/" in p.as_posix() and (p.suffix == ".typelib" or ".so" in p.name)]
        for name, ver, url, path in staged_documents(staged, os.getenv("PHYTOFLOW_STAGED_DEBS")):
            add(name, ver, url, [path])
        add("Ubuntu common licenses", "system", "https://www.debian.org/legal/licenses/",
            Path("/usr/share/common-licenses").glob("*"))
    records.sort(key=lambda row: row["component"].lower())
    data = {"python": version, "platform": sys.platform, "machine": target_machine(), "packages": records}
    index = output / "RUNTIME_COMPONENTS.json"
    index.write_text(json.dumps(data, indent=2) + "\n", encoding="utf8")
    doc = output / "RUNTIME_NOTICES.txt"
    with doc.open("w", encoding="utf8", newline="\n") as f:
        f.write("PhytoFlow desktop runtime notices\nSee THIRD_PARTY_LICENSES.md for scope and source access.\n\n")
        for row in records:
            f.write(row["component"] + " " + row["version"] + "\n" + row["source"] + "\n")
            for rec in row["texts"]:
                f.write("    " + rec["name"] + "  " + rec["sha256"] + "\n")
        for h, text in sorted(texts.items()):
            f.write("\n\n----- " + h + " -----\n" + text + "\n")
    return [(p.name, str(p), "DATA") for p in (doc, index)]
