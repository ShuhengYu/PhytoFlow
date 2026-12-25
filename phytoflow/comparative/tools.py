"""Portable tool inventory and command recorder. Only the application can choose commands."""
from __future__ import annotations

import json
import os
import platform
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from pathlib import Path

if __package__:
    from phytoflow.evolution.worker import hash_file, need
    from phytoflow.research.compute_node import capacity
else:
    from evo_worker import hash_file, need
    from compute_node import capacity

# Names in the project are never executable names. Even the probes are fixed here.
SPECS = {
    "quast": (["quast.py", "quast"], ["--version"], r"\bQUAST\s+v?(\d+\.\d+[\w.-]*)", "quast"),
    "busco": (["busco"], ["--version"], r"\bBUSCO(?:\s+version)?[: ]+\s*v?(\d+\.\d+[\w.-]*)", "busco"),
    "liftoff": (["liftoff"], ["-V"],
                r"(?m)^[ \t]*(?:Liftoff[ \t:]+)?v?(\d+\.\d+\.\d+[\w.-]*)[ \t]*\r?$", "liftoff"),
    "minimap2": (["minimap2"], ["--version"], r"(?m)^(\d+\.\d+[\w.-]*)\s*$", "minimap2"),
    "hifiasm": (["hifiasm"], ["--version"], r"(?m)^v?(\d+\.\d+[\w.-]*)\s*$", "hifiasm"),
    "miniprot": (["miniprot"], ["--version"], r"(?m)^(?:miniprot\s+)?v?(\d+\.\d+(?:\.\d+)?(?:-r\d+)?)\s*$", "miniprot"),
    "samtools": (["samtools"], ["--version"], r"(?m)^samtools\s+(\d[\w.+-]*)", "samtools"),
    "bedtools": (["bedtools"], ["--version"], r"(?m)^bedtools\s+v?(\d[\w.+-]*)", "bedtools"),
    "mosdepth": (["mosdepth"], ["--version"], r"(?m)^mosdepth\s+v?(\d[\w.+-]*)", "mosdepth"),
    "tblastn": (["tblastn"], ["-version"], r"tblastn:\s*([0-9.+]+)", "blast"),
    "hmmsearch": (["hmmsearch"], ["-h"], r"HMMER\s+([\d.]+\w*)", "hmmer"),
    "blastp": (["blastp"], ["-version"], r"blastp:\s*([0-9.+]+)", "blast"),
    "diamond": (["diamond"], ["version"], r"diamond version\s+([0-9.]+)", "diamond"),
    "mafft": (["mafft"], ["--version"], r"(?m)^v([\d.]+[a-z]*)", "mafft"),
    "trimal": (["trimal"], ["-h"], r"trimAl\s+v?([\d.]+(?:rev\d+)?)", "trimal"),
    "pal2nal": (["pal2nal.pl", "pal2nal"], [], r"pal2nal(?:.pl)?\s+\(v([\d.]+)\)", "pal2nal"),
    "yn00": (["yn00"], ["--version"], r"YN00 in paml version\s+([\w.]+)", "paml"),
    "FastTree": (["FastTree", "fasttree"], ["-help"], r"FastTree\s+([0-9.]+)", "fasttree"),
    "iqtree": (["iqtree2", "iqtree", "iqtree3"], ["--version"], r"IQ-TREE[^\n]*?version\s+([\d.]+)", "iqtree"),
    "MCScanX": (["MCScanX"], [], r"MCScanX\s+v?([0-9.]+)", "mcscanx"),
    "orthofinder": (["orthofinder"], ["-h"], r"OrthoFinder\s+version\s+([\d.]+)", "orthofinder"),
    "cafe5": (["cafe5"], ["--help"], r"CAFE(?:5)?\s+v(?:ersion)?\s*([0-9.]+)", "cafe"),
    "mcmctree": (["mcmctree"], ["--version"], r"MCMCTREE in paml version\s+([\w.]+)", "paml"),
    "mcl": (["mcl"], ["--version"], r"mcl\s+([0-9.-]+)", "mcl"),
    "fastme": (["fastme"], ["-V"], r"FastME\s+v?([0-9.]+)", "fastme"),
    "mmseqs2": (["mmseqs"], ["version"], r"(?m)^[ \t]*(\d+\.[a-z0-9]+)[ \t]*\r?$", "mmseqs2"),
    "syri": (["syri"], ["--version"], r"(?m)^[ \t]*(?:syri[ \t]+)?v?(\d+\.\d+\.\d+[\w.-]*)[ \t]*\r?$", "syri"),
}
FAMILY_TOOLS = ("hmmsearch", "blastp", "mafft", "trimal", "FastTree", "iqtree", "pal2nal", "yn00")
ORTHO_TOOLS = ("orthofinder", "diamond", "mcl", "fastme")
TIME_TOOLS = ("mafft", "pal2nal", "mcmctree")
REQUIRES = {
    "asm_qc": ("quast", "busco"),
    "asm_liftoff": ("liftoff", "minimap2"),
    "asm_hifi": ("hifiasm",),
    "haplotype": ("mafft", "pal2nal"),
    "sv": (),
    "absence": ("tblastn",),
    "absence_miniprot": ("miniprot",),
    "absence_both": ("tblastn", "miniprot"),
    "depth_samtools": ("samtools",),
    "depth_bedtools": ("samtools", "bedtools"),
    "depth_mosdepth": ("samtools", "mosdepth"),
    "micro": (),
    "family": FAMILY_TOOLS + ("diamond", "MCScanX"),
    "family_tree": FAMILY_TOOLS,
    "orthology": ORTHO_TOOLS,
    "pan_mmseqs2": ("mmseqs2",),
    "syri_pair": ("minimap2", "samtools", "syri"),
    "dating": TIME_TOOLS,
    "expansion": ("cafe5",),
    "species": ORTHO_TOOLS + TIME_TOOLS + ("cafe5",),
}
INSTALL = (
    "micromamba create -y -n phytoflow-evolution --override-channels -c conda-forge -c bioconda "
    "--strict-channel-priority hmmer blast diamond=2.1.11 mafft trimal pal2nal paml fasttree iqtree "
    "mcscanx orthofinder 'cafe>=5' mcl fastme"
)


def preparation_request(settings):
    """Never let a partial or unsupported preparation request reach legacy task dispatch."""
    marked = any(k in settings for k in ("b4_version", "probe_task", "stream_protocol")) or \
        settings.get("task") in ("pan_prepare", "syri_pair")
    if marked:
        need(type(settings.get("b4_version")) is int and settings["b4_version"] == 1,
             "Missing or unsupported preparation protocol / 准备任务协议缺失或不受支持")
    return marked


def dependency_group(settings):
    """The caller chooses an analysis option, never a list of tools or commands."""
    task = settings["task"]
    if task == "preflight" and "probe_task" in settings:
        task = settings["probe_task"]
        need(task in ("pan_prepare", "syri_pair"), "Unknown preparation task / 未知准备任务")
    if task == "pan_prepare":
        engine = settings.get("cluster_engine")
        need(engine in ("orthofinder", "mmseqs2"), "Unknown clustering method / 未知聚类方法")
        return "orthology" if engine == "orthofinder" else "pan_mmseqs2"
    if task == "syri_pair":
        return "syri_pair"
    if task == "absence":
        choice = settings.get("absence_backend", "tblastn")
        need(choice in ("tblastn", "miniprot", "both"), "Invalid locus search backend")
        return "absence" if choice == "tblastn" else "absence_" + choice
    if task == "depth_extract":
        choice = settings["depth_engine"]
        need(choice in ("samtools", "bedtools", "mosdepth"), "Invalid depth engine")
        return "depth_" + choice
    return task


def environment(directories, threads):
    dirs = []
    for entry in directories:
        folder = Path(entry).expanduser()
        need(folder.is_absolute() and folder.is_dir() and os.pathsep not in str(folder)
             and ".." not in folder.parts and not re.search(r"[\0\r\n]", entry),
             f"Check binary directory / 请核对工具目录 {entry!r}")
        dirs.append(str(folder))
    path = os.environ.get("PATH", "")
    dirs.extend(d for d in path.split(os.pathsep) if d and os.path.isabs(d))
    env = dict(os.environ, PATH=os.pathsep.join(dict.fromkeys(dirs)), LC_ALL="C",
               OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1", NoDefaultCurrentDirectoryInExePath="1")
    for k in ("PYTHONHOME", "PYTHONPATH", "MAFFT_BINARIES", "BLASTDB", "BLAST_CONFIG"):
        env.pop(k, None)
    # A frozen application may use a different libstdc++ than the external toolchain.
    if getattr(sys, "frozen", False):
        if env.get("LD_LIBRARY_PATH_ORIG"):
            env["LD_LIBRARY_PATH"] = env["LD_LIBRARY_PATH_ORIG"]
        else:
            env.pop("LD_LIBRARY_PATH", None)
    return env


def save(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2) + "\n",
                    encoding="utf-8", newline="\n")


def installed_version(p, package, digest):
    prefix = p.parent.parent
    receipt = prefix / "packages.json"
    if receipt.is_file() and receipt.stat().st_size <= 1024**2:
        try:
            for row in json.loads(receipt.read_bytes()):
                binary = prefix / "libexec" / p.name
                if (row["binary"] == p.name and row["name"].lower() == package.lower()
                        and binary.is_file() and hash_file(binary) == row["binary_sha256"]
                        and str(binary).encode() in p.read_bytes()[:8192]):
                    return row["version"], "binary receipt", row["binary_sha256"]
        except (ValueError, TypeError, OSError, KeyError):
            pass
    for f in sorted((prefix / "conda-meta").glob(package + "-*.json")):
        try:
            row = json.loads(f.read_bytes())
            name = p.relative_to(prefix).as_posix()
            if row["name"].lower() != package.lower() or name not in row["files"]:
                continue
            paths = row.get("paths_data", {}).get("paths", [])
            for item in paths:
                if item.get("_path") == name:
                    expect = item.get("sha256_in_prefix") or item.get("sha256")
                    if expect and expect != digest:
                        return "", "conda checksum mismatch", ""
            return row["version"], "conda-meta", digest
        except (ValueError, TypeError, OSError, KeyError):
            continue
    return "", "no recognizable version", ""


def detect(key, env, folder, backend):
    aliases, flags, pattern, package = SPECS[key]
    item = dict(tool=key, backend=backend, state="missing", path="", version="", package=package,
                repair=f"Install {package} in the selected environment and recheck / 安装 {package} 后复检")
    found = next((p for n in aliases if (p := shutil.which(n, path=env["PATH"]))), None)
    if key == "tblastn":
        item["repair"] = ("Install BLAST+ in the selected environment (Ubuntu: sudo apt install ncbi-blast+), "
                          "then check tblastn -version / 在目标环境安装 BLAST+，配置 bin 目录并复检")
    elif key in {"miniprot", "samtools", "bedtools", "mosdepth"}:
        item["repair"] = (f"Install in the selected environment / 请在目标环境安装并复检 · "
                          f"conda install -c conda-forge -c bioconda {key} · {key} --version")
    elif key in {"mmseqs2", "syri"}:
        item["repair"] = (f"Check the isolated environment / 请核对隔离环境及版本 · {aliases[0]} {flags[0]}")
    elif key in {"hifiasm", "minimap2", "quast", "busco", "liftoff"}:
        item["repair"] = (f"Install in the assembly environment / 请在组装环境安装并复检 · "
                          f"conda install -c conda-forge -c bioconda {package} · {aliases[0]} {flags[0]}")
    if not found:
        return item
    p = Path(found).absolute()
    argv = [str(p), *flags]
    item.update(path=str(p), state="unverified", argv=argv)
    try:
        if os.name == "nt" and p.suffix.lower() in (".bat", ".cmd"):
            item["repair"] = "Use a native executable or WSL / 请使用原生可执行文件或 WSL"
            return item
        item["sha256"] = hash_file(p)
        # Debian PAML wrappers create default control-file links. Never probe in the project.
        with tempfile.TemporaryDirectory(prefix="pf-version-") as scratch:
            pr = subprocess.run(argv, cwd=scratch, env=env, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, timeout=25,
                                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        (folder / (key + ".log")).write_bytes(pr.stdout)
        banner = pr.stdout.decode("utf-8", "replace").strip()
        item.update(exit=pr.returncode, banner=banner[:220])
        m = re.search(pattern, banner, re.I)
        if m:
            version, src, identity = m[1], "banner", item["sha256"]
        elif (key == "MCScanX" and "MATCH_SCORE" in banner) or (key == "cafe5" and "Usage: cafe5" in banner):
            version, src, identity = installed_version(p, package, item["sha256"])
        else:
            version, src, identity = "", "unrecognized banner", ""
        if version and (pr.returncode == 0 or key in {"yn00", "mcmctree", "pal2nal", "MCScanX", "FastTree"}):
            item.update(state="ready", version=version, version_source=src, binary_sha256=identity, repair="")
        else:
            item["repair"] = f"Check {package} executable and package metadata ({src}) / 核对程序及安装记录"
    except (subprocess.SubprocessError, OSError) as exc:
        item["error"] = str(exc)
    return item


def inventory(folder, settings, *, required=None):
    folder.mkdir(exist_ok=True)
    env = environment(settings["bin_dirs"], settings["threads"])
    selected = SPECS if required is None else dict.fromkeys(required)
    tools = {k: detect(k, env, folder, settings["backend"]) for k in selected}
    missing = {name: [k for k in keys if tools[k]["state"] != "ready"]
               for name, keys in REQUIRES.items() if set(keys) <= tools.keys()}
    return dict(backend=settings["backend"], platform=platform.system(), release=platform.release(),
                python=platform.python_version(), capacity=capacity(folder), tools=tools,
                missing=missing, install=INSTALL, status="preflight_only")


def check_ssh_load(settings):
    if __package__:
        from .admission import capacity_guard
    else:
        from admission import capacity_guard
    return capacity_guard(settings["load_guard_ratio"], settings["threads"])


class Recorder:
    """External commands use a private working directory, direct argv and unmodified logs."""

    def __init__(self, root, settings, report, notify, cancelled):
        self.root, self.inputs, self.out = root, root / "inputs", root / "outputs"
        self.log = root / "logs"
        self.out.mkdir(exist_ok=True)
        self.log.mkdir(exist_ok=True)
        self.settings, self.tools = settings, report["tools"]
        self.notify, self.cancelled = notify, cancelled
        self.env = environment(settings["bin_dirs"], settings["threads"])
        self.commands = []
        self.seed, self.threads = settings["seed"], settings["threads"]
        self.stats = {}
        self.verified = set()

    def run(self, key, args, *, cwd=None, output=None, expect=(), seed=None, timeout=7200):
        need(not self.cancelled(), "Cancelled / 任务已停止")
        cwd = cwd or self.out
        tool = self.tools[key]
        need(tool["state"] == "ready", f"{key}: {tool['repair']}")
        if key not in self.verified:
            need(hash_file(Path(tool["path"])) == tool["sha256"], f"{key} changed after preflight")
            self.verified.add(key)
        args = [tool["path"], *(str(a) for a in args)]
        label = f"{len(self.commands)+1:03d}_{key}"
        self.notify(label)
        log = self.log / (label + ".stderr")
        stdout = output if output is not None else self.log / (label + ".stdout")
        start = time.monotonic()
        rec = dict(tool=key, version=tool["version"], sha256=tool["sha256"],
                   binary_sha256=tool.get("binary_sha256",tool["sha256"]), argv=args, cwd=cwd.relative_to(self.root).as_posix(),
                   seed=seed, stdout=stdout.relative_to(self.root).as_posix(),
                   stderr=log.relative_to(self.root).as_posix(), unix_time=time.time(), exit=None)
        if self.settings.get("backend") == "ssh":
            rec["admission"] = check_ssh_load(self.settings)
        self.commands.append(rec)
        try:
            with stdout.open("wb") as dest, log.open("wb") as errors:
                proc = subprocess.Popen(args, cwd=cwd, env=self.env, stdout=dest, stderr=errors, shell=False,
                                        stdin=subprocess.DEVNULL, start_new_session=os.name != "nt",
                                        creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
                try:
                    while proc.poll() is None:
                        need(not self.cancelled(), "Cancelled / 任务已停止")
                        need(time.monotonic() - start < timeout, f"{key} timeout / 外部程序超时")
                        try:
                            proc.wait(.25)
                        except subprocess.TimeoutExpired:
                            pass
                finally:
                    if proc.poll() is None:
                        try:
                            if os.name == "nt":
                                proc.kill()
                            else:
                                os.killpg(proc.pid, signal.SIGKILL)
                        except ProcessLookupError:
                            pass
                        proc.wait()
                    rec["exit"] = proc.returncode
            if proc.returncode:
                with log.open("rb") as stream:
                    stream.seek(max(0, log.stat().st_size - 700))
                    tail = stream.read().decode("utf-8", "replace")
                raise RuntimeError(f"{key} exit {proc.returncode}. See {label} logs. {tail}")
            for filename in expect:
                f = cwd / filename
                need(f.is_file() and not f.is_symlink() and f.stat().st_size > 0, f"{key}: missing {filename}")
        finally:
            rec["seconds"] = round(time.monotonic() - start, 4)
            save(self.root / "commands.json", self.commands)
