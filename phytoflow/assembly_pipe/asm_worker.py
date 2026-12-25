"""Trusted standard-library worker, launched from the installed assembly kit."""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
import time
import traceback
import zipfile
from contextlib import ExitStack
from pathlib import Path

if __package__:
    from phytoflow.comparative import admission
    from phytoflow.comparative.tools import REQUIRES, SPECS, Recorder, environment, hash_file, inventory, need, save
    from . import asm_analysis
else:
    import admission
    import asm_analysis
    from tools import REQUIRES, SPECS, Recorder, environment, hash_file, inventory, need, save

GIB = 1024**3
INSTALL = ("From the job root's parent directory, create an isolated environment and stage a BUSCO lineage. "
           "在任务根目录的上一级准备独立环境和离线谱系。安装示例 "
           'micromamba create -p "$PWD/envs/phytoflow_asm" --override-channels '
           "-c conda-forge -c bioconda --strict-channel-priority quast busco miniprot hmmer minimap2 liftoff hifiasm")


def required(settings):
    groups = ["asm_qc"]
    if settings["task"] == "asm_hifi":
        groups.insert(0, "asm_hifi")
    if settings["liftoff"]:
        groups.append("asm_liftoff")
    return list(dict.fromkeys(k for group in groups for k in REQUIRES[group]))


def _environment(base, settings):
    # Version probes, plotting libraries and all tool-created temp files remain here.
    need(type(settings["threads"]) is int and 1 <= settings["threads"] <= 8,
         "Use 1–8 assembly threads / 组装线程数须在 1 至 8 之间")
    pin = os.environ.get("PF_PIN_CPUS")
    os.umask(0o077)
    os.chdir(base)
    temp = base / "tmp"
    temp.mkdir(mode=0o700, exist_ok=True)
    tempfile.tempdir = str(temp)
    os.environ.clear()
    os.environ.update(PATH="/usr/local/bin:/usr/bin:/bin", HOME=str(base), PWD=str(base), TMPDIR=str(temp),
                      TMP=str(temp), TEMP=str(temp), LC_ALL="C", LANG="C", PYTHONUTF8="1",
                      PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1",
                      XDG_CACHE_HOME=str(temp), XDG_CONFIG_HOME=str(temp), MPLCONFIGDIR=str(temp / "mpl"),
                      OMP_NUM_THREADS=str(settings["threads"]), OPENBLAS_NUM_THREADS="1",
                      MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1", BLIS_NUM_THREADS="1")
    need(os.getpriority(os.PRIO_PROCESS, 0) >= 10, "Assembly needs nice -n 10 / 组装作业需降低优先级")
    return pin


def _requested_cpus(pin, threads):
    """Read the node administrator's opt-in without changing the process mask."""
    if pin is None:
        return []
    need(len(pin) <= 4096 and re.fullmatch(r"(?:0|[1-9][0-9]{0,6})(?:,(?:0|[1-9][0-9]{0,6}))*", pin),
         "Invalid PF_PIN_CPUS / 请输入用逗号分隔的 CPU 编号")
    cpus = set(map(int, pin.split(",")))
    try:
        visible = os.sched_getaffinity(0)
    except (AttributeError, OSError) as exc:
        raise ValueError("Cannot check PF_PIN_CPUS / 无法核对可用 CPU") from exc
    need(hasattr(os, "sched_setaffinity") and cpus <= visible and len(cpus) >= threads,
         "PF_PIN_CPUS unavailable or too few unique CPUs / 指定核不可用或去重后数量不足")
    return sorted(cpus)


def _apply_affinity(report):
    policy = report["cpu_affinity"]
    cpus = policy["requested"]
    if not cpus:
        return
    need(report["ready"], "Preflight blocked / 预检未通过")
    try:
        need(set(cpus) <= os.sched_getaffinity(0), "PF_PIN_CPUS no longer available / 指定 CPU 已不可用")
        os.sched_setaffinity(0, cpus)
        need(os.sched_getaffinity(0) == set(cpus), "PF_PIN_CPUS mismatch / 实际绑定核不符")
    except (AttributeError, OSError) as exc:
        raise ValueError("Cannot apply PF_PIN_CPUS / 无法应用指定核") from exc
    policy["applied"] = True


def _lineage(root, settings):
    paths = [root / "busco_downloads"]
    paths.extend(Path(d).parent / "busco_downloads" for d in settings["bin_dirs"])
    for folder in dict.fromkeys(paths):
        path = folder / "lineages" / settings["lineage"]
        if path.resolve() != path or not path.is_dir():
            continue
        cfg, hmms = path / "dataset.cfg", path / "hmms"
        need(cfg.is_file() and not cfg.is_symlink() and 0 < cfg.stat().st_size <= 1024**2
             and hmms.is_dir() and not hmms.is_symlink() and any(hmms.glob("*.hmm")),
             "Incomplete BUSCO lineage / 谱系目录需包含有效的 dataset.cfg 和 hmms/")
        names = re.findall(r"(?mi)^name\s*=\s*(\S+)", cfg.read_text(encoding="utf-8"))
        need(not names or names == [path.name], "Check BUSCO dataset name / 谱系名称与配置不一致")
        return path
    raise ValueError("Stage offline lineage / 请先准备离线谱系 busco_downloads/lineages/" + settings["lineage"])


def _lineage_digest(path):
    digest = hashlib.sha256()
    files = 0
    for f in sorted(path.rglob("*")):
        need(not f.is_symlink(), "Linked lineage file / 谱系目录内不可包含链接")
        if f.is_file():
            digest.update(f.relative_to(path).as_posix().encode() + b"\0" + hash_file(f).encode() + b"\n")
            files += 1
    return dict(files=files, sha256=digest.hexdigest())


def _check_bins(root, settings):
    if settings["backend"] == "ssh":
        allowed = (root, root.parent / "envs")
        for name in settings["bin_dirs"]:
            p = Path(name)
            need(any(p.is_relative_to(base) for base in allowed) and p.resolve() == p,
                 "SSH bin must be in the configured job root or its sibling envs / 工具目录须在任务根目录或同级 envs 中")
    for name in settings["bin_dirs"]:
        need(Path(name).is_dir(), "Check the selected Linux bin directory / 指定的工具目录不存在")


def needs_stats_opt_out(version):
    # BUSCO introduced usage reporting in 5.6. --offline controls downloads only.
    release = re.match(r"^(\d+)\.(\d+)", version)
    return not release or tuple(map(int, release.groups())) >= (5, 6)


def _busco_options(work, settings, tool):
    """Only enable supported flags. Never fall back to a network-enabled run."""
    env = environment(settings["bin_dirs"], settings["threads"])
    try:
        call = subprocess.run([tool["path"], "--help"], cwd=work / "probe", env=env,
                              stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, timeout=30)
    except (OSError, subprocess.SubprocessError) as exc:
        raise ValueError("Cannot check BUSCO options / 无法核实 BUSCO 选项") from exc
    (work / "probe" / "busco_help.log").write_bytes(call.stdout)
    flags = set(re.findall(rb"--[a-zA-Z0-9_-]+", call.stdout))
    need(call.returncode == 0 and {b"--offline", b"--miniprot", b"--download_path"} <= flags,
         "BUSCO requires offline Miniprot support / 需要支持离线 Miniprot 的 BUSCO")
    tool["opt_out"] = b"--opt-out-run-stats" in flags
    need(tool["opt_out"] or not needs_stats_opt_out(tool["version"]),
         "BUSCO telemetry opt-out unavailable / 无法核实 BUSCO 匿名统计关闭选项")


def preflight(work, settings, pin=None):
    root = work.parent.parent
    _check_bins(root, settings)
    keys = required(settings)
    probe = [*keys, "hmmsearch"]
    if "miniprot" in SPECS:
        probe.append("miniprot")
    report = inventory(work / "probe", settings, required=probe)
    report["install"] = INSTALL
    blockers = []
    report["cpu_affinity"] = dict(mode="scheduler" if pin is None else "explicit", requested=[], applied=False)
    try:
        report["cpu_affinity"]["requested"] = _requested_cpus(pin, settings["threads"])
    except ValueError as exc:
        blockers.append(str(exc))
    for k, info in report["tools"].items():
        if info["state"] != "ready":
            blockers.append(k + " · " + info["repair"])
    if report["tools"]["busco"]["state"] == "ready":
        try:
            _busco_options(work, settings, report["tools"]["busco"])
        except ValueError as exc:
            blockers.append(str(exc))
    # BUSCO requires miniprot as a child process. During modular installations
    # verify its presence even if the optional locus-review adapter is absent.
    if "miniprot" not in SPECS:
        path = shutil.which("miniprot", path=os.pathsep.join([*settings["bin_dirs"], os.environ["PATH"]]))
        if not path:
            blockers.append("BUSCO needs miniprot / 请在 BUSCO 环境安装 miniprot")
        else:
            report["miniprot_sha256"] = hash_file(Path(path))
    report["required"] = keys
    path = None
    try:
        path = _lineage(root, settings)
        report["lineage"] = dict(name=path.name, dataset_sha256=hash_file(path / "dataset.cfg"))
    except ValueError as exc:
        blockers.append(str(exc))
    cap = report["capacity"]
    budget = settings["resources"]
    if not cap["writable"] or not cap["disk"] or cap["disk"] < budget["disk_bytes"]:
        blockers.append("Check free disk space / 工作目录不可写或磁盘空间不足")
    if cap["available"] is None or cap["available"] < budget["memory_bytes"]:
        blockers.append("Check available RAM / 可用内存不足或未知")
    if not cap["cpus"] or settings["threads"] > cap["cpus"]:
        blockers.append("Reduce thread count / 请降低线程数")
    if settings["backend"] == "ssh":
        try:
            report["load"] = admission.capacity_guard(settings["load_guard_ratio"], settings["threads"])
        except ValueError as exc:
            blockers.append(str(exc))
    report.update(blockers=blockers, ready=not blockers, resources=budget)
    save(work / "preflight.json", report)
    return report, path


def probe(base):
    work = base / "job"
    settings = json.loads((work / "settings.json").read_bytes())
    pin = _environment(base, settings)
    report, _ = preflight(work, settings, pin)
    # Keep raw argv, logs and executable paths in the private run receipt.
    for info in report["tools"].values():
        for key in ("path", "argv", "banner", "error"):
            info.pop(key, None)
    return report


def _verify_inputs(work, settings):
    files = work / "inputs"
    need({p.name for p in files.iterdir()} == settings["inputs"].keys(), "Input set changed / 输入列表变更")
    for name, meta in settings["inputs"].items():
        path = files / name
        need(path.is_file() and not path.is_symlink() and path.stat().st_size == meta["bytes"]
             and hash_file(path) == meta["sha256"], "Input checksum mismatch / 输入文件摘要不符")


def _archive(work, archive, state):
    save(work / "run.json", state)
    files = [f for f in sorted(work.rglob("*")) if f.relative_to(work).parts[0] in
             {"outputs", "logs", "run.json", "commands.json", "preflight.json", "probe", "traceback.log"}
             and f.is_file() and not f.is_symlink()]
    if sum(f.stat().st_size for f in files) > GIB - 1024**2:
        state.update(status="failed", error="Result exceeds 1 GiB. Inspect remote files / 输出超过回传上限，请核对计算端结果")
        save(work / "run.json", state)
        files = [p for p in files if p.parent == work]
    partial = archive.with_suffix(".partial")
    with zipfile.ZipFile(partial, "w", zipfile.ZIP_DEFLATED, compresslevel=2) as z:
        for p in files:
            z.write(p, p.relative_to(work).as_posix())
    need(partial.stat().st_size <= GIB, "Result exceeds 1 GiB / 归档超限")
    partial.replace(archive)
    return dict(sha256=hash_file(archive), bytes=archive.stat().st_size)


def run(base):
    with ExitStack() as active:
        _run(base, active)


def _run(base, active):
    work = base / "job"
    settings = json.loads((work / "settings.json").read_bytes())
    started = time.time()
    state = dict(started=started, status="failed", stage="preflight", settings=settings, stats={})

    def notify(stage, status="running", **values):
        state["stage"] = stage
        new = base / "progress.next"
        save(new, dict(key=base.name, status=status, stage=stage, updated=time.time(), **values))
        new.replace(base / "progress.json")

    def cancelled():
        return (base / "STOP").exists()

    def guard():
        need(not cancelled(), "Cancelled / 任务已取消")
        if settings["backend"] == "ssh":
            data = admission.capacity_guard(settings["load_guard_ratio"], settings["threads"])
            state.setdefault("load_checks", []).append(dict(when=time.time(), **data))

    rec = None
    try:
        pin = _environment(base, settings)
        notify("preflight")
        if settings["backend"] == "ssh":
            active.enter_context(admission.heavy(base.parent, settings["load_guard_ratio"], settings["threads"]))
        with tempfile.TemporaryDirectory(dir=work, prefix="stage-") as folder:
            _verify_inputs(work, settings)
            report, lineage = preflight(work, settings, pin)
            need(report["ready"], " · ".join(report["blockers"]) + ". " + INSTALL)
            _apply_affinity(report)
            info = report["lineage"]
            info.update(_lineage_digest(lineage))
            save(work / "preflight.json", report)
            rec = Recorder(work, settings, report, notify, cancelled)
            asm_analysis.run(rec, Path(folder), lineage, guard)
            need(not cancelled(), "Cancelled / 任务已取消")
            used = {c["tool"] for c in rec.commands if c["exit"] == 0}
            need(set(required(settings)) <= used and all(c["exit"] == 0 for c in rec.commands),
                 "Incomplete external tool receipts / 缺少外部程序回执")
            _verify_inputs(work, settings)
            need(info["sha256"] == _lineage_digest(lineage)["sha256"], "Lineage changed / 运行中谱系发生变化")
            state["status"] = "complete"
    except Exception as exc:
        # The full traceback and raw stderr stay in the private diagnostic ZIP.
        detail = str(exc) if isinstance(exc, ValueError) else "Worker failed. Inspect diagnostic ZIP / 运行失败，请核对诊断包"
        if isinstance(exc, RuntimeError):
            detail = str(exc).split(" logs.", 1)[0] + " logs."
        state.update(status="cancelled" if cancelled() else "failed", error=detail[:1800])
        (work / "traceback.log").write_text(traceback.format_exc(), encoding="utf-8")
    if rec is not None:
        state.update(stats=rec.stats)
        save(work / "commands.json", rec.commands)
    state.update(seconds=time.time() - started, key=base.name)
    notify("archiving")
    try:
        receipt = _archive(work, base / "result.zip", state)
        notify(state["status"], status=state["status"], result=receipt)
    except Exception as exc:
        notify("archive_failed", status="failed", error=str(exc)[:300])
