"""Standard-library execution entry for native, WSL and SSH. No code is read from a project."""
from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import time
import traceback
import zipfile

if __package__:
    from .family import family
    from .species import species
    from .tools import REQUIRES, Recorder, check_ssh_load, dependency_group, hash_file, inventory, need, preparation_request, save
else:
    from family import family
    from species import species
    from tools import REQUIRES, Recorder, check_ssh_load, dependency_group, hash_file, inventory, need, preparation_request, save


def fingerprints(folder):
    return {p.relative_to(folder).as_posix(): hash_file(p) for p in sorted(folder.rglob("*"))
            if p.is_file() and not p.is_symlink()}


def execute(root, settings, notify, cancelled):
    if preparation_request(settings):
        if __package__:
            from .b4_streams import execute_b4
        else:
            from b4_streams import execute_b4
        return execute_b4(root, settings, notify, cancelled)
    probe = settings["task"] == "preflight"
    rec = None
    state = dict(status="failed", settings=settings, started=time.time(), stage="preflight")
    files = fingerprints(root / "inputs")
    try:
        if settings["task"] in {"micro","sv"}:
            need(settings["backend"]=="native" and files and files==settings["inputs"], "Check local inputs")
            if settings["task"]=="sv":
                from .sv_analysis import analyze
                notify("sv_intervals")
            else:
                from .microsynteny import micro as analyze
                notify("neighborhoods")
            state["stage"]="analysis"
            state["stats"]=analyze(root, settings, cancelled)
            need(files==fingerprints(root / "inputs"), "An input changed during analysis")
            state["status"]="complete"
            return state
        notify("preflight")
        preflight = inventory(root / "probe", settings)
        if settings["backend"] == "ssh":
            try:
                preflight["admission"] = check_ssh_load(settings)
            except (ValueError, OSError, AttributeError) as exc:
                preflight["admission_error"] = str(exc)
        save(root / "preflight.json", preflight)
        if not probe:
            need("admission_error" not in preflight, preflight.get("admission_error", "Server busy"))
        if settings["task"] == "depth_extract":
            cap = preflight["capacity"]
            streamed = sum(settings.get("depth_streams", {}).values())
            need(cap["writable"] and (cap["disk"] or 0) >= settings["required_free_bytes"] - streamed,
                 "Insufficient space for depth calculation / 读深计算可用空间不足")
            need((cap["cpus"] or 0) >= settings["threads"] and
                 (cap["available"] is None or cap["available"] >= settings["required_ram_bytes"]),
                 "Check depth CPU and memory requirements / 核对读深任务所需 CPU 和内存")
        if not probe:
            need(files and files == settings["inputs"], "Input SHA-256 mismatch / 输入校验未通过")
            rec = Recorder(root, settings, preflight, notify, cancelled)
            task = settings["task"]
            dependencies = dependency_group(settings)
            absent = preflight["missing"][dependencies]
            need(not absent, "Unavailable tools / 工具缺失或版本未核实 " + ", ".join(absent) +
                 ". Open Tool Preflight to repair and retest / 请到工具预检修复后重新检查 " +
                 " ".join(preflight["tools"][t].get("repair","") for t in absent))
            state["stage"] = task
            if task=="haplotype":
                if __package__:
                    from .hap_alignment import align_loci
                else:
                    from hap_alignment import align_loci
                align_loci(rec)
            elif task == "absence" and dependencies != "absence":
                if __package__:
                    from .miniprot_search import search
                else:
                    from miniprot_search import search
                search(rec)
            elif task == "depth_extract":
                if __package__:
                    from .depth_extract import extract
                else:
                    from depth_extract import extract
                extract(rec)
            elif task=="absence":
                if __package__:
                    from .locus_search import search
                else:
                    from locus_search import search
                search(rec)
            else:
                (family if task.startswith("family") else species)(rec)
            used = {c["tool"] for c in rec.commands if c["exit"] == 0}
            need(set(REQUIRES[dependencies]) - {"fastme", "mcl", "diamond" if task in ("orthology", "species") else ""} <= used,
                 "Incomplete command record")
            need(files == fingerprints(root / "inputs"), "An input changed during execution")
        state.update(status="complete", stage="preflight" if probe else "analysis")
    except Exception as exc:
        state.update(status="cancelled" if cancelled() else "failed", error=str(exc)[:1800])
        (root / "traceback.log").write_text(traceback.format_exc(), encoding="utf-8")
    finally:
        if rec is not None:
            state["stats"] = rec.stats
            save(root / "commands.json", rec.commands)
        state["seconds"] = time.time() - state["started"]
        save(root / "run.json", state)
    return state


def transport(work):
    """Return only results to the desktop. Original inputs stay there for the final archive."""
    settings = json.loads((work / "settings.json").read_bytes())

    def notify(stage):
        print("PF_STAGE " + stage, file=sys.stderr, flush=True)

    import select
    def cancelled():
        # The parent keeps stdin open for the lifetime of a job. EOF also stops abandoned tasks.
        return bool(select.select([0], [], [], 0)[0])
    execute(work, settings, notify, cancelled)
    with zipfile.ZipFile(sys.stdout.buffer, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=3) as z:
        for f in sorted(work.rglob("*")):
            rel = f.relative_to(work)
            if rel.parts[0] in {"inputs", "settings.json", "STOP", "trace-bin"} or not f.is_file() or f.is_symlink():
                continue
            z.write(f, rel.as_posix())
