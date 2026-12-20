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
    from .tools import REQUIRES, Recorder, hash_file, inventory, need, save
else:
    from family import family
    from species import species
    from tools import REQUIRES, Recorder, hash_file, inventory, need, save


def fingerprints(folder):
    return {p.relative_to(folder).as_posix(): hash_file(p) for p in sorted(folder.rglob("*"))
            if p.is_file() and not p.is_symlink()}


def execute(root, settings, notify, cancelled):
    probe = settings["task"] == "preflight"
    rec = None
    state = dict(status="failed", settings=settings, started=time.time(), stage="preflight")
    files = fingerprints(root / "inputs")
    try:
        notify("preflight")
        preflight = inventory(root / "probe", settings)
        save(root / "preflight.json", preflight)
        if not probe:
            need(files and files == settings["inputs"], "Input SHA-256 mismatch / 输入校验未通过")
            rec = Recorder(root, settings, preflight, notify, cancelled)
            task = settings["task"]
            absent = preflight["missing"][task]
            need(not absent, "Unavailable tools / 工具缺失或版本未核实 " + ", ".join(absent) +
                 ". Open Tool Preflight to repair and retest / 请到工具预检修复后重新检查")
            state["stage"] = task
            (family if task.startswith("family") else species)(rec)
            used = {c["tool"] for c in rec.commands if c["exit"] == 0}
            need(set(REQUIRES[task]) - {"fastme", "mcl", "diamond" if task in ("orthology", "species") else ""} <= used,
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
