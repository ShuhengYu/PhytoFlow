"""Offline WGDI family plan. A scheduler may dispatch numbered pairs in separate jobs.

This file and run_analysis.py are supplied by the installed PhytoFlow application.
Only execute a trusted kit. The desktop importer never executes files in a ZIP.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FORMATS = ("wgdi", "bed6", "gff3-gene", "gff3-cds", "gff3-protein")
MAX_SERIES = 48
MAX_PLAN = 48 * 49 // 2  # including the diagonal
MIB = 1024 * 1024


def ensure(ok, why):
    if not ok:
        raise ValueError(why)


def publish(stage, final):
    """Publish a completed result on the same filesystem, without clobbering earlier runs."""
    for delay in (0, 0.05, 0.15, 0.35, 0.65):
        if delay:
            time.sleep(delay)
        ensure(not final.exists() and not final.is_symlink(), "Output already exists; verify it before reuse.")
        try:
            stage.rename(final)
            return
        except PermissionError as exc:
            if getattr(exc, "winerror", None) not in (5, 32, 33) or delay == 0.65:
                raise


def encode(v):
    return (json.dumps(v, indent=2, ensure_ascii=False, sort_keys=True, allow_nan=False) + "\n").encode()


def checksum(raw):
    return sha256(raw).hexdigest()


@lru_cache(maxsize=1024)
def _checksum(path, size, changed):
    h = sha256()
    with path.open("rb") as f:
        for part in iter(lambda: f.read(MIB), b""):
            h.update(part)
    return h.hexdigest()


def digest(path):
    info = path.stat()
    ensure(path.is_file() and not path.is_symlink() and info.st_size > 0, "Invalid file: " + str(path))
    return _checksum(path, info.st_size, info.st_mtime_ns)


def valid_species_id(t):
    return (
        isinstance(t, str)
        and re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]{0,27}", t)
        and not t.endswith(".")
        and not re.fullmatch(r"(?i:CON|NUL|AUX|PRN|COM[0-9]|LPT[0-9])", t.split(".")[0])
    )


def validated(p):
    ensure(p.get("schema") == "phytoflow.family-plan/1", "Expected plan.json.")
    ensure(p.get("ks") in ("none", "self", "all"), "Select Ks scope.")
    inside, outside = p["ingroup"], p["outgroups"]
    names = inside + outside
    ensure(1 <= len(inside) and 2 <= len(names) <= 48, "Choose 2–48 species, including at least one focal species.")
    ensure(
        all(valid_species_id(t) for t in names),
        "Use short IDs of up to 28 letters, digits, periods, hyphens and underscores.",
    )
    ensure(len({x.casefold() for x in names}) == len(names), "Duplicate or overlapping species IDs.")
    ensure(all(x.casefold() != "pairs" for x in names), "The directory name pairs is reserved.")
    ensure(
        set(p["formats"]) == set(names) and all(t in FORMATS for t in p["formats"].values()),
        "Check annotation formats.",
    )
    seen = set()
    ensure(1 <= len(p["pairs"]) <= MAX_PLAN, "Select 1–1176 comparisons.")
    for a, b in p["pairs"]:
        ensure(a in names and b in names and frozenset((a, b)) not in seen, "Invalid or reciprocal pair.")
        seen.add(frozenset((a, b)))
    ensure(set(names) == set().union(*seen), "Each listed species needs at least one comparison.")
    ensure(
        not p.get("reference") or any(p["reference"] in pair and len(pair) > 1 for pair in seen),
        "A reference needs a cross-species comparison.",
    )
    return p


def source(folder, name, required=False, compressed=False):
    paths = [folder / name]
    if compressed:
        paths.append(folder / (name + ".gz"))
    files = [path for path in paths if path.is_file()]
    ensure(len(files) <= 1, f"Choose a single input (plain or gzip): {folder / name}")
    ensure(files or not required, f"Missing input: {folder / name}")
    if files:
        path = files[0]
        ensure(
            not folder.is_symlink() and not path.is_symlink() and path.stat().st_size > 0, f"Invalid input: {path}"
        )
        return path


def configure(base, plan, i):
    a, b = plan["pairs"][i - 1]
    fmt = plan["formats"]
    params = dict(plan["parameters"], self=a == b, format_a=fmt[a], format_b=fmt[b])
    body = {"engine": "wgdi", "parameters": params}
    pair = base / "pairs" / f"{i:02d}"
    inputs = {}
    for k in ("hits.tsv", "pairs.ks"):
        f = source(pair, k)
        if f:
            inputs[k] = f
    calculate = plan["ks"] == "all" or plan["ks"] == "self" and a == b
    ensure(calculate or "pairs.ks" not in inputs, f"Pair {i}: Ks disabled but a pairs.ks file was supplied.")
    need_cds = calculate and "pairs.ks" not in inputs
    if params.get("ks_limit"):
        ensure("pairs.ks" not in inputs, f"Pair {i}: block sampling requires new Ks.")
        if calculate:
            body["selection"] = {"sample_taxa": [a, b]}
        else:
            params["ks_limit"] = 0
    for side, sp in (("a", a), ("b", b)):
        if side == "b" and a == b:
            continue
        folder = base / sp
        inputs[side + ".gff"] = source(folder, "genes.gff", True, True)
        for key in ("seqids", "lens"):
            f = source(folder, key)
            if f:
                inputs[side + "." + key] = f
        dest = "all" if side == "a" else "b"
        if "hits.tsv" not in inputs or need_cds:
            inputs[dest + ".pep"] = source(folder, "proteins.fa", True, True)
        if need_cds:
            inputs[dest + ".cds"] = source(folder, "cds.fa", True, True)
    return body, inputs


def programs(task, supplied):
    required = {"wgdi"}
    if "hits.tsv" not in supplied:
        required.update(["diamond"] if task["parameters"]["search"] == "diamond" else ["makeblastdb", "blastp"])
    if "all.cds" in supplied:
        required.update(["pal2nal.pl", "mafft", "yn00"])
    return required


@lru_cache(maxsize=16)
def _version(script, path, signature):
    # Called only for an explicit --run/--pair. Never launch a program on collection.
    return json.loads(
        subprocess.check_output(
            [sys.executable, "-I", str(script), "--wgdi-version"], stdin=subprocess.DEVNULL, timeout=120
        )
    )


def check_reuse(script, names, info):
    saved = info.get("toolchain")
    ensure(saved, "Legacy receipt. Use --collect to read it or a new directory for a fresh run.")
    search = os.environ.get("PATH", "")
    extra = os.environ.get("PHYTOFLOW_TOOLS_BIN")
    if extra and os.path.isabs(extra):
        search = extra + os.pathsep + search
    # All names come from the fixed requirements above, never from a saved job.
    current = {"python": sys.version.split()[0]}
    for name in sorted(names):
        binary = shutil.which(name, path=search)
        ensure(binary, f"Missing {name}. For offline reading use --collect.")
        current[name] = digest(Path(binary).resolve(strict=True))
    for name in current:
        ensure(current[name] == saved.get(name), f"Changed {name}. Use a new directory or --collect.")
    version = _version(script, search, current["wgdi"])
    ensure(
        version and version != "unknown" and version == info["stats"].get("wgdi"),
        "WGDI version changed or unavailable. Use a new directory or --collect.",
    )


def consistent_tools(records):
    """Compare the shared programs only. Precomputed hits legitimately need fewer tools."""
    known = {}
    for record in records:
        tools = record.get("toolchain") or {}
        for key, value in {
            **tools,
            "fingerprinted": bool(tools),
            "WGDI version": record.get("stats", {}).get("wgdi"),
        }.items():
            ensure(
                known.setdefault(key, value) == value,
                f"Different environments ({key}). Collect matching jobs separately with --pick.",
            )


def run_pair(home, plan, index, mode):
    a, b = plan["pairs"][index - 1]
    body, inputs = configure(home / "inputs", plan, index)
    script = home / "run_analysis.py"
    hashes = {k: digest(v) for k, v in inputs.items()}
    key = checksum(encode([a, b, body, hashes, digest(script)]))
    print(f"[{index:02d}] {a} x {b}   {key[:12]}", flush=True)
    if mode == "check":
        return None
    folder = home / "runs" / f"{index:02d}_{a}_{b}_{key[:16]}"
    reuse = folder.exists()
    if not reuse:
        ensure(mode == "run", "Missing job for current inputs. Run this pair first.")
        # A competing scheduler can never start the same pair in the same directory.
        folder.mkdir(parents=True, mode=0o700)
        (folder / "task.json").write_bytes(encode(body))
        (folder / "inputs").mkdir()
        for k, path in inputs.items():
            shutil.copyfile(path, folder / "inputs" / k)
        with (folder / "run.log").open("xb") as log:
            proc = subprocess.run(
                [sys.executable, "-I", "-u", str(script)],
                cwd=folder,
                stdin=subprocess.DEVNULL,
                stdout=log,
                stderr=log,
            )
        ensure(not proc.returncode, "Check run.log and analysis.log in " + folder.name)
    end = folder / "terminal.json"
    ensure(end.is_file(), "Unconfirmed or running job. Inspect " + folder.name + ". Do not resubmit.")
    status = json.loads(end.read_bytes())
    ensure(status["status"] == "completed", "Inspect the saved job in " + folder.name + " before retrying.")
    archive = folder / "results.zip"
    ensure(
        digest(archive) == status["sha256"] and archive.stat().st_size == status["bytes"], "Result digest mismatch."
    )
    with zipfile.ZipFile(archive) as z:
        info = json.loads(z.read("result.json"))
    ensure(
        info["engine"] == "wgdi"
        and info["inputs"] == hashes
        and all(info["parameters"].get(k) == v for k, v in body["parameters"].items()),
        "Results differ from current inputs or settings.",
    )
    expected = programs(body, inputs)
    if info.get("toolchain"):
        ensure(set(info["toolchain"]) == expected | {"python"}, "Incomplete tool fingerprints.")
    if mode == "run" and reuse:
        check_reuse(script, expected, info)
    print(f"     Verified {info['stats']['blocks']} blocks. {archive.relative_to(home)}", flush=True)
    return a, b, info, archive


def _artifacts(a, b, info, compact, coordinates):
    members = dict(lens1="a.lens", lens2="b.lens", blocks="blockinfo.csv" if compact else "blocks.collinearity")
    if coordinates:
        ensure(not compact, "Use --coordinates without --compact.")
        members["gff1"] = "a.gff"
        if a != b:
            members["gff2"] = "b.gff"
    if not compact and "pairs.ks" in info["outputs"]:
        members["ks"] = "pairs.ks"
    if info["parameters"].get("ks_limit"):
        ensure(not compact, "Sampled Ks requires the original blocks. Use --collect without --compact.")
        members["ks_sample"] = "sample.json"
    return members


def _labels(raw, tips):
    """A treeless slice cannot carry a species table with additional tips."""
    rows = []
    for line in raw.decode("utf-8-sig").splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = line.split("\t") if "\t" in line else line.split()
        ensure(len(parts) == 2, "Expected two columns in species.tsv.")
        name, value = map(str.strip, parts)
        if not rows and name in ("id", "species") and value == "label":
            continue
        if name in tips:
            rows.append(line)
    return ("\n".join(rows) + "\n").encode("utf8") if rows else b""


def collect(home, plan, finished, compact=False, *, overlays=None, coordinates=False, numbers=None, scope=""):
    """A small, checksummed data-only bundle. Never copy scripts, FASTA or credentials."""
    project = dict(name=plan["name"], pairs=[], receipts=[])
    view = dict(outgroups=plan["outgroups"], reference=plan.get("reference", ""))
    if scope:
        project["scope"] = scope
    tips = {t for a, b, _, _ in finished for t in (a, b)}
    partial = len(finished) < len(plan["pairs"])
    if partial and not any(a != b and view["reference"] in (a, b) for a, b, _, _ in finished):
        view["reference"] = ""
    ensure(0 < len(finished) <= MAX_SERIES, "Collect 1–48 comparisons in a desktop project.")
    if numbers is None:
        numbers = range(1, len(finished) + 1)
    ensure(len(numbers) == len(finished), "Mismatched job numbers.")
    slots, ids = {}, {}
    total = 0
    with tempfile.TemporaryDirectory(dir=home) as temp:
        out = Path(temp) / "family.zip"
        with zipfile.ZipFile(out, "x", zipfile.ZIP_DEFLATED) as dest:

            def store(name, raw, expected=None):
                nonlocal total
                d = checksum(raw)
                ensure(expected is None or d == expected, "Output digest mismatch.")
                if d in ids:
                    return ids[d]
                total += len(raw)
                ensure(
                    0 < len(raw) <= 48 * MIB and total <= 96 * MIB,
                    "Large study. Try --collect --compact, or split the plan into smaller taxon sets.",
                )
                ensure(len(slots) < 300, "More than 300 input slots. Split the project or use --compact.")
                key = f"input_{len(slots) + 1:03d}.txt"
                dest.writestr("inputs/" + key, raw)
                slots[key] = dict(filename=name, sha256=d)
                ids[d] = key
                return key

            for key, file in (("tree", "tree.nwk"), ("species", "species.tsv")):
                path = source(home / "inputs", file)
                if path:
                    ensure(path.stat().st_size < 2 * MIB, "Oversized tree or species table.")
                    raw = path.read_bytes()
                    if key == "species" and partial and not project.get("tree"):
                        raw = _labels(raw, tips)
                    if raw:
                        project[key] = store(file, raw)
            if partial and not project.get("tree"):
                view["outgroups"] = [t for t in plan["outgroups"] if t in tips]
            for index, (a, b, info, archive) in zip(numbers, finished):
                ensure(tuple(plan["pairs"][index - 1]) == (a, b), "Mismatched plan row.")
                pair = dict(
                    left=a,
                    right=b,
                    name=a + " × " + b,
                    method="blockinfo" if compact else info["parameters"]["method"],
                )
                members = _artifacts(a, b, info, compact, coordinates)
                receipt = {}
                with zipfile.ZipFile(archive) as z:
                    for kind, name in members.items():
                        entry = z.getinfo("outputs/" + name)
                        ensure(entry.file_size <= 48 * MIB, "Input too large. Try --collect --compact.")
                        receipt[kind] = info["outputs"][name]
                        pair[kind] = store(f"{index:02d}_{a}_{b}.{name}", z.read(entry), receipt[kind])
                if overlays and index in overlays:
                    ensure(not compact and "ks" not in pair, "Expected a structural result without prior Ks.")
                    estimates, meta = overlays[index]
                    pair["ks"] = store(f"{index:02d}_{a}_{b}.pairs.ks", estimates)
                    pair["ks_sample"] = store(f"{index:02d}_{a}_{b}.sample.json", meta)
                project["pairs"].append(pair)
                project["receipts"].append(
                    dict(
                        engine="wgdi",
                        toolchain=info.get("toolchain", {}),
                        parameters=info["parameters"],
                        stats=info["stats"],
                        notes=info["notes"],
                        outputs=receipt,
                        job_sha256=digest(archive),
                    )
                )
            meta = encode(
                dict(
                    schema="phytoflow.family-results/1",
                    simulated=bool(plan.get("simulated", False)),
                    project=project,
                    view=view,
                    sources=slots,
                )
            )
            dest.writestr("project.json", meta)
            dest.writestr("project.sha256", checksum(meta))
        result = home / ("PhytoFlow_Family_" + checksum(meta)[:12] + ".zip")
        if result.exists():
            ensure(not result.is_symlink(), "Output path may not be a symbolic link.")
            with zipfile.ZipFile(result) as prior:
                ensure(
                    prior.read("project.json") == meta and prior.testzip() is None, "Inspect previous output first."
                )
                for name, slot in slots.items():
                    ensure(checksum(prior.read("inputs/" + name)) == slot["sha256"], "Existing study differs.")
        else:
            publish(out, result)
    return result


def partitions(home, jobs, compact=False, coordinates=False, overlays=None, max_pairs=MAX_SERIES, max_mib=96):
    """Plan desktop-sized volumes without reading every large dataset into RAM.

    Use the original number of anchors as a conservative upper bound before
    mirror removal. Track uncompressed source sizes by digest, just as collect
    does, so a reference GFF shared across comparisons is counted only once.
    """
    ensure(1 <= max_pairs <= MAX_SERIES and 1 <= max_mib <= 96, "Choose 1–48 pairs and 1–96 MiB per volume.")
    fixed = {}
    for filename in ("tree.nwk", "species.tsv"):
        f = source(home / "inputs", filename)
        if f:
            ensure(f.stat().st_size < 2 * MIB, "Oversized tree or species table.")
            fixed[digest(f)] = f.stat().st_size
    volumes = []
    group = []
    sizes = fixed.copy()
    anchors = 0
    for number, (a, b, info, archive) in jobs.items():
        parts = {}
        with zipfile.ZipFile(archive) as z:
            for name in _artifacts(a, b, info, compact, coordinates).values():
                length = z.getinfo("outputs/" + name).file_size
                parts[info["outputs"][name]] = length
        if overlays and number in overlays:
            ensure(not compact and "pairs.ks" not in info["outputs"], "Extensions need original structural runs.")
            for raw in overlays[number]:
                parts[checksum(raw)] = len(raw)
        count = info["stats"].get("anchor_rows")
        ensure(
            type(count) is int and 0 < count <= 500000 and 0 < info["stats"]["blocks"] <= 40000,
            f"Pair {number} has missing or oversized WGDI statistics. Inspect the original run.",
        )
        ensure(
            all(0 < k <= 48 * MIB for k in parts.values()), f"Pair {number} exceeds the 48 MiB single-file limit."
        )
        limit = max_mib * MIB
        ensure(sum((fixed | parts).values()) <= limit, f"Pair {number} exceeds the per-volume size budget.")
        combined = sizes | parts
        if group and (
            len(group) >= max_pairs
            or anchors + count > 1000000
            or len(combined) > 300
            or sum(combined.values()) > limit
        ):
            volumes.append(group)
            group = []
            anchors = 0
            combined = fixed | parts
        group.append(number)
        sizes = combined
        anchors += count
    ensure(group, "No completed comparisons selected.")
    return volumes + [group]


def collect_volumes(
    home, plan, jobs, compact=False, *, overlays=None, coordinates=False, max_pairs=MAX_SERIES, max_mib=96
):
    """Write separate, independently verifiable desktop projects and a coverage index."""
    consistent_tools(job[2] for job in jobs.values())
    volumes = partitions(home, jobs, compact, coordinates, overlays, max_pairs, max_mib)
    results = []
    listing = []
    count = len(plan["pairs"])
    for part, numbers in enumerate(volumes, 1):
        info = (
            (
                f"WGDI subset · {len(numbers)} of {count} planned runs · part {part}/{len(volumes)}. "
                "Unlisted comparisons are unavailable here."
            )
            if len(numbers) < count
            else ""
        )
        dest = collect(
            home,
            plan,
            [jobs[i] for i in numbers],
            compact,
            overlays=overlays,
            coordinates=coordinates,
            numbers=numbers,
            scope=info,
        )
        results.append(dest)
        sha = digest(dest)
        print("Open in PhytoFlow · Genome evolution:", dest.name, flush=True)
        for i in numbers:
            a, b, meta, path = jobs[i]
            stats = meta["stats"]
            listing.append(
                [
                    i,
                    a,
                    b,
                    int(a in plan["outgroups"]),
                    int(b in plan["outgroups"]),
                    stats["blocks"],
                    stats["anchor_rows"],
                    digest(path),
                    part,
                    dest.name,
                    sha,
                ]
            )
    if len(volumes) > 1 or len(jobs) < count:
        with tempfile.TemporaryDirectory(dir=home) as tmp:
            stage = Path(tmp) / "index.tsv"
            with stage.open("w", encoding="utf-8-sig", newline="") as f:
                table = csv.writer(f, delimiter="\t", lineterminator="\n")
                table.writerow(
                    [
                        "plan_row",
                        "left",
                        "right",
                        "outgroup_left",
                        "outgroup_right",
                        "raw_blocks",
                        "raw_anchors",
                        "job_sha256",
                        "part",
                        "project",
                        "project_sha256",
                    ]
                )
                table.writerows(listing)
            sha = digest(stage)
            path = home / ("PhytoFlow_index_" + sha[:12] + ".tsv")
            if path.exists():
                ensure(digest(path) == sha, "Existing index differs.")
            else:
                publish(stage, path)
        print(f"{len(jobs)} of {count} plan rows in {len(results)} projects. Index: {path.name}", flush=True)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--check", action="store_true", help="Verify paths and hash inputs without running a search")
    modes.add_argument(
        "--run", action="store_true", help="Run or reuse each verified pair sequentially, then collect"
    )
    modes.add_argument("--pair", type=int, help="Run or reuse one 1-based pair, e.g. in a scheduler array")
    modes.add_argument(
        "--collect", action="store_true", help="Collect only verified runs, splitting at desktop limits"
    )
    parser.add_argument("--pick", type=int, nargs="+", help="With --collect, use these plan row numbers only")
    parser.add_argument("--max-pairs", type=int, default=MAX_SERIES, help="Comparisons per volume (1–48)")
    parser.add_argument("--max-mib", type=int, default=96, help="Source MiB per volume (1–96)")
    parser.add_argument("--compact", action="store_true", help="Use BlockInfo in place of gene IDs and pair tables")
    parser.add_argument(
        "--coordinates", action="store_true", help="Include the normalized WGDI GFF tables for member mapping"
    )
    args = parser.parse_args()
    os.umask(0o077)
    plan = validated(json.loads((ROOT / "plan.json").read_bytes()))
    indexes = range(1, len(plan["pairs"]) + 1)
    ensure(not args.compact or not args.coordinates, "Use --coordinates without --compact.")
    ensure(1 <= args.max_mib <= 96 and 1 <= args.max_pairs <= MAX_SERIES, "Invalid volume limits.")
    if args.pick:
        ensure(
            args.collect and len(args.pick) == len(set(args.pick)) and set(args.pick) <= set(indexes),
            "Use --collect --pick with unique plan row numbers.",
        )
        indexes = args.pick
    if args.pair is not None:
        ensure(args.pair in indexes, "Invalid comparison index.")
        indexes = [args.pair]
    if args.check or args.run or args.collect:
        if (ROOT / "inputs" / "tree.nwk").is_file():
            ensure(len(plan["ingroup"]) >= 2, "An optional species tree requires at least two ingroup taxa.")
    if args.check:
        available = json.loads(
            subprocess.check_output([sys.executable, "-I", str(ROOT / "run_analysis.py"), "--check"])
        )
        print(json.dumps(available))
        required = {"wgdi"}
        for i in indexes:
            spec, supplied = configure(ROOT / "inputs", plan, i)
            required.update(programs(spec, supplied))
        absent = sorted(k for k in required if not available.get(k))
        ensure(not absent, "Missing tools for this plan: " + ", ".join(absent))
    mode = "check" if args.check else "collect" if args.collect else "run"
    if args.run:
        for i in indexes:
            configure(ROOT / "inputs", plan, i)
    jobs = {}
    for index in indexes:
        ensure(not (ROOT / "STOP").exists() or mode != "run", "Stopped before the next pair.")
        jobs[index] = run_pair(ROOT, plan, index, mode)
    if args.collect or args.run:
        collect_volumes(
            ROOT,
            plan,
            jobs,
            args.compact,
            coordinates=args.coordinates,
            max_pairs=args.max_pairs,
            max_mib=args.max_mib,
        )


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, zipfile.BadZipFile) as e:
        sys.exit(str(e))
