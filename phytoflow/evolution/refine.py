"""Add WGDI Ks estimates after a structural screen, with restartable pair batches.

Only run the scripts from the PhytoFlow installation or a trusted job kit.
The job plan must keep its original settings. Existing structural results stay intact.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Event

if __package__:
    from . import family_cli as batch
    from . import markers, worker
else:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import build_markers as markers
    import run_analysis as worker
    import run_family as batch

ensure = batch.ensure
BATCH_SIZE = 384
HEADER = b"id1\tid2\tka_NG86\tks_NG86\tka_YN00\tks_YN00"
CONFIG = """[ks]
cds_file = all.cds
pep_file = all.pep
align_software = mafft
pairs_file = targets.tsv
ks_file = pairs.ks
mafft_path = mafft
yn00_path = yn00
"""


def software():
    """Collect version and file identifiers without embedding executable paths."""
    tools = {}
    for name in ("wgdi", "mafft", "pal2nal.pl", "yn00"):
        path = shutil.which(name)
        ensure(path, "Missing tool on PATH: " + name)
        tools[name] = batch.digest(Path(path).resolve())
    version = subprocess.run(
        [shutil.which("wgdi"), "-v"],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=True,
        timeout=120,
        stdin=subprocess.DEVNULL,
    )
    tools["version"] = version.stdout.decode("utf8", "replace").strip().splitlines()[-1][:80]
    return tools


_publish = batch.publish


def row_map(raw, targets):
    """Account for each target once, including WGDI's unestimated two-field rows."""
    header, *rows = raw.splitlines()
    ensure(header == HEADER, "Unexpected WGDI Ks columns.")
    expected = {tuple(sorted(p)) for p in targets}
    result = {}
    for line in rows:
        if not line.strip():
            continue
        cells = line.decode("utf-8").split("\t")
        ensure(len(cells) in (2, 6), "Invalid WGDI Ks row.")
        key = tuple(sorted(cells[:2]))
        ensure(key in expected and key not in result, "Unexpected or duplicate pair in WGDI Ks batch.")
        for val in cells[2:]:
            if val.lower() not in ("", ".", "-", "na", "n/a", "none", "null"):
                float(val)
        result[key] = line + b"\n"
    ensure(
        len(result) == len(expected) == len(targets),
        "Missing WGDI rows. Inspect alignment and tool logs before continuing.",
    )
    return result


def stop_process(proc):
    if proc.poll() is not None:
        return
    try:
        os.killpg(proc.pid, signal.SIGTERM)
        proc.wait(timeout=5)
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid, signal.SIGKILL)
        proc.wait()
    except ProcessLookupError:
        pass


def estimate(folder, targets, seqs, cancel):
    """Every WGDI process gets its own working directory, including temporary files."""
    for suffix, genes in seqs.items():
        ids = sorted({g for p in targets for g in p})
        (folder / ("all." + suffix)).write_text(
            "".join(">" + g + "\n" + genes[g] + "\n" for g in ids), encoding="utf8"
        )
    (folder / "targets.tsv").write_text("".join(a + "\t" + b + "\n" for a, b in targets), encoding="utf8")
    (folder / "ks.conf").write_text(CONFIG + "pal2nal_path = " + worker.perl_path() + "\n", encoding="utf8")
    env = dict(os.environ, MPLBACKEND="Agg", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    with (folder / "analysis.log").open("xb") as log:
        proc = subprocess.Popen(
            [shutil.which("wgdi"), "-ks", "ks.conf"],
            shell=False,
            env=env,
            cwd=folder,
            stdin=subprocess.DEVNULL,
            stdout=log,
            stderr=log,
            start_new_session=True,
        )
        try:
            while proc.poll() is None:
                ensure(not cancel(), "Cancelled. Completed batches can be reused.")
                try:
                    proc.wait(timeout=1)
                except subprocess.TimeoutExpired:
                    continue
            ensure(proc.returncode == 0, "WGDI failed; inspect the saved batch log.")
        finally:
            stop_process(proc)
    return (folder / "pairs.ks").read_bytes()


def scan(home, plan, index, job, limit):
    a, b, info, archive = job
    ensure(
        not info["parameters"].get("ks_limit") and "pairs.ks" not in info["outputs"],
        "extend_ks.py needs a structural comparison without prior Ks.",
    )
    inputs, needed = {}, {a: set(), b: set()}
    with zipfile.ZipFile(archive) as z:
        name = z.getinfo("outputs/blocks.collinearity")
        ensure(0 < name.file_size <= 48 * batch.MIB, "Oversized collinearity input.")
        raw = z.read(name)
    ensure(batch.checksum(raw) == info["outputs"]["blocks.collinearity"], "Block checksum mismatch.")
    with tempfile.TemporaryDirectory(dir=home) as tmp:
        blocks = Path(tmp) / "blocks.collinearity"
        blocks.write_bytes(raw)
        meta, targets = worker.sample_targets(blocks, limit or 40000, a == b, [a, b])
    ensure(limit or meta["sampled"] == meta["population"], "Over 40,000 blocks. Split the comparison first.")
    for g, h in targets:
        ensure(all(re.fullmatch(r"[A-Za-z0-9_.:|+-]{1,200}", t) for t in (g, h)), "Invalid target identifier.")
        needed[a].add(g)
        needed[b].add(h)
    ensure(a == b or needed[a].isdisjoint(needed[b]), "Use disjoint gene IDs for the two species.")
    for sp in needed:
        for name in ("proteins.fa", "cds.fa"):
            f = batch.source(home / "inputs" / sp, name, True, True)
            key = sp + "/" + f.name
            inputs[key] = batch.digest(f)
            if name == "proteins.fa":
                source = ("all" if sp == a else "b") + ".pep"
                ensure(
                    info["inputs"].get(source, inputs[key]) == inputs[key],
                    "Peptide input differs from the homolog search.",
                )
    meta["inputs"] = inputs
    method = info["parameters"]["method"]
    identity = dict(
        schema="phytoflow.ks-extension/1",
        archive=batch.digest(archive),
        script=batch.digest(Path(__file__)),
        selection=batch.checksum(batch.encode(meta)),
        batch_size=BATCH_SIZE,
        method=method,
    )
    key = batch.checksum(batch.encode(identity))
    folder = home / "ks_runs" / f"{index:02d}_{a}_{b}_{key[:16]}"
    print(f"  {meta['sampled']}/{meta['population']} blocks, {len(targets):,} pairs · {folder.name}", flush=True)
    return folder, identity, meta, needed, targets


def sequences(home, plan, needed, inputs):
    values = {"pep": {}, "cds": {}}
    for sp, ids in needed.items():
        for suffix, data in values.items():
            filename = "proteins.fa" if suffix == "pep" else "cds.fa"
            f = batch.source(home / "inputs" / sp, filename, True, True)
            seq = markers.sequences(f, ids, suffix == "cds" and plan["formats"][sp] == "gff3-protein")
            ensure(batch.digest(f) == inputs[sp + "/" + f.name], "Input changed during FASTA reading.")
            absent = ids - seq.keys()
            ensure(not absent, f"{sp} · {len(absent)} missing {filename} identifiers: {sorted(absent)[:4]}")
            ensure(all(re.fullmatch(r"[A-Za-z*.-]+", v) for v in seq.values()), "Invalid FASTA sequence.")
            data.update(seq)
    return values


def run_batches(home, dest, key, tools, targets, seqs, jobs):
    """Commit the Ks data, log and checkpoint as one atomic directory rename."""
    cancelled = Event()

    def stop():
        return cancelled.is_set() or (home / "STOP").exists()

    def process(offset):
        try:
            ensure(not stop(), "STOP requested. Keep completed batches to resume.")
            subset = targets[offset : offset + BATCH_SIZE]
            ident = f"batch_{offset // BATCH_SIZE + 1:05d}"
            path = dest / ident
            record = dict(run=key, targets=batch.checksum(batch.encode(subset)), tools=tools)
            existed = path.exists()
            if not existed:
                with tempfile.TemporaryDirectory(dir=dest) as tmp:
                    work = Path(tmp)
                    try:
                        raw = estimate(work, subset, seqs, stop)
                        row_map(raw, subset)
                    except BaseException:
                        if (work / "analysis.log").is_file():
                            with tempfile.NamedTemporaryFile(
                                dir=dest, prefix="failed_" + ident + "_", suffix=".log", delete=False
                            ) as f:
                                f.write((work / "analysis.log").read_bytes())
                        raise
                    receipt = work / "verified"
                    receipt.mkdir()
                    for file in ("analysis.log", "pairs.ks"):
                        (work / file).rename(receipt / file)
                    (receipt / "batch.json").write_bytes(batch.encode(dict(record, sha256=batch.checksum(raw))))
                    _publish(receipt, path)
            data = checked_batch(path, record, subset)
            print(f"  {ident}  +{len(subset)}  {'reused' if existed else 'verified'}", flush=True)
            return data
        except BaseException:
            cancelled.set()
            raise

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        try:
            return list(pool.map(process, range(0, len(targets), BATCH_SIZE)))
        finally:
            cancelled.set()


def checked_batch(path, record, subset):
    ensure(path.is_dir() and not path.is_symlink(), "Missing or invalid batch directory.")
    raw = batch.source(path, "pairs.ks", True).read_bytes()
    meta = batch.source(path, "batch.json", True).read_bytes()
    ensure(
        meta == batch.encode(dict(record, sha256=batch.checksum(raw))),
        "Batch differs from current software, target list or saved checksum. Inspect " + path.name,
    )
    rows = row_map(raw, subset)
    return b"".join(rows[tuple(sorted(pair))] for pair in subset)


def joined(folder, identity, tools, chunks, selection):
    ks = HEADER + b"\n" + b"".join(chunks)
    ensure(len(ks) <= 48 * batch.MIB, "Ks table exceeds the project file limit.")
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        dest = Path(tmp) / "result"
        dest.mkdir()
        (dest / "pairs.ks").write_bytes(ks)
        expected = set(row_map_keys(ks))
        ensure(len(expected) == selection["pairs"], "Unexpected combined pair count.")
        audit = worker.audit_ks(dest / "pairs.ks", identity["method"], expected)
        meta = dict(
            selection,
            ks_sha256=batch.checksum(ks),
            extension=dict(identity, tools=tools, batches=len(chunks), statistics=audit),
        )
        (dest / "sample.json").write_bytes(batch.encode(meta))
        out = folder / "result"
        if out.exists():
            ensure(not out.is_symlink(), "Invalid output directory.")
            for f in dest.iterdir():
                ensure(
                    batch.digest(batch.source(out, f.name, True)) == batch.digest(f),
                    "Inspect an existing dataset that differs from the current output.",
                )
        else:
            _publish(dest, out)
    print(f"  {audit['estimated_pairs']:,}/{audit['collinear_pairs']:,} estimated · {out.name}", flush=True)
    return ks, batch.encode(meta)


def row_map_keys(ks):
    for line in ks.splitlines()[1:]:
        yield tuple(sorted(line.decode("utf-8").split("\t")[:2]))


def extend(home, plan, index, job, limit, jobs, check=False):
    folder, identity, meta, needed, targets = scan(home, plan, index, job, limit)
    tools = software()
    seqs = sequences(home, plan, needed, meta["inputs"])
    if check:
        return
    import fcntl

    ensure(not folder.parent.is_symlink() and not folder.is_symlink(), "Invalid output path.")
    folder.mkdir(parents=True, exist_ok=True, mode=0o700)
    with os.fdopen(os.open(folder / ".lock", os.O_CREAT | os.O_WRONLY | os.O_NOFOLLOW, 0o600), "w") as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        key = batch.checksum(batch.encode(identity))
        blocks = run_batches(home, folder, key, tools, targets, seqs, jobs)
        return joined(folder, identity, tools, blocks, meta)


def main(home=None):
    root = Path(home).resolve() if home else Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pairs", type=int, nargs="+", required=True, help="One-based plan row(s), e.g. 4 5")
    parser.add_argument("--limit", type=int, default=0, help="Hash-ranked blocks per comparison. 0 selects all")
    parser.add_argument("--jobs", type=int, default=1, help="Parallel WGDI processes (1–8, default 1)")
    parser.add_argument("--only", action="store_true", help="Verify and package the selected runs only")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true", help="Check the selected pairs, tools and sequences")
    mode.add_argument("--run", action="store_true", help="Calculate or resume. Assemble a new family ZIP")
    args = parser.parse_args()
    os.umask(0o077)
    ensure(os.name == "posix" and sys.version_info >= (3, 10), "Use Linux, macOS or WSL with Python 3.10+.")
    extra = os.environ.get("PHYTOFLOW_TOOLS_BIN")
    if extra and os.path.isabs(extra):
        os.environ["PATH"] = extra + os.pathsep + os.environ.get("PATH", "")
    plan = batch.validated(json.loads((root / "plan.json").read_bytes()))
    ensure(0 <= args.limit <= 40000 and 1 <= args.jobs <= 8, "Invalid --limit or --jobs.")
    requested = set(args.pairs)
    choices = range(1, len(plan["pairs"]) + 1)
    ensure(len(requested) == len(args.pairs) and requested <= set(choices), "Repeated or unknown comparison.")
    ensure(
        hasattr(worker, "sample_targets") and hasattr(batch, "collect_volumes"),
        "This kit is missing the matching WGDI batch or sampling code. Use a complete, version-matched kit.",
    )
    completed = {}
    for i in args.pairs if args.check or args.only else choices:
        completed[i] = batch.run_pair(root, plan, i, "collect")
    batch.consistent_tools(job[2] for job in completed.values())
    overlays = {}
    for i in args.pairs:
        overlays[i] = extend(root, plan, i, completed[i], args.limit, args.jobs, args.check)
    if args.run:
        batch.collect_volumes(root, plan, completed, overlays=overlays)


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(str(error)[:500], file=sys.stderr)
        sys.exit(1)
