"""Offline OrthoFinder tree collector and optional protein tree sensitivity check.

Extract a PhytoFlow family panel to a new directory. Run with Python 3.10+
next to panel.json. No Python packages or network access are required.
MAFFT and IQ-TREE 2 are needed only for --mode ml/compare/compare-resolved.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

SCHEMA = "phytoflow-copy-panel/1"
ML = "IQ-TREE 2 LG+G4 (SH-aLRT/UFBoot)"
RAW = "Gene_Trees"
RESOLVED = "Resolved_Gene_Trees"
MODES = {
    "pair": (RAW, RESOLVED),
    "raw": (RAW,),
    "resolved": (RESOLVED,),
    "ml": (ML,),
    "compare": (RAW, ML),
    "compare-resolved": (RESOLVED, ML),
}
MAFFT = ["--auto", "--amino", "--thread", "1", "copies.faa"]
IQ = [
    "-s",
    "aligned.faa",
    "-st",
    "AA",
    "-m",
    "LG+G4",
    "-nt",
    "1",
    "-seed",
    "731",
    "-keep-ident",
    "--alrt",
    "1000",
    "-B",
    "1000",
    "--prefix",
    "protein",
]
MIB = 1024**2


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def file_hash(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(MIB), b""):
            h.update(chunk)
    return h.hexdigest()


def read(path, limit=2 * MIB):
    with path.open("rb") as f:
        data = f.read(limit + 1)
    require(0 < len(data) <= limit, f"Unexpected size for {path.name} (maximum {limit} bytes).")
    return data


def save(path, data):
    with path.open("xb") as f:
        f.write(data)


def encode(x):
    return (json.dumps(x, sort_keys=True, indent=2, ensure_ascii=False) + "\n").encode()


def validate(panel):
    groups = panel["groups"]
    require(panel["schema"] == SCHEMA and 1 <= len(groups) <= 512, "Invalid panel.")
    total = 0
    for og, record in groups.items():
        require(re.fullmatch(r"OG[0-9]{1,14}", og), "Use OrthoFinder OG numbers.")
        members = record["members"]
        require(4 <= len(members) <= 128, f"{og}: require 4–128 tips.")
        ids = set()
        for fid, species, gene in members:
            require(
                all(isinstance(t, str) and 0 < len(t) <= 200 and t.isprintable() for t in (fid, species, gene)),
                f"{og}: bad member.",
            )
            require((species, gene) not in ids, f"{og}: duplicate member.")
            ids.add((species, gene))
        total += len(members)
    require(total <= 12000, "Too many tips for two trees. Use a smaller panel.")


def aliases(members):
    names = {}
    for _, species, gene in members:
        for item in [gene, species + "_" + gene, species + "|" + gene]:
            key = species, gene
            names[item] = key if names.get(item, key) == key else None
    return names


def fasta(data):
    result = {}
    key = ""
    for line in data.decode("utf-8-sig").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            key = line[1:].strip().split(maxsplit=1)[0] if line[1:].strip() else ""
            require(key and key not in result, f"Empty or repeated protein ID: {key[:60]}")
            result[key] = []
        else:
            require(key, "Expected a FASTA header.")
            result[key].append(line.upper())
    return {k: "".join(parts) for k, parts in result.items()}


def prepare(data, members):
    names = aliases(members)
    seen = {}
    for tag, seq in fasta(data).items():
        who = names.get(tag)
        require(who and who not in seen, f"Unknown or ambiguous protein {tag[:70]}. Use the same OrthoFinder run.")
        prot = seq.removesuffix("*")
        require(
            re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWYXBZ]{1,20000}", prot),
            f"{tag[:70]}: check protein symbols, internal stops or length.",
        )
        seen[who] = prot
    require(len(seen) == len(members), "Protein FASTA and complete OG membership differ. No sequences were pruned.")
    require(sum(map(len, seen.values())) <= 250000, "Total protein length exceeds the limit.")
    labels = {}
    seqs = {}
    # Never pass original IDs on the command line or to IQ-TREE's name sanitizer.
    for i, (taxon, gene) in enumerate(sorted(seen), 1):
        tag = f"PF{i:04d}"
        label = taxon + "|" + gene
        if names[label] != (taxon, gene):
            require(names[gene] == (taxon, gene), "No unambiguous tree label for one member.")
            label = gene
        labels[tag] = label
        seqs[tag] = seen[taxon, gene]
    return seqs, labels


def translate(tree, labels):
    found = set()

    def repl(m):
        key = m[1]
        require(key in labels and key not in found, "Unexpected or duplicate IQ-TREE leaf.")
        found.add(key)
        return "'" + labels[key].replace("'", "''") + "'"

    out = re.sub(r"(?<=[(,])(PF[0-9]{4})(?=[:,)])", repl, tree)
    require(found == labels.keys(), "Missing gene IDs after reconstruction.")
    return out


def clean(data):
    tree = data.decode("utf-8-sig").strip()
    require(tree.startswith(("(", "[")) and tree.endswith(";") and "\x00" not in tree, "Expected one Newick tree.")
    return re.sub(r"[\r\n\t]+", " ", tree)


def tools():
    commands = {}
    versions = {}
    for key, options in (("mafft", ["--version"]), ("iqtree2", ["--version"])):
        cmd = shutil.which(key)
        require(cmd, f"{key} missing on PATH.")
        cmd = str(Path(cmd).absolute())
        commands[key] = cmd
        run = subprocess.run([cmd, *options], capture_output=True, check=True, timeout=30)
        lines = (run.stdout + run.stderr).decode("utf-8", errors="replace").strip().splitlines()
        versions[key] = dict(version=lines[0][:200] if lines else "", sha256=file_hash(Path(cmd)))
    return commands, versions


def execute(argv, folder, fout, flog):
    with (folder / fout).open("xb") as out, (folder / flog).open("xb") as err:
        res = subprocess.run(argv, cwd=folder, stdout=out, stderr=err, stdin=subprocess.DEVNULL, timeout=14400)
    require(
        res.returncode == 0,
        f"{Path(argv[0]).name} failed ({res.returncode}). Check {folder.name}/{flog} and {fout}.",
    )


def log_metrics(raw, report):
    """Record printed values and missing fields. Do not infer convergence solely from the rounded log."""
    log = raw.decode("utf-8", errors="replace")
    description = report.decode("utf-8", errors="replace")
    short = re.findall(r"WARNING:\s+(\d+) near-zero internal branch(?:es)?\s+\(<([0-9.eE+-]+)\)", description)
    pattern = r"Bootstrap correlation coefficient of split occurrence frequencies:\s*([^\s]+)"
    corr = re.findall(pattern, log)
    score = None
    if corr and re.fullmatch(r"(?:0|1)(?:\.[0-9]+)?", corr[-1]):
        value = float(corr[-1])
        if value <= 1:
            score = value
    comp = re.findall(r"(\d+) sequences? failed composition chi2 test", log)
    return dict(
        iqtree_warning_lines=sum("WARNING" in msg for msg in log.splitlines()),
        composition_failed=int(comp[-1]) if comp else None,
        ufboot_checks=len(corr),
        ufboot_last_printed=score,
        log_sha256=digest(raw),
        report_warning_lines=sum("WARNING" in msg for msg in description.splitlines()),
        near_zero_reported=int(short[0][0]) if len(short) == 1 else None,
        near_zero_threshold=short[0][1] if len(short) == 1 else None,
        report_sha256=digest(report),
    )


def qc_table(records):
    columns = (
        "og",
        "tips",
        "aligned_columns",
        "identical_copies",
        "composition_failed",
        "iqtree_warning_lines",
        "ufboot_checks",
        "ufboot_last_printed",
        "log_sha256",
        "report_warning_lines",
        "near_zero_reported",
        "near_zero_threshold",
        "report_sha256",
    )
    lines = ["\t".join(columns)]
    for record in records.values():
        lines.append("\t".join("" if record[k] is None else str(record[k]) for k in columns))
    return ("\n".join(lines) + "\n").encode("utf-8")


def fit(folder, commands, seqs, labels):
    save(folder / "ids.json", encode(labels))
    save(folder / "copies.faa", "".join(f">{k}\n{v}\n" for k, v in seqs.items()).encode())
    execute([commands["mafft"], *MAFFT], folder, "aligned.faa", "mafft.log")
    aligned = fasta(read(folder / "aligned.faa", 8 * MIB))
    require({k: v.replace("-", "") for k, v in aligned.items()} == seqs, "MAFFT changed a protein.")
    widths = set(map(len, aligned.values()))
    require(len(widths) == 1 and max(widths) <= 50000, "Check alignment width.")
    execute([commands["iqtree2"], *IQ], folder, "iqtree.stdout", "iqtree.stderr")
    tree = translate(clean(read(folder / "protein.treefile")), labels)
    log = read(folder / "protein.log", 12 * MIB)
    info = dict(
        aligned_columns=max(widths),
        identical_copies=len(seqs) - len(set(seqs.values())),
        **log_metrics(log, read(folder / "protein.iqtree", 12 * MIB)),
        mafft_sha256=file_hash(folder / "aligned.faa"),
        ml_sha256=file_hash(folder / "protein.treefile"),
    )
    return tree, info


def load_inputs(base, og, methods, record):
    hashes = {}
    trees = {}
    data = None
    for method in methods:
        if method == ML:
            raw = read(base / "Orthogroup_Sequences" / (og + ".fa"), 8 * MIB)
            data = prepare(raw, record["members"])
        else:
            raw = read(base / method / (og + "_tree.txt"))
            trees[method] = clean(raw)
        hashes[method] = digest(raw)
    return hashes, trees, data


def write_checked(path, data):
    """Resume only immutable, identical outputs."""
    if path.exists():
        require(file_hash(path) == digest(data), f"{path.name}: saved contents differ. Use a fresh directory.")
    else:
        with tempfile.NamedTemporaryFile("wb", delete=False, dir=path.parent) as stage:
            stage.write(data)
        # Use same-directory rename on Windows. Some desktop drives do not
        # implement hard links. Never replace an output from another writer.
        try:
            if os.name == "nt":
                os.rename(stage.name, path)
            else:
                try:
                    os.link(stage.name, path)
                except FileExistsError:
                    raise
                except OSError:
                    save(path, data)
        finally:
            Path(stage.name).unlink(missing_ok=True)


def run(plan, base, dest, mode):
    methods = MODES[mode]
    raw = read(plan, 16 * MIB)
    panel = json.loads(raw)
    validate(panel)
    groups = panel["groups"]
    commands, versions = tools() if ML in methods else ({}, {})
    identity = dict(
        schema=SCHEMA,
        plan_sha256=digest(raw),
        script_sha256=file_hash(Path(__file__)),
        methods=methods,
        tools=versions,
        parameters={"mafft": MAFFT, "iqtree2": IQ} if commands else {},
    )
    dest.mkdir(parents=True, exist_ok=True)
    marker = dest / "settings.json"
    require(marker.is_file() or not any(dest.iterdir()), "Choose a new, empty output directory.")
    write_checked(marker, encode(identity))
    print(f"Checking {len(groups)} complete OGs...", flush=True)
    inputs = {}
    for og in sorted(groups):
        inputs[og] = load_inputs(base, og, methods, groups[og])[0]
    write_checked(dest / "sources.json", encode(inputs))
    lines = ["method\tOG\tnewick"]
    audit = {}
    for i, og in enumerate(sorted(groups), 1):
        stamp = dest / (og + ".json")
        hashes, trees, proteins = load_inputs(base, og, methods, groups[og])
        require(hashes == inputs[og], f"{og}: input changed during this run.")
        if stamp.is_file():
            info = json.loads(read(stamp, 8 * MIB))
            require(info["source"] == hashes and info["og"] == og, "Unexpected checkpoint.")
            if proteins:
                work = info["work"]
                require(
                    re.fullmatch(og + r"_[a-zA-Z0-9_-]+", work) and not (dest / work).is_symlink(),
                    "Invalid work name.",
                )
                home = dest / work
                for name, key in [
                    ("aligned.faa", "mafft_sha256"),
                    ("protein.treefile", "ml_sha256"),
                    ("protein.log", "log_sha256"),
                    ("protein.iqtree", "report_sha256"),
                ]:
                    require(file_hash(home / name) == info[key], f"{og}: {name} changed.")
                stats = log_metrics(read(home / "protein.log", 12 * MIB), read(home / "protein.iqtree", 12 * MIB))
                require(all(info[k] == v for k, v in stats.items()), f"{og}: log summaries changed.")
                trees[ML] = translate(clean(read(home / "protein.treefile")), proteins[1])
            require(info["trees"] == {k: digest(v.encode()) for k, v in trees.items()}, "Tree output changed.")
            mark = "checked"
        else:
            info = dict(og=og, source=hashes, tips=len(groups[og]["members"]))
            if proteins:
                home = Path(tempfile.mkdtemp(prefix=og + "_", dir=dest))
                print(f"[{i}/{len(groups)}] {og}  {info['tips']} tips  {home.name}", flush=True)
                trees[ML], qc = fit(home, commands, *proteins)
                info.update(qc, work=home.name)
            info.update(trees={k: digest(v.encode()) for k, v in trees.items()})
            write_checked(stamp, encode(info))
            mark = "done"
        for k in methods:
            lines.append("\t".join([k, og, trees[k]]))
        audit[og] = info
        print(f"[{i}/{len(groups)}] {og}  {mark}", flush=True)
    result = ("\n".join(lines) + "\n").encode()
    require(len(result) <= 12 * MIB, "Combined tree file exceeds the desktop limit.")
    write_checked(dest / "copy_trees.tsv", result)
    summary = dict(**identity, trees_sha256=digest(result), records=audit)
    if ML in methods:
        quality = qc_table(audit)
        write_checked(dest / "tree_qc.tsv", quality)
        summary.update(qc_sha256=digest(quality))
        print("Review tree_qc.tsv, alignments and complete run logs before interpreting support.", flush=True)
    write_checked(dest / "receipt.json", encode(summary))
    print(f"Ready: {len(lines) - 1} trees in copy_trees.tsv  sha256={digest(result)}", flush=True)


def main():
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("results", type=Path, help="OrthoFinder Results_* directory")
    cmd.add_argument("--panel", type=Path, default=Path(__file__).with_name("panel.json"))
    cmd.add_argument(
        "--output", type=Path, default=Path("copy-output"), help="New directory or matching checkpoint"
    )
    cmd.add_argument("--mode", choices=MODES, default="pair")
    args = cmd.parse_args()
    try:
        run(args.panel, args.results, args.output, args.mode)
    except (ValueError, KeyError, TypeError, OSError, subprocess.SubprocessError) as e:
        raise SystemExit(f"Could not produce the full panel: {e}") from e


if __name__ == "__main__":
    if sys.version_info < (3, 10):
        raise SystemExit("Python 3.10 or later required.")
    main()
