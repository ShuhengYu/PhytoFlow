"""Measure NG86 distances from checked, complete codon columns with PAML yn00.

Use a trusted job kit and review orthology and alignment quality first.
This script does not infer a species tree, event or rate calibration.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import time
from hashlib import sha256
from itertools import combinations
from pathlib import Path

MIB = 1024**2
CONTROL = """seqfile = seq.phy
outfile = pairs.out
verbose = 0
noisy = 0
icode = 0
weighting = 0
commonf3x4 = 0
"""
HEADER = "Locus\tFocal_Species\tSister_Species\tOut_Species\tCodons\tNG86_AB\tNG86_AO\tNG86_BO\tPanel_SHA256"
TIMEOUT = 90


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h = sha256()
    with path.open("rb") as f:
        for buf in iter(lambda: f.read(MIB), b""):
            h.update(buf)
    return h.hexdigest()


def pair_key(x, y):
    return (x, y) if x < y else (y, x)


def read_panel(directory):
    source = directory / "codons.tsv"
    meta = directory / "markers.json"
    for path, size in ((meta, 8), (source, 148)):
        require(
            path.is_file() and not path.is_symlink() and 0 < path.stat().st_size <= size * MIB,
            "Use a trusted build_markers.py --align directory with markers.json and codons.tsv.",
        )
    record = json.loads(meta.read_bytes())
    identity = digest(source)
    require(record["outputs"]["codons.tsv"] == identity, "Codon file checksum mismatch.")
    taxa = record["taxa"]
    require(
        3 <= len(taxa) <= 48
        and len(taxa) == len(set(taxa))
        and all(isinstance(t, str) and re.fullmatch("[A-Za-z0-9_.-]{1,72}", t) for t in taxa),
        "Check species IDs and count in markers.json.",
    )
    loci = {}
    with source.open(encoding="ascii") as f:
        require(next(f, "").strip() == "locus\ttaxon\tcomplete_codons", "Need the full codon table.")
        for line in f:
            name, t, seq = line.rstrip("\r\n").split("\t")
            require(
                0 < len(name) <= 160 and name.isprintable() and name.strip() == name and t in taxa,
                "Invalid locus or species.",
            )
            rows = loci.setdefault(name, {})
            require(
                t not in rows and 30 <= len(seq) <= 300000 and set(seq) <= set("ACGT") and len(seq) % 3 == 0,
                "Expected distinct rows with complete nuclear codons.",
            )
            require(
                not any(seq[i : i + 3] in {"TAG", "TGA", "TAA"} for i in range(0, len(seq), 3)),
                "Stop codon in marker " + name,
            )
            rows[t] = seq
    require(len(loci) == record["aligned_loci"] and 1 <= len(loci) <= 5000, "Locus count differs.")
    for name, row in loci.items():
        require(set(row) == set(taxa) and len(set(map(len, row.values()))) == 1, "Incomplete alignment " + name)
    return identity, taxa, loci


def parse_result(text, names):
    """Read only section A, lower triangle of dN/dS (dN dS), irrespective of missing rates."""
    m = re.search(r"\(A\)[^\n]*Nei[^\n]*Gojobori.*?\n(.*?)\n\s*\(B\)[^\n]*Yang", text, re.S | re.I)
    require(m, "Missing NG86 table from yn00.")
    rows = [line.strip() for line in m[1].splitlines() if re.match(r"^\s*T\d{3}(?:\s|$)", line)]
    require(len(rows) == len(names), "Missing NG86 result rows.")
    pairs = {}
    for i, row in enumerate(rows):
        require(row.split()[0] == f"T{i:03d}", "Unexpected species order from yn00.")
        entries = re.findall(r"\(([^()]*)\)", row)
        require(len(entries) == i, "Incomplete NG86 triangle.")
        for j, item in enumerate(entries):
            parts = item.split()
            require(len(parts) == 2, "Malformed NG86 rate pair.")
            token = parts[1]
            value = float(token)
            pairs[pair_key(names[i], names[j])] = token if math.isfinite(value) and value >= 0 else "NA"
    return pairs


def estimate(base, names, row, binary):
    with tempfile.TemporaryDirectory(dir=base) as tmp:
        wd = Path(tmp)
        h = len(row[names[0]])
        (wd / "seq.phy").write_text(
            f"{len(names)}  {h}\n" + "".join(f"T{i:03d}   {row[n]}\n" for i, n in enumerate(names)),
            encoding="ascii",
        )
        (wd / "yn00.ctl").write_text(CONTROL, encoding="ascii")
        with (wd / "yn.log").open("wb") as f:
            r = subprocess.run(
                [binary, "yn00.ctl"],
                cwd=wd,
                stdin=subprocess.DEVNULL,
                stdout=f,
                stderr=subprocess.STDOUT,
                timeout=TIMEOUT,
            )
        require(not r.returncode, f"yn00 exited with status {r.returncode}. Check alignment and PAML version.")
        file = wd / "pairs.out"
        require(file.is_file() and 0 < file.stat().st_size <= 16 * MIB, "Missing or oversized yn00 report.")
        with (wd / "yn.log").open("rb") as log:
            version = log.read(320).decode("utf8", "replace").strip().splitlines()
        return parse_result(file.read_text(encoding="ascii", errors="replace"), names), version[0][
            :120
        ] if version else ""


def run(directory, trios):
    identity, taxa, loci = read_panel(directory)
    probes = [tuple(q) for q in trios]
    require(1 <= len(probes) <= 48 and len(probes) == len(set(probes)), "Provide 1–48 distinct trios.")
    require(
        all(len(t) == 3 and len(set(t)) == 3 and set(t) <= set(taxa) for t in probes),
        "Use three different panel species in each trio.",
    )
    require(len(probes) * len(loci) <= 32768, "Split these markers or trios into smaller comparisons.")
    selected = {n for t in probes for n in t}
    names = [n for n in taxa if n in selected]
    require(len(names) <= 24, "Select up to 24 species at once.")
    binary = shutil.which("yn00")
    require(binary, "Install PAML yn00 and make it available on PATH.")
    # Debian PAML can dispatch several commands from a single binary based on argv[0].
    # Preserve the yn00 link name even when it points to baseml.
    binary = os.path.abspath(binary)
    record = dict(
        schema="phytoflow.ortholog-ks/1",
        panel_sha256=identity,
        marker_record_sha256=digest(directory / "markers.json"),
        script_sha256=digest(Path(__file__)),
        yn00_sha256=digest(Path(binary)),
        controls=CONTROL,
        taxa=names,
        trios=probes,
        loci=len(loci),
        estimator="NG86",
        note="Verify locus orthology, selection, shared ancestry and all gap-free codon columns.",
    )
    destination = directory / (
        "ortholog_ks_" + sha256(json.dumps(record, sort_keys=True).encode()).hexdigest()[:16]
    )
    require(
        not destination.exists() and not destination.is_symlink(), "Already exists. Inspect the previous results."
    )
    with tempfile.TemporaryDirectory(dir=directory) as tmp:
        root = Path(tmp)
        out = root / "out"
        out.mkdir()
        values = out / "ortholog_ks.tsv"
        missing = {pair: 0 for pair in combinations(sorted(names), 2)}
        with values.open("w", encoding="ascii", newline="\n") as f:
            f.write(HEADER + "\n")
            for index, (locus, seqs) in enumerate(loci.items(), 1):
                require(not (directory / "STOP").exists(), "STOP before next locus.")
                try:
                    estimates, version = estimate(root, names, seqs, binary)
                except (ValueError, OSError, subprocess.TimeoutExpired) as e:
                    raise ValueError(f"{locus}: {e}") from e
                require(record.setdefault("version", version) == version, "PAML version changed.")
                for pair, v in estimates.items():
                    missing[pair] += int(v == "NA")
                size = len(seqs[names[0]]) // 3
                for a, b, o in probes:
                    rates = [estimates[pair_key(x, y)] for x, y in ((a, b), (a, o), (b, o))]
                    f.write("\t".join([locus, a, b, o, str(size), *rates, identity]) + "\n")
                require(f.tell() <= 4 * MIB, "Over 4 MiB. Split the trios into smaller groups.")
                if index == 1 or index % 25 == 0 or index == len(loci):
                    print(f"yn00 · {index}/{len(loci)}", flush=True)
        record.update(missing={"|".join(k): v for k, v in missing.items()}, output_sha256=digest(values))
        (out / "run.json").write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n", encoding="utf8")
        # OS file indexing can briefly deny a directory rename on Windows.
        for delay in (0, 0.05, 0.15, 0.35, 0.65):
            if delay:
                time.sleep(delay)
            require(not destination.exists() and not destination.is_symlink(), "Output already exists.")
            try:
                out.rename(destination)
                break
            except PermissionError as exc:
                if getattr(exc, "winerror", None) not in (5, 32, 33) or delay == 0.65:
                    raise
    print("Review run.json and import", destination.name + "/ortholog_ks.tsv")
    return destination


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=Path, required=True, help="Directory produced by build_markers.py --align")
    parser.add_argument(
        "--trio",
        nargs=3,
        action="append",
        required=True,
        metavar=("FOCAL", "SISTER", "OUT"),
        help="Repeat for each local outgroup. The app checks the rooted tree.",
    )
    args = parser.parse_args()
    os.umask(0o077)
    tools = os.environ.get("PHYTOFLOW_TOOLS_BIN")
    if tools and os.path.isabs(tools):
        os.environ["PATH"] = tools + os.pathsep + os.environ.get("PATH", "")
    try:
        run(args.panel, args.trio)
    except (ValueError, OSError, TypeError, KeyError) as e:
        raise SystemExit(f"Ortholog Ks: {e}") from None
