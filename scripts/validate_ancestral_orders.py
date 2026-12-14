"""Check a trusted test project against a rank-by-rank reconstruction of its tracks.

The optional --jiang directory points to an existing, trusted checkout of the
Jiang et al. study. No network access. That input mode needs the local app to
produce its example first. Its star topology is a file-layout fixture only.
Run on small validation cases. The dense reference implementation is bounded.
"""

from __future__ import annotations

import argparse
import csv
import io
import itertools
import json
import sys
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

PAPER = "https://doi.org/10.1038/s41467-025-59640-2"
ORIGIN = "https://github.com/SunPengChuan/Ancestral_Brassicaceae_Karyotype"
REVISION = "12e3be1c945e0663608576818e6e0358c15e5b03"


def require(test, message):
    if not test:
        raise ValueError(message)


def validate_published(folder: Path, dest: Path):
    """Use original rows, including labels outside the model. Never coerce colors."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from phytoflow.evolution import report
    from phytoflow.evolution.models import Project, Track, View
    from phytoflow.evolution.study import Source, Study

    base = folder / "karyotype_evolution"
    model = folder / "ancestors/ACBK/ACBK.ancestor.txt"
    if base.is_dir():
        files = sorted(base.glob("*/*_ACBK.ancestor.txt"))
    else:
        # Optional flat local mirror. The model and inputs keep their original names.
        files = sorted(folder.glob("karyotype_evolution__*__*_ACBK.ancestor.txt"))
        model = folder / "ancestors__ACBK__ACBK.ancestor.txt"
    require(len(files) == 22 and model.is_file(), "Expected ACBK and 22 extant species tables.")
    samples = {}
    tracks = []
    digests = {"ACBK": sha256(model.read_bytes()).hexdigest()}
    expected = []
    for i, path in enumerate(files):
        species = path.name.split("__")[-1].removesuffix("_ACBK.ancestor.txt")
        raw = path.read_bytes()
        key = f"seg{i}"
        samples[key] = Source(species + ".txt", raw)
        tracks.append(Track(file=key, species=species))
        digests[species] = sha256(raw).hexdigest()
        for row in raw.decode().splitlines():
            expected.append([species, *row.split()[:4]])
    taxa = [t.species for t in tracks]
    chromosomes = []
    for row in model.read_text(encoding="utf8").splitlines():
        c, a, b, g, *_ = row.split()
        chromosomes.append(dict(name=c, groups=[g], intervals=[[int(a), int(b)]]))
    samples["tree"] = Source("unresolved.nwk", ("(" + ",".join(taxa) + ");").encode())
    p = Project(
        name="ACBK · format check",
        tree="tree",
        tracks=tracks,
        scope="Jiang et al. 2025 · ACBK tracks. Unresolved star used for file validation only. No phylogeny or ancestral state inferred.",
    )
    s = Study(p, samples).analyse(
        View(
            chart="ancestry",
            tree_details=True,
            arrangements=[
                dict(
                    name="ACBK",
                    clade="|".join(sorted(taxa)),
                    source="Jiang et al. 2025 · " + PAPER + " · ACBK, published rank intervals",
                    chromosomes=chromosomes,
                )
            ],
        )
    )
    dest.mkdir(parents=True, exist_ok=True)
    path = report.save(s, dest, "zip")
    require(report.restore(path.read_bytes()).summary() == s.summary(), "Roundtrip mismatch")
    with ZipFile(path) as z:
        found = [[r[k] for k in ("taxon", "chr", "start", "end", "group")] for r in rows(z, "karyotypes")]
        require(sorted(found) == sorted(expected), "Source segment mismatch")
    labels = {c["groups"][0] for c in chromosomes}
    return path, dict(
        source=PAPER,
        repository=ORIGIN,
        reference_revision=REVISION,
        inputs_sha256=digests,
        species=len(taxa),
        model_chromosomes=len(chromosomes),
        source_segments=len(expected),
        sequences=len({(r[0], r[1]) for r in expected}),
        extra_labels=sum(r[-1] not in labels for r in expected),
        note="Unresolved 22-tip star for parsing and coverage only. Original files are external.",
    )


def rows(z, name):
    return list(csv.DictReader(io.StringIO(z.read("results/" + name + ".tsv").decode("utf-8-sig")), delimiter="\t"))


def dense(bands):
    extent = max(int(b) for _, b, _ in bands)
    require(1 <= extent <= 2_000_000, "Rank extent exceeds verification limit")
    ranks = [None] * (extent + 1)
    for a, b, labels in bands:
        item = labels[0] if len(labels) == 1 else False if labels else None
        ranks[a : b + 1] = [item] * (b - a + 1)
    pos = 0
    for item, values in itertools.groupby(ranks):
        n = sum(1 for _ in values)
        if item is not None:
            yield pos, pos + n - 1, item
        pos += n


def validate(path):
    with ZipFile(path) as z:
        manifest = json.loads(z.read("project.json"))
        view = manifest["view"]
        q = view["ancestry"]
        painted = view["tree_paint"] == "reference" and view["paint_mode"] == "groups"
        low, gap = q["min_span"], q["max_gap"]
        species = [r["id"] for r in json.loads(z.read("results/statistics.json"))["tips"]]
        tracks = defaultdict(lambda: defaultdict(list))
        for r in rows(z, "karyotypes"):
            if (not painted or r["taxon"] == view["reference"]) and r["unit"] == "order":
                tracks[r["taxon"], ""][r["chr"]].append((int(r["start"]), int(r["end"]), [r["group"]]))
        if painted:
            for r in rows(z, "projection"):
                tracks[r["target"], r["comparison"]][r["target_chr"]].append(
                    (int(r["first_rank"]), int(r["last_rank"]), json.loads(r["reference_groups_json"]))
                )
        for name in species:
            if not any(k == name for k, _ in tracks):
                tracks[name, ""]
        truth = defaultdict(list)
        found = defaultdict(set)
        for sample, chromosomes in tracks.items():
            if any(a < 1 for seq in chromosomes.values() for a, _, _ in seq):
                continue
            for chrom, runs in chromosomes.items():
                seq = list(dense(runs))
                for i, (a, b, g) in enumerate(seq):
                    if not g or b - a + 1 < low:
                        continue
                    found[sample].add(g)
                    truth[sample, (g,)].append((chrom, g, a, b))
                    if i + 1 == len(seq):
                        continue
                    c, d, h = seq[i + 1]
                    if h and h != g and d - c + 1 >= low and c - b - 1 <= gap:
                        truth[sample, tuple(sorted((g, h)))].append((chrom, g, a, b, h, c, d, c - b - 1))
        checks = {"cells": 0, "observations": 0, "sequences": 0, "qualifying_ranks": 0}
        summary = {}
        for coverage, table, detail in ((False, "neighbors", "links"), (True, "coverage", "spans")):
            needed = set()
            calls = {}
            for m in view["arrangements"]:
                if bool(m["chromosomes"][0]["intervals"]) != coverage:
                    continue
                for c in m["chromosomes"]:
                    groups = c["groups"]
                    pairs = ((x,) for x in groups) if coverage else zip(groups, groups[1:])
                    for labels in pairs:
                        pair = tuple(sorted(labels))
                        needed.add(pair)
                        for sample in tracks:
                            calls[m["name"], sample, labels] = set(m["clade"].split("|"))
            if not needed:
                continue
            for r in rows(z, "ancestry_" + table):
                sample = (r["species"], r["comparison"])
                labels = (r["group"],) if coverage else (r["left_group"], r["right_group"])
                members = calls.pop((r["model"], sample, labels))
                require(
                    (sample[0] in members) == bool(int(r["descendant"]))
                    and (sample[0] in view["outgroups"]) == bool(int(r["outgroup"])),
                    "Role mismatch",
                )
                matches = truth[sample, tuple(sorted(labels))]
                n = len({record[0] for record in matches})
                require(n == int(r["distinct_sequences"]), "Distinct sequence mismatch")
                if coverage:
                    length = sum(hit[3] - hit[2] + 1 for hit in matches)
                    require(
                        length == int(r["covered_ranks"]) and len(matches) == int(r["intervals"]),
                        "Coverage mismatch",
                    )
                    state = "detected" if length else "insufficient"
                    checks["qualifying_ranks"] += length
                else:
                    direct = sum(hit[-1] == 0 for hit in matches)
                    require(
                        direct == int(r["touching_links"]) and len(matches) - direct == int(r["gap_links"]),
                        "Link mismatch",
                    )
                    state = (
                        "touching"
                        if direct
                        else "gap"
                        if matches
                        else "apart"
                        if set(labels) <= found[sample]
                        else "insufficient"
                    )
                    summary.setdefault(r["model"], {}).setdefault("/".join(labels), []).append(
                        [*sample, n, direct, len(matches) - direct, state]
                    )
                require(r["state"] == state, "State mismatch")
                checks["cells"] += 1
                checks["sequences"] += n
            require(not calls, "Missing cells")
            expected = Counter(
                (sample, tuple(map(str, hit)))
                for (sample, pair), hits in truth.items()
                if pair in needed
                for hit in hits
            )
            actual = Counter()
            for r in rows(z, "ancestry_" + detail):
                vals = tuple(r.values())
                actual[vals[:2], vals[4:]] += 1
            require(actual == expected, "Exported positions do not match the independent dense check")
            checks["observations"] += actual.total()
    return dict(
        project_sha256=sha256(path.read_bytes()).hexdigest(),
        painted=painted,
        min_span=low,
        max_gap=gap,
        checks=checks,
        orders=summary,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument("--project", type=Path)
    choice.add_argument(
        "--jiang", type=Path, help="Local checkout of SunPengChuan/Ancestral_Brassicaceae_Karyotype"
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    path, source = (
        validate_published(args.jiang, args.output.parent / "case-ACBK") if args.jiang else (args.project, None)
    )
    result = validate(path)
    result["published"] = source
    args.output.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf8")
    print("Verified", result["checks"])


if __name__ == "__main__":
    main()
