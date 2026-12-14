"""Audit family-member maps against native WGDI coordinates, N0 and CAFE5 counts.

Use a project containing normalized WGDI rank tables for all fitted taxa.
Coordinates are checked by taxon and gene ID. Counts on both ends of each
branch are read independently of the change matrix. No input code is run.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import sys
from collections import Counter
from copy import copy
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from validate_cafe5_runs import check, independent_topology

from phytoflow.core.archive_data import digest
from phytoflow.evolution import report
from phytoflow.evolution.locations import Locations, normalize
from phytoflow.evolution.models import LocationQuery


def audit(file):
    raw = file.read_bytes()
    s = report.restore(raw)
    p = s.study.project
    sources = s.study.sources

    def rows(k):
        return csv.reader(io.StringIO(sources[k].data.decode("utf-8-sig")), delimiter="\t", quoting=csv.QUOTE_NONE)

    topology = independent_topology(sources[p.report].data.decode("utf8"))
    clade, parent, tag, leaves = topology
    c = rows(p.counts)
    keys = next(c)
    counts = {r[0]: [int(x) for x in r[1:]] for r in c}
    axes = {}
    for pair in p.pairs:
        for name, slot in [(pair.left, pair.gff1), (pair.right, pair.gff2)]:
            if not slot:
                continue
            seqs = axes.setdefault(name, {})
            for r in rows(slot):
                if not r or r[0].startswith("#"):
                    continue
                check(len(r) >= 6 and r[5].isdigit(), "Need normalized WGDI coordinates.")
                pos = r[0], int(r[5])
                check(seqs.setdefault(r[1], pos) == pos, "Overlapping coordinate inputs disagree.")
    table = rows(p.orthogroups)
    species = next(table)[3:]
    check(set(species) == set(axes) == set(leaves), "Audit requires coordinates and full CAFE tip counts.")
    placed = {name: {} for name in species}
    expected = Counter()
    outside = Counter()
    seen = set()
    for row in table:
        family = row[0]
        if family not in counts:
            continue
        seen.add(family)
        for t, cell in zip(species, row[3:]):
            genes = [g.strip() for g in cell.split(",") if g.strip()]
            check(len(genes) == counts[family][keys.index(tag[leaves[t]]) - 1], "Observed member count differs.")
            expected[t] += len(genes)
            for g in genes:
                if g in axes[t]:
                    check(g not in placed[t], "Unexpected duplicate member")
                    placed[t][g] = (*axes[t][g], family)
                else:
                    outside[t] += 1
    check(len(seen) == len(counts), "Missing family in N0")
    placements = sum(len(a) for a in placed.values())
    evidence = {}
    for child, ancestor in parent.items():
        k = clade[child]
        i = keys.index(tag[child]) - 1
        j = keys.index(tag[ancestor]) - 1
        changes = {key: vals[i] - vals[j] for key, vals in counts.items()}
        families = Counter((delta > 0) - (delta < 0) for delta in changes.values())
        audit_row = evidence[k] = dict(
            parent=clade[ancestor], expanded=families[1], contracted=families[-1], species={}
        )
        for t in species:
            b = copy(s)
            b.view = s.view.model_copy(
                update={"locations": LocationQuery(branch=k, species=t, direction="all"), "chart": "locations"}
            )
            normalize(b)
            data = Locations(b)
            check((data.family_gain, data.family_loss) == (families[1], families[-1]), "Family totals differ.")
            expected_bins = Counter()
            seen = set()
            dirs = Counter()
            ledger = data.records()
            next(ledger)
            for line in ledger:
                _, _, taxon, _, _, _, chrom, rank, gene, fam, a, z, change, _, _ = line
                check(taxon == t and gene not in seen and placed[t][gene] == (chrom, rank, fam), "Wrong member.")
                seen.add(gene)
                check(counts[fam][i] == z and counts[fam][j] == a and change == changes[fam], "Wrong edge counts.")
                sign = (change > 0) - (change < 0)
                expected_bins[chrom, 1 + (rank - 1) // data.width * data.width, sign] += 1
                dirs[sign] += 1
            check(len(seen) == len(placed[t]) == data.taxa[t]["placed"], "Incorrect mapped denominator.")
            check(data.taxa[t]["unplaced"] == outside[t], "Unmapped denominator differs.")
            n = 0
            records = data.windows()
            next(records)
            for _, _, _, chrom, start, _stop, total, up, down, stable in records:
                n += 1
                check(total == up + down + stable, "Total not conserved.")
                check(
                    [up, down, stable] == [expected_bins.pop((chrom, start, x), 0) for x in (1, -1, 0)],
                    "Incorrect bin.",
                )
            check(not expected_bins, "Omitted window")
            audit_row["species"][t] = dict(
                expanded_members=dirs[1],
                contracted_members=dirs[-1],
                unchanged_members=dirs[0],
                placed=len(seen),
                observed=expected[t],
                bin_width=data.width,
                bins=n,
            )
    return dict(
        sha256=digest(raw),
        taxa=len(species),
        families=len(counts),
        branches=len(parent),
        observed=sum(expected.values()),
        unmapped=sum(outside.values()),
        placed=placements,
        member_edges=placements * len(parent),
        checks=evidence,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("project", type=Path)
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    result = audit(args.project)
    args.output.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print({k: v for k, v in result.items() if k != "checks"})
