"""Reference-only classification of protein pairs distinct from between-accession dosage."""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
import hashlib
import io
from itertools import combinations
import re
import zipfile

from phytoflow import plant_studies
from .tools import need


def classify(same_chromosome, ranks, block, screened, tandem_gap):
    gap = abs(ranks[1]-ranks[0])-1 if same_chromosome and None not in ranks else None
    need(gap is None or gap >= 0, "Distinct copies on one chromosome need distinct gene ranks")
    if gap is not None and gap <= tandem_gap:
        return "tandem", "intervening gene count", gap
    if block:
        return "segmental", "shared duplicated block " + block, gap
    if screened and (not same_chromosome or gap is not None):
        return "dispersed", "nonadjacent and no shared block after screening", gap
    return "unresolved", "additional order or block evidence required", gap


def _blocks(text, targets, cutoff):
    matches = defaultdict(list)
    header = re.compile(r"^# Alignment (\d+): .*?pvalue=(\S+) ")
    current = None
    for line in text.splitlines():
        if line.startswith("#"):
            m = header.match(line)
            need(m, "Invalid alignment header")
            current = (float(m[2]), m[1])
        elif line and current and current[0] <= cutoff:
            x, _, y, _, _ = line.split()
            if x in targets and y in targets:
                matches[frozenset((x, y))].append(current)
    return matches


def context(members, tandem_gap):
    """Read the exact orthogroup/order/self-block files in the checksum-pinned project."""
    if not plant_studies.available():
        return {"status": "reference_archive_unavailable"}, []
    name = "Brassicales.zip"
    wanted = {r["HOG"] for r in members}
    files = {}
    cutoff = .05
    counts, pairs = {}, []
    with zipfile.ZipFile(plant_studies.asset(name)) as project:
        def read(n):
            path = f"inputs/input_{n:03d}.txt"
            raw = project.read(path)
            files[path] = hashlib.sha256(raw).hexdigest()
            return raw.decode("utf-8-sig")

        groups = {r["HOG"]:r for r in csv.DictReader(io.StringIO(read(7)), delimiter="\t")
                  if r["HOG"] in wanted}
        need(groups.keys() == wanted and all(
            r["protein_G"] in groups[r["HOG"]]["Ath"].split(", ") and r["OG"] == groups[r["HOG"]]["OG"]
            for r in members), "Reference HOG membership mismatch")
        for species, order_id, block_id in (("Ath",43,44), ("Bra",23,33)):
            proteins = {h:[p.strip() for p in g[species].split(",") if p.strip()]
                        for h,g in groups.items()}
            targets = {p for ids in proteins.values() for p in ids}
            positions = {}
            for line in read(order_id).splitlines():
                chrom, protein, start, end, _, rank = line.split("\t")
                if protein in targets:
                    need(protein not in positions, "Ambiguous reference protein")
                    positions[protein] = (chrom, int(rank), int(start), int(end))
            need(positions.keys() == targets, "Missing reference position")
            anchors = _blocks(read(block_id), targets, cutoff)
            stats = Counter()
            for h, ids in proteins.items():
                for x, y in combinations(ids, 2):
                    a, b = positions[x], positions[y]
                    hits = sorted(anchors.get(frozenset((x,y)), []))
                    p, block = hits[0] if hits else (None, None)
                    relation, evidence, gap = classify(a[0] == b[0], (a[1], b[1]), block, True, tandem_gap)
                    stats[relation] += 1
                    pairs.append(dict(species=species, HOG=h, OG=groups[h]["OG"], left=x, right=y,
                                      left_chr=a[0], left_order=a[1], left_start=a[2], left_end=a[3],
                                      right_chr=b[0], right_order=b[1], right_start=b[2], right_end=b[3],
                                      gene_gap=gap, relation=relation, evidence=evidence,
                                      best_block=block, block_p=p, matching_blocks=len(hits)))
            counts[species] = dict(proteins=len(targets), pairs=sum(stats.values()), **stats)
    return dict(status="screened", groups=len(groups), species=counts, source=name,
                archive_sha256=plant_studies.verified_index()[name]["sha256"], inputs_sha256=files,
                block_p_max=cutoff, tandem_gap=tandem_gap,
                rule="Within-reference N0 HOG pairs. Tandem first, then exact self-collinearity anchors. "
                     "Dispersed is a residual class. These pairs do not establish a duplication mechanism "
                     "or a change in copy number between accessions."), pairs
