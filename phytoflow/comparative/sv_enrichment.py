"""Chromosome-wise circular shifts of the complete SV panel against fixed annotations."""
from __future__ import annotations

from collections import Counter, defaultdict
import csv

import numpy as np

from .statistics import adjust
from .sv_io import TYPES
from .sv_regions import REGIONS, merge
from .tools import need
from .variation_stats import export

N_SHIFT = 999
HEAD = ("svtype region events observed annotated_genes covered_bp status seed permutations "
        "null_mean null_min null_max fold extreme p q")


def circular_hits(spans, start, size, shift, length):
    """Rows are randomizations, columns are intervals. Split neither crossing nor touching events."""
    lo = np.asarray([x for x, _ in spans] + [spans[0][0]+length], dtype=np.int64)
    hi = np.asarray([y for _, y in spans], dtype=np.int64)
    pos = (start[None, :]+shift[:, None]) % length
    # The first region ending strictly after each start may be on the next turn.
    nearest = lo[np.searchsorted(hi, pos, side="right")]
    return nearest < pos+size[None, :]


class Enrichment:
    def __init__(self):
        self.blocks = defaultdict(list)
        self.observed = Counter()

    def observe(self, event, overlaps):
        typ = event["svtype"]
        key = (typ, event["chrom"], event["chrom2"])
        self.blocks[key].append((event["start0"], event["end0"], event["start2"] or 0))
        # Count the union of gene hits once per event and region, including paired breakends.
        for role in {r for hit in overlaps.values() for r in hit["roles"]}:
            self.observed[typ, role] += 1

    def run(self, index, folder, seed, cancelled, *, independent):
        needed = defaultdict(set)
        totals = Counter()
        for (typ, c, mate), records in self.blocks.items():
            totals[typ] += len(records)
            needed[typ].add(c)
            if mate:
                needed[typ].add(mate)
        active = sorted({c for names in needed.values() for c in names})
        unknown = {c for c in active if c not in index.limits or index.limits[c][0] != 0}
        # Keep a reproducible record of shifts even when only some event types have bounds.
        rng = np.random.Generator(np.random.PCG64(seed))
        shifts = {}
        lengths = {}
        with (folder/"sv_shifts.tsv").open("w", encoding="utf-8", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(["chrom", "length", "offsets_bp"])
            if independent and len(active) <= 4096:
                for c in active:
                    if c in unknown:
                        continue
                    length = lengths[c] = index.limits[c][1]
                    offsets = rng.integers(length, size=N_SHIFT, dtype=np.int64)
                    shifts[c] = np.concatenate(([0], offsets))
                    writer.writerow([c, length, ",".join(map(str, offsets.tolist()))])
        rows = []
        for role in REGIONS:
            annotated = 0
            all_spans = defaultdict(list)
            interiors = defaultdict(list)
            for gid, features in index.ranges.items():
                spans = features[role]
                if spans is None:
                    continue
                annotated += 1
                chrom = index.genes[gid]["seqid"]
                all_spans[chrom].extend(spans)
                # Trim before merging: adjacent gene boundaries are never interior insertion sites.
                interiors[chrom].extend((x+1, y) for x, y in spans if x+1 < y)
            normal = {c: merge(s) for c, s in all_spans.items() if s}
            cuts = {c: merge(s) for c, s in interiors.items() if s}
            bp = sum(y-x for spans in normal.values() for x, y in spans)
            for typ in sorted(TYPES):
                need(not cancelled(), "Cancelled / 任务已停止")
                n = totals[typ]
                obs = self.observed[typ, role] if annotated else None
                state = ("no_events" if not n else "unassessed" if not annotated else
                         "empty_region" if not bp else "selection_unverified" if not independent else
                         "missing_bounds" if unknown & needed[typ] else
                         "too_many_contigs" if len(active) > 4096 else "tested")
                row = dict(svtype=typ, region=role, events=n, observed=obs, annotated_genes=annotated,
                           covered_bp=bp if annotated else None, status=state, seed=seed, permutations=0,
                           null_mean=None, null_min=None, null_max=None, fold=None, extreme=None, p=None)
                rows.append(row)
                if state != "tested":
                    continue
                counts = self._randomize(typ, cuts if typ == "INS" else normal, shifts, lengths, cancelled)
                need(counts[0] == obs, "Shift reference count disagrees with SV intersections / 置换基准与重叠数不符")
                null = counts[1:]
                mean = float(null.mean())
                extreme = int((null >= obs).sum())
                row.update(permutations=N_SHIFT, null_mean=mean, null_min=int(null.min()),
                           null_max=int(null.max()), fold=obs/mean if mean else None,
                           extreme=extreme, p=(extreme+1)/(N_SHIFT+1))
        adjust(rows, "p", "q")
        export(folder, "sv_enrichment", rows, HEAD)
        return rows

    def _randomize(self, typ, ranges, shifts, lengths, cancelled):
        counts = np.zeros(N_SHIFT+1, dtype=np.int64)
        for (kind, c, mate), records in self.blocks.items():
            if kind != typ or not (ranges.get(c) or ranges.get(mate)):
                continue
            for first in range(0, len(records), 256):
                need(not cancelled(), "Cancelled / 任务已停止")
                a, b, pos = np.asarray(records[first:first+256], dtype=np.int64).T
                mask = np.zeros((N_SHIFT+1, len(a)), dtype=bool)
                if ranges.get(c):
                    mask |= circular_hits(ranges[c], a, np.maximum(b-a, 1), shifts[c], lengths[c])
                if ranges.get(mate):
                    mask |= circular_hits(ranges[mate], pos, np.ones_like(pos), shifts[mate], lengths[mate])
                counts += mask.sum(axis=1)
        return counts
