"""Descriptive junction and CDS boundary checks against the supplied reference.

Never calls a gene predictor or changes an input model. All intervals are half open internally.
"""

from __future__ import annotations

import itertools
import mmap
import tempfile
from collections import Counter
from contextlib import contextmanager

from .model import Study, ratio, require

REVERSE = bytes.maketrans(b"ACGTRYSWKMBDHVN", b"TGCAYRSWMKVHDBN")
BASES = frozenset(b"ACGT")
STOPS = {b"TAA", b"TAG", b"TGA"}


def _rev(data):
    return data.translate(REVERSE)[::-1]


@contextmanager
def paired_reference(study: Study):
    """Scratch space for random access, removed before assembling any report."""
    if not (
        study.options.boundaries and {"assembly", "annotation"} <= study.files.keys()
    ):
        yield
        return
    with tempfile.TemporaryFile(dir=study.out) as raw:
        study.scratch = raw
        try:
            yield
        finally:
            study.scratch = None


@contextmanager
def inspect_bases(study):
    if study.scratch is None or not study.scratch.tell():
        yield None
        return
    study.scratch.flush()
    with mmap.mmap(study.scratch.fileno(), 0, access=mmap.ACCESS_READ) as ref:
        yield Audit(study, ref)


def _triplet(ref, offset, parts, reverse, first):
    # Fetch at most three bases, even when a codon spans two or three CDS rows.
    keep = b""
    for a, b, _, _ in parts if first else reversed(parts):
        size = min(b - a, 3 - len(keep))
        start = a if first != reverse else b - size
        piece = ref[offset + start : offset + start + size]
        if reverse:
            piece = _rev(piece)
        keep = keep + piece if first else piece + keep
        if len(keep) == 3:
            break
    return keep


def _score(triplet, targets, hit):
    if not BASES.issuperset(triplet):
        return "ambiguous"
    return hit if triplet in targets else "other"


class Audit:
    def __init__(self, study, ref):
        self.study = study
        self.ref = ref
        self.sites = {}
        self.calls = []
        self.counts = {
            k: Counter() for k in ("junction", "CDS_status", "initial", "terminal")
        }

    def observe(self, key, rec, exons, cds, cds_bp, overlap, outside, errors):
        for (_, left), (right, _) in itertools.pairwise(exons):
            site = (rec.seq, left, right, rec.strand)
            if site in self.sites:
                self.sites[site][1] += 1
            else:
                require(
                    len(self.sites) < 2_000_000,
                    "Too many unique junctions / 请按染色体拆分或关闭边界核对",
                )
                self.sites[site] = [key, 1]
        if not cds:
            return
        first = last = None
        if rec.strand not in ("+", "-"):
            status = "strand_unknown"
        elif overlap:
            status = "overlap"
        elif outside:
            status = "outside_exons"
        elif any(phase is None for _, _, phase, _ in cds):
            status = "phase_missing"
        elif errors:
            status = "phase_review"
        elif cds[0][2] != 0 or cds_bp < 6 or cds_bp % 3:
            status = "partial_or_short"
        else:
            status = "checked"
            offset = self.study.seqs[rec.seq].offset
            reverse = rec.strand == "-"
            first = _score(
                _triplet(self.ref, offset, cds, reverse, True), {b"ATG"}, "ATG"
            )
            last = _score(
                _triplet(self.ref, offset, cds, reverse, False), STOPS, "standard_stop"
            )
            self.counts["initial"][first] += 1
            self.counts["terminal"][last] += 1
        self.counts["CDS_status"][status] += 1
        self.calls.append(
            [
                key,
                rec.seq,
                min(cds[0][0], cds[-1][0]) + 1,
                max(cds[0][1], cds[-1][1]),
                rec.strand,
                cds_bp,
                status,
                first,
                last,
            ]
        )

    def junctions(self):
        for (name, start, end, strand), (key, n) in self.sites.items():
            if strand not in ("+", "-"):
                label = "strand_unknown"
            elif end - start < 4:
                label = "short"
            else:
                offset = self.study.seqs[name].offset
                signal = (
                    self.ref[offset + start : offset + start + 2]
                    + self.ref[offset + end - 2 : offset + end]
                )
                if strand == "-":
                    signal = _rev(signal)
                if not BASES.issuperset(signal):
                    label = "ambiguous"
                else:
                    label = {b"GTAG": "GT-AG", b"GCAG": "GC-AG", b"ATAC": "AT-AC"}.get(
                        signal, "other"
                    )
            self.counts["junction"][label] += 1
            yield name, start + 1, end, strand, end - start, label, n, key

    def finish(self):
        study = self.study
        study.progress("boundaries", 0)
        if not (self.sites or self.calls):
            return
        if self.sites:
            study.table(
                "junctions",
                "sequence start_1 end_1 strand length_bp motif transcripts example_transcript",
                self.junctions(),
            )
        if self.calls:
            study.table(
                "cds_boundaries",
                "transcript sequence start_1 end_1 strand CDS_bp status initial terminal",
                self.calls,
            )
        tab = []
        for key, counter in self.counts.items():
            for name, n in sorted(
                counter.items(), key=lambda pair: (-pair[1], pair[0])
            ):
                tab.append([key, name, n, counter.total(), ratio(n, counter.total())])
        study.table("boundary_summary", "measure category count denominator pct", tab)
        study.data["boundaries"] = {
            key: dict(values) for key, values in self.counts.items()
        }
