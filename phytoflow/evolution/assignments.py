"""How many one-to-one assignments are compatible with named structural anchors?"""

from __future__ import annotations

from math import factorial

LIMIT = 12


def complete_assignments(masks):
    """Count perfect matchings and their use of each edge in O(k 2^k) time.

    Bit j in row i represents a retained direct link to column j. Every path
    from the empty set to the full column mask represents one permutation.
    Multiplying prefix and suffix counts gives edge occupancy without
    enumerating up to 12! permutations.
    """
    n = len(masks)
    end = (1 << n) - 1
    if not 1 <= n <= LIMIT or any(mask < 0 or mask > end for mask in masks):
        raise ValueError("Invalid assignment matrix")
    suffix = [0] * (end + 1)
    suffix[end] = 1
    for used in range(end - 1, -1, -1):
        options = masks[used.bit_count()] & ~used
        while options:
            add = options & -options
            suffix[used] += suffix[used | add]
            options ^= add
    paths = [[0] * n for _ in range(n)]
    if suffix[0]:
        prefix = [0] * (end + 1)
        prefix[0] = 1
        for used in range(end):
            if not (prefix[used] and suffix[used]):
                continue
            i = used.bit_count()
            options = masks[i] & ~used
            while options:
                add = options & -options
                paths[i][add.bit_length() - 1] += prefix[used] * suffix[used | add]
                prefix[used | add] += prefix[used]
                options ^= add
    return suffix[0], paths


def participants(samples, ranges):
    """Eligibility is based on complete membership, independent of which pages are visible."""
    ids = {t: range(lo, hi + 1) for t, lo, hi in ranges if 2 <= hi - lo + 1 <= LIMIT}
    return {
        p.name: (ids[p.left], ids[p.right])
        for sample in samples.values()
        if (p := sample.pair).source in ("collinearity", "MCScanX")
        and not p.self_pair
        and p.left in ids
        and p.right in ids
        and len(ids[p.left]) == len(ids[p.right])
    }


def evaluate(run, left, right, bad):
    n = len(left)
    raw = [0] * n
    retained = [0] * n
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            r = run.links.get((min(a, b), max(a, b)))
            if r and r.raw:
                raw[i] |= 1 << j
                if r.kept:
                    retained[i] |= 1 << j
    counts = dict(
        comparison=run.pair.name,
        left=run.pair.left,
        right=run.pair.right,
        n=n,
        possible=factorial(n),
        raw_edges=sum(v.bit_count() for v in raw),
        edges=sum(v.bit_count() for v in retained),
        missing=sum(i not in run.present for group in (left, right) for i in group),
        conflict=any(i in bad for group in (left, right) for i in group),
    )
    if counts["conflict"]:
        return dict(**counts, before=None, after=None, forced=None), {}
    after, use = complete_assignments(retained)
    before = after if retained == raw else complete_assignments(raw)[0]
    through = {(min(a, b), max(a, b)): use[i][j] for i, a in enumerate(left) for j, b in enumerate(right)}
    fixed = sum(v == after and v > 0 for v in through.values())
    return dict(**counts, before=before, after=after, forced=fixed), through


class Assignments:
    """Count each comparison on its own. No cross-study edge pooling."""

    def __init__(self, tile, tests):
        self.results = {}
        self.occupancy = {}
        for group in tile.runs.values():
            for run in group:
                name = run.pair.name
                if name in tests:
                    self.results[name], self.occupancy[name] = evaluate(run, *tests[name], tile.bad)

    def view(self, pair):
        return [dict(**value, through=self.occupancy[name].get(pair)) for name, value in self.results.items()]

    def rows(self, grid):
        yield [
            "family",
            "comparison",
            "left",
            "right",
            "copies_each",
            "all_permutations",
            "raw_edges",
            "retained_edges",
            "members_without_context",
            "coordinate_conflict",
            "raw_complete",
            "retained_complete",
            "obligate_pairs",
            "min_length",
            "max_p",
            "member_a",
            "member_b",
            "taxon_a",
            "gene_a",
            "taxon_b",
            "gene_b",
            "using_pair",
            "obligate",
        ]
        for name, r in self.results.items():
            head = [
                grid.family,
                name,
                r["left"],
                r["right"],
                r["n"],
                r["possible"],
                r["raw_edges"],
                r["edges"],
                r["missing"],
                int(r["conflict"]),
                r["before"],
                r["after"],
                r["forced"],
                grid.s.view.min_length,
                grid.s.view.max_p,
            ]
            if r["conflict"]:
                yield [*head, *([None] * 8)]
                continue
            for (a, b), v in sorted(self.occupancy[name].items()):
                yield [
                    *head,
                    a,
                    b,
                    *grid.tile.genes[a],
                    *grid.tile.genes[b],
                    v,
                    int(v == r["after"] and v > 0),
                ]
