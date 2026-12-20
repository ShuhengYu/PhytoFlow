"""Compare reference-conditioned coverage. A missing comparison cannot count as zero."""

from collections import defaultdict

from .depth import Depth
from .scene import GRID, INK, MUTED, PALETTES, PAPER, Scene, fit, tint


class Controls:
    """Preserve each directional experiment, its denominator and a full missingness ledger."""

    def __init__(self, s):
        order = s.full_tip_order or s.study.taxa
        self.refs = [t for t in order if t in s.out]
        targets = [t for t in order if t not in s.out]
        lookup = defaultdict(list)
        self.references, self.rows = [], []
        for ref in self.refs:
            item = dict(
                reference=ref, total=None, chromosomes=None, observed=0, status="missing", covered_targets=0
            )
            if ref in s.references:
                try:
                    d = s.depth if s.depth and s.depth.reference == ref else Depth(s, ref)
                except ValueError:
                    item["status"] = "conflict"
                else:
                    item.update(
                        total=d.total,
                        chromosomes=len(d.lens),
                        status="observed" if d.estimated else "shared" if d.shared else "lens",
                    )
                    covered = set()
                    for row in d.rows:
                        if row["target"] in s.out:
                            continue
                        covered.add(row["target"])
                        lookup[row["target"], ref].append(
                            dict(
                                status=row["extent"],
                                comparison=row["name"],
                                blocks=row["blocks"],
                                one=row["covered"],
                                two=row["multi"],
                                three=row["triple"],
                            )
                        )
                        item["observed"] += 1
                    item["covered_targets"] = len(covered)
            self.references.append(item)

        self.complete = 0
        for taxon in targets:
            present = 0
            for ref in self.references:
                common = dict(taxon=taxon, reference=ref["reference"], total=ref["total"])
                experiments = lookup[taxon, ref["reference"]]
                if experiments:
                    present += 1
                    self.rows.extend(dict(**common, **row) for row in experiments)
                else:
                    self.rows.append(
                        dict(
                            **common,
                            status="conflict" if ref["status"] == "conflict" else "missing",
                            comparison="",
                            blocks=None,
                            one=None,
                            two=None,
                            three=None,
                        )
                    )
            self.complete += int(present == len(self.refs))
        self.targets = len(targets)
        self.observed = sum(item["observed"] for item in self.references)
        self.missing = sum(not r["comparison"] for r in self.rows)

    def info(self):
        return dict(
            references=self.references,
            targets=self.targets,
            complete=self.complete,
            observed=self.observed,
            missing=self.missing,
        )

    def records(self):
        yield [
            "focal_taxon",
            "outgroup",
            "comparison",
            "extent_or_status",
            "reference_ranks",
            "passing_blocks",
            "ranks_ge1",
            "ranks_ge2",
            "ranks_ge3",
            "fraction_ge1",
            "fraction_ge2",
            "fraction_ge3",
        ]
        for r in self.rows:
            counts = [r[k] for k in ("one", "two", "three")]
            yield [
                r["taxon"],
                r["reference"],
                r["comparison"],
                r["status"],
                r["total"],
                r["blocks"],
                *counts,
                *(v / r["total"] if v is not None else None for v in counts),
            ]


def controls_plot(s):
    """One stacked strip per comparison. Exact cumulative shares in the table at right."""
    c = s.controls
    compact = len(c.rows) > 64
    rows = [r for r in c.rows if not compact or r["comparison"]]
    h = max(498, 312 + len(rows) * 50)
    fig = Scene(1330, h, "Outgroup comparison", s.study.demo)
    pal = PALETTES[s.view.palette]
    shades = [tint(pal[0], 0.43), pal[0], pal[1], "#E7ECEF"]
    fig.heading(
        f"{len(c.refs)} outgroups   /   {c.complete} of {c.targets} focal taxa compared with every reference"
        f"   /   {c.observed} runs   /   {c.missing} missing or incompatible"
    )
    start, width = 507, 421
    for x, name in [(35, "FOCAL TAXON"), (257, "OUTGROUP"), (484, "RANKS"), (start, "DISTINCT TARGET CHROMOSOMES")]:
        fig.text(x, 137, name, 14, MUTED, True, align="end" if x == 484 else "start")
    for j, label in enumerate(["≥ 1", "≥ 2", "≥ 3", "BLOCKS"]):
        fig.text(1013 + 90 * j, 137, label, 14, MUTED, True, "end")
    previous = None
    alternating = False
    for i, r in enumerate(rows):
        y = 183 + i * 50
        target, ref, total = r["taxon"], r["reference"], r["total"]
        new = target != previous
        if new:
            alternating = not alternating
            fig.line(32, y - 25, 1298, y - 25, GRID)
        if alternating:
            fig.rect(32, y - 24, 1266, 48, PAPER, 2)
        if new:
            fig.text(39, y, fit(s.study.display(target), 203, 16), 16, INK, True, italic=True)
        previous = target
        active = r["comparison"]
        dest = fig.target("cross-link", active, active) if active else -1
        refhit = fig.target("out-ref", ref, ref) if total else -1
        fig.point(264, y, 5, pal[c.refs.index(ref) % len(pal)], refhit)
        fig.text(279, y, fit(ref, 102, 15), 15, INK, True, hit=refhit)
        if total:
            mark = {"observed": "*", "shared": "†"}.get(r["status"], "")
            fig.text(484, y, fit(f"{total:,}" + mark, 108, 15), 15, MUTED, False, "end", hit=refhit)
        if not active:
            why = "Conflicting reference lengths" if r["status"] == "conflict" else "Not supplied"
            fig.line(start, y, start + 29, y, GRID, 2)
            fig.text(start + 44, y, why, 15, MUTED)
            continue
        counts = [r["one"], r["two"], r["three"]]
        freq = [counts[0] - counts[1], counts[1] - counts[2], counts[2], total - counts[0]]
        x = start
        for j, n in enumerate(freq):
            w = n * width / total
            if n:
                fig.rect(x, y - 9, w, 18, shades[j], hit=dest)
                x += w
        for j, n in enumerate(counts):
            fig.text(1013 + 90 * j, y, f"{100 * n / total:.1f}%", 16, INK, j == 2, "end", hit=dest)
        fig.text(1283, y, f"{r['blocks']:,}", 15, MUTED, False, "end", hit=dest)

    y = h - 119
    fig.line(32, y - 14, 1298, y - 14, GRID)
    fig.text(36, y + 13, "BLOCK-SPAN DEPTH", 14, MUTED, True)
    for j, label in enumerate(["1", "2", "≥ 3", "Uncovered"]):
        x = 221 + j * 83
        fig.rect(x, y + 4, 24, 18, shades[j], 3)
        fig.text(x + 33, y + 13, label, 15)
    fig.text(662, y + 13, "* Observed extent only      † Lengths supplied by another comparison", 14, MUTED)
    fig.text(
        36,
        h - 65,
        "Each denominator is specific to its reference. Coverage includes zero-depth ranks. Depth does not measure ploidy.",
        15,
        MUTED,
    )
    note = (
        "Only available runs shown. The TSV lists missing comparisons and reference conflicts."
        if compact
        else "Missing comparisons are blank. Each row is independent. Only block length and P filters are applied."
    )
    fig.text(36, h - 34, note, 15, MUTED)
    if not rows:
        fig.text(36, 196, "No compatible reference lengths. Check the outgroup inputs.", 17, INK)
    return fig
