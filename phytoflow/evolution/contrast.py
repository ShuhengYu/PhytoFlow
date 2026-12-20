"""Clade-aware controls. Missing comparisons are explicit, never counted as negative support."""

from __future__ import annotations

from collections import defaultdict

import numpy as np

from .scene import GRID, INK, MUTED, PALETTES, PAPER, Scene, fit, tint


class Contrast:
    """One branch hypothesis, every taxon in tree order. Keep independent runs separate."""

    def __init__(self, analysis, event):
        s = analysis
        self.event = event
        self.start, self.end = event["interval"]
        self.axis = max(self.end, s.view.x_max)
        node = s.tree.bykey[event["branch"]]
        descendants = set(node.tips)
        sisters = set(node.parent.tips) - descendants
        self.reference = s.depth.reference if s.depth else ""
        self.estimated = s.depth.estimated if s.depth else None
        self.span = s.depth.total if s.depth else None
        self.rows = []
        refs = defaultdict(list)
        samples = defaultdict(list)
        if s.depth:
            for ref in s.depth.rows:
                refs[ref["target"]].append(ref)
        for sample in s.samples.values():
            if sample.pair.self_pair:
                samples[sample.pair.left].append(sample)
        for name in s.full_tip_order:
            role = (
                "descendant"
                if name in descendants
                else "outgroup"
                if name in s.out
                else "sister"
                if name in sisters
                else "other"
            )
            # Multiple self-runs / depth runs are never pooled or cross-multiplied.
            # Display independent entries in each column only once.
            for j in range(max(1, len(samples[name]), len(refs[name]))):
                row = dict(
                    taxon=name,
                    role=role,
                    outgroup=name in s.out,
                    first=(j == 0),
                    source="",
                    mode="",
                    method="",
                    hits=None,
                    n=None,
                    median=None,
                    comparison="",
                    blocks=None,
                    double=None,
                    triple=None,
                    bins=[],
                )
                if j < len(samples[name]):
                    a = samples[name][j]
                    n = len(a.values)
                    hits = int(((a.values >= self.start) & (a.values <= self.end)).sum())
                    hist, _ = np.histogram(a.values, bins=96, range=(0, self.axis))
                    row.update(
                        source=a.pair.name,
                        mode=a.mode,
                        method=a.pair.method,
                        hits=hits if n else None,
                        n=n,
                        median=a.fit["median"],
                        bins=hist.tolist(),
                    )
                if j < len(refs[name]):
                    r = refs[name][j]
                    row.update(comparison=r["name"], blocks=r["blocks"], double=r["multi"], triple=r["triple"])
                self.rows.append(row)

    def info(self):
        inside = {r["taxon"] for r in self.rows if r["role"] == "descendant"}
        measured = {r["taxon"] for r in self.rows if r["role"] == "descendant" and r["n"]}
        controls = {r["taxon"] for r in self.rows if r["role"] != "descendant" and r["n"]}
        return dict(
            name=self.event["name"],
            reference=self.reference,
            estimated=self.estimated,
            span=self.span,
            inside=len(inside),
            measured=len(measured),
            controls=len(controls),
            rows=[{k: v for k, v in r.items() if k != "bins"} for r in self.rows],
        )

    def records(self):
        columns = (
            "taxon",
            "role",
            "outgroup",
            "source",
            "mode",
            "method",
            "hits",
            "n",
            "median",
            "comparison",
            "blocks",
            "double",
            "triple",
        )
        yield [
            "event",
            "branch",
            "Ks_low",
            "Ks_high",
            "reference",
            "reference_ranks",
            "estimated_extent",
            *columns[:9],
            "reference_comparison",
            "filtered_blocks",
            "ranks_ge2",
            "ranks_ge3",
        ]
        for r in self.rows:
            yield [
                self.event["name"],
                self.event["branch"],
                self.start,
                self.end,
                self.reference,
                self.span,
                self.estimated,
                *(r[k] for k in columns),
            ]


def contrast_plot(s):
    c = s.contrast
    ev = c.event
    info = c.info()
    h = 328 + 66 * len(c.rows)
    fig = Scene(1310, h, "Branch contrasts", s.study.demo)
    pal = PALETTES[s.view.palette]
    color = {"descendant": pal[0], "sister": pal[1], "other": MUTED, "outgroup": pal[3]}
    fig.heading(
        f"{fit(ev['name'], 185)}   /   {ev['kind']}   /   Ks {c.start:.4g}–{c.end:.4g}   /   "
        f"self Ks available in {info['measured']} of {info['inside']} descendants   /   all taxa"
    )
    x0, x1 = 357, 735
    ref = ("Ref. " + fit(c.reference, 146, 14)) if c.reference else "No reference"
    for x, title in [
        (35, "TAXON"),
        (246, "RELATION"),
        (x0, "SELF Ks"),
        (774, "IN WINDOW / ALL"),
        (985, "MEDIAN"),
        (1105, ref),
    ]:
        fig.text(x, 116, title, 14, MUTED, True)
    for x, text in [(x0, "0"), ((x0 + x1) / 2, f"{c.axis / 2:g}"), (x1, f"{c.axis:g}")]:
        fig.text(x, 143, text, 13, MUTED, False, "middle")
    for j in range(2):
        fig.text(1130 + j * 100, 143, f"≥ {j + 2}", 14, MUTED, True, "middle")
    for i, row in enumerate(c.rows):
        y = 188 + i * 66
        t, role = row["taxon"], row["role"]
        hue = color[role]
        if i % 2 == 0:
            fig.rect(29, y - 31, 1250, 62, PAPER, 6)
        fig.rect(31, y - 20, 4, 40, hue, 1)
        name = s.study.display(t)
        tag = fig.target("branch-link", t, name)
        name_size = 16 if fit(name, 191, 16) == name else 14
        fig.text(45, y - 8, fit(name, 191, name_size), name_size, INK, False, italic=True, hit=tag)
        fig.text(45, y + 14, fit(t, 175, 13), 13, MUTED, hit=tag)
        fig.text(246, y, role.title(), 14, hue, True)
        a = row["source"]
        if a and row["n"]:
            tag = fig.target("self-link", a, f"{a} · {row['mode']} · {row['hits']:,} / {row['n']:,}")
            fig.rect(x0, y - 22, x1 - x0, 44, "#FFFFFF", 2, tag)
            fig.rect(
                x0 + (x1 - x0) * c.start / c.axis,
                y - 22,
                (x1 - x0) * (c.end - c.start) / c.axis,
                44,
                "#FCE6C1",
                0,
                tag,
            )
            fig.line(x0, y + 22, x1, y + 22, GRID, 1, hit=tag)
            width = (x1 - x0) / len(row["bins"])
            peak = max(row["bins"]) or 1
            for k, v in enumerate(row["bins"]):
                if v:
                    height = 41 * v / peak
                    fig.rect(x0 + k * width, y + 22 - height, width - 0.2, height, hue, 0, tag)
            fig.text(774, y - 8, f"{row['hits']:,} / {row['n']:,}", 16, INK, True, hit=tag)
            units = {"blocks": "blocks", "anchors": "anchors", "pairs": "pairs"}
            fig.text(774, y + 14, f"{row['hits'] / row['n']:.1%}   /   {units[row['mode']]}", 13, MUTED, hit=tag)
            fig.text(1010, y, f"{row['median']:.3g}", 16, INK, False, "middle", hit=tag)
        else:
            fig.line(x0, y, x1, y, GRID, 1, True)
            fig.text(774, y, "No valid Ks" if a else "Not supplied", 14, MUTED)
            fig.text(1010, y, "—", 15, MUTED, False, "middle")
        if row["comparison"]:
            tag = fig.target("cross-link", row["comparison"], f"{row['comparison']} · {row['blocks']} blocks")
            for j, k in enumerate(("double", "triple")):
                rate = row[k] / c.span
                x = 1130 + j * 100
                fig.rect(x - 39, y - 16, 78, 32, tint(pal[0], 0.06 + 0.5 * rate), 5, tag)
                fig.text(x, y, f"{rate:.1%}", 16, INK, True, "middle", hit=tag)
        else:
            fig.text(1180, y, "Reference" if t == c.reference else "—", 14, MUTED, False, "middle")
    fig.line(33, h - 101, 1277, h - 101)
    fig.text(
        36,
        h - 74,
        "Each histogram scales to its own maximum. The shaded Ks window is shared, without rate correction. No data is not a zero.",
        15,
        MUTED,
    )
    fig.text(
        36,
        h - 47,
        "Coverage counts distinct partner chromosomes on the reference, without Ks selection. "
        + ("Observed extents only." if c.estimated else "Repeated runs stay separate."),
        15,
        MUTED,
    )
    fig.text(
        36,
        h - 20,
        "Similar Ks values do not establish a shared duplication. Compare synteny, gene trees and independent dating.",
        14,
        MUTED,
    )
    return fig
