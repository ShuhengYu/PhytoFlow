"""Sensitivity of a fixed self-Ks window to matched locus draws and local outgroups.

A whole draw is set aside if even one retained three-point decomposition
contains a negative component or lacks an estimate. Removal of an outgroup
omits only its role as O. It never prunes the tree or re-estimates self Ks.
"""

from __future__ import annotations

from math import ceil

import numpy as np

from .paired_rates import REPLICATES
from .scene import GRID, INK, MUTED, PALETTES, PAPER, WHITE, Scene, fit, tint

STATES = ("between", "open", "conflict", "invalid")
PER_PAGE = 10
EDGES = 12


def components(table, row):
    a, b, o = (row[k] for k in ("focal", "sister", "outgroup"))
    return [table.draws.get(tuple(sorted(pair))) for pair in ((a, b), (a, o), (b, o))]


def draw_records(table):
    yield [
        "focal",
        "sister",
        "local_outgroup",
        "MRCA_leafset",
        "draw",
        "AB",
        "AO",
        "BO",
        "adjusted",
        "status",
        "marker_panel",
    ]
    for r in table:
        if r["flags"]:
            continue
        u, v, w = components(table, r)
        for i, (a, b, o) in enumerate(zip(u, v, w), 1):
            finite = np.isfinite(a + b + o)
            adjusted = a + b - o if finite else None
            reason = "missing" if not finite else "negative" if min(adjusted, a + o - b, b + o - a) < 0 else "ok"
            yield [
                r["focal"],
                r["sister"],
                r["outgroup"],
                r["clade"],
                i,
                *(float(q) if np.isfinite(q) else None for q in (a, b, o, adjusted if finite else np.nan)),
                reason,
                r["panel"],
            ]


def signals(table, rows, window):
    lo, hi = window
    for r in rows:
        if r["flags"]:
            continue
        u, v, w = components(table, r)
        theta = u + v - w
        missing = ~np.isfinite(theta)
        negative = (theta < 0) | (u + w - v < 0) | (v + w - u < 0)
        higher = (theta < lo) & ~np.isclose(theta, lo, rtol=1e-12, atol=1e-12)
        lower = (theta > hi) & ~np.isclose(theta, hi, rtol=1e-12, atol=1e-12)
        yield r["outgroup"], r["clade"], missing, negative, higher, lower


def assess(path, signals, omit):
    """Statuses along tip-to-root edges. All rows at a split must agree for a bound."""
    index = {key: i for i, key in enumerate(path)}
    shape = (len(index), REPLICATES)
    below, above = np.zeros(shape, dtype=bool), np.zeros(shape, dtype=bool)
    unanimous_low, unanimous_high = np.ones(shape, dtype=bool), np.ones(shape, dtype=bool)
    missing, negative = np.zeros(REPLICATES, dtype=bool), np.zeros(REPLICATES, dtype=bool)
    covered = np.zeros(len(index), dtype=np.int32)
    for o, node, absent, neg, low, high in signals:
        if o == omit:
            continue
        i = index[node]
        missing |= absent
        negative |= neg
        covered[i] += 1
        below[i] |= low
        above[i] |= high
        unanimous_low[i] &= low
        unanimous_high[i] &= high

    observed = covered[:, None] > 0
    between = (observed[:-1] & unanimous_low[:-1]) & (observed[1:] & unanimous_high[1:])
    opposite = (
        np.logical_or.accumulate(above, axis=0)[:-1] | np.logical_or.accumulate(below[::-1], axis=0)[::-1][1:]
    )
    status = np.where(opposite, 2, np.where(between, 0, 1)).astype(np.int8)
    invalid = (missing | negative) if covered.any() else np.ones(REPLICATES, dtype=bool)
    status[:, invalid] = 3
    return (
        dict(
            omit=omit,
            trios=int(covered.sum()),
            nodes=int(observed.sum()),
            empty=int(missing.sum()),
            negative=int((negative & ~missing).sum()),
            invalid=int(invalid.sum()),
        ),
        covered,
        status,
    )


def evaluate(table, rows, order, window):
    path = [q["branch"] for q in order] + [order[-1]["parent"]]
    source = list(signals(table, rows, window))
    results = []
    first = None
    for o in ["", *dict.fromkeys(z[0] for z in source)]:
        meta, n, states = assess(path, source, o)
        if first is None:
            first = states
            original = n
        meta["lost"] = [i for i, (a, b) in enumerate(zip(original, n)) if a and not b]
        details = []
        for k, (base, values) in enumerate(zip(first, states)):
            counts = dict(zip(STATES, map(int, np.bincount(values, minlength=4))))
            paired = (base != 3) & (values != 3)
            cross = np.bincount(3 * base[paired] + values[paired], minlength=9).reshape(3, 3)
            details.append(
                dict(
                    **counts,
                    child=int(n[k]),
                    parent=int(n[k + 1]),
                    paired=int(paired.sum()),
                    changed=int((paired & (base != values)).sum()),
                    cross=cross.tolist(),
                )
            )
        results.append((meta, details))
    return results


class Probe:
    def __init__(self, s, rates):
        self.v = v = s.view
        self.out = s.out
        self.order = rates.order
        self.count = rates.window_hits
        self.flagged = sum(bool(r["flags"]) for r in rates.rows)
        self.results = s.study.reuse(
            "rate_probe",
            (v.rate_focal, tuple(v.window)),
            lambda: evaluate(s.study.rates, rates.rows, rates.order, v.window),
        )
        self.path = [q["branch"] for q in self.order] + [self.order[-1]["parent"]]
        keys = self.path[:-1]
        if v.rate_edge not in keys:
            chosen = next(
                (
                    e.branch
                    for e in v.events
                    if e.source == v.rate_series and e.interval == v.window and e.branch in keys
                ),
                None,
            )
            # Initial focus depends on coverage only. Never rank edges by
            # agreement with the user's window.
            details = self.results[0][1]
            default = next(
                (k for k, t in enumerate(details) if t["child"] and t["parent"]),
                next((k for k, t in enumerate(details) if t["child"]), 0),
            )
            v.rate_edge = chosen or keys[default]
        self.edge = keys.index(v.rate_edge)
        self.pages = max(1, ceil((len(self.results) - 1) / PER_PAGE))
        v.rate_probe_page = min(v.rate_probe_page, self.pages)
        self.start = self.edge // EDGES * EDGES

    def visible(self, page):
        offset = (page - 1) * PER_PAGE
        return [0, *range(1 + offset, min(1 + offset + PER_PAGE, len(self.results)))]

    def info(self):
        return dict(
            draws=REPLICATES,
            edge=self.edge,
            pages=self.pages,
            flagged=self.flagged,
            overview=[
                {"name": q["branch"], "between": b["between"], "conflict": b["conflict"], "open": b["open"]}
                for q, b in zip(self.order, self.results[0][1])
            ],
            trials=[dict(m, **d[self.edge], outgroup=m["omit"] in self.out) for m, d in self.results],
        )

    def records(self):
        v = self.v
        yield [
            "source",
            "focal",
            "low",
            "high",
            "window_hits",
            "omit_local_outgroup",
            "is_project_outgroup",
            "flagged_trios",
            "used_trios",
            "observed_nodes",
            "lost_steps",
            "missing_draws",
            "negative_draws",
            "draws",
            "step",
            "branch",
            "parent",
            "child_trios",
            "parent_trios",
            *STATES,
            "jointly_valid",
            "changed",
            *(a + "_to_" + b for a in STATES[:3] for b in STATES[:3]),
        ]
        for m, details in self.results:
            for k, (q, row) in enumerate(zip(self.order, details)):
                o = m["omit"]
                yield [
                    v.rate_series,
                    v.rate_focal,
                    *v.window,
                    self.count,
                    o,
                    o in self.out if o else None,
                    self.flagged,
                    m["trios"],
                    m["nodes"],
                    ",".join(map(str, m["lost"])),
                    m["empty"],
                    m["negative"],
                    REPLICATES,
                    k,
                    q["branch"],
                    q["parent"],
                    row["child"],
                    row["parent"],
                    *(row[z] for z in STATES),
                    row["paired"],
                    row["changed"],
                    *(n for r in row["cross"] for n in r),
                ]


def plot(s):
    v = s.view
    data = s.rates.probe
    pal = PALETTES[v.palette]
    colors = [pal[0], "#839BA8", pal[1] if v.palette == "accessible" else "#C26A41", "#DCE3E6"]
    page = v.rate_probe_page
    visible = data.visible(page)
    keys = range(data.start, min(data.start + EDGES, len(data.order)))
    split = 214 + len(keys) * 39
    extra = 46 * len(visible)
    fig = Scene(1300, split + extra + 232, "Divergence order across locus draws", s.study.demo)
    lo, hi = v.window
    unit = s.samples[v.rate_series].mode
    fig.heading(
        f"{fit(v.rate_series, 275, 15)}    /    Self Ks {lo:g}–{hi:g}  ·  {data.count:,} {unit}    /    "
        f"{REPLICATES} joint marker draws    /    {data.flagged} flagged trios excluded"
    )
    for i, (col, text) in enumerate(
        zip(colors, ("Between splits", "Open boundary", "Opposite order", "Invalid draw"))
    ):
        x = 38 + i * 205
        fig.rect(x, 104, 17, 15, col, 3)
        fig.text(x + 26, 112, text, 15, INK)
    fig.text(1260, 112, "FIXED WINDOW   /   NG86", 13, MUTED, True, "end")

    def table_header(y, name, last):
        fig.text(39, y, name, 13, MUTED, True)
        fig.text(369, y, "CHILD / PARENT", 12, MUTED, True, "middle")
        fig.text(464, y, "ALL DRAWS", 13, MUTED, True)
        for x, label in zip((860, 930, 1005, 1080), ("BETW.", "OPEN", "OPP.", "INV.")):
            fig.text(x, y, label, 13, MUTED, True, "end")
        fig.text(1262, y, last, 13, MUTED, True, "end")

    def row(y, record, hit):
        fig.text(369, y, f"{record['child']} / {record['parent']}", 16, INK, False, "middle", hit=hit)
        x = 464.0
        for i, z in enumerate(STATES):
            if record[z]:
                width = 328 * record[z] / REPLICATES
                fig.rect(x, y - 10, width, 20, colors[i], 0, hit)
                x += width
            fig.text((860, 930, 1005, 1080)[i], y, str(record[z]), 16, INK, i == 0, "end", hit=hit)

    def edge_name(k):
        tips = data.path[k].split("|")
        label = " + ".join(tips) if len(tips) <= 3 else f"{tips[0]} + {len(tips) - 1} taxa"
        return f"{k}    {fit(label, 225, 16)}"

    table_header(163, "EDGE TO   /   STEPS FROM FOCAL", "POINT ± 1 SD")
    title = {"conflict": "Opposite", "between": "Between", "open": "Open"}
    for i, k in enumerate(keys):
        y = 196 + i * 39
        q = data.order[k]
        selected = k == data.edge
        rec = data.results[0][1][k]
        hit = fig.target("rate-edge", k, q["branch"] + " → " + q["parent"])
        fig.rect(34, y - 18, 1232, 36, tint(pal[0], 0.10) if selected else PAPER if not i % 2 else WHITE, 5, hit)
        if selected:
            fig.rect(34, y - 15, 5, 30, pal[0], 2, hit)
        fig.text(50, y, edge_name(k), 16, pal[0] if selected else INK, selected, hit=hit)
        row(y, rec, hit)
        fig.text(1262, y, title[q["status"]], 15, INK, False, "end", hit=hit)
    fig.line(34, split + 9, 1266, split + 9, GRID)
    fig.text(38, split + 37, "Omit one local outgroup   /   " + edge_name(data.edge), 19, INK, True)
    fig.text(1262, split + 37, f"{page} / {data.pages}    ·    OUT = project outgroup", 14, MUTED, False, "end")
    table_header(split + 74, "OMITTED IN OUTGROUP ROLE", "CHANGED / PAIRED")
    for i, k in enumerate(visible):
        m, details = data.results[k]
        rec = details[data.edge]
        o = m["omit"]
        y = split + 112 + i * 46
        hit = fig.target("rate-trial", k, o or "All trios")
        fig.rect(34, y - 20, 1232, 40, PAPER if not i % 2 else WHITE, 6, hit)
        fig.text(50, y, fit(o, 165, 16) if o else "All eligible trios", 16, INK, not o, hit=hit)
        if o in s.out:
            fig.text(228, y, "OUT", 13, "#75589D", True, hit=hit)
        row(y, rec, hit)
        paired = f"{rec['changed']} / {rec['paired']}" if k and rec["paired"] else "—"
        fig.text(1260, y, paired, 16, INK, False, "end", hit=hit)
    for i, text in enumerate(
        [
            "Child / parent counts trios at the two splits. A missing split leaves an open boundary unless another node gives the opposite order.",
            "A draw needs a finite, nonnegative decomposition for every retained trio. Changed counts use draws valid in both runs.",
            "The tree and self window stay fixed. Frequencies describe sensitivity to sampled loci. They do not date or identify a duplication.",
        ]
    ):
        fig.text(38, fig.h - 94 + 28 * i, text, 14, MUTED)
    return fig
