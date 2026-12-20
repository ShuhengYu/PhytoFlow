"""Native SVG figures. Coordinates, colors and path data are generated internally."""

from __future__ import annotations

import math
from html import escape

INK, MUTED, LINE = "#183934", "#506a65", "#dce5e2"
GREEN, BLUE, GOLD, PINK, PURPLE = "#007461", "#2566a6", "#b97400", "#c84e51", "#76468f"
TRACKS = [
    (2, "GC · % ACGT", GREEN),
    (3, "Gene span · %", BLUE),
    (4, "CDS · %", GOLD),
    (5, "Repeat · %", PURPLE),
    (6, "Depth · ×", "#b84757"),
]


def short(value, n=19):
    return value if len(value) <= n else value[: n - 6] + "…" + value[-5:]


def units(n):
    return (
        (1e9, "Gb")
        if n >= 1e9
        else (1e6, "Mb")
        if n >= 1e6
        else (1e3, "kb")
        if n >= 1e3
        else (1, "bp")
    )


class Canvas:
    def __init__(self, title, subtitle, height):
        self.rows = [
            (
                f'<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="{height}" '
                f'viewBox="0 0 1040 {height}"><title>{escape(title)}</title>'
                f'<rect width="1040" height="{height}" fill="white"/>'
                '<g font-family="Arial, Helvetica, sans-serif">'
            )
        ]
        self.text(32, 39, title, 23, weight=700)
        self.text(32, 64, subtitle, 14, MUTED)

    def text(self, x, y, value, size=14, color=INK, anchor="start", weight=400):
        self.rows.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" font-weight="{weight}" '
            f'fill="{color}" text-anchor="{anchor}">{escape(str(value))}</text>'
        )

    def line(self, x, y, x2, y2, color=LINE, w=1):
        self.rows.append(
            f'<path d="M{x:.2f},{y:.2f} L{x2:.2f},{y2:.2f}" stroke="{color}" stroke-width="{w}"/>'
        )

    def rect(self, x, y, width, height, color):
        self.rows.append(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{width:.2f}" height="{height:.2f}" fill="{color}"/>'
        )

    def dot(self, x, y, r, color):
        self.rows.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{color}"/>')

    def finish(self):
        return "".join(self.rows) + "</g></svg>"


def profiles(data):
    a = data["assembly"]
    opt = data["options"]
    compare = "fragments" in a
    fig = Canvas(
        "Assembly continuity",
        "Nx uses the total for each series. Rank is one-based. "
        + (
            f"Fragments split at runs of at least {opt['gap_min']} Ns."
            if compare
            else "FAI lengths only."
        ),
        428,
    )
    ymax = a["records"]["max_bp"]
    scale, u = units(ymax)
    fig.text(90, 105, f"Length ({u})", 14, MUTED)
    for i in range(5):
        y = 344 - i * 55
        fig.text(75, y + 5, f"{ymax / scale * i / 4:.3g}", 13, MUTED, "end")
        fig.line(90, y, 990, y)
    for x in range(0, 101, 10):
        fig.text(90 + 9 * x, 368, x, 13, MUTED, "middle")
    for i, (k, label, c) in enumerate(
        (("records", "Input records", GREEN), ("fragments", "Fragments", BLUE))
    ):
        if k not in a or not a[k]["count"]:
            continue
        stats = a[k]
        fig.line(350 + 326 * i, 100, 372 + 326 * i, 100, c, 4)
        fig.text(
            382 + 326 * i,
            105,
            f"{label}   N50  {stats['N50'] / scale:.4g} {u}",
            15,
            c,
            weight=600,
        )
        path = f"M90,{344 - 220 * stats['Nx'][0][0] / ymax:.3f}"
        for j, (length, _) in enumerate(stats["Nx"], 1):
            path += f" V{344 - 220 * length / ymax:.3f} H{90 + 9 * j}"
        fig.rows.append(
            f'<path d="{path}" fill="none" stroke="{c}" stroke-width="2.6"/>'
        )
        for x in (50, 90):
            fig.dot(90 + 9 * x, 344 - 220 * stats["N" + str(x)] / ymax, 4, c)
    fig.text(540, 402, "Cumulative share of total length (%)", 15, INK, "middle")
    return fig.finish()


def gc_depth(data):
    pairs = data["gc_depth"]["values"]
    dx, dy = 846, 300
    maximum = max((y for x, y in pairs), default=1) or 1
    fig = Canvas(
        "GC and read depth",
        f"Every {data['gc_depth']['step']}th window with both measurements "
        f"available at the sampled positions · {len(pairs):,} shown. Missing depth is excluded.",
        502,
    )
    for i in range(6):
        x = 104 + dx * i / 5
        y = 402 - dy * i / 5
        fig.line(104, y, 104 + dx, y)
        fig.text(90, y + 5, f"{maximum * i / 5:.3g}", 13, MUTED, "end")
        fig.text(x, 428, i * 20, 13, MUTED, "middle")
    fig.text(104, 92, "Mean depth (×)", 14)
    fig.rows.append('<g opacity="0.52">')
    for gc, d in pairs:
        fig.dot(104 + dx * gc / 100, 402 - dy * d / maximum, 3, GREEN)
    fig.rows.append("</g>")
    fig.text(527, 467, "GC (% of ACGT)", 15, INK, "middle")
    return fig.finish()


def functions(data):
    info = data["functions"]
    rows = [info["union"]] + sorted(info["sources"], key=lambda r: -r[1])[:16]
    fig = Canvas(
        "Functional coverage by source",
        f"Unique genes with ≥1 hit. Union plus {len(rows) - 1} of {len(info['sources'])} sources. "
        "Overlapping counts must not be added.",
        165 + len(rows) * 36,
    )
    for i in range(5):
        x = 238 + 132 * i
        fig.text(x, 106, f"{i * 25}%", 13, MUTED, "middle")
        fig.line(x, 114, x, 123 + 36 * len(rows))
    for i, (db, hits, all_genes, pct, *_) in enumerate(rows):
        y = 140 + 36 * i
        fig.text(34, y + 4, short(db, 21), 14, weight=700 if not i else 400)
        fig.rect(238, y - 10, 5.28 * (pct or 0), 18, GREEN if i else BLUE)
        fig.text(
            990,
            y + 4,
            f"{hits:,} / {all_genes:,}   ·   {pct:.2f}%" if pct is not None else "n/a",
            14,
            anchor="end",
        )
    return fig.finish()


def circular(data):
    rows = data["tracks"]
    width = sum(s["length"] for s in rows)
    fig = Canvas(
        "Genome overview",
        f"{len(rows)} longest sequences · {width:,} bp displayed. Arc length follows sequence length. "
        "The sequence key is ordered clockwise.",
        820,
    )
    tracks = [
        t
        for t in TRACKS
        if any(b[t[0]] is not None for seq in rows for b in seq["bands"])
    ]
    max_depth = max((b[6] or 0 for s in rows for b in s["bands"]), default=0) or 1
    cx, cy = 370, 439
    gap = 0.018
    unit = (math.tau - gap * len(rows)) / width

    def point(angle, r):
        return cx + math.cos(angle) * r, cy + math.sin(angle) * r

    def arc(start, end, radius, stroke, c):
        x, y = point(start, radius)
        xx, yy = point(end, radius)
        fig.rows.append(
            f'<path d="M{x:.3f},{y:.3f} A{radius},{radius} 0 {int(end - start > math.pi)} 1 {xx:.3f},{yy:.3f}" fill="none" stroke="{c}" stroke-width="{stroke}"/>'
        )

    start = -math.pi / 2 + gap / 2
    fig.text(754, 111, "Sequence", 14, MUTED)
    fig.text(1006, 111, "Mb", 14, MUTED, "end")
    for i, seq in enumerate(rows):
        stop = start + seq["length"] * unit
        color = (GREEN, BLUE, PURPLE, GOLD)[i % 4]
        arc(start, stop, 296, 15, color)
        for b in seq["bands"]:
            for j, (k, _, palette) in enumerate(tracks):
                arc(
                    start + b[0] * unit,
                    start + b[1] * unit,
                    266 - 31 * j,
                    26,
                    _tint(
                        palette,
                        b[k] / (max_depth if k == 6 else 100)
                        if b[k] is not None
                        else None,
                    ),
                )
        for a, b in seq["centromeres"]:
            arc(start + a * unit, start + b * unit, 296, 15, "#f6cb50")
        for v in seq["gap_bins"]:
            angle = start + (stop - start) * v / 800
            fig.line(*point(angle, 305), *point(angle, 312), PINK, 1.35)
        if stop - start > 0.084:
            fig.text(
                *_move(point((start + stop) / 2, 327), 5),
                i + 1,
                14,
                color,
                "middle",
                600,
            )
        y = 138 + i * 25
        fig.text(742, y, i + 1, 13, color, "end", 700)
        fig.text(754, y, short(seq["sequence"], 19), 13)
        fig.text(1006, y, f"{seq['length'] / 1e6:.4g}", 13, anchor="end")
        start = stop + gap
    h = cy - 13 * len(tracks)
    fig.text(cx, h - 10, "Outer to inner", 14, MUTED, "middle")
    for j, (k, label, c) in enumerate(tracks):
        y = h + 18 + j * 26
        fig.rect(cx - 71, y - 11, 12, 12, c)
        fig.text(cx - 49, y, label if k != 6 else f"Depth ≤ {max_depth:.3g}×", 14)
    fig.text(
        34,
        782,
        "Darker shades indicate larger values (fractions, 0–100%). Gray bands indicate missing data.",
        14,
        MUTED,
    )
    fig.text(
        34,
        804,
        "Red ticks mark binned gap starts. Gold overlays mark imported centromere candidates.",
        14,
        MUTED,
    )
    return fig.finish()


def _move(point, dy):
    return point[0], point[1] + dy


def boundaries(data):
    d = data["boundaries"]
    sections = [
        ("junction", "Unique intron boundaries", GREEN),
        ("CDS_status", "Transcripts with CDS", BLUE),
        ("initial", "Initial triplet · checked models", GOLD),
        ("terminal", "Terminal triplet · checked models", PURPLE),
    ]
    labels = {
        "other": "Other unambiguous",
        "short": "Under four bases",
        "ambiguous": "Ambiguous bases",
        "strand_unknown": "Unknown strand",
        "overlap": "Overlapping CDS",
        "outside_exons": "Outside exons",
        "phase_missing": "Missing phase",
        "phase_review": "Phase needs review",
        "partial_or_short": "Partial or short",
        "checked": "Checked",
        "standard_stop": "TAA / TAG / TGA",
    }
    height = 162 + sum(42 + 28 * len(counts) for counts in d.values() if counts)
    fig = Canvas(
        "Annotation boundaries",
        "Observed against the reference in transcript orientation. Each section uses its own denominator.",
        height,
    )
    y = 86
    for k, title, color in sections:
        count = d[k]
        n = sum(count.values())
        if not n:
            continue
        y += 29
        fig.text(34, y, title, 16, color, weight=700)
        fig.text(999, y, f"n = {n:,}", 15, INK, "end")
        for key, value in sorted(count.items(), key=lambda q: (-q[1], q[0])):
            y += 28
            fig.text(42, y, labels.get(key, key), 14)
            fig.rect(268, y - 13, 490, 14, "#eef3f1")
            fig.rect(268, y - 13, 490 * value / n, 14, color)
            fig.text(884, y, f"{value:,}", 14, INK, "end")
            fig.text(
                997,
                y,
                "< 0.01%" if value * 10000 < n else f"{value * 100 / n:.2f}%",
                14,
                MUTED,
                "end",
            )
        y += 13
    fig.text(
        34,
        height - 44,
        "Introns are deduplicated by sequence, strand and interval. Rare motifs are not necessarily errors.",
        14,
        MUTED,
    )
    fig.text(
        34,
        height - 21,
        "A terminal stop can be annotated outside the CDS. These counts do not establish protein completeness.",
        14,
        MUTED,
    )
    return fig.finish()


def intersections(data):
    """Disjoint source signatures, with no-hit genes shown separately."""
    sources = [r[0] for r in data["functions"]["sources"]]
    no_hits = data["functions"]["union"][2] - data["functions"]["union"][1]
    rows = [r for r in data["tables"]["functional_intersections"]["preview"] if r[1]][
        :10
    ]
    if not rows or not 2 <= len(sources) <= 10:
        return None
    height = 354 + len(sources) * 34
    fig = Canvas(
        "Exact functional intersections",
        f"Each gene enters one combination. Up to 10 largest nonempty intersections. No hit in any source: {no_hits:,} genes.",
        height,
    )
    n = len(rows)
    dx = min(138, 740 / n)
    x0 = 247 + dx / 2
    hi = max(r[2] for r in rows)
    fig.text(32, 110, "Assigned genes", 15, weight=600)
    fig.line(237, 242, 256 + dx * n, 242, LINE)
    for j, source in enumerate(sources):
        pos = 279 + 34 * j
        if j % 2 == 0:
            fig.rect(30, pos - 17, 975, 34, "#f6f9f7")
        fig.text(220, pos + 5, short(source, 18), 14, INK, "end")
    for i, (signature, _, count, *_) in enumerate(rows):
        x = x0 + i * dx
        h = 119 * count / hi
        width = min(48, dx * 0.6)
        fig.rect(x - width / 2, 242 - h, width, h, GREEN)
        fig.text(x, 230 - h, f"{count:,}", 13, INK, "middle", 600)
        active = [j for j, bit in enumerate(signature[1:]) if bit == "1"]
        if len(active) > 1:
            fig.line(x, 279 + 34 * active[0], x, 279 + 34 * active[-1], INK, 2.8)
        for j in range(len(sources)):
            fig.dot(x, 279 + 34 * j, 6.5, INK if j in active else "#d6e1dd")
        fig.text(x, 285 + 34 * len(sources), signature, 10, MUTED, "middle")
    fig.text(
        35,
        height - 24,
        "Filled dots indicate all sources with a hit. Look up the combination ID in gene_hits.tsv to inspect members.",
        14,
        MUTED,
    )
    return fig.finish()


def repeat_plot(data):
    stats = data["repeats"]
    items = stats["top"]
    n = len(items)
    total = data["assembly"]["records"]["span_bp"]
    fig = Canvas(
        "Repeat intervals by class",
        f"{stats['bp']:,} bp in the union of {stats['intervals']:,} intervals   ·   {stats['pct']:.3f}% of {total:,} input bp   ·   overlapping classes are not additive",
        181 + 29 * n,
    )
    fig.text(34, 102, "Class", 14, MUTED)
    fig.text(702, 102, "Intervals", 14, MUTED, "end")
    fig.text(864, 102, "Union (bp)", 14, MUTED, "end")
    fig.text(1005, 102, "Input span (%)", 14, MUTED, "end")
    maximum = max(row[2] for row in items)
    for i, (name, count, span, pct) in enumerate(items):
        y = 130 + 29 * i
        if i % 2 == 0:
            fig.rect(25, y - 17, 990, 27, "#f3f7f6")
        fig.text(34, y + 2, short(name, 21), 14, INK)
        fig.rect(251, y - 11, 350 * span / maximum, 14, PURPLE)
        fig.text(702, y + 2, f"{count:,}", 14, anchor="end")
        fig.text(864, y + 2, f"{span:,}", 14, anchor="end")
        fig.text(1005, y + 2, f"{pct:.4g}", 14, anchor="end")
    fig.text(
        34,
        150 + 29 * n,
        f"Showing {n} of {stats['classes']} classes by covered bases. Bars use a linear scale. Only intervals supplied in the BED file are counted.",
        13,
        MUTED,
    )
    return fig.finish()


def completeness(external):
    """BUSCO status percentages and, where available, paired counts for all marker groups."""
    records = external["busco"]
    paired = external.get("busco_comparison")
    labels = ("Single", "Duplicated", "Fragmented", "Missing")
    order = ("S", "D", "F", "M")
    colors = (GREEN, BLUE, GOLD, PINK)
    bottom = 140 + 79 * len(records)
    title = "BUSCO completeness"
    if len(records) == 2 and "gene_minus_genome_pp" not in external:
        subtitle = "Imported summaries · different or unknown marker panels. Read each row separately."
    else:
        subtitle = "Imported results · complete = single-copy + duplicated. Values use distinct marker groups."
    warnings = [row for row in external.get("busco_stops", []) if row[1] or row[3]]
    foot = bottom + (316 if paired else 16)
    fig = Canvas(title, subtitle, foot + 37 * len(warnings))
    for j, (label, c) in enumerate(zip(labels, colors)):
        x = 40 + 247 * j
        fig.rect(x, 88, 13, 13, c)
        fig.text(x + 20, 100, label + " (" + order[j] + ")", 15)
    for i, r in enumerate(records):
        y = 117 + i * 79
        label = (
            "Genome"
            if r["scope"] == "genome"
            else "Transcripts"
            if "transcript" in r["mode"].lower()
            else "Protein set"
            if "protein" in r["mode"].lower()
            else "Gene set"
        )
        fig.text(40, y + 17, label, 16, weight=700)
        fig.text(40, y + 39, "n = " + format(r["n"], ","), 14, MUTED)
        fig.text(
            180, y + 17, short(r["lineage"] or "Lineage unavailable", 33), 14, MUTED
        )
        fig.text(180, y + 40, f"C  {r['C']:.1f}%", 18, INK, weight=700)
        total = sum(r[k] for k in order)
        x = 456
        for key, c in zip(order, colors):
            w = r[key] / total * 546
            if w > 0:
                fig.rect(x, y + 3, w, 17, c)
            x += w
        for j, (key, c) in enumerate(zip(order, colors)):
            fig.text(456 + j * 141, y + 43, f"{key}  {r[key]:.1f}%", 14, c, weight=700)
    if paired:
        y = bottom - 7
        fig.line(38, y, 1002, y)
        fig.text(40, y + 35, "Same markers · count by status", 18, weight=700)
        fig.text(218, y + 64, "Protein set", 14, MUTED)
        fig.text(40, y + 91, "Genome", 14, MUTED)
        for j, label in enumerate(labels):
            fig.text(219 + 108 * j, y + 91, label, 14, anchor="middle")
        matrix = paired["matrix"]
        maximum = max(max(row) for row in matrix)
        for i, row in enumerate(matrix):
            top = y + 103 + i * 47
            fig.text(40, top + 27, labels[i], 15)
            for j, n in enumerate(row):
                left = 166 + 108 * j
                fill = (
                    _tint(GREEN if i == j else GOLD, (n / maximum) ** 0.28)
                    if n
                    else "#f1f5f4"
                )
                fig.rect(left, top, 105, 44, fill)
                fig.text(
                    left + 52.5,
                    top + 28,
                    f"{n:,}",
                    16,
                    "white" if n and n / maximum > 0.15 else INK,
                    "middle",
                    700 if n else 400,
                )
        fig.text(660, y + 92, "Different status", 16, MUTED)
        fig.text(
            660,
            y + 134,
            f"{paired['changed']:,} / {paired['total']:,}",
            28,
            INK,
            weight=700,
        )
        for i, (label, key) in enumerate(
            (
                ("Complete only in genome", "complete_genome_only"),
                ("Complete only in proteins", "complete_genes_only"),
            )
        ):
            fig.text(660, y + 173 + i * 32, label, 15)
            fig.text(998, y + 173 + i * 32, paired[key], 16, INK, "end", 700)
        fig.text(660, y + 250, "Review IDs in busco_changes.tsv.", 14, MUTED)
        fig.text(660, y + 273, "Differences can reflect detection mode.", 14, MUTED)
    for i, (scope, n, total, pct) in enumerate(warnings):
        subject = "Genome predictions" if scope == "genome" else "Gene set"
        quantity = (
            f"{n:,} / {total:,}"
            if n is not None and total
            else (str(n) if n is not None else "")
        )
        proportion = f" ({pct:g}%)" if pct is not None else ""
        y = foot + 37 * i
        fig.rect(39, y - 10, 963, 31, "#fff4dd")
        fig.text(
            50,
            y + 11,
            f"{subject} · internal stops among complete matches: {quantity}{proportion}. Check predicted proteins.",
            14,
            "#714700",
            weight=700,
        )
    return fig.finish()


def render(data):
    figures = {}
    if "assembly" in data:
        figures["continuity"] = profiles(data)
        figures["sequences"] = sequence_plot(data)
        if any(
            b[k] is not None
            for s in data["tracks"]
            for b in s["bands"]
            for k in range(2, 7)
        ):
            figures["genome"] = circular(data)
        if data.get("gc_depth", {}).get("values"):
            figures["gc_depth"] = gc_depth(data)
    if "repeats" in data:
        figures["repeats"] = repeat_plot(data)
    if data.get("annotation", {}).get("distributions"):
        figures["lengths"] = lengths(data)
    if "boundaries" in data:
        figures["boundaries"] = boundaries(data)
    if "functions" in data:
        figures["functions"] = functions(data)
        if groups := intersections(data):
            figures["intersections"] = groups
    if data.get("external", {}).get("busco"):
        figures["busco"] = completeness(data["external"])
    return figures


def _tint(hex_color, v):
    if v is None:
        return "#edf0f0"
    amount = min(1, max(0, v))
    return "#" + "".join(
        f"{round(249 * (1 - amount) + int(hex_color[t : t + 2], 16) * amount):02x}"
        for t in (1, 3, 5)
    )


def sequence_plot(data):
    rows = data["tracks"]
    ends = data["assembly"]["format"] == "FASTA"
    depth = "depth" in data
    tracks = [
        (k, label, c)
        for k, label, c in TRACKS
        if any(band[k] is not None for seq in rows for band in seq["bands"])
    ]
    max_depth = max((b[6] or 0 for s in rows for b in s["bands"]), default=0) or 1
    top = 150
    step = 33 + len(tracks) * 10
    height = top + len(rows) * step + 84
    fig = Canvas(
        "Chromosome and sequence tracks",
        f"Longest {len(rows)} of {data['assembly']['records']['count']:,} sequences. "
        f"{data['options']['window_bp']:,} bp windows pooled into up to 128 bins per sequence.",
        height,
    )
    for i, (k, label, c) in enumerate(tracks):
        x = 34 + i * 192
        fig.rect(x, 84, 12, 12, c)
        fig.text(x + 20, 95, label if k != 6 else f"Depth · 0–{max_depth:.3g}×", 14)
    max_length = rows[0]["length"]
    scale, u = units(max_length)
    x0, width = 205, 585
    fig.text(34, 128, "Sequence", 14, MUTED)
    fig.text(870, 128, f"Span ({u})", 13, MUTED, "end")
    if ends:
        fig.text(965, 128, "End units L / R", 13, MUTED, "middle")
    for i in range(6):
        x = x0 + width * i / 5
        fig.text(x, 128, f"{max_length / scale * i / 5:.3g}", 13, MUTED, "middle")
        fig.line(x, 135, x, top + len(rows) * step - 14, "#e7eeeb")
    for i, seq in enumerate(rows):
        y = top + i * step
        xscale = width / max_length
        fig.text(34, y + 10, short(seq["sequence"], 18), 13, weight=600)
        fig.text(870, y + 10, f"{seq['length'] / scale:.4g}", 13, anchor="end")
        if ends:
            fig.text(
                965,
                y + 10,
                f"{seq['ends'][0][1]} / {seq['ends'][1][1]}",
                13,
                anchor="middle",
            )
        fig.rect(x0, y, max(0.9, seq["length"] * xscale), 6, INK)
        for a, b in seq["centromeres"]:
            fig.rect(x0 + a * xscale, y - 2, max(2, (b - a) * xscale), 10, "#e4b245")
        for idx in seq["gap_bins"]:
            x = x0 + idx * seq["length"] * xscale / 800
            fig.line(x, y - 3, x, y + 9, PINK, 1.8)
        for j, (k, _, color) in enumerate(tracks):
            for b in seq["bands"]:
                norm = (
                    b[k] / (max_depth if k == 6 else 100) if b[k] is not None else None
                )
                fig.rect(
                    x0 + b[0] * xscale,
                    y + 10 + j * 10,
                    max(0.45, (b[1] - b[0]) * xscale + 0.12),
                    9,
                    _tint(color, norm),
                )
    y = height - 60
    fig.text(
        34,
        y,
        "Bands follow legend order. Darker = larger, 0–100% for fractions. Light gray = unavailable.",
        14,
        MUTED,
    )
    if ends:
        fig.line(36, y + 13, 36, y + 27, PINK, 3)
        fig.text(46, y + 25, "Gap starts · binned", 14, INK)
    if "centromeres" in data:
        fig.rect(219, y + 15, 12, 10, "#e4b245")
        fig.text(240, y + 25, "Candidate centromeres · imported", 14)
    if depth:
        fig.text(980, y + 25, "Depth excludes unobserved bases.", 13, MUTED, "end")
    return fig.finish()


def lengths(data):
    names = {
        "gene_span_bp": "Gene span",
        "transcript_span_bp": "Transcript span",
        "spliced_bp": "Spliced exons",
        "CDS_bp": "CDS union per transcript",
        "exon_bp": "Exon",
        "intron_bp": "Intron",
    }
    ds = data["annotation"]["distributions"]
    keys = [k for k in names if k in ds]
    n = len(keys)
    fig = Canvas(
        "Annotation length distributions",
        "Boxes span Q1 to Q3. White marks show medians. "
        "Whiskers show observed minima and maxima on a logarithmic axis.",
        183 + 44 * n,
    )
    max_power = max(1, math.ceil(math.log10(max(ds[k]["maximum"] for k in keys))))
    pos = lambda value: 240 + 555 * math.log10(value) / max_power
    for power in range(max_power + 1):
        x = pos(10**power)
        fig.line(x, 103, x, 110 + 44 * n)
        fig.text(
            x,
            135 + 44 * n,
            f"10^{power}" if power > 3 else str(10**power),
            13,
            MUTED,
            "middle",
        )
    fig.text(34, 95, "Feature", 13, MUTED)
    fig.text(915, 95, "Median (bp)    /    n", 13, MUTED, "middle")
    for i, key in enumerate(keys):
        d = ds[key]
        y = 128 + 44 * i
        color = (GREEN, BLUE, PURPLE, GOLD)[i % 4]
        fig.text(34, y + 5, names[key], 15)
        fig.line(pos(d["minimum"]), y, pos(d["maximum"]), y, color, 1.8)
        for v in ("minimum", "maximum"):
            x = pos(d[v])
            fig.line(x, y - 6, x, y + 6, color, 1.8)
        fig.rect(
            pos(d["q1"]) - 1, y - 10, max(3, pos(d["q3"]) - pos(d["q1"]) + 2), 20, color
        )
        fig.line(pos(d["median"]), y - 9, pos(d["median"]), y + 9, "white", 1.8)
        fig.text(990, y + 5, f"{d['median']:,}   /   {d['n']:,}", 14, anchor="end")
    fig.text(515, 163 + 44 * n, "Length (bp) · log scale", 14, INK, "middle")
    return fig.finish()
