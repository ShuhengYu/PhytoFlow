"""Display divergence positions on a focal Ks scale, retaining each local outgroup.

The native ksrates tables are read as estimates. The optional explicit-distance
format implements only the three-point identity on supplied ortholog modes and
the usual independent-error propagation. No mode is selected from WGDI here.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from math import hypot, isclose, sqrt

from .scene import GRID, INK, LOSS, MUTED, PALETTES, PAPER, Scene, fit, tint
from .text import MIB, check, fields, label, lines, number

PAGE = 14


def parse_rates(raw, tree, labels):
    check(tree, "ksrates 需已定根物种树 / Supply a rooted species tree for adjustment tables.")
    ids = defaultdict(set)
    for t in tree.tips:
        for alias in {t, labels.get(t, t.replace("_", " "))}:
            ids[alias].add(t)
    it = iter(lines(raw, 4 * MIB))
    headers = fields(next(it, (0, ""))[1])
    if "NG86_AB" in headers:
        from .paired_rates import parse_markers

        return parse_markers(headers, it, tree)
    check(
        len(headers) == len(set(headers)) and {"Focal_Species", "Sister_Species"} <= set(headers),
        "需要 ksrates 的调整表 / Expected ksrates adjustment table.",
    )
    trio = "Out_Species" in headers
    manual = trio and {"AB", "AO", "BO", "AB_SD", "AO_SD", "BO_SD"} <= set(headers)
    check(not manual or "Adjusted_Mode" not in headers, "请只提供一种速率格式 / Ambiguous rate format.")
    results, seen, refs = [], set(), {}
    for line, txt in it:
        msg = f"ksrates L{line} · "
        row = fields(txt)
        check(len(headers) == len(row), msg + "列数有误 / Check column count.")
        data = dict(zip(headers, row))

        def value(k, signed=False, *, data=data, msg=msg):
            return number(data.get(k), msg + k, -1e5 if signed else 0, 1e5)

        def tax(k, *, data=data, msg=msg):
            names = ids.get(data[k])
            check(
                names and len(names) == 1,
                msg + k + " 树叶名称未知或冲突 / Unknown or ambiguous tip: " + data[k][:90],
            )
            return next(iter(names))

        a, b, o = tax("Focal_Species"), tax("Sister_Species"), tax("Out_Species") if trio else ""
        check(len({a, b, o}) == 3, msg + "需要不同的物种 / Repeated taxon.")
        mrca = tree.bykey[a]
        while b not in mrca.tips:
            mrca = mrca.parent
        check(
            not o or o not in mrca.tips,
            msg + "外类群在目标分化节点内 / Outgroup must lie outside this pair's MRCA.",
        )
        check((a, b, o) not in seen, msg + "重复物种组合 / Duplicate focal, sister and outgroup.")
        seen.add((a, b, o))
        node = label(data["Node"], 80) if "Node" in data else ""
        original = value("AB" if manual else "Original_Mode")
        orig_sd = value("AB_SD" if manual else "Original_Mode_SD")

        def register(x, y, mode, sd, *, msg=msg):
            key = tuple(sorted((x, y)))
            prev = refs.setdefault(key, (mode, sd))
            check(
                abs(mode - prev[0]) <= 2e-6 and abs(sd - prev[1]) <= 2e-6,
                msg + "同一物种对的原始估计不一致 / Inconsistent input estimates for the same pair.",
            )

        register(a, b, original, orig_sd)
        for mode in ["distances"] if manual else ["trio"] if trio else ["Mean", "Best"]:
            if manual:
                ao, bo, ao_sd, bo_sd = value("AO"), value("BO"), value("AO_SD"), value("BO_SD")
                register(a, o, ao, ao_sd)
                register(b, o, bo, bo_sd)
                adj = original + ao - bo
                sd = hypot(orig_sd, ao_sd, bo_sd)
                ka, kb = adj / 2, (original + bo - ao) / 2
                ko = (ao + bo - original) / 2
            elif trio:
                adj, sd = value("Adjusted_Mode", True), value("Adjusted_Mode_SD")
                ka, kb, ko = value("Ks_Focal", True), value("Ks_Sister", True), value("Ks_Out", True)
            else:
                adj = value("Adjusted_Mode_" + mode, True)
                # Published documentation and current TSV use different suffix order.
                options = [k for k in ("Adjusted_Mode_" + mode + "_SD", "Adjusted_Mode_SD_" + mode) if k in data]
                check(len(options) == 1, msg + "SD 列缺失或不唯一 / Expected one SD column for " + mode)
                sd = value(options[0])
                ka, kb, ko = value("Ks_Focal_" + mode, True), value("Ks_Sister_" + mode, True), None
            flags = []
            if min(ka, kb, ko if ko is not None else 0) < 0:
                flags.append("negative")
            if abs(adj - 2 * ka) > 5e-6 or abs(ka + kb - original) > 5e-6:
                flags.append("inconsistent")
            results.append(
                dict(
                    focal=a,
                    sister=b,
                    outgroup=o,
                    mode=mode,
                    node=node,
                    clade=mrca.key,
                    original=original,
                    orig_sd=orig_sd,
                    adjusted=adj,
                    sd=sd,
                    ksrates_sd=sd / sqrt(2) if manual else sd,
                    ka=ka,
                    kb=kb,
                    ko=ko,
                    flags=flags,
                )
            )
            check(len(results) <= 4096, "超过 4,096 行 / Split large rate tables.")
    check(results, "速率表无记录 / Empty rate table.")
    return results


def position(window, row):
    """Interval ordering only, on a focal scale. Touching intervals are ambiguous."""
    if row["flags"]:
        return "flagged"
    center, sd = row["adjusted"], row["sd"]
    if window[1] < center - sd and not isclose(window[1], center - sd, rel_tol=1e-12, abs_tol=1e-12):
        return "lower"
    if window[0] > center + sd and not isclose(window[0], center + sd, rel_tol=1e-12, abs_tol=1e-12):
        return "higher"
    return "overlap"


def branch_order(tree, focal, rows, window):
    """Check each proposed edge against each sampled divergence on the path.

    For an event on an edge, in a monotone focal Ks model: positions at the
    child and descendants should be lower than the event, and positions at
    the parent and ancestors should be higher. This is not statistical support.
    """
    groups = defaultdict(Counter)
    for row in rows:
        if row["focal"] == focal:
            groups[row["clade"]][position(window, row)] += 1
    path = []
    node = tree.bykey[focal]
    while node:
        path.append(node)
        node = node.parent
    counts = {n.key: groups[n.key] for n in path}

    def state(key):
        cs = counts[key]
        if cs["higher"] and cs["lower"]:
            return "mixed"
        if cs["overlap"]:
            return "overlap"
        if not cs["higher"] and not cs["lower"]:
            return "no_data"
        return "higher" if cs["higher"] else "lower"

    edges = []
    for i, child in enumerate(path[:-1]):
        parent = child.parent
        above = state(parent.key)
        below = state(child.key)
        conflict = []
        for j, item in enumerate(path):
            # Conflict exists when any usable comparison has the opposite strict order.
            if counts[item.key]["lower" if j <= i else "higher"]:
                conflict.append(j)
        status = "conflict" if conflict else "between" if below == "higher" and above == "lower" else "open"
        edges.append(
            dict(
                branch=child.key,
                parent=parent.key,
                child_order=below,
                parent_order=above,
                conflict=conflict,
                status=status,
            )
        )
    return edges


class Rates:
    def __init__(self, s):
        data, v = s.study.rates, s.view
        self.analysis = s
        self.choices = list(dict.fromkeys(r["focal"] for r in data))
        if v.rate_focal not in self.choices:
            v.rate_focal = self.choices[0]
            v.rate_page = 1
        self.rows = [r for r in data if r["focal"] == v.rate_focal]
        self.rows.sort(
            key=lambda r: (
                len(s.tree.bykey[r["clade"]].tips),
                r["sister"],
                len(s.tree.bykey[r["clade"]].tips)
                if not r["outgroup"]
                else -s.tree.bykey[r["outgroup"]].parent.depth,
            )
        )
        self.pages = (len(self.rows) + PAGE - 1) // PAGE
        v.rate_page = min(self.pages, v.rate_page)
        self.visible = self.rows[PAGE * (v.rate_page - 1) : PAGE * v.rate_page]
        self.markers = data[0]["mode"] == "markers"
        self.compatible = [
            k
            for k, item in s.samples.items()
            if item.pair.self_pair
            and item.pair.left in self.choices
            and item.fit["n"]
            and (not self.markers or item.pair.method == "ks_NG86")
        ]
        self.series = [k for k in self.compatible if s.samples[k].pair.left == v.rate_focal]
        if v.rate_series not in self.series:
            v.rate_series = ""
        self.order = []
        self.window_hits = None
        if v.window and v.rate_series and v.rate_series == v.comparison:
            self.window_hits = s.samples[v.rate_series].evidence(v.window)["hits"]
            if self.window_hits:
                self.order = branch_order(s.tree, v.rate_focal, self.rows, v.window)
        if any(r["flags"] for r in data):
            s.warnings.append("rate_invalid")
        self.probe = None
        if self.order and self.markers and any(not r["flags"] for r in self.rows):
            from .rate_probe import Probe

            self.probe = Probe(s, self)
        else:
            v.rate_probe = False
            v.rate_edge = ""
            v.rate_probe_page = 1

    def info(self):
        return dict(
            focal=self.choices,
            rows=self.visible,
            pages=self.pages,
            series=self.series,
            order=self.order,
            window_hits=self.window_hits,
            count=len(self.rows),
            flags=sum(bool(r["flags"]) for r in self.rows),
            raw=bool(self.rows[0]["outgroup"]),
            manual=self.rows[0]["mode"] == "distances",
            compatible=self.compatible,
            markers=self.rows[0].get("markers"),
            probe=self.probe.info() if self.probe and self.analysis.view.chart == "rates" else None,
        )

    def records(self):
        yield [
            "focal",
            "sister",
            "local_outgroup",
            "project_outgroup",
            "source",
            "source_node",
            "MRCA_leafset",
            "original_mode",
            "original_sd",
            "adjusted_mode",
            "adjusted_sd",
            "Ks_focal",
            "Ks_sister",
            "Ks_out",
            "qc",
            "sd_basis",
            "ksrates_sd",
            "selected_self_series",
            "window_low",
            "window_high",
            "window_vs_adjusted_plus_minus_SD",
            "marker_panel",
            "loci",
            "complete_triples",
            "valid_joint_draws",
            "all_in_range",
            "draw_p025",
            "draw_p975",
            "draws_with_negative_component",
        ]
        for r in self.analysis.study.rates:
            o = r["outgroup"]
            v = self.analysis.view
            compared = self.order and r["focal"] == v.rate_focal
            yield [
                r["focal"],
                r["sister"],
                o,
                o in self.analysis.out if o else None,
                r["mode"],
                r["node"],
                r["clade"],
                r["original"],
                r["orig_sd"],
                r["adjusted"],
                r["sd"],
                r["ka"],
                r["kb"],
                r["ko"],
                ",".join(r["flags"]) or "ok",
                "paired_locus_bootstrap"
                if self.markers
                else "independent_AB_AO_BO"
                if r["mode"] == "distances"
                else "as_reported",
                r["ksrates_sd"],
                *([v.rate_series, *v.window, position(v.window, r)] if compared else ["", "", "", ""]),
                r.get("panel"),
                r.get("markers"),
                r.get("complete"),
                r.get("draws"),
                r.get("shared"),
                r.get("draw_low"),
                r.get("draw_high"),
                r.get("negative_draws"),
            ]

    def order_records(self, events):
        import json

        s, v = self.analysis, self.analysis.view
        yield [
            "event",
            "source",
            "focal",
            "Ks_min",
            "Ks_max",
            "hits",
            "child_steps_from_focal",
            "proposed_edge",
            "parent",
            "window_vs_child",
            "window_vs_parent",
            "status",
            "opposite_node_steps_from_focal",
            "event_on_edge",
        ]

        def records(title, source, focal, window, hits, edges, chosen):
            for i, row in enumerate(edges):
                yield [
                    title,
                    source,
                    focal,
                    *window,
                    hits,
                    i,
                    row["branch"],
                    row["parent"],
                    row["child_order"],
                    row["parent_order"],
                    row["status"],
                    json.dumps(row["conflict"], ensure_ascii=False),
                    chosen == row["branch"] if chosen else "",
                ]

        if self.order:
            yield from records("", v.rate_series, v.rate_focal, v.window, self.window_hits, self.order, "")
        for event in events:
            if event["source"] not in self.compatible or not event["evidence_stats"]["hits"]:
                continue
            taxon = s.samples[event["source"]].pair.left
            if taxon in self.choices:
                edges = branch_order(s.tree, taxon, s.study.rates, event["interval"])
                yield from records(
                    event["name"],
                    event["source"],
                    taxon,
                    event["interval"],
                    event["evidence_stats"]["hits"],
                    edges,
                    event["branch"],
                )


def rates_plot(s):
    if s.rates.probe and s.view.rate_probe:
        from .rate_probe import plot

        return plot(s)
    v, data = s.view, s.rates
    rows = data.visible
    self_ks = s.samples.get(v.rate_series)
    top, dy = (324 if self_ks else 182), 62
    end = top + len(rows) * dy
    fig = Scene(1220, end + 164, "Relative rates  /  focal-scale divergence", s.study.demo)
    method = {
        "trio": "ksrates · per outgroup",
        "distances": "three supplied modes",
        "Mean": "ksrates · consensus",
        "Best": "ksrates · consensus",
        "markers": f"NG86 · {rows[0].get('markers')} markers · locus bootstrap",
    }[rows[0]["mode"]]
    fig.heading(
        f"Focal   {fit(v.rate_focal, 200, 15)}    /    {method}    /    ± 1 SD    /    page {v.rate_page} of {data.pages}"
    )
    colors = PALETTES[v.palette]
    accent, raw = colors[0], colors[1]
    bounds = [0, v.x_max if self_ks else 0]
    for r in data.rows:
        for estimate, sd in (("adjusted", "sd"), ("original", "orig_sd")):
            if r[estimate] is not None:
                bounds += [r[estimate] - (r[sd] or 0), r[estimate] + (r[sd] or 0)]
    lo, hi = min(bounds), max(max(bounds), 0.01)
    x0, x1 = 334, 990

    def x(k):
        return x0 + (k - lo) * (x1 - x0) / (hi - lo)

    fig.point(43, 114, 5, raw)
    fig.text(56, 114, "Unadjusted mode", 15, MUTED)
    fig.point(232, 114, 5, accent)
    fig.text(245, 114, "Focal-scale mode", 15, MUTED)
    fig.text(493, 114, "OUT = study outgroup", 14, MUTED)
    if any(r["flags"] for r in rows):
        fig.text(1180, 114, "!   QC flagged · inspect table", 14, LOSS, True, "end")
    for i in range(6):
        k = lo + (hi - lo) * i / 5
        xx = x(k)
        fig.line(xx, top - 15, xx, end + 2, GRID, 1, True)
        fig.text(xx, end + 23, f"{k:.4g}", 14, MUTED, False, "middle")
    if lo < 0:
        fig.line(x(0), top - 15, x(0), end + 2, MUTED, 1.5)
    if self_ks:
        f = self_ks.fit
        link = fig.target("rate-ks", v.rate_series, v.rate_series)
        fig.text(36, 180, fit(v.rate_series, 256, 17), 17, INK, True, hit=link)
        fig.text(36, 210, fit(f"{self_ks.mode}   /   n = {f['n']}", 260, 14), 14, MUTED, hit=link)
        fig.text(36, 237, fit(f"{self_ks.pair.method}   /   h = {v.bandwidth:g}", 260, 14), 14, MUTED, hit=link)
        fig.line(x(0), 262, x(v.x_max), 262, GRID)
        if v.window and v.comparison == v.rate_series and v.window[0] < v.x_max:
            a, b = x(v.window[0]), x(min(v.window[1], v.x_max))
            fig.rect(a, 148, b - a, end - 148, tint(colors[2], 0.12))
            fig.text(1178, 205, "Selected Ks", 14, INK, True, "end")
            fig.text(1178, 230, f"{v.window[0]:.3g} – {v.window[1]:.3g}", 14, MUTED, False, "end")
        if f["curve"]:
            max_y = max(max(y for _, y in f["curve"]), 1e-12)
            line = [(x(k), 262 - 109 * y / max_y) for k, y in f["curve"]]
            fig.path([(x(0), 262), *line, (x(v.x_max), 262)], "none", 0, tint(accent, 0.22), link)
            fig.path(line, accent, 2.5, hit=link)
        else:
            fig.text(635, 208, "Too few observations for a density", 15, MUTED, False, "middle")
    fig.text(36, top - 23, "SISTER", 13, MUTED, True)
    fig.text(171, top - 23, "OUTGROUP" if data.info()["raw"] else "SUMMARY", 13, MUTED, True)
    fig.text(1180, top - 23, "RAW    /    ADJUSTED", 13, MUTED, True, "end")
    for i, r in enumerate(rows):
        y = top + i * dy
        color = LOSS if r["flags"] else accent
        adjusted = f"{r['adjusted']:.4g} ± {r['sd']:.4g}" if r["sd"] is not None else "insufficient coverage"
        tip = f"{r['focal']} × {r['sister']}   /   {r['outgroup'] or r['mode']}   /   {adjusted}"
        click = fig.target("rate-branch", i, tip)
        if i % 2 == 0:
            fig.rect(34, y, 1151, dy, PAPER, 4, hit=click, opacity=0.56)
        fig.text(39, y + 31, fit(r["sister"], 120, 16), 16, INK, True, hit=click)
        out = r["outgroup"] or r["mode"]
        fig.text(171, y + 31, fit(out, 104, 15), 15, INK, hit=click)
        if r["outgroup"] in s.out:
            fig.text(305, y + 31, "OUT", 11, "#7053AA", True, "end", hit=click)
        if r["adjusted"] is not None:
            fig.line(x(r["original"]), y + 21, x(r["adjusted"]), y + 41, "#A9BBC1", 1.4, True, hit=click)
        for off, key, sd, c in [(21, "original", "orig_sd", raw), (41, "adjusted", "sd", color)]:
            if r[key] is None:
                continue
            if r[sd] is not None:
                fig.line(x(r[key] - r[sd]), y + off, x(r[key] + r[sd]), y + off, c, 3, hit=click)
            fig.point(x(r[key]), y + off, 5, c, hit=click)
        val = ("!  " if r["flags"] else "") + "   /   ".join(
            "NA" if r[k] is None else f"{r[k]:.3g}" for k in ("original", "adjusted")
        )
        fig.text(1180, y + 31, fit(val, 175, 15), 15, color, True, "end", hit=click)
    fig.line(x0, end + 1, x1, end + 1, INK)
    fig.text(662, end + 54, "Synonymous substitutions per site (Ks)", 15, INK, True, "middle")
    fig.line(35, end + 81, 1185, end + 81)
    fig.text(
        36,
        end + 108,
        "Local outgroups must fall outside the focal–sister split. These positions do not date duplications or test event support.",
        14,
        MUTED,
    )
    foot = "Compare only compatible Ks estimators and sequence sets. " if self_ks else ""
    foot += (
        "Joint draws by locus. Orthology and ascertainment require review."
        if data.markers
        else "SD assumes independent inputs."
        if data.info()["manual"]
        else "SD is reported by ksrates. Bars are not confidence intervals."
    )
    fig.text(36, end + 134, foot, 14, MUTED)
    if data.order:
        _order_plot(fig, s, end + 180, accent)
    return fig


def _order_plot(fig, s, y, accent):
    rows = s.rates.order
    fig.h = y + 161 + 38 * len(rows)
    fig.line(35, y - 20, 1185, y - 20, GRID)
    lo, hi = s.view.window
    fig.text(
        37,
        y + 4,
        f"FOCAL Ks ORDER     /     {lo:g}–{hi:g}     /     {s.rates.window_hits:,} in range",
        15,
        INK,
        True,
    )
    fig.text(1180, y + 4, "All rate rows for this focal taxon", 14, MUTED, False, "end")
    for x, t in [
        (37, "EDGE TO"),
        (410, "WINDOW vs CHILD"),
        (606, "vs PARENT"),
        (793, "OPPOSITE NODES"),
        (981, "ORDER"),
    ]:
        fig.text(x, y + 38, t, 13, MUTED, True)
    for i, r in enumerate(rows):
        yy = y + 72 + 38 * i
        labels = s.tree.bykey[r["branch"]].tips
        target = fig.target("branch-link", r["branch"], r["branch"].replace("|", " · "))
        if i % 2 == 0:
            fig.rect(34, yy - 18, 1151, 36, PAPER, 4, hit=target)
        name = " + ".join(labels) if len(labels) <= 3 else " + ".join(labels[:2]) + f" + {len(labels) - 2} more"
        fig.text(39, yy, fit(name, 355, 15), 15, INK, True, hit=target)
        for x, k in [(411, "child_order"), (607, "parent_order")]:
            fig.text(x, yy, r[k].replace("_", " ").capitalize(), 15, MUTED, hit=target)
        fig.text(846, yy, len(r["conflict"]), 15, INK, True, "middle", hit=target)
        color = {"between": accent, "conflict": LOSS, "open": MUTED}[r["status"]]
        msg = {"between": "Between both limits", "conflict": "Opposite order", "open": "Incomplete limits"}[
            r["status"]
        ]
        fig.text(981, yy, msg, 15, color, True, hit=target)
    fig.text(
        37,
        fig.h - 65,
        "Window vs adjusted modes ± 1 SD. Above a child split and below a parent split gives a bracket on the focal scale.",
        14,
        MUTED,
    )
    fig.text(
        37,
        fig.h - 37,
        "Assumes comparable estimators and monotone divergence. Flagged estimates excluded. No event, date or significance is inferred.",
        14,
        MUTED,
    )
