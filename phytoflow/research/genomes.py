"""Assembly statistics, gene-content comparisons and plant family summaries."""
from collections import Counter, defaultdict
from math import comb
from statistics import median

from .tables import check, identifiers, label, number, records, require_known, result, table

NA = {"", "NA", ".", "?"}


def assembly(inp, report):
    groups = defaultdict(dict)
    for row in records(inp.primary, ["assembly", "sequence", "length"], max_rows=300_000):
        name, seq = label(row["assembly"]), label(row["sequence"])
        check(len(groups) < 100 or name in groups, "Maximum 100 assemblies / 最多 100 份组装")
        check(seq not in groups[name], f"Duplicate sequence / 序列名重复 {name} · {seq}")
        length = number(row["length"], "length", 1, 10**11, integer=True)
        keys = ("GC_bp", "ACGT_bp", "N_bp")
        counts = tuple(None if row.get(k, "") in NA else number(row[k], k, 0, length, integer=True) for k in keys)
        gc, acgt, ns = counts
        check((gc is None) == (acgt is None) and (gc or 0) <= (acgt or 0)
              and (acgt or 0) + (ns or 0) <= length, f"Base counts / 碱基计数矛盾 {name} · {seq}")
        groups[name][seq] = (length, gc, acgt, ns)

    qc = {}
    extra = ["genes", "annotated", "BUSCO_C", "BUSCO_D", "QV", "LAI"]
    if inp.secondary.strip():
        for row in records(inp.secondary, ["assembly"], max_rows=100):
            name = row["assembly"]
            check(name in groups and name not in qc, f"Unknown or duplicate assembly / 组装名未匹配或重复 {name}")
            check(set(row) <= {"assembly", *extra} and len(row) > 1, "QC columns / 评估列 " + ", ".join(extra))
            values = {k: None if row.get(k, "") in NA else number(row[k], k, 0, 100 if k.startswith("BUSCO") else 10**10,
                                                                   integer=k in extra[:2]) for k in extra}
            for parent, child in [("genes", "annotated"), ("BUSCO_C", "BUSCO_D")]:
                if values[child] is not None:
                    check(values[parent] is not None and values[child] <= values[parent], f"{name} · {child} ≤ {parent}")
            qc[name] = values

    rows, curves = [], []
    for name, seqs in groups.items():
        desc = sorted((s[0] for s in seqs.values()), reverse=True)
        span = sum(desc)
        cumulative = 0
        nx = []
        for rank, length in enumerate(desc, 1):
            cumulative += length
            while len(nx) < 100 and 100 * cumulative >= (len(nx) + 1) * span:
                nx.append((length, rank))
        gc, acgt, ns = (None if None in col else sum(col) for col in list(zip(*seqs.values()))[1:])
        q = qc.get(name, {})
        coverage = round(100 * q["annotated"] / q["genes"], 3) if q.get("genes") and q.get("annotated") is not None else None
        rows.append([name, len(desc), span, *nx[49], *nx[89], desc[0],
                     round(100 * gc / acgt, 3) if acgt else None, ns,
                     *[q.get(k) for k in extra], coverage])
        curves.append([name, [v[0] for v in nx]])
    fields = ["assembly", "sequences", "span_bp", "N50", "L50", "N90", "L90", "max_bp", "GC_pct", "N_bp",
              *extra, "annotation_pct"]
    report.write("assemblies.tsv", fields, rows)
    report.write("Nx.tsv", ["assembly", *[f"N{i}" for i in range(1, 101)]], curves_flat(curves))
    return result({"assemblies": len(rows), "sequences": sum(r[1] for r in rows), "with_QC": len(qc)},
                  fields, rows, {"curves": curves},
                  "Nx/Lx use the cumulative length of the supplied sequences, including ambiguous bases. "
                  "GC denominator is A+C+G+T. BUSCO_C includes BUSCO_D. No reference or chromosome inference.")


def curves_flat(curves):
    for name, values in curves:
        yield [name, *values]


def _copy_table(inp, requested):
    """Validate all rows even when only a subset will be analysed."""
    fields, source = table(inp.primary, max_width=202, max_rows=150_000)
    total = fields[-1] == "Total"
    samples = fields[1:-1] if total else fields[1:]
    excluded = identifiers(inp.exclude)
    require_known(excluded, samples)
    inner = [i for i, s in enumerate(samples) if s not in excluded]
    n = len(inner)
    check(2 <= n <= 200, "Select 2–200 ingroup materials / 需保留 2–200 份内群材料")
    seen, rows = set(), []
    for raw in source:
        gid = label(raw[0])
        check(gid not in seen, f"Duplicate group / 同源群重复 {gid}")
        seen.add(gid)
        values = [None if v in NA else number(v, f"{gid} · {s}", 0, 2_147_483_647, integer=True)
                  for s, v in zip(samples, raw[1:])]
        if total and raw[-1] not in NA:
            check(None not in values and number(raw[-1], gid, integer=True) == sum(values),
                  f"{gid} · Total mismatch or missing values / 合计不符或存在缺失")
        if requested and gid not in requested:
            continue
        rows.append((gid, values))
    require_known(requested, seen)
    return samples, inner, excluded, rows


def _occupancy(k, missing, n, threshold):
    if missing:
        return "uncertain"
    if k == 0:
        return "absent"
    if k == n:
        return "core"
    if k == 1:
        return "private"
    return "soft" if k / n >= threshold else "shared"


def pan(inp, report):
    samples, inner, excluded, matrix = _copy_table(inp, identifiers(inp.subset))
    n = len(inner)
    histogram, counts = Counter(), Counter()
    classes = ["core", "soft", "shared", "private", "absent", "uncertain"]
    status, copies = [], []
    for gid, values in matrix:
        chosen = [values[i] for i in inner]
        k = sum(bool(v) for v in chosen)
        missing = chosen.count(None)
        group = _occupancy(k, missing, n, inp.soft)
        if k and not missing:
            histogram[k] += 1
        counts[group] += 1
        status.append([gid, group, k, n, missing, None if missing else sum(chosen)])
        copies.append(values)

    # Exact expectation over all m-subsets, conditional on complete, present ingroup rows.
    curve = []
    for m in range(1, n + 1):
        den = comb(n, m)
        lost = sum(v * comb(n - k, m) for k, v in histogram.items())
        core = sum(v * comb(k, m) for k, v in histogram.items())
        curve.append([m, round((sum(histogram.values()) * den - lost) / den, 5), round(core / den, 5)])
    totals = []
    for i, sample in enumerate(samples):
        col = [c[i] for c in copies]
        observed = sum(v or 0 for v in col)
        unknown = col.count(None)
        joint = 1 if observed else "NA" if unknown else 0
        totals.append([sample, "outgroup" if i not in inner else "ingroup", sum(bool(v) for v in col),
                       unknown, observed, joint, "NA" if unknown else observed])
    keys = ["group_id", "class", "present", "ingroup", "unknown", "copies_in"]
    report.write("classification.tsv", keys, status)
    report.write("materials.tsv", ["material", "role", "present", "unknown", "observed_copies", "set_PAV", "set_copies"], totals)
    report.write("expectation.tsv", ["n", "expected_pan", "expected_core"], curve)
    for presence, path in [(False, "copy_number.tsv"), (True, "PAV.tsv")]:
        report.write(path, ["group_id", *samples], ([s[0], *["NA" if x is None else int(bool(x)) if presence else x
                                                           for x in c]] for s, c in zip(status, copies)))
    indices = [i for i in inner] + [i for i in range(len(samples)) if i not in inner]
    # Stratify the heatmap so rare classes are visible even in a large, sorted input.
    buckets = {k: [] for k in classes}
    for s, c in zip(status, copies):
        if len(buckets[s[1]]) < 24:
            buckets[s[1]].append([s[0], s[1], [c[i] for i in indices[:24]]])
    chart = dict(classes={k: counts[k] for k in classes}, materials=[samples[i] for i in indices[:24]],
                 heat=[v for bucket in buckets.values() for v in bucket], curve=curve, n=n, totals=totals)
    return result({"ingroup": n, "outgroup": len(excluded), "groups": len(status), "uncertain": counts["uncertain"]},
                  keys, status, chart,
                  "Only ingroup columns determine classes. Missing calls make that row uncertain. "
                  "Core: all; private: one; soft: prevalence >= threshold below core; shared: remaining partial. "
                  "Pan/core curves are exact expectations without replacement on complete rows with ingroup presence.",
                  selection=dict(ingroup=[samples[i] for i in inner], outgroup=sorted(excluded), threshold=inp.soft))


def families(inp, report):
    excluded = identifiers(inp.exclude)
    seen, groups, rows = set(), defaultdict(list), []
    for r in records(inp.primary, ["species", "gene_id", "length_aa"]):
        species, gene = label(r["species"]), label(r["gene_id"])
        check((species, gene) not in seen, f"Duplicate species + gene / 重复成员 {species} · {gene}")
        seen.add((species, gene))
        length = number(r["length_aa"], gene, 1, 10**7, integer=True)
        pi = number(r["pi"], gene, 0, 14) if r.get("pi", "") not in NA else None
        mw = number(r["mw_kda"], gene) if r.get("mw_kda", "") not in NA else None
        chrom = label(r["chrom"]) if r.get("chrom", "") not in NA else None
        row = [species, gene, length, pi, mw, chrom]
        groups[species].append(row)
        rows.append(row)
    # Empty completed searches are explicit, never inferred from a missing file.
    for species in identifiers(inp.secondary):
        check(species not in groups, f"Nonempty species / 已有成员 {species}")
        groups[species] = []
    require_known(excluded, groups)
    check(2 <= len(groups) <= 200 and len(excluded) < len(groups),
          "Use 2–200 species with ≥1 ingroup / 需 2–200 个物种并保留至少一个内群")
    summary = []
    for species, members in groups.items():
        lengths = sorted(r[2] for r in members)
        pis = [r[3] for r in members if r[3] is not None]
        loc = [r[5] for r in members if r[5] is not None]
        summary.append([species, "outgroup" if species in excluded else "ingroup", len(lengths),
                        min(lengths, default=None), median(lengths) if lengths else None, max(lengths, default=None),
                        median(pis) if pis else None, len(set(loc)), len(loc)])
    keys = ["species", "role", "members", "min_aa", "median_aa", "max_aa", "median_pI", "seqids", "located"]
    report.write("species.tsv", keys, summary)
    report.write("members.tsv", ["species", "gene_id", "length_aa", "pi", "mw_kda", "chrom"], rows)
    return result({"species": len(groups), "members": len(rows), "ingroup": len(groups) - len(excluded),
                   "outgroup": len(excluded)}, keys, summary, {"species": summary},
                  "One target family. IDs are unique within species; cross-species reuse is allowed. "
                  "Counts are observed members, not inferred gains, losses or orthology.")



def panfamily(inp, report):
    """Summarize pre-defined sets of non-overlapping homolog groups across materials.

    PAV is identifiable from a single positive call even when the exact copy
    total is not. A variable subset of loci need not imply family-level PAV.
    """
    membership = {}
    check(not inp.subset.strip(), "Use family + group_id mapping / 请使用家族映射表选择同源群")
    for record in records(inp.secondary, ["family", "group_id"], max_width=12):
        family, gid = label(record["family"]), label(record["group_id"])
        check(gid not in membership, f"Group assigned twice / 同一同源群不可重复计入 {gid}")
        membership[gid] = family
    check(len(set(membership.values())) <= 300, "At most 300 families / 每次最多比较 300 个家族")
    samples, inner, excluded, matrix = _copy_table(inp, set(membership))
    by_family = defaultdict(list)
    for gid, values in matrix:
        by_family[membership[gid]].append((gid, values))

    order = inner + [i for i, s in enumerate(samples) if s in excluded]
    n = len(inner)
    rows, details, heat, groups, preview, evidence = [], [], [], [], [], []
    # Bound the locus drill-down independently from both full exports.
    per_family = min(80, 2000 // len(by_family))
    summary_keys = ["family", "groups", "class", "present", "ingroup", "unknown_pav",
                    "unknown_copies", "complete_min", "complete_max", "core_groups", "uncertain_groups"]
    detail_keys = ["family", "material", "role", "groups_present", "groups_unknown",
                   "observed_minimum", "presence", "copies"]
    # Keep a separate group-level table so aggregation never hides a locus-specific loss.
    for family, subset in by_family.items():
        loci, sample = Counter(), []
        for gid, values in subset:
            calls = [values[i] for i in inner]
            k, m = sum(bool(v) for v in calls), calls.count(None)
            relation = _occupancy(k, m, n, inp.soft)
            groups.append([family, gid, relation, k, n, m])
            loci[relation] += 1
            if len(sample) < per_family:
                sample.append([gid, relation, [values[i] for i in order]])
        preview.append(sample)
        copies, present, counts = [], [], []
        for i in order:
            calls = [values[i] for _, values in subset]
            lower = sum(v or 0 for v in calls)
            missing = calls.count(None)
            called = 1 if lower else None if missing else 0
            total = None if missing else lower
            copies.append(total)
            present.append(called)
            counts.append([sum(bool(v) for v in calls), missing, lower])
            details.append([family, samples[i], "outgroup" if samples[i] in excluded else "ingroup",
                            *counts[-1],
                            "NA" if called is None else called, "NA" if total is None else total])
        k, unknown = present[:n].count(1), present[:n].count(None)
        observed = [v for v in copies[:n] if v is not None]
        category = _occupancy(k, unknown, n, inp.soft)
        rows.append([family, len(subset), category, k, n, unknown, n - len(observed),
                     min(observed, default="NA"), max(observed, default="NA"), loci["core"], loci["uncertain"]])
        heat.append([family, category, copies, present])
        evidence.append(counts)
    report.write("locus_copies.tsv", ["family", "group_id", *(samples[i] for i in order)],
                 ([family, gid, *("NA" if values[i] is None else values[i] for i in order)]
                  for family, subset in by_family.items() for gid, values in subset))
    report.write("family_summary.tsv", summary_keys, rows)
    report.write("family_material.tsv", detail_keys, details)
    report.write("group_status.tsv", ["family", "group_id", "class", "present", "ingroup", "unknown"], groups)
    columns = [samples[i] for i in order]
    for key, index in [("copies", 2), ("presence", 3)]:
        report.write("family_" + key + ".tsv", ["family", *columns],
                     ([h[0], *("NA" if v is None else v for v in h[index])] for h in heat))
    return result({"families": len(rows), "groups_used": len(groups), "ingroup": n, "outgroup": len(excluded),
                   "incomplete": sum(r[6] for r in rows)}, summary_keys, rows,
                  dict(materials=columns, heat=heat, n=n, stats=rows, loci=preview, evidence=evidence),
                  "Each group may map to one family only. Any positive call confirms presence. "
                  "A zero is asserted only with complete observations. Missing groups preclude a copy total. "
                  "Classes use ingroup PAV only. Copy minima and maxima use complete ingroup materials only. "
                  "Use consistent annotations, ploidy and counting units. No evolutionary event is inferred.",
                  selection=dict(ingroup=columns[:n], outgroup=columns[n:], threshold=inp.soft))
