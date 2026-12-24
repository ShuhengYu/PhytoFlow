"""Assembly statistics, gene-content comparisons and plant family summaries."""
import re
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
    origins = {}
    extra_meta = ["assembly_sha256", "BUSCO_lineage", "BUSCO_n", "source"]
    extra = ["genes", "annotated", "BUSCO_C", "BUSCO_D", "QV", "LAI"]
    if inp.secondary.strip():
        for row in records(inp.secondary, ["assembly"], max_rows=100):
            name = row["assembly"]
            check(name in groups and name not in qc, f"Unknown or duplicate assembly / 组装名未匹配或重复 {name}")
            check(set(row) <= {"assembly", *extra, *extra_meta} and len(row) > 1, "QC columns / 评估列 " + ", ".join(extra))
            values = {k: None if row.get(k, "") in NA else number(row[k], k, 0, 100 if k.startswith("BUSCO") else 10**10,
                                                                   integer=k in extra[:2]) for k in extra}
            for parent, child in [("genes", "annotated"), ("BUSCO_C", "BUSCO_D")]:
                if values[child] is not None:
                    check(values[parent] is not None and values[child] <= values[parent], f"{name} · {child} ≤ {parent}")
            if any(row.get(k) for k in extra_meta):
                digest, lineage, n, source = (row.get(k,"") for k in extra_meta)
                check(not digest or re.fullmatch("[a-f0-9]{64}",digest), "Assembly SHA-256 / 组装指纹无效")
                check(len(lineage)<=180 and len(source)<=1025 and not re.search(r"[\x00-\x1f\x7f]",lineage+source),
                      "Check lineage and source / 谱系与来源说明无效")
                markers = number(n,"BUSCO_n",1,10**10,integer=True) if n else None
                origins[name] = dict(zip(extra_meta, (digest,lineage,markers,source)))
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
    if origins:
        report.write("sources.tsv", ["assembly", *extra_meta], ([k, *record.values()] for k,record in origins.items()))
    report.write("assemblies.tsv", fields, rows)
    report.write("Nx.tsv", ["assembly", *[f"N{i}" for i in range(1, 101)]], curves_flat(curves))
    return result({"assemblies": len(rows), "sequences": sum(r[1] for r in rows), "with_QC": len(qc)},
                  fields, rows, {"curves": curves},
                  "Nx/Lx use the cumulative length of the supplied sequences, including ambiguous bases. "
                  "GC denominator is A+C+G+T. BUSCO_C includes BUSCO_D. Check release, lineage and denominators before comparison.",
                  selection={"sources": origins} if origins else {})


def curves_flat(curves):
    for name, values in curves:
        yield [name, *values]


def _copy_table(inp, requested):
    """Validate all rows even when only a subset will be analysed."""
    # The full B. oleracea public PAV matrix has 5,073,405 cells including row identifiers.
    fields, source = table(inp.primary, max_width=202, max_rows=150_000, max_cells=6_000_000)
    total = fields[-1] == "Total"
    samples = fields[1:-1] if total else fields[1:]
    excluded = identifiers(inp.exclude)
    require_known(excluded, samples)
    inner = [i for i, s in enumerate(samples) if s not in excluded]
    n = len(inner)
    check(2 <= n <= 200, "Select 2–200 ingroup materials / 需保留 2–200 份内群材料")
    binary = inp.public_case == "pan" or inp.matrix_type == "presence"
    seen, rows = set(), []
    for raw in source:
        gid = label(raw[0])
        check(gid not in seen, f"Duplicate group / 同源群重复 {gid}")
        seen.add(gid)
        values = [0 if v == "0" else 1 if v == "1" else None if v in NA else number(v, f"{gid} · {s}", 0, 2_147_483_647, integer=True)
                  for s, v in zip(samples, raw[1:])]
        if binary:
            check(all(v is None or v in (0, 1) for v in values),
                  f"{gid} · Presence requires 0, 1 or NA / 二元矩阵只允许 0、1 或缺测")
        if total and raw[-1] not in NA:
            check(None not in values and number(raw[-1], gid, integer=True) == sum(values),
                  f"{gid} · Total mismatch or missing values / 合计不符或存在缺失")
        if requested and gid not in requested:
            continue
        rows.append((gid, values))
    require_known(requested, seen)
    return samples, inner, excluded, rows


def species_copies(inp):
    """Convert the selected pan rows to a strict GeneCount table, including outgroups."""
    check(inp.analysis == "pan" and inp.fit_origin is None, "请使用泛基因组结果 / Expected a pan-genome table")
    check(inp.matrix_type == "copies" and not inp.public_case,
          "存在缺失不能替代拷贝数 / Presence calls cannot substitute for measured copy counts")
    samples, _, excluded, rows = _copy_table(inp, identifiers(inp.subset))
    check(2 <= len(samples) <= 128 and all(re.fullmatch(r"[A-Za-z0-9_.-]+", s) for s in samples),
          "请核对 2–128 个物种 ID / Use 2–128 species IDs with letters, digits, dot, underscore or hyphen")
    check(len(samples) * len(rows) <= 2_000_000, "请先筛选同源群 / Select at most two million copy cells")
    out = ["\t".join(["Orthogroup", *samples])]
    for gid, values in rows:
        if None in values:
            s = samples[values.index(None)]
            raise ValueError(f"{gid} · {s} 缺少拷贝数，未转入 / Missing copy count. Review or select complete rows.")
        check(all(v <= 999999 for v in values), f"{gid} · 拷贝数超出格式范围 / Use at most six digits per count")
        out.append("\t".join([gid, *map(str, values)]))
    check(any(v>1 for _,values in rows for v in values),
          "Binary-only input cannot establish copy dosage / 仅 0、1 的表无法判别是否为 PAV，禁止转入扩张收缩分析")
    return ("\n".join(out) + "\n").encode("utf8"), [s for s in samples if s in excluded], len(rows)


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


def _pan_analyses(options, chart, names, inner, status, copies, report):
    import numpy as np
    from .pan_heaps import heaps
    from .pan_structure import structure
    from .pan_strata import strata

    check(options.heaps or options.structure or options.features or options.terms,
          "Select an analysis or attach a table / 请至少选择一项分析或提供附表")
    check(not options.mapping or options.features or options.terms, "Mapping requires a table / 映射需配合附表使用")
    check(not chart["binary"] or options.distance=="jaccard",
          "Bray–Curtis requires measured counts / 二元 PAV 只能使用 Jaccard 距离")
    classes=chart["classes"]
    valid=[i for i,r in enumerate(status) if r[2]>0 and not r[4]]
    check(valid,"No complete detected groups / 过滤后没有完整且检出的内群同源群")
    out=dict(eligible=len(valid),excluded_missing=classes["uncertain"],excluded_zero=classes["absent"],
             outgroup=len(names)-len(inner),methods={})
    if options.heaps or options.structure:
        matrix=np.array([[copies[i][j] for j in inner] for i in valid],dtype=np.int64)
        presence=matrix>0
        if options.structure and options.distance=="bray_curtis":
            check(np.any(matrix>1),"Binary-only data require Jaccard / 全为 0、1 的矩阵请使用 Jaccard")
        if options.heaps:
            out["heaps"]=heaps(presence,options,report)
        if options.structure:
            out["structure"]=structure(matrix,presence,[names[i] for i in inner],options,report)
        del matrix,presence
    if options.features or options.terms:
        out.update(strata(options,{r[0]:r[1] for r in status},report))
    out["methods"]={k:v["method"] for k,v in out.items() if isinstance(v,dict) and "method" in v}
    report.write("analysis_scope.tsv",["eligible","excluded_missing","excluded_zero","outgroup"],
                 [[out[k] for k in ("eligible","excluded_missing","excluded_zero","outgroup")]])
    return out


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
    # The verified B. oleracea source measures presence, with no copy-dosage estimate.
    binary = inp.public_case == "pan" or inp.matrix_type == "presence"
    keys = ["group_id", "class", "present", "ingroup", "unknown", "positive_calls" if binary else "copies_in"]
    report.write("classification.tsv", keys, status)
    if binary:
        report.write("materials.tsv", ["material", "role", "present", "unknown", "set_PAV"],
                     (row[:4] + [row[5]] for row in totals))
    else:
        report.write("materials.tsv", ["material", "role", "present", "unknown", "observed_copies", "set_PAV", "set_copies"], totals)
    report.write("expectation.tsv", ["n", "expected_pan", "expected_core"], curve)
    report.write("spectrum.tsv", ["present_in", "complete_groups", "ingroup_size"],
                 ([k, histogram[k], n] for k in range(1, n + 1)))
    for presence, path in [(False, "copy_number.tsv"), (True, "PAV.tsv")]:
        if binary and not presence:
            continue
        report.write(path, ["group_id", *samples], ([s[0], *["NA" if x is None else int(bool(x)) if presence else x
                                                           for x in c]] for s, c in zip(status, copies)))
    indices = [i for i in inner] + [i for i in range(len(samples)) if i not in inner]
    # Stratify the heatmap so rare classes are visible even in a large, sorted input.
    buckets = {k: [] for k in classes}
    for s, c in zip(status, copies):
        if len(buckets[s[1]]) < 24:
            buckets[s[1]].append([s[0], s[1], [c[i] for i in indices[:24]]])
    chart = dict(classes={k: counts[k] for k in classes}, materials=[samples[i] for i in indices[:24]],
                 heat=[v for bucket in buckets.values() for v in bucket], curve=curve, n=n, totals=totals,
                 occupancy=[histogram[k] for k in range(1, n + 1)], soft=inp.soft, binary=binary,
                 binary_only=binary or not any(v is not None and v>1 for c in copies for v in c))
    if inp.pan_options is not None:
        chart["analyses"]=_pan_analyses(inp.pan_options,chart,samples,inner,status,copies,report)
    return result({"ingroup": n, "outgroup": len(excluded), "groups": len(status), "uncertain": counts["uncertain"]},
                  keys, status, chart,
                  "Only ingroup columns determine classes. Missing calls make that row uncertain. "
                  "Core: all; private: one; soft: prevalence >= threshold below core; shared: remaining partial. "
                  "Pan/core curves are exact expectations without replacement on complete rows with ingroup presence."
                  + (" Binary presence data only. Copy dosage is unknown." if binary else ""),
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
    check(inp.matrix_type == "copies", "Pan-families need copy counts / 泛基因家族需提供拷贝表")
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
