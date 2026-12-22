"""An inert, self-contained snapshot for colleagues without a PhytoFlow installation."""

from __future__ import annotations

from base64 import b64encode
from html import escape

from phytoflow import __version__

POLICY = "default-src 'none'; img-src data:; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'"
ENGINES = {"wgdi": "WGDI", "ml": "IQ-TREE", "dates": "MCMCTree", "cafe": "CAFE5"}
UNITS = {"blocks": "区块中位数", "anchors": "去重锚点", "pairs": "基因对"}
ROLE = {
    "self": "自比对",
    "out_self": "外群自比对",
    "cross": "种间",
    "out_cross": "含外群",
}
WARN = {
    "location_unmatched": "部分物种的坐标或基因 ID 无法核对，已跳过这些物种的成员定位。",
    "rate_invalid": "部分速率分解、峰位或位点覆盖需核查。已排除带标记的估计。",
    "refit_source": "缺少可对照的原始家族表摘要。请核对 A 和 B 的家族定义。",
    "refit_rescaled": "方案 B 拟合树和主树的相对枝长相符，绝对时间尺度不同。请核对 λ 的时间单位。",
    "refit_boundary": "方案 B 的 λ 接近上界，需核对拟合质量。",
    "clock_b_review": "对照时间树 B 有链诊断异常，须先核对。",
    "clock_b_interval": "对照时间树 B 有节点年龄位于所报区间以外。",
    "clock_b_ingroup": "内群在对照时间树 B 上不构成单系。",
    "clock_b_events": "部分事件在时间树 B 上超出原分支或缺少相同的边。",
    "mcmc_review": "后验时间参数有异常或两链完全相同，请检查采样。",
    "prior_review": "先验采样存在异常，请检查链和校准。",
    "traces_omitted": "缺少原始采样，无法核查链间一致性。",
    "prior_omitted": "已运行先验对照，当前未载入采样。",
    "age_outside_interval": "节点均值超出所给区间。",
    "unscaled": "时间单位未指定，不能直接解释为 Ma。",
    "rounded_tree": "叶端距离有小幅舍入差异。",
    "rooted_topology": "指定分割仅用于确定拓扑根，未继承原始枝长。",
    "comparison_ingroup": "内群在对照树上不构成单系。",
    "outgroup_unspecified": "未指定外类群，沿用输入树根。",
    "unresolved_edges": "多分叉周围缺少四组明确的末端，相关边未计算 gCF。",
    "cafe_unchecked": "无法核对用于拟合 CAFE5 的枝长。",
    "cafe_rescaled": "CAFE5 相对枝长吻合，时间单位需核实。",
    "cafe_boundary": "CAFE5 的 λ 接近上界，请重新检查矩阵和模型。",
    "cafe_zeroes": "已用逐家族变化表核对汇总中省略的零变化。",
    "cafe_p_zero": "CAFE5 报告的家族 P 值含零。请核对模拟分辨率和复跑结果，不能按精确零解释。",
    "partial_counts": "存在未覆盖的分支，空白不能算作零。",
    "ks_unestimated": "部分共线基因对缺少有效 Ks。",
    "ks_sampled": "Ks 使用预先抽取的整区块。未入样的区块保留在结构图中，不计入 Ks 缺值。",
    "empty_evidence": "当前筛选下有事件未命中观测。",
    "mixed_methods": "各比较的 Ks 来源列不同，须确认可比性。",
    "mixed_units": "同时使用了按基因对和按区块计数的比较。",
    "hidden_events": "有事件位于隐藏的分支。",
    "unreported_p": "筛选已排除未报告 P 值的区块。",
    "mirror_p": "双向区块 P 值不同，启用筛选时要求两侧通过。",
    "inferred_extent": "部分轴仅使用观测范围。",
    "interval_only": "部分区块仅有端点。",
    "reference_conflict": "参考长度不一致，请核对版本。",
    "shared_reference": "使用了相同参考在另一组比较中的长度。",
    "dense_tracks": "存在密集的序列轨道，请放大复核。",
}


def fmt(v):
    if v is None or v == "":
        return "—"
    return f"{v:.6g}" if isinstance(v, float) else str(v)


def safe(v):
    return escape(fmt(v), quote=True)


def settings(r):
    return ", ".join(f"{k}={r.parameters[k]}" for k in sorted(r.parameters)) or "not recorded"


def paragraphs(s):
    d, v = s.study, s.view
    if d.atlas:
        from .reference import ATLAS
        yield " ".join([ATLAS["credit"], ATLAS["license"], *ATLAS["links"]])
        yield ATLAS["en"] + " " + ATLAS["methods"]
    if d.demo:
        yield "SIMULATION. All results are illustrative. Do not use these numbers as empirical evidence."
    yield (
        f"PhytoFlow {__version__} was used to review {len(d.taxa)} taxa. "
        f"Designated outgroups were {', '.join(v.outgroups) or 'unspecified'}. "
        f"Scope supplied with the project — {d.scope or 'unspecified'}."
    )
    if s.tree:
        yield (
            f"The primary tree used {'the split at ' + ', '.join(d.project.root_on) if d.rooted else 'the supplied root'}. "
            f"The tree axis used {s.tree.unit}."
            + (f" One input unit was set to {d.project.scale:g} Ma." if d.project.scale else "")
        )
    if s.ancestry:
        order = s.ancestry
        source = (
            (
                f"Projected tracks from {order.ref} (at least {v.paint_min} anchors per run and "
                f"maximum rank step {v.paint_gap})"
            )
            if order.projected
            else "Input gene-order tracks"
        )
        yield (
            f"{source} were checked against proposed chromosome models. "
            f"Each uniquely labeled span required at least {order.query.min_span} consecutive ranks. "
            "Distinct target sequences were counted per comparison, including outgroups. "
            "Any reference row provides context. This test does not resolve orientation or infer ancestral states."
        )
        if any(not m.coverage for m in order.models):
            yield (
                "For symbolic orders, unordered neighboring groups were checked. An intervening label "
                f"or conflict blocked a link. Up to {order.query.max_gap} uncovered ranks were allowed."
            )
        if any(m.coverage for m in order.models):
            yield (
                "For WGDI rank models, target sequences with each model group were counted once per label. "
                "The coordinates of each model were retained separately. Shared labels alone cannot establish homology."
            )
        for model in order.models:
            kind = "Rank model" if model.coverage else "Order hypothesis"
            yield f"{kind} {model.name} for the sampled clade {model.clade}. Source — {model.source}"
    if s.samples:
        if any(a.pair.blocks for a in s.samples.values()):
            limit = "no P filter" if v.max_p == 1 else f"P <= {v.max_p:g} in every recorded direction"
            yield (
                f"The structural filter required at least {v.min_length} anchors per block and {limit}. "
                "Exact self-comparison mirrors were counted once. Coverage used block spans in gene order. "
                "Reference projections describe extant sequence correspondences."
            )
        if any(a.fit["n"] for a in s.samples.values()):
            units = {
                "blocks": "one median per block",
                "anchors": "unique anchor pairs",
                "pairs": "input gene pairs",
            }
            choices = sorted({units[a.mode] for a in s.samples.values() if a.fit["n"]})
            yield (
                f"Finite nonnegative Ks values were summarized using {', '.join(choices)}. "
                f"A binned Gaussian kernel with zero reflection used bandwidth {v.bandwidth:g} on a displayed range "
                f"of 0 to {v.x_max:g}. Descriptive modes were checked at 0.75 and 1.25 times the bandwidth. "
                "Neither duplication dates nor ploidy levels were inferred from Ks."
            )
            if v.ks_prefix:
                selection = s.block_selection
                yield (
                    f"In {selection.series} the {selection.k} blocks with the most anchors were compared to "
                    f"the first {selection.k} in a deterministic hash order ({selection.scheme}). "
                    "The same order broke size ties. "
                    f"The pool comprised {selection.n} of {selection.retained} retained blocks. Unselected blocks in "
                    f"a sampling kit were excluded. Fractions used all valid medians, including off-axis "
                    f"values. The interval was {selection.low:g} to {selection.high:g}, inclusive. Missing values consumed "
                    "a slot. These overlapping prefixes are descriptive and do not date duplications."
                )
            elif v.ks_omit:
                yield (
                    f"Each omission excluded every observation incident to one focal sequence in "
                    f"{s.current.pair.name} once, including within-sequence observations. "
                    f"The density was recomputed with fixed bandwidth and axis. The highest reported mode "
                    f"inside the fixed interval {v.window[0]:g} to {v.window[1]:g} was retained. "
                    "Only informative omissions with at least eight varying observations on the axis "
                    "entered the denominator. These overlapping subsets do not constitute independent replicates."
                )
            elif s.ks_series:
                yield (
                    f"The active Ks series was {s.ks_active.pair.name}. "
                    f"The Ks panel included {', '.join(a.pair.name for a in s.ks_series)}. "
                    "Curve visibility did not change the numerical results."
                )
        for k, a in s.samples.items():
            if a.pair.subset:
                yield (
                    f"{k} — {len(a.pair.sampled)} of {len(a.pair.blocks)} distinct blocks were selected "
                    f"by SHA-256 rank of the gene-pair lists before Ks estimation. "
                    f"{a.in_sample} sampled blocks remain after filtering. "
                    "The structural population was retained separately."
                )
            if a.pair.extension:
                q = a.pair.extension
                which = "the selected blocks" if a.pair.subset else "all distinct blocks"
                yield (
                    f"{k} — An additional WGDI {q['wgdi']} run estimated Ks for {which} "
                    f"in {q['batches']} batches. {q['valid']} of {q['targets']} target pairs had finite, "
                    f"nonnegative {a.pair.method} before filtering. Ks table SHA-256 {q['ks_sha256']}."
                )
    if v.chart == "retention" and not s.retention.problem:
        item = s.retention
        method = "ranks alone with matching lengths" if item.rank_only else "matching gene identifiers and ranks"
        yield (
            f"Reference positions from {item.cross} were joined to {item.own} using {method}. "
            "Distinct focal partners at each reference position were tested for direct self-synteny links. "
            "Triples required all three links. Ks windows used individual self pairs. "
            "Only anchored reference positions entered the denominator. No gene loss was inferred from absent links."
        )
    if s.tree_profiles:
        t = s.tree_profiles
        yield (
            f"The integrated tree used {t.method} self-comparison {t.mode} for {t.event['name']} "
            f"with one run per tip and a fixed window [{t.lo:g}, {t.hi:g}]. Histograms had 96 bins "
            f"from 0 to {t.axis:g}, normalized in height per tip. Window shares include off-axis "
            "values in the denominator. The raw windows are uncorrected for lineage rates."
        )
    if s.rates:
        if s.rates.markers:
            yield (
                f"Exploratory NG86 contrasts used {d.rates[0]['markers']} aligned loci. The maximum of a "
                "zero-reflected Gaussian density was located over 2,048 bins from Ks 0 to 3 with 1,024 "
                "extra bins for padding. The fixed pair-specific bandwidth h was 0.9 times the smaller "
                "of sample SD and nonzero IQR/1.34 times n^(-1/5), clipped to 0.01–0.20, using n values "
                "in range. The focal-scale estimate was mode(AB) + mode(AO) − mode(BO). "
                "Standard deviations used 400 shared draws of whole loci with replacement (sorted locus IDs, "
                "NumPy PCG64 seed 731), with missing distances masked per pair. Peak switches exceeding "
                "one bandwidth at 0.75h or 1.25h, boundary maxima, negative components, constant data, "
                "fewer than eight or less than half of loci in range per pair or jointly, and empty "
                "resamples were flagged. Linked markers and ascertainment of "
                "conserved loci can bias this comparison. These estimates were computed by PhytoFlow."
            )
        yield (
            "The order check uses adjusted ortholog modes on the focal scale with a sensitivity range "
            "of one standard deviation. Overlap remains unresolved. Flagged estimates are excluded."
        )
        if s.rates.probe:
            yield (
                "Separately, each matched locus draw was evaluated by point estimates across all "
                "eligible trios for the selected focal species. The self window and tree were fixed. "
                "Each local outgroup was omitted in that role only. A draw required finite, nonnegative "
                "components in every included trio. A contrary strict order anywhere on the focal path "
                "took precedence. Otherwise, a bracket required all child values below and all parent "
                "values above the window. Overlap or missing bounds left the result open. Changes "
                "were counted on draws valid in both runs. Frequencies do not estimate event probabilities."
            )
    if s.topology:
        yield (
            "Tree differences were measured with unweighted rooted and unrooted Robinson–Foulds distances "
            "on matched leaves. Branch lengths were excluded."
        )
    if d.concordance:
        yield (
            "Gene concordance was calculated on resolved internal splits of the full reference tree. "
            "The denominator comprises gene trees sampling all four incident groups."
        )
    if d.diagnostics:
        yield (
            "Two posterior chains were compared using rank-normalized folded split R-hat, bulk and tail ESS "
            "for each node time. Missing diagnostics, R-hat > 1.01 or either ESS < 400 triggered review."
            + (" Two prior-only chains were checked separately." if d.prior else "")
        )
    if s.ages:
        yield (
            f"The comparison clock ({s.ages.name}, {s.ages.scales[1]:g} Ma per unit) was aligned "
            "by exact clade membership over all tips. Shifts were calculated as comparison minus primary age. "
            "Checking a dated event also required the same parent clade."
        )
    if s.copies:
        yield (
            f"Observed family counts were read from {s.copies.data.kind}. Summary filters used all columns, "
            "including outgroups even if hidden in the figure."
        )
        if s.copies.criteria:
            yield (
                f"Taxon-specific inclusive limits ({s.copies.criteria}) intersected with the "
                f"{v.copies.subset} screen yielded {s.copies.profile_size:,} families before text search. "
                f"The filtered table includes {len(s.copies.matches):,} families."
            )
        if s.member_grid:
            grid = s.member_grid
            yield (
                f"Direct anchors were checked for {grid.family} ({grid.total:,} members across all taxa) "
                f"in N0 order. Rows {grid.rows[0]} to {grid.rows[-1]} and columns {grid.cols[0]} to "
                f"{grid.cols[-1]} yielded {len(grid.cells)} distinct pairs. "
                f"{grid.stats['direct']} had direct anchors in retained blocks and {grid.scored} had "
                "a usable pair Ks from a single eligible comparison. Multiple named data sets for the "
                "same species pair were kept separate. Missing anchors alone cannot establish loss."
            )
            if grid.matchings:
                yield (
                    "For taxa with equal counts of two to twelve members, we counted full one-to-one "
                    "assignments compatible with direct anchors before and after block filters. "
                    "Each comparison was evaluated separately across the complete HOG without using Ks, "
                    "the species tree or the protein tree. A unique assignment does not establish orthology."
                )
    if d.cafe:
        yield (
            "Branch directions count families increasing or decreasing from the parent. "
            "These are directional counts, not net changes in gene number."
            + (
                " Family-level P values were adjusted by Benjamini–Hochberg over the complete imported test set "
                "before filtering. These tests do not establish branch significance."
                if d.matrix.pvalues
                else ""
            )
        )
    for fit, m in [("A", d.matrix), ("B", d.refit.b if d.refit else None)]:
        tests = m.test_info if m else None
        if tests and tests["reported_zero"]:
            yield (
                f"Fit {fit} reported {tests['reported_zero']:,} zero P values among {tests['tests']:,} "
                f"tests. A screen on imported values retained {tests['bh_hits']:,} at BH-adjusted P ≤ 0.05. "
                "Reported zeros can reflect limited simulation resolution. "
                + (
                    f"A sensitivity check raising only zeros to the smallest observed positive P "
                    f"({tests['positive_min']:.5g}) retained {tests['bh_sensitivity']:,}. "
                    "This diagnostic does not replace the original tests or correct simulation error."
                    if tests["positive_min"]
                    else "No positive P value was available for a sensitivity check."
                )
            )
    if d.genome_index:
        yield (
            "Extant root-HOG members were matched by exact taxon and gene ID to chromosome ranks, "
            "using supplied coordinates where available or the union of explicit anchors. Family "
            "identity was checked against CAFE5 terminal counts. Members were counted once per taxon "
            "regardless of the number of anchors, without applying Ks or block filters. The analysis "
            "locates members of changing families and cannot assign change to a particular genomic locus."
        )
    if s.copytree:
        p = s.copytree
        size = p.result.sizes
        target = ", ".join(sorted(p.result.target)) or "no internal target"
        yield (
            f"We matched tips of {p.forest.n:,} supplied gene trees to root HOGs by parent "
            f"orthogroup and unambiguous member IDs. For {target}, {size['tested']:,} of {size['all']:,} "
            "represented HOGs contained all their members, all target species and a species outside "
            "the clade, with enough tree tips to test an internal split. We inspected both sides of each "
            "unrooted internal edge for exactly one member per target species and no other tips. "
            "We excluded explicitly zero-length splits. All input leaves were retained in the test. "
            "Shared groups required identical gene sets in both trees. Complete linkage required direct "
            "collinearity anchors for all member pairs in retained blocks regardless of Ks. "
            "Species-tree-based resolutions are not independent replicates. Group counts are descriptive."
        )
        c = p.cohort
        window = c.window
        pool = "copy-number matches represented by trees" if p.q.use_copies else "all represented HOGs"
        screen = "unrestricted"
        if window and p.q.self_ks != "all":
            criterion = (
                "at least one hit per target species"
                if p.q.self_ks == "every"
                else "every within-species pair in each target species"
            )
            screen = (
                f"{criterion}, requiring at least two copies per species ({window['method']}, {window['interval']})"
            )
        yield (
            f"Cohort before text search and tree filters. Starting with {len(c.base):,} {pool}, "
            f"the self Ks filter was {screen}. Of {len(c.kept):,} retained HOGs, "
            f"{c.filtered['tested']:,} could be tested. At least {p.q.minimum} groups were observed "
            f"in tree A for {c.filtered['multiple']:,} HOGs and shared across two trees for {c.filtered['shared']:,}. "
            f"{c.filtered['anchored']:,} HOGs had at least {p.q.minimum} fully linked groups "
            "(shared groups only for paired trees)."
        )
        if p.q.support_method:
            score = p.support.counts
            yield (
                f"For the method labelled {p.q.support_method}, the user declared edge labels as "
                f"SH-aLRT/UFBoot percentages. Among those HOGs, {score['pass']:,} had at least "
                f"{p.q.minimum} fully linked groups meeting both cutoffs (SH-aLRT ≥ {p.q.alrt:g}% "
                f"and UFBoot ≥ {p.q.ufboot:g}%). {score['below']:,} fell below the cutoffs, "
                f"{score['unknown']:,} were unresolved due to missing or ambiguous support, and "
                f"{score['ineligible']:,} had too few fully linked groups. This sensitivity screen "
                "does not test the mechanism of duplication."
            )
    if s.paralogs:
        x = s.paralogs
        n = sum(not m["reason"] for m in x.meta.values())
        yield (
            f"For {x.event['name']} ({x.event['branch']}), unordered pairs of distinct genes "
            f"from the same species and family were counted once across retained self blocks in "
            f"{n} taxa. Each tip contributed at most one vote per family with a pair in the "
            f"uncorrected {x.src.method} Ks interval [{x.lo:g}, {x.hi:g}]. "
            "Unsampled pairs and missing estimates were tracked separately. "
            "Shared hits do not establish shared duplication or causation of a count change."
        )
        if x.controls:
            yield (
                f"Among {x.index.sizes['all_descendants']:,} families with a hit in every descendant, "
                f"{x.all_hits['hit']:,} had at least one hit in {len(x.controls)} selected control taxa. "
                f"{x.all_hits['complete']:,} had no control hit and complete scores for retained within-family "
                "pairs with at least one scored pair in every control. This screen does not test absence of duplication."
            )
    if d.refit:
        r = d.refit
        if r.screen:
            yield (
                f"Among paired families, {r.screen['bh_changed']:,} differed in their status at "
                "BH-adjusted P ≤ 0.05. Each screen used all reconstructed families in the respective fit."
            )
        yield (
            f"The second CAFE5 fit ({r.name}) was checked against the {r.clock} time tree "
            f"and used {len(r.tips)} taxa. The two fits had {r.a_count:,} "
            f"and {r.b_count:,} reconstructed families. The paired comparison used {r.common:,} shared "
            f"family IDs with identical observed counts on all common tips. Both endpoints of each of "
            f"{len(r.rows)} edges were matched. The incoming branch of a restricted root was excluded. "
            "Unpaired observations remained missing. The two fits need not share parameter estimates. "
            + (
                "The recorded input matrix digests matched."
                if r.same_source
                else "Original table identity was not verified by matching input hashes."
            )
        )
    yield (
        "Run records below refer to digest-matched outputs only. Verify versions, sample selection, "
        "annotations, calibrations, external analyses and citation details against the original study records."
    )
    jobs = [("", r) for r in d.receipts]
    if s.ages:
        jobs.extend(("Clock B / ", r) for r in d.reference_clock.receipts)
    if d.refit and d.refit.receipt:
        jobs.append(("Fit B / ", d.refit.receipt))
    for prefix, r in jobs:
        record = prefix + ENGINES[r.engine] + (f" / {r.comparison}" if r.comparison else "")
        if (
            r.engine == "wgdi"
            and r.comparison in s.samples
            and s.samples[r.comparison].pair.sampled
            and "ks" not in r.outputs
        ):
            record += " / structural stage only"
        if r.chain:
            record += f" / tree from chain {r.chain}"
        yield f"{record} — {settings(r)}. Task SHA-256 {r.job_sha256}."
        if r.engine == "cafe" and "original_families" in r.stats:
            m = r.stats
            yield (
                f"Of {m['original_families']} original families, {m.get('input_families', '?')} were submitted "
                f"to CAFE5 and {m.get('reconstructed_families', '?')} were reconstructed. "
                f"Threshold exclusions numbered {m.get('spread_removed', '?')}. "
                "Review family_audit.tsv in the original analysis archive."
            )
        for a in r.calibrations:
            yield f"Calibration {a.clade} ({a.lower:g}–{a.upper:g} Ma). Source as supplied — {a.source}"
        for note in r.notes:
            yield f"Run note — {note}"


def methods(s):
    return "\n\n".join(paragraphs(s)) + "\n"


def table(head, rows):
    th = "".join(f'<th scope="col">{safe(v)}</th>' for v in head)
    lines = "".join("<tr>" + "".join(f"<td>{safe(v)}</td>" for v in row) + "</tr>" for row in rows)
    return f'<div class="scroll"><table><thead><tr>{th}</tr></thead><tbody>{lines}</tbody></table></div>'


def section(title, body, caption=""):
    return f"<section><h2>{safe(title)}</h2>{body}" + (f"<p>{safe(caption)}</p>" if caption else "") + "</section>"


def evidence(s):
    d, v = s.study, s.view
    if s.ancestry:
        p = s.ancestry
        yield section(
            "祖先核型假说 · " + p.model.name,
            table(
                ["假说染色体", "区块顺序"],
                ([c.name, " · ".join(c.groups)] for c in p.model.chromosomes),
            ),
            p.model.source,
        )
        yield section(
            ("组覆盖" if p.model.coverage else "区块相邻性") + " · 各比较命中的不同序列数",
            table(
                ["目标物种", "输入或比较", "项目外群"]
                + [e["left"] + (" / " + e["right"] if e["right"] else "") for e in p.edges],
                (
                    [
                        r["taxon"],
                        r["pair"] or r["origin"],
                        "是" if r["outgroup"] else "否",
                        *p.counts(r),
                    ]
                    for r in p.rows
                ),
            ),
            "横线表示缺少数据或相应组未达到检测要求。参考行仅作基线。不能据此推断方向、祖先状态或重排机制。",
        )
    if s.copytree:
        p = s.copytree
        sizes = p.result.sizes
        c = p.cohort
        current = c.filtered
        counts = c.sizes
        title = "家族拷贝筛选" if p.q.use_copies else "全部已入树的 HOG"
        which = {
            "all": "不限",
            "every": "每个目标物种至少一对命中",
            "complete": "每个目标物种所有基因对均命中",
        }[p.q.self_ks]
        yield section(
            f"拷贝树交叉筛选 · {title} · 分组下限 {p.q.minimum}",
            table(
                [
                    "入树且满足范围",
                    "各物种至少一对",
                    "各物种全部对",
                    "本次纳入",
                    "可核对",
                    "A 达标",
                    "两树共有达标",
                    "全锚定达标",
                ],
                [
                    [
                        counts["all"],
                        counts["every"] if c.window else None,
                        counts["complete"] if c.window else None,
                        current["all"],
                        current["tested"],
                        current["multiple"],
                        current["shared"],
                        current["anchored"],
                    ]
                ],
            ),
            f"自比 Ks 条件为{which}。每个目标物种至少两份才可命中。分组下限用于后三列。"
            "所有数字在文本检索和树分组筛选之前计算。每个 HOG 只计一次。",
        )
        if p.q.support_method:
            yield section(
                "分支支持度敏感性检查 · " + p.q.support_method,
                table(
                    ["达标", "低于阈值", "无法判断", "全锚定组不足"],
                    [[p.support.counts[k] for k in ("pass", "below", "unknown", "ineligible")]],
                ),
                f"按用户声明的顺序读取 SH-aLRT ≥ {p.q.alrt:g}% 和 UFBoot ≥ {p.q.ufboot:g}%。"
                f"家族须有至少 {p.q.minimum} 个全锚定分组同时满足两项，双树还须成员集合相同。"
                "缺失、重复或格式异常的标签可能改变判定时列为无法判断。阈值仅供敏感性检查。",
            )
        rows = [p.result.scores[f] for f in p.matches[:25]]
        if p.row and p.row not in rows:
            rows.append(p.row)
        yield section(
            "多拷贝树 · " + (p.q.branch or "暂无可选物种分支"),
            table(
                ["HOG", "母组", "入树 / 应有", "状态", "A", "B", "共有", "全锚定"],
                (
                    [
                        r["family"],
                        r["og"],
                        f"{r['observed']} / {r['expected']}",
                        r["status"],
                        r["groups_a"],
                        r["groups_b"],
                        r["shared"],
                        r["anchored"],
                    ]
                    for r in rows
                ),
            ),
            f"共 {p.forest.n:,} 棵树。已核对 {sizes['tested']:,} / {sizes['all']:,} 个家族。"
            f"筛选后共 {len(p.matches):,} 个，展示前 25 个和当前选择。"
            "横线表示不适用或条件不满足。双树的全锚定要求成员集合相同且每一对都有跨物种锚点。"
            "两棵树可能有共同来源，不能据此确定加倍或直系同源关系。",
        )
        if p.row:
            r = p.row
            yield section(
                "拷贝分组 · " + p.q.family,
                table(
                    ["组", "A", "B", "目标成员", "直接锚点 / 应查物种对"],
                    (
                        [
                            i,
                            "✓" if g.a is not None else "",
                            "✓" if g.b is not None else "",
                            " · ".join(k.species + " / " + k.gene for k in g.genes),
                            f"{g.links['linked']} / {len(g.genes) * (len(g.genes) - 1) // 2}",
                        ]
                        for i, g in enumerate(p.groups, 1)
                    ),
                ),
                f"A · {r['method_a']}    B · {r['method_b'] or '未提供'}。在完整输入树上核对，"
                "每组须占据一条内边的一侧，每个目标物种恰有一个成员且没有其他叶。结构锚点不限 Ks。",
            )
    if s.paralogs:
        x = s.paralogs
        missing = {
            "choose": "待选来源",
            "coordinates": "坐标矛盾",
            "method": "方法不同",
            "missing": "未提供",
        }
        yield section(
            "家族锚点 · " + x.event["name"] + " · " + x.event["branch"],
            table(
                [
                    "物种",
                    "分支后代",
                    "项目外群",
                    "自比来源",
                    "同家族基因对",
                    "未抽样",
                    "无估值",
                    "有效 Ks",
                    "区间内基因对",
                    "命中家族",
                ],
                (
                    [
                        t,
                        "是" if t in x.index.inside else "否",
                        "是" if m["outgroup"] else "否",
                        missing.get(m["reason"], m["name"]),
                        m.get("within"),
                        m.get("unsampled"),
                        m.get("unestimated"),
                        m.get("scored"),
                        m.get("hits"),
                        m.get("hit_families"),
                    ]
                    for t, m in x.meta.items()
                ),
            ),
            f"{x.src.method} Ks ∈ [{x.lo:g}, {x.hi:g}]。{len(x.index.inside)} 个后代中，"
            f"至少一个命中的家族有 {x.index.sizes['descendant']:,} 个，全部命中的有 "
            f"{x.index.sizes['all_descendants']:,} 个。每个物种每个家族最多计一票。"
            "区间没有校正物种间的速率差异。同一家族内的不同基因对可能来自不同复制事件。",
        )
        if x.controls:
            names = {
                "hit": "至少一份对照命中",
                "complete": "无命中，每个对照都可测且保留对均有值",
                "incomplete": "无命中，每个对照都可测，但有基因对缺值",
                "some": "无命中，仅部分对照可测",
                "none": "有多拷贝对照，全部对照均无有效值",
                "few": "所有对照均不足两份拷贝",
            }
            yield section(
                "家族锚点的对照范围 · " + " / ".join(x.controls),
                table(
                    ["互斥类别", "全部后代命中的家族", "当前范围内", "筛选后"],
                    (
                        [
                            names[k],
                            x.all_hits[k],
                            x.distribution[k],
                            x.distribution[k] if x.q.control_state in ("all", k) else 0,
                        ]
                        for k in names
                    ),
                ),
                "每个对照至少有一对有效的同家族自比 Ks 才算该对照可测。当前范围按家族范围、分支变化与名称筛选。"
                "仅检查过滤后保留的锚点。没有命中不能排除复制事件，也不能证明其他谱系特有。",
            )
        else:
            yield section(
                "家族锚点的对照范围",
                "",
                "对照集合为空或指定物种已不适用，不能据此判定没有命中。",
            )
    if d.genome_index:
        x = s.locations
        yield section(
            "分支家族的现生成员 · " + x.q.branch,
            table(
                [
                    "物种",
                    "外群",
                    "参与拟合",
                    "坐标来源",
                    "预期成员",
                    "已定位",
                    "扩张家族成员",
                    "收缩家族成员",
                    "未定位",
                ],
                (
                    [
                        t["taxon"],
                        "是" if t["out"] else "否",
                        "是" if t["fitted"] else "否",
                        t["origin"] or t["problem"],
                        t["expected"],
                        t["placed"],
                        t["gain"],
                        t["loss"],
                        t["unplaced"],
                    ]
                    for t in x.taxa.values()
                ),
            ),
            f"家族筛选 {x.q.gate}。仅沿用与原始 N0 表末端计数相符的 {x.family_total:,} 个家族。"
            "坐标来自所给注释或可核对的共线锚点。方向属于所选分支上的家族，无法据此确定新增或丢失拷贝的位置。",
        )
    if d.refit:
        r = d.refit
        yield section(
            "家族重拟合 · " + r.name + (" · 时间树 B" if r.clock == "comparison" else " · 时间树 A"),
            table(
                [
                    "分支",
                    "A 全部 +/−",
                    "B 全部 +/−",
                    "A 配对 +/−",
                    "B 配对 +/−",
                    "有无变化",
                    "相反",
                    "仅幅度不同",
                    "变化相同",
                ],
                (
                    [
                        k,
                        " / ".join(map(str, row["all_a"])),
                        " / ".join(map(str, row["all_b"])),
                        f"{row['a_up']} / {row['a_down']}",
                        f"{row['b_up']} / {row['b_down']}",
                        row["switch"],
                        row["reverse"],
                        row["magnitude"],
                        row["equal"],
                    ]
                    for k, row in r.rows.items()
                ),
            ),
            f"A 和 B 分别重建 {r.a_count:,} 和 {r.b_count:,} 个家族。配对使用两侧都重建的 {r.common:,} 个。"
            "只比较两端完全匹配的分支，单侧缺失不补零。背景家族、模型设定与物种取样都可能影响结果。",
        )
        if r.screen:
            z = r.screen
            yield section(
                "家族检验的重复性",
                table(
                    [
                        "配对家族",
                        "原始 P 不同",
                        "同时通过",
                        "只在 A 通过",
                        "只在 B 通过",
                        "均未通过",
                    ],
                    [
                        [
                            r.common,
                            z["changed"],
                            z["both"],
                            z["a_only"],
                            z["b_only"],
                            r.common - z["both"] - z["a_only"] - z["b_only"],
                        ]
                    ],
                ),
                "两次拟合分别在各自全部家族中校正，再取交集对照 BH 校正 P ≤ 0.05 的状态。"
                "家族检验无法定位分支。请同时检查模拟精度、拟合条件和零值数量。",
            )
    if s.samples:
        yield section(
            "共线区块与 Ks",
            table(
                [
                    "比较",
                    "角色",
                    "保留 / 去镜像后",
                    "锚点行",
                    "抽样保留",
                    "单位",
                    "Ks 列",
                    "有效",
                    "缺值",
                    "中位数",
                    "超出横轴",
                ],
                (
                    [
                        k,
                        ROLE[a.role],
                        f"{len(a.blocks)} / {len(a.pair.blocks)}" if a.pair.blocks else None,
                        a.anchors if a.pair.blocks else None,
                        a.in_sample,
                        UNITS[a.mode],
                        a.pair.method,
                        a.fit["n"],
                        a.missing,
                        a.fit["median"],
                        a.fit["over"],
                    ]
                    for k, a in s.samples.items()
                ),
            ),
            "有效值和中位数包括横轴外的数值。缺值按本行统计单位计算，纯结构数据没有 Ks。取样不完整时不能推断全基因组的峰或覆盖。",
        )
    if v.ks_prefix:
        selection = s.block_selection
        t = selection.ties
        span = "无有效组合" if t["min"] is None else f"{t['min']:.2%}–{t['max']:.2%}"
        yield section(
            "区块选择敏感性 · " + selection.series,
            table(
                ["选择", "取用", "有效", "缺失", "命中", "命中比例", "中位数"],
                [
                    [
                        name,
                        r["k"],
                        r["valid"],
                        r["missing"],
                        r["hits"],
                        f"{r['fraction']:.2%}" if r["fraction"] is not None else None,
                        r["median"],
                    ]
                    for name, r in zip(("全部可比", "按锚点数", "按哈希"), selection.summary)
                ],
            ),
            f"在 {selection.retained} 个保留区块中比较 {selection.n} 个。界线上 {t['size']} 个区块各有 "
            f"{t['anchors']} 个锚点，取 {t['take']} 个。并列选择产生的非空命中比例范围为 {span}。"
            + ("部分选择可能使分母为零。" if t["can_empty"] else "")
            + "缺值占名额，不计入分母。抽样包只比较已抽中的区块。此范围不能解释为置信区间。",
        )
    if v.ks_omit:
        o = s.omission
        states = {
            "mode": "有峰",
            "absent": "无峰",
            "insufficient": "样本或变异不足",
            "unrepresented": "无有效值可剔除",
        }
        yield section(
            "逐条剔除染色体 · " + o.series,
            table(
                [
                    "剔除序列",
                    "剔除有效值",
                    "保留有效值",
                    "保留缺失",
                    "轴内",
                    "区间内",
                    "区间占比",
                    "峰位",
                    "状态",
                    "三档检出",
                ],
                (
                    [
                        r["chromosome"] or "未剔除",
                        r["removed"],
                        r["valid"],
                        r["missing"],
                        r["axis"],
                        r["hits"],
                        f"{r['fraction']:.2%}" if r["fraction"] is not None else None,
                        r["position"],
                        states[r["state"]],
                        ("是" if r["persistent"] else "否") if r["persistent"] is not None else None,
                    ]
                    for r in [o.primary, *o.trials]
                ),
            ),
            f"固定区间 {o.low:g}–{o.high:g}，可评估的 {o.evaluated} 次剔除中 {o.detected} 次检出峰。"
            "每次移除任一端涉及该序列的观测，分母包括轴外有效值。各次样本重叠，检出比例不能当作置信度。",
        )
    if v.chart == "retention" and not s.retention.problem:
        t = s.retention
        yield section(
            "锚点回查",
            table(
                [
                    "参考",
                    "目标",
                    "参考位点",
                    "多个对应",
                    "自比支持",
                    "有效 Ks",
                    "区间内",
                    "三点互连",
                    "三点均命中",
                ],
                [
                    [
                        t.ref,
                        t.target,
                        t.total["all"],
                        t.total["multi"],
                        t.total["linked"],
                        t.total["estimated"],
                        t.total["hit"] if v.window else None,
                        t.total["triangle"],
                        t.total["tri_hit"] if v.window else None,
                    ]
                ],
            ),
            ("仅按基因序号连接。" if t.rank_only else "同时匹配 ID 和基因序号。")
            + "每列按有种间锚点的参考位点去重。区间按单对锚点的 Ks 判定。",
        )
    if s.topology:
        yield section(
            "两棵树的拓扑差异",
            table(
                ["范围", "物种", "有根 RF", "无根 RF", "仅定根不同"],
                (
                    [
                        "全树" if k == "full" else "内群",
                        m["tips"],
                        m["rooted"]["rf"],
                        m["unrooted"]["rf"],
                        "是" if m["root_only"] else "否",
                    ]
                    for k, u in s.topology.scopes.items()
                    for m in [u.stats]
                ),
            ),
            "RF 是两棵树非平凡分支集合的对称差。零表示在相应口径下未检出拓扑差异。",
        )
    if d.concordance:
        cf = d.concordance
        yield section(
            "基因树一致性",
            table(
                ["边", "参考树分支", "SH-aLRT / UFBoot", "可判定", "一致", "gCF (%)"],
                (
                    [
                        r["id"],
                        " ↔ ".join(r["branches"]),
                        r["support"],
                        r["n"],
                        r["counts"][0],
                        r["gcf"],
                    ]
                    for r in cf.rows
                ),
            ),
            f"使用全树。共 {cf.n} 棵基因树，{cf.partial} 棵缺少部分物种。gCF 的分母为四个相邻类群均有取样的基因树。",
        )
    for title, diag in [("后验双链", d.diagnostics), ("先验双链", d.prior)]:
        if diag:
            yield section(
                title,
                table(
                    ["参数", "分支", "R̂", "Bulk ESS", "Tail ESS", "复核"],
                    (
                        [
                            r["name"],
                            r["clade"],
                            r["rhat"],
                            r["bulk"],
                            r["tail"],
                            "是" if r["review"] else "",
                        ]
                        for r in diag.rows.values()
                    ),
                ),
                f"每链 {diag.n} 次保留采样，{diag.flags} 个时间参数触发复核。"
                + ("两链时间矩阵完全相同，须检查。" if diag.same else "诊断只涵盖节点时间。"),
            )
    if s.ages:
        yield section(
            "时间方案对照 · " + s.ages.name,
            table(
                ["分支", "A (Ma)", "B (Ma)", "B − A (Ma)", "区间重叠"],
                (
                    [
                        r["clade"],
                        (r["left"] or {}).get("age"),
                        (r["right"] or {}).get("age"),
                        r["delta"],
                        None if r["overlap"] is None else ("是" if r["overlap"] else "否"),
                    ]
                    for r in s.ages.rows
                ),
            ),
            "基于全树的实际后代集合。时间差和区间重叠均为描述性结果。CAFE5 只关联主树 A。",
        )
        if s.ages.events:
            yield section(
                "事件与对照时间树的相容性",
                table(
                    ["事件", "分支", "年龄 (Ma)", "核查状态"],
                    ([e["name"], e["clade"], e["age"], e["state"]] for e in s.ages.events),
                ),
                "inside 和 outside 表示是否仍在对应枝内。different_edge 表示分支或父节点已改变。branch_only 仅定位至枝。",
            )
        b = d.reference_clock.diagnostics
        if b:
            yield section(
                "对照树 B 后验双链",
                table(
                    ["参数", "分支", "R̂", "Bulk ESS", "Tail ESS", "复核"],
                    (
                        [
                            r["name"],
                            r["clade"],
                            r["rhat"],
                            r["bulk"],
                            r["tail"],
                            "是" if r["review"] else "否",
                        ]
                        for r in b.rows.values()
                    ),
                ),
                f"每链 {b.n} 次保留采样，{b.flags} 个时间参数触发复核。",
            )
    if s.copies:
        c = s.copies
        yield section(
            "家族拷贝",
            table(
                [
                    "来源",
                    "全部",
                    "各物种单拷贝",
                    "内群各一份",
                    "其中外群有例外",
                    "仅内群检出",
                    "仅外群检出",
                    "当前命中",
                ],
                [
                    [
                        c.data.kind,
                        *(c.stats.get(k) for k in ("all", "single", "single_in")),
                        c.exceptions,
                        c.stats.get("in_only"),
                        c.stats.get("out_only"),
                        len(c.matches),
                    ]
                ],
            ),
            "内群各一份不约束外群拷贝数。观察到零份还需要排查注释与组装缺口。",
        )
    if s.member_grid:
        grid = s.member_grid
        yield section(
            "家族锚点矩阵 · " + grid.family,
            table(
                ["序号", "物种", "基因", "项目外群", "记录的序列", "基因序号"],
                [
                    [
                        m["index"],
                        m["taxon"],
                        m["gene"],
                        "是" if m["outgroup"] else "否",
                        "冲突" if m["conflict"] else m["chromosome"],
                        m["rank"],
                    ]
                    for m in (grid.member(i) for i in (grid.q.row, grid.q.column))
                ],
            )
            + table(
                [
                    "比较",
                    "状态",
                    "原有区块",
                    "保留区块",
                    "代表区块",
                    "方法",
                    "估值状态",
                    "单对 Ks",
                ],
                [
                    [
                        r["comparison"],
                        r["state"],
                        r["raw"],
                        r["kept"],
                        r["block"],
                        r["method"],
                        r["ks_status"],
                        r["ks"],
                    ]
                    for r in grid.current["evidence"]
                ]
                or [["—", "unavailable", None, None, None, None, None, None]],
            ),
            f"本页 {len(grid.cells)} 对，{grid.stats['direct']} 对直接相连。表格列出选中格的证据。"
            "同一对在多份输入中的 Ks 各自保留。没有直接锚点不能判断发生了丢失。",
        )
        if grid.matchings:
            yield section(
                "可行的一一配法",
                table(
                    [
                        "比较",
                        "各有几份",
                        "排列总数",
                        "筛选前",
                        "筛选后",
                        "共有基因对",
                        "含选中对",
                        "缺锚点成员",
                        "坐标冲突",
                    ],
                    [
                        [
                            m["comparison"],
                            m["n"],
                            m["possible"],
                            m["before"],
                            m["after"],
                            m["forced"] if m["after"] else None,
                            m["through"],
                            m["missing"],
                            "是" if m["conflict"] else "否",
                        ]
                        for m in grid.matchings
                    ],
                ),
                "全家族中两物种各有 2–12 份且数量相同。配法只用直接锚点。唯一配法不能证明直系同源。",
            )
    if d.cafe:
        note = "增加和减少分别统计相对父节点发生变化的家族数，按分支后代集合核对。"
        if d.matrix.pvalues:
            note += (
                f"共 {len(d.matrix.pvalues)} 个家族检验，{sum(x <= 0.05 for x in d.matrix.adjusted)} 个 BH 校正值 ≤ 0.05。"
                "家族层面的检验不能用来判断具体分支显著。"
            )
            info = d.matrix.test_info
            if info["reported_zero"]:
                note += f"其中有 {info['reported_zero']:,} 个报告为零的原始 P 值。"
                if info["positive_min"]:
                    note += (
                        f"仅将零值改为最小正值 {info['positive_min']:.5g} 再校正，过线 {info['bh_sensitivity']:,} 个。"
                        "此为模拟分辨率敏感性检查，不改动原检验。"
                    )
        yield section(
            "CAFE5 分支方向",
            table(
                ["分支", "角色", "增加", "减少", "树视图可见枝"],
                (
                    [
                        b["key"],
                        b["role"],
                        *(b["counts"] or (None, None)),
                        "是" if b["visible"] else "否",
                    ]
                    for b in s.branches
                    if not b["root"]
                ),
            ),
            note,
        )
    if s.tree_profiles:
        t = s.tree_profiles
        yield section(
            "综合树 · 自比 Ks · " + t.event["name"],
            table(
                [
                    "物种",
                    "显示",
                    "外群",
                    "来源",
                    "区间内",
                    "有效",
                    "缺值",
                    "横轴内",
                    "抽样",
                    "状态",
                ],
                (
                    [
                        r["taxon"],
                        "是" if r["visible"] else "否",
                        "是" if r["outgroup"] else "否",
                        r["series"] or "—",
                        r.get("hits"),
                        r.get("valid"),
                        r.get("missing"),
                        r.get("on_axis"),
                        "是" if r.get("sampled") else "否" if r["series"] else "—",
                        r["status"],
                    ]
                    for r in t.rows.values()
                ),
            ),
            f"{t.method} · {t.mode}。窗口 {t.lo:g}–{t.hi:g}。每行高度独立缩放，缺数据不等于零。",
        )
    if s.rates and s.rates.markers:
        yield section(
            "候选直系同源位点 · NG86",
            table(
                [
                    "目标",
                    "比较",
                    "局部外群",
                    "完整",
                    "均在轴内",
                    "总位点",
                    "原始",
                    "调整后",
                    "联合 SD",
                    "核查",
                ],
                (
                    [
                        row["focal"],
                        row["sister"],
                        row["outgroup"],
                        row["complete"],
                        row["shared"],
                        row["markers"],
                        row["original"],
                        row["adjusted"],
                        row["sd"],
                        ", ".join(row["flags"]) or "—",
                    ]
                    for row in d.rates
                ),
            ),
            "每次按相同位点编号重抽样，在每组物种对内排除缺失值。保守位点的选择、物种取样和连锁都可能影响结果。",
        )
    if s.rates and s.rates.order:
        labels = {"conflict": "次序冲突", "between": "两端吻合", "open": "边界不完整"}
        yield section(
            "Ks 相对次序",
            table(
                ["待核查分支", "所选区间", "命中", "与分化位置比较"],
                (
                    [
                        r["branch"],
                        "–".join(map(fmt, v.window)),
                        s.rates.window_hits,
                        labels[r["status"]],
                    ]
                    for r in s.rates.order
                ),
            ),
            f"来自 {v.rate_series}。按目标谱系的校正分化位置 ±1 SD 核查，需确认 Ks 估计方法可比。",
        )
        if s.rates.probe:
            probe = s.rates.probe
            yield section(
                "局部外群敏感性 · " + v.rate_edge,
                table(
                    [
                        "暂不作外群",
                        "三元组",
                        "子 / 父",
                        "两端吻合",
                        "边界不完整",
                        "次序冲突",
                        "不可用",
                        "配对改变 / 共同有效",
                    ],
                    (
                        [
                            m["omit"] or "全部保留",
                            m["trios"],
                            f"{q['child']} / {q['parent']}",
                            q["between"],
                            q["open"],
                            q["conflict"],
                            q["invalid"],
                            f"{q['changed']} / {q['paired']}" if m["omit"] and q["paired"] else "—",
                        ]
                        for m, rows in probe.results
                        for q in [rows[probe.edge]]
                    ),
                ),
                f"{v.rate_series} · Ks {v.window[0]:g}–{v.window[1]:g}。排除 {probe.flagged} 组有质控提示的记录。"
                "固定树和自比区间，每次只移除指定物种作为局部外群的三元组。400 次位点重抽逐次用点估计核对。"
                "分解有负值或缺失时整次不计。没有可用三元组时整组不可用。状态频数不能作为事件支持概率。",
            )
    if s.events:
        yield section(
            "研究者标注的假说",
            table(
                [
                    "标记",
                    "类型",
                    "状态",
                    "分支",
                    "来源",
                    "命中 / 有效",
                    "独立年代 (Ma)",
                    "记录",
                ],
                (
                    [
                        e["name"],
                        e["kind"],
                        e["status"],
                        e["branch"],
                        e["source"],
                        f"{st['hits']} / {st['total']}" if st else None,
                        e["age"],
                        e["evidence"],
                    ]
                    for e in s.events
                    for st in [e["evidence_stats"]]
                ),
            ),
            "状态来自用户记录。命中一个 Ks 窗口不能确定事件类型或时间。",
        )


CSS = """
:root{color-scheme:light;--ink:#153442;--green:#106c66;--line:#dce4e3}
*{box-sizing:border-box}
body{margin:0 auto;padding:2rem 5vw 4rem;max-width:1250px;background:#f5f7f5;color:var(--ink);
 font:15px/1.65 system-ui,-apple-system,'Microsoft YaHei',sans-serif;overflow-wrap:anywhere}
h1,h2,p{margin:0}h1{font-size:clamp(1.6rem,3.8vw,2.65rem);line-height:1.2;letter-spacing:-.04em;margin:.55rem 0}
h2{font-size:1.2rem;margin-bottom:.8rem}header{border-top:5px solid var(--green);padding:1.3rem 0 .3rem}
header small,footer{color:var(--green);font-weight:650;letter-spacing:.1em}
section,figure{background:white;padding:1.35rem 1.6rem;margin:1rem 0;border:1px solid var(--line);border-radius:14px}
figure img{width:100%;max-height:1120px;object-fit:contain;display:block}
figcaption,p{margin-top:.75rem;color:#47646c}
aside{background:#fff1d5;color:#72400e;border-left:4px solid #de8838;padding:.8rem 1rem;margin:1rem 0}
ol,ul{padding-left:1.35rem;margin:.3rem 0}
header p{color:var(--ink)}strong{font-weight:650;color:var(--green)}.scroll{overflow:auto}
table{width:100%;font-size:.88rem;text-align:left;border-collapse:collapse}
td,th{padding:.5rem .7rem;vertical-align:top;border-bottom:1px solid var(--line);font-variant-numeric:tabular-nums}
th{color:var(--green);background:#eff6f5;white-space:nowrap}summary{cursor:pointer;color:var(--green)}
pre{white-space:pre-wrap;font:inherit;font-size:.9rem;color:#3f555e}
@media(max-width:680px){body{padding:1rem}section,figure{padding:.9rem}}
@media print{body{font-size:10pt;background:white;padding:0}section,figure{padding:.6rem 0;border:none}
figure img{max-height:75vh}figure,tr,aside{break-inside:avoid}h2{break-after:avoid}
.scroll{overflow:visible}table{font-size:8pt;table-layout:fixed}td,th{padding:.2rem;white-space:normal}}
"""


def render(s, svg):
    """The same bytes can be shared by themselves or read in a project ZIP."""
    d, v = s.study, s.view
    warnings = list(s.warnings)
    for a in s.samples.values():
        warnings.extend(a.pair.warnings)
        if a.omitted_p:
            warnings.append("unreported_p")
    warnings = list(dict.fromkeys(warnings))
    out = ", ".join(v.outgroups) or "未指定"
    root = ("、".join(d.project.root_on) or "沿用输入") if s.tree else "无主树"
    title = safe(d.name)
    parts = [
        f'<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">'
        f'<meta http-equiv="Content-Security-Policy" content="{POLICY}">'
        '<meta name="viewport" content="width=device-width,initial-scale=1">'
        f"<title>{title} · PhytoFlow</title><style>{CSS}</style></head><body><header>"
        f"<small>PHYTOFLOW　/　GENOME EVOLUTION　·　{safe(__version__)}</small><h1>{title}</h1>"
    ]
    if d.demo:
        parts.append("<aside><b>模拟示例 · SIMULATION</b>　数据仅用于演示，不作为真实研究证据。</aside>")
    parts.append(
        f"<p><strong>取样说明</strong>　{safe(d.scope or '未填写，分享前请核实数据来源及覆盖范围')}</p>"
        f"<p>{len(d.taxa)} 个物种或样本　·　{len(s.samples)} 组比较　·　"
        f"{len(d.receipts) + (len(d.reference_clock.receipts) if s.ages else 0) + int(bool(d.refit and d.refit.receipt))} 份匹配运行记录</p>"
        f"<p><strong>外类群</strong>　{safe(out)}　　<strong>主树定根</strong>　{safe(root)}</p></header>"
    )
    if warnings:
        parts.append(
            "<aside><b>阅读提示</b><ul>"
            + "".join(f"<li>{safe(WARN.get(w, w))}</li>" for w in warnings)
            + "</ul></aside>"
        )
    image = b64encode(svg).decode("ascii")
    parts.append(
        f'<figure><img alt="PhytoFlow {safe(v.chart)}" src="data:image/svg+xml;base64,{image}">'
        f"<figcaption>当前视图 · {safe(v.chart)}　下表保留隐藏的对照。破折号表示缺测或不适用。</figcaption></figure>"
    )
    parts.extend(evidence(s))
    parts.append(
        section(
            "物种与取样角色",
            table(
                ["ID", "显示名", "角色"],
                (
                    [
                        t,
                        d.display(t),
                        ("外类群" if t in s.out else "内群") if s.out else "未指定",
                    ]
                    for t in d.taxa
                ),
            ),
            "定根分割、研究范围和共线参考可以分别选择。请核对物种、亚基因组与注释版本。",
        )
    )
    parts.append(
        section(
            "方法记录 · Analysis record",
            '<pre lang="en">' + safe(methods(s)) + "</pre>",
            "参数记录只覆盖与输入摘要匹配的任务。未记录的分析步骤、版本及文献仍需对照原始日志补齐。",
        )
    )
    parts.append("<footer>PHYTOFLOW　/　离线核查报告</footer></body></html>")
    return "\n".join(parts).encode()
