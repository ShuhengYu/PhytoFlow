"""A passive bilingual, printable assessment with embedded vector graphics."""

from __future__ import annotations

import re
from html import escape

FLAGS = {
    "missing_sequence_role": "组装序列未在 NCBI 序列表中找到 / Sequence absent from the supplied report",
    "agp_gap_not_covered": "AGP 缺口未被达到阈值的 N 串完全覆盖 / AGP gap not fully covered by thresholded N runs",
    "ncbi_difference": "与所附 NCBI 统计值不同，核对范围和计数规则 / Review NCBI scope or counting rules",
    "inconsistent_gtf_model": "推定的 GTF 模型存在序列或链冲突 / Inferred GTF sequence or strand conflict",
    "inconsistent_gtf_gene": "同一 GTF 转录本对应不同的基因 / Conflicting GTF parent genes",
    "out_of_range": "坐标超过线性序列范围，核对环状基因组和参考版本 / Outside linear reference bounds",
    "unknown_sequence": "参考序列名未匹配 / Sequence ID absent from assembly",
    "region_exceeds_sequence": "声明的注释区域长于参考 / Region directive exceeds sequence",
    "duplicate_model_id": "基因或转录本 ID 重复，保留首条 / Repeated model ID, first record retained",
    "gene_transcript_id_collision": "基因和转录本 ID 冲突 / ID reused for gene and transcript",
    "no_gene_parent": "转录本未声明基因 / No gene parent on transcript",
    "unresolved_parent": "外显子或 CDS 上级未匹配，按上级 ID 计 / Unresolved parent IDs",
    "missing_parent": "外显子或 CDS 缺少 Parent / Missing Parent",
    "missing_model_id": "模型缺少 ID / Missing model ID",
    "missing_gtf_id": "GTF 标识符缺失 / GTF ID missing",
    "parent_strand": "子项与上级链方向矛盾 / Strand mismatch",
    "parent_sequence": "子项与上级不在同一序列 / Sequence mismatch",
    "outside_parent": "超出上级区间 / Outside parent coordinates",
    "unknown_gene_parent": "基因上级未匹配 / Unknown gene parent",
    "direct_gene_children": "直接挂在基因下的外显子或 CDS，不虚构转录本 / Direct gene children",
    "trans_splicing_excluded": "反式剪接记录单列，未作线性转录本统计 / Trans-spliced rows omitted from linear models",
    "trans_splicing_children": "反式剪接的子项另计 / Nonlinear child models",
    "unknown_function_id": "功能表 ID 未匹配 / Unmatched function rows",
    "ambiguous_function_id": "功能表 ID 匹配不唯一 / Non-unique function rows",
    "cds_partial_or_remainder": "扣除起始相位后长度非三倍数，可能是部分模型 / Partial or remainder CDS",
    "cds_phase_inconsistent": "按链方向累计后相位与 GFF 规则不符，需核对来源 / Recheck CDS phase conventions",
    "cds_phase_missing": "CDS 相位缺失 / Missing CDS phase",
    "overlapping_exons": "同转录本外显子重叠 / Overlapping exons",
    "overlapping_cds": "同转录本 CDS 重叠 / Overlapping CDS segments",
    "cds_outside_exons": "CDS 未完全落入外显子 / CDS outside exons",
    "no_exons": "未提供外显子 / No exon rows",
    "busco_internal_stops": "完整匹配中含内部终止密码子，详见 busco_stops.tsv / Complete hits with internal stops",
    "incomparable_busco": "BUSCO 谱系、版本、分母或标记不匹配，跳过比较 / BUSCO panels not directly comparable",
    "lai_length_mismatch": "LAI 总长与输入不符 / LAI span differs from assembly",
    "sparse_depth": "深度表未覆盖全部碱基 / Sparse depth intervals",
    "no_unambiguous_bases": "没有明确 ACGT / No called bases",
    "NG50_unreached": "累计长度未达到目标的 50% / Target half length not reached",
    "no_fragments": "切分后没有非空片段 / No nonempty fragments",
}

STYLE = """
*{box-sizing:border-box}html{background:#eef4f1;color:#193932;font-family:Arial,"Microsoft YaHei",sans-serif}
body{margin:26px auto;max-width:1100px;padding:0 14px;font-size:15px;line-height:1.63}
header,section{padding:24px 32px;margin:18px 0;background:#fff;border-radius:16px;border:1px solid #d8e6e0}
header{background:#103b33;color:white}header p{color:#d9f1e9;margin-bottom:0}header h1{margin:12px 0;font-size:28px}
h2{font-size:20px;margin:0 0 12px}h3{font-size:16px;margin-top:18px}p{color:#3d5f58;margin:10px 0}
strong{color:#087159}small{font-size:12px}table{border-collapse:collapse;width:100%;font-size:13px}
th,td{text-align:right;padding:8px 9px;border-bottom:1px solid #dae8e2;font-variant-numeric:tabular-nums}
td:first-child,th:first-child{text-align:left}th{color:#1d5448;background:#ebf5ef}
header,td,th,p,code{overflow-wrap:anywhere}svg{width:100%;height:auto;margin-top:14px}code{font-size:12px}
.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(138px,1fr));gap:9px;margin-bottom:16px}
.cards>div{background:#f0f7f3;padding:12px 14px;border-radius:10px;font-size:13px}.cards strong{font-size:20px;display:block}
@page{size:A4;margin:13mm} @media print{body{margin:auto;font-size:10pt}body,html,header{background:white}
header,header p{color:#193932}header,section{padding:8pt;border:none}th,td{font-size:8pt;padding:3pt}
h2,h3{break-after:avoid}svg,table,.cards,tr{break-inside:avoid}svg{max-height:226mm}*{print-color-adjust:exact}}
"""


def fmt(n):
    if n is None:
        return "—"
    if isinstance(n, float):
        return f"{n:,.6g}"
    if isinstance(n, int):
        return f"{n:,}"
    return escape(str(n))


def tab(headers, rows):
    return (
        "<table><thead><tr>"
        + "".join(f"<th>{escape(col)}</th>" for col in headers)
        + "</tr></thead><tbody>"
        + "".join(
            "<tr>" + "".join(f"<td>{fmt(x)}</td>" for x in row) + "</tr>"
            for row in rows
        )
        + "</tbody></table>"
    )


def cards(items):
    return (
        '<div class="cards">'
        + "".join(
            f"<div>{escape(name)}<strong>{fmt(value)}</strong></div>"
            for name, value in items
        )
        + "</div>"
    )


def html(data, svgs):
    opts = data["options"]
    source = opts["source"] or "用户输入，未填写来源 / Source not specified"
    brief = (
        re.sub(r"https://\S+", "", source).strip()
        or "见文末数据来源 / See provenance below"
    )
    links = "".join(
        f"<p><code>{escape(s)}</code></p>"
        for s in source.split()
        if s.startswith("https://")
    )
    body = [
        (
            f'<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
            f"<title>{escape(opts['label'])} · PhytoFlow</title><style>{STYLE}</style><body>"
            f"<header>PHYTOFLOW {escape(data['version'])}　 /　 GENOME QUALITY"
            f"<h1>{escape(opts['label'])}</h1><p>组装与注释评估　·　Genome & annotation assessment</p>"
            f"<p>{escape(brief)}</p></header>"
        )
    ]

    def section(heading, *pieces):
        body.extend(["<section><h2>", heading, "</h2>", *pieces, "</section>"])

    if "assembly" in data:
        a = data["assembly"]
        series = [(k, a[k]) for k in ("records", "fragments") if k in a]
        main = a["records"]
        note = (
            f"连续 ≥{opts['gap_min']} 个 N 作为缺口，端部缺口保留记录。只计非空片段，切分结果取决于该阈值。"
            f" GC 分母仅为 ACGT。短序列两端各查看至多半条序列。"
            if a["format"] == "FASTA"
            else "FAI 仅提供序列长度，碱基组成、缺口和末端重复不适用。"
        )
        section(
            "组装连续性　/　Continuity",
            cards(
                [
                    ("序列数 · Records", main["count"]),
                    ("总长 · bp", main["span_bp"]),
                    ("GC · %", a.get("GC_pct")),
                    ("缺口 · Gaps", a.get("gap_count")),
                    ("缺口长度 · bp", a.get("gap_bp")),
                ]
            ),
            tab(
                [
                    "Basis",
                    "Count",
                    "Span (bp)",
                    "N50",
                    "L50",
                    "N90",
                    "L90",
                    "auN",
                    "NG50",
                ],
                (
                    [k]
                    + [
                        stats[f]
                        for f in (
                            "count",
                            "span_bp",
                            "N50",
                            "L50",
                            "N90",
                            "L90",
                            "auN_bp",
                            "NG50",
                        )
                    ]
                    for k, stats in series
                ),
            ),
            f"<p>{note}　目标长度 / Target (bp)　{fmt(opts['expected_bp'])}</p>"
            "<p>auN = Σ(length²) / Σ(length). NGx uses the supplied target. Unavailable values are shown as —.</p>",
            svgs["continuity"],
        )
        if "pieces_excluding_n" in a:
            alt = a["pieces_excluding_n"]
            section(
                "短 N 对片段长度的影响　/　Short N runs within fragments",
                "<p>主统计保留短于切分门槛的 N。下列对照不改变切分位置，逐片段扣除这些 N 后重新排序，去掉零长项。"
                "Alternative only. Subtract shorter N runs from each piece, discard zero lengths, then rerank. Coordinates are unchanged.</p>",
                cards(
                    [
                        ("扣除短 N · bp", a["fragments"]["span_bp"] - alt["span_bp"]),
                        ("非零片段", alt["count"]),
                        ("扣除后总长 · bp", alt["span_bp"]),
                        ("扣除后 N50 · bp", alt["N50"]),
                        ("扣除后 L50", alt["L50"]),
                    ]
                ),
            )
        if "split_sensitivity" in data["tables"]:
            section(
                "片段数为什么不同　/　Splitting rules",
                "<p>主结果只按 N 切分并去除空段。下表另算将全部非 ACGT 字符视为缺口时的结果。"
                "含空段数为序列条数加缺口数。端部空段长度为零。所有比较都保留同一组输入序列。</p>"
                "<p>Compare N alone with all ambiguous bases at each threshold. Nonempty counts exclude empty ends. Matching counts alone cannot establish a source's method.</p>",
                tab(
                    [
                        "Split on",
                        "Min bp",
                        "Runs",
                        "Gap bp",
                        "Empty left",
                        "Empty right",
                        "With empty",
                        "Nonempty",
                        "Retained bp",
                    ],
                    data["tables"]["split_sensitivity"]["preview"],
                ),
            )
        terminal = ""
        if a["format"] == "FASTA":
            terminal = (
                f"<p>末端检索使用 {escape(opts['motif'])} 及其反向互补序列，在两端各 ≤{opts['end_bp']:,} bp 内寻找至少 "
                f"{opts['min_units']} 个连续完整单元。两端均命中 {a['both_ends']:,} 条，含端部缺口 {a['terminal_gaps']:,} 处。"
                "末端信号不能证明染色体完整。Terminal motif hits alone cannot establish T2T status.</p>"
            )
        section(
            "序列与窗口　/　Sequence tracks",
            f"<p>{data['window_count']:,} 个窗口。表中坐标从 1 开始，包含两端。"
            "图按长度展示前 24 条序列，缺口标记按位置合并。候选着丝粒由用户提供，每条图示前 50 段。</p>",
            terminal,
            svgs["sequences"],
            svgs.get("genome", ""),
        )
    if "sequence_roles" in data:
        roles = data["sequence_roles"]
        section(
            "参考序列归属　/　Sequence roles",
            f"<p>按序列名或登录号及长度核对，匹配 {roles['matched']:,} 条。来源表另有 {roles['unused_rows']:,} 条未使用。"
            "各组的总长占比以全部输入序列为分母。N50 is calculated within each group.</p>",
            tab(
                ["Group", "Sequences", "Span (bp)", "Input %", "N50", "L50"],
                roles["groups"],
            ),
        )
    if "agp" in data:
        agp = data["agp"]
        section(
            "组件与缺口　/　AGP components",
            cards(
                [
                    ("对象 · Objects", agp["objects"]),
                    ("组件 · Unique", agp["components"]),
                    ("放置次数 · Parts", agp["placements"]),
                    ("声明缺口 · Gaps", agp["gap_count"]),
                    ("组件内 N 串 · bp", agp["within_component_N_run_bp"]),
                ]
            ),
            "<p>AGP 中的缺口来自明确声明。一个组件内部仍可含有连续 N。组件数、序列数与按 N 切分的非空片段数分别统计。"
            "AGP components may contain N runs. Declared gaps and sequence-derived runs are recorded separately.</p>",
        )
    if "assembly_comparison" in data:
        check = data["assembly_comparison"]
        section(
            "与参考统计核对　/　NCBI reference check",
            f"<p>可比 {check['checked']:,} 项，其中 {check['matched']:,} 项一致。下表仅列需要复核的差异。"
            "全表见 assembly_comparison.tsv。对比 contig 时仅用阈值为 10 个 N 的非空片段。"
            "Compare like-for-like references. Terminal gaps can affect counts.</p>",
            tab(["Metric", "NCBI", "PhytoFlow", "Status"], check["review"])
            if check["review"]
            else "",
        )
    if "annotation" in data:
        a = data["annotation"]
        section(
            "结构注释　/　Gene models",
            cards(
                [
                    ("基因 · Genes", a["genes"]),
                    ("转录本 · Transcripts", a["transcripts"]),
                    ("多转录本基因", a["multi_isoform_genes"]),
                    ("外显子行 · Exons", a["exon_rows"]),
                    ("CDS 行 · CDS", a["cds_rows"]),
                    ("未纳入行 · Excluded", a["excluded_rows"]),
                ]
            ),
            f"<p>基因区间并集 {fmt(a['gene_union_bp'])} bp，CDS 并集 {fmt(a['CDS_union_bp'])} bp。"
            f"按转录方向核对 {fmt(a['phase_checks'])} 处 CDS 相位。GTF 推定基因 / 转录本 "
            f"{a['inferred']['genes']:,} / {a['inferred']['transcripts']:,}。"
            "代表转录本优先选择 CDS 并集最长者，再按外显子并集长度和 ID 排序。</p>"
            "<p>Intervals are merged within each sequence. Intron statistics use internal gaps between consecutive exons of the same transcript. "
            "Multiple isoforms contribute separate exon observations. Nonlinear exceptions are listed in the audit.</p>",
            svgs.get("lengths", ""),
        )
        if "phase_summary" in data["tables"]:
            section(
                "CDS 相位复核　/　CDS phase",
                f"<p>{fmt(a['phase_affected_transcripts'])} 个转录本含待复核的下游 CDS 片段。按转录方向从首个 CDS 的相位起算，分正负链列出预期值与实际记录。"
                "需回查来源约定和例外标记。每个转录本可贡献多次核对。</p>"
                "<p>Downstream parts are counted by expected and reported phase. Multiple parts can belong to one transcript.</p>",
                tab(
                    [
                        "Strand",
                        "Expected",
                        "Observed 0",
                        "Observed 1",
                        "Observed 2",
                        "Checked",
                        "Review",
                    ],
                    data["tables"]["phase_summary"]["preview"],
                ),
            )
        if "phase_sources" in data["tables"]:
            source_table = data["tables"]["phase_sources"]
            section(
                "按来源复核相位记录　/　Phase patterns by source",
                "<p>按 CDS 的第 2 列分组。点号表示来源未注明，空项表示同一转录本有多种来源。只比较首段相位为 0、方向明确、相位齐全且区间可用的多段模型。"
                "以此前累计 CDS 长度 L 分别计算到下一个密码子的距离 (−L) mod 3 和余数 L mod 3。"
                "每个转录本的所有后续段均须符合对应算法。全零时无法分辨，其他未纳入比较的模型见 Excluded。</p>"
                "<p>Phase only follows (−L) mod 3. Remainder only follows L mod 3. All zero fits both. "
                "The Neither column counts models for which both rules fail. The grouping does not change any input, flag or boundary check.</p>"
                "<p>请核对原始注释说明和配套 CDS 文件。此处不更改相位，也不将相位疑点直接判为基因错误。"
                "完整分组见 phase_sources.tsv，逐转录本见 transcripts.tsv。</p>",
                tab(
                    [
                        "Group",
                        "CDS source",
                        "Models",
                        "Compared",
                        "Phase only",
                        "Remainder only",
                        "All zero",
                        "Neither",
                        "Excluded",
                    ],
                    source_table["preview"],
                ),
                "<p>仅显示模型数最多的 12 组。Top 12 groups shown.</p>"
                if source_table["rows"] > 12
                else "",
            )
    if "boundaries" in data:
        section(
            "剪接与 CDS 边界　/　Splice and CDS boundaries",
            "<p>同一序列、区间和链的内含子只计一次。起止三联体使用通过长度和相位检查的 CDS 转录本。"
            "少见信号需结合转录证据核对。终止密码子可能单独标注，不能据此直接判定蛋白不完整。</p>",
            svgs["boundaries"],
        )
    if "functions" in data:
        f = data["functions"]
        section(
            "功能命中　/　Functional assignments",
            f"<p>匹配 {f['matched_rows']:,} / {f['input_rows']:,} 行。每个来源及总并集分别按唯一 ID 去重。"
            "转录本命中可上溯基因，基因命中不外推所有异构体。覆盖率取决于输入库、ID 和注释范围。</p>",
            f"<p>仅含 GO 根术语的单元格 {f['go_root_cells']:,} 个，不计具体命中。配对后仅有根术语的基因 {f['go_root_only_genes']:,} 个。"
            "Root terms alone are not counted as specific assignments. See GO_REF:0000015.</p>"
            if f["go_root_cells"]
            else "",
            svgs["functions"],
            "<p>各交集互斥，按来源表顺序编码。S 后每位的 1 表示有命中，全部为 0 表示没有命中。"
            "在 gene_hits.tsv 中按 exact_id 追溯成员。覆盖率按注释类型分别计算，以下显示数量最多的 12 类。</p>",
            svgs.get("intersections", ""),
            tab(
                ["Type", "Genes with ≥1 hit", "Accepted genes", "Coverage %"],
                data["tables"]["functional_types"]["preview"],
            ),
        )
    if "repeats" in data:
        section(
            "重复区间　/　Repeat intervals",
            "<p>同一类别内及总量均按重叠并集计数，类别之间可能交叠。Total coverage uses the union across all classes.</p>",
            svgs["repeats"],
            "<p>同一组内的分母包括所有已列序列。没有提供区间的组不报告比例。"
            "An empty track does not demonstrate biological absence.</p>"
            + tab(
                [
                    "Group",
                    "Records",
                    "Records with intervals",
                    "Span (bp)",
                    "Union (bp)",
                    "Group %",
                ],
                data["tables"]["repeat_groups"]["preview"],
            )
            if "repeat_groups" in data["tables"]
            else "",
        )
    if "depth" in data:
        d = data["depth"]
        section(
            "深度　/　Read depth",
            cards(
                [("观测范围 %", d["observed_pct"]), ("平均深度 ×", d["mean_x"])]
                + [(f"≥{k}× (%)", d[f"ge{k}x_pct"]) for k in (1, 4, 10, 20)]
            ),
            "<p>仅以深度文件实际列出的碱基为分母。Percentages refer to measured intervals only.</p>",
            svgs.get("gc_depth", ""),
        )
    if "external" in data:
        blocks = [
            "<p>用户提供的外部程序结果。PhytoFlow 本次仅解析汇总。Imported outputs, not reruns of external tools.</p>"
        ]
        if "busco" in data["external"]:
            blocks.append(svgs.get("busco", ""))
            blocks.append(
                "<p>按标记组统计。S 为完整单拷贝，D 为完整重复，F 为片段化，M 为未检出。C = S + D。"
                "命中行数与标记数分开计算。Hits and markers are counted separately.</p>"
            )
        if "busco_stops" in data["external"]:
            blocks.append(
                "<h3>完整匹配中的内部终止密码子　/　Internal stops in complete hits</h3>"
                "<p>按导入摘要记录。预测序列中的内部终止密码子需要复核，未从 C 中扣除。"
                "The denominator is complete matches. Missing fields were not reported.</p>"
            )
            blocks.append(
                tab(
                    data["tables"]["busco_stops"]["columns"],
                    data["external"]["busco_stops"],
                )
            )
        if "busco_comparison" in data["external"]:
            match = data["external"]["busco_comparison"]
            blocks.append(
                f"<p>标记状态不同　{match['changed']} / {match['total']}。"
                f"仅组装侧完整　{match['complete_genome_only']}，仅蛋白侧完整　{match['complete_genes_only']}。"
                "请在 busco_changes.tsv 逐项复查。两种模式的差异不能单独证明基因缺失。"
                "Review differences between detection modes before inferring gene loss.</p>"
            )
        for key in (
            "busco",
            "busco_counts",
            "busco_changes",
            "quast",
            "merqury",
            "lai",
        ):
            if key in data["tables"]:
                t = data["tables"][key]
                blocks.extend(
                    [
                        f"<h3>{key.upper()}　·　{t['rows']:,} rows</h3>",
                        tab(t["columns"], t["preview"]),
                    ]
                )
        if "gene_minus_genome_pp" in data["external"]:
            blocks.append(
                f"<p>同谱系下完整比例差值（注释减组装，百分点）　{fmt(data['external']['gene_minus_genome_pp'])}</p>"
            )
        blocks.append(
            "<p>预览每表前 12 行。Complete output in the accompanying TSV files.</p>"
        )
        section("外部证据　/　External evidence", *blocks)
    flags = data["flags"]
    section(
        "复核项目　/　Review flags",
        "<p>下列计数按不同检查项分别汇总，不能相加推算错误率。"
        "Counts refer to individual checks and can overlap.</p>",
        tab(["Check", "Count"], ([FLAGS.get(k, k), v] for k, v in flags.items()))
        if flags
        else "<p>本次已运行的检查未返回提示。No flags from these checks.</p>",
    )
    section(
        "输入与复现　/　Inputs and provenance",
        links,
        "<p>输入指纹按原文件字节计算。原始序列和注释不打入结果包。参数见 options.json，表格字段和方法见 README.txt。</p>",
        tab(
            ["Role", "File", "Bytes", "SHA-256"],
            (
                [k, v["name"], v["bytes"], v["sha256"]]
                for k, v in data["inputs"].items()
            ),
        ),
        "<p>Report snapshots support review. Recalculation requires the original files and recorded options.</p>",
    )
    return "".join(body) + "</body></html>"
