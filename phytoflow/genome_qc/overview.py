"""Full tables plus resolution-limited, explicitly labelled previews for a desktop."""

from __future__ import annotations

from .model import Study, ratio

MAX_PLOT_SEQS = 24
BINS = 128


def _comparison(study, seqs):
    """Bridge to the multi-assembly tool using raw counts, without rounding GC percentages."""
    d = study.data
    name = study.options.label
    study.table(
        "comparison_lengths",
        "assembly sequence length GC_bp ACGT_bp N_bp",
        ((name, s.name, s.length, s.gc, s.called, s.n) for s in seqs),
    )
    model = d.get("annotation", {})
    hits = d.get("functions", {}).get("union")
    evidence = d.get("external", {})
    genome = next((x for x in evidence.get("busco", []) if x["scope"] == "genome"), {})
    merqury = evidence.get("merqury", [])
    lai = evidence.get("lai")
    # Never guess a haplotype or use an annotation-mode BUSCO as the genome score.
    qv = merqury[0][3] if len(merqury) == 1 else None
    corrected = (
        lai[-1]
        if lai and lai[1] == 1 and lai[2] == d["assembly"]["records"]["span_bp"]
        else None
    )
    study.table(
        "comparison_qc",
        "assembly genes annotated BUSCO_C BUSCO_D QV LAI assembly_sha256 BUSCO_lineage BUSCO_n source",
        [
            (
                name,
                model.get("genes"),
                hits[1] if hits else None,
                genome.get("C"),
                genome.get("D"),
                qv,
                corrected,
                d["inputs"]["assembly"]["sha256"],
                genome.get("lineage"),
                genome.get("n"),
                study.options.source,
            )
        ],
    )
    d["comparison_bytes"] = sum(
        (study.out / (key + ".tsv")).stat().st_size
        for key in ("comparison_lengths", "comparison_qc")
    )


def finish_tables(study: Study):
    with_fasta = study.data.get("assembly", {}).get("format") == "FASTA"
    with_annotation = "annotation" in study.files
    with_repeats = "repeats" in study.files
    with_depth = "depth" in study.files
    with_centromeres = "centromeres" in study.files

    def seq_row(s):
        nt = sum(w.covered for w in s.windows)
        return [
            s.name,
            s.length,
            ratio(s.gc, s.called) if s.called else None,
            s.called,
            s.n,
            s.length - s.called - s.n if with_fasta else None,
            s.lower,
            len(s.gaps) if with_fasta else None,
            sum(b - a for a, b in s.gaps) if with_fasta else None,
            s.pieces,
            s.ends[0][1] if s.ends else None,
            s.ends[1][1] if s.ends else None,
            s.genes if with_annotation else None,
            s.transcripts if with_annotation else None,
            ratio(s.gene_bp, s.length) if with_annotation else None,
            ratio(s.cds_bp, s.length) if with_annotation else None,
            ratio(s.repeats, s.length) if with_repeats else None,
            round(sum(w.depth_sum for w in s.windows) / nt, 4) if nt else None,
            ratio(nt, s.length) if with_depth else None,
            len(s.centromeres) if with_centromeres else None,
        ]

    def windows(seqs):
        for s in seqs:
            for w in s.windows:
                size = w.end - w.start
                yield (
                    s.name,
                    w.start + 1,
                    w.end,
                    size,
                    ratio(w.gc, w.called) if w.called else None,
                    w.called,
                    w.n,
                    w.lower,
                    w.genes if with_annotation else None,
                    ratio(w.gene_bp, size) if with_annotation else None,
                    ratio(w.cds_bp, size) if with_annotation else None,
                    ratio(w.repeats, size) if with_repeats else None,
                    w.covered if with_depth else None,
                    round(w.depth_sum / w.covered, 4) if w.covered else None,
                    ratio(w.positive, w.covered),
                )

    if study.seqs:
        seqs = sorted(study.seqs.values(), key=lambda s: -s.length)
        study.table(
            "sequences",
            "sequence length_bp GC_pct ACGT_bp N_bp other_IUPAC_bp lowercase_ACGT_bp "
            "gaps gap_bp fragments left_units right_units genes transcripts gene_span_pct CDS_pct "
            "repeats_pct mean_depth_x depth_observed_pct candidate_regions",
            map(seq_row, seqs),
        )
        study.table(
            "windows",
            "sequence start_1 end_1 length_bp GC_pct ACGT_bp N_bp lowercase_ACGT_bp "
            "gene_starts gene_span_pct CDS_pct repeats_pct depth_observed_bp mean_depth_x depth_ge1x_pct",
            windows(seqs),
        )
        if with_fasta:
            study.data["assembly"]["terminal_gaps"] = sum(
                not a or b == s.length for s in seqs for a, b in s.gaps
            )
        _comparison(study, seqs)
        study.data["tracks"] = [
            _preview(s, seq_row(s), study) for s in seqs[:MAX_PLOT_SEQS]
        ]
        study.data["window_count"] = study.window_count
        if with_depth and with_fasta:
            study.data["gc_depth"] = _gc_depth(study)
    study.table("flags", "code count", study.issue_counts.most_common())
    study.table("flag_examples", "code input_line detail", study.issues)
    study.data["flags"] = dict(study.issue_counts)
    study.data["examples"] = study.issues[:12]


def _gc_depth(study):
    # Deterministic coverage of the coordinate range, never a correlation estimate.
    step = max(1, (study.window_count + 1999) // 2000)
    data = []
    i = 0
    for s in study.seqs.values():
        for w in s.windows:
            if i % step == 0 and w.covered and w.called:
                data.append(
                    [round(w.gc * 100 / w.called, 3), round(w.depth_sum / w.covered, 3)]
                )
            i += 1
    return {"step": step, "values": data}


def _preview(s, row, study):
    # Combine adjacent windows using the original denominators. Do not average percentages.
    stride = (len(s.windows) + BINS - 1) // BINS
    bands = []
    for idx in range(0, len(s.windows), stride):
        ws = s.windows[idx : idx + stride]
        length = ws[-1].end - ws[0].start
        observed = sum(w.covered for w in ws)
        bands.append(
            [
                ws[0].start,
                ws[-1].end,
                ratio(sum(w.gc or 0 for w in ws), sum(w.called or 0 for w in ws)),
                ratio(sum(w.gene_bp for w in ws), length)
                if "annotation" in study.files
                else None,
                ratio(sum(w.cds_bp for w in ws), length)
                if "annotation" in study.files
                else None,
                ratio(sum(w.repeats for w in ws), length)
                if "repeats" in study.files
                else None,
                round(sum(w.depth_sum for w in ws) / observed, 3) if observed else None,
            ]
        )
    return {
        "sequence": s.name,
        "length": s.length,
        "row": row,
        "stride": stride,
        "bands": bands,
        "ends": s.ends,
        "gap_bins": sorted({int(a * 800 / s.length) for a, b in s.gaps}),
        "centromeres": s.centromeres[:50],
    }
