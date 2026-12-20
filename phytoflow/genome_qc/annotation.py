"""GFF3/GTF structural audit. Parent order is irrelevant; coordinates are 0-based internally."""

from __future__ import annotations

import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from urllib.parse import unquote

from .boundaries import inspect_bases
from .model import MAX_FEATURES, Study, aggregate, identifier, merge, ratio, require

GTF_ATTR = re.compile(r'(?:^|;)\s*([\w.-]+)\s+(?:"([^"]*)"|([^;\s]+))')
GFF_ATTR = re.compile(
    r"(?:^|;)\s*(ID|Parent|Name|gene_id|protein_id|transcript_id|locus_tag|Dbxref|gene_biotype|gene_type)=([^;]*)"
)
STRAND = {"+": "+", "-": "-", ".": ".", "?": "?"}
MISSING = {".", "?"}


@dataclass(slots=True)
class Feature:
    seq: str
    start: int
    end: int
    strand: str
    number: int
    category: str
    parents: tuple[str, ...]
    explicit: bool = True


def _attrs(data, gtf):
    if gtf:
        return {k: quoted or plain or "" for k, quoted, plain in GTF_ATTR.findall(data)}
    return {
        k: unquote(v) if k != "Parent" and "%" in v else v
        for k, v in GFF_ATTR.findall(data)
    }


def _aliases(attrs, gene):
    fields = (
        ("Name", "locus_tag", "gene_id")
        if gene
        else ("Name", "transcript_id", "protein_id")
    )
    refs = ("GeneID", "TAIR", "Araport") if gene else ("Genbank", "GenBank")
    result = {attrs[k] for k in fields if attrs.get(k)}
    for entry in attrs.get("Dbxref", "").split(","):
        key, sep, val = entry.partition(":")
        if sep and key in refs:
            result.add(val)
    return {v for v in result if len(v) <= 300 and not re.search(r"[\x00-\x1f\x7f]", v)}


def _add(study, records, key, item):
    old = records.get(key)
    if old is None or (not old.explicit and item.explicit):
        records[key] = item
    elif item.explicit:
        study.issue("duplicate_model_id", item.number, key)
    elif not old.explicit:
        if old.seq != item.seq or (
            old.strand != item.strand and not {old.strand, item.strand} & MISSING
        ):
            study.issue("inconsistent_gtf_model", item.number, key)
            return
        if old.parents and item.parents != old.parents:
            study.issue("inconsistent_gtf_gene", item.number, key)
        old.start = min(old.start, item.start)
        old.end = max(old.end, item.end)


def _fits(study, parent, seq, start, end, strand, line, key):
    if parent.seq != seq:
        study.issue("parent_sequence", line, key)
        return False
    if strand != parent.strand and not {strand, parent.strand} & MISSING:
        study.issue("parent_strand", line, key)
        return False
    if parent.start > start or parent.end < end:
        study.issue("outside_parent", line, key)
        return False
    return True


def _is_tx(kind):
    return kind.endswith(("rna", "_transcript")) or kind in {
        "transcript",
        "primary_transcript",
        "pseudogenic_transcript",
        "rna",
        "mrna",
        "lnc_rna",
    }


# Comparing these two encodings is meaningful only for a zero initial phase.
# Counts are by transcript. The original phase flags and boundary tests remain
# unchanged, even if every nonzero downstream value follows the remainder.
PHASE_CLASSES = ("phase_only", "remainder_only", "all_zero", "neither")


def _phase_pattern(
    cds, strand, rejected, overlaps, outside, conflicts, remainder_conflicts
):
    if rejected:
        return "rejected_part"
    if len(cds) < 2:
        return "single"
    if strand in MISSING:
        return "unknown_strand"
    if overlaps:
        return "overlap"
    if outside:
        return "outside_exons"
    if any(phase is None for _, _, phase, _ in cds):
        return "missing_phase"
    if cds[0][2] != 0:
        return "nonzero_first"
    if not conflicts:
        return "phase_only" if remainder_conflicts else "all_zero"
    return "neither" if remainder_conflicts else "remainder_only"


def _phase_groups(counts, source_ids):
    # A blank source denotes parts with different column-2 labels. A literal
    # dot stays a dot (source unspecified). Show most represented labels first.
    for source, group in sorted(
        counts.items(), key=lambda pair: (-sum(pair[1].values()), pair[0] or "")
    ):
        values = [group[k] for k in PHASE_CLASSES]
        n, checked = sum(group.values()), sum(values)
        yield (source_ids[source], source, n, checked, *values, n - checked)


class Models:
    def __init__(self, study):
        self.study = study
        self.genes, self.tx = {}, {}
        self.children = defaultdict(list)
        self.features = Counter()
        self.rnas = defaultdict(list)
        self.seen = Counter()
        self.skipped = Counter()
        self.gtf = None
        self.alias = defaultdict(set)
        self.in_assembly = "assembly" in study.files
        self.inferred = Counter()
        self.linked = defaultdict(list)
        self.by_gene = defaultdict(list)
        self.by_seq = defaultdict(Counter)
        self.measures = defaultdict(list)
        self.cds = defaultdict(list)
        self.disjoint = defaultdict(list)
        self.nonlinear = set()
        self.phase_tests = 0
        self.phase_counts = Counter()
        self.phase_affected = 0
        self.phase_groups = defaultdict(Counter)
        self.phase_source_ids = {}
        self.phase_patterns = Counter()
        self.biotypes = {}

    def parse(self):
        total, links = 0, 0
        seq_ids = {}
        source_ids = {}
        for i, line in self.study.lines("annotation"):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                if line.startswith("##sequence-region") and self.in_assembly:
                    fields = line.split()
                    if (
                        len(fields) == 4
                        and fields[1] in self.study.seqs
                        and fields[3].isdigit()
                        and int(fields[3]) > self.study.seqs[fields[1]].length
                    ):
                        self.study.issue("region_exceeds_sequence", i, fields[1])
                continue
            fields = line.split("\t")
            require(len(fields) == 9, f"GFF3/GTF · {i} · Expected 9 fields / 需要九列")
            name, source, feature, left, right, _, orientation, phase, text = fields
            # Explicit trans-splicing can place organelle exons on different strands.
            # Keep the separate gene segments, never a fictitious linear intron.
            discontinuous = "trans-splicing" in text and "exception=" in text
            if discontinuous and feature.lower() not in ("gene", "pseudogene"):
                total += 1
                require(total <= MAX_FEATURES, "Too many annotation rows / 注释行过多")
                seq = identifier(unquote(name))
                self.seen[seq] += 1
                self.skipped[seq] += 1
                self.study.issue(
                    "trans_splicing_excluded", i, f"{seq} {feature} {left}..{right}"
                )
                if _is_tx(feature.lower()):
                    self.nonlinear.add(_attrs(text, False).get("ID"))
                continue
            require(
                left.isdigit()
                and right.isdigit()
                and max(len(left), len(right)) <= 13
                and 1 <= int(left) <= int(right)
                and orientation in STRAND,
                f"GFF3/GTF · {i} · Invalid coordinates or strand / 坐标或链方向无效",
            )
            require(
                len(seq_ids) <= 300000 and len(self.features) < 10000,
                "Too many sequence or feature names / 序列或类型过多",
            )
            if name not in seq_ids:
                seq_ids[name] = identifier(unquote(name))
            seq = seq_ids[name]
            strand = STRAND[orientation]
            start, end = int(left) - 1, int(right)
            self.seen[seq] += 1
            total += 1
            require(
                total <= MAX_FEATURES,
                "Over five million GFF rows / 超过五百万条注释，请按染色体拆分",
            )
            if self.in_assembly and (
                seq not in self.study.seqs or end > self.study.seqs[seq].length
            ):
                self.skipped[seq] += 1
                self.study.issue(
                    "unknown_sequence"
                    if seq not in self.study.seqs
                    else "out_of_range",
                    i,
                    f"{seq} {left}..{right}",
                )
                continue
            if feature not in self.features:
                identifier(feature)
            self.features[feature] += 1
            ft = feature.lower()
            gene = ft in ("gene", "pseudogene") or ft.endswith("_gene")
            tx = _is_tx(ft)
            child = ft in ("cds", "exon")
            if not (gene or tx or child):
                continue
            if self.gtf is None:
                self.gtf = bool(GTF_ATTR.search(text)) and not GFF_ATTR.search(text)
            attrs = _attrs(text, self.gtf)
            if self.gtf:
                gid, tid = attrs.get("gene_id"), attrs.get("transcript_id")
                if not gid or (not gene and not tid):
                    self.study.issue("missing_gtf_id", i, seq)
                    continue
                identifier(gid)
                _add(
                    self.study,
                    self.genes,
                    gid,
                    Feature(seq, start, end, strand, i, "gene", (), gene),
                )
                if not gene:
                    identifier(tid)
                    _add(
                        self.study,
                        self.tx,
                        tid,
                        Feature(
                            seq,
                            start,
                            end,
                            strand,
                            i,
                            feature if tx else "transcript",
                            (gid,),
                            tx,
                        ),
                    )
                parents = (tid,) if child else (gid,) if tx else ()
                key = gid if gene else tid
            else:
                parents = tuple(
                    dict.fromkeys(
                        identifier(unquote(p))
                        for p in attrs.get("Parent", "").split(",")
                        if p
                    )
                )
                require(len(parents) <= 1000, f"Too many parents / 亲本过多 · {i}")
                key = attrs.get("ID")
                if not child:
                    if not key:
                        self.study.issue("missing_model_id", i, feature)
                        continue
                    identifier(key)
                    if discontinuous and gene:
                        previous = self.genes.get(key)
                        require(
                            previous is None or previous.seq == seq,
                            f"Multi-locus gene spans different sequences / 基因跨越不同序列 {key}",
                        )
                        self.disjoint[key].append((start, end))
                        if previous is None:
                            self.genes[key] = Feature(
                                seq, start, end, "?", i, feature, parents
                            )
                        else:
                            previous.start = min(previous.start, start)
                            previous.end = max(previous.end, end)
                    else:
                        _add(
                            self.study,
                            self.genes if gene else self.tx,
                            key,
                            Feature(seq, start, end, strand, i, feature, parents),
                        )
            if tx and ft not in (
                "mrna",
                "transcript",
                "primary_transcript",
                "pseudogenic_transcript",
            ):
                self.rnas[feature].append(end - start)
            if self.gtf and (attrs.get("gene_biotype") or attrs.get("gene_type")):
                self.biotypes.setdefault(
                    gid, identifier(attrs.get("gene_biotype") or attrs["gene_type"])
                )
            if gene:
                biotype = attrs.get("gene_biotype") or attrs.get("gene_type") or feature
                self.biotypes.setdefault(key, identifier(biotype))
            if child:
                if not parents:
                    self.study.issue("missing_parent", i, feature)
                part_phase = None
                if ft == "cds":
                    if phase in ("0", "1", "2"):
                        part_phase = int(phase)
                    else:
                        self.study.issue("cds_phase_missing", i, seq)
                links += len(parents)
                require(
                    links <= 8_000_000, "Too many feature-parent links / 亲子关联过多"
                )
                label = None
                if ft == "cds":
                    source = source or "."
                    require(
                        len(source) <= 1024
                        and not re.search(r"[\x00-\x1f\x7f]", source),
                        f"GFF3/GTF · {i} · Invalid CDS source label / CDS 来源列过长或含控制字符",
                    )
                    label = source_ids.setdefault(source, source)
                item = (seq, start, end, strand, i, ft == "cds", part_phase, label)
                for p in parents:
                    self.children[p].append(item)
                    if "functions" in self.study.files and attrs.get("protein_id"):
                        self.alias[p].add(identifier(attrs["protein_id"]))
            elif "functions" in self.study.files:
                self.alias[key].update(_aliases(attrs, gene))
        require(total, "Empty annotation / 注释文件为空")
        require(
            not self.in_assembly or sum(self.skipped.values()) < total,
            "No in-bounds coordinates matched the assembly / 注释与组装没有有效坐标匹配，请核对 ID 和版本",
        )
        require(
            self.genes or self.tx,
            "No gene or transcript models / 未识别到有效的基因或转录本模型",
        )
        self.study.table("features", "feature rows", sorted(self.features.items()))
        if self.disjoint:
            self.study.table(
                "discontinuous_genes",
                "gene sequence start_1 end_1",
                (
                    (gid, self.genes[gid].seq, a + 1, b)
                    for gid, spans in self.disjoint.items()
                    for a, b in spans
                ),
            )
        self.study.table(
            "ncrna",
            "type count mean_span_bp total_span_bp",
            (
                (ft, len(v), round(sum(v) / len(v), 3), sum(v))
                for ft, v in sorted(self.rnas.items())
            ),
        )
        for key in sorted(self.genes.keys() & self.tx.keys()):
            self.study.issue("gene_transcript_id_collision", self.tx[key].number, key)
        self.inferred["genes"] = sum(not rec.explicit for rec in self.genes.values())
        self.inferred["transcripts"] = sum(not rec.explicit for rec in self.tx.values())

    def link(self):
        for key, rec in self.tx.items():
            self.by_seq[rec.seq]["tx"] += 1
            if not rec.parents:
                self.study.issue("no_gene_parent", rec.number, key)
            candidates = set()
            for parent in rec.parents:
                if (
                    parent in self.tx
                    and parent not in self.genes
                    and self.tx[parent].category == "primary_transcript"
                ):
                    primary = self.tx[parent]
                    if _fits(
                        self.study,
                        primary,
                        rec.seq,
                        rec.start,
                        rec.end,
                        rec.strand,
                        rec.number,
                        parent,
                    ):
                        candidates.update(primary.parents)
                else:
                    candidates.add(parent)
            for gid in sorted(candidates):
                if gid not in self.genes:
                    self.study.issue("unknown_gene_parent", rec.number, gid)
                elif _fits(
                    self.study,
                    self.genes[gid],
                    rec.seq,
                    rec.start,
                    rec.end,
                    rec.strand,
                    rec.number,
                    gid,
                ):
                    self.linked[key].append(gid)
                    self.by_gene[gid].append(key)
        for key, parts in self.children.items():
            if key in self.nonlinear:
                self.study.issue("trans_splicing_children", parts[0][4], key)
                continue
            if key in self.tx:
                continue
            if key in self.genes:
                self.study.issue("direct_gene_children", parts[0][4], key)
                rec = self.genes[key]
                for seq, start, end, strand, i, coding, _, _ in parts:
                    if coding and _fits(
                        self.study, rec, seq, start, end, strand, i, key
                    ):
                        self.cds[seq].append((start, end))
            else:
                self.study.issue("unresolved_parent", parts[0][4], key)

    def transcripts(self, audit):
        self.representatives = {}
        for key, rec in self.tx.items():
            parts = self.children.pop(key, ())
            exons, cds = [], []
            sources = set()
            rejected = False
            for seq, start, end, strand, i, coding, phase, source in parts:
                if not _fits(self.study, rec, seq, start, end, strand, i, key):
                    rejected |= coding
                    continue
                if coding:
                    sources.add(source)
                    cds.append((start, end, phase, i))
                else:
                    exons.append((start, end))
            exons.sort()
            cds.sort(key=lambda x: (x[0], x[1]), reverse=rec.strand == "-")
            lengths = [b - a for a, b in exons]
            if any(a[0] < b[1] for a, b in zip(exons[1:], exons)):
                self.study.issue("overlapping_exons", rec.number, key)
            exon_union = list(merge(exons))
            introns = [a[0] - b[1] for a, b in zip(exon_union[1:], exon_union)]
            exon_bp = sum(b - a for a, b in exon_union)
            cds_union = list(merge((a, b) for a, b, _, _ in cds))
            cds_bp = sum(b - a for a, b in cds_union)
            self.cds[rec.seq].extend(cds_union)
            outside = (
                bool(cds and exons)
                and sum(b - a for a, b in merge(exon_union + cds_union)) != exon_bp
            )
            if outside:
                self.study.issue("cds_outside_exons", rec.number, key)
            if not exons and rec.category.lower() in ("mrna", "transcript"):
                self.study.issue("no_exons", rec.number, key)
            first_phase = cds[0][2] if cds else None
            phase_errors = remainder_conflicts = 0
            running = 0
            for j, (a, b, phase, line) in enumerate(cds):
                if (
                    j
                    and first_phase is not None
                    and phase is not None
                    and rec.strand not in MISSING
                ):
                    self.phase_tests += 1
                    expected = (first_phase - running) % 3
                    if phase != running % 3:
                        remainder_conflicts += 1
                    self.phase_counts[rec.strand, expected, phase] += 1
                    if phase != expected:
                        self.study.issue("cds_phase_inconsistent", line, key)
                        phase_errors += 1
                running += b - a
            if phase_errors:
                self.phase_affected += 1
            source = next(iter(sources)) if len(sources) == 1 else None
            pattern = None
            if cds:
                pattern = _phase_pattern(
                    cds,
                    rec.strand,
                    rejected,
                    running != cds_bp,
                    outside,
                    phase_errors,
                    remainder_conflicts,
                )
                if source not in self.phase_source_ids:
                    self.phase_source_ids[source] = f"P{len(self.phase_source_ids) + 1}"
                self.phase_groups[source][pattern] += 1
                self.phase_patterns[pattern] += 1
            if audit is not None:
                audit.observe(
                    key,
                    rec,
                    exon_union,
                    cds,
                    cds_bp,
                    running != cds_bp,
                    outside,
                    phase_errors,
                )
            if running != cds_bp:
                self.study.issue("overlapping_cds", rec.number, key)
            if first_phase is not None and (cds_bp - first_phase) % 3:
                self.study.issue("cds_partial_or_remainder", rec.number, key)
            if cds:
                self.measures["CDS_bp"].append(cds_bp)
            self.measures["transcript_span_bp"].append(rec.end - rec.start)
            if exons:
                self.measures["spliced_bp"].append(exon_bp)
                self.measures["exons_per_transcript"].append(len(exons))
                self.measures["exon_bp"].extend(lengths)
                self.measures["intron_bp"].extend(introns)
            for gid in self.linked.get(key, []):
                score = (-cds_bp, -exon_bp, key)
                if gid not in self.representatives or score < self.representatives[gid]:
                    self.representatives[gid] = score
            yield (
                key,
                ",".join(self.linked.get(key, [])),
                rec.seq,
                rec.start + 1,
                rec.end,
                rec.strand,
                rec.category,
                int(rec.explicit),
                rec.end - rec.start,
                len(exons),
                exon_bp or None,
                len(introns),
                len(cds),
                cds_bp or None,
                first_phase,
                phase_errors if cds else None,
                source,
                pattern,
                self.phase_source_ids[source] if cds else None,
            )

    def gene_rows(self):
        self.gene_regions = defaultdict(list)
        for key, rec in self.genes.items():
            segments = self.disjoint.get(key, [(rec.start, rec.end)])
            self.gene_regions[rec.seq].extend(segments)
            self.by_seq[rec.seq]["genes"] += 1
            ref = self.study.seqs.get(rec.seq)
            if ref is not None:
                ref.windows[rec.start // self.study.options.window_bp].genes += 1
            cds, exon, top = self.representatives.get(key, (0, 0, None))
            n = len(self.by_gene.get(key, []))
            length = sum(b - a for a, b in merge(segments))
            self.measures["gene_span_bp"].append(length)
            self.measures["transcripts_per_gene"].append(n)
            yield (
                key,
                rec.seq,
                rec.start + 1,
                rec.end,
                rec.strand,
                rec.category,
                int(rec.explicit),
                length,
                len(segments),
                n,
                top,
                -cds or None,
                -exon or None,
            )

    def summary(self):
        study = self.study
        with inspect_bases(study) as audit:
            study.table(
                "transcripts",
                "transcript gene sequence start_1 end_1 strand type explicit span_bp exons spliced_bp "
                "introns CDS_parts CDS_bp first_phase phase_conflicts CDS_source phase_pattern phase_group",
                self.transcripts(audit),
            )
            if audit is not None:
                audit.finish()
        del audit
        if self.phase_tests:
            by_phase = []
            for strand in ("+", "-"):
                for expected in range(3):
                    observed = [
                        self.phase_counts[strand, expected, k] for k in range(3)
                    ]
                    if sum(observed):
                        by_phase.append(
                            [
                                strand,
                                expected,
                                *observed,
                                sum(observed),
                                sum(observed) - observed[expected],
                            ]
                        )
            study.table(
                "phase_summary",
                "strand expected observed_0 observed_1 observed_2 checked conflicts",
                by_phase,
            )
            study.table(
                "phase_sources",
                "phase_group CDS_source models checked phase_only remainder_only all_zero neither excluded",
                _phase_groups(self.phase_groups, self.phase_source_ids),
            )
        study.table(
            "genes",
            "gene sequence start_1 end_1 strand type explicit span_bp segments transcripts "
            "representative longest_CDS_bp representative_spliced_bp",
            self.gene_rows(),
        )
        self.children.clear()
        total_gene = total_cds = 0
        for name, seq in study.seqs.items():
            seq.genes = self.by_seq[name]["genes"]
            seq.transcripts = self.by_seq[name]["tx"]
        for name, spans in self.gene_regions.items():
            total_gene += aggregate(study.seqs.get(name), spans, study, "gene_bp")
        for name, spans in self.cds.items():
            total_cds += aggregate(study.seqs.get(name), spans, study, "cds_bp")
        length = sum(x.length for x in study.seqs.values())
        study.table(
            "annotation_sequences",
            "sequence input_rows excluded_rows length_bp genes transcripts",
            (
                (
                    k,
                    self.seen[k],
                    self.skipped[k],
                    study.seqs[k].length if k in study.seqs else None,
                    self.by_seq[k]["genes"],
                    self.by_seq[k]["tx"],
                )
                for k in sorted(self.seen.keys() | study.seqs.keys())
            ),
        )
        distributions = {k: describe(v) for k, v in self.measures.items() if v}
        study.table(
            "lengths",
            "measure count min q1 median q3 max mean",
            ([k, *d.values()] for k, d in distributions.items()),
        )
        counts = self.measures["transcripts_per_gene"]
        types = Counter(self.biotypes.get(k, "inferred") for k in self.genes)
        study.table("gene_types", "type genes", types.most_common())
        study.data["annotation"] = {
            "format": "GTF" if self.gtf else "GFF3",
            "genes": len(self.genes),
            "transcripts": len(self.tx),
            "gene_types": dict(types.most_common(25)),
            "phase_checks": self.phase_tests,
            "phase_patterns": dict(self.phase_patterns),
            "phase_affected_transcripts": self.phase_affected,
            "discontinuous_genes": len(self.disjoint),
            "linked_transcripts": len(self.linked),
            "inferred": dict(self.inferred),
            "input_rows": sum(self.seen.values()),
            "excluded_rows": sum(self.skipped.values()),
            "multi_isoform_genes": sum(n > 1 for n in counts),
            "orphan_genes": counts.count(0),
            "exon_rows": sum(
                v for k, v in self.features.items() if k.lower() == "exon"
            ),
            "cds_rows": sum(v for k, v in self.features.items() if k.lower() == "cds"),
            "coding_transcripts": len(self.measures["CDS_bp"]),
            "gene_union_bp": total_gene,
            "CDS_union_bp": total_cds,
            "gene_span_pct": ratio(total_gene, length),
            "CDS_pct": ratio(total_cds, length),
            "matched_sequences": len(self.seen.keys() & study.seqs.keys())
            if length
            else None,
            "annotation_sequences": len(self.seen),
            "distributions": distributions,
            "rna_types": {k: len(v) for k, v in sorted(self.rnas.items())[:25]},
        }


def describe(values):
    """Linear-interpolation quartiles, including even-length samples."""
    values.sort()

    def percentile(p):
        i, rem = divmod(p * (len(values) - 1), 4)
        return (
            values[i] if not rem else (values[i] * (4 - rem) + values[i + 1] * rem) / 4
        )

    return {
        "n": len(values),
        "minimum": values[0],
        "q1": percentile(1),
        "median": percentile(2),
        "q3": percentile(3),
        "maximum": values[-1],
        "mean": round(sum(values) / len(values), 3),
    }


def read_annotation(study: Study):
    models = Models(study)
    models.parse()
    study.progress("hierarchy", 0)
    models.link()
    models.summary()
    if "functions" in study.files:
        from .functions import coverage

        study.progress("functions", 0)
        coverage(study, models)
