"""File-oriented assessment engine. Callers own the private, empty output directory."""

from __future__ import annotations

import csv
import hashlib
import json
import re
import stat
import zlib
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZIP_STORED, BadZipFile, ZipFile, ZipInfo

from phytoflow import __version__
from phytoflow.core.archive_data import json_object
from phytoflow.research.figure_svg import MAX_SVG, static_svg

from . import plots, report
from .annotation import PHASE_CLASSES, read_annotation
from .assembly import read_assembly
from .boundaries import paired_reference
from .evidence import read_evidence
from .model import (
    LIMITS,
    MIB,
    Options,
    Study,
    check_roles,
    identifier,
    require,
    safe_cell,
    sha256,
)
from .overview import finish_tables
from .references import reference_tables
from .snapshot import validate
from .tracks import add_tracks

FORMAT = "phytoflow.genome-qc/1"
BUNDLE = "PhytoFlow_Genome_QC.zip"
MAX_ZIP = 768 * MIB
MEMBER = re.compile(
    r"(?:[a-z][a-z0-9_]{0,42}\.(?:tsv|svg)|summary\.json|options\.json|report\.html|README\.txt)"
)
METHODS = """PhytoFlow • Existing plant assemblies and annotations | 已有植物组装与注释的桌面评估

Open report.html offline. Every SVG is editable. Manifest hashes cover the files in this ZIP.
Input hashes cover the original bytes (including gzip headers). The original data stay outside the ZIP.
The UI reopens results for inspection only. To repeat a run, supply the original files and options.
With the matching PhytoFlow source and dependencies, run python -m phytoflow.genome_qc --help.
从软件的组装与注释评估页重开 ZIP 可查看快照。用原始文件和 options.json 重算。
TSV 坐标为 1 起点闭区间。空白字段表示不可用。导出表对可能触发电子表格公式的文本前缀添加单引号。

CONTINUITY
All input records contribute. FAI supplies lengths only. Nx is the length at which the descending
cumulative span first reaches x percent. Lx is its 1-based rank. NGx/LGx use expected_bp instead.
Unreached targets are blank. auN = sum(length squared) / sum(length). No minimum record cutoff.
fragments.tsv excludes complete N/n runs of gap_min bases or more, including terminal runs. Shorter
N runs remain. This operational split need not agree with an AGP/component count. No empty fragments.
split_sensitivity.tsv compares N-only with all non-ACGT runs at thresholds 1, 10, 100 and gap_min.
Including empty ends gives records + runs. Subtract one per leading or trailing gap for nonempty
pieces. This does not change the main N-only results or prove which policy another report used.
GC uses A,C,G,T only. N is separate from other IUPAC codes. Lowercase ACGT is a case statistic,
not a repeat annotation. Short records have two disjoint floor(length/2) terminal regions.
ends.tsv gives the longest exact tandem array of the motif or reverse complement, using min_units.
Distance is measured to the nearer boundary of the selected end, not a T2T classification.
windows.tsv partitions sequences without overlap. Last windows can be short. gene_starts counts
the lower coordinate per gene. Preview plots pool neighboring windows by their base denominators.
For multi-assembly comparison, pass comparison_lengths.tsv and comparison_qc.tsv as a pair.
The latter carries annotated gene count (all sources combined), genome-mode BUSCO, a finite QV
from a single result row and corrected LAI only for a matching whole-genome length. Check evidence
provenance and lineage before comparing. Other values, including absent metrics, are blank.
Sequence diagrams show the longest 24 records, gaps in 800 display bins and up to 50 supplied
centromere intervals per record. Complete coordinates are in the TSV files.

ANNOTATION
GFF3/GTF uses 1-based inclusive coordinates. Matching is exact on the sequence identifier.
Unknown and out-of-range rows are excluded, with counts in annotation_sequences.tsv. Check
circular sequences manually. GTF gene/transcript envelopes may be inferred from child features.
Explicitly flagged trans-spliced gene segments are unioned, with corresponding nonlinear features
excluded from ordinary linear transcript statistics. No CDS or gene is predicted.
Gene lengths use genomic spans. Exon/intron observations are per transcript, including isoforms.
Spliced and CDS lengths count the union of the respective intervals per transcript. CDS phase
checks follow transcript direction, allowing an initial partial codon. Check exceptions and source
conventions before interpreting flags. The representative maximizes CDS union length, then exon
union, then sorts by ID. A transcript without CDS is not evidence for a protein.
If boundaries is enabled for FASTA + annotation, a temporary normalized sequence file enables
random access and is removed before export. Introns are gaps between merged exons. Each junction
is counted once per sequence, span and strand. The reported two-base motifs are in transcript order.
CDS end classes are descriptive. Checked transcript models require a known strand, all phases
present and consistent, first phase zero, at least six bases divisible by three, no CDS overlaps
and no conflict with supplied exons. phase_summary.tsv groups checked downstream CDS parts
by strand, expected phase and observed phase. The first CDS anchors the calculation.
phase_sources.tsv separates column-2 CDS source labels. A dot means unspecified. A blank
source with a group ID combines transcripts with mixed CDS sources. Within a zero-first-phase
chain of non-overlapping parts, let L count prior CDS bases in transcript order. phase_only
matches (-L) mod 3, remainder_only matches L mod 3, all_zero matches both, neither matches
neither throughout. A nonzero first phase, missing values, invalid model geometry, a single
part or unknown strand excludes the model from this comparison. See transcripts.tsv for
per-model categories. The diagnostic does not change any phase or rescue boundary calls.
Join CDS rows in strand order, including split triplets.
Initial ATG and terminal TAA, TAG or TGA use standard nuclear conventions. Other annotations may
use alternative starts, separate stop features (often GTF), recoding or partial models. No internal
stop, protein or functional validation is inferred. Non-standard motifs need supporting evidence.
The coverage denominator is all accepted gene or transcript IDs. Exact model IDs take precedence;
ambiguous aliases are skipped. A transcript or protein hit can roll up to its linked genes.
Gene-only assignments do not propagate to transcripts. Source unions count each ID once.
Cells containing only GO:0003674, GO:0005575 or GO:0008150, separated by common list delimiters,
are nonspecific. They enter go_roots.tsv for matched genes but do not contribute a functional hit.
See https://geneontology.org/GO_REF/0000015.html. An ID/source pair without a term asserts a hit.
functional_intersections.tsv contains mutually exclusive gene counts, including observed no-hit
records. After S, bit i of exact_id is 1 for source i in functional_coverage.tsv (omit ALL).
Find matching genes in gene_hits.tsv. functional_types.tsv uses the accepted gene models in each
supplied type as denominator. A source can be an ontology branch such as GO_BP or GO_CC.
flags.tsv holds total counts. flag_examples.tsv contains up to 5,000 early examples and at least
the first six examples of each check where available. Checks overlap and are not a quality score.

TRACKS AND EXTERNAL EVIDENCE
NCBI assembly_report.txt matches by exact sequence name, accession or UCSC name and length.
Groups are determined by supplied metadata. Nuclear chromosomes require the assembled-molecule
role and Chromosome location. The reference may have rows outside the input under analysis.
AGP coordinates are 1-based and inclusive. Every included object must be complete and consecutive.
AGP placements and distinct components are separate. A component may contain internal N runs.
Compare the all/all/all/all rows in NCBI assembly_stats.txt against the supplied records. Contig
and gap comparisons use nonempty pieces at a fixed 10-N threshold only. Differences may arise
from counting conventions or the scope of records. Check input accessions independently.
Repeat BED4, candidate centromere BED3+ and sorted non-overlapping depth bedGraph use 0-based
half-open coordinates on input. Repeat coverage is union length per class and across all classes.
repeat_intervals.tsv lists all provided records. repeat_groups.tsv uses all sequence lengths per
NCBI role group and omits percentages when no intervals for a group were supplied. The main share
uses the full assembly denominator. Missing intervals do not demonstrate biological absence.
Depth uses explicit covered intervals only, weighted by length. Unspecified intervals are unknown.
Coverage thresholds are meaningful for per-position depths or constant-depth runs, not smoothed means.
BUSCO short summaries or full tables, QUAST report.tsv, Merqury .qv and LTR_retriever .LAI are imported.
Only matching nonempty BUSCO lineages with equal denominators and no conflicting dates are compared.
Full BUSCO v5 tables add counts by distinct marker. Hit start and end are as reported by BUSCO.
Internal stop counts are imported from short summaries, not inferred from marker tables.
For two full tables, percentage point differences use complete marker counts before rounding.
In fragments.tsv, retained_N_bp includes only N runs shorter than the gap threshold.
For sensitivity, length_excluding_N_bp subtracts these bases without moving the endpoints.
Zero lengths are omitted when recomputing the alternative N50; primary lengths retain short Ns.
Paired full tables must share all marker IDs. Rows in busco_transitions.tsv use genome status first,
then protein status. S = complete single, D = complete duplicated, F = fragmented, M = missing.
Two marker tables do not establish a gene gain, loss or change of copy number in the organism.
User-supplied reports may use different cutoffs, references or assemblies. Check their provenance.
No aligner, assembler, gene predictor, BUSCO, QUAST, Merqury or LTR_retriever was run by this report.
"""


def dump(path, obj):
    path.write_text(
        json.dumps(obj, ensure_ascii=False, allow_nan=False, separators=(",", ":")),
        encoding="utf8",
        newline="\n",
    )


def _write_zip(out, files, progress):
    # Stable member order, permissions and timestamps for repeatable local exports.
    with ZipFile(out / BUNDLE, "w", compression=ZIP_DEFLATED, compresslevel=5) as z:
        for i, path in enumerate(files):
            progress("package", i)
            info = ZipInfo(path.name)
            info.compress_type = ZIP_DEFLATED
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            with path.open("rb") as f, z.open(info, "w") as sink:
                while chunk := f.read(2 * MIB):
                    sink.write(chunk)
                    progress("package", i)
    require(
        (out / BUNDLE).stat().st_size <= MAX_ZIP,
        "Archive exceeds 768 MiB / 请缩小报告规模",
    )


def reference_inputs():
    from phytoflow.plant_studies import CITATIONS, REFERENCE, asset

    source = CITATIONS["quality"]
    files = {k: asset(name) for k, name in REFERENCE.items()}
    options = Options(
        label=source.name, source=" ".join([source.zh, source.en, *source.links])
    )
    return files, options


def assess_reference(out, progress=None):
    files, options = reference_inputs()
    return assess(files, out, options, progress=progress)


def write_reference_inputs(folder):
    """Only fixed, checksum-verified public inputs. Never include another study or a user path."""
    from phytoflow import plant_studies

    files, options = reference_inputs()
    target = folder / "TAIR10.1_inputs.zip"
    index = plant_studies.verified_index()
    extras = [
        plant_studies.asset(n)
        for n in ("AGP_sources.json", "TAIR10_TE_sources.json", "BUSCO_sources.json")
    ]
    manifest = {
        "label": options.label,
        "source": options.source,
        "version": __version__,
        "roles": {role: f.name for role, f in files.items()},
        "files": {f.name: index[f.name] for f in [*files.values(), *extras]},
    }
    args = " ".join(f"--{k.replace('_', '-')} {v.name}" for k, v in files.items())
    guide = f"""PhytoFlow {__version__}   ·   TAIR10.1   ·   GCF_000001735.4

本包只含拟南芥公开案例的源文件与参数。请解压后按 inputs.json 中的角色选择文件。
在组装与注释评估页，选择 FASTA 和 GFF3 即可起步。加入其余十项可重算完整案例。
保存自己的原始输入。此输入包请勿当作评估结果 ZIP 打开。
Unpack into an empty folder. Select each file by its role in inputs.json.
The commands below use the matching PhytoFlow source environment from this directory.
Recalculation uses local files. AGP, GO, QUAST and BUSCO records are imported from the package.

{options.source}

python -m phytoflow.genome_qc {args} --options options.json --out recalculated
"""
    with ZipFile(target, "w") as z:
        for f in [*files.values(), *extras]:
            info = ZipInfo(f.name)
            info.compress_type = ZIP_STORED if f.suffix == ".gz" else ZIP_DEFLATED
            with f.open("rb") as src, z.open(info, "w") as dest:
                while b := src.read(MIB):
                    dest.write(b)
        for name, raw in (
            ("inputs.json", json.dumps(manifest, ensure_ascii=False, indent=2)),
            ("options.json", options.model_dump_json(indent=2)),
            ("README.txt", guide),
        ):
            z.writestr(ZipInfo(name), raw.encode("utf8"))
    return target


def assess(
    files: dict[str, Path], out: Path, options: Options, *, names=None, progress=None
):
    check_roles(set(files))
    require(
        out.is_dir() and not any(out.iterdir()),
        "Choose an empty output folder / 请选择空输出目录",
    )
    study = Study(options, files, out)
    if progress:
        study.progress = progress
    meta = {}
    for role, p in sorted(files.items()):
        require(
            p.is_file() and 0 < p.stat().st_size <= LIMITS[role],
            f"{role} · Empty or oversized file / 文件为空或过大",
        )
        study.progress("hash", 0)
        name = identifier(names[role] if names else p.name)
        require(not re.search(r"[/\\]", name), "Use file names only / 仅使用文件名")
        digest = hashlib.sha256()
        with p.open("rb") as f:
            while chunk := f.read(8 * MIB):
                study.progress("hash", f.tell())
                digest.update(chunk)
        meta[role] = {
            "name": name,
            "bytes": p.stat().st_size,
            "sha256": digest.hexdigest(),
        }
    data = study.data
    data.update(
        format=FORMAT, version=__version__, inputs=meta, options=options.model_dump()
    )
    with paired_reference(study):
        for role, fn in [("assembly", read_assembly), ("annotation", read_annotation)]:
            if role in files:
                study.progress(role, 0)
                fn(study)
    reference_tables(study)
    add_tracks(study)
    read_evidence(study)
    study.progress("tables", 0)
    finish_tables(study)
    data["tables"] = study.tables
    data["flag_labels"] = {k: report.FLAGS.get(k, k) for k in data["flags"]}
    study.progress("figures", 0)
    svgs = plots.render(data)
    for name, svg in svgs.items():
        (out / f"{name}.svg").write_text(svg, encoding="utf-8", newline="\n")
    data["figures"] = list(svgs)
    dump(out / "options.json", data["options"])
    dump(out / "summary.json", data)
    (out / "report.html").write_text(
        report.html(data, svgs), encoding="utf-8", newline="\n"
    )
    (out / "README.txt").write_text(METHODS, encoding="utf-8", newline="\n")
    members = sorted(out.iterdir())
    manifest = {
        "format": FORMAT,
        "version": __version__,
        "sha256": {p.name: sha256(p) for p in members},
    }
    dump(out / "manifest.json", manifest)
    _write_zip(out, [out / "manifest.json", *members], study.progress)
    return data


def restore(path: Path, out: Path, progress=None):
    """Verify hashes. Never unpack arbitrary paths, load HTML or execute supplied code."""
    require(
        path.stat().st_size <= MAX_ZIP and not any(out.iterdir()),
        "Invalid archive / 无效结果包",
    )
    try:
        with ZipFile(path) as archive:
            entries = archive.infolist()
            names = {i.filename for i in entries}
            require(
                len(entries) == len(names) <= 80
                and "manifest.json" in names
                and sum(i.file_size for i in entries) <= 1650 * MIB
                and all(
                    (i.filename == "manifest.json" or MEMBER.fullmatch(i.filename))
                    and i.filename == i.orig_filename
                    and not stat.S_ISLNK(i.external_attr >> 16)
                    and not i.flag_bits & 1
                    and i.compress_type in (ZIP_STORED, ZIP_DEFLATED)
                    for i in entries
                ),
                "Unknown or unsafe archive members / 压缩包结构异常",
            )
            require(
                archive.getinfo("manifest.json").file_size <= MIB
                and "summary.json" in names
                and archive.getinfo("summary.json").file_size <= 12 * MIB,
                "Invalid snapshot / 结果摘要异常",
            )
            manifest = json_object(archive.read("manifest.json"))
            digests = manifest.get("sha256")
            require(
                manifest.get("format") == FORMAT
                and isinstance(digests, dict)
                and set(digests) == names - {"manifest.json"},
                "Invalid manifest / 清单不匹配",
            )
            for i, (key, expected) in enumerate(digests.items()):
                digest = hashlib.sha256()
                file = out / key
                keep = key.endswith((".tsv", ".svg")) or key in (
                    "summary.json",
                    "options.json",
                )
                if key.endswith(".svg"):
                    require(
                        archive.getinfo(key).file_size <= MAX_SVG,
                        "Oversized SVG / 矢量图过大",
                    )
                with archive.open(key) as src:
                    dst = file.open("xb") if keep else None
                    try:
                        while chunk := src.read(MIB):
                            digest.update(chunk)
                            if progress:
                                progress("verify", i)
                            if dst:
                                dst.write(chunk)
                    finally:
                        if dst:
                            dst.close()
                require(
                    digest.hexdigest() == expected,
                    f"SHA-256 mismatch / 校验失败 · {key}",
                )
                if key.endswith(".svg"):
                    safe = static_svg(file.read_text("utf-8"))
                    file.write_bytes(safe.xml())
            data = json_object((out / "summary.json").read_bytes())
            validate(data, manifest, out, progress)
            require(
                (out / "options.json").stat().st_size <= MIB
                and json_object((out / "options.json").read_bytes()) == data["options"],
                "Settings mismatch / 参数不一致",
            )
            return data
    except (
        BadZipFile,
        KeyError,
        csv.Error,
        EOFError,
        RuntimeError,
        zlib.error,
        UnicodeError,
    ) as exc:
        raise ValueError(
            "Invalid or incomplete report ZIP / 请提供完整评估结果包"
        ) from exc


def page(
    out,
    data,
    name,
    q,
    offset,
    limit=100,
    *,
    sequence="",
    start=None,
    end=None,
    exact_id="",
):
    """Read only a page from the full table. The search term is literal, not a pattern."""
    require(
        name in data["tables"] and re.fullmatch("[a-z][a-z0-9_]{0,42}", name),
        "Unknown table / 无此表格",
    )
    cols = data["tables"][name]["columns"]
    phase_filter = bool(exact_id) and name == "transcripts"
    if phase_filter:
        group, _, pattern = exact_id.partition(".")
        require(
            {"phase_group", "phase_pattern"} <= set(cols)
            and re.fullmatch(r"P[1-9][0-9]{0,7}", group)
            and pattern in (*PHASE_CLASSES, "excluded"),
            "Invalid phase selection / 相位筛选无效",
        )
        group_col, pattern_col = cols.index("phase_group"), cols.index("phase_pattern")
    elif exact_id:
        exact_field = "marker" if name == "busco_hits" else "exact_id"
        require(
            exact_field in cols
            and (
                (name == "gene_hits" and re.fullmatch(r"S[01]{1,256}", exact_id))
                or (
                    name == "busco_hits"
                    and re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.:-]{0,199}", exact_id)
                )
            ),
            "Invalid selection / 组合或标记标识无效",
        )
        exact_col = cols.index(exact_field)
    if sequence:
        require("sequence" in cols, "This table has no coordinates / 此表没有序列列")
        seq_col = cols.index("sequence")
    if start is not None or end is not None:
        require(
            sequence
            and start is not None
            and end is not None
            and 1 <= start <= end
            and {"start_1", "end_1"} <= set(cols),
            "Invalid coordinate range / 区间范围无效",
        )
        left, right = cols.index("start_1"), cols.index("end_1")
    rows = []
    count = 0
    with (out / f"{name}.tsv").open(encoding="utf8", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        require(next(reader, None) == cols, "Table header mismatch / 表头不一致")
        text = q.casefold()
        for row in reader:
            require(len(row) == len(cols), "Malformed row / 表格行无效")
            if phase_filter:
                value = row[pattern_col]
                category = value if value in PHASE_CLASSES else "excluded"
                if row[group_col] != group or category != pattern:
                    continue
            elif exact_id and row[exact_col] != exact_id:
                continue
            if sequence and row[seq_col] != safe_cell(sequence):
                continue
            if start is not None and (int(row[right]) < start or int(row[left]) > end):
                continue
            if text and not any(text in cell.casefold() for cell in row):
                continue
            if count >= offset:
                require(sum(map(len, row)) < 128000, "Malformed row / 表格行无效")
                rows.append(row)
                if len(rows) > limit:
                    break
            count += 1
    return {
        "columns": cols,
        "rows": rows[:limit],
        "more": len(rows) > limit,
        "offset": offset,
    }
