"""Local-only verification and handoff into the existing, independently previewed T2.4 project."""
from __future__ import annotations

from collections import Counter
from contextlib import closing
import gzip
import shutil
import zipfile

from . import pan_prep_models as models
from . import sv_analysis, sv_io, syri_pair, syri_pair_events as events, variant_inputs, variant_project
from .locus_io import lines
from .pan_prep_io import (BLOCKS, GiB, MiB, PAIRS, Genome, block_record, canonical, checked_lines, database,
                          digest, number, require, rows, unique_json)
from .sv_regions import Index
from .tools import capacity, hash_file, need

FIXED = dict(sv_min_dp=0, sv_min_gq=0, sv_independent_targets=False)
DEFAULT = dict(promoter_bp=1000, sv_flank_bp=2000, sv_min_size=50, sv_allow_unfiltered=False)


def options(obj):
    need(isinstance(obj, dict) and obj.keys() <= DEFAULT.keys(), "Unexpected SV option")
    opts = {**DEFAULT, **obj}
    need(type(opts["sv_allow_unfiltered"]) is bool, "Use a boolean for the unfiltered option")
    for key, lo, hi in (("promoter_bp",1000,2000), ("sv_flank_bp",0,100000), ("sv_min_size",1,10**9)):
        need(type(opts[key]) is int and lo <= opts[key] <= hi, "Check integer SV thresholds")
    return {**opts, **FIXED}


def _mapped(out, fmt):
    for row in rows(out/"event_map.tsv", events.EVENTS):
        need(row["bed_status"] in ("written", "excluded") and row["vcf_status"] in ("written", "excluded"),
             "Invalid event status")
        if row["bed_status"] != row["vcf_status"]:
            need(row["reason"] != "NA", "Unexplained BED/VCF difference")
        if row[fmt+"_status"] == "written":
            need(fmt != "bed" or row["source_filter"] == "PASS" and "automatic_pass_not_qc" not in row["reason"],
                 "BED cannot carry unevaluated events")
            yield row


def _record_check(out, pair, fmt, summary):
    path = out/("variants."+fmt)
    count = summary[fmt]
    if not count:
        expect = ("\t".join(events.BED)+"\n" if fmt == "bed" else events.vcf_header(summary["reference"]))
        need(path.stat().st_size == len(expect) and path.read_bytes() == expect.encode() and
             not next(_mapped(out, fmt), None), "Unexpected records for empty output")
        return
    meta, n = {}, 0
    lengths = pair.genomes["ref"].sequences
    shorts = {pair.name("ref", k): k for k in pair.data}
    with closing(lines(path)) as source:
        for n, (raw, item) in enumerate(zip(_mapped(out, fmt), sv_io.records(source, "sv_"+fmt, meta), strict=True),1):
            if n % 512 == 1:
                pair.check()
            need(raw["variant_id"] == item["variant_id"] and raw["ref_seqid"] == item["chrom"] and
                 raw["svtype"] == item["svtype"] and item["reason"] is None and
                 (raw["chrom2"] if raw["chrom2"] != "NA" else None) == item["chrom2"],
                 "Variant ID, assembly or type changed")
            for key in ("start0", "end0", "length", "start2"):
                need((number(raw[key]) if raw[key] != "NA" else None) == item[key], "Variant coordinate mismatch")
            need(item["end0"] <= lengths[item["chrom"]]["length"] and
                 (not item["chrom2"] or item["start2"] < lengths[item["chrom2"]]["length"]),
                 "Event exceeds reference length")
            if fmt == "vcf":
                passed = raw["source_filter"] == "PASS" and "automatic_pass_not_qc" not in raw["reason"]
                need(item["filter"] == ("PASS" if passed else "."), "VCF FILTER changed")
    need(n == count and not meta["samples"] and (fmt == "bed" or meta["assembly"] == summary["reference"]),
         "Variant count or reference mismatch")
    if fmt == "vcf":
        with closing(lines(path)) as src:
            for line in src:
                if line.startswith("#"):
                    continue
                chrom, pos, key, ref, alt, quality, flag, info = line.split("\t")
                anchor = number(pos, 1)
                need(ref == pair.read("ref", shorts[chrom], anchor-1, anchor) and quality == "." and
                     alt in {"<"+typ+">" for typ in events.SUPPORTED}, "VCF REF or ALT mismatch")


def verify(out, settings, scratch, paths, check=lambda: None):
    summary = unique_json((out/"summary.json").read_bytes())
    need(summary["reference"] == settings["reference"]["assembly_id"] and summary["parser"] == events.PARSING,
         "Reference or parser mismatch")
    with syri_pair.open_pair(paths, scratch, check) as pair:
        for item, expected in zip(rows(out/"pairs.tsv", PAIRS), pair.data.values(), strict=True):
            need(all(item[k] == str(v) for k,v in expected.items()), "Paired inputs changed")
        seen = set()
        for row in rows(out/"sequence_map.tsv", syri_pair.MAP_FIELDS):
            side, short = row["side"], row["short_name"]
            name = pair.name(side, short)
            info = pair.genomes[side].sequences[name]
            need((side,short) not in seen and row["sha256"] == info["sha256"] and
                 row["original_name"] == name and number(row["length"]) == info["length"] and
                 row["orientation"] == ("-" if pair.reverse(side, short) else "+"), "Sequence map mismatch")
            seen.add((side, short))
        need(seen == {(side,s) for side in syri_pair.SIDES for s in pair.data}, "Missing sequence map entry")
        for row in rows(out/"blocks.tsv", BLOCKS):
            block_record(row)
            for side in syri_pair.SIDES:
                need(number(row[side+"_end0"]) <= pair.genomes[side].sequences[row[side+"_seqid"]]["length"],
                     "Block exceeds original chromosome")
        for side in syri_pair.SIDES:
            cov = summary["coverage"][side]
            need(cov["bp"] == pair.stats[side]["bp"] == cov["aligned"] + cov["unmapped"] and
                 cov["unknown"] == pair.stats[side]["unknown"] and min(cov["aligned"], cov["unmapped"]) >= 0,
                 "Coverage reconciliation failed")
        for fmt in ("bed", "vcf"):
            _record_check(out, pair, fmt, summary)
    handoff = {}
    for fmt in ("bed", "vcf"):
        n = summary[fmt]
        reason = ("No transferable records / 该格式无可交接记录" if not n else
                  "Supply reference GFF3 / 请补交参考注释" if "ref_gff3" not in paths else "")
        handoff[fmt] = dict(ready=not reason, reason=reason, records=n)
    return summary, handoff


def _annotation(path, dest, genome, directory):
    with database(directory/"annotation.sqlite") as db:
        stats = models.scan(path, genome, db, annotation=True)
        missing = sorted(set(genome.sequences)-stats["regions"].keys())
        # Only full-length chromosome evidence can disambiguate an annotation with no region declaration.
        for seq in missing:
            full = db.execute("""SELECT 1 FROM feature WHERE seqid=? AND a=1 AND b=?
                       AND kind IN ('chromosome','region','contig','scaffold') LIMIT 1""",
                              (seq, genome.sequences[seq]["length"])).fetchone()
            require(full, "annotation_scope",
                    "Cannot establish full annotation coverage / 注释覆盖范围不明，请提供完整 sequence-region")
    with dest.open("xb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as f:
        f.write(b"##gff-version 3\n")
        for seq in missing:
            f.write(f"##sequence-region {seq} 1 {genome.sequences[seq]['length']}\n".encode())
        for line in checked_lines(path, 2*GiB, {}):
            if line.startswith("##gff-version"):
                continue
            if line == "##FASTA":
                break
            f.write((line+"\n").encode())
    return dict(input_sha256=hash_file(path), working_sha256=hash_file(dest), added_regions=missing)


def review(variants, fmt, opts, zip_sha):
    counts = Counter()
    total = 0
    meta = {}
    with closing(lines(variants)) as stream:
        for item in sv_io.records(stream, "sv_"+fmt, meta):
            total += 1
            reason = sv_analysis.exclusion(item, opts)
            if reason:
                counts[reason] += 1
    need(not meta["samples"], "Samples not permitted")
    return dict(total=total, eligible=total-sum(counts.values()), excluded_by_reason=dict(counts),
                settings_sha256=digest(canonical(dict(options=opts, zip_sha256=zip_sha))))


def _package(work, dest, names):
    require(sum((work/p).stat().st_size for p in names) <= GiB, "project_size", "Project exceeds 1 GiB / 项目展开超限")
    with zipfile.ZipFile(dest, "x", zipfile.ZIP_DEFLATED, compresslevel=3) as z:
        for name in sorted(names):
            entry = zipfile.ZipInfo(name, (2000, 1, 1, 0, 0, 0))
            entry.compress_type = zipfile.ZIP_DEFLATED
            entry.create_system = 3
            entry.external_attr = 0o100600 << 16
            with (work/name).open("rb") as src, z.open(entry, "w") as dst:
                shutil.copyfileobj(src, dst, MiB)
    require(dest.stat().st_size <= 512*MiB, "project_size", "Project exceeds 512 MiB / 项目压缩后超限")


def project(out, directory, manifest, settings, paths, fmt, opts):
    """Return file, public review and local-only supplement audit. Preview still required on the same bytes."""
    need(fmt in ("bed", "vcf") and paths.get("ref_gff3"), "Reference annotation required")
    source = directory/"source"
    source.mkdir()
    annotation = source/"annotation.gff3.gz"
    variants = source/("variants."+fmt)
    ref = Genome(paths["ref"], directory/"ref.idx", pair=True)
    audit = _annotation(paths["ref_gff3"], annotation, ref, directory)
    audit["manifest_sha256"] = manifest
    assembly = settings["reference"]["assembly_id"]
    name = "SyRI pair review "+manifest[:16]
    (source/"project.json").write_bytes(canonical(dict(format="phytoflow.sv/1", assembly=assembly, source=name)))
    shutil.copyfile(out/variants.name, variants)
    names = ["project.json", annotation.name, variants.name]
    families = None
    if "sv_targets" in paths:
        targets = paths["sv_targets"]
        need(0 < targets.stat().st_size <= 48*MiB, "Targets size")
        shutil.copyfile(targets, source/"targets.tsv")
        names.append("targets.tsv")
        families = {r["gene_id"]: r.get("family") for r in variant_inputs.load(source, "targets.tsv", "sv_targets")}
        audit["targets_sha256"] = hash_file(targets)
    archive = directory/"project.zip"
    _package(source, archive, names)
    available = capacity(directory)
    require((available["available"] or 0) >= 512*MiB + 3*archive.stat().st_size and
            (available["disk"] or 0) > GiB+2*archive.stat().st_size, "project_capacity",
            "Insufficient local preview resources / 本机预览资源不足，请先下载父作业审计")
    staged = directory/"staged"
    variant_project.stage(staged, "sv", archive, opts["promoter_bp"])
    index = Index(staged/annotation.name, families, opts, lambda: False)
    need(all(seq in index.contigs for seq in ref.sequences), "Annotation sequence set changed")
    audit["zip_sha256"] = hash_file(archive)
    receipt = review(staged/variants.name, fmt, opts, audit["zip_sha256"])
    return archive, receipt, audit
