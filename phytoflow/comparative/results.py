"""Post-process on the desktop, then seal the run and all logs with a file-by-file manifest."""
from __future__ import annotations

from collections import Counter
import csv
import json
from pathlib import Path
import zipfile

from phytoflow import __version__
from phytoflow.core.gene_family import (
    compute_physicochemical_properties, deduplicate_cis_canonical_sites, discover_conserved_motifs,
    scan_plant_cis_elements,
)
from phytoflow.evolution.worker import fasta
from .family import KEY
from .sequences import read_table, table, valid_tree
from .tools import hash_file, need, save


def intervals(row, key):
    """Validate a transcript track before counting introns or drawing spans."""
    spans = row[key]
    need(isinstance(spans, list), f"Invalid {key} for {row['member_id']}")
    for span in spans:
        need(isinstance(span, list) and len(span) == 2 and all(type(v) is int for v in span)
             and row["start"] <= span[0] <= span[1] <= row["end"],
             f"Check {key} bounds for {row['member_id']}")
    ordered = sorted(spans)
    need(all(a[1] < b[0] for a, b in zip(ordered, ordered[1:])),
         f"Overlapping {key} for {row['member_id']}. Inspect the transcript model.")
    return ordered


def compare_features(root, stats):
    out = root / "outputs"
    features = json.loads((out / "features.json").read_bytes())
    proteins = dict(fasta(out / "members.faa"))
    need(len(features) == len(proteins) == len({tuple(r[k] for k in KEY) for r in features}) == stats["members"],
         "Members, proteins and identity keys do not agree")
    need(set(proteins) == {r["member_id"] for r in features}, "Check member-protein mapping")
    for tree in ("joint.treefile", "fasttree.nwk"):
        valid_tree(out / tree, proteins)
    structures, properties, promoters = [], [], {}
    for row in features:
        mid = row["member_id"]
        ident = dict(member_id=mid, code=row["code"], gene_id=row["gene_id"])
        if row["promoter"]:
            promoters[mid] = row["promoter"]
        exons = intervals(row, "exons")
        origin = row["exon_source"]
        for kind, segments in (("exon", exons), ("CDS", intervals(row, "cds_intervals"))):
            for i, (a,b) in enumerate(sorted(segments, reverse=row["strand"]=="-"), 1):
                need(1 <= a <= b, f"Invalid {kind} coordinates")
                structures.append(dict(**ident, feature=kind, rank=i, chrom=row["chrom"], start=a, end=b,
                                       strand=row["strand"], basis=origin if kind=="exon" else "CDS"))
        introns = [(a[1]+1, b[0]-1) for a,b in zip(exons, exons[1:]) if a[1]+1 < b[0]]
        for i, (a,b) in enumerate(sorted(introns, reverse=row["strand"]=="-"), 1):
            structures.append(dict(**ident, feature="intron", rank=i, chrom=row["chrom"], start=a, end=b,
                                   strand=row["strand"], basis=origin))
        protein = proteins[mid]
        prop = compute_physicochemical_properties(protein)
        properties.append(dict(**ident, **prop, sequence_length=len(protein),
                               excluded_aa=len(protein)-prop["length_aa"],
                               exon_count=len(exons) if exons else "NA", intron_count=len(introns) if exons else "NA",
                               promoter_bp=len(promoters[mid]) if mid in promoters else "NA"))
    table(out / "structures.tsv", structures,
          ["member_id","code","gene_id","feature","rank","chrom","start","end","strand","basis"])
    table(out / "properties.tsv", properties)
    motif_info, per_protein = discover_conserved_motifs(proteins, n_motifs=8, motif_len=12)
    sites = [dict(member_id=k, **v) for k, group in per_protein.items() for v in group]
    table(out / "motifs.tsv", sites, ["member_id","motif_id","start","end","score","consensus"])
    table(out / "motif_summary.tsv", motif_info, ["motif_id","width","consensus","sites"])
    summary, predicted = scan_plant_cis_elements(promoters)
    unique = deduplicate_cis_canonical_sites(predicted)
    for data, filename in ((unique, "cis_sites.tsv"), (summary, "cis_counts.tsv"), (predicted, "cis_predictions.tsv")):
        data.rename(columns={"gene_id":"member_id"}).to_csv(out / filename, sep="\t", index=False, lineterminator="\n")
    stats.update(promoters_scanned=len(promoters), cis_sites=len(unique), motif_sites=len(sites), motifs=len(motif_info),
                 residue_sites="1-based inclusive", genomic_sites="1-based inclusive",
                 cis="Predicted motifs relative to the annotated upstream boundary. Missing promoters excluded.",
                 motif_method="Joint six-residue seed search, local enrichment, width 12. Exploratory.",
                 pair_filter="Pairwise shared codons >=30. Descriptive Ka/Ks for finite Ka and 0<Ks<3 only.")
    save(out / "summary.json", stats)


PREPARATION_COORDINATES = {
    "pan_prepare": "GFF3 and CDS parts: 1-based inclusive. CDS lengths exclude a verified terminal stop for ranking.",
    "syri_pair": ("syri.out and GFF3: 1-based inclusive. BED, blocks and event_map: 0-based half-open. "
                  "INS: cut. VCF: 1-based anchor. TRA: two reference loci."),
}


def seal(work, state, archive):
    save(work / "run.json", state)
    included = [p for p in sorted(work.rglob("*")) if p.is_file() and not p.is_symlink()
                and p.relative_to(work).parts[0] not in {"trace-bin", "manifest.json"}]
    entries = {p.relative_to(work).as_posix():dict(sha256=hash_file(p), bytes=p.stat().st_size) for p in included}
    manifest = dict(format="phytoflow.comparative-result/1", version=__version__, files=entries,
                    coordinates=("SV: start0/end0 zero-based half-open, start2 zero-based; insertion cuts, "
                                 "GFF and feature starts/ends one-based inclusive" if state.get("task")=="sv" else
                                 "Aligned and CDS positions one-based, ref_after counts preceding bases, "
                                 "promoter bases relative to gene (-1 is nearest)" if state.get("task")=="haplotype" else
                                 "BED windows zero-based half-open" if state.get("task")=="depth_extract" else
                                 "1-based inclusive"), receipt="run.json",
                    rng="Explicit seeds only where supported. null means not specified or not exposed by the tool.",
                    sharing="Local audit export. Check input permissions and redact host paths before sharing.")
    save(work / "manifest.json", manifest)
    temp = archive.with_suffix(".partial")
    with zipfile.ZipFile(temp, "w", zipfile.ZIP_DEFLATED, compresslevel=3) as z:
        for name in [*entries, "manifest.json"]:
            z.write(work/name, name, compress_type=zipfile.ZIP_STORED if name.endswith(".gz") else None)
    with zipfile.ZipFile(temp) as z:
        need(z.testzip() is None and set(z.namelist()) == set(entries) | {"manifest.json"}, "Archive check failed")
    temp.replace(archive)
    return dict(archive_sha256=hash_file(archive), manifest_sha256=hash_file(work / "manifest.json"),
                archive_bytes=archive.stat().st_size, files=len(entries))


TABLES = {
    "hap_members":"hap_members.tsv", "hap_frequencies":"hap_frequencies.tsv",
    "hap_diversity":"hap_diversity.tsv", "coding_changes":"coding_changes.tsv","hap_markers":"hap_markers.tsv",
    "motif_comparison":"motif_comparison.tsv", "motif_sites":"motif_sites.tsv",
    "hap_phenotypes":"hap_phenotypes.tsv", "hap_kw":"hap_kw.tsv", "hap_mw":"hap_mw.tsv",
    "promoter_markers":"promoter_markers.tsv","promoter_diversity":"promoter_diversity.tsv",
    "promoter_changes":"promoter_changes.tsv","promoter_frequencies":"promoter_frequencies.tsv",
    "sv_variants":"sv_variants.tsv", "sv_hits":"sv_hits.tsv", "sv_genes":"sv_genes.tsv",
    "sv_features":"sv_features.tsv", "sv_counts":"sv_counts.tsv","sv_excluded":"sv_excluded.tsv",
    "sv_tests":"sv_tests.tsv","sv_samples":"sv_samples.tsv",
    "sv_families":"sv_families.tsv",
    "sv_enrichment":"sv_enrichment.tsv","sv_lengths":"sv_lengths.tsv","sv_shifts":"sv_shifts.tsv",
    "scope":"assembly_scope.tsv", "locus_review":"review.tsv", "locus_calls":"loci.tsv",
    "miniprot_hits":"miniprot_hits.tsv", "absence_comparison":"absence_comparison.tsv",
    "tblastn_review":"tblastn_review.tsv", "miniprot_review":"miniprot_review.tsv",
    "locus_hits":"blast_hits.tsv", "micro_sites":"sites.tsv", "micro_flanks":"flanks.tsv",
    "micro_pairs":"micro_pairs.tsv", "micro_links":"micro_links.tsv",
    "members":"members.tsv", "features":"structures.tsv", "properties":"properties.tsv",
    "domains":"domains.tsv", "motifs":"motifs.tsv", "cis":"cis_sites.tsv", "anchors":"anchors.tsv",
    "reciprocal":"reciprocal.tsv", "rates":"yn00.tsv", "pairs":"pair_scope.tsv", "orthology":"orthogroups.tsv",
    "assignments":"assignments.tsv",
    "dates":"dates/diagnostics.tsv", "families":"cafe/cafe/Base_clade_results.txt",
    "family_audit":"cafe/family_audit.tsv",
}


def inspect_results(work, kind, skip, take, focus=""):
    out = work / "outputs"
    if kind in ("ML", "FastTree"):
        file = out / ("joint.treefile" if kind=="ML" else "fasttree.nwk")
        need(file.is_file(), "No tree in this run")
        return dict(tree=file.read_text(encoding="utf-8"), tips=list(read_table(out / "members.tsv")))
    need(kind in TABLES and (out / TABLES[kind]).is_file(), "No such table for this job")
    data = []
    total = 0
    for item in read_table(out / TABLES[kind]):
        if kind == "anchors" and item["family"] != "1":
            continue
        if focus and focus not in {item.get(k) for k in ("member_id", "left", "right", "gene_id")}:
            continue
        if skip <= total < skip+take:
            data.append(item)
        total += 1
    return dict(rows=data, total=total, skip=skip)
