"""Data-only restore, portable analysis, branch ledger and print exports."""

from __future__ import annotations

import csv
import io
import json
import re
import sys
import zipfile
from copy import copy
from pathlib import Path

from matplotlib.backends.backend_pdf import PdfPages

from phytoflow import __version__
from phytoflow.core.archive_data import DataArchive, digest, json_object
from phytoflow.core.mpl_lock import MPL_RENDER_LOCK

from . import review
from .figures import draw
from .models import Project, View
from .runtime import RUNTIME, RUNTIME_ASSETS
from .scene import print_style
from .study import Source, Study
from .text import MAX_SOURCE, MAX_TOTAL, MIB, check

MAX_PROJECT = 144 * MIB
MAX_ENTRIES = 512  # 300 input slots plus the portable runtime and optional result tables
FORMAT = "phytoflow.evolution/1"


def encode(obj):
    return (json.dumps(obj, allow_nan=False, ensure_ascii=False, sort_keys=True, indent=2) + "\n").encode()


def remap(project, lookup):
    value = project.model_dump()
    for key in (
        "tree",
        "alt_tree",
        "gene_trees",
        "copy_trees",
        "species",
        "rates",
        "orthogroups",
        "cafe",
        "report",
        "changes",
        "counts",
        "tests",
        "chain1",
        "chain2",
        "prior1",
        "prior2",
        "clock_nodes",
    ):
        if value[key]:
            value[key] = lookup[value[key]]
    for spec in value["pairs"]:
        for key in ("blocks", "ks", "ks_sample", "gff1", "gff2", "lens1", "lens2"):
            if spec[key]:
                spec[key] = lookup[spec[key]]
    for t in value["tracks"]:
        t["file"] = lookup[t["file"]]
    for name in ("time_reference", "family_reference"):
        reference = getattr(project, name)
        if reference:
            for k, v in reference.sources().items():
                value[name][k] = lookup[v]
    return value


def cell(v):
    if v is None:
        return ""
    if isinstance(v, str) and v.lstrip().startswith(("=", "+", "-", "@")):
        return "'" + v
    if isinstance(v, bool):
        return int(v)
    return v


def tsv(rows):
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    for row in rows:
        writer.writerow([cell(v) for v in row])
    return buf.getvalue().encode("utf-8-sig")


def branches(s):
    yield [
        "clade",
        "parent",
        "label",
        "role",
        "unit",
        "age",
        "parent_age",
        "interval_type",
        "lower95",
        "upper95",
        "increase",
        "decrease",
        "visible_incoming_edge",
        "hypotheses",
        "zero_verified_from_changes",
        "selected_family",
        "copy_change",
        "copies_at_node",
    ]
    for b in s.branches:
        node = s.tree.bykey[b["key"]]
        yield [
            node.key,
            node.parent.key if node.parent else None,
            node.name,
            b["role"],
            s.tree.unit,
            b["age"],
            b["parent_age"],
            b["ci"],
            *(b["interval"] or ("", "")),
            *(b["counts"] or ("", "")),
            b["visible"],
            "|".join(e["name"] for e in s.events if e["branch"] == node.key),
            b["verified_zero"],
            s.view.family,
            b["change"],
            b["copies"],
        ]


def tree_layout(s):
    """Report scope and original edge keys separately from presentation order."""
    from .branch_rows import ordered

    yield ["clade", "display_code", "tip_row", "displayed_children", "flipped", "order", "root", "branch_row"]
    lanes = {n: i for i, n in enumerate(ordered(s), 1)} if s.view.tree_details else {}
    positions = {t: i for i, t in enumerate(s.tip_order, 1)}
    for n in s.root.walk():
        yield [
            n.key,
            s.node_codes.get(n.key),
            positions.get(n.name) if not n.children else None,
            json.dumps([c.key for c in s.children.get(n, [])], ensure_ascii=False),
            n.key in s.view.tree_flips,
            s.view.tree_order,
            n is s.root,
            lanes.get(n),
        ]


def hypotheses(s):
    yield [
        "id",
        "hypothesis",
        "status",
        "clade",
        "age_Ma",
        "self_comparison",
        "Ks_min",
        "Ks_max",
        "mode",
        "in_window",
        "total",
        "matching_blocks",
        "visible",
        "support_note",
    ]
    for e in s.events:
        stats = e["evidence_stats"] or {}
        yield [
            e["name"],
            e["kind"],
            e["status"],
            e["branch"],
            e["age"],
            e["source"],
            *(e["interval"] or ("", "")),
            *(stats.get(k) for k in ("mode", "hits", "total", "blocks")),
            e["visible"],
            e["evidence"],
        ]


def blocks(s):
    yield [
        "comparison",
        "role",
        "id",
        "chr1",
        "start1",
        "end1",
        "chr2",
        "start2",
        "end2",
        "n",
        "pvalue",
        "median_Ks",
        "anchors_with_positions",
        "matched_window",
        "selected",
        "filter_p_max",
        "reciprocal_count",
        "sampled_for_Ks",
    ]
    for name, sample in s.samples.items():
        for b in sample.blocks.values():
            yield [
                name,
                sample.role,
                b.id,
                b.c1,
                b.a,
                b.b,
                b.c2,
                b.c,
                b.d,
                b.n,
                b.p,
                b.ks,
                len(b.anchors),
                b.id in sample.hit if s.view.window else None,
                s.view.comparison == name and s.view.block == b.id,
                b.filter_p,
                len(b.reciprocals),
                b.id in sample.pair.sampled if sample.pair.sampled is not None else None,
            ]


def mirrors(s):
    yield ["comparison", "representative", "original_p", "reciprocal", "reciprocal_p", "filter_p_max", "retained"]
    for name, sample in s.samples.items():
        for b in sample.pair.blocks:
            for ident, p in b.reciprocals:
                yield [name, b.id, b.p, ident, p, b.filter_p, b.id in sample.blocks]


def ks_rows(s):
    yield [
        "comparison",
        "role",
        "unit",
        "estimator",
        "block",
        "gene1",
        "gene2",
        "chr1",
        "order1",
        "chr2",
        "order2",
        "Ks",
    ]
    for name, sample in s.samples.items():
        for block, a, pair, val in sample.samples:
            b = sample.blocks[block] if block else None
            yield [
                name,
                sample.role,
                sample.mode,
                sample.pair.method,
                block,
                *((a.g1, a.g2) if a else pair or ("", "")),
                b.c1 if b else None,
                a.x if a else None,
                b.c2 if b else None,
                a.y if a else None,
                val,
            ]


def peak_rows(s):
    yield [
        "comparison",
        "role",
        "unit",
        "bandwidth",
        "mode_Ks",
        "density",
        "window_low",
        "window_high",
        "n_in_window",
        "n_total",
        "match_075h",
        "match_125h",
        "persistent",
    ]
    for name, sample in s.samples.items():
        for p in sample.fit["peaks"]:
            yield [
                name,
                sample.role,
                sample.mode,
                s.view.bandwidth,
                p["ks"],
                p["height"],
                *p["interval"],
                p["count"],
                sample.fit["n"],
                *p["neighbours"],
                p["persistent"],
            ]


def tracks(s):
    yield ["taxon", "unit", "chr", "start", "end", "group", "class", "order"]
    for t, chrs in s.study.tracks.items():
        for c, values in chrs.items():
            for a in values:
                yield [t, s.study.units[t], c, a.start, a.end, a.group, a.weight, a.secondary]


def metrics(s):
    return dict(
        tips=len(s.study.taxa),
        counts=len(s.study.cafe),
        tracks=len(s.study.tracks),
        **({"topology": s.topology.metrics} if s.topology else {}),
        **({"age_contrasts": [s.ages.matched, s.ages.testable, s.ages.separate]} if s.ages else {}),
        **({"refit": s.study.refit.metrics} if s.study.refit else {}),
        **({"concordance": s.study.concordance.metrics} if s.study.concordance else {}),
        **({"copy_trees": s.study.forest.info()} if s.study.forest else {}),
        **(
            {"observed": dict(kind=s.copies.data.kind, stats=s.copies.stats, matched=len(s.copies.matches))}
            if s.study.project.orthogroups
            else {}
        ),
        series={
            name: dict(
                anchors=a.anchors,
                blocks=len(a.blocks),
                n=a.fit["n"],
                missing=a.missing,
                over=a.fit["over"],
                median=a.fit["median"],
                repeats=a.repeats,
            )
            for name, a in s.samples.items()
        },
        events={ev["name"]: ev["evidence_stats"] for ev in s.events},
    )


def make_manifest(s):
    from .reference import ATLAS, CITATION
    data = s.study
    aliases = {key: f"input_{i:03d}.txt" for i, key in enumerate(data.sources, 1)}
    return dict(
        schema=FORMAT,
        version=__version__,
        simulated=data.demo,
        **({"study": ATLAS if data.atlas else CITATION} if data.atlas or data.public_study else {}),
        project=remap(data.project, aliases),
        view=s.view.model_dump(mode="json"),
        sources={aliases[k]: dict(filename=v.name, sha256=digest(v.data)) for k, v in data.sources.items()},
        checks=metrics(s),
    ), aliases


def load_manifest(manifest, read, *, progress=None):
    is_family = manifest.get("schema") == "phytoflow.family-results/1"
    check(is_family or manifest.get("schema") == FORMAT, "需要进化项目 ZIP / Expected an evolution project.")
    check(isinstance(manifest.get("simulated"), bool), "Missing simulation flag.")
    proj = Project.model_validate(manifest.get("project"))
    view = View.model_validate(manifest.get("view"))
    slots = manifest.get("sources")
    check(
        isinstance(slots, dict) and 0 < len(slots) <= 300 and set(proj.references()) == slots.keys(),
        "来源清单不一致 / Check source manifest.",
    )
    sources, total = {}, 0
    for name, entry in slots.items():
        if progress:
            progress("inputs", len(sources) + 1, len(slots))
        check(
            re.fullmatch(r"input_[0-9]{3}\.txt", name)
            and isinstance(entry, dict)
            and isinstance(entry.get("filename"), str),
            "Invalid input slot.",
        )
        raw = read(name)
        total += len(raw)
        check(0 < len(raw) <= MAX_SOURCE and total <= MAX_TOTAL, "Project too large.")
        check(digest(raw) == entry.get("sha256"), f"项目输入摘要不符 / SHA-256 mismatch: {name}")
        sources[name] = Source(entry["filename"], raw)
    s = Study(proj, sources, demo=manifest["simulated"], progress=progress).analyse(view)
    if is_family:
        check(
            len(proj.pairs) > 0
            and len(s.study.receipts) == len(proj.pairs) == len(proj.receipts)
            and all(r.engine == "wgdi" for r in s.study.receipts)
            and {r.comparison for r in s.study.receipts} == set(s.samples)
            and all(
                (p.method == "blockinfo") == (s.samples[p.name].pair.source == "BlockInfo") for p in proj.pairs
            ),
            "批量结果缺少完整分析记录 / Missing family analysis receipts.",
        )
    else:
        check(manifest.get("checks") == metrics(s), "复算统计不一致 / Recomputed project checks differ.")
    return s


def restore(raw, *, family_only=False, volume=None, progress=None):
    if progress:
        progress("archive")
    with DataArchive(raw, 384 * MIB, MAX_ENTRIES) as ar:
        data = ar.read("project.json", 2 * MIB)
        check(
            digest(data) == ar.read("project.sha256", 128).decode("ascii").strip(),
            "项目元数据校验失败 / Project metadata digest failed.",
        )
        manifest = json_object(data)
        if volume is not None:
            check(
                manifest.get("schema") == "phytoflow.family-results/1"
                and volume == f"PhytoFlow_Family_{digest(data)[:12]}.zip",
                "原始分卷名与清单摘要不符 / Volume name differs from the manifest digest.",
            )
        if family_only:
            check(
                manifest.get("schema") == "phytoflow.family-results/1" and manifest.get("simulated") is False,
                "请选择补算生成的 PhytoFlow_Family_*.zip / Select an extended WGDI family ZIP.",
            )
        return load_manifest(manifest, lambda k: ar.read("inputs/" + k, MAX_SOURCE), progress=progress)


def book_views(s):
    """Keep the primary Ks plot as well as every page of a requested omission check."""
    for k in s.available:
        active = s
        if k == "copies" and s.member_grid:
            active = copy(s)
            active.member_grid = None
            active.view = s.view.model_copy(update={"member_grid": None})
            yield active, k
            yield s, k
            continue
        if k == "rates" and s.rates.probe:
            for page in range(s.rates.probe.pages + 1):
                active = copy(s)
                active.view = s.view.model_copy(update={"rate_probe": bool(page), "rate_probe_page": page or 1})
                yield active, k
            continue
        if k == "projection" and s.view.paint_detail:
            active = copy(s)
            active.view = s.view.model_copy(update={"paint_detail": False})
            yield active, k
            yield s, k
            continue
        if k == "locations":
            from .locations import SEQUENCES

            for start in range(0, len(s.locations.chroms), SEQUENCES):
                active = copy(s)
                active.locations = copy(s.locations)
                active.locations.seq_page = start // SEQUENCES
                active.locations.visible = s.locations.chroms[start : start + SEQUENCES]
                yield active, k
            continue
        if k == "ks" and s.view.ks_prefix:
            active = copy(s)
            active.view = s.view.model_copy(update={"ks_prefix": 0})
            yield active, k
            yield s, k
            continue
        if k == "ks" and s.view.ks_omit:
            # Share all precomputed data. Never change a session's page during export.
            for page in range(s.omission.pages + 1):
                active = copy(s)
                active.view = s.view.model_copy(update={"ks_omit": bool(page), "ks_omit_page": page or 1})
                yield active, k
            continue
        if (k in ("circle", "dots") and not s.current.pair.blocks) or (k == "ks" and not s.current.fit["n"]):
            active = s.study.analyse(s.view.model_copy(update={"chart": k, "block": ""}))
        if k == "chromosomes" and s.view.focus not in s.study.tracks:
            active = s.study.analyse(s.view.model_copy(update={"chart": k, "focus": ""}))
        yield active, k


def print_file(s, dest, fmt):
    with MPL_RENDER_LOCK, print_style():
        if fmt == "book":
            with PdfPages(dest, metadata={"Title": "PhytoFlow · Genome evolution"}) as book:
                for active, k in book_views(s):
                    fig = draw(active, k).figure()
                    book.savefig(fig)
                    fig.clear()
        else:
            fig = draw(s).figure()
            fig.savefig(dest, format=fmt, dpi=300)
            fig.clear()


README = """PhytoFlow · Genome evolution

Open the original ZIP in PhytoFlow's Genome evolution view to inspect or edit it.
Open results/review.html in a browser to see the offline snapshot and analysis
record. It can also be shared as a single file. Review identifiers, notes and
figure content first. An English record is available in results/methods.txt.
Inputs are included. Check permissions and privacy before sharing this project.
The desktop importer reads data only. It regenerates figures and checks core counts.
SHA-256 checks detect corruption. They are not a digital signature.

To reproduce the selected SVG and result tables without the app, unpack a trusted
copy, install requirements.txt in a clean Python 3.10+ environment, and run
    python -I reproduce.py
The destination reproduced/ must not exist. Run with --book for a multipage PDF.
Add --verify to compare all regenerated result files against results/ and the
original SHA-256 list in results.sha256.json. See reproduced/verification.json.
MCMC means, ESS, Rhat and Ks peak heights may vary by at most 1e-12 absolute or
relative. Positive peak heights (modes.tsv density and statistics.json
series.peaks.height) must also agree within 32 units in the last place of the
smaller value. Original precision is retained. Peak positions, counts, IDs,
review flags, other results and graphics require an exact match.
Use --exact to require byte identity throughout. Optional PDF books are excluded
from verification because fonts, rendering and PDF metadata can differ.
Use the versions in versions.json to closely match the original environment.
External genome analyses are not re-run. Supplied inputs are the starting point.

Branches are identified by sorted sets of tip IDs joined with |. Counts are the
numbers of families increasing and decreasing on the edge to that clade.
Missing counts are blank. Hidden edges remain in the branch table.
tree_layout.tsv preserves the displayed tip order and the node key for each code.
R denotes the displayed root. Rotations affect presentation only. In the
expanded layout, branch_row gives the interleaved order of tips and nodes.
Counts refer to the incoming branch of the labeled node. A displayed root
has no incoming change. Dates at nodes cannot date undated events.
If provided, CAFE5 count.tab is checked across each parent-child edge against
change.tab. Benjamini-Hochberg adjustment applies to all reconstructed family
tests before filtering. The adjusted family P is not a branch-level test.
Family tests can include reported zeros due to simulation resolution.
family_test_audit.tsv reports a sensitivity check raising only these zeros
to the smallest positive reported P in the same fit, then repeating BH. This
is a diagnostic only, not a corrected test or a bound on statistical error.
All original P values, BH adjustments and filters remain unchanged. Compare
screens under repeated runs before interpreting borderline or zero values.
When a rooting split was specified, rooted_topology.nwk contains topology only.
When a second CAFE fit is supplied, family_refit.tsv includes raw and paired
counts on shared edges only. A paired family must have the same ID and tip
counts in both reconstructions. A switch is a zero versus a nonzero change,
a reversal is a gain versus a loss and a magnitude difference is a change
of the same sign with different size. Each edge of B has both endpoints in A.
The default fit B is checked against the primary time tree. A second dated
tree can instead be assigned explicitly to fit B if the rooted topologies
match. Durations in the paired table refer to the corresponding time trees
in Ma when units are specified. Refit sampling, inference settings and dates
can each affect the result. Only the primary fit populates the main tree.
For the selected edge, refit_families.tsv includes the union of reconstructed
families with blanks for missing fits. The family tests are adjusted within
each fit before pairing. Verify original family definitions and run settings.
The original tree is preserved in inputs/. Branch lengths, ages, support values
and internal labels are not transferred to the new root.
With a comparison tree, topology.tsv reports unweighted Robinson-Foulds
distances on full and induced ingroup trees, both rooted and unrooted.
With gene trees, concordance.tsv and gene_tree_votes.tsv classify the
unrooted internal edges on the full tree. Decisive trees sample all four
incident groups. AB agrees with the reference, AC and AD are the two NNI
alternatives, other includes incompatible and unresolved relationships.
The two NNI labels may be swapped relative to IQ-TREE. Unnamed trees use
record order only. SH-aLRT/UFBoot labels refer to a matching ML split.
ancestry_models.tsv records user hypotheses by descendant set and group order.
Only the first line of each model carries its full clade and source. For WGDI
rank models, ancestry_coverage.tsv lists the distinct target sequence counts
and covered ranks per group. ancestry_spans.tsv lists each qualifying interval.
Each label must have one meaning across the input tables. For symbolic models,
ancestry_neighbors.tsv compares unordered neighboring labels on extant tracks,
including hidden controls. ancestry_links.tsv contains observed links once per
comparison. Coordinates are inclusive ranks in target order. Only contiguous,
single-label spans are eligible. A conflicting or too-short intervening label
always breaks a link. Empty ranks can bridge the specified maximum gap.
Projection can combine runs from different blocks. Use projection_boundaries.tsv
to inspect the separate, within-block crossing criterion. Neither analysis dates
a rearrangement or infers a new ancestral sequence.
Ks is unitless. Outgroup and between-species curves are references. No curve
is converted into a duplication, ploidy level or event date. Undated events
occupy the nominated branch. Dated events require an explicit source.
Tables contain all filtered comparisons and tracks including hidden controls.
The plotted overview may sample anchors or links, as disclosed in the legend.
TSV text beginning with a spreadsheet operator is prefixed with an apostrophe.
Original fields are preserved in inputs/. Reported medians use nonnegative
finite Ks. Kernel smoothing uses a zero-reflected binned Gaussian density, with
bandwidth in Ks units. The grid step is 3/512 constrained to [h/48,h/8] for
bandwidth h. The eight highest candidate maxima use 4% prominence relative to
the maximum density in the fixed Ks domain of 0–20, with separation at least h.
Display requires eight varying on-axis observations and three on axis within h
of a visible peak. The plot can clip the reported support window at either edge.
The estimator column is retained as supplied. A YN00 value of 99 can indicate
the PAML 4.9j distance ceiling and warrants review of the underlying alignment.
The support window is not a confidence interval. Local maxima at 0.75 and 1.25
times the bandwidth within one reference bandwidth test smoothing sensitivity.
The optional block-selection analysis compares the k largest anchor counts with a
fixed hash prefix after the minimum-length and P filters. Unselected blocks in
a sampling kit stay outside this pool. Missing Ks consumes a slot but does not
enter the hit fraction. Both curves use the inclusive Ks window and all valid
medians, even beyond the horizontal axis. Size ties use the same hash rank.
The tie range spans all nonempty valid-denominator subsets at the cutoff.
For a sampling kit the priority is its verified block hash. For other inputs,
use SHA-256 of the UTF-8 compact JSON array [left taxon,right taxon,block ID,
chromosome 1,start 1,end 1,chromosome 2,start 2,end 2] in input orientation,
with string IDs, integer gene ranks and no ASCII escapes for Unicode text.
Missing denominators are recorded separately. The order table identifies the
two prefixes. Neither curve is a confidence interval or an independent replicate.
For the optional chromosome omission analysis, each row drops observations touching
one focal sequence at either end. Each observation is counted once. Window shares
use all retained valid values. Only informative omissions with variation across
at least eight on-axis observations enter the detection denominator. Peak positions
refer to the highest reported mode in the original fixed window. Adjacent-bandwidth
checks can identify a nearby mode outside that window. The subsets overlap and
cannot be treated as independent replicates.
Branch contrasts use all tips and a shared, uncorrected Ks interval. Histograms are
normalized separately for display. Counts use all valid observations including those
beyond the axis. Reference depth is the number of distinct partner chromosomes whose
block spans cover a reference rank, irrespective of Ks. Multiple runs per species are
listed independently in the two columns. A blank is not zero. A matched pair of modes
does not establish a shared event.
Within-family tracing requires a named self comparison, root-HOG members
and a focal branch with an explicit self Ks window. For this event,
within_family_coverage.tsv reports the chosen source and missing data for
each taxon. Only self comparisons with the same Ks column are eligible.
Each unordered pair of distinct genes in the same taxon and family is
counted once across retained blocks. A sampled block takes precedence over
an unsampled one. Repeated links contribute to the block count only.
within_family_counts.tsv includes every input family. Each descendant or
control with at least one pair inside the closed window contributes one
vote for that family. A missing CAFE_change denotes no verified estimate
on this branch. within_family_pairs.tsv distinguishes unsampled links from
unsuccessful estimates and values outside the window. The shared window is
uncorrected for lineage rates. Different taxa may have unrelated paralogs
in one family. Neither shared hits nor CAFE gains assign these genes to an
ancestral event. Check gene trees, neighboring anchors and orthology.

Gene-copy trees are distinct from the single-copy concordance input.
copy_tree_members.tsv maps the supplied leaves to N0 members in their
parent OG. One OG may include more than one root HOG. Every test uses
the supplied tree including non-focal members, even in a folded view.
copy_tree_families.tsv contains all represented HOGs, including untested
ones, and records the active filter separately. A tested HOG contains all
of its expected members, every target taxon and at least one taxon outside
the chosen non-root internal species clade. The tree needs enough tips
for two per side. Missing or partial records are not counted as failures.
copy_tree_groups.tsv gives exact gene sets on either side of an unrooted
internal edge with one copy per target species and no extra leaves. Two
root segments representing the same split count once. Exclude an edge
only if all its segments explicitly have length zero. Labels remain raw.
Different names or counts of groups alone cannot identify matching sets.
copy_tree_links.tsv reports all pairwise comparisons for the current HOG.
Only direct named structural anchors in retained blocks count (no Ks
filter). We separate unavailable comparisons, absent context, coordinate
conflicts and pairs seen but unlinked. One representative block is chosen
by decreasing size, then comparison and block ID. A fully linked group
requires every cross pair. For paired trees the family total includes only
fully linked groups with identical members in both. The two trees may be
dependent. Split counts alone cannot identify orthologs, losses or WGD.

copy_tree_cohort.tsv records intersections with the copy-number selection
and an optional same-clade self Ks screen before group filters and text
search. Each required taxon needs at least two copies. The every screen
requires at least one in-window pair in each target taxon. Complete means
every distinct pair among all copies in each target taxon is a hit, even
when only a subset of pairs is anchored. Unscored pairs never count as hits.
Neither positive screen proves the absence or cause of a duplication.
The group minimum applies to the multiple, shared and anchored filters.
When explicitly enabled, copy_tree_support.tsv audits the selected method
on each observed group. Exactly one edge label with two percentages in
SH-aLRT/UFBoot order is required. The joint filter counts fully linked
groups (shared when paired) meeting both user cutoffs. The cohort table
then includes all HOG statuses, even for HOGs without groups. Too few
eligible groups is ineligible. If uncertain labels could change a failing
decision, status is unknown. These are exploratory sensitivity checks,
not a calibrated duplication test. No labels are interpreted by default.
copy_limits.tsv lists inclusive limits for all taxa when any limit is set.
Blank bounds impose no restriction. The taxon IDs stay fixed across changes
of the project outgroups. Hiding a row does not change the filtered table.

family_anchor_grid.tsv is exported with the anchor matrix in Copy numbers.
It covers the current tile (up to 12 rows by 12 columns) of one N0 family,
including outgroups. Indices start at one in input column and member order.
Each unordered pair occurs once per eligible named comparison. A blank
comparison with state unavailable means there was no usable ID input.
Only direct retained pairs are counted. Filtered pairs were present before
the block size and P filters. Apart requires both members in retained blocks
of the same comparison. Context indicates insufficient observations.
Conflicting ID to position assignments preclude a link. Counts before and
after filtering use canonical blocks, with reciprocal duplicates removed.
The representative favors a valid pair Ks, then sampling eligibility,
more anchors and finally lexical block ID. Multiple inputs remain separate
and tile_Ks is blank in that case. No substitution-rate adjustment is made.

family_anchor_matchings.tsv covers eligible named comparisons of two
species with equal counts (2 to 12 members each) across the full HOG.
Each one-to-one permutation must use only direct anchors in one comparison.
The table counts complete permutations before and after filtering, and the
number containing each pair. Obligate means present in every retained
permutation when at least one remains. Counts describe identifiability
under these constraints. They cannot establish orthology or loss.

within_family_controls.tsv partitions families for the chosen control set.
The all_descendants_hit column includes every family with a hit in each tip
of the focal clade. The remaining columns report the active scope, CAFE
change and name search, before and after the control filter. Control taxa
are marked in within_family_coverage.tsv, including unavailable sources.
hit_controls counts all non-descendants with hits. control_hits counts only
the selected controls. In the counts table the control_* fields count taxa,
not pairs. control_class follows this priority:
  hit          at least one selected tip has a scored pair in the interval
  complete     no hit, at least one score per tip and every retained pair scored
  incomplete   no hit, each tip scored at least once, some retained scores missing
  some         no hit, only some tips have any score
  none         no scores but at least one tip has two or more members
  few          all tips have fewer than two members
  unavailable  empty control set or invalid selection
These are descriptive checks on retained within-family anchors. Complete
scores do not imply complete annotation, homology or absence of a duplication.

Outgroup comparisons use separate rank denominators for each reference. Supplied
gene counts (lens), lengths borrowed from another comparison (shared) and maxima
of the observed positions (observed) have different meanings. Conflicting
reference lengths and absent runs have no coverage value. Check assembly versions.
For hash-sampled Ks, blocks.tsv distinguishes unsampled blocks (0) from
blocks selected for Ks (1). Blank means no sampling manifest. Nonselected
blocks still contribute to structural analyses. Only selected blocks are
eligible for Ks, even where an anchor occurs in both sets. The hashes in the
sample manifest are checked against the unfiltered population and Ks table.
Reference painting uses filtered block spans in chromosome mode. In group mode
only anchor runs within one reference interval count. The algorithm sorts by
target rank within each block. It breaks runs at repeated ranks on either axis,
unannotated anchors, segment boundaries, direction changes or rank steps above
paint_gap on either axis. Runs must reach paint_min anchors. There is no extension
beyond the first and last supporting anchors. Direction is relative to the extant
reference. The Ks in projection_runs.tsv belongs to the entire parent block.
In projection_qc.tsv, observed = collisions + unmapped + short + retained anchors.
no_anchors counts excluded blocks lacking paired ranks. Unique groups are exported
as an optional multi-species track in target gene order only for taxa with a
single comparison. Ranks receiving multiple group labels or none are omitted
from that track, but retained in projection.tsv. Check for shared ancestry
independently. Neither mode assigns subgenomes or fills gaps by extrapolation.
For an optional atlas Ks column, tree_ks.tsv records the named hypothesis,
window, estimator, eligible self runs and selected run per taxon. Missing runs
and empty selections have no hit count. Row heights are normalized within
96-bin histograms, with a common horizontal axis. Hits and their denominators
include values beyond this axis. Raw Ks windows are uncorrected for rates.
projection_boundaries.tsv lists consecutive, differently labeled intervals
on each reference chromosome, in track order. A qualifying crossing requires
one run on each side in a single retained block with immediately consecutive
anchors in target order. Both rank steps must pass paint_gap, including the
step across the boundary. A source gap too wide to bridge is marked ineligible.
Flanks and anchors are reported in target order. The spanning block count is
repeated for each supporting row and must not be summed. Zero support is not
evidence of loss. Block P values are unadjusted. Absence of an input comparison
cannot establish an evolutionary change.
projection_boundary_gaps.tsv reports a separate sensitivity check. It permits
intervening anchors only in the unlabeled gap between two adjacent reference
intervals, provided all ranks are unique, monotone and the full step between
the flanking anchors remains within the same limits. These observations are
never added to the direct count. The intervening anchors remain unlabeled.
The overview tree in this panel is topology only. All taxa remain visible as controls.
The projection TSV contains every interval, independent of chromosome highlighting.
In a projected atlas, Seq. refers to input sequences, possibly scaffolds.
Color averages in dense display bins retain all underlying spans in the TSV.
Repeated comparisons stay separate in the full projection.
When the two original MCMCTree traces are included, the desktop also computes
rank-normalized folded split R-hat, bulk and tail ESS for node times (Vehtari et al.
2021). Chain means use input units. Time parameter names follow the trace header,
not the plot's node numbers. A review flag indicates unavailable metrics, R-hat
above 1.01 or either ESS below 400. Identical time matrices warrant separate review.
Diagnostics use the requested generation grid, excluding a possible extra initial
generation 1. The worker reports a separate classic split R-hat screen at 1.05.
When present, the verified numbered PAML species tree links node parameters
to clades. A blank clade indicates no mapping. Optional prior-only chains use
usedata=0. See node_time_intervals.tsv for medians and central 95% intervals
of individual traces, in Ma when a scale is supplied. These equal-tailed
intervals are separate from the interval annotations in the input tree file.
When a second time tree is provided, age_comparison.tsv matches exact sets of
descendants before any display pruning. Clock B and clock A are independently
scaled to Ma. Differences are B minus A. Interval overlap is descriptive.
event_sensitivity.tsv compares both endpoints of each nominated edge. A date
cannot be transferred where the clade or parent differs. B_ files refer to
the second clock only. The main CAFE5 layer refers to tree A. A comparison
fit can explicitly use tree B as recorded in family_refit.tsv.
For self comparisons the reciprocal audit table retains the observed directional
P-values. A filter below 1 requires every reported direction to have a value at
or below the cutoff. The maximum is a filter statistic, not a combined P-value.
Local synteny uses direct anchors and one-based ranks. Check shared annotations.
The longest block represents repeated links. The table includes all matching
blocks, even outside the visible page. Gaps do not prove gene loss.
Rate rows refer to the MRCA of the focal and sister taxon. Local outgroups may
also belong to the project ingroup. On supplied ortholog modes, the three-point
estimate is AB + AO - BO, with independent-error SD. The ksrates_sd column
also gives the upstream sqrt(2) times the focal-branch SD. The native ksrates tables
use their reported estimates. Review negative distances and inconsistent rows.
With an ortholog_ks.tsv marker panel, marker_modes.tsv lists per-pair NG86
modes. Silverman's bandwidth rule uses varying data in Ks 0–3 for each pair,
clipped to 0.01–0.20. The binned Gaussian curve reflects at zero. Compare h,
0.75 h, 1.25 h and 0.1. Bootstrap draws retain the fitted h.
Each of 400 bootstrap draws (PCG64 seed 731) uses the same resampled loci for
each pair before excluding missing distances. Check balanced coverage, orthology,
linkage and sampling bias. SD and draw percentiles describe variability
conditional on this panel. Sparse, constant or out-of-range pairs can yield NA.
Only NG86 self comparisons are available for this overlay.
For a matching self-Ks window, rate_order.tsv compares strict order against
adjusted divergence modes +/- 1 SD on the focal lineage. Opposite node indices
count steps from the focal leaf (zero) toward the root. Overlap includes touching
intervals. Flagged estimates are excluded from the order comparison. This
assumes comparable estimators and monotone divergence on the focal scale.
No branch or duplication is inferred by this descriptive check.
With matched marker draws, rate_draws.tsv retains each eligible trio and
its three component modes per draw. Draw numbers are paired across the
entire panel. For the selected self window, rate_probe.tsv assesses each
edge again using point modes per draw, separately from the +/-1 SD check.
An omission removes all trios using that species as local outgroup only.
The tree, positions of other trios, self runs and window stay fixed.
Each draw must be complete and decompose into nonnegative lengths across
all retained trios. A run with no eligible trios contributes no valid draws.
A contrary strict order at any sampled node is a conflict. A bracket requires
all child modes below and all parent modes above the window without conflict.
Overlap or missing bounds otherwise leave a draw open. Changed counts and
the 3 x 3 transition matrix use only jointly valid draws. The frequencies
describe sensitivity conditional on this marker set. They are not support
probabilities, independent replicates, a ploidy call or a molecular date.
Observed counts use the complete imported matrix for filtering and export even
when outgroups are hidden. When derived from count.tab, the universe is only
the reconstructed families. An observed zero is not evidence of a loss.
location_taxa.tsv lists the selected branch, matched N0 members and placement
coverage across all taxa. Long branch keys use the SHA-256 of the UTF-8 leaf set.
For the selected taxon, location_windows.tsv counts members per gene-rank bin.
location_members.tsv includes all mapped members that pass the family gate.
The interactive TSV command exports the filtered list instead. Locations use
coordinate tables when present and otherwise only gene IDs in structural anchors.
Each plotted gene is counted once. Neither family change nor an absent link
identifies a specific duplication or loss at that position.
Overlay curves only for comparable sequence sets and Ks estimators.
Review these exploratory visualizations independently of statistical inference.
"""

REPRODUCE = '''"""Independent replay for a trusted, extracted PhytoFlow evolution project."""
import argparse
import sys
from pathlib import Path
base = Path(__file__).resolve().parent
sys.path.insert(0, str(base / "runtime"))
from phytoflow.core.archive_data import digest, json_object
from phytoflow.evolution import report, replay_audit
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--book", action="store_true", help="Also render a PDF book")
parser.add_argument("--verify", action="store_true", help="Compare regenerated result files to the original snapshot")
parser.add_argument("--exact", action="store_true", help="Verify without numerical tolerance")
args = parser.parse_args()
data = (base / "project.json").read_bytes()
if digest(data) != (base / "project.sha256").read_text().strip():
    raise SystemExit("Project digest mismatch")
s = report.load_manifest(json_object(data), lambda name: (base / "inputs" / name).read_bytes())
out = base / "reproduced"
out.mkdir()
names = []
for name, content in report.results(s):
    (out / name).write_bytes(content)
    names.append(name)
if args.verify or args.exact:
    audit = replay_audit.verify(base, out, names, strict=args.exact)
    (out / "verification.json").write_bytes(report.encode(audit))
    print("Verified", audit["exact"], "exact and", audit["numeric"], "numeric matches out of", audit["total"])
    if not audit["passed"]:
        raise SystemExit("Differences found. See reproduced/verification.json")
if args.book:
    report.print_file(s, out / "Evolution.pdf", "book")
print("PASS", len(names), "reproduced result files")
'''


def results(s):
    svg = draw(s).svg().encode()
    yield "current.svg", svg
    yield "review.html", review.render(s, svg)
    yield "methods.txt", review.methods(s).encode()
    if s.tree:
        yield "tree_layout.tsv", tsv(tree_layout(s))
    if s.study.rooted:
        yield "rooted_topology.nwk", s.study.rooted
    if s.topology:
        yield "topology.tsv", tsv(s.topology.records())
        if s.study.alt_rooted:
            yield "comparison_rooted.nwk", s.study.alt_rooted
    if s.ages:
        other = s.study.reference_clock
        yield "age_comparison.tsv", tsv(s.ages.records())
        yield "event_sensitivity.tsv", tsv(s.ages.event_records())
        if other.receipts:
            yield "B_analysis.json", encode(other.receipts[0].model_dump())
        if other.diagnostics:
            from .mcmc import study_intervals

            yield "B_mcmc_diagnostics.tsv", tsv(other.diagnostics.records())
            yield "B_node_time_intervals.tsv", tsv(study_intervals(other))
            if other.prior:
                yield "B_prior_diagnostics.tsv", tsv(other.prior.records())
    if s.study.concordance:
        yield "concordance.tsv", tsv(s.study.concordance.records())
        yield "gene_tree_votes.tsv", tsv(s.study.concordance.vote_rows())
    if s.study.genome_index:
        places = s.locations
        yield "location_taxa.tsv", tsv(places.coverage())
        yield "location_windows.tsv", tsv(places.windows())
        if len(places.slice[places.q.species]) <= 100000:
            yield "location_members.tsv", tsv(places.records())
        else:
            yield (
                "location_members_omitted.txt",
                b"Over 100,000 records. Select all members and export the Locations TSV.",
            )
    if s.study.refit:
        d = s.study.refit
        yield "family_refit.tsv", tsv(d.records())
        if d.screen:
            yield "paired_family_tests.tsv", tsv(d.test_records())
        if d.receipt:
            yield "refit_analysis.json", encode(d.receipt.model_dump())
        if d.a_count + d.b_count - d.common <= 100000:
            yield "refit_families.tsv", tsv(d.family_records(s.view.refit.branch))
        else:
            yield "refit_families_omitted.txt", b"Export TSV from the CAFE5 refit tab for the selected branch.\n"
    if s.study.receipts:
        yield "analyses.json", encode({"runs": [r.model_dump() for r in s.study.receipts]})
        if any(r.calibrations for r in s.study.receipts):
            yield (
                "calibrations.tsv",
                tsv(
                    [
                        ["clade", "lower_Ma", "upper_Ma", "Ma_per_unit", "source"],
                        *(
                            [a.clade, a.lower, a.upper, r.stats["ma_per_unit"], a.source]
                            for r in s.study.receipts
                            for a in r.calibrations
                        ),
                    ]
                ),
            )
    if s.depth:
        yield "depth.tsv", tsv(s.depth.records())
        yield "projection.tsv", tsv(s.projection.records())
        if s.projection.named:
            yield "projection_runs.tsv", tsv(s.projection.chain_records())
            yield "projection_qc.tsv", tsv(s.projection.qc_records())
            yield "projection_boundaries.tsv", tsv(s.projection.junctions.records())
            yield "projection_boundary_gaps.tsv", tsv(s.projection.junctions.gap_records())
            from itertools import islice

            unique = list(islice(s.projection.unique_records(), 24002))
            if 1 < len(unique) <= 24001 and all(
                not r[0].startswith("#") and all(cell(x) == x and '"' not in str(x) for x in r) for r in unique
            ):
                yield "projected_groups.tsv", tsv(unique)
            else:
                yield (
                    "projected_groups_omitted.txt",
                    (
                        b"No eligible ranks, too many segments, or names unsafe for direct TSV reimport.\n"
                        b"Consult projection.tsv for the complete interval table.\n"
                    ),
                )
    if s.retention_pairs:
        d = s.retention
        if len(d.rows) <= 50000 and d.operations <= 500000:
            yield "reference_anchors.tsv", tsv(d.records())
        else:
            yield "reference_anchors_omitted.txt", b"Export the detailed TSV in the shared reference anchors tab.\n"
    if "locus" in s.available:
        yield "locus.tsv", tsv(s.locus.records())
    if s.rates:
        yield "rates.tsv", tsv(s.rates.records())
        yield "rate_order.tsv", tsv(s.rates.order_records(s.events))
        if s.rates.markers:
            from .paired_rates import component_records
            from .rate_probe import draw_records

            yield "marker_modes.tsv", tsv(component_records(s.study.rates))
            yield "rate_draws.tsv", tsv(draw_records(s.study.rates))
            if s.rates.probe:
                yield "rate_probe.tsv", tsv(s.rates.probe.records())
    if s.copies:
        if s.member_grid:
            yield "family_anchor_grid.tsv", tsv(s.member_grid.records())
            if s.member_grid.matchings:
                yield "family_anchor_matchings.tsv", tsv(s.member_grid.assignments.rows(s.member_grid))
        if s.copies.criteria:
            yield "copy_limits.tsv", tsv(s.copies.criteria_table())
        if len(s.copies.matches) * len(s.copies.data.names) <= 1_000_000:
            yield "observed_copies.tsv", tsv(s.copies.records())
        else:
            yield "observed_copies_omitted.txt", b"Over one million cells. Export TSV from the Copy numbers tab.\n"
    if s.contrast:
        yield "contrast.tsv", tsv(s.contrast.records())
    if s.tree_profiles:
        yield "tree_ks.tsv", tsv(s.tree_profiles.records())
    if s.copytree:
        yield "copy_tree_families.tsv", tsv(s.copytree.rows())
        yield "copy_tree_cohort.tsv", tsv(s.copytree.cohort_table())
        if s.copytree.q.support_method:
            yield "copy_tree_support.tsv", tsv(s.copytree.support.table())
        yield "copy_tree_members.tsv", tsv(s.copytree.member_table())
        yield "copy_tree_groups.tsv", tsv(s.copytree.groups_table())
        yield "copy_tree_links.tsv", tsv(s.copytree.pairs_table())
    if s.paralogs:
        yield "within_family_coverage.tsv", tsv(s.paralogs.coverage())
        yield "within_family_counts.tsv", tsv(s.paralogs.families())
        yield "within_family_controls.tsv", tsv(s.paralogs.control_table())
        if sum(m.get("within", 0) for m in s.paralogs.meta.values()) <= 100000:
            yield "within_family_pairs.tsv", tsv(s.paralogs.records())
        else:
            yield (
                "within_family_pairs_omitted.txt",
                b"Over 100,000 pairs. Select all families and export the pair TSV.",
            )
    if s.controls:
        yield "outgroups.tsv", tsv(s.controls.records())
    if s.study.diagnostics:
        yield "mcmc_diagnostics.tsv", tsv(s.study.diagnostics.records())
        if s.study.prior:
            yield "prior_diagnostics.tsv", tsv(s.study.prior.records())
        from .mcmc import intervals

        yield "node_time_intervals.tsv", tsv(intervals(s))
    if s.study.matrix.pvalues:
        m = s.study.matrix
        yield (
            "family_tests.tsv",
            tsv([["family", "family_p", "BH_adjusted_family_p"], *zip(m.ids, m.pvalues, m.adjusted)]),
        )
    screens = [
        (k, m.test_info)
        for k, m in (("A", s.study.matrix), ("B", s.study.refit.b if s.study.refit else None))
        if m and m.test_info
    ]
    if screens:
        yield "family_test_audit.tsv", tsv([["fit", *screens[0][1]], *([k, *q.values()] for k, q in screens)])
    if s.ancestry:
        yield "ancestry_models.tsv", tsv(s.ancestry.model_table())
        if any(not m.coverage for m in s.ancestry.models):
            yield "ancestry_neighbors.tsv", tsv(s.ancestry.table(False))
            yield "ancestry_links.tsv", tsv(s.ancestry.links())
        if any(m.coverage for m in s.ancestry.models):
            yield "ancestry_coverage.tsv", tsv(s.ancestry.table(True))
            yield "ancestry_spans.tsv", tsv(s.ancestry.links(True))
    for key, fn in [
        ("branches", branches),
        ("events", hypotheses),
        ("blocks", blocks),
        ("reciprocals", mirrors),
        ("modes", peak_rows),
        ("karyotypes", tracks),
    ]:
        yield key + ".tsv", tsv(fn(s))
    # Bound long-form exports. The original tables remain available under inputs/.
    if s.ks_series:
        yield (
            "ks_visibility.tsv",
            tsv(
                [
                    ["comparison", "valid", "active", "displayed"],
                    *([k, a.fit["n"], int(a is s.ks_active), int(a in s.ks_series)] for k, a in s.samples.items()),
                ]
            ),
        )
    if s.view.ks_omit:
        yield "ks_chromosome_omission.tsv", tsv(s.omission.records())
    if s.view.ks_prefix:
        yield "ks_block_selection.tsv", tsv(s.block_selection.records())
        yield "ks_block_order.tsv", tsv(s.block_selection.members())
    if sum(len(a.samples) for a in s.samples.values()) <= 250_000:
        yield "ks_samples.tsv", tsv(ks_rows(s))
    else:
        yield "ks_samples_omitted.txt", b"More than 250,000 samples. Export the full TSV in the Ks tab.\n"
    yield "statistics.json", encode(s.summary())


def save(s, folder, fmt):
    if fmt in {"ks-compare", "ks-all"}:
        from .ks_compare import save as compare

        return compare(s, folder, all_pairs=fmt == "ks-all")
    if fmt in ("tree-one", "tree-list"):
        from .copy_plan import kit

        return kit(s, folder, fmt == "tree-list")
    if fmt == "html":
        dest = folder / "Evolution_review.html"
        dest.write_bytes(review.render(s, draw(s).svg().encode()))
        return dest
    if fmt == "table":
        fn = {"ks": ks_rows, "dots": blocks, "circle": blocks, "chromosomes": tracks}.get(s.view.chart, branches)
        output = folder / ("Evolution_" + s.view.chart + ".tsv")
        if s.member_grid:
            output = folder / "Evolution_family_anchor_grid.tsv"
        if s.view.ks_omit:
            output = folder / "Evolution_ks_chromosome_omission.tsv"
        if s.view.ks_prefix:
            output = folder / "Evolution_ks_block_selection.tsv"
        if s.view.chart == "rates" and s.view.rate_probe:
            output = folder / "Evolution_rate_probe.tsv"
        with output.open("w", newline="", encoding="utf-8-sig") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            rows = (
                s.block_selection.records()
                if s.view.ks_prefix
                else s.omission.records()
                if s.view.ks_omit
                else s.ancestry.table()
                if s.view.chart == "ancestry"
                else s.copytree.rows(selected=True)
                if s.view.chart == "copytree"
                else s.paralogs.records(selected=True)
                if s.view.chart == "paralogs"
                else s.locations.records(selection=True)
                if s.view.chart == "locations"
                else s.study.refit.family_records(s.view.refit.branch)
                if s.view.chart == "refit"
                else s.depth.records()
                if s.view.chart == "depth"
                else s.retention.records()
                if s.view.chart == "retention"
                else s.locus.records()
                if s.view.chart == "locus"
                else s.member_grid.records()
                if s.member_grid
                else s.copies.records()
                if s.view.chart == "copies"
                else s.topology.records()
                if s.view.chart == "topology"
                else s.ages.records()
                if s.view.chart == "ages"
                else s.study.concordance.records()
                if s.view.chart == "concordance"
                else s.rates.probe.records()
                if s.view.chart == "rates" and s.view.rate_probe
                else s.rates.records()
                if s.view.chart == "rates"
                else (s.study.prior if s.view.prior_clock else s.study.diagnostics).records()
                if s.view.chart == "chains"
                else s.controls.records()
                if s.view.chart == "outgroups"
                else s.projection.junctions.combined()
                if s.view.chart == "projection" and s.view.paint_detail
                else s.projection.records()
                if s.view.chart == "projection"
                else s.contrast.records()
                if s.view.chart == "contrast"
                else fn(s)
            )
            writer.writerows([cell(v) for v in row] for row in rows)
        return output
    if fmt in {"pdf", "book", "png", "svg"}:
        dest = folder / ("Evolution_atlas_book.pdf" if fmt == "book" else f"Evolution_{s.view.chart}.{fmt}")
        if fmt == "svg":
            dest.write_bytes(draw(s).svg().encode())
        else:
            print_file(s, dest, fmt)
        return dest
    check(fmt == "zip", "Invalid format.")
    import matplotlib
    import numpy
    import pydantic
    import scipy

    manifest, aliases = make_manifest(s)
    payload = encode(manifest)
    check(len(payload) <= 2 * MIB, "Project metadata too large.")
    dest = folder / "PhytoFlow_Evolution.zip"
    base = (
        Path(sys._MEIPASS) / "evolution_sources"
        if getattr(sys, "frozen", False)
        else Path(__file__).resolve().parents[2]
    )
    with zipfile.ZipFile(dest, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("project.json", payload)
        z.writestr("project.sha256", digest(payload))
        z.writestr("README.txt", README)
        z.writestr("reproduce.py", REPRODUCE)
        z.writestr("requirements.txt", "matplotlib>=3.9\nnumpy>=1.26\nscipy>=1.13\npydantic>=2.8,<3\n")
        z.writestr(
            "versions.json",
            encode(
                {"python": sys.version, **{m.__name__: m.__version__ for m in (numpy, scipy, matplotlib, pydantic)}}
            ),
        )
        z.write(base / "LICENSE", "runtime/LICENSE")
        for k in RUNTIME:
            z.write(base / k, "runtime/" + k)
        assets = Path(sys._MEIPASS) if getattr(sys, "frozen", False) else base
        for k in RUNTIME_ASSETS:
            z.write(assets / k, "runtime/" + k)
        for k, name in aliases.items():
            z.writestr("inputs/" + name, s.study.sources[k].data)
        checks = {}
        for name, content in results(s):
            z.writestr("results/" + name, content)
            checks[name] = digest(content)
        z.writestr("results.sha256.json", encode(checks))
        check(
            len(z.infolist()) <= MAX_ENTRIES and sum(i.file_size for i in z.infolist()) <= 384 * MIB,
            "Project too large. Export tables separately.",
        )
    check(dest.stat().st_size <= MAX_PROJECT, "Project too large. Export tables separately.")
    return dest
