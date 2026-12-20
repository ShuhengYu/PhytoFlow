"""ID-aware coverage. Always count each target once per source and once across sources."""

from __future__ import annotations

import re
from collections import Counter, defaultdict

from .model import MAX_FEATURES, Study, identifier, ratio, require

BLANK = {"", "-", ".", "na", "n/a", "none", "null", "unannotated", "?"}
EMAPPER = {
    "seed_ortholog",
    "eggnog_ogs",
    "cog_category",
    "gos",
    "ec",
    "kegg_ko",
    "kegg_pathway",
    "kegg_module",
    "kegg_reaction",
    "kegg_rclass",
    "brite",
    "kegg_tc",
    "cazy",
    "bigg_reaction",
    "pfams",
}
IDS = {
    "id",
    "gene",
    "gene_id",
    "transcript",
    "transcript_id",
    "protein",
    "protein_id",
    "query",
    "query_name",
}


def _lookup(models):
    # Explicit model IDs take precedence over names; a non-unique alias is never expanded.
    entries = {}
    for kind, mapping in (("gene", models.genes), ("transcript", models.tx)):
        for key in mapping:
            dest = (kind, key)
            for name in models.alias.get(key, ()):
                entries[name] = dest if entries.get(name, dest) == dest else None
    for key in models.genes:
        entries[key] = ("gene", key)
    for key in models.tx:
        entries[key] = None if key in models.genes else ("transcript", key)
    return entries


GO_ROOTS = {"GO:0003674", "GO:0005575", "GO:0008150"}


def _only_roots(value):
    """GO roots represent unspecified processes, components or functions."""
    if not value.upper().startswith("GO:"):
        return False
    terms = {item for item in re.split(r"[\s;,|]+", value.upper()) if item}
    return terms <= GO_ROOTS


def _assignments(study):
    header = None
    n = 0
    for i, line in study.lines("functions"):
        if line.startswith("#") and not line.lower().startswith(
            ("#query\t", "#query_name\t")
        ):
            continue
        cells = [item.strip() for item in line.split("\t")]
        if header is None:
            header = [s.lstrip("#").lower() for s in cells]
            require(
                1 < len(header) <= 256
                and header[0] in IDS
                and len(header) == len(set(header)),
                "Use ID, database, term or an ID × sources TSV / 功能表首列应为 ID，其后各列是数据库",
            )
            long = header[1] in ("database", "db", "source", "library")
            egg = "seed_ortholog" in header and header[0].startswith("query")
            if long:
                require(
                    len(header) in (2, 3),
                    "Use ID, database and optional term / 逐行格式只需 ID、数据库和可选词条",
                )
                names = {}
            else:
                names = {
                    j: identifier(cells[j])
                    for j in range(1, len(header))
                    if not egg or header[j] in EMAPPER
                }
                require(names, "No assignment columns / 未识别到功能列")
                yield 0, "", list(names.values()), []
            continue
        require(
            len(cells) == len(header),
            f"functions · {i} · Wrong column count / 列数不符",
        )
        n += 1
        require(n <= MAX_FEATURES, "Too many function rows / 功能行过多")
        key = identifier(cells[0])
        if long:
            source = identifier(cells[1])
            yield 0, "", [source], []
            pairs = [(source, cells[2] if len(cells) == 3 else "1")]
        else:
            pairs = [(source, cells[j]) for j, source in names.items()]
        sources, roots = [], []
        for name, value in pairs:
            if value.lower() not in BLANK:
                (roots if _only_roots(value) else sources).append(name)
        yield i, key, sources, roots
    require(n, "No function records / 功能表无记录")


def coverage(study: Study, models):
    matches = _lookup(models)
    genes, transcripts = defaultdict(set), defaultdict(set)
    sources = set()
    processed = aligned = total = direct = 0
    root_hits = defaultdict(set)
    root_cells = 0
    for line, key, names, roots in _assignments(study):
        if not line:
            sources.update(names)
            require(
                len(sources) <= 256 and "ALL (union)" not in sources,
                "Invalid database names / 数据库名称过多或冲突",
            )
            continue
        processed += 1
        root_cells += len(roots)
        entry = matches.get(key)
        if not entry:
            study.issue(
                "ambiguous_function_id" if key in matches else "unknown_function_id",
                line,
                key,
            )
            continue
        aligned += 1
        kind, target = entry
        direct += kind == "transcript"
        if roots:
            for gid in [target] if kind == "gene" else models.linked.get(target, ()):
                root_hits[gid].update(roots)
                total += len(roots)
        for source in names:
            if kind == "gene":
                genes[source].add(target)
                total += 1
            else:
                transcripts[source].add(target)
                parents = models.linked.get(target, ())
                genes[source].update(parents)
                total += 1 + len(parents)
        require(total <= 10_000_000, "Too many assignments / 匹配数量过多")
    require(aligned, "No function IDs matched / 功能表和注释没有可匹配的唯一 ID")
    gene_all = set().union(*genes.values())
    tx_all = set().union(*transcripts.values())
    if root_cells:
        study.table(
            "go_roots",
            "gene root_sources also_has_specific_hit",
            (
                (gid, " | ".join(sorted(parts)), int(gid in gene_all))
                for gid, parts in sorted(root_hits.items())
            ),
        )

    def row(label, gs, txs):
        return [
            label,
            len(gs),
            len(models.genes),
            ratio(len(gs), len(models.genes)),
            len(txs) if direct else None,
            len(models.tx),
            ratio(len(txs), len(models.tx)) if direct else None,
        ]

    overall = row("ALL (union)", gene_all, tx_all)
    split = [row(k, genes[k], transcripts[k]) for k in sorted(sources)]
    study.table(
        "functional_coverage",
        "source genes all_genes genes_pct direct_transcripts "
        "all_transcripts direct_transcripts_pct",
        [overall, *split],
    )
    # The leading letter preserves zero bits when opening TSV files in a spreadsheet.
    ordered = sorted(sources)
    signatures = Counter()
    models_per_type = Counter()
    hits_per_type = Counter()

    def gene_hits():
        for k in models.genes:
            feature = models.biotypes.get(k, "inferred")
            models_per_type[feature] += 1
            hits_per_type[feature] += k in gene_all
            bits = "S" + "".join("1" if k in genes[db] else "0" for db in ordered)
            signatures[bits] += 1
            assigned = " | ".join(
                db for bit, db in zip(bits[1:], ordered) if bit == "1"
            )
            yield (k, assigned, bits, feature)

    study.table("gene_hits", "gene sources_with_hit exact_id gene_type", gene_hits())
    total_genes = len(models.genes)
    tab = sorted(signatures.items(), key=lambda pair: (-pair[1], pair[0]))
    study.table(
        "functional_intersections",
        "exact_id sources genes all_genes genes_pct",
        (
            (signature, signature.count("1"), n, total_genes, ratio(n, total_genes))
            for signature, n in tab
        ),
    )
    by_type = [
        [key, hits_per_type[key], n, ratio(hits_per_type[key], n)]
        for key, n in models_per_type.most_common()
    ]
    study.table("functional_types", "gene_type hit_genes all_genes genes_pct", by_type)
    study.data["functions"] = {
        "matched_rows": aligned,
        "input_rows": processed,
        "unmatched_rows": processed - aligned,
        "union": overall,
        "combinations": len(signatures),
        "go_root_cells": root_cells,
        "go_root_only_genes": len(root_hits.keys() - gene_all),
        "protein_coding": next(
            (row for row in by_type if row[0] == "protein_coding"), None
        ),
        "sources": split,
    }
