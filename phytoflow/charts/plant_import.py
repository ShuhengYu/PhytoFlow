"""Convert a Newick tree to the plain edge table used by replay and editing."""

import base64
import hashlib

import pandas as pd

from .io_parser import ParsedTable

TREE_SUFFIXES = (".nwk", ".newick", ".tree", ".treefile")
TREE_LIMIT = 2 * 1024 * 1024


def newick_table(filename, *, content_b64=None, content_text=None, raw=None, source="upload", meta=None):
    # The desktop importer uses the existing strict parser. Exported charts
    # replay from the converted edge table and never need a Newick parser.
    from phytoflow.evolution.tree import Newick

    if content_b64:
        if len(content_b64) > TREE_LIMIT * 1.4:
            raise ValueError("Newick exceeds 2 MiB.")
        raw = base64.b64decode(content_b64, validate=True)
    elif content_text:
        raw = content_text.encode("utf-8")
    if not raw or len(raw) > TREE_LIMIT:
        raise ValueError("Supply a single Newick tree of up to 2 MiB.")
    tree = Newick(raw)
    if len(tree.tips) > 120:
        raise ValueError("Please select a subtree with up to 120 tips.")
    lengths = [node.length for node in tree.nodes if node.parent]
    complete = all(v is not None for v in lengths)
    if not complete and any(v is not None for v in lengths):
        raise ValueError("枝长不完整 / Provide lengths on every edge or none.")
    if complete and any(v < 0 for v in lengths):
        raise ValueError("枝长须非负 / Negative branch length.")
    identifiers = {}
    taken = set(tree.tips)
    for i, node in enumerate(tree.nodes):
        name = node.name
        if node.children:
            name = f"__node_{i}"
            while name in taken:
                name = "_" + name
            taken.add(name)
        identifiers[node] = name
    records = []
    for node in tree.nodes:
        if not node.parent:
            continue
        record = {"parent": identifiers[node.parent], "child": identifiers[node]}
        if complete:
            record["length"] = str(node.length)
        record.update(group="", signal="", node_label=node.raw if node.children else "")
        records.append(record)
    details = dict(
        meta or {},
        newick_sha256=hashlib.sha256(raw).hexdigest(),
        tips=len(tree.tips),
        root_label=tree.root.raw,
        root_stem=tree.root.length,
    )
    return ParsedTable(
        pd.DataFrame(records), filename, "utf-8", "\\t", source_kind=source, source_meta=details
    )
