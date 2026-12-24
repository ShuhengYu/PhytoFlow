"""One contract for the format checker, the pan workspace and local ZIP staging."""
from __future__ import annotations

import re

from .contracts import SCHEMA
from .dosage import identity, missing, number, tsv, unique
from .sequences import NAME
from .tools import need

PAN_TABLES = {"pan_features", "pan_terms", "pan_map"}
PROJECT_TABLES = {"absence_targets", "micro_targets", "micro_homology"}
LIMITS = {"pan_features":150000, "pan_terms":350000, "pan_map":200000,
          "absence_targets":500, "micro_targets":500, "micro_homology":1000000}
FEATURE = re.compile(r"[^\x00-\x1f=+@-][^\x00-\x1f]{0,79}")
ONTOLOGY = {"GO", "GO_MF", "GO_CC", "GO_BP", "KEGG"}


def parse(kind, text):
    spec = SCHEMA[kind]
    rows = tsv(text, spec["fields"], limit=LIMITS[kind])
    header = list(rows[0])
    key = list(spec["key"])
    if spec.get("id_fields"):
        need(header[0] in spec["id_fields"] and not set(header[1:]).intersection(spec["id_fields"]),
             "First column must be group_id or gene_id / 首列应为同源群或基因 ID")
        key = [header[0]]
    if kind == "pan_features":
        need(2 <= len(header) <= 25 and all(FEATURE.fullmatch(h) for h in header[1:]),
             "Supply 1–24 named numeric features / 需包含 1–24 项数值特征")
    else:
        declared = set(spec["fields"]) | set(spec.get("optional", [])) | set(key)
        need(not set(header) - declared, "Unexpected fields / 多余字段 " + ", ".join(sorted(set(header)-declared)))
    if kind == "pan_terms":
        key.append("term_id")
    unique(rows, key)
    meta = {}
    for i, row in enumerate(rows, 2):
        required = key if kind in ("pan_features","absence_targets") else set(spec["fields"]) | set(key)
        identity(row, required)
        need(all(len(v) <= 512 for v in row.values()), f"Overlong cell / 字段过长 L{i}")
        need(all(len(row[k])<=160 and not row[k].startswith(("=", "+", "-", "@")) for k in key),
             f"Invalid table key / 键不合法 L{i}")
        if kind == "pan_features":
            for name in header[1:]:
                lower = name.lower()
                integer = lower in {"length_bp","cds_bp","gene_length","cds_length","exon_count","exons"}
                value = number(row[name], integer=integer,
                               minimum=0 if integer or lower in {"expression_mean","ka_ks","kaks"} else -1e12,
                               maximum=1e12)
                row[name] = value
        elif kind == "pan_terms":
            term, ont = row["term_id"], row["ontology"]
            need(ont in ONTOLOGY and meta.setdefault(term,(ont,row["term_name"])) == (ont,row["term_name"]),
                 f"Conflicting term name or invalid ontology / 注释冲突或来源错误 L{i}")
            pattern = r"GO:\d{7}" if ont.startswith("GO") else r"(?:path:)?(?:[a-z]{2,5})?\d{5}"
            need(re.fullmatch(pattern,term), f"Check GO or KEGG ID / 核对条目 ID L{i}")
        elif kind in PROJECT_TABLES:
            need(NAME.fullmatch(row["code"]), f"Check code / 材料代码不合法 L{i}")
            if kind == "absence_targets":
                identity(row, ("query_id","subgenome"))
                need(re.fullmatch(r"[a-zA-Z0-9_.-]{1,128}",row["query_id"]), f"Invalid query ID L{i}")
                coords=[row[k] for k in ("seqid","start","end")]
                if not all(missing(v) for v in coords):
                    need(not any(missing(v) for v in coords) and
                         all(re.fullmatch(r"[1-9][0-9]{0,9}",n) for n in coords[1:]) and
                         int(coords[1]) <= int(coords[2]) <= 2_147_483_647,
                         f"Use a 1-based closed interval or three NA fields / 坐标不完整或越界 L{i}")
                if row.get("event") in {"independent_deletion","assay_absence","syntenic_deletion"}:
                    need(not missing(row.get("source")) and not missing(row.get("evidence")) and
                         not missing(row["seqid"]) and missing(row.get("gene_id")),
                         "Absence evidence requires coordinates, source and evidence, without an annotated gene / 可靠缺失须有区间、来源与证据，不可同时指定基因")
    return header, rows
