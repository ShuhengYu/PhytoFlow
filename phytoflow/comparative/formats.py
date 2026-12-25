"""One registry for help, schema checks, preview, format downloads and draft loading."""
from __future__ import annotations

import csv
import math
import re

from . import dosage, pack
from .sequences import AA, DNA, codon_reason
from .tools import need
from phytoflow.evolution.worker import check_time_tree

from .contracts import MODULES, SCHEMA
from . import pan_inputs, pan_views, variant_inputs


def catalog():
    clips = pack.index()["examples"] if pack.available() else {}
    return [dict(spec, **clips.get(key, {})) for key, spec in SCHEMA.items()]


def example(key):
    need(key in SCHEMA, "Unknown format")
    data = pack.index()["examples"].get(key)
    need(data, "No pinned example for this format / 此格式没有预置案例")
    return pack.asset(data["file"], "formats")


def _required(v):
    need(v is not None, "Missing values are not counts / 原始计数不允许 NA")


def _table(spec, raw):
    if spec["kind"] in {"pan_prep_materials", "pan_gene_counts", "pan_isoform_audit", "syri_pairs", "syri_blocks"}:
        from .pan_prep_io import check_format
        return check_format(spec["kind"], raw)
    if spec["id"] in {"depth_bams", "depth_targets_bed", "depth_reference_bed"}:
        from .depth_extract import parse
        fields, rows = parse(spec["id"], raw)
        return len(rows), fields
    if spec["kind"] in {"gsea_ranks", "gsea_sets"}:
        from phytoflow.research.gsea import check_format
        return check_format(spec["kind"], raw)
    if spec["id"] in variant_inputs.FORMATS:
        return variant_inputs.check(spec["id"],raw)
    if spec["id"] in pan_views.VIEWS:
        rows=dosage.tsv(raw,spec["fields"],limit=200)
        header=list(rows[0])
        pan_views.validate(spec["id"],header,[list(r.values()) for r in rows])
        return len(rows),header
    if spec["id"] in pan_inputs.PAN_TABLES | pan_inputs.PROJECT_TABLES:
        header, rows = pan_inputs.parse(spec["id"], raw)
        return len(rows), header
    rows = dosage.tsv(raw, spec["fields"], limit=200000)
    header = list(rows[0])
    kind=spec["kind"]
    if spec["key"] and kind not in ("members","loci","depth","expression","linked_deg"):
        dosage.unique(rows,spec["key"])
    if kind in ("matrix_int", "expression_matrix", "pav"):
        need(header[0]==spec["fields"][0] and len(header)>=2, "First column is the ID. Add at least one value column.")
        for r in rows:
            dosage.identity(r,(header[0],))
            for h in header[1:]:
                v = r[h]
                if kind == "matrix_int":
                    need(re.fullmatch(r"\d+",v), "Nonnegative integer counts only / 须为非负整数，禁止使用 TPM 或 CPM 拟合")
                    _required(dosage.number(v, integer=True, minimum=0, maximum=2147483647))
                elif kind == "pav":
                    need(v in {"0", "1", "NA"}, "Supply 0, 1 or NA / 缺测标为 NA")
                else:
                    dosage.number(v,minimum=0)
    elif kind=="deg":
        for r in rows:
            dosage.identity(r,("gene_id",))
            dosage.number(r["log2FoldChange"])
            dosage.number(r["padj"],minimum=0,maximum=1)
    elif kind=="design":
        for r in rows:
            dosage.identity(r,("sample_id","condition"))
    elif kind=="orthologs":
        for r in rows:
            dosage.identity(r, ("locus_id","code","protein_id"))
            need(AA.fullmatch(r["protein"]) and DNA.fullmatch(r["cds"])
                 and codon_reason(r["cds"],r["protein"])=="eligible", "Unmatched protein and CDS")
    elif kind=="edges":
        for r in rows:
            dosage.identity(r,("Source","Target"))
            _required(dosage.number(r["Weight"], minimum=0))
    elif kind=="module":
        for r in rows:
            dosage.identity(r,("gene_id","module"))
            for h in ("GS","MM"):
                dosage.number(r[h],minimum=-1,maximum=1)
    elif kind in ("assembly","family"):
        for r in rows:
            dosage.identity(r,spec["key"])
            for h in (["length"] if kind=="assembly" else ["length_aa","pi","mw_kda"]):
                _required(dosage.number(r[h],minimum=0 if h in ("pi","mw_kda") else 1,integer=h.startswith("length")))
    elif kind=="linked_deg":
        dosage.calls(rows,[],dosage.Analysis())
    elif kind=="members":
        dosage.membership(rows)
    elif kind=="loci":
        dosage.loci(rows,10)
    elif kind=="depth":
        need({"depth_ratio","log2_ratio"} & set(header) or {"mean_depth","reference_depth"}<=set(header),
             "A depth ratio, log2 ratio or matched depth pair is required")
        dosage.depths(rows,dosage.Analysis())
    elif kind=="expression":
        dosage.expressions(rows,{})
    return len(rows),header


def check(key, raw, unit=None):
    need(key in SCHEMA and raw and len(raw.encode("utf-8"))<=48*1024**2, "Check format, file size and encoding")
    spec = SCHEMA[key]
    kind = spec["kind"]
    if spec["unit"] in ("counts","TPM","CPM"):
        need(unit==spec["unit"], "Explicit unit must match. Never fit TPM or CPM as counts / 标明单位且不得混用")
    lines=raw.lstrip("\ufeff").splitlines()
    header=spec["fields"]
    warnings=[]
    extra={}
    if key in {"asm_files", "asm_hifi_fastq"}:
        from phytoflow.assembly_pipe.inputs import check_format
        n, header = check_format(key, raw)
    elif kind=="hmm":
        need(lines and lines[0].startswith("HMMER3/") and lines.count("//")==1 and "amino" in raw
             and any(x.startswith("NAME ") for x in lines), "Expected one HMMER3 amino profile")
        n=1
    elif kind=="fasta":
        alphabet=DNA if spec["unit"]=="DNA" else AA
        names=set()
        sequence=False
        for line in lines:
            line=line.strip()
            if not line:
                continue
            if line.startswith(">"):
                ids=line[1:].split()
                need((not names or sequence) and ids and ids[0] not in names, "Empty or duplicate FASTA entry")
                names.add(ids[0])
                sequence=False
            else:
                need(names and alphabet.fullmatch(line.upper()), "Incorrect FASTA alphabet")
                sequence=True
        need(names and sequence,"Empty FASTA record")
        n=len(names)
    elif kind=="gff":
        n=0
        circular={}
        for i,line in enumerate(lines,1):
            if not line or line.startswith("#"):
                continue
            row=line.split("\t")
            need(len(row)==9 and row[3].isdigit() and row[4].isdigit() and min(int(row[3]),int(row[4]))>=1
                 and row[6] in {"+","-",".","?"} and row[7] in {".","0","1","2"}, "Expected 9 valid GFF3 fields")
            a,b=int(row[3]),int(row[4])
            if row[2]=="region" and re.search(r"(?:^|;)Is_circular=true(?:;|$)",row[8]):
                circular[row[0]]=b
            if a>b:
                need(row[0] in circular and row[2]=="mRNA" and row[6]=="?"
                     and re.search(r"(?:^|;)exception=[^;]*trans-splicing",row[8]), f"Inverted GFF3 interval L{i}")
                warnings.append(f"L{i} trans-splicing, retain original coordinates for review / 反式剪接坐标待复核")
            elif row[0] in circular and b>circular[row[0]]:
                warnings.append(f"L{i} circular coordinate beyond sequence length / 环状序列跨界")
            n+=1
        need(n,"No GFF3 features")
    elif kind=="newick":
        n=len(check_time_tree(raw))
    elif kind=="rna_design":
        from phytoflow.research.design_models import read_design
        try:
            header, samples = read_design(raw)
        except csv.Error as exc:
            raise ValueError("Invalid design quoting / 样本表引号格式错误") from exc
        n = len(samples)
        extra["conditions"] = sorted({r["condition"] for r in samples.values()})
    else:
        try:
            n,header=_table(spec,raw)
        except csv.Error as exc:
            raise ValueError("Invalid quoting in TSV") from exc
    return dict(id=key,records=n,fields=header,unit=spec["unit"],scope="format_only",
                warnings=warnings[:20],warning_count=len(warnings),preview=[s[:1200] for s in lines[:7]],**extra)


def validate_counts(matrix, design, unit):
    info=check("counts",matrix,unit)
    check("design",design)
    ids={r["sample_id"] for r in dosage.tsv(design)}
    need(set(info["fields"][1:])==ids, "Sample IDs must match count columns exactly / 样本设计与计数列不一致")
    return info
