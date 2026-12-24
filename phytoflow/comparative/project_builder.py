"""Data-only, local project preview. Never starts a worker or creates a job."""
from __future__ import annotations

from collections import Counter, defaultdict
from contextlib import closing
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import zipfile
import zlib

from .locus_io import lines, read_genes, sequences
from .locus_search import interval, known
from .projects import stage
from .sequences import read_table
from .sv_association import Expression
from .sv_io import records
from .sv_regions import Index
from .tools import need
from .variant_inputs import load


def _paired(base, code, genes, targets):
    bounds = defaultdict(int)
    for g in genes.values():
        bounds[g["seqid"]] = max(bounds[g["seqid"]], g["end"])
    for t in targets:
        key = interval(t)
        if key:
            bounds[key[0]] = max(bounds[key[0]], key[2])
        if known(t.get("gene_id")):
            g = genes.get(t["gene_id"])
            need(g and (not key or (g["seqid"] == key[0] and g["start"] <= key[2] and g["end"] >= key[1])),
                 f"{code} · unknown gene or outside target / GFF3 中未找到基因或基因不在核查区间 {t['gene_id']}")
    for seqid, dna in sequences(base / (code + ".fna.gz")):
        need(bounds.pop(seqid, 0) <= len(dna),
             f"{code} · GFF3 or target outside FASTA / 基因或目标坐标越界 {seqid}")
    need(not bounds, f"{code} · missing FASTA sequence IDs / 参考序列缺少 " + ", ".join(sorted(bounds)[:4]))


def _loci(base, meta, task, warnings):
    by_code = defaultdict(list)
    homology = defaultdict(set)
    for t in read_table(base / "targets.tsv"):
        by_code[t["code"]].append(t)
    if task == "absence":
        queries = dict(sequences(base / "queries.faa", protein=True))
        need(set(queries) == {t["query_id"] for rows in by_code.values() for t in rows},
             "Query IDs must match targets / 蛋白与目标 ID 不一致")
        need(all(len(s) >= 15 and set(s) != {"X"} for s in queries.values()),
             "Use informative proteins ≥15 aa / 参考蛋白至少 15 aa 且须有可识别残基")
        if any(not interval(t) for rows in by_code.values() for t in rows):
            warnings.append("Whole-genome searches can be slow / 有目标未限定区间，将检索整个组装")
    else:
        for row in read_table(base / "homology.tsv"):
            homology[row["code"]].add(row["gene_id"])
        # Count cross-material matches without building the Cartesian product.
        seen = Counter()
        pairs = 0
        for rows in by_code.values():
            freq = Counter(t["family"] for t in rows)
            pairs += sum(n * seen[f] for f, n in freq.items())
            seen.update(freq)
        need(0 < pairs <= 25000, "Select shared families and ≤25,000 pairs / 请核对共同家族或缩小配对范围")
    for item in meta["species"]:
        code = item["code"]
        genes, _ = read_genes(base / (code + ".gff.gz"))
        if task == "micro":
            need({r["gene_id"] for r in by_code[code]} <= homology[code] <= genes.keys(),
                 f"{code} · targets need homology assignments, all IDs must exist in GFF3 / 请核对目标、同源表和 GFF3 的基因 ID")
        else:
            _paired(base, code, genes, by_code[code])
    return dict(materials=len(by_code), targets=sum(map(len, by_code.values())),
                **(dict(queries=len(queries)) if task == "absence" else dict(pairs=pairs)))


def _sv(base, meta, settings, warnings):
    annotation, = base.glob("annotation.gff3*")
    variants, = base.glob("variants.*")
    families = None
    if (base / "targets.tsv").is_file():
        families = {r["gene_id"]: r.get("family") for r in load(base, "targets.tsv", "sv_targets")}
    else:
        warnings.append("All annotated genes selected / 未指定目标，将使用所有注释基因")
    index = Index(annotation, families, settings, lambda: False)
    expr = Expression(base, index.genes, settings)
    info = {}
    kind = "sv_vcf" if ".vcf" in variants.name else "sv_bed"
    seen = set()
    preview = []
    # Close the compressed stream before the preview folder is removed on Windows,
    # even when an error inside the parser retains the generator's traceback.
    with closing(lines(variants)) as stream:
        for evt in records(stream, kind, info):
            if not seen:
                need(not info["assembly"] or info["assembly"] == meta["assembly"],
                     "VCF ##reference and assembly differ / VCF 参考与项目组装名称不一致")
                need(not info["samples"] or not expr.external_ids,
                     "Use only one genotype source / VCF 已有样本，不可再加基因型表")
                need(info["samples"] or not (settings["sv_min_dp"] or settings["sv_min_gq"]),
                     "DP/GQ filters require VCF genotypes / 深度或质量阈值需要 VCF 样本")
            seen.add(evt["variant_id"])
            if len(preview) < 10:
                preview.append([evt[k] for k in ("variant_id", "chrom", "start0", "end0", "svtype")])
            if not evt["reason"]:
                # Reuse the worker's sequence-region bounds without computing overlaps.
                next(index.query(evt["chrom"], evt["start0"], evt["end0"]), None)
                if evt["chrom2"]:
                    next(index.query(evt["chrom2"], evt["start2"], evt["start2"] + 1), None)
    need(expr.external_ids <= seen, "Unknown genotype variant ID / 基因型表含未知变异 ID")
    samples = set(info["samples"]) | expr.external_accessions
    if expr.samples:
        need(expr.samples & samples, "No shared expression and genotype accessions / 表达表与基因型无共同材料")
        if expr.samples - samples:
            warnings.append("Some expression accessions lack genotypes / 部分表达材料没有基因型")
    table = dict(name=variants.name, rows=len(seen), columns=["variant_id", "chrom", "start0", "end0", "svtype"],
                 values=preview)
    return dict(variants=len(seen), targets=len(index.genes), samples=len(samples)), table


def _table(path):
    values = []
    n = 0
    it = lines(path, 48 * 1024**2)
    columns = next(it, "").split("\t")
    for line in it:
        if line.strip():
            n += 1
            if n <= 10:
                values.append([v if len(v) <= 160 else v[:157] + "…" for v in line.split("\t")])
    return dict(name=path.name, rows=n, columns=columns, values=values)


def _inspect(work, upload, settings):
    task = settings["task"]
    need(task in {"absence", "micro", "haplotype", "sv"}, "Choose a locus project / 请选择位点项目")
    stage(work, task, upload, promoter_bp=settings["promoter_bp"])
    base = work / ("project" if task == "haplotype" else "inputs")
    meta = json.loads((base / "project.json").read_bytes())
    warnings = []
    tables = [_table(path) for path in sorted(base.glob("*.tsv"), key=lambda p: (p.name != "targets.tsv", p.name))]
    if task == "haplotype":
        selection = json.loads((work / "selection.json").read_bytes())
        if selection["mode"] == "genomic":
            for taxon in meta["species"]:
                code = taxon["code"]
                genes, _ = read_genes(base / (code + ".gff.gz"))
                _paired(base, code, genes, [])
        counts = dict(materials=len(meta["species"]), targets=len(selection["samples"]))
        excluded = Counter(s["coding_status"] for s in selection["samples"] if s["coding_status"] != "eligible")
        if excluded:
            reasons = ", ".join(f"{key} × {count}" for key, count in sorted(excluded.items()))
            warnings.append("Excluded coding entries / 以下编码序列不参与比对 · " + reasons)
        truncated = sum(s["upstream_status"] in {"truncated", "ambiguous"} for s in selection["samples"])
        if truncated:
            warnings.append(f"{truncated} incomplete upstream regions / 有 {truncated} 个上游区截短或含模糊碱基")
    elif task == "sv":
        counts, table = _sv(base, meta, settings, warnings)
        tables.append(table)
    else:
        counts = _loci(base, meta, task, warnings)
        meta = {k: meta[k] for k in ("format", "species")}
    return dict(task=task, project=meta, tables=tables, warnings=warnings, counts=counts)


def preview(root, settings, data):
    root.mkdir(mode=0o700, parents=True, exist_ok=True)
    with TemporaryDirectory(dir=root, prefix="preview-") as tmp:
        work = Path(tmp) / "inspect"
        work.mkdir()
        upload = Path(tmp) / "project.zip"
        upload.write_bytes(data)
        try:
            result = _inspect(work, upload, settings)
        except (EOFError, zipfile.BadZipFile, zlib.error, RuntimeError) as exc:
            raise ValueError("Invalid, encrypted or truncated project / 压缩文件无效、加密或不完整") from exc
    return dict(result, ready=True, bytes=len(data), sha256=hashlib.sha256(data).hexdigest())
