"""Portable assembly worker stages. Only fixed argument lists are executed."""
from __future__ import annotations

import csv
import gzip
import json
import re
import shutil
import sys
from collections import Counter
from pathlib import Path

if __package__:
    from phytoflow.comparative.tools import hash_file, need, save
else:
    from tools import hash_file, need, save

MIB = 1024**2
DNA = re.compile(rb"[ACGTNRYKMSWBDHV]+", re.I)


def _plain(source, dest):
    with (gzip.open if source.suffix == ".gz" else open)(source, "rb") as src, dest.open("xb") as out:
        shutil.copyfileobj(src, out, length=MIB)
    return dest


def _stats(lengths):
    need(lengths and min(lengths) > 0, "No valid primary contigs / 没有有效的主组装序列")
    total, running = sum(lengths), 0
    for n in sorted(lengths, reverse=True):
        running += n
        if running * 2 >= total:
            return dict(contigs=len(lengths), length=total, longest=max(lengths), n50=n)


def fasta_stats(sequence):
    lengths = {}
    key = None
    with sequence.open("rb") as stream:
        for line in stream:
            if line.startswith(b">"):
                key = line[1:].split()[0]
                need(key not in lengths, "Duplicate contig / 组装序列 ID 重复")
                lengths[key] = 0
            elif line.strip():
                need(key and DNA.fullmatch(line.strip()), "Invalid assembly DNA / 组装 DNA 格式错误")
                lengths[key] += len(line.strip())
    return _stats(list(lengths.values()))


def convert_gfa(graph, output):
    """Only primary sequence-bearing S records are contigs. P, A and L are not."""
    sizes, links = {}, 0
    with graph.open("rb") as stream, output.open("xb") as out:
        for line in stream:
            if line.startswith(b"L\t"):
                links += 1
                continue
            if not line.startswith(b"S\t"):
                continue
            fields = line.rstrip(b"\r\n").split(b"\t")
            need(len(fields) >= 3 and re.fullmatch(rb"[A-Za-z0-9_.:-]{1,200}", fields[1])
                 and fields[1] not in sizes and DNA.fullmatch(fields[2]),
                 "GFA segment empty, duplicated or lacks DNA / GFA 序列为空、重复或缺少碱基")
            name, seq = fields[1:3]
            lengths = [tag[5:] for tag in fields[3:] if tag.startswith(b"LN:i:")]
            need(not lengths or lengths == [str(len(seq)).encode()], "GFA length conflict / GFA 长度不一致")
            sizes[name] = len(seq)
            out.write(b">" + name + b"\n")
            for i in range(0, len(seq), 80):
                out.write(seq[i:i+80] + b"\n")
    stats = _stats(list(sizes.values()))
    need(stats == fasta_stats(output), "GFA and exported FASTA disagree / GFA 与导出序列不一致")
    return dict(**stats, links=links, gfa_sha256=hash_file(graph), fasta_sha256=hash_file(output))


def _stage_assembly(rec, scratch, files):
    settings, target = rec.settings, rec.out / "assembly.fa"
    if settings["task"] == "asm_hifi":
        prefix = scratch / "primary"
        args = ["-o", prefix, "-t", rec.threads, "--primary", "--n-hap", settings["ploidy"],
                "-l", settings["purge_level"]]
        # This workflow admits only small genomes. Avoid the initial 16 GiB
        # Bloom filter of the human-sized preset even on a complete plant dataset.
        args += ["-f", "0"]
        rec.run("hifiasm", [*args, *files["reads"]], cwd=scratch, timeout=12 * 3600)
        graphs = [p for p in (scratch / "primary.p_ctg.gfa", scratch / "primary.bp.p_ctg.gfa")
                  if p.is_file() and not p.is_symlink()]
        need(len(graphs) == 1, "Missing or ambiguous primary GFA / 主组装图缺失或不唯一")
        graph = rec.out / "primary.gfa"
        graphs[0].replace(graph)
        rec.notify("gfa_to_fasta")
        rec.stats["assembly"] = convert_gfa(graph, target)
    else:
        _plain(files["assembly"][0], target)
        rec.stats["assembly"] = dict(**fasta_stats(target), fasta_sha256=hash_file(target))
    save(rec.out / "assembly_stats.json", rec.stats["assembly"])
    return target


def quast_report(path, stats):
    """Require the same threshold and assembly in the fast independent recount."""
    need(0 < path.stat().st_size <= 4 * MIB, "Invalid QUAST report size / QUAST 表大小异常")
    with path.open(encoding="utf-8") as stream:
        rows = csv.reader(stream, delimiter="\t")
        first = next(rows, [])
        need(len(first) == 2 and first[0] == "Assembly", "Expected one QUAST assembly / 需要单组装报告")
        values = {}
        for row in rows:
            if not row:
                continue
            need(len(row) == 2 and row[0] not in values, "Check QUAST rows / QUAST 列或指标异常")
            values[row[0]] = row[1]
    fields = {"Total length": "length", "Largest contig": "longest", "# contigs": "contigs", "N50": "n50"}
    for label, key in fields.items():
        need(values.get(label) == str(stats[key]), "QUAST/FASTA mismatch / QUAST 与序列不符 " + label)
    return {label: int(values[label]) for label in fields}


def _run_quast(rec, scratch, assembly):
    report = scratch / "quast" / "report.tsv"
    rec.run("quast", [assembly, "-o", report.parent, "--threads", rec.threads, "--min-contig", "1",
                      "--eukaryote", "--no-plots", "--no-html", "--no-icarus"],
            cwd=scratch, expect=["quast/report.tsv"])
    rec.stats["quast"] = quast_report(report, rec.stats["assembly"])
    shutil.copyfile(report, rec.out / "report.tsv")


def _run_busco(rec, scratch, assembly, lineage):
    home = scratch / "completeness"
    opt_out = rec.tools["busco"]["opt_out"]
    rec.run("busco", ["-i", assembly, "-l", lineage, "-o", home.name, "-m", "genome",
                      "-c", rec.threads, "--offline", "--download_path", lineage.parent.parent,
                      "--miniprot", *(["--opt-out-run-stats"] if opt_out else [])],
            cwd=scratch, timeout=8 * 3600)
    run = home / ("run_" + lineage.name)
    full = run / "full_table.tsv"
    reports = list(home.glob(f"short_summary.specific.{lineage.name}.*.txt"))
    if not reports and (run / "short_summary.txt").is_file():
        reports = [run / "short_summary.txt"]
    need(len(reports) == 1 and reports[0].is_file() and not reports[0].is_symlink()
         and 0 < reports[0].stat().st_size <= 2 * MIB and full.is_file() and not full.is_symlink()
         and 0 < full.stat().st_size <= 32 * MIB,
         "Missing BUSCO genome summary or full table / BUSCO 组装摘要或全表缺失")
    short = reports[0].read_text(encoding="utf-8")
    hits = re.findall(r"\bn:\s*(\d+)", short)
    need(len(hits) == 1 and lineage.name in short and int(hits[0]) > 0,
         "Check BUSCO lineage and n / BUSCO 谱系或标记数有误")
    n = int(hits[0])
    matches = re.findall(r"(?mi)^number_of_buscos\s*=\s*(\d+)", (lineage / "dataset.cfg").read_text())
    need(not matches or all(int(v) == n for v in matches), "BUSCO dataset size mismatch / 谱系标记数不符")
    shutil.copyfile(reports[0], rec.out / "short_summary.txt")
    shutil.copyfile(full, rec.out / "full_table.tsv")
    rec.stats["busco"] = dict(lineage=lineage.name, n=n, mode="genome", offline=True, opt_out=opt_out)


def _genes(gff, audit, prefix):
    audit[prefix + "_cds"] = audit[prefix + "_missing_phase"] = 0
    with gff.open(encoding="utf-8") as stream:
        for row in stream:
            if row.startswith("#") or not row.strip():
                continue
            fields = row.rstrip("\r\n").split("\t")
            need(len(fields) == 9, "Invalid GFF3 / GFF3 列数有误")
            if fields[2].lower() == "cds":
                audit[prefix + "_cds"] += 1
                audit[prefix + "_missing_phase"] += int(fields[7] not in {"0", "1", "2"})
            if fields[2] == "gene":
                attrs = dict(x.split("=", 1) for x in fields[8].strip(";").split(";") if "=" in x)
                need(attrs.get("ID"), "Missing gene ID / 基因缺少标识")
                yield attrs["ID"], attrs, tuple(fields[i] for i in (0, 3, 4, 6))


AUDIT_FIELDS = ["gene_id", "status", "coverage", "sequence_ID", "flags",
                "reference_seq", "reference_start", "reference_end", "reference_strand",
                "target_seq", "target_start", "target_end", "target_strand"]


def safe_row(row):
    return ["'" + s if s.lstrip().startswith(("=", "+", "-", "@")) and s not in ("+", "-")
            else s for s in row]


def conflict_warning(count):
    return (f"Liftoff conflicts {count} — mapped.gff3 withheld from M1 import. Review gene_audit.tsv and "
            f"low_support.tsv. / {count} 个基因存在冲突。注释保留在结果 ZIP 中，未自动导入 M1。"
            "请先复核 gene_audit.tsv 与 low_support.tsv。")


def transfer_audit(source, mapped, unmapped, out, coverage, identity, *, same_assembly=False):

    audit = dict(same_assembly=same_assembly, boundary_changes=0 if same_assembly else None)
    original = {gene: coords for gene, _, coords in _genes(source, audit, "reference")}
    missing = {line.strip() for line in unmapped.read_text(encoding="utf-8").splitlines() if line.strip()}
    counts, observed = Counter(), set()
    # Classify the first copy too. Keep every target row, but count a conflicting ID only once.
    copies = Counter(gene for gene, _, _ in _genes(mapped, {}, "target"))
    blank = ("NA",) * 4
    with (out / "gene_audit.tsv").open("x", encoding="utf-8", newline="") as ledger, \
            (out / "low_support.tsv").open("x", encoding="utf-8", newline="") as low:
        rows = csv.writer(ledger, delimiter="\t", lineterminator="\n")
        flags = csv.writer(low, delimiter="\t", lineterminator="\n")
        rows.writerow(AUDIT_FIELDS)
        flags.writerow(AUDIT_FIELDS)
        for gene, a, coords in _genes(mapped, audit, "target"):
            labels = []
            if same_assembly and gene in original and original[gene] != coords:
                audit["boundary_changes"] += 1
            for key, limit, flag in (("coverage", coverage, "partial_mapping"),
                                     ("sequence_ID", identity, "low_identity")):
                if key not in a:
                    labels.append("missing_" + key)
                else:
                    value = float(a[key])
                    need(0 <= value <= 1, f"Liftoff {key} outside 0–1 / 迁移指标超出范围")
                    if value < limit or a.get(flag, "").lower() == "true":
                        labels.append(flag)
            if gene in missing or gene not in original or copies[gene] > 1:
                labels.append("conflict")
            status = "conflict" if "conflict" in labels else "review" if labels else "mapped"
            item = [gene, status, a.get("coverage", "NA"), a.get("sequence_ID", "NA"),
                    ",".join(labels) if labels else ".", *original.get(gene, blank), *coords]
            rows.writerow(safe_row(item))
            if gene not in observed:
                counts[status] += 1
            observed.add(gene)
            if labels:
                flags.writerow(safe_row(item))
        for gene in sorted((original.keys() | missing) - observed):
            status = "conflict" if gene not in original else "unmapped" if gene in missing else "unreported"
            label = "conflict" if status == "conflict" else "."
            item = safe_row([gene, status, "NA", "NA", label, *original.get(gene, blank), *blank])
            rows.writerow(item)
            if status == "conflict":
                flags.writerow(item)
            counts[status] += 1
    audit["warnings"] = []
    audit["annotation_importable"] = counts["conflict"] == 0 and bool(observed)
    audit["target_gene_rows"] = sum(copies.values())
    if counts["conflict"]:
        audit["warnings"].append(conflict_warning(counts["conflict"]))
    elif not observed:
        audit["warnings"].append("No genes reported. Annotation withheld from M1 / 未报告基因，注释未导入 M1。")
    if audit["reference_missing_phase"] or audit["target_missing_phase"]:
        audit["warnings"].append("Missing CDS phase. Verify reading frames before translation. "
                                 "/ 存在缺失的 CDS 相位，翻译前须核实阅读框。")
    if audit["boundary_changes"]:
        audit["warnings"].append("Self-transfer changed gene coordinates or strand. See gene_audit.tsv. "
                                 "/ 自迁移中存在基因坐标或链方向变化，请核对 gene_audit.tsv。")
    return dict(reference_genes=len(original), reported_genes=len(observed), unmapped_ids=len(missing),
                **audit,
                **{k: counts[k] for k in ("mapped", "review", "unmapped", "conflict", "unreported")})


# Liftoff invokes minimap2 indirectly. Record the actual argument vector and exit
# code of every invocation. stdout/stderr continue to flow to the Liftoff logs.
MINIMAP_TRACE = r"""
import hashlib,json,os,subprocess,sys,time
from pathlib import Path
info = json.loads((Path(__file__).parent / "identity.json").read_bytes())
p = Path(info["path"])
with p.open("rb") as stream:
    digest=hashlib.sha256(stream.read()).hexdigest()
if digest != info["sha256"]:
    raise SystemExit("minimap2 changed after preflight")
argv = [str(p), *sys.argv[1:]]
started = time.time()
result = subprocess.run(argv)
receipt = dict(tool="minimap2", via="liftoff", version=info["version"], sha256=digest,
               argv=argv, exit=result.returncode, unix_time=started, seconds=time.time()-started)
with (Path(__file__).parent / ("mm2_" + str(time.time_ns()) + "_" + str(os.getpid()) + ".json")).open("x") as f:
    json.dump(receipt,f)
raise SystemExit(result.returncode)
"""


def _run_liftoff(rec, scratch, assembly, files):
    opts = rec.settings
    ref = _plain(files["reference"][0], scratch / "reference.fa")
    gff = _plain(files["annotation"][0], scratch / "reference.gff3")
    mapped = rec.out / "mapped.gff3"
    missing = rec.out / "unmapped_features.txt"
    helper = scratch / "minimap2"
    save(scratch / "identity.json", rec.tools["minimap2"])
    helper.write_text("#!" + sys.executable + " -I\n" + MINIMAP_TRACE, encoding="utf-8", newline="\n")
    helper.chmod(0o700)
    try:
        rec.run("liftoff", [assembly, ref, "-g", gff, "-o", mapped, "-u", missing,
                            "-dir", scratch / "liftoff", "-a", opts["min_coverage"], "-s", opts["min_identity"],
                            "-m", helper, "-p", rec.threads], cwd=scratch, timeout=8 * 3600)
    finally:
        calls = [json.loads(p.read_bytes()) for p in sorted(scratch.glob("mm2_*.json"))]
        for call in calls:
            call.update(seed=None, cwd=scratch.relative_to(rec.root).as_posix(),
                        stdout=rec.commands[-1]["stdout"], stderr=rec.commands[-1]["stderr"])
        rec.commands.extend(calls)
        save(rec.root / "commands.json", rec.commands)
    need(calls and all(c["exit"] == 0 for c in calls),
         "Incomplete minimap2 receipt / minimap2 运行失败或未返回记录")
    need(mapped.is_file() and missing.is_file(), "Missing Liftoff outputs / 迁移清单缺失")
    audit = transfer_audit(gff, mapped, missing, rec.out, opts["min_coverage"], opts["min_identity"],
                           same_assembly=hash_file(ref) == hash_file(assembly))
    rec.stats["liftoff"] = audit
    save(rec.out / "liftoff_audit.json", audit)


def run(rec, scratch, lineage, guard):
    files = {}
    for name, item in rec.settings["inputs"].items():
        files.setdefault(item["role"], []).append(rec.inputs / name)
    guard()
    assembly = _stage_assembly(rec, scratch, files)
    guard()
    _run_quast(rec, scratch, assembly)
    guard()
    _run_busco(rec, scratch, assembly, lineage)
    if rec.settings["liftoff"]:
        guard()
        _run_liftoff(rec, scratch, assembly, files)
    need(hash_file(assembly) == rec.stats["assembly"]["fasta_sha256"],
         "Assembly changed during analysis / 组装序列在运行期间发生变化")
