"""Verify command evidence, input identities and M1-compatible result roles on the desktop."""
from __future__ import annotations

import json
import re
from pathlib import Path
import tempfile

from phytoflow.comparative.tools import hash_file, need
from phytoflow.genome_qc.evidence import read_evidence
from phytoflow.genome_qc.model import Options, Sequence, Study
from .asm_analysis import _stats, convert_gfa, quast_report
from .asm_worker import needs_stats_opt_out, required
from .inputs import inspect_file

M1 = {"assembly": "assembly.fa", "quast": "report.tsv",
      "busco_genome": "short_summary.txt", "busco_genome_table": "full_table.tsv"}


def roles(stats):
    selected = dict(M1)
    if stats.get("liftoff", {}).get("reported_genes"):
        selected["annotation"] = "mapped.gff3"
    return selected


def verify(work, state):
    """Each result must survive an independent parse before it is offered to M1."""
    settings, stats = state["settings"], state["stats"]
    report = json.loads((work / "preflight.json").read_bytes())
    commands = json.loads((work / "commands.json").read_bytes())
    expected = set(required(settings))
    stages = (["hifiasm"] if settings["task"] == "asm_hifi" else []) + ["quast", "busco"]
    if settings["liftoff"]:
        stages.append("liftoff")
    need([item["tool"] for item in commands if item["tool"] != "minimap2"] == stages,
         "Unexpected stage order / 运行顺序不符")
    need(report["ready"] and set(report["required"]) == expected
         and {item["tool"] for item in commands} == expected,
         "Unexpected tool list / 外部程序清单不匹配")
    for item in commands:
        tool = report["tools"][item["tool"]]
        need(item["exit"] == 0 and tool["state"] == "ready" and item["sha256"] == tool["sha256"]
             and item["version"] == tool["version"] and item["argv"][0] == tool["path"],
             "Command identity mismatch / 命令回执与预检不符")
        if item["tool"] == "busco":
            args = item["argv"]
            need("--offline" in args and "--miniprot" in args and stats["busco"]["offline"]
                 and (tool["opt_out"] or not needs_stats_opt_out(tool["version"]))
                 and ("--opt-out-run-stats" in args) == tool["opt_out"] == stats["busco"]["opt_out"],
                 "BUSCO offline or privacy option mismatch / BUSCO 离线或匿名统计选项不符")
        for key in ("stdout", "stderr"):
            log = Path(item[key])
            need(log.parent.as_posix() == "logs" and (work / log).is_file(),
                 "Missing command log / 命令日志缺失")
    need(report["lineage"]["name"] == settings["lineage"] == stats["busco"]["lineage"],
         "Lineage mismatch / 谱系不符")
    out = work / "outputs"
    files = {role: out / name for role, name in roles(stats).items()}
    need(all(p.is_file() and not p.is_symlink() for p in files.values()), "Incomplete results / 结果缺失")
    assembly = files["assembly"]
    need(stats["assembly"]["fasta_sha256"] == hash_file(assembly), "FASTA checksum mismatch / 组装摘要不符")
    _, seqs = inspect_file(assembly, "assembly", assembly.name)
    summary = _stats(list(seqs.values()))
    need(all(stats["assembly"][k] == v for k, v in summary.items()),
         "Independent assembly count disagrees / 组装复核不符")
    need(quast_report(files["quast"], summary) == stats["quast"],
         "QUAST receipt mismatch / QUAST 回执不符")
    for role in ("busco_genome", "busco_genome_table"):
        with files[role].open(encoding="utf-8") as stream:
            header = stream.read(8192)
        versions = re.findall(r"(?mi)^#\s*BUSCO version(?: is)?:\s*v?(\S+)", header)
        need(versions == [report["tools"]["busco"]["version"]],
             "BUSCO version mismatch / BUSCO 输出版本与回执不符")
        if role == "busco_genome":
            need(re.search(r"(?mi)^#\s*BUSCO was run in mode:\s*\w*genome\w*", header),
                 "Check BUSCO genome mode / 请核对 BUSCO 组装模式")
    if settings["task"] == "asm_hifi":
        with tempfile.TemporaryDirectory(dir=work.parent, prefix="graph-") as tmp:
            recount = convert_gfa(out / "primary.gfa", Path(tmp) / "assembly.fa")
            need(recount == stats["assembly"], "Primary graph mismatch / 主组装图和序列复核不符")
    if settings["liftoff"]:
        need(all((out / f).is_file() for f in ("mapped.gff3", "unmapped_features.txt", "gene_audit.tsv",
                                               "low_support.tsv", "liftoff_audit.json")),
             "Liftoff audit missing / 迁移核查表缺失")
        need(stats["liftoff"]["conflict"] == 0, "Conflicting mappings / 迁移记录冲突")
        if "annotation" in files:
            meta, spans = inspect_file(files["annotation"], "annotation", "mapped.gff3")
            if "target_cds" in stats["liftoff"]:
                need(meta["cds"] == stats["liftoff"]["target_cds"]
                     and meta["missing_phase"] == stats["liftoff"]["target_missing_phase"],
                     "Inconsistent CDS phase counts / CDS 相位缺失计数不符")
            need(meta["genes"] == stats["liftoff"]["reported_genes"]
                 and all(end <= seqs.get(seq, 0) for seq, end in spans.items()),
                 "Liftoff records outside assembly / 迁移记录超出组装坐标")
    with tempfile.TemporaryDirectory(dir=work.parent, prefix="evidence-") as tmp:
        study = Study(Options(), files, Path(tmp))
        study.seqs = {name: Sequence(name, length) for name, length in seqs.items()}
        read_evidence(study)
        evidence = study.data["external"]
        row = evidence["busco"][0]
        need(row["lineage"] == settings["lineage"] and row["n"] == stats["busco"]["n"],
             "BUSCO marker count mismatch / BUSCO 标记数不符")
        stats["busco"].update({k: row[k] for k in ("C", "S", "D", "F", "M")})
        if evidence.get("busco_stops"):
            _, count, complete, pct = evidence["busco_stops"][0]
            stats["busco"].update(internal_stops=count, complete=complete, stop_pct=pct)
        values = {metric: value for _, metric, value in evidence["quast"]}
        need(all(values.get(name) == value for name, value in stats["quast"].items()),
             "QUAST table mismatch / QUAST 报告不符")
    stats["versions"] = {k: report["tools"][k]["version"] for k in sorted(expected)}
    warnings = []
    if stats["busco"].get("internal_stops") or stats["busco"].get("stop_pct"):
        warnings.append("Complete BUSCOs with internal stops / 存在含内部终止密码子的完整 BUSCO 标记")
    if settings["liftoff"]:
        audit = stats["liftoff"]
        warnings.extend(audit.get("warnings", []))
        if any(audit[k] for k in ("review", "unmapped", "unreported")):
            warnings.append("Review gene_audit.tsv / 请复核低支持、未映射或未报告基因")
    state["warnings"] = warnings


def verified_files(folder, info):
    """Return only fixed roles from a completed, sealed local job. No caller-supplied paths."""
    need(info["status"] == "complete" and info["key"] == folder.name, "Analysis incomplete / 任务未完成")
    work = folder / "job"
    manifest = work / "manifest.json"
    need(not work.is_symlink() and not (work / "outputs").is_symlink() and not manifest.is_symlink()
         and manifest.is_file() and hash_file(manifest) == info["manifest_sha256"],
         "Manifest changed / 校验清单发生变化")
    signatures = json.loads(manifest.read_bytes())["files"]
    files = {role: work / "outputs" / name for role, name in roles(info["stats"]).items()}
    evidence = [*files.values(), work / "run.json", work / "commands.json", work / "preflight.json"]
    if info["task"] == "asm_hifi":
        evidence.append(work / "outputs/primary.gfa")
    if "liftoff" in info["stats"]:
        evidence.extend(work / "outputs" / name for name in (
            "mapped.gff3", "unmapped_features.txt", "low_support.tsv", "gene_audit.tsv", "liftoff_audit.json"))
    for f in dict.fromkeys(evidence):
        item = signatures.get(f.relative_to(work).as_posix())
        need(item and f.is_file() and not f.is_symlink() and f.stat().st_size == item["bytes"]
             and hash_file(f) == item["sha256"], "Output changed / 输出已被改动 " + f.name)
    receipt = json.loads((work / "run.json").read_bytes())
    need(receipt["status"] == "complete" and receipt["key"] == folder.name
         and receipt["stats"] == info["stats"] and receipt["settings"]["task"] == info["task"],
         "Job metadata changed / 任务记录已变更")
    return files, signatures, receipt["settings"]
