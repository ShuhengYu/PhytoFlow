"""Create small, portable OG selections for the separately invoked copy runner."""

from pathlib import Path
import re
import sys
import zipfile

from .copy_runner import SCHEMA, digest, encode, validate
from .text import check


def panel(s, all_matches):
    d = s.study.observed
    check(d and d.cells, "请先提供 N0.tsv / Requires root HOG members.")
    view = s.view
    if view.chart == "copies":
        selected, indices = view.copies.family, s.copies.matches
    elif view.chart == "paralogs" and s.paralogs:
        selected, indices = view.paralogs.family, s.paralogs.matches
    elif view.chart == "copytree" and s.copytree:
        selected = view.copytree.family
        indices = [d.lookup[f] for f in s.copytree.matches]
    else:
        raise ValueError("请先选择家族 / Select a family on a copy or anchor plot.")
    if not all_matches:
        indices = [d.lookup[selected]] if selected else []
    check(len(indices) > 0, "请先选择家族 / No selected families.")
    groups = {}
    for i in indices:
        og = d.parent[i]
        check(re.fullmatch(r"OG[0-9]{1,14}", og), f"{d.ids[i]} · 请使用 OrthoFinder OG 编号 / No valid OG number.")
        entry = groups.setdefault(og, dict(focal=[], members=[]))
        entry["focal"].append(d.ids[i])
        check(len(groups) <= 512, "匹配超过 512 个 OG，请缩小范围 / Filter to at most 512 parent OGs.")
    total = 0
    for i, og in enumerate(d.parent):
        if og not in groups:
            continue
        group = groups[og]
        for t, genes in d.members(i).items():
            total += len(genes)
            check(total <= 12000, "完整 OG 合计超过 12,000 个成员 / Use a smaller set of OGs.")
            group["members"].extend([d.ids[i], t, g] for g in genes)
        check(len(group["members"]) <= 128, f"{og} · 完整 OG 超过 128 个成员 / More than 128 members.")
    for og, group in groups.items():
        check(len(group["members"]) >= 4, f"{og} · 少于四个成员 / Fewer than four members.")
        group["members"].sort()
        group["focal"].sort()
    result = dict(
        schema=SCHEMA,
        groups=groups,
        outgroups=sorted(s.out),
        n0_sha256=digest(s.study.sources[s.study.project.orthogroups].data),
    )
    validate(result)
    return result


README = """PhytoFlow / gene-copy comparison
解压到新目录。此包只含清单、脚本和许可，序列和原树仍在已有的 OrthoFinder 结果目录。
先核对 panel.json 的目标家族、外群和 N0 来源。使用可信脚本，在结果所在的计算机上运行。
下面命令中的 Results_name 替换为包含 Gene_Trees 等子目录的结果目录。仅查看已有树不需要外部软件。

    python3 copy_runner.py /path/to/Results_name --mode pair

需要更换建树方法时，在已安装 MAFFT 与 IQ-TREE 2 的环境中另选输出目录。
此选项会对所选母组的所有蛋白重新比对和建树，可能耗时较长。

    python3 copy_runner.py /path/to/Results_name --mode compare --output compare-ml

把输出目录里的 copy_trees.tsv 放到项目的「多拷贝基因树」。请保留原 N0.tsv。
重建时请核查 tree_qc.tsv 及原始日志。末次报告的 UFBoot 相关系数已四舍五入，
与分支支持度含义不同。空字段表示无法读取。警告和组成检验请结合原始比对解读。
一个 OG 可能包含多个根 HOG，因此打开后显示的家族数可能高于最初选择的数量。
保留 receipt.json、比对、命令输出和软件环境以便复核。程序不上传文件。
原树与校正树往往有共同来源。重建树也复用了同一批数据。配对和支持度不能确定加倍年代或原因。

Extract into a new directory. Check panel.json before running. Use Python 3.10+.
The OG selection includes sibling root HOGs to preserve the full tree. The panel
contains member IDs but no sequences. Keep this package private if needed.
Use the same OrthoFinder run that generated the recorded N0.tsv. Standard files:
Gene_Trees/OG0000001_tree.txt, Resolved_Gene_Trees/OG0000001_tree.txt,
Orthogroup_Sequences/OG0000001.fa. Re-import copy_trees.tsv with the original N0.
Raw and resolved files are collected as supplied. The desktop verifies tip IDs
and rejects unequal leaf sets. Inspect each HOG's observed and expected sizes.

--mode pair reads both trees. raw or resolved reads one. ml estimates a protein
tree. compare uses raw plus ML. compare-resolved uses resolved plus ML.
The last three require MAFFT and iqtree2 on PATH. The sensitivity run uses
complete OG protein sequences, removes one terminal stop, uses temporary IDs,
MAFFT --auto --amino, IQ-TREE 2 LG+G4, seed 731, one thread, SH-aLRT 1000
and UFBoot 1000. Inspect the run log, alignment, compositional tests, warnings,
identical sequences and support values. LG+G4 is a fixed comparison model.
Revisit model choice, homology and alignment quality before biological inference.
No species-tree constraint, rooting, pruning or support cutoff is applied.
For ML, tree_qc.tsv reports duplicate protein counts, composition tests,
warning lines and the last printed split frequency correlation. Blank
values mean unrecognized or unavailable fields. The rounded convergence
diagnostic is distinct from edge support. Warnings in protein.log and
protein.iqtree are counted separately. The near-zero columns are filled
only for a recognized near-zero internal branch warning. These counts
refer to the whole OG tree, not necessarily the selected split. Review
the original report for the branch lengths and exact label convention.

A matching interrupted run can resume with the same command. Do not start two
writers in one output directory. Existing completed outputs are checked by hash.
Retain the full output directory, especially receipt.json, alignments, logs and
per-OG trees. Entry-point hashes do not capture all dynamic dependencies.
"""


def kit(s, folder, all_matches):
    data = panel(s, all_matches)
    dest = folder / "PhytoFlow_Copy_Panel.zip"
    base = (
        Path(sys._MEIPASS) / "evolution_sources"
        if getattr(sys, "frozen", False)
        else Path(__file__).resolve().parents[2]
    )
    with zipfile.ZipFile(dest, "x", compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr("panel.json", encode(data))
        z.writestr("README.txt", README.encode())
        z.write(base / "LICENSE", "LICENSE")
        z.write(base / "phytoflow/evolution/copy_runner.py", "copy_runner.py")
    return dest
