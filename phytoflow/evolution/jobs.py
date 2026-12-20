"""Explicit, fixed-command task runner and portable Linux job kits. No project can launch tools."""

from __future__ import annotations

import io
import json
import os
import re
import secrets
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import zipfile
from pathlib import Path
from typing import Literal

from pydantic import Field

from phytoflow.config import get_bundle_root
from phytoflow.core.archive_data import DataArchive, digest, json_object

from .family_cli import MAX_PLAN, validated
from .models import Calibration, Model
from .study import Source
from .text import MAX_SOURCE, MIB, check, text
from .tree import Tree, root_topology
from .worker import (
    FILES,
    STALE_SECONDS,
    check_time_tree,
    convert_annotation,
    family_counts,
    options,
    requirements,
    validate_gff,
)

MAX_RESULTS = 180 * MIB
KEY = re.compile(r"(?:evo|ssh)_\d{8}_\d{6}_[0-9a-f]{10}")
KIT_README = """PhytoFlow · Linux / macOS analysis kit (Python 3.10+)

Unpack THIS task in its own new directory. Use trusted executables on PATH.
Check inputs, species naming, direction, time units and options before running.
Do not run a script from an untrusted source. The desktop importer never executes an imported file.
Use this workflow with your own installed software and review its licence and citation requirements.

    python3 -I run_analysis.py --check
    python3 -I run_analysis.py > run.log 2>&1

For large files, copy inputs into inputs/ under the exact names listed below before starting.
Run only once per directory. To stop politely, create the empty file STOP in this folder.
Inspect analysis.log, work/, result.json and the native outputs. Bring results.zip back into
PhytoFlow using the analysis results importer. Files inside the ZIP are read as data only.
A successful process exit is not evidence of a reliable biological estimate.

The annotation slots a.gff and b.gff accept UTF-8 or gzip in the format chosen for each
side in task.json. wgdi = 6-column gene table, bed6 = 0-based half-open BED6,
gff3-gene = GFF3 gene ID, gff3-cds = longest summed CDS per gene (ties by transcript ID).
gff3-protein uses this last rule with the CDS protein_id for protein and CDS FASTA matching.
Only in this mode can CDS headers use NCBI [protein_id=...] tags. Optional a.seqids and
b.seqids take one tab-separated accession, label and bp length per row (no header,
last two fields optional), or an NCBI RefSeq assembly report. The latter keeps only
assembled nuclear chromosomes of the primary assembly. Select scaffolds via a TSV.
Use exactly the selected IDs in FASTA and BLAST. Check the selection.tsv audit and
keep assembly versions consistent. For a self comparison supply A only. In the absence
of BLASTP outfmt 6 hits, supply all.pep and install BLAST+ or DIAMOND as selected.
You may fill all.pep and all.cds with combined files, or use those slots for A
and add b.pep and b.cds for B. Plain FASTA and gzip are accepted. New Ks
requires all.pep and all.cds, MAFFT, pal2nal.pl, Perl and yn00. With neither CDS nor
pairs.ks this is a structural comparison only. Preserve species-specific ID prefixes.
For an exploratory budget, set ks_limit to the maximum number of distinct blocks
per new Ks run (0 = all). Selection uses the smallest SHA-256 ranks of gene-pair
lists, before any Ks estimation. Read sample.json, pairs.ks and the complete
blocks.collinearity together. In this mode blockinfo.csv contains structure only.
CAFE5 needs an ultrametric binary Newick with positive branch lengths. families.tsv
may be a tabular count matrix (Desc, Family ID, then one column per exact tip ID),
OrthoFinder Orthogroups.GeneCount.tsv with an optional verified Total, or N0.tsv
(root HOGs, comma-separated members, blank cells for zero). Use a single level
and inspect the converted counts and any filtering before interpreting results.
For IQ-TREE 2 (iqtree2) and MCMCTree, aligned.phy accepts pre-aligned DNA as
sequential PHYLIP (one taxon per row), FASTA (first ID only), or a TSV headed
locus, taxon, sequence (tab-separated). Each locus needs the same complete panel.
Loci are joined in first appearance order. U becomes T and _ becomes a gap.
Only the TSV enables IQ-TREE 2 partitions. Retain ml.iqtree, the original unrooted
ml.treefile with support labels and the matrix.phy alignment included in results.zip.
Optional gene_trees runs -S on a multi-locus TSV and computes --gcf. Inspect
genes.treefile and edge.cf.stat alongside edge.cf.branch. Numbered trees refer
to output order only. Verify locus IDs independently before naming trees.
Specify the biological outgroup yourself. Review orthology and locus concordance.
MCMCTree uses one concatenated partition, an already rooted calibrated PAML
tree and two exact-likelihood chains. Check models, rate priors, effective
sample sizes, trace stability and agreement before considering dates. The two trees are
separate. The classic split R-hat screen is not proof of convergence.
"""


class Task(Model):
    engine: Literal["wgdi", "dates", "cafe", "ml"]
    parameters: dict[str, float | int | bool | str] = Field(default_factory=dict, max_length=16)
    inputs: dict[str, str] = Field(default_factory=dict, max_length=12)
    template: bool = False
    scale: float | None = Field(default=None, gt=0, le=1e7)
    outgroups: list[str] = Field(default_factory=list, max_length=128)
    root_on: list[str] = Field(default_factory=list, max_length=128)
    calibrations: list[Calibration] = Field(default_factory=list, max_length=127)


def worker_path():
    if getattr(sys, "frozen", False):
        return get_bundle_root() / "phytoflow" / "evolution" / "worker.py"
    return Path(__file__).with_name("worker.py")


class FamilyPlan(Model):
    name: str = Field(min_length=1, max_length=72)
    ingroup: list[str] = Field(min_length=1, max_length=48)
    outgroups: list[str] = Field(default_factory=list, max_length=48)
    formats: dict[str, str] = Field(max_length=48)
    pairs: list[tuple[str, str]] = Field(min_length=1, max_length=MAX_PLAN)
    ks: Literal["none", "self", "all"] = "none"
    parameters: dict[str, float | int | bool | str] = Field(default_factory=dict, max_length=16)
    reference: str = Field(default="", max_length=28)

    def manifest(self):
        base = self.model_dump(mode="json")
        base["schema"] = "phytoflow.family-plan/1"
        validated(base)
        if self.reference:
            check(
                any(self.reference in pair and pair[0] != pair[1] for pair in self.pairs),
                "参考必须参与种间比较 / Reference needs a cross-species comparison.",
            )
        _, defaults = options({"engine": "wgdi", "parameters": self.parameters})
        check(
            not defaults["ks_limit"] or self.ks != "none",
            "请启用 Ks 或将区块上限设为零 / Enable Ks or set its block limit to zero.",
        )
        base["parameters"] = {k: v for k, v in defaults.items() if k not in ("self", "format_a", "format_b")}
        return base


FAMILY_HELP = """PhytoFlow · WGDI batch plan (Linux, WSL or macOS with Python 3.10+)

Use a new folder, trust the scripts before running and check your computing policy.
Review plan.json and comparisons.tsv. Pair numbers start at 1. The JSON is authoritative.
In each inputs/<taxon>/ place:
  genes.gff       annotation in this taxon's chosen format, optionally genes.gff.gz
  proteins.fa     protein FASTA, optionally proteins.fa.gz
  cds.fa          coding FASTA for new Ks, optionally cds.fa.gz
  lens            optional tab-delimited chromosome, bp, gene count
  seqids          optional tab-delimited selection or NCBI assembly report
In inputs/pairs/01/ you can supply hits.tsv and (if Ks enabled) pairs.ks for pair 01.
Precomputed hits replace the search. Precomputed pair Ks replace fresh estimation.
An optional positive ks_limit selects up to that many whole blocks per requested
comparison for fresh Ks only. Keep the full project. Do not use --compact or an
existing pairs.ks with sampling. The complete structural denominator is retained.
Optional inputs/tree.nwk is an already rooted time tree or topology. An optional
inputs/species.tsv has two columns, id and label. Use the same exact IDs everywhere.
No time scale, phylogenetic root or event is inferred. Supply scale in the desktop.

    python3 -I run_family.py --check
    python3 -I run_family.py --run

The first command prints available commands and checks input paths and hashes. The
second runs one pair at a time and collects all results. For a scheduler, dispatch
one numbered command per pair, then collect after every task has succeeded:

    python3 -I run_family.py --pair 1
    python3 -I run_family.py --collect

Up to 48 taxa and 1176 numbered comparisons can share one plan. The collector
splits large sets into independent, indexed desktop ZIPs (up to 48 comparisons,
96 MiB of source data and one million raw anchors per volume). Use --max-pairs
or --max-mib to leave room for extra data. One oversized run cannot be split.
Rows in another volume are unavailable in this view. Keep the entire runs/
folder for marker preparation. A partial ZIP cannot stand in for a full study.

    python3 -I run_family.py --collect --coordinates --max-mib 64
    python3 -I run_family.py --collect --pick 1 3 5 --coordinates

--pick validates only those original plan row numbers, in that order. It can
collect completed jobs before other jobs finish. --coordinates includes normalized
GFF for exact member placement. --compact retains BlockInfo without gene IDs
and cannot be combined with sampling or --coordinates. Review runs/<job>/run.log,
analysis.log and results.zip for every comparison.
Each job key includes both species IDs, input digests, options and the worker code.
Keep the tool environment fixed. External executable versions are not part of that
key. To rerun with different tool versions, unpack a fresh plan in a new directory.
Only verified completed results are reused. A changed input produces a new folder.
Do not run two copies for the same pair. If the job status is unknown, check the
server first. After you confirm it is stopped, move the old job folder aside before
retrying. A STOP file in a job folder requests cancellation. A STOP in the plan root
prevents the next pair starting.

Optional second pass. After a structural screen, supply proteins.fa and cds.fa for the
selected taxa without editing the original plan. For comparison 1 without prior Ks:

    python3 -I extend_ks.py --pairs 1 --check
    python3 -I extend_ks.py --pairs 1 --run --jobs 2

For a partial project, pass --only and choose only plan rows from that volume.
This checks and collects just the requested jobs for the desktop Add Ks command.

All planned structural results must exist for --run. Choose several rows with --pairs 1 2.
Use --limit 48 to rank and select up to 48 blocks per row or leave it out for all.
Every WGDI -ks process needs MAFFT, pal2nal.pl and yn00. Keep the environment fixed.
Use a plan-root STOP to interrupt. After shutdown and removing STOP, repeat the command.
Only verified batches in ks_runs/ are reused. Store each result separately. A new
family ZIP includes only the requested Ks extensions alongside the original comparisons.

Open PhytoFlow_Family_<digest>.zip with Open project. This is a data-only handoff.
Save a normal PhytoFlow evolution project for standalone figure and table replay.
Keep full job results, source data, citations and permissions separately.

Optional input for OrthoFinder. With the original plan, genes.gff, proteins.fa
and any selected seqids/lens files, run

    python3 -I build_markers.py --proteomes

Review orthofinder_input_*/proteomes.json before using its proteomes directory
in a separate OrthoFinder run. Every selected gene must have a matching FASTA
ID. The script removes a trailing stop, reports nonstandard residues, and
does not add genes on excluded scaffolds. Check resulting species and gene
IDs, length normalization, root and assembly completeness independently.

Optional tree marker panel. Add both proteins.fa and cds.fa per taxon and place
the full OrthoFinder root HOG table at inputs/N0.tsv. All taxa must match.

    python3 -I build_markers.py --check --source both
    python3 -I build_markers.py --align --source both

Use hog for single-copy N0 families alone. Use both to also require one-to-one
collinear anchors for every ingroup pair and every ingroup–outgroup pair.
With both or synteny, --outgroup-edges require (default) also enforces every
supplied outgroup–outgroup comparison. Use --outgroup-edges audit at both
steps to record these additional constraints without applying them. Neither
option drops an outgroup. Check outgroup_edge_audit in markers.json. An absent
unique link can reflect incomplete annotation or insufficient block support.
The synteny mode does not require N0 and selects candidates only. A unique
anchor is insufficient evidence of orthology.
To reuse an earlier full collection with the same roles and ordered comparisons
add --project PhytoFlow_Family_<digest>.zip to both commands. Supply the same
matching FASTAs. Compact collections omit anchor IDs and cannot be used here.
All graph edges count when excluding competing partners. Default minimum block
size is five. Inspect the catalog before alignment. By default a stable hash
selects up to 50 candidates before QC. For a curated panel, put one exact locus
ID per line in inputs/keep_markers.txt. Control panel size with --limit.
Nuclear standard code only. Inspect the retained sequences, outgroups, MAFFT
alignments and selection.tsv. Complete columns only. The defaults retain loci
with at least 50 complete codons and 50% of alignment columns, using positions
1 and 2. See --help. Import markers_alignment_*/markers.tsv into IQ-TREE 2
or MCMCTree. Never use the marker subset to fit gene family evolution.

Optional divergence check using PAML yn00 on the full retained codons.
Replace PANEL with the markers_alignment_* directory and A, B, O, P with
tip IDs. A is focal, B is a comparison, O and P lie outside their MRCA.

    python3 -I measure_orthologs.py --panel PANEL --trio A B O --trio A B P

The script checks codons.tsv against markers.json even if the tree uses only
positions 1 and 2. Inspect run.json. Import ortholog_ks.tsv with a rooted tree.
Negative or non-finite dS becomes NA. Check coverage before comparing outgroups.
Place STOP inside PANEL to stop before the next locus. Check the output and use a
new trusted copy to rerun a completed job. Do not convert Ks into an event date.
"""


FAMILY_ZH = """PhytoFlow · 多物种 WGDI 分析

用全新目录解压。系统需 Linux、macOS 或 WSL，Python 3.10 及以上。仅运行可信的任务包。
先核对 plan.json 和 comparisons.tsv，编号从 1 开始。按 plan.json 为准，每对比较保留一个方向。
每个物种在 inputs/<物种短名>/ 只放一份输入。前三种文件可原名加 .gz，不要同时放压缩和解压版本。

  genes.gff     按计划指定的格式放入 WGDI 坐标、BED6 或 GFF3
  proteins.fa   蛋白 FASTA，新建同源搜索或估算 Ks 时必需
  cds.fa        CDS FASTA，新估算 Ks 时必需
  seqids        可选，按行填写序列 ID、显示名、长度，制表符分隔，无表头
  lens          可选，按行填写染色体、bp 长度、基因数

NCBI 数据可选 gff3-protein，用 protein_id 匹配蛋白及 CDS。每基因保留 CDS 总长最大的一条转录本，
并列按转录本 ID 排序。seqids 也接受原始 RefSeq assembly_report.txt，自动选择主组装的核染色体。
若为 scaffold 组装，请自行提供 seqids 并在作图时写明取样范围。请逐项核对 selection.tsv。
每个物种使用不同的基因 ID。按物种短名匹配树和各表，不用中文名或学名推测归属。
可在 inputs/pairs/01/ 填 hits.tsv（A 对 B，BLAST 12 列）跳过搜索，或为需计算 Ks 的比较放入
pairs.ks 跳过估算。新算 Ks 需另装 MAFFT、pal2nal.pl、Perl、yn00。请核对工具版本及使用许可。
若 ks_limit 大于零，新估算 Ks 时按基因对哈希稳定抽取整区块。每组比较保留全部结构。
抽样任务请使用 --collect，不要加 --compact 或提供旧 pairs.ks。探索性抽样不能代替全量估计。
可选 inputs/tree.nwk 为已定根等时树或不带枝长的拓扑，至少保留两个单系内群物种。
可选 inputs/species.tsv 为 id 与 label 两列、含表头的显示名表。所有外类群均参与手动选中的比较。

在本文件所在目录运行

    python3 -I run_family.py --check
    python3 -I run_family.py --run

第一步核对工具、输入文件与摘要，不执行分析。第二步依次运行并自动汇集。也可交给调度器，
每次指定一个编号（例如 --pair 1），默认等待所有任务成功后再 --collect。
一份计划支持最多 48 个物种、1176 组比较。按原计划顺序分卷，每卷最多 48 组、96 MiB 输入和
100 万原始锚点。分卷或部分汇集时会生成索引，保留原编号和摘要。单个任务过大时不能切开。

    python3 -I run_family.py --collect --coordinates --max-mib 64
    python3 -I run_family.py --collect --pick 1 3 5 --coordinates

--pick 可按指定编号与顺序提前汇集已完成的子集。--max-pairs 和 --max-mib 可为家族表、
定年链等追加数据预留空间。--coordinates 纳入标准化坐标，便于定位成员。--compact 用
BlockInfo 汇集，省去逐对基因 ID，不能和抽样或 --coordinates 合用。每卷为独立项目。
其他卷的比较不在当前视图中。跨物种建树位点请保留和使用原 runs/，单个分卷不能代替全集。
--run 和 --pair 只复用校验通过的同一任务，额外检查任务 Python 版本、WGDI 版本和所需命令
入口文件的 SHA-256。--collect 离线核对已有记录，不启动分析工具。不同环境的结果分开汇集。
这些检查不覆盖命令背后的包、库、脚本依赖或环境变量。更换环境后请在新目录运行。
在某个 runs/ 子任务目录新建空文件 STOP 请求停止该任务，在计划根目录新建 STOP 会阻止下一组。
状态不明先核实进程。请另存每个子目录中的 results.zip 和日志，在确认进程退出后再移开失败目录重试。

先完成结构筛查，再补算 Ks。保留原计划及全部结构结果，在选中的物种目录补齐 proteins.fa 和 cds.fa。
例如第 1 组原本没有 Ks，可在本目录运行

    python3 -I extend_ks.py --pairs 1 --check
    python3 -I extend_ks.py --pairs 1 --run --jobs 2

给分卷项目补算时，加 --only 并只填该卷涉及的编号。这样仅检查和打包所选任务，供桌面合并补算。

默认选全部去镜像区块，--limit 48 可按哈希顺序抽取至多 48 个。多组写成 --pairs 1 2。
每次合并原始结构和本次指定的比较，需保留所有原任务。分批调用 WGDI、MAFFT、pal2nal.pl 和 yn00。
在计划根目录新建 STOP 可请求停止。确认任务退出后移开 STOP，原命令续算，校验通过的批次自动复用。
请保留 ks_runs/ 内的校验文件和日志，勿在计算期间修改输入和环境。

在「基因组进化 → 打开项目」导入 PhytoFlow_Family_*.zip。请另行导出完整项目用于复图。
汇集包只含作图所需数据，不包含原始 FASTA、外部工具、完整运行日志或登录凭据。

选做 · 由单拷贝家族与共线锚点准备建树位点

可选。用原计划的 genes.gff、proteins.fa 和已选的 seqids、lens 生成 OrthoFinder 输入。

    python3 -I build_markers.py --proteomes

先查阅 orthofinder_input_*/proteomes.json，再将其中的 proteomes 目录交给独立的 OrthoFinder。
必须匹配全部入选位点。去除末端终止符，记录非标准残基和长度。未入选的 scaffold 不会补回。
先核对物种名、成员 ID、长度标准化、树根和组装完整性。

建树时每个物种提供 proteins.fa、cds.fa，可用 gzip。完整的 OrthoFinder 根层级家族表放 inputs/N0.tsv。

    python3 -I build_markers.py --check --source both
    python3 -I build_markers.py --align --source both

hog 只检查 N0 表各物种各一份。both 还要求共线锚点一致。synteny 只筛共线候选，无需 N0。
后两种模式要求内群两两比较、内群与全部外类群比较。若另有外类群间比较，默认要求这些
比较也支持同一组候选。若只想记录额外约束的影响，在检查和比对时都加 --outgroup-edges audit。
两种设置都保留所有外类群。请看 markers.json 中的 outgroup_edge_audit。缺少唯一连线可能
与基因注释不完整、区块太短或存在多个伙伴有关，不能据此判断基因丢失。
复用早期任务时，两条命令均可加 --project PhytoFlow_Family_<摘要>.zip。请用未加 --compact 的汇集包，
保持物种角色、比较顺序和序列版本一致，原始 FASTA 依然需要另行提供。
全部观测伙伴均参与冲突判定，候选锚点须有至少 5 个锚点的区块支持。唯一对应不保证直系同源。
先看 candidates.tsv。默认按固定哈希在序列质控之前选最多 50 个位点。也可在 inputs/keep_markers.txt
中逐行指定已审查的位点 ID。用 --limit 调整上限。仅支持核基因标准遗传密码。验证翻译后用 MAFFT
比对蛋白，按密码子回译，删除任一物种有空位的列。默认至少保留 50 个完整密码子和 50% 的比对列，
取第 1、2 位。其余选项见 --help。核对 selection.tsv、markers.json 和物种顺序，检查基因树冲突。
将 markers_alignment_*/markers.tsv 载入 IQ-TREE 2 或 MCMCTree。不要把筛出的位点当作 CAFE5 输入。

可选的分化对照需要 PAML yn00。用生成的 markers_alignment_* 目录替换 PANEL。
A 为目标物种，B 为比较物种，O 和 P 均需位于 A 和 B 的共同祖先之外。替换为树的叶名。

    python3 -I measure_orthologs.py --panel PANEL --trio A B O --trio A B P

程序按 markers.json 核查 codons.tsv。即使建树只取前两个密码子位置，估算 Ks 仍用完整密码子。
检查 run.json，将 ortholog_ks.tsv 和已定根树一起导入分化对照。负数和非有限 dS 记为 NA。
请核对各外群的覆盖率。若需停止，在 PANEL 下放入 STOP 文件，下一位点前生效。
已完成的任务请在新副本中重跑。不要将 Ks 直接解释为加倍事件的年代。
"""


def family_kit(folder, plan):
    meta = plan.manifest()
    dest = folder / "PhytoFlow_WGDI_family_plan.zip"
    with zipfile.ZipFile(dest, "x", zipfile.ZIP_DEFLATED) as z:
        z.writestr("plan.json", json.dumps(meta, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
        z.writestr(
            "README.txt",
            FAMILY_HELP
            + "\nCoordinates and FASTA per job\n\nThe annotation slots"
            + KIT_README.split("The annotation slots", 1)[1].split("CAFE5 needs", 1)[0],
        )
        z.writestr("README_zh.txt", FAMILY_ZH)
        z.writestr("run_analysis.py", worker_path().read_bytes())
        z.writestr("run_family.py", worker_path().with_name("family_cli.py").read_bytes())
        z.writestr("build_markers.py", worker_path().with_name("markers.py").read_bytes())
        z.writestr("extend_ks.py", worker_path().with_name("refine.py").read_bytes())
        z.writestr("measure_orthologs.py", worker_path().with_name("ortholog_ks.py").read_bytes())
        z.writestr(
            "comparisons.tsv",
            "index\tleft\tright\tleft_role\tright_role\n"
            + "".join(
                f"{i:02d}\t{a}\t{b}\t{'outgroup' if a in plan.outgroups else 'ingroup'}\t"
                f"{'outgroup' if b in plan.outgroups else 'ingroup'}\n"
                for i, (a, b) in enumerate(plan.pairs, 1)
            ),
        )
        for sp in plan.ingroup + plan.outgroups:
            check(sp.casefold() != "pairs", "物种名 pairs 为保留目录 / 'pairs' is reserved.")
            z.writestr(f"inputs/{sp}/", b"")
        for i in range(len(plan.pairs)):
            z.writestr(f"inputs/pairs/{i + 1:02d}/", b"")
    return dest


def plain_tree(data, scale, outgroups=()):
    t = Tree(data, scale)
    check(t.dated, "CAFE5 需要等时树 / Time tree required.")
    check(scale is not None, "请确认时间树单位 / Confirm Ma per input unit.")
    root = t.ingroup(outgroups)

    def write(n):
        if n.children:
            head = "(" + ",".join(write(c) for c in n.children) + ")"
        else:
            head = n.name
        if n is not root:
            head += ":" + format(n.parent.age - n.age, ".12g")
        return head

    tree = write(root) + ";\n"
    check_time_tree(tree)
    return tree.encode()


def ingroup_counts(raw, tree, outside, zero_ids=None):
    """Explicit opt-in projection of a full count matrix onto a complete subtree."""
    inside = check_time_tree(tree.decode())
    lines = iter(io.StringIO(text(raw)))
    header = next(lines, "").rstrip("\r\n").split("\t")
    names = header[2:]
    check(
        len(names) == len(set(names)) and set(names) in (inside, inside | set(outside)),
        "请提供全树或恰好内群的矩阵 / Supply exactly full-tree or ingroup columns.",
    )
    keep = [i for i, name in enumerate(names, 2) if name in inside]
    table = io.StringIO()

    def emit(row):
        table.write("\t".join(row[:2] + [row[i] for i in keep]) + "\n")

    emit(header)
    dropped, seen = 0, set()
    for i, line in enumerate(lines, 2):
        row = line.rstrip("\r\n").split("\t")
        check(
            len(row) == len(header)
            and row[1].strip()
            and row[1] not in seen
            and all(re.fullmatch(r"[0-9]{1,6}", v) for v in row[2:]),
            f"families.tsv L{i} · check family IDs, columns and counts.",
        )
        seen.add(row[1])
        if any(int(row[k]) for k in keep):
            emit(row)
        else:
            dropped += 1
            if zero_ids is not None:
                zero_ids.append(row[1])
    check(len(seen) > dropped, "内群没有非零家族 / No families left in the ingroup.")
    return table.getvalue().encode(), dropped


def calibrated_tree(data, req):
    """Generate a PAML tree from explicit Ma bounds. No dates or Ks peaks are used as priors."""
    check(
        req.scale is not None and 1e-9 <= req.scale <= 1e7,
        "请确认每个模型单位对应的 Ma / Confirm Ma per model unit.",
    )
    if req.root_on:
        check(set(req.root_on) <= set(req.outgroups), "缺少定根外类群 / Include all rooting outgroups.")
        data = root_topology(data, req.root_on)
    tree = Tree(data)
    tree.ingroup(req.outgroups)
    check(
        len(tree.tips) >= 3 and all(not n.children or len(n.children) == 2 for n in tree.nodes),
        "MCMCTree 需要至少三个物种的二叉树 / Use a binary tree with at least three taxa.",
    )
    check(
        all(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,49}", k) for k in tree.tips),
        "定年需要与比对文件相同的简短英文 ID / Use short ASCII tip IDs matching the alignment.",
    )
    bounds = {a.clade: a for a in req.calibrations}
    check(
        len(bounds) == len(req.calibrations)
        and tree.root.key in bounds
        and all(k in tree.bykey and tree.bykey[k].children for k in bounds),
        "根节点必须有校准，每个内部节点只填一次 / Calibrate the root and use unique internal clades.",
    )

    def render(node, upper=None):
        if not node.children:
            return node.name
        suffix = ""
        a = bounds.get(node.key)
        if a:
            check(
                upper is None or a.lower < upper,
                "后代下界不小于祖先上界 / Incompatible ancestor and descendant bounds.",
            )
            upper = min(upper, a.upper) if upper is not None else a.upper
            lo, hi = (format(v / req.scale, ".12g") for v in (a.lower, a.upper))
            check(0 < float(lo) < float(hi), "校准换算后重合 / Converted bounds are indistinguishable.")
            suffix = f" 'B({lo},{hi})'"
        return "(" + ",".join(render(child, upper) for child in node.children) + ")" + suffix

    return f"{len(tree.tips)} 1\n{render(tree.root)};\n".encode("ascii")


def prepare(req, fetch):
    engine, params = options(req.model_dump())
    task = {"engine": engine, "parameters": params}
    check(not (req.template and req.inputs), "Template tasks do not take input files.")
    building = engine == "dates" and bool(req.calibrations) and not req.template
    check(building or not (req.root_on or req.calibrations), "Only a populated dating job accepts calibrations.")
    check(
        not req.outgroups or (not req.template and engine == "cafe") or building,
        "只允许在完整的 CAFE5 任务中筛选内群 / Ingroup fitting needs a populated CAFE5 task.",
    )
    if req.template:
        return task, {}
    requirements(engine, params, req.inputs)
    payload = {k: fetch(token).data for k, token in req.inputs.items()}
    check(
        sum(map(len, payload.values())) <= 2 * MAX_SOURCE,
        "任务输入超过 96 MiB / Use a server kit for large inputs.",
    )
    for name, raw in payload.items():
        if not name.endswith((".gff", ".pep", ".cds")):
            check(
                not raw.startswith(b"\x1f\x8b"), "注释和 FASTA 支持 gzip / Only annotations and FASTA support gzip."
            )
    if building:
        metadata = [a.model_dump() for a in req.calibrations]
        check(
            len(json.dumps(metadata, ensure_ascii=False).encode()) < 100 * 1024,
            "校准记录太长 / Shorten the calibration records.",
        )
        task["selection"] = dict(
            ma_per_unit=req.scale,
            calibrations=metadata,
            root_on=req.root_on,
            outgroups=req.outgroups,
            tree_sha256=digest(payload["calibrated.tre"]),
        )
        payload["calibrated.tre"] = calibrated_tree(payload["calibrated.tre"], req)
    if engine == "cafe":
        task["selection"] = dict(
            ma_per_unit=req.scale, excluded=req.outgroups, input_hashes={k: digest(v) for k, v in payload.items()}
        )
        payload["time.nwk"] = plain_tree(payload["time.nwk"], req.scale, req.outgroups)
        normalized = io.StringIO()
        original = io.StringIO(text(payload["families.tsv"]))
        task["selection"]["matrix_type"] = family_counts(original, normalized)
        payload["families.tsv"] = normalized.getvalue().encode()
        if req.outgroups:
            removed = []
            table, dropped = ingroup_counts(payload["families.tsv"], payload["time.nwk"], req.outgroups, removed)
            payload["families.tsv"] = table
            task["selection"]["zero_rows_removed"] = dropped
            if removed:
                ids = ("\n".join(removed) + "\n").encode()
                task["selection"]["removed_sha256"] = digest(ids)
                payload["removed_ids.txt"] = ids
        else:
            names = payload["families.tsv"].split(b"\n", 1)[0].decode().split("\t")[2:]
            check(
                set(names) == check_time_tree(payload["time.nwk"].decode()),
                "物种列与时间树不符 / Family columns must match the time-tree tips.",
            )
    return task, payload


def annotation_preview(req, fetch, folder, stats):
    """Run the worker's exact coordinate conversion locally, even without BLAST or WGDI."""
    engine, cfg = options(req.model_dump())
    check(
        engine == "wgdi"
        and not req.template
        and req.inputs
        and set(req.inputs) <= {"a.gff", "b.gff", "a.lens", "b.lens", "a.seqids", "b.seqids"},
        "Expected WGDI annotations.",
    )
    sides = [x for x in ("a", "b") if x + ".gff" in req.inputs]
    check(
        sides and (not cfg["self"] or sides == ["a"]) and all(k[0] in sides for k in req.inputs),
        "请为每一侧输入对应注释 / Check annotation slots.",
    )
    dest = folder / "PhytoFlow_WGDI_coordinates.zip"
    with tempfile.TemporaryDirectory(dir=folder) as tmp, zipfile.ZipFile(dest, "x", zipfile.ZIP_DEFLATED) as z:
        work = Path(tmp)
        seen = set()
        for side in sides:
            name = side + ".gff"
            lens = side + ".lens"
            source = fetch(req.inputs[name])
            path = work / (side + ".input")
            path.write_bytes(source.data)
            kind = cfg["format_" + side]
            mapping = side + ".seqids"
            if mapping in req.inputs:
                contents = fetch(req.inputs[mapping]).data
                (work / mapping).write_bytes(contents)
                z.write(work / mapping, mapping)
            summary = convert_annotation(path, work, side, kind)
            if mapping in req.inputs:
                summary["mapping_sha256"] = digest(contents)
            if (work / (side + ".selection.tsv")).is_file():
                z.write(work / (side + ".selection.tsv"), side + ".selection.tsv")
            if lens in req.inputs:
                (work / lens).write_bytes(fetch(req.inputs[lens]).data)
            ids, derived = validate_gff(work, side)
            check(seen.isdisjoint(ids), "两侧 ID 重叠，请先统一物种前缀 / Add species-specific gene prefixes.")
            seen.update(ids)
            for item in (name, lens):
                z.write(work / item, item)
            stats.append(
                dict(
                    side=side,
                    format=kind,
                    input_sha256=digest(source.data),
                    gff_sha256=digest((work / name).read_bytes()),
                    lens_sha256=digest((work / lens).read_bytes()),
                    genes=len(ids),
                    chromosomes=len(set(ids.values())),
                    derived=derived,
                    examples=list(ids)[:3],
                    **summary,
                )
            )
        z.writestr("audit.json", json.dumps(stats, indent=2, ensure_ascii=False) + "\n")
    return dest


def task_files(task, payload):
    engine = task["engine"]
    names = [
        n for n in FILES[engine] if not (engine == "wgdi" and task["parameters"]["self"] and n.startswith("b."))
    ]
    if "removed_ids.txt" in payload:
        names.append("removed_ids.txt")
    description = f"\nTask: {engine}\nPossible input file names:\n" + "".join(
        f"  inputs/{n}" + (" [included]" if n in payload else "") + "\n" for n in names
    )
    yield "README.txt", (KIT_README + description).encode()
    yield "task.json", json.dumps(task, indent=2, sort_keys=True).encode()
    yield "run_analysis.py", worker_path().read_bytes()
    for name, data in payload.items():
        yield "inputs/" + name, data


def kit(folder, task, payload):
    dest = folder / ("PhytoFlow_" + task["engine"] + "_task.zip")
    with zipfile.ZipFile(dest, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("inputs/", b"")
        for name, data in task_files(task, payload):
            z.writestr(name, data)
    return dest


def extract_result(data, chain=1):
    """Import only allowlisted text members of a result ZIP. No extraction to disk."""
    with DataArchive(data, 1024 * MIB, 80) as archive:
        info = json_object(archive.read("result.json", 256 * 1024))
        check(info.get("schema") == "phytoflow.analysis/1", "Expected a PhytoFlow results.zip.")
        engine, params = options(info)
        files = info.get("outputs")
        stats, notes = info.get("stats"), info.get("notes")
        check(
            isinstance(stats, dict)
            and len(stats) <= 24
            and all(isinstance(v, (int, float, str)) and len(str(v)) < 128 for v in stats.values())
            and isinstance(notes, list)
            and len(notes) <= 32
            and all(isinstance(x, str) and len(x) < 600 for x in notes)
            and isinstance(files, dict),
            "Invalid job metadata.",
        )
        if engine == "wgdi":
            names = {"blocks": "blocks.collinearity", "lens1": "a.lens", "lens2": "b.lens"}
            if "pairs.ks" in files:
                names["ks"] = "pairs.ks"
            if params["ks_limit"]:
                check("ks" in names, "Missing sampled Ks.")
                names["ks_sample"] = "sample.json"
        elif engine == "ml":
            names = {"tree": "ml.treefile"}
            if params["gene_trees"]:
                names["gene_trees"] = "genes.treefile"
        elif engine == "cafe":
            model = "Base" if params["gamma"] == 1 else "Gamma"
            names = {"cafe": model + "_clade_results.txt", "report": model + "_report.cafe", "tree": "time.nwk"}
            if "families.tsv" in files:
                names["orthogroups"] = "families.tsv"
            if model + "_change.tab" in files:
                names["changes"] = model + "_change.tab"
                for label, file in (("counts", "_count.tab"), ("tests", "_family_results.txt")):
                    if model + file in files:
                        names[label] = model + file
        else:
            check(chain in (1, 2), "Select MCMCTree chain 1 or 2.")
            names = {"tree": f"chain{chain}_FigTree.tre"}
            from .mcmc import MAX_BYTES, MAX_VALUES

            traces = {f"chain{i}": f"chain{i}_mcmc.txt" for i in (1, 2)}
            sizes = {f.filename: f.file_size for f in archive.zip.infolist()}
            columns = stats.get("time_parameters")
            if (
                isinstance(columns, int)
                and 1 <= columns <= 127
                and columns * params["samples"] <= MAX_VALUES
                and all(k in files and 0 < sizes.get("outputs/" + k, 0) <= MAX_BYTES for k in traces.values())
            ):
                names.update(traces)
                if stats.get("numbered_tree"):
                    names["clock_nodes"] = "paml_nodes.nwk"
                if params["prior_check"]:
                    priors = {f"prior{i}": f"prior{i}_mcmc.txt" for i in (1, 2)}
                    check(all(k in files for k in priors.values()), "Missing prior-only chains.")
                    group = [*traces.values(), *priors.values()]
                    if (
                        all(0 < sizes.get("outputs/" + k, 0) <= MAX_BYTES for k in priors.values())
                        and sum(sizes["outputs/" + k] for k in group) <= 76 * MIB
                    ):
                        names.update(priors)
        result = {}
        for kind, name in names.items():
            check(isinstance(files.get(name), str), f"Missing expected result: {name}")
            raw = archive.read("outputs/" + name, MAX_SOURCE, files[name])
            text(raw)
            result[kind] = Source(name, raw)
    meta = dict(
        engine=engine, parameters=params, stats=stats, notes=notes, chain=chain if engine == "dates" else None
    )
    if "toolchain" in info:
        meta["toolchain"] = info["toolchain"]
    if engine == "cafe" and isinstance(info.get("selection"), dict):
        hashes = info["selection"].get("input_hashes", {})
        check(isinstance(hashes, dict), "Invalid original input hash record.")
        if "families.tsv" in hashes:
            value = hashes["families.tsv"]
            check(isinstance(value, str) and re.fullmatch("[0-9a-f]{64}", value), "Invalid family table SHA-256.")
            meta["matrix_sha256"] = value
    if engine == "dates" and isinstance(info.get("selection"), dict):
        selection = info["selection"]
        if selection.get("calibrations"):
            cals = selection["calibrations"]
            check(isinstance(cals, list) and len(cals) <= 127, "Invalid calibration record.")
            meta["calibrations"] = [Calibration.model_validate(x).model_dump() for x in cals]
            outside = selection.get("outgroups", [])
            check(
                isinstance(outside, list) and len(outside) <= 128 and all(isinstance(x, str) for x in outside),
                "Invalid dating outgroups.",
            )
            meta["outgroups"] = outside
    return meta, result


def _runtime():
    """Use a system interpreter, never run an uploaded file or accept a command from the UI."""
    env = dict(os.environ)
    for k in ("PYTHONHOME", "PYTHONPATH", "_MEIPASS2"):
        env.pop(k, None)
    if getattr(sys, "frozen", False):
        if "LD_LIBRARY_PATH_ORIG" in env:
            env["LD_LIBRARY_PATH"] = env["LD_LIBRARY_PATH_ORIG"]
        else:
            env.pop("LD_LIBRARY_PATH", None)
    if sys.platform == "win32":
        wsl = Path(os.environ.get("SystemRoot", "C:/Windows")) / "System32" / "wsl.exe"
        check(wsl.is_file(), "WSL 未安装，请下载任务包 / Use a Linux task kit.")
        if env.get("PHYTOFLOW_TOOLS_BIN"):
            env["WSLENV"] = ":".join(filter(None, [env.get("WSLENV"), "PHYTOFLOW_TOOLS_BIN"]))
        return [str(wsl), "--exec", "python3", "-I", "-u", "run_analysis.py"], env
    python = shutil.which("python3")
    check(python, "Python 3.10+ required for external tasks.")
    return [python, "-I", "-u", "run_analysis.py"], env


def read_tail(path, size=1500):
    if path.is_symlink() or not path.is_file():
        return ""
    with path.open("rb") as f:
        f.seek(max(0, path.stat().st_size - size))
        raw = f.read(size)
    data = raw.decode("utf-16-le" if b"\0" in raw else "utf8", "replace")
    return "".join(c for c in data if c in "\n\t" or c.isprintable()).strip()


def metadata(path):
    check(
        path.is_file() and not path.is_symlink() and path.stat().st_size <= 256 * 1024,
        "任务记录不可读 / Invalid job metadata.",
    )
    return json_object(path.read_bytes())


def saved(root, key):
    check(KEY.fullmatch(key), "未知任务 / Unknown task.")
    folder = root / key
    check(
        folder.is_dir() and not folder.is_symlink() and folder.resolve().parent == root.resolve(),
        "任务不存在 / Unknown saved task.",
    )
    engine, _ = options(metadata(folder / "task.json"))
    return folder, engine


def local_state(folder):
    pulse = folder / "heartbeat"
    if pulse.is_file() and not pulse.is_symlink() and -5 <= time.time() - pulse.stat().st_mtime <= STALE_SECONDS:
        return "cancelling" if (folder / "STOP").exists() else "running"
    return "unknown"


def write_terminal(folder, state):
    """Persist a confirmed outcome atomically, including pre-launch failures."""
    tmp = folder / ("receipt_" + secrets.token_hex(6))
    tmp.write_text(json.dumps(state, allow_nan=False), encoding="utf-8")
    tmp.replace(folder / "terminal.json")


def live_local_task(root):
    """A worker can outlive the desktop process. SSH jobs have their own status route."""
    if root.is_dir():
        for folder in root.iterdir():
            if not folder.name.startswith("evo_") or not KEY.fullmatch(folder.name):
                continue
            if (
                folder.is_symlink()
                or not folder.is_dir()
                or (folder / "terminal.json").is_file()
                or not (folder / "task.json").is_file()
            ):
                continue
            if local_state(folder) in ("running", "cancelling"):
                return folder.name
    return None


def history(root):
    if not root.is_dir():
        return []
    entries = []
    for k in sorted((p.name for p in root.iterdir() if KEY.fullmatch(p.name)), key=lambda s: s[4:], reverse=True):
        try:
            folder, engine = saved(root, k)
            ssh = k.startswith("ssh_")
            end = folder / "terminal.json"
            status = metadata(end).get("status") if end.is_file() else "unknown"
            if status not in ("completed", "cancelled", "failed"):
                status = "unknown" if ssh else local_state(folder)
            entries.append(dict(id=k, engine=engine, ssh=ssh, status=status))
        except (OSError, ValueError):
            continue
        if len(entries) >= 50:
            break
    return entries


def verified(path, info):
    from .worker import hash_file

    check(
        path.is_file()
        and not path.is_symlink()
        and path.stat().st_size == info.get("bytes")
        and hash_file(path) == info.get("sha256"),
        "结果包摘要不匹配 / Result ZIP digest mismatch.",
    )
    return path


class LocalJobs:
    """One explicit local worker at a time. Each run has an immutable, fresh working directory."""

    def __init__(self, root):
        self.root = root / "evolution-runs"
        self.lock = threading.Lock()
        self.runs = {}

    def probe(self):
        cmd, env = _runtime()
        # WSL can retain a Windows cwd handle beyond process exit. This read-only
        # check needs no temporary directory or task files.
        script = worker_path()
        try:
            p = subprocess.run(
                [*cmd[:-1], script.name, "--check"],
                cwd=script.parent,
                env=env,
                timeout=45,
                stdin=subprocess.DEVNULL,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
            )
            check(p.returncode == 0, "未找到 WSL 或 Python 环境 / WSL or Python unavailable.")
            return dict(runtime="WSL" if sys.platform == "win32" else "local", tools=json_object(p.stdout))
        except (OSError, subprocess.SubprocessError) as exc:
            raise ValueError("无法连接本地工具环境 / Runtime unavailable. Download a task kit.") from exc

    def start(self, task, payload):
        cmd, env = _runtime()
        with self.lock:
            for key in list(self.runs):
                if self.runs[key][1].poll() is not None and (self.runs[key][0] / "terminal.json").is_file():
                    del self.runs[key]
            check(
                not any(p.poll() is None for _, p, _, _ in self.runs.values()) and not live_local_task(self.root),
                "已有运行中的进化任务，请在任务历史中查看 / Active local analysis. Check job history.",
            )
            key = time.strftime("evo_%Y%m%d_%H%M%S_") + secrets.token_hex(5)
            folder = self.root / key
            folder.mkdir(mode=0o700, parents=True)
            (folder / "inputs").mkdir()
            for name, data in task_files(task, payload):
                (folder / name).write_bytes(data)
            try:
                with (folder / "run.log").open("wb") as stream:
                    p = subprocess.Popen(
                        cmd,
                        cwd=folder,
                        stdin=subprocess.DEVNULL,
                        stdout=stream,
                        stderr=stream,
                        env=env,
                        creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
                    )
            except (OSError, subprocess.SubprocessError) as exc:
                note = "本机任务进程未启动，请检查 Python 或 WSL / Local worker did not start. Check Python or WSL."
                write_terminal(folder, dict(status="failed", elapsed=0, error=note))
                raise ValueError(note) from exc
            self.runs[key] = folder, p, task["engine"], time.monotonic()
            return key

    def inspect(self, key, cancel=False):
        with self.lock:
            check(key.startswith("evo_"), "未知本机任务 / Unknown local job.")
            folder, engine = saved(self.root, key)
            # A wrapper exit or a partial results.zip is not a completion
            # receipt. Use the same atomic record before and after a restart.
            running = self.runs.get(key)
            if running and running[1].poll() is not None:
                del self.runs[key]
                running = None
            terminal = folder / "terminal.json"
            info = metadata(terminal) if terminal.is_file() else {}
            if info:
                status = info.get("status")
                check(status in ("completed", "cancelled", "failed"), "Invalid worker status.")
            elif running:
                status = "cancelling" if (folder / "STOP").exists() else "running"
            else:
                status = local_state(folder)
            if cancel and status == "running":
                (folder / "STOP").touch(exist_ok=True)
                status = "cancelling"
            elapsed = (
                time.monotonic() - running[3] if running else time.time() - (folder / "task.json").stat().st_mtime
            )
            log = read_tail(folder / "run.log")
            if status in ("failed", "unknown"):
                log = (read_tail(folder / "analysis.log") + "\n" + log + "\n" + str(info.get("error", ""))).strip()
            return dict(
                id=key,
                engine=engine,
                status=status,
                folder=str(folder),
                elapsed=info.get("elapsed", max(0, int(elapsed))),
                log=log[-2000:],
                stats=info.get("stats", {}),
                notes=info.get("notes", []),
            )

    def output(self, key):
        status = self.inspect(key)
        check(status["status"] == "completed", "任务未完成 / Task not complete.")
        folder, _ = saved(self.root, key)
        return verified(folder / "results.zip", metadata(folder / "terminal.json"))
