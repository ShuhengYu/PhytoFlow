"""Read-only, checksummed local plant examples. No background downloads or user paths."""

from __future__ import annotations

import gzip
import hashlib
import sys
from pathlib import Path
from typing import NamedTuple

from .core.archive_data import json_object
from .evolution.reference import CITATION as EVOLUTION
from .evolution.reference import FIVE, TAIR

GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="
ZS11 = "https://bnaomics.ocri-genomics.net/download/public/reference-genome-sequences-and-gene-annotation/B_napus_cv_ZS11/HZAU_v0/"
GO = "https://geneontology.org/docs/download-go-annotations/"
LEAVES = GEO + "GSE289280"
SEEDS = GEO + "GSE277254"
REFERENCE = {
    "assembly": "TAIR10.1.fna.gz",
    "annotation": "TAIR10.1.gff.gz",
    "agp": "TAIR10.1.agp",
    "sequence_report": "TAIR10.1_assembly_report.txt",
    "assembly_stats": "TAIR10.1_assembly_stats.txt",
    "quast": "TAIR10.1_QUAST_report.tsv",
    "busco_genome": "TAIR10.1_BUSCO_genome_short_summary.txt",
    "busco_genes": "TAIR10.1_BUSCO_proteins_short_summary.txt",
    "busco_genome_table": "TAIR10.1_BUSCO_genome_full_table.tsv",
    "busco_genes_table": "TAIR10.1_BUSCO_proteins_full_table.tsv",
    "repeats": "TAIR10_TE_fragments.bed",
    "functions": "TAIR_gene_terms.tsv.gz",
}


class Citation(NamedTuple):
    name: str
    zh: str
    en: str
    links: list[str]


CITATIONS = {
    "quality": Citation(
        "Arabidopsis thaliana · TAIR10.1",
        "NCBI GCF_000001735.4，7 条序列含细胞器，GFF3、AGP、官方统计、TAIR GO 与 34,856 个转座元件片段。导入 QUAST 5.2.0 与 BUSCO 5.8.3。组装与 27,533 条代表蛋白用同一 viridiplantae_odb10 谱系库。详见输入包中的来源说明。",
        "TAIR10.1 · all records. TAIR GO (2026-05-21, roots excluded) and nuclear transposon fragments only. Imported QUAST 5.2.0 and paired BUSCO 5.8.3 results (425 markers, 2024-01-08).",
        [
            TAIR,
            GO,
            "https://quast.sourceforge.net/docs/manual.html",
            "https://busco.ezlab.org/busco_userguide.html",
            "https://www.arabidopsis.org/api/download-files/download?filePath=Genes%2FTAIR10_genome_release%2FTAIR10_transposable_elements%2FTAIR10_Transposable_Elements.txt",
            "https://www.arabidopsis.org/api/download-files/download?filePath=Genes%2FTAIR10_genome_release%2FTAIR10_gff3%2FTAIR10_GFF3_genes_transposons.gff",
        ],
    ),
    "assembly": Citation(
        "Brassica rapa · B. oleracea",
        "两套 RefSeq 组装的完整序列长度表，GCF_000309985.2 与 GCF_000695525.1。仅含长度。",
        "All record lengths from RefSeq GCF_000309985.2 and GCF_000695525.1. No base counts.",
        FIVE[1:3],
    ),
    "pan": Citation(
        "Brassica oleracea · Bayer et al.",
        "86 份甘蓝材料，全部 58,315 个位点。原表为二元存在或缺失，不能推断多拷贝剂量。软核心阈值默认 90%。",
        "All 58,315 loci across 86 accessions. Binary presence cannot establish copy dosage. Initial soft-core cutoff 90%.",
        ["https://github.com/AppliedBioinformatics/Brassica_oleracea_rapa_napus_code"],
    ),
    "panfamily": Citation(
        "Brassicales · TCP / WRKY / NAC",
        "将拟南芥家族命中的蛋白登录号匹配到五物种 OrthoFinder 根节点，保留对应的 153 个 HOG。其他物种计数来自成员表，未逐个复核结构域。",
        "153 root HOGs anchored by Arabidopsis protein accessions. Counts in other taxa are memberships, not independent domain validations.",
        FIVE,
    ),
    "family": Citation(
        "WRKY · TAIR10.1 / ZS11",
        "拟南芥 72 个与油菜 275 个 PF03106 候选成员。来源为 TAIR10.1 和 BnaOmics HZAU v0。计数依赖参考版本和筛选标准。",
        "PF03106 candidates from Arabidopsis TAIR10.1 (72) and B. napus HZAU v0 (275). Counts depend on reference and filters.",
        [TAIR, ZS11],
    ),
    "tcp": Citation(
        "Arabidopsis thaliana · TCP",
        "TAIR10.1 全参考。复用 PF03634.21 命中和 MAFFT 比对，核对 24 条蛋白并重算下游特征。",
        "TAIR10.1. Check 24 proteins against stored PF03634.21 hits and MAFFT alignment, then recompute downstream features.",
        [TAIR, "https://www.ebi.ac.uk/interpro/entry/pfam/PF03634/"],
    ),
    "evolution": Citation(**EVOLUTION),
    "leaves": Citation(
        "Arabidopsis thaliana · PRJNA1222333",
        "野生型叶片，45 天对 25 天，各 3 个样本。使用 HISAT2 与 featureCounts 生成的计数和去除根术语的 TAIR GO。重新计算差异表达和富集。",
        "Wild-type leaves, day 45 vs day 25, three libraries each. Recompute from HISAT2/featureCounts counts and TAIR GO (2026-05-21, roots excluded).",
        ["https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1222333", LEAVES, GO],
    ),
    "rna": Citation(
        "Arabidopsis thaliana · GSE289280",
        "作者计数矩阵的 10 个野生型样本，45 天对 25 天，各 5 个重复。与双组页选用的 6 个样本有重叠。",
        "Author counts, 5 wild-type libraries per day (45 vs 25). Overlaps with the six-library two-group example.",
        [LEAVES],
    ),
    "rna_seed": Citation(
        "Brassica napus · GSE277254 · JY1605",
        "油菜 JY1605 的 15 份文库，全部 100,919 行。四种萌发条件分别与干种子 DS 对比，每组 3 个生物学重复。时间、温度和萌发状态会共同影响结果，不能据此单独估计温度效应。",
        "JY1605, 15 libraries, all 100,919 rows. Four germination conditions vs dry seeds (DS), three biological replicates each. Time, temperature and germination status are not separable in these contrasts.",
        [SEEDS],
    ),
    "evidence": Citation(
        "GSE289280 · DESeq2 / edgeR / Python",
        "同一批 10 个野生型样本的三份拟合，45 天对 25 天。三份均使用全部 37,336 行输入。表达矩阵单位为 CPM。成员表为 TAIR10.1 的 TCP 候选。",
        "Three fits on the same 37,336 input rows and 10 WT libraries (45 vs 25 days). Expression is CPM. TCP candidates from TAIR10.1.",
        [LEAVES, TAIR],
    ),
    "network": Citation(
        "Brassica napus · GSE277254",
        "油菜萌发的 30 个文库，共两个材料。按表达过滤后选 1,800 个基因建网，导出 30,000 条边。温度、时间和材料效应需分别核对。",
        "30 germination libraries from two lines. Network of 1,800 retained genes and 30,000 exported edges. Time, temperature and genotype can be confounded.",
        [SEEDS],
    ),
}
# Compare the two raw input tables individually, so the origin remains verifiable
# when a saved project is opened without the optional public data pack.
TABLE_HASHES = {
    "assembly": {
        "primary": "1689dc05334c6f75d0ace8186a947192d6ea573c8bd1785e3be76053e750f6c5",
        "secondary": "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    },
    "family": {
        "primary": "4db962824dfb4256cb73bdafc11ece3623fb6a17718222a3700ceea90b3d3aac",
        "secondary": "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    },
    "network": {
        "primary": "2ca7510931a1f35befc7892634bd50188091e5db1eb49557ccf21a7cff0d88d2",
        "secondary": "8c854c8b21c7b87e2a174055bae399201c58338c972b27caed6201e1ceb07231",
    },
    "pan": {
        "primary": "80f03c587eb63a9266e52c476b6284d51cf15144c87d90a231303bb02a98ac15",
        "secondary": "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    },
    "panfamily": {
        "primary": "aac0af7d8a086df94e00a52b1de73adb987b8a44c0ef86fbee574cae9e092db2",
        "secondary": "c28ebf51ab903e7303423da2bf325edc8b46529a66e2ba846619f9be1d05297a",
    },
    "rna": {
        "primary": "cbdc7bdd2ec51e06ea2549187b66df844d03609a240186606a4459e98302bb1c",
        "secondary": "28fb31c03e3548cfd8421b357464b0ba747f40a21ced5bf7a692044d2e9802b9",
    },
    "rna_seed": {
        "primary": "c1aa3267367714bc855d7187b25670c4dca0e7b402439cc58ec1faa3da8fefce",
        "secondary": "c92e4288686bb885fd75517dfa3815fcf5e26ab72d05ad881187ac0089b9c243",
    },
}
TABLES = frozenset(TABLE_HASHES)
INDEX_SHA256 = "11156a7322b85c8b2db1977f58fcb20a1c7328ecabf1d7842002a1409410f958"


def identify_tables(key: str, primary: str, secondary: str):
    observed = {
        k: hashlib.sha256(v.encode()).hexdigest()
        for k, v in (("primary", primary), ("secondary", secondary))
    }
    if observed != TABLE_HASHES.get(key):
        raise ValueError("Study tables changed / 原表已变化，请作为本机数据分析")
    return {**CITATIONS[key]._asdict(), "table_sha256": observed}


def verified_index():
    index = root() / "index.json"
    if index.is_symlink() or not index.is_file() or index.stat().st_size > 64 * 1024:
        raise ValueError(
            "Local study pack unavailable / 请使用包含真实案例包的桌面预览版"
        )
    raw = index.read_bytes()
    if hashlib.sha256(raw).hexdigest() != INDEX_SHA256:
        raise ValueError("Example index checksum failed / 案例清单校验失败")
    return json_object(raw)


def available():
    try:
        return bool(verified_index())
    except (ValueError, OSError):
        return False


def tool_for(key):
    return "rna" if key == "rna_seed" else key


def root() -> Path:
    base = Path(__file__).resolve().parents[1]
    return (base if getattr(sys, "frozen", False) else base / "build") / "plant_studies"


def asset(name: str) -> Path:
    """Use only internal, fixed filenames in an optional offline data pack."""
    folder = root()
    if Path(name).name != name or not (folder / "index.json").is_file():
        raise ValueError(
            "Local study pack unavailable / 请使用包含真实案例包的桌面预览版"
        )
    entry = verified_index().get(name)
    path = folder / name
    if (
        not isinstance(entry, dict)
        or path.is_symlink()
        or not path.is_file()
        or not 0 < path.stat().st_size == entry.get("size") <= 96 * 1024**2
    ):
        raise ValueError("Missing example file / 案例文件不完整")
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(chunk)
    if digest.hexdigest() != entry.get("sha256"):
        raise ValueError("Example checksum failed / 案例文件校验失败")
    return path


def research_input(key):
    if key not in TABLES:
        raise ValueError("Unknown study / 无此案例")
    with gzip.open(asset(key + ".json.gz")) as f:
        raw = f.read(24 * 1024**2 + 1)
    if len(raw) > 24 * 1024**2:
        raise ValueError("Study too large / 案例超出容量")
    tables = json_object(raw)
    identify_tables(key, tables["primary"], tables.get("secondary", ""))
    if key == "pan":
        tables["matrix_type"] = "presence"
    return tables


def provenance(key, names):
    index = verified_index()
    return {**CITATIONS[key]._asdict(), "files": {n: index[n] for n in names}}


def evidence_source(key):
    return "GCF_000001735.4" if key == "family" else "GSE289280"


def evidence():
    from phytoflow.evidence.analysis import Inputs, Settings
    from phytoflow.evidence.inputs import parse_source

    labels = ["DESeq2", "edgeR", "Python moderated t"]

    def load(kind, name):
        return parse_source(
            kind,
            name,
            asset(name).read_bytes(),
            {"demo": False, "source": evidence_source(kind), **({"unit": "CPM"} if kind=="matrix" else {})},
        )

    fits = tuple(load("fit", n + ".tsv.gz") for n in ("DESeq2", "edgeR", "moderated"))
    return Inputs(
        fits, load("family", "TCP_members.tsv"), load("matrix", "WT10_CPM.tsv.gz")
    ), Settings(labels=labels, top=10)


# Match imported public inputs by verified contents, never by a user-supplied study name.
# These digests also allow old result archives to be recognized without an offline pack.
EVIDENCE_TSV = {
    "fit_1": "1551c805def17e355802fbc233e9e2273a23fb16ce931422e21a6c908fcea179",
    "fit_2": "40f2a800c5b3993276e3dc40856b13cd1d670741a07064123e29806b18ff232d",
    "fit_3": "af8bab4e17593a031d3fd62d73e101878cb57d97d51a549ba1b668858ff3b711",
    "family": "f5d090fd54b3fc2541f7068cbf56e0b21852bab94312922d15e2f8a65515d9aa",
    "matrix": "087801e609f85b9c7aa79b86bf4f3c81216b8dd8dd7ff2fee72019a6b0cd544e",
}


def matches_network(hashes):
    if not hashes:
        return False
    checks = sorted(
        k + " " + v
        for k, v in hashes.items()
        if k.endswith((".tsv", ".txt")) and k != "README.txt"
    )
    return (
        hashlib.sha256("\n".join(checks).encode()).hexdigest()
        == "c53c6b953455bd2cf9123d6281602e7464c8470320af3b665deacca3539cacd4"
    )
