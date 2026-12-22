"""Content-based source attribution shared with the independent project viewer."""

import hashlib
import re

NCBI = "https://www.ncbi.nlm.nih.gov/datasets/genome/"
TAIR = NCBI + "GCF_000001735.4/"
FIVE = [
    TAIR,
    NCBI + "GCF_000309985.2/",
    NCBI + "GCF_000695525.1/",
    NCBI + "GCF_000463585.1/",
    NCBI + "GCF_054855325.1/",
]
NAME, ZH, EN, LINKS = (
    "Brassicales · 5 genomes",
    "五个公开 RefSeq 版本，84 项已完成的上游分析输入。载入后在本机重算图表。树、区块和分支计数来自既有项目。",
    "Five RefSeq assemblies and 84 upstream analysis inputs. Rebuild views locally from previously computed trees, blocks and branch counts.",
    FIVE,
)
CITATION = {"name": NAME, "zh": ZH, "en": EN, "links": LINKS}


ATLAS = {
    "name": "Brassicaceae · 8 species",
    "credit": "Adapted by PhytoFlow from A. O. Owoyemi, S. Sanders, C. A. Chaison, M. A. Marano and C. Casola (2026).",
    "license": "CC BY 4.0",
    "links": [
        "https://doi.org/10.5281/zenodo.24296595",
        "https://doi.org/10.5281/zenodo.24765900",
        "https://doi.org/10.5281/zenodo.22137464",
        "https://creativecommons.org/licenses/by/4.0/",
    ],
    "zh": "按家族标识摘要取样。1,500 个八物种均有记录的根家族。分支增减为重建方向，不代表显著。色带按所选标记的编号排序，颜色指向拟南芥单拷贝成员所在染色体。编号与物理顺序可有差异。",
    "en": "1,500 complete root HOGs sampled by ID digest. Branch counts show directions without significance tests. Tracks use marker ranks colored by the single Arabidopsis thaliana member's chromosome. Ranks can differ from physical order.",
    "methods": "Species tree pruned with corrected node ages. Two CAFE5 5.1.0 fits (1,500 HOGs and a 1,175-HOG subset). MAFFT 7.490 and IQ-TREE 2.0.7 (LG+G4) on 24 single-copy and 8 multi-copy loci. Order runs join at least five pairwise single-copy markers, with rank steps up to five. No bp lengths or Ks are provided. No independent dating was performed.",
}


# Protein identifier -> sequence group and ordinal number. Check against separate
# deposited annotations before projecting any marker. No bp positions are imputed.
ATLAS_TAXA = {
    "BrapaFPsc": ("Brassica rapa", r"Brara\.([A-J])(\d+)", "A{:02d}", 10),
    "Boleracea": ("Brassica oleracea", r"Bo([1-9])g(\d+)", "C{}", 9),
    "TarvensevarMN106": ("Thlaspi arvense", r"TaMN106\.([1-7])G(\d+)", "Chr{:02d}", 7),
    "Athaliana": ("Arabidopsis thaliana", r"AT([1-5])G(\d+)", "Chr{}", 5),
    "Alyrata": ("Arabidopsis lyrata", r"AL([1-8])G(\d+)", "scaffold_{}", 8),
    "Ahalleri": ("Arabidopsis halleri", r"Ah([1-8])G(\d+)", "chr{}", 8),
    "Cneglecta": ("Camelina neglecta", r"Cne0([1-6])g(\d+)", "Chr{}", 6),
    "Aarabicum": ("Aethionema arabicum", r"Aa31LG(\d+)G(\d+)", "LG-{}", 11),
}


def atlas_position(taxon, gene):
    _, pattern, sequence, limit = ATLAS_TAXA[taxon]
    match = re.match(pattern + r"(?:\.|$)", gene)
    if match:
        seq = match[1]
        idx = int(seq) if seq.isdigit() else ord(seq) - ord("A") + 1
        if 1 <= idx <= limit:
            return sequence.format(idx), int(match[2])
    return None


def atlas_ranks(observed, taxon):
    """Repeat the builder's ordering on the credited member IDs, with no imputation."""
    groups = {}
    column = observed.index[taxon]
    for row in observed.cells:
        for member in row.split("\t")[column].split(","):
            gene = member.strip()
            match = atlas_position(taxon, gene)
            if match:
                seq, number = match
                groups.setdefault(seq, []).append((number, gene))
    if len(groups) != ATLAS_TAXA[taxon][3]:
        raise ValueError("Missing marker sequence group in the worked project.")
    result = {}
    for seq, markers in groups.items():
        if len({n for n, _ in markers}) != len(markers):
            raise ValueError("Ambiguous marker order in the worked project.")
        for rank, (_, gene) in enumerate(sorted(markers), 1):
            if gene in result:
                raise ValueError("Duplicate marker in the worked project.")
            result[gene] = seq, rank
    return result


ATLAS_SHA256 = "371a564822a12dfa73996e9b94a5b76e008d398ff3c7dfd7347fa47d231e065a"


def atlas_bytes():
    """Read the bundled example only on explicit entry to the workspace."""
    from pathlib import Path

    try:
        data = Path(__file__).with_name("brassicaceae.pfatlas").read_bytes()
    except OSError as exc:
        raise ValueError("找不到离线示例，请检查安装包 / Offline example unavailable. Check installation.") from exc
    if hashlib.sha256(data).hexdigest() != ATLAS_SHA256:
        raise ValueError("离线示例摘要校验失败，请检查安装包 / Offline example failed its integrity check.")
    return data


def matches_atlas(sources):
    if len(sources) != 32:
        return False
    digests = sorted(hashlib.sha256(item.data).hexdigest() for item in sources.values())
    return hashlib.sha256("\n".join(digests).encode()).hexdigest() == (
        "0f9915ce37de8e55b7455684813cc85000f3530f6f61cd45c3b230f19e5d685c"
    )


def matches_evolution(sources):
    if len(sources) != 84:
        return False
    digests = sorted(hashlib.sha256(item.data).hexdigest() for item in sources.values())
    return (
        hashlib.sha256("\n".join(digests).encode()).hexdigest()
        == "7fdb65fbc75bac21757254d2349b75e05210e613c804b4e13f1ab26d5ba40152"
    )
