"""Content-based source attribution shared with the independent project viewer."""

import hashlib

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


def matches_evolution(sources):
    if len(sources) != 84:
        return False
    digests = sorted(hashlib.sha256(item.data).hexdigest() for item in sources.values())
    return (
        hashlib.sha256("\n".join(digests).encode()).hexdigest()
        == "7fdb65fbc75bac21757254d2349b75e05210e613c804b4e13f1ab26d5ba40152"
    )
