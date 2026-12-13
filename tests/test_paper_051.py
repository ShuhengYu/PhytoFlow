"""Check the committed paper without LaTeX, Word, laboratory data or network access."""
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
import zipfile

import pytest


ROOT = Path(__file__).resolve().parents[1]
M = ROOT / "manuscript"
D = ROOT / "docs/review_v0.5.1"
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


@pytest.mark.parametrize("source,word,tex,n_tables,n_figs", [
    ("PhytoFlow_Manuscript_Draft", "PhytoFlow_Manuscript", "PhytoFlow_Manuscript", 3, 4),
    ("Supplementary_Information", "PhytoFlow_Supplementary_Information", "Supplementary_Information", 12, 1),
])
def test_paper_sources_and_exports(source,word,tex,n_tables,n_figs):
    md = (M/f"{source}.md").read_text(encoding="utf8")
    assert not re.search(r"cold.stress|gold.standard|/dm1/|Insert National|corresponding_email",md,re.I)
    t = (M/"latex"/f"{tex}.tex").read_text(encoding="utf8")
    with zipfile.ZipFile(M/"word"/f"{word}.docx") as z:
        doc = ET.fromstring(z.read("word/document.xml"))
        pictures = {z.read(p) for p in z.namelist() if p.startswith("word/media/")}
    text = ["".join(s.text or "" for s in p.iter(W+"t")) for p in doc.iter(W+"p")]
    figures = re.findall(r"!\[.*?\]\((figures/[^)]+\.png)\)", md)
    assert n_tables == len(list(doc.iter(W+"tbl"))) == t.count(r"\begin{tabular}")
    assert len(figures) == n_figs == t.count(r"\includegraphics")
    assert pictures == {(M/p).read_bytes() for p in figures}
    with zipfile.ZipFile(M/"latex/PhytoFlow_Overleaf_Bundle.zip") as z:
        assert z.read(tex+".tex").decode().splitlines() == t.splitlines()
        for f in figures:
            assert "{"+f+"}" in t
            assert z.read(f) == (M/f).read_bytes() == (M/"latex"/f).read_bytes()
    expected = []
    for line in md.splitlines():
        if not line.strip() or line.startswith("<!--"):
            continue
        if line.startswith("|"):
            if not line.startswith("| ---"):
                expected.extend(x.strip().replace(r"\|","|") for x in re.split(r"(?<!\\)\|",line[1:-1]))
        elif line.startswith("!["):
            expected.append(line[2:line.index("](")])
        else:
            expected.append(line.lstrip("# "))
    assert [s for s in text if s] == expected
    flat = t.replace(r"\_\allowbreak{}", "_").replace(r"\textbar{}", "|").replace(r"\textless{}", "<")
    flat = flat.replace(r"\%", "%").replace(r"\&", "&").replace("---","—").replace("--","–").replace("-{}-","--")
    flat = re.sub(r"\\url\{([^}]+)\}",r"\1",flat)
    for s in expected:
        s = s.replace("’","'")
        assert s in flat, s


def test_accession_table_and_numeric_snapshot():
    md = (M/"Supplementary_Information.md").read_text(encoding="utf8")
    data = json.loads((D/"validation.json").read_text(encoding="utf8"))
    assert len(data["samples"]) == 12 and len(data["wt"]) == 10
    for s in data["samples"]:
        assert f"| {s['sample']} | {s['run']} | {s['biosample']} | {int(s['pairs']):,} | {int(s['bytes']):,} |" in md
    for sample,(geo,total,match1,match2,runs) in data["wt"].items():
        assert match1 and match2 and f"| {sample} | {geo} | {runs[0]} | {total:,} |" in md
    main = (M/"PhytoFlow_Manuscript_Draft.md").read_text(encoding="utf8")
    for pair in data["compare"]:
        assert f"| {pair['shared']:,} | {pair['union']:,} | {pair['j']:.4f} | {pair['n']:,} |" in main
        assert pair["opposite"] == 0
    for name in ("4cf09a","4bd7d6","7c7a66","c7b73b","e75a3e"):
        assert f"{data['de'][name]['sig']:,}" in main
    for name in ("ok","ok_annotated","all"):
        assert str(data["ora"][name]["sig"]) in main
    assert "186" in main and "105" in main and "65 of 127" in md
