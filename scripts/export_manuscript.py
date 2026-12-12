"""Export the two canonical Markdown sources as Word and self-contained LaTeX.

Supported blocks: headings, plain paragraphs, pipe tables and captioned PNGs.
Only figures explicitly linked from the Markdown enter the Overleaf archive.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import re
import shutil
import zipfile

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

M = Path(__file__).resolve().parents[1] / "manuscript"
TEX, WORD = M / "latex", M / "word"
URL = "https://github.com/ShuhengYu/PhytoFlow"
SOURCES = [("PhytoFlow_Manuscript_Draft", "PhytoFlow_Manuscript", "PhytoFlow_Manuscript"),
           ("Supplementary_Information", "Supplementary_Information", "PhytoFlow_Supplementary_Information")]


def blocks(source):
    for raw in re.split(r"\n\s*\n", source.strip()):
        if re.fullmatch(r"<!-- (auto \w+|end) -->", raw):
            continue
        if raw.startswith("|"):
            rows = [[v.strip().replace(r"\|", "|") for v in re.split(r"(?<!\\)\|", row.strip()[1:-1])]
                    for row in raw.splitlines()]
            if (len(rows) < 3 or not all(re.fullmatch(":?-{3,}:?", c) for c in rows[1])
                    or any(len(r) != len(rows[0]) for r in rows)):
                raise ValueError(f"Malformed table {raw[:70]}")
            yield "table", [rows[0], *rows[2:]]
        elif raw.startswith("!["):
            match = re.fullmatch(r"!\[(.+?)\]\((figures/[\w.-]+\.png)\)", raw)
            if not match or not (M / match[2]).is_file():
                raise ValueError(f"Malformed figure or missing file {raw}")
            yield "image", (match[1],match[2])
        elif raw.startswith("#"):
            level, label = raw.split(" ", 1)
            if level not in ("#", "##", "###"):
                raise ValueError(raw)
            yield level, label
        else:
            yield "text", " ".join(raw.splitlines())


def widths(rows):
    lens = [max(6,min(30,max(len(c) for c in col))) for col in zip(*rows)]
    if len(lens) == 3:
        lens = [19,31,50]
    elif rows[0][0] == "Element":
        lens = [20,16,37,27]
    elif rows[0][0] == "Species":
        lens = [19,9,12,12,12,12,12,12]
    elif rows[0][0] == "Route":
        lens = [17,12,12,11,11,11,13,13]
    elif rows[0][0] == "Crop":
        lens = [14,13,13,13,11,9,12,15]
    return [w/sum(lens) for w in lens]


def word(parts, path):
    doc = Document()
    doc.core_properties.author = "Shuheng Yu and Xiaoming Song"
    doc.core_properties.title = parts[0][1]
    s = doc.sections[0]
    s.page_width, s.page_height = Inches(8.27), Inches(11.69)
    s.left_margin = s.right_margin = Inches(.91)
    s.top_margin = s.bottom_margin = Inches(.86)
    for label, size, color in (("Normal",11,"192C3B"), ("Heading 1",19,"12334D"),
                               ("Heading 2",15,"153C59"), ("Heading 3",12,"126962")):
        f = doc.styles[label].font
        f.name = "Cambria" if label=="Normal" else "Calibri"
        f.size, f.color.rgb = Pt(size), RGBColor.from_string(color)
    fmt = doc.styles["Normal"].paragraph_format
    fmt.line_spacing = 1.12
    fmt.space_after = Pt(6)
    hdr = s.header.paragraphs[0].add_run("PHYTOFLOW     /     "+("SUPPLEMENTARY INFORMATION" if "Supplementary" in path.name else "RESEARCH SOFTWARE"))
    hdr.font.name, hdr.font.size = "Calibri", Pt(9)
    hdr.font.color.rgb = RGBColor.from_string("126962")
    footer = s.footer.paragraphs[0]
    footer.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    field = OxmlElement("w:fldSimple")
    field.set(qn("w:instr"),"PAGE")
    footer._p.append(field)
    refs = False
    for ix,(kind, body) in enumerate(parts):
        if kind=="table":
            table = doc.add_table(rows=len(body), cols=len(body[0]))
            table.autofit = False
            for col, frac in zip(table.columns,widths(body)):
                col.width = Inches(frac*6.43)
            for i,(row, values) in enumerate(zip(table.rows,body)):
                pr = row._tr.get_or_add_trPr()
                pr.append(OxmlElement("w:cantSplit"))
                if i==0:
                    pr.append(OxmlElement("w:tblHeader"))
                for cell, col, val in zip(row.cells,table.columns,values):
                    cell.width = col.width
                    fill = OxmlElement("w:shd")
                    fill.set(qn("w:fill"), "18475E" if i==0 else ("EBF2F4" if i%2 else "F8FAFB"))
                    cell._tc.get_or_add_tcPr().append(fill)
                    p = cell.paragraphs[0]
                    p.paragraph_format.line_spacing = 1.0
                    p.paragraph_format.space_before = p.paragraph_format.space_after = Pt(3)
                    p.paragraph_format.keep_with_next = i < len(body)-1
                    r = p.add_run(val)
                    r.bold = i==0
                    r.font.name, r.font.size = "Calibri", Pt(9 if len(values)>=7 else 9.5)
                    if i==0:
                        r.font.color.rgb = RGBColor.from_string("FFFFFF")
        elif kind=="image":
            caption, img = body
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.keep_with_next = True
            p.add_run().add_picture(str(M/img), width=Inches(6.16))
            p = doc.add_paragraph()
            p.paragraph_format.keep_together = True
            r = p.add_run(caption)
            r.font.name, r.font.size = "Calibri", Pt(10)
            r.font.color.rgb = RGBColor.from_string("145967")
        elif kind=="text":
            p = doc.add_paragraph(body)
            if ix + 1 < len(parts) and parts[ix+1][0] == "table":
                p.paragraph_format.keep_with_next = True
            if refs:
                p.paragraph_format.keep_together = True
                p.runs[0].font.size = Pt(10)
        else:
            refs = body=="References"
            p = doc.add_heading(body, level=len(kind))
            p.paragraph_format.keep_with_next = True
    doc.save(path)
    check = Document(path)
    if [[ [c.text for c in row.cells] for row in t.rows] for t in check.tables] != [b for k,b in parts if k=="table"]:
        raise ValueError("Word table content mismatch")
    if [p.text for p in check.paragraphs if p.text] != [b[0] if k=="image" else b for k,b in parts if k!="table"]:
        raise ValueError("Word paragraph mismatch")
    if len(check.inline_shapes) != sum(k=="image" for k,b in parts):
        raise ValueError("Word figure count mismatch")


def esc(text):
    chars = {"_":r"\_\allowbreak{}", "\\":r"\textbackslash{}", "|": r"\textbar{}", "<":r"\textless{}", ">":r"\textgreater{}",
             "–":"--", "—":"---", "’":"'", "‘":"'", "“":"``", "”":"''"}
    return "".join(chars.get(c, "\\"+c if c in "%$&_#{}" else c) for c in text)


def latex(parts):
    lines = [r"""\documentclass[11pt,a4paper]{article}
\usepackage[margin=24mm]{geometry}
\usepackage{graphicx,booktabs,tabularx,array,url}
\setlength{\parindent}{0pt}
\setlength{\parskip}{5pt}
\setlength{\emergencystretch}{3em}
\raggedbottom
\begin{document}"""]
    for k, b in parts:
        if k=="table":
            spec = "".join(r">{\raggedright\arraybackslash}p{"+f"{w*.998:.5f}"+r"\textwidth}" for w in widths(b))
            # Allow for cell padding while fitting the full width.
            spec = spec.replace(r"\textwidth",r"\linewidth")
            lines.append(r"{\small\setlength{\tabcolsep}{2pt}\renewcommand{\arraystretch}{1.18}")
            lines.append(r"\setlength{\linewidth}{\dimexpr\textwidth-"+str(4*len(b[0]))+r"pt\relax}")
            lines.append(r"\begin{tabular}{"+spec+r"}\toprule")
            for i, row in enumerate(b):
                lines.append(" & ".join((r"\textbf{"+esc(c)+"}" if not i else esc(c)) for c in row)+r" \\")
                if not i:
                    lines.append(r"\midrule")
            lines.extend([r"\bottomrule\end{tabular}\par}", ""])
        elif k=="image":
            caption, img = b
            lines.append(r"\begin{minipage}{\textwidth}\centering\includegraphics[width=.96\textwidth]{"+
                         img+r"}\par\raggedright\small "+esc(caption)+r"\end{minipage}\par")
        elif k=="text":
            # Avoid TeX turning literal command-line options into en dashes.
            lines.append("".join(r"\url{"+v+"}" if v.startswith("https://") else "-{}-" if v=="--" else esc(v)
                                 for v in re.split(r"(https://[^\s]+(?<!\.)|(?<!\S)--(?=[a-z]))",b)))
            lines.append("")
        else:
            lines.append({"#":r"\section*{","##":r"\subsection*{","###":r"\subsubsection*{"}[k]+esc(b)+"}")
    return "\n".join([*lines, r"\end{document}", ""])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo-url", default=URL)
    args = ap.parse_args()
    WORD.mkdir(exist_ok=True)
    (TEX/"figures").mkdir(parents=True,exist_ok=True)
    files = []
    for source, tex, doc in SOURCES:
        md = (M/(source+".md")).read_text(encoding="utf-8").replace(URL,args.repo_url)
        parts = list(blocks(md))
        word(parts,WORD/(doc+".docx"))
        path = TEX/(tex+".tex")
        path.write_text(latex(parts),encoding="utf-8",newline="\n")
        files.append(path)
        for k,b in parts:
            if k=="image":
                path = TEX/b[1]
                shutil.copyfile(M/b[1],path)
                files.append(path)
        print(source, "tables", sum(k=="table" for k,b in parts), "figures", sum(k=="image" for k,b in parts))
    bundle = TEX/"PhytoFlow_Overleaf_Bundle.zip"
    with zipfile.ZipFile(bundle,"w",compression=zipfile.ZIP_DEFLATED) as z:
        for p in dict.fromkeys(files):
            z.write(p,p.relative_to(TEX).as_posix())
    with zipfile.ZipFile(bundle) as z:
        for p in files:
            if z.read(p.relative_to(TEX).as_posix()) != p.read_bytes():
                raise ValueError("Overleaf content mismatch")


if __name__ == "__main__":
    main()
