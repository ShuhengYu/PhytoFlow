#!/usr/bin/env python3
"""One-click Academic Manuscript Exporter for PhytoFlow v0.5.0 (Word .docx + LaTeX .tex/.bib + Overleaf ZIP).

Usage:
    python scripts/export_manuscript.py --repo-url https://github.com/ShuhengYu/PhytoFlow
"""

from __future__ import annotations

import argparse
import re
import shutil
import zipfile
from pathlib import Path
from typing import List, Sequence, Tuple

from docx import Document
from docx.enum.table import WD_ALIGN_VERTICAL, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor

ROOT = Path(__file__).resolve().parent.parent
MANUSCRIPT_DIR = ROOT / "manuscript"
FIGS_DIR = MANUSCRIPT_DIR / "figures"
WORD_DIR = MANUSCRIPT_DIR / "word"
LATEX_DIR = MANUSCRIPT_DIR / "latex"

DEFAULT_REPO_URL = "https://github.com/ShuhengYu/PhytoFlow"

# =============================================================================
# Shared Styling Helpers for Publication-Grade Word (.docx)
# =============================================================================


def _set_cell_margins(cell, top=80, bottom=80, left=105, right=105) -> None:
    tcPr = cell._tc.get_or_add_tcPr()
    tcMar = OxmlElement("w:tcMar")
    for m, val in (("top", top), ("bottom", bottom), ("left", left), ("right", right)):
        node = OxmlElement(f"w:{m}")
        node.set(qn("w:w"), str(val))
        node.set(qn("w:type"), "dxa")
        tcMar.append(node)
    tcPr.append(tcMar)


def _set_cell_shading(cell, fill_hex: str) -> None:
    tcPr = cell._tc.get_or_add_tcPr()
    tcPr.append(parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>'))


def _set_three_line_table(table) -> None:
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '<w:top w:val="single" w:sz="12" w:space="0" w:color="1E293B"/>'
        '<w:bottom w:val="single" w:sz="12" w:space="0" w:color="1E293B"/>'
        '<w:left w:val="none"/>'
        '<w:right w:val="none"/>'
        '<w:insideH w:val="single" w:sz="4" w:space="0" w:color="E2E8F0"/>'
        '<w:insideV w:val="none"/>'
        "</w:tblBorders>"
    )
    tblPr.append(borders)
    hdr_row = table.rows[0]
    trPr = hdr_row._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:tblHeader"))
    for cell in hdr_row.cells:
        tcPr = cell._tc.get_or_add_tcPr()
        tcPr.append(
            parse_xml(
                f'<w:tcBorders {nsdecls("w")}>'
                '<w:bottom w:val="single" w:sz="8" w:space="0" w:color="334155"/>'
                "</w:tcBorders>"
            )
        )


def _add_page_number_footer(section) -> None:
    footer = section.footer
    p = footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r1 = p.add_run("Page ")
    r1.font.name = "Times New Roman"
    r1.font.size = Pt(9)
    r1.font.color.rgb = RGBColor(0x64, 0x74, 0x8B)
    fld = parse_xml(
        f'<w:fldSimple {nsdecls("w")} w:instr="PAGE">'
        '<w:r><w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman"/>'
        '<w:sz w:val="18"/><w:color w:val="64748B"/></w:rPr><w:t>1</w:t></w:r>'
        "</w:fldSimple>"
    )
    p._p.append(fld)


def _add_rich_runs(paragraph, text: str, base_size: float = 10.5, base_color: RGBColor | None = None) -> None:
    token_re = re.compile(r"(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`|\^\{[^}]+\}|_\{[^}]+\})")
    pos = 0
    for m in token_re.finditer(text):
        if m.start() > pos:
            r = paragraph.add_run(text[pos : m.start()])
            r.font.name = "Times New Roman"
            r.font.size = Pt(base_size)
            if base_color:
                r.font.color.rgb = base_color
        tok = m.group(0)
        if tok.startswith("**"):
            r = paragraph.add_run(tok[2:-2])
            r.bold = True
            r.font.name = "Times New Roman"
            r.font.size = Pt(base_size)
        elif tok.startswith("*"):
            r = paragraph.add_run(tok[1:-1])
            r.italic = True
            r.font.name = "Times New Roman"
            r.font.size = Pt(base_size)
        elif tok.startswith("`"):
            r = paragraph.add_run(tok[1:-1])
            r.font.name = "Consolas"
            r.font.size = Pt(max(8.3, base_size - 1.0))
            r.font.color.rgb = RGBColor(0x0F, 0x4C, 0x5C)
        elif tok.startswith("^{"):
            r = paragraph.add_run(tok[2:-1])
            r.font.name = "Times New Roman"
            r.font.size = Pt(base_size)
            r.font.superscript = True
        elif tok.startswith("_{"):
            r = paragraph.add_run(tok[2:-1])
            r.font.name = "Times New Roman"
            r.font.size = Pt(base_size)
            r.font.subscript = True
        if base_color and not tok.startswith("`"):
            r.font.color.rgb = base_color
        pos = m.end()
    if pos < len(text):
        r = paragraph.add_run(text[pos:])
        r.font.name = "Times New Roman"
        r.font.size = Pt(base_size)
        if base_color:
            r.font.color.rgb = base_color


def _init_academic_doc(running_header: str) -> Document:
    doc = Document()
    for sec in doc.sections:
        sec.top_margin = Inches(0.88)
        sec.bottom_margin = Inches(0.88)
        sec.left_margin = Inches(0.92)
        sec.right_margin = Inches(0.92)
        sec.different_first_page_header_footer = True
        hdr = sec.header.paragraphs[0]
        hdr.alignment = WD_ALIGN_PARAGRAPH.RIGHT
        rh = hdr.add_run(running_header)
        rh.font.name = "Times New Roman"
        rh.font.size = Pt(9)
        rh.italic = True
        rh.font.color.rgb = RGBColor(0x64, 0x74, 0x8B)
        _add_page_number_footer(sec)

    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(10.5)
    normal.paragraph_format.line_spacing = 1.18
    normal.paragraph_format.space_after = Pt(5)
    return doc


def _add_h1(doc: Document, title: str) -> None:
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(13)
    p.paragraph_format.space_after = Pt(5)
    p.paragraph_format.keep_with_next = True
    r = p.add_run(title)
    r.bold = True
    r.font.name = "Times New Roman"
    r.font.size = Pt(13)
    r.font.color.rgb = RGBColor(0x06, 0x4E, 0x3B)


def _add_h2(doc: Document, title: str) -> None:
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(9)
    p.paragraph_format.space_after = Pt(3)
    p.paragraph_format.keep_with_next = True
    _add_rich_runs(p, f"**{title}**", base_size=11.0, base_color=RGBColor(0x0F, 0x17, 0x2A))


def _add_body(doc: Document, text: str, space_after: float = 5.0, justify: bool = True) -> None:
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY if justify else WD_ALIGN_PARAGRAPH.LEFT
    p.paragraph_format.space_after = Pt(space_after)
    _add_rich_runs(p, text, base_size=10.4)


def _add_bullet(doc: Document, text: str) -> None:
    p = doc.add_paragraph(style="List Bullet")
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.space_after = Pt(3)
    _add_rich_runs(p, text, base_size=10.1)


def _add_table(doc: Document, caption: str, headers: Sequence[str], rows: Sequence[Sequence[str]], font_size: float = 8.4) -> None:
    cap = doc.add_paragraph()
    cap.paragraph_format.space_before = Pt(9)
    cap.paragraph_format.space_after = Pt(4)
    cap.paragraph_format.keep_with_next = True
    _add_rich_runs(cap, caption, base_size=9.5, base_color=RGBColor(0x0F, 0x17, 0x2A))

    tbl = doc.add_table(rows=1 + len(rows), cols=len(headers))
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = True
    _set_three_line_table(tbl)

    for j, h in enumerate(headers):
        cell = tbl.rows[0].cells[j]
        _set_cell_shading(cell, "F1F5F9")
        _set_cell_margins(cell, 65, 65, 75, 75)
        cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
        p = cell.paragraphs[0]
        p.paragraph_format.space_after = Pt(0)
        _add_rich_runs(p, f"**{h}**", base_size=font_size)

    for i, row in enumerate(rows):
        bg = "FAFCFF" if i % 2 == 1 else "FFFFFF"
        for j, val in enumerate(row):
            cell = tbl.rows[i + 1].cells[j]
            if bg != "FFFFFF":
                _set_cell_shading(cell, bg)
            _set_cell_margins(cell, 50, 50, 75, 75)
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
            p = cell.paragraphs[0]
            p.paragraph_format.space_after = Pt(0)
            _add_rich_runs(p, val, base_size=font_size)

    sp = doc.add_paragraph()
    sp.paragraph_format.space_after = Pt(4)


def _add_figure(doc: Document, img_paths: List[Tuple[Path, float]], caption: str) -> None:
    for img_path, width_in in img_paths:
        if not img_path.exists():
            raise FileNotFoundError(f"Required figure missing: {img_path}")
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.space_before = Pt(8)
        p.paragraph_format.space_after = Pt(2)
        p.paragraph_format.keep_with_next = True
        p.add_run().add_picture(str(img_path), width=Inches(width_in))
    cap = doc.add_paragraph()
    cap.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    cap.paragraph_format.space_after = Pt(9)
    _add_rich_runs(cap, caption, base_size=9.1, base_color=RGBColor(0x33, 0x41, 0x55))


# =============================================================================
# 1. Word (.docx) Main Manuscript & Supplementary Information Builder (v0.5.0)
# =============================================================================


def build_word_manuscript(repo_url: str) -> Tuple[Path, Path]:
    WORD_DIR.mkdir(parents=True, exist_ok=True)
    doc = _init_academic_doc("PhytoFlow v0.5.0: One-Click Plant Multi-Omics Desktop Workbench")

    tp = doc.add_paragraph()
    tp.paragraph_format.space_after = Pt(8)
    tr = tp.add_run(
        "PhytoFlow: A Cross-Platform Desktop Workbench Unifying One-Click Plant Transcriptomics, Gene Family Analysis, and Offline Publication Plotting"
    )
    tr.bold = True
    tr.font.name = "Times New Roman"
    tr.font.size = Pt(16.0)
    tr.font.color.rgb = RGBColor(0x06, 0x4E, 0x3B)

    ap = doc.add_paragraph()
    ap.paragraph_format.space_after = Pt(3)
    _add_rich_runs(ap, "**Shuheng Yu**^{1} and **Xiaoming Song**^{1,*}", base_size=11.5)

    aff = doc.add_paragraph()
    aff.paragraph_format.space_after = Pt(3)
    _add_rich_runs(
        aff,
        "^{1} College of Life Sciences, North China University of Science and Technology, Tangshan 063210, Hebei, China",
        base_size=9.8,
        base_color=RGBColor(0x33, 0x41, 0x55),
    )

    corr = doc.add_paragraph()
    corr.paragraph_format.space_after = Pt(8)
    _add_rich_runs(
        corr,
        "*Corresponding author: Xiaoming Song, Ph.D., Professor (Email: `[corresponding_email@ncst.edu.cn]`). "
        "First author: Shuheng Yu, M.S. Candidate (Email: `[first_author_email@ncst.edu.cn]`).",
        base_size=9.2,
        base_color=RGBColor(0x47, 0x55, 0x69),
    )

    kw = doc.add_paragraph()
    kw.paragraph_format.space_after = Pt(10)
    _add_rich_runs(
        kw,
        "**Keywords:** Plant transcriptomics; RNA-seq automation; Gene family analysis; Brassicaceae; Polyploid plant genomes; Desktop bioinformatics workbench; Offline scientific plotting; Reproducible workflows",
        base_size=9.4,
    )

    # Abstract
    _add_h1(doc, "Abstract")
    _add_body(
        doc,
        "**Background:** Wet-lab plant biologists routinely pair genome-wide RNA-seq differential expression analysis with transcription factor (TF) gene family characterization to pinpoint candidate regulators of crop stress and developmental traits. Existing software forces an inconvenient trade-off between command-line workflow engines (`nf-core/rnaseq`, Snakemake) requiring Linux administration and Docker containers, and modular graphical toolkits or cloud plotting portals (TBtools-II, Galaxy, MEME Suite, PlantCARE, OmicShare) requiring manual table reformatting, multi-step handoffs, or uploading unpublished crop data to external servers. Furthermore, plant genomics exposes recurrent failure modes—including exon-less Genoscope/Gmove GFF3 files lacking explicit `exon`/`gene` records, unflagged 3′-tag/UMI paired-end libraries misprocessed as full-length mRNA-seq, pervasive alternative splicing, and gigabase-scale allopolyploid crop assemblies exceeding laptop memory while institutional Linux servers prohibit root or Docker.",
    )
    _add_body(
        doc,
        "**Results:** We present **PhytoFlow (v0.5.0)**, an open-source, cross-platform (Windows, macOS, Linux) double-click desktop workbench built around a zero-root, zero-Docker hybrid local–remote architecture. PhytoFlow integrates: (i) a **Plant Pre-flight Validator & GFF3 Auto-Cleaner** resolving chromosome drift, normalizing cross-portal gene IDs (`gene-`, `gene:`, `locus_tag`), automatically reconstructing spliced exons from contiguous `CDS + UTR` intervals in exon-less Gmove plant GFF3s, flagging Illumina multi-lane pseudoreplication, and intercepting asymmetric 3′-UMI paired-end libraries (`PROTOCOL_3PRIME_MISMATCH`) prior to alignment; (ii) a **Plant RNA-seq Module** (`fastp` → `Salmon` or `HISAT2 + featureCounts` → `DESeq2`/`edgeR` → full-universe BH non-model plant GO/KEGG enrichment, plus a first-class remote Matrix route); (iii) a **7-Stage Plant Gene Family Module** (`HMMER3`/`BLASTP`, ExPASy ProtParam Table 1, `MAFFT` + `FastTree`/`IQ-TREE`, offline PWM motifs, distance-based paralogs with stop-codon-corrected Nei–Gojobori *K*_{a}/*K*_{s}, and an offline 2000 bp cis-scanner with physical opposite-strand deduplication) with **native RNA-seq linkage**; and (iv) a **100%-offline 24-Tool BioChart Gallery** supporting `.xlsx`/`.csv`/`.tsv`, clipboard paste, one-click job-artifact import, and reproducible SVG/PDF/PNG + Python script ZIP export. On a **19.39 GB allotetraploid *Brassica napus* cv. Darmor-bzh v10 (4n AACC)** cold-stress contrast (`PRJNA682529`, 6 BioSamples), PhytoFlow reconstructed all **108,190** Gmove loci automatically; `Salmon + DESeq2` (25.6 min, 16,917 DEGs) and `HISAT2 + featureCounts + DESeq2` (92.3 min, 16,895 DEGs) agreed at log_{2}FC *r* = 0.9823 (ρ = 0.9820, 14,919 shared DEGs, 0 sign flips), `DESeq2` vs. `edgeR` reached *r* = 0.99996 (99.56% overlap, 0 flips), and linked `BnaWRKY` (291 members, 2.6 min) identified **86 cold-responsive WRKYs (74 Up / 12 Down)** with balanced A/C subgenome activation (A: 29.1% vs. C: 31.3%). On *A. thaliana* `PRJNA1222333 / GSE289280`, the PE guard intercepted 3′-UMI reads (`R1 poly(T)10 = 95.7%`) in **10.0 s**, routing all **10 author UMI WT matrices** through remote Matrix mode (`DESeq2` vs. `edgeR` *r* = 0.9898, Jaccard 0.9520, 0 flips, **8/8 canonical markers** recovered including `WRKY53` and `WRKY6`; linked `AtWRKY` 37 Up / 1 Dn & `AtNAC` 44 Up / 9 Dn). On diploid *B. rapa* (`PRJDB14827`, 1.05 GB PE), `Salmon` vs. `HISAT2` reached *r* = 0.9661 (`DESeq2` vs. `edgeR` *r* = 0.9997, 0 flips). Executing the **full 7-stage production M2 worker** across five public plant genome portals passed **5/5 (100%)** in 75.0–135.3 s with 0 residual `gene:` IDs. Third-party benchmarks confirmed accuracy against BioPython `ProtParam` (MW/GRAVY *r* = 1.0000), `KaKs_Calculator 2.0 -m NG` (127/127 exact `Sd`/`Nd`, *K*_{a}/*K*_{s} *r* = 0.9989), 3-way Bioconductor + exact full-universe `fisher.test`/BH GO (max |Δlog_{10}*p*| = 4.26×10^{-14} across 615 terms), and BioPython cis-scanning (3,720/3,720 = 100%).",
    )
    _add_body(
        doc,
        f"**Availability and Implementation:** PhytoFlow is implemented in Python, vanilla ES JavaScript, and R (`DESeq2`/`edgeR`), and is released under the **MIT License** at `{repo_url}` with automated 4-platform desktop CI builds (Windows x64, macOS arm64, macOS Intel x86_64, Linux x64) and a 69-test QA/security regression suite.",
    )

    # 1. Introduction
    _add_h1(doc, "1. Introduction")
    _add_body(
        doc,
        "Transcriptome profiling (RNA-seq) and genome-wide gene family characterization form the experimental backbone of modern plant functional genomics, stress physiology, and polyploid crop improvement. Despite mature underlying algorithms (`fastp`, `Salmon`, `HISAT2`, `featureCounts`, `DESeq2`, `edgeR`, `HMMER3`, `MAFFT`, `FastTree`), uniting raw sequencing files and crop genome assemblies into reproducible, figure-ready interpretation remains fragmented across three paradigms (Table 1): command-line workflow engines (`nf-core/rnaseq` [Ewels et al., 2020], Snakemake [Mölder et al., 2021]) requiring Linux shell administration and Docker/Singularity containers often prohibited on shared university clusters; modular desktop toolkits (TBtools and TBtools-II [Chen et al., 2020, 2023]) that still require manual step chaining and external web servers (PlantCARE [Lescot et al., 2002], MEME Suite, OmicShare); and web portals (Galaxy [Galaxy Community, 2024], iDEP [Ge et al., 2018]) constrained by multi-gigabyte FASTQ upload limits and restricted support for custom crop genomes.",
    )
    _add_body(
        doc,
        "Compounding these gaps, real-world plant genomics datasets introduce subtle edge cases that silently corrupt generic pipelines: (i) divergent GFF3 dialects across NCBI RefSeq (`gene-`, `locus_tag`), Ensembl Plants (`gene:`), NGDC/GWH, BRAD, and exon-less Genoscope/Gmove portals such as BnaOmics (*B. napus* Darmor-bzh v10: 108,190 `mRNA`, 491,921 `CDS`, 105,551 `UTR`, 0 explicit `exon` rows); (ii) unflagged 3′-tag/UMI paired-end libraries (`PRJNA1222333`, `PRJNA1263448`) whose poly(T) mate asymmetry invalidates standard PE alignment; (iii) ~1 Gb allopolyploid crop assemblies exceeding laptop RAM; and (iv) silent downstream statistical pitfalls including stop-codon bias in Nei–Gojobori *K*_{a}/*K*_{s}, double-counted reverse-complement MeJA cis-sites, truncated GO BH denominators, and conflation of raw *P*-values with FDR-adjusted *p*_{adj}. PhytoFlow addresses all four obstacles inside one double-click desktop workbench.",
    )

    _add_table(
        doc,
        "**Table 1.** Feature comparison of PhytoFlow (v0.5.0) against widely used transcriptomics and plant bioinformatics platforms.",
        ["Capability", "PhytoFlow (v0.5.0)", "TBtools-II", "nf-core/rnaseq", "Galaxy", "iDEP", "CLI + R"],
        [
            ["Double-click desktop GUI (Win/macOS/Linux)", "**Yes (Native WebView)**", "Yes (Java Swing)", "No (CLI)", "No (Web)", "No (Web)", "No (CLI)"],
            ["One-click FASTQ / Matrix → Report + Figures", "**Yes (single launch)**", "Partial (modular)", "Yes (CLI)", "Manual", "Matrix only", "Manual"],
            ["Zero-root / Zero-Docker Linux SSH offload", "**Yes (OpenSSH+Conda)**", "No (local only)", "Docker/Sing.", "Admin", "Cloud only", "Manual SSH"],
            ["3′-UMI PE guard & Gmove exon reconstruction", "**Yes (built-in)**", "No", "Manual", "No", "N/A", "Custom"],
            ["Dual RNA-seq engines (Salmon & HISAT2+fC)", "**Yes (selectable)**", "Limited", "Yes", "Separate", "No", "Manual"],
            ["Full-universe BH non-model GO/KEGG enrichment", "**Yes (TSV/GAF)**", "Yes", "Downstream", "Separate", "Limited", "Manual R"],
            ["Integrated 7-stage Gene Family pipeline", "**Yes (single launch)**", "Modular tools", "No", "No", "No", "CLI + web"],
            ["Offline 2000 bp cis-scanner w/ physical dedup", "**Yes (20 motifs)**", "External web", "No", "No", "No", "Web"],
            ["Native RNA-seq ↔ Gene Family linkage", "**Yes (dropdown)**", "Manual join", "No", "No", "No", "Custom R"],
            ["100%-offline 24-tool BioChart Gallery + ZIP", "**Yes (built-in)**", "Separate tools", "No", "Limited", "Limited", "Manual R"],
            ["Machine-readable reproducibility_bundle.json", "**Yes (auto)**", "No", "Nextflow trace", "History", "Partial", "Manual"],
            ["Open-source license", "**MIT**", "Freeware", "MIT", "AFL-3.0", "GPL-3.0", "Custom"],
        ],
        font_size=7.9,
    )

    # 2. Implementation and Architecture
    _add_h1(doc, "2. Implementation and Architecture")
    _add_h2(doc, "2.1 Hybrid Local–Remote Desktop Architecture and Hardened Security Model")
    _add_body(
        doc,
        "PhytoFlow separates presentation, orchestration, and compute across a zero-bundler ES JavaScript frontend (`frontend/`), a loopback-only FastAPI/Uvicorn REST service (`phytoflow/api/app.py`) wrapped in a native WebView via `pywebview` (EdgeWebView2 / WKWebView / WebKitGTK, with `--web` fallback), and a declarative Plugin SDK (`plugins/*/plugin.manifest.json`). Hardened across eight audit rounds (Supplementary Table S5), PhytoFlow binds a retained `127.0.0.1` socket (`sockets=[sock]`), restricts hosts via `TrustedHostMiddleware`, separates the 256-bit master `X-PhytoFlow-Token` from scoped read-only HMAC `file_token` query links (rejecting master tokens in `?token=` with HTTP 401 and emitting `Cache-Control: no-store` on `/`), serializes all Matplotlib rendering through a process-wide `MPL_RENDER_LOCK`, eliminates silent local demo fallbacks, and executes detached OpenSSH + Conda remote jobs (`setsid nohup`) via single-stream LF-normalized `tar -xzf -` staging with automatic CPU-load thread throttling.",
    )

    _add_h2(doc, "2.2 Plant Pre-Flight Validator, 3′-UMI Protocol Guard, and Gmove Exon Reconstructor")
    _add_body(
        doc,
        "Prior to compute, `phytoflow/core/preflight.py` (parity-synchronized with both remote workers) executes: (1) a **3′-Tag / UMI Paired-End Protocol Guard** (`PROTOCOL_3PRIME_MISMATCH`) scanning up to 2,000 read pairs per library to block mate poly(T)10 asymmetry (≥25% vs. <10%) or mate length asymmetry (≤32 bp vs. ≥50 bp) before `fastp`; (2) Illumina multi-lane pseudoreplication detection; (3) per-contig FASTA–GFF reconciliation (`CHROM_PARTIAL_MISMATCH`); (4) 3-way normalized plant gene IDs stripping NCBI RefSeq `gene-` and Ensembl Plants `gene:` prefixes; and (5) **automatic Gmove exon-less `CDS + UTR` exon reconstruction**, merging contiguous (`next_start ≤ cur_end + 1`) `CDS` and `UTR` segments into exact exons whenever explicit `exon` rows are absent, emitting synchronized `cleaned.gtf`, `tx2gene.tsv`, `longest_isoforms.tsv`, and `transcripts.fa`.",
    )

    _add_h2(doc, "2.3 Plant RNA-seq Module, 7-Stage Gene Family Module, and 24-Tool BioChart Gallery")
    _add_body(
        doc,
        "In `plant-rnaseq`, raw FASTQs run `fastp` [Chen et al., 2018] followed by `Salmon` [Patro et al., 2017] (`--validateMappings` aggregated via `tx2gene.tsv`) or `HISAT2` [Kim et al., 2019] → piped `samtools sort` → `featureCounts -a cleaned.gtf -t exon -g gene_id` [Liao et al., 2014] (`-p --countReadPairs`), while a first-class remote Matrix route (`input_type='matrix'`) computes honest `cpm_matrix.tsv` (never fabricating TPM) and routes directly to R `DESeq2` [Love et al., 2014] or `edgeR` GLM-QLF [Robinson et al., 2010]. Both DE engines preserve explicit `de_status` diagnostics (`ok`, `all_zero`, `independent_filtered`, `cooks_outlier_or_untested`), and non-model GO/KEGG enrichment applies Benjamini–Hochberg FDR across the complete eligible universe ($5 ≤ K ≤ 1500$, including *k* = 0 terms).",
    )
    _add_body(
        doc,
        "In `plant-gene-family`, seven integrated stages run from a single click: (1) strand/phase-aware longest-isoform proteins, CDS, and 2000 bp promoters; (2) `hmmsearch --domtblout` [Eddy, 2011] (+ optional `blastp`) preserving separated `project_id`, `gene_id`, and `official_symbol` columns; (3) ExPASy ProtParam Table 1; (4) `MAFFT --auto` [Katoh and Standley, 2013] + `FastTree -lg -gamma` [Price et al., 2010] (or `IQ-TREE`) plus offline PWM motifs; (5) conservative distance-based paralog classes (`Tandem` ≤200 kb, `Proximal` 200 kb–1 Mb, `Dispersed / WGD-candidate`) with stop-codon-corrected Nei–Gojobori (1986) Eq. 1 *K*_{a}/*K*_{s} reporting explicit saturation `status` and `NaN` on non-estimable pairs; (6) offline 20-element both-strand promoter scanning with physical opposite-strand deduplication (`cis_elements_canonical_sites.tsv`, collapsing MeJA `CGTCA`/`TGACG`); and (7) five synchronized SVG+PNG figures including phylogeny-aligned linked RNA-seq heatmaps. Finally, Plot Studio embeds a **100%-offline 24-Tool BioChart Gallery** (`phytoflow/charts/`) across Basic (10), Advanced Statistical & Set (7: PCA/PCoA with exact 95% χ^{2}_{2} ellipses, NA-safe correlation heatmap, unclipped-linkage clustered heatmap, exact 15-region 4-set Venn/petal, UpSet, Sankey), and Plant & Omics (7: strict-`padj` Volcano, MA, GO/KEGG, chromosome map, exon–intron track, GWAS Manhattan & Q–Q) tools exporting Illustrator SVG, TrueType PDF, 300/600 DPI PNG, and reproducible script ZIP bundles.",
    )

    # 3. Results
    _add_h1(doc, "3. Results")
    _add_h2(doc, "3.1 Flagship Allotetraploid Crop Validation: 19.39 GB Brassica napus (PRJNA682529)")
    _add_body(
        doc,
        "We processed the 6-sample cold-stress contrast (`T24-1..3` vs. `T0-1..3`; 6 distinct BioSamples; 140.72M PE read pairs, **19.39 GB**, 12/12 ENA MD5-verified; Supplementary Table S1) against **BnaOmics *Brassica napus* cv. Darmor-bzh v10 (2n=4x=38, AACC, 923.8 Mb)** on `gls` (8 threads). All 6 libraries passed symmetric PE auditing (150 bp × 2, `poly(T)10 = 0.60%–1.45%`). PhytoFlow's Gmove exon-reconstructor automatically recovered all **108,190 coding loci** from Darmor-bzh v10's exon-less annotation (`491,921 CDS + 105,551 UTR`, 0 `exon` rows). `Salmon + DESeq2` (**25.6 min**, 16,917 DEGs: 8,232 Up / 8,685 Down) and `HISAT2 + featureCounts + DESeq2` (**92.3 min**, 16,895 DEGs: 8,211 Up / 8,684 Down) agreed tightly across 45,016 expressed genes (log_{2}FC *r* = **0.9823**, ρ = **0.9820**, **14,919** genome-wide shared DEGs, Jaccard **0.7897**, **0 sign flips**; Fig. 1A, Table 2). `Salmon + edgeR` (**48.2 min**, 17,876 DEGs) matched `DESeq2` at *r* = **0.999959**, ρ = **0.999989**, **16,842/16,917 (99.56%)** DEG overlap (Jaccard **0.9382**, **0 sign flips**; Fig. 1B). Native linkage to `BnaWRKY` (`PF03106`, **2.6 min**) identified **291 members** (**141 A-subgenome, 144 C-subgenome, 6 unanchored**; median *K*_{a}/*K*_{s} = **0.2651** across 149 valid pairs) and **86 cold-responsive WRKY DEGs (74 Up / 12 Down)** exhibiting balanced A/C activation (**A: 36 Up / 5 Down [29.1%]** vs. **C: 38 Up / 7 Down [31.3%]**; genome-wide Up: A 4,055 vs. C 4,099; Fig. 1C–D), led by strongly induced homeologs `C03p25210.1_BnaDAR` (+3.71) / `A03p21330.1_BnaDAR` (+3.29), `A10p25120.1_BnaDAR` (+7.26), and `A03p05790.1_BnaDAR` (+6.64).",
    )

    _add_figure(
        doc,
        [(FIGS_DIR / "Fig1_Bnapus_PRJNA682529_MultiOmics.png", 6.5)],
        "**Figure 1.** Flagship allotetraploid *Brassica napus* cv. Darmor-bzh v10 multi-omics validation (`PRJNA682529`, 19.39 GB, 108,190 Gmove-reconstructed genes). **(A)** Cross-aligner log_{2}FC concordance (`Salmon+DESeq2` vs. `HISAT2+featureCounts+DESeq2`, *n* = 45,016 expressed genes `baseMean ≥ 10`, *r* = 0.9823, ρ = 0.9820, 14,919 genome-wide shared DEGs, 0 sign flips). **(B)** Cross-DE-engine concordance (`DESeq2` vs. `edgeR`, *r* = 0.99996, 99.56% overlap, 0 flips). **(C)** Genome-wide cold-stress volcano highlighting 86 linked `BnaWRKY` DEGs (74 Up / 12 Down). **(D)** Allotetraploid A (`A01`–`A10`) vs. C (`C01`–`C09`) subgenome symmetry.",
    )

    _add_table(
        doc,
        "**Table 2.** End-to-end cross-engine RNA-seq validation across three real public Brassicaceae studies (8 threads on `gls`).",
        ["Study & Organism", "Input & Ploidy", "Engines Compared", "Runtime", "Genes / DEGs", "log2FC r / ρ", "Shared (Jacc.)", "Flips"],
        [
            ["`PRJNA682529` *B. napus* Darmor v10", "19.39 GB PE (4n AACC, Gmove)", "`Salmon` vs `HISAT2+fC` (DESeq2)", "25.6 vs 92.3m", "108,190 / 16,917 vs 16,895", "**0.9823 / 0.9820** (*n*=45,016)", "**14,919** (0.7897)", "**0**"],
            ["`PRJNA682529` *B. napus* Darmor v10", "19.39 GB PE (Salmon counts)", "`DESeq2` vs `edgeR`", "25.6 vs 48.2m", "108,190 / 16,917 vs 17,876", "**0.99996 / 0.99999** (*n*=18,133)", "**16,842** (0.9382)", "**0**"],
            ["`PRJDB14827` *B. rapa* Chiifu v4.1", "1.05 GB PE (2n AA, BRAD)", "`Salmon` vs `HISAT2+fC` (DESeq2)", "2.9 vs 8.2m", "47,526 / 282 vs 331", "**0.9661 / 0.9581** (*n*=16,322)", "**229** (0.5964)", "**0**"],
            ["`PRJDB14827` *B. rapa* Chiifu v4.1", "1.05 GB PE (Salmon counts)", "`DESeq2` vs `edgeR`", "2.9 vs 2.4m", "47,526 / 282 vs 440", "**0.9997 / 0.9998** (*n*=14,415)", "**281** (0.6372)", "**0**"],
            ["`GSE289280` *A. thaliana* TAIR10.1", "10-WT Author-UMI Matrix (5v5)", "`DESeq2` vs `edgeR` (Matrix)", "48.0 vs 24.0s", "37,336 / 8,870 vs 9,204", "**0.9898 / 0.9902** (*n*=22,860)", "**8,815** (0.9520)", "**0**"],
        ],
        font_size=7.6,
    )

    _add_h2(doc, "3.2 3′-UMI PE Protocol Guard, Full 10-WT Arabidopsis Matrix Route (GSE289280), and Linked AtWRKY/AtNAC")
    _add_body(
        doc,
        "Submitting raw *A. thaliana* `PRJNA1222333` paired-end FASTQs triggered PhytoFlow's PE protocol guard in **10.0 s** prior to `fastp` (`PROTOCOL_3PRIME_MISMATCH: R1 poly(T)10 = 95.7% vs. R2 = 1.9%`), preventing misaligned 3′-UMI quantification (the same screen flagged *B. napus* `PRJNA1263448` at `R1 = 98.6%`). Importing all **10 SHA-256-verified author UMI WT count tables** (`GSE289280`: `GSM8788316`–`GSM8788325`, 5× `WT_25d` vs. 5× `WT_45d`, 37,336 genes) via PhytoFlow's remote Matrix route emitted honest `cpm_matrix.tsv` and yielded **8,870 DEGs** (`3,984 Up / 4,886 Down`, 48.0 s) under `DESeq2` and **9,204 DEGs** (24.0 s) under `edgeR` (*r* = **0.9898**, Jaccard **0.9520**, **0 sign flips**; 6-WT sensitivity subset: 7,162 DEGs, Jaccard 0.7529 vs. 10-WT), with **615** enriched GO terms across 2,607 eligible TAIR GO terms (Fig. 2B). Critically, **8/8 canonical senescence and photosynthesis markers** reached significance in both engines (Fig. 2A; Supplementary Table S2), recovering `WRKY53` (+2.35, *p*_{adj} = 6.32×10^{-4}) and `WRKY6` (+1.60, 7.86×10^{-4}) alongside `SAG12` (+13.89), `WRKY75` (+8.36), `ORE1` (+5.51), `NAP` (+3.54), `RBCS1A` (-5.15), and `CAB1` (-5.67).",
    )
    _add_bullet(
        doc,
        "**Linked *AtWRKY* (`PF03106`, 74.2 s):** 72 members across 5 chromosomes; clean `project_id`/`gene_id`/`official_symbol` separation (`PF_AtWRKY_058` / `AT5G13080` / `WRKY75`); physical cis deduplication (1,444 raw → 1,304 canonical sites; MeJA 280 → 140); fixed NG86 median *K*_{a}/*K*_{s} = **0.3174** (25 estimable pairs, 26 saturated excluded); **37 Up / 1 Down** WRKY senescence DEGs (Fig. 3).",
    )
    _add_bullet(
        doc,
        "**Linked *AtNAC* (`PF02365`, 66.0 s):** 114 members across 5 chromosomes (`PF_AtNAC_101` / `AT5G39610` / `NAC6` [`ORE1`], `PF_AtNAC_035` / `AT1G69490` / `NAP`); offline recovery of all five NAC subdomains A–E; physical cis deduplication (2,186 → 1,965 canonical sites); fixed NG86 median *K*_{a}/*K*_{s} = **0.3011** (46 estimable pairs, 29 excluded); **44 Up / 9 Down** NAC senescence DEGs (Fig. 4).",
    )

    _add_figure(
        doc,
        [
            (FIGS_DIR / "Fig2A_GSE289280_10WT_Volcano.png", 5.7),
            (FIGS_DIR / "Fig2B_GSE289280_10WT_GO_Enrichment.png", 5.7),
        ],
        "**Figure 2.** *Arabidopsis thaliana* 10-WT Author-UMI Matrix Route (`GSE289280`, `WT_45d` vs. `WT_25d`, `DESeq2`, 48.0 s) after 10.0 s PE guard interception of 3′-UMI raw FASTQs. (Top) Volcano plot recovering all 8/8 canonical markers including `WRKY53` and `WRKY6`. (Bottom) Full-universe BH GO enrichment bubble plot across 2,607 eligible TAIR GO terms (615 terms FDR < 0.05).",
    )
    _add_figure(
        doc,
        [
            (FIGS_DIR / "Fig3A_AtWRKY_4in1_Structure.png", 6.0),
            (FIGS_DIR / "Fig3C_AtWRKY_KaKs.png", 5.7),
        ],
        "**Figure 3.** Hardened *AtWRKY* (72 members) integrated gene family outputs linked to 10-WT `GSE289280` (74.2 s). (Top) 4-in-1 phylogram, Pfam domains, offline motifs, and exon–intron architecture. (Bottom) Descriptive fixed Nei–Gojobori *K*_{a} vs. *K*_{s} distribution (median 0.3174 across 25 estimable pairs; 26 saturated pairs excluded).",
    )
    _add_figure(
        doc,
        [
            (FIGS_DIR / "Fig4B_AtNAC_Linked_Expression.png", 4.6),
            (FIGS_DIR / "Fig4C_AtNAC_KaKs.png", 5.7),
        ],
        "**Figure 4.** Hardened *AtNAC* (114 members) outputs linked to 10-WT `GSE289280` (66.0 s). (Top) Phylogeny-aligned expression heatmap and log_{2}FC DEG bar panel (44 Up / 9 Down). (Bottom) Descriptive fixed Nei–Gojobori *K*_{a}/*K*_{s} distribution (median 0.3011 across 46 estimable pairs; 29 saturated excluded).",
    )

    _add_h2(doc, "3.3 Diploid B. rapa Standard-PE Cross-Validation (PRJDB14827) & 5-Portal Production M2 Benchmark")
    _add_body(
        doc,
        "On diploid ***Brassica rapa* `PRJDB14827`** (`BL3F3-CC` vs. `BL3F3-KK` early-flowering NILs, 6 distinct BioSamples, 10.56M PE read pairs, 1.05 GB, 12/12 MD5-verified) against BRAD `Chiifu v4.1` (47,526 genes), `Salmon + DESeq2` (2.9 min, 282 DEGs) and `HISAT2 + featureCounts + DESeq2` (8.2 min, 331 DEGs) agreed at *r* = **0.9661** (ρ = **0.9581**, 229 shared DEGs, **0 sign flips**), while `DESeq2` vs. `edgeR` reached *r* = **0.9997** (281/282 DEGs, **0 flips**; Table 2, Fig. 5A), with top DEGs localized to flowering-QTL chromosomes `A07` (`BraA07g040610.4.1C`, -10.31) and `A02` (`BraA02g038750.4.1C`, +6.26). Linked `BraWRKY` completed in 66.0 s (150 members on `A01`–`A10`, median *K*_{a}/*K*_{s} 0.2590; 0 Up / 1 Down in these NILs). Executing the **complete 7-stage production M2 worker** across five heterogeneous plant genome portals achieved **5/5 (100%) completion** in **75.0–135.3 s** per genome with **0 residual `gene:` prefixes** (Table 3, Fig. 5B).",
    )

    _add_table(
        doc,
        "**Table 3.** Five-portal real production M2 Gene Family worker stress test (complete 7 stages, 8 threads on `gls`).",
        ["#", "Portal", "Species & Assembly (Ploidy)", "Size", "WRKY", "gene: Resid.", "Valid / Undet. Ka/Ks (Med.)", "Cis Raw → Canon.", "Runtime"],
        [
            ["1", "NCBI RefSeq", "*A. thaliana* TAIR10.1 (2n)", "119.7 Mb", "**72**", "0", "27 / 23 (0.3026)", "1,444 → 1,304", "**75.0 s**"],
            ["2", "Ensembl Plants", "*B. juncea* ASM1870372v1 (4n AABB)", "933.5 Mb", "**175**", "0", "99 / 6 (0.2562)", "3,393 → 3,069", "**105.1 s**"],
            ["3", "NGDC / GWH", "*B. carinata* 10167 (4n BBCC)", "1,067.9 Mb", "**288**", "0", "158 / 5 (0.2708)", "5,775 → 5,246", "**132.2 s**"],
            ["4", "BRAD", "*B. juncea* Braju_tum_V2.0 (4n AABB)", "904.9 Mb", "**297**", "0", "161 / 2 (0.2753)", "5,831 → 5,287", "**120.1 s**"],
            ["5", "BnaOmics", "*B. napus* Darmor-bzh v10 (4n AACC)", "923.8 Mb", "**291**", "0", "149 / 4 (0.2651)", "5,693 → 5,166", "**135.3 s**"],
        ],
        font_size=7.9,
    )

    _add_figure(
        doc,
        [(FIGS_DIR / "Fig_Benchmark_Summary.png", 6.5)],
        "**Figure 5.** Multi-species validation, 5-portal production M2 stress test, and v0.5.0 runtime profile. **(A)** Diploid *B. rapa* `PRJDB14827` (1.05 GB PE) cross-aligner concordance (*n* = 16,322 expressed genes `baseMean ≥ 10`, *r* = 0.9661, ρ = 0.9581, 229 genome-wide shared DEGs, 0 flips). **(B)** Five-portal full 7-stage production M2 worker stress test (75.0–135.3 s, 8 threads). **(C)** Native transcriptome-linked family DEG discovery across four validated plant systems. **(D)** Directly measured end-to-end wall-clock runtimes (log scale, 8 threads on `gls`).",
    )

    _add_h2(doc, "3.4 Independent Third-Party Gold-Standard Accuracy Validation & Quality Assurance")
    _add_body(
        doc,
        "Third-party gold-standard audits verified all four numerical cores of PhytoFlow v0.5.0 (Supplementary Fig. S1; Supplementary Table S6): (1) **BioPython `ProtParam`** [Cock et al., 2009] across 186 proteins: MW *r* = 1.000000 (MAE 0.0026 kDa), GRAVY *r* = 0.999999 (MAE 0.0003), pI *r* = 0.999796 (MAE 0.0184); (2) **Fixed Nei–Gojobori Eq. 1 vs. `KaKs_Calculator 2.0 -m NG`** [Wang et al., 2010] across 127 pairs: **127/127 exact `Sd` & `Nd`** (10^{-4}), *K*_{a} *r* = 0.999972 (max diff 0.0060), *K*_{s} *r* = 0.997461, *K*_{a}/*K*_{s} *r* = **0.998949** (ρ = **0.998053**, *n* = 68 reliable *K*_{s} ≤ 2 pairs; spotlight `AT1G69810__AT5G15130` error cut 38×–53×, remaining +0.0102 mean offset reflecting strict Eq. 1 per-position vs. global site rescaling in `KaKs_Calculator 2.0`); (3) **Refreshed 10-WT `GSE289280` 3-way Bioconductor + exact GO audit**: across 14,818 expressed genes, `DESeq2` matched `edgeR` QLF at *r* = 0.999275 (ρ = 0.999975, 96.97% overlap) and `limma-voom` [Ritchie et al., 2015] at *r* = 0.992099 (ρ = 0.998429, 96.69% overlap; **7,118 [95.89%]** 3-way consensus DEGs), while exact `stats::fisher.test` + full-universe BH across all **615** FDR < 0.05 GO terms (2,607 eligible universe) matched to IEEE-754 double precision (max |Δlog_{10}*p*| = 4.26×10^{-14}, max |Δlog_{10}*p*_{adj}| = 5.68×10^{-14}); and (4) **Offline PWM motifs (`HMMER3` Pfam)** reached 100.0% precision/recall in *AtWRKY* and 99.7% precision / 73.7% recall in *AtNAC*, while **2000 bp cis-scanning** matched BioPython `Bio.Seq` on **3,720/3,720 (100.00%)** cells. All desktop security, BioChart Gallery, Gmove exon reconstruction, 3′-UMI guard, and pipeline tests pass **69/69 `pytest`** checks across GitHub Actions CI building standalone Windows x64, macOS arm64, macOS Intel x86_64, and Linux x64 releases.",
    )

    # 4. Discussion & Availability
    _add_h1(doc, "4. Discussion")
    _add_body(
        doc,
        "PhytoFlow bridges double-click desktop usability and offline publication plotting with rootless, container-free Linux server automation tailored to plant genomes. Stress-testing against real public repositories uncovered two widespread real-world plant pitfalls—exon-less Genoscope/Gmove GFF3s (`BnaOmics` Darmor-bzh v10) and unflagged 3′-UMI paired-end libraries (`PRJNA1222333`, `PRJNA1263448`)—now guarded automatically for all users. Three intentional boundaries guide future Plugin SDK v1 extensions: (1) adding an optional `MCScanX`/`WGDI` collinear synteny plugin to complement distance-based paralog labels; (2) optional JASPAR Plantae PWM and MEME Suite adapters beyond the fast offline 20-motif library; and (3) complementing 4-target CI packaging with signed institutional binaries across Windows, macOS, and Linux.",
    )

    _add_h1(doc, "5. Data and Software Availability")
    _add_body(
        doc,
        f"Public datasets: *B. napus* `PRJNA682529` (`SRR13197314`, `SRR13197313`, `SRR13197304`, `SRR13197300`, `SRR13197299`, `SRR13197298`), *B. rapa* `PRJDB14827` (`DRR420813`–`DRR420818`), and *A. thaliana* `PRJNA1222333` / `GSE289280` (`GSM8788316`–`GSM8788325`); reference genomes from NCBI RefSeq (TAIR10.1), Ensembl Plants, NGDC/GWH, BRAD, and BnaOmics. PhytoFlow v0.5.0 is released under the **MIT License** at `{repo_url}` with all Sprint B reproduction scripts and machine-readable audit summaries (`docs/review_v0.4.0/sprint_b_revalidation_summary.json`). **Author Contributions:** X.S. conceived and supervised the project and revised the manuscript; S.Y. designed and implemented PhytoFlow, executed all benchmarks, and drafted the manuscript. **Funding:** `[Insert grant numbers]`. **Competing Interests:** None declared.",
    )

    _add_h1(doc, "6. References")
    refs = [
        "1. Chen C, Chen H, Zhang Y, et al. (2020) TBtools: an integrative toolkit developed for interactive analyses of big biological data. *Molecular Plant*, 13(8), 1194–1202.",
        "2. Chen C, Wu Y, Li J, et al. (2023) TBtools-II: a \"one for all, all for one\" bioinformatics platform for biological big-data mining. *Molecular Plant*, 16(11), 1733–1742.",
        "3. Chen S, Zhou Y, Chen Y, Gu J (2018) fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics*, 34(17), i884–i890.",
        "4. Cock PJA, Antao T, Chang JT, et al. (2009) Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*, 25(11), 1422–1423.",
        "5. Eddy SR (2011) Accelerated Profile HMM Searches. *PLoS Computational Biology*, 7(10), e1002195.",
        "6. Ewels PA, Peltzer A, Fillinger S, et al. (2020) The nf-core framework for community-curated bioinformatics pipelines. *Nature Biotechnology*, 38(3), 276–278.",
        "7. Galaxy Community (2024) The Galaxy platform for accessible, reproducible, and collaborative data analyses: 2024 update. *Nucleic Acids Research*, 52(W1), W83–W94.",
        "8. Ge SX, Son EW, Yao R (2018) iDEP: an integrated web application for differential expression and pathway analysis of RNA-Seq data. *BMC Bioinformatics*, 19, 534.",
        "9. Katoh K, Standley DM (2013) MAFFT Multiple Sequence Alignment Software Version 7: improvements in performance and usability. *Molecular Biology and Evolution*, 30(4), 772–780.",
        "10. Kim D, Paggi JM, Park C, Bennett C, Salzberg SL (2019) Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. *Nature Biotechnology*, 37(8), 907–915.",
        "11. Lescot M, Déhais P, Thijs G, et al. (2002) PlantCARE, a database of plant cis-acting regulatory elements and a portal to tools for in silico analysis of promoter sequences. *Nucleic Acids Research*, 30(1), 325–327.",
        "12. Liao Y, Smyth GK, Shi W (2014) featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. *Bioinformatics*, 30(7), 923–930.",
        "13. Love MI, Huber W, Anders S (2014) Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15(12), 550.",
        "14. Mölder F, Jablonski KP, Letcher B, et al. (2021) Sustainable data analysis with Snakemake. *F1000Research*, 10, 33.",
        "15. Nei M, Gojobori T (1986) Simple methods for estimating the numbers of synonymous and nonsynonymous nucleotide substitutions. *Molecular Biology and Evolution*, 3(5), 418–426.",
        "16. Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C (2017) Salmon provides fast and bias-aware quantification of transcript expression. *Nature Methods*, 14(4), 417–419.",
        "17. Price MN, Dehal PS, Arkin AP (2010) FastTree 2 – approximately maximum-likelihood trees for large alignments. *PLoS ONE*, 5(3), e9490.",
        "18. Ritchie ME, Phipson B, Wu D, et al. (2015) limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research*, 43(7), e47.",
        "19. Robinson MD, McCarthy DJ, Smyth GK (2010) edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics*, 26(1), 139–140.",
        "20. Wang D, Zhang Y, Zhang Z, Zhu J, Yu J (2010) KaKs_Calculator 2.0: a toolkit incorporating gamma-series methods and sliding window strategies. *Genomics, Proteomics & Bioinformatics*, 8(1), 77–80.",
    ]
    for rtxt in refs:
        p = doc.add_paragraph()
        p.paragraph_format.left_indent = Inches(0.28)
        p.paragraph_format.first_line_indent = Inches(-0.28)
        p.paragraph_format.space_after = Pt(2.2)
        _add_rich_runs(p, rtxt, base_size=9.1)

    main_docx = WORD_DIR / "PhytoFlow_Manuscript.docx"
    doc.save(str(main_docx))

    # Supplementary Information Word (.docx)
    sdoc = _init_academic_doc("Supplementary Information — PhytoFlow v0.5.0")
    stp = sdoc.add_paragraph()
    stp.paragraph_format.space_after = Pt(6)
    strun = stp.add_run("Supplementary Information — PhytoFlow (v0.5.0)")
    strun.bold = True
    strun.font.name = "Times New Roman"
    strun.font.size = Pt(15)
    strun.font.color.rgb = RGBColor(0x06, 0x4E, 0x3B)
    _add_body(
        sdoc,
        "**Manuscript:** *PhytoFlow: A Cross-Platform Desktop Workbench Unifying One-Click Plant Transcriptomics, Gene Family Analysis, and Offline Publication Plotting*  |  **Authors:** Shuheng Yu^{1} and Xiaoming Song^{1,*} (North China University of Science and Technology)",
        justify=False,
    )

    _add_table(
        sdoc,
        "**Supplementary Table S1A.** Allotetraploid *Brassica napus* `PRJNA682529 pilot_6` standard PE RNA-seq cohort (19.39 GB, 12/12 MD5 verified).",
        ["Sample", "Condition", "SRA Run", "BioSample", "Read Pairs", "Size", "PE Audit (R1 / R2)"],
        [
            ["`T0-1`", "`T_0h`", "`SRR13197314`", "`SAMN16993239`", "21,789,838", "3.00 GB", "150bp (1.00%) / 150bp (1.00%)"],
            ["`T0-2`", "`T_0h`", "`SRR13197313`", "`SAMN16993240`", "18,410,955", "2.53 GB", "150bp (0.80%) / 150bp (0.65%)"],
            ["`T0-3`", "`T_0h`", "`SRR13197304`", "`SAMN16993241`", "25,767,565", "3.54 GB", "150bp (0.60%) / 150bp (0.75%)"],
            ["`T24-1`", "`T_24h`", "`SRR13197300`", "`SAMN16993245`", "23,346,667", "3.18 GB", "150bp (0.90%) / 150bp (0.75%)"],
            ["`T24-2`", "`T_24h`", "`SRR13197299`", "`SAMN16993246`", "25,503,735", "3.49 GB", "150bp (1.45%) / 150bp (0.65%)"],
            ["`T24-3`", "`T_24h`", "`SRR13197298`", "`SAMN16993247`", "25,905,916", "3.65 GB", "150bp (0.85%) / 150bp (1.25%)"],
        ],
        font_size=7.9,
    )

    _add_table(
        sdoc,
        "**Supplementary Table S1B.** Diploid *Brassica rapa* `PRJDB14827` standard PE cohort (1.05 GB, 12/12 MD5 verified; Chiifu v4.1 BRAD).",
        ["Sample", "Condition", "DDBJ/ENA Run", "BioSample", "Read Pairs", "Size", "PE Audit (R1 / R2)"],
        [
            ["`BL3F3_CC_1`", "`BL3F3_CC`", "`DRR420813`", "`SAMD00560951`", "1,794,185", "178.6 MB", "150bp (0.50%) / 150bp (0.65%)"],
            ["`BL3F3_CC_2`", "`BL3F3_CC`", "`DRR420814`", "`SAMD00560952`", "2,158,343", "216.9 MB", "150bp (0.70%) / 150bp (0.80%)"],
            ["`BL3F3_CC_3`", "`BL3F3_CC`", "`DRR420815`", "`SAMD00560953`", "1,990,151", "199.3 MB", "150bp (0.35%) / 150bp (1.10%)"],
            ["`BL3F3_KK_1`", "`BL3F3_KK`", "`DRR420816`", "`SAMD00560954`", "1,630,864", "158.7 MB", "150bp (0.95%) / 150bp (0.90%)"],
            ["`BL3F3_KK_2`", "`BL3F3_KK`", "`DRR420817`", "`SAMD00560955`", "1,549,672", "153.2 MB", "150bp (0.65%) / 150bp (0.85%)"],
            ["`BL3F3_KK_3`", "`BL3F3_KK`", "`DRR420818`", "`SAMD00560956`", "1,439,734", "142.4 MB", "150bp (0.75%) / 150bp (1.20%)"],
        ],
        font_size=7.9,
    )

    _add_table(
        sdoc,
        "**Supplementary Table S2.** Complete 8/8 canonical senescence marker recovery on 10-WT `GSE289280` Author-UMI Matrix (`GSM8788316`–`GSM8788325`).",
        ["Locus ID", "Symbol", "Biological Role", "DESeq2 log2FC (padj)", "edgeR log2FC (padj)", "Status"],
        [
            ["`AT5G45890`", "`SAG12`", "Late-senescence cysteine protease", "**+13.890** (7.76×10^{-23})", "**+13.549** (2.83×10^{-9})", "UP (Both)"],
            ["`AT5G13080`", "`WRKY75`", "Senescence WRKY TF (`PF_AtWRKY_058`)", "**+8.364** (7.34×10^{-16})", "**+8.096** (6.55×10^{-9})", "UP (Both)"],
            ["`AT5G39610`", "`ORE1/ANAC092`", "Master senescence NAC (`PF_AtNAC_101`)", "**+5.507** (8.35×10^{-29})", "**+5.452** (6.68×10^{-9})", "UP (Both)"],
            ["`AT1G69490`", "`NAP/ANAC029`", "ABA-induced senescence NAC (`PF_AtNAC_035`)", "**+3.543** (9.40×10^{-15})", "**+3.506** (1.58×10^{-6})", "UP (Both)"],
            ["`AT4G23810`", "`WRKY53`", "Early/mid senescence WRKY activator", "**+2.353** (6.32×10^{-4})", "**+2.345** (4.26×10^{-3})", "UP (Both)"],
            ["`AT1G62300`", "`WRKY6`", "Senescence & Pi-starvation WRKY TF", "**+1.597** (7.86×10^{-4})", "**+1.610** (2.21×10^{-3})", "UP (Both)"],
            ["`AT1G67090`", "`RBCS1A`", "Rubisco small subunit marker", "**-5.153** (1.46×10^{-36})", "**-5.159** (6.64×10^{-8})", "DOWN (Both)"],
            ["`AT1G29930`", "`CAB1/LHCB1.3`", "Light-harvesting chlorophyll protein", "**-5.665** (2.17×10^{-28})", "**-5.674** (2.00×10^{-7})", "DOWN (Both)"],
        ],
        font_size=7.9,
    )

    _add_table(
        sdoc,
        "**Supplementary Table S6.** Refreshed v0.5.0 independent third-party gold-standard accuracy validation.",
        ["ID", "Module", "Gold-Standard Reference", "Real Plant Set & Quantitative Concordance"],
        [
            ["**B1**", "ExPASy ProtParam", "BioPython `ProtParam`", "186 real *A. thaliana* proteins: MW *r*=1.000000 (MAE 0.0026 kDa), GRAVY *r*=0.999999 (MAE 0.0003), pI *r*=0.999796 (MAE 0.0184)."],
            ["**B2**", "Fixed NG86 Eq. 1 *K*_{a}/*K*_{s}", "`KaKs_Calculator 2.0 -m NG`", "127 pairs: **127/127 exact `Sd` & `Nd`** (10^{-4}); 68 reliable (*K*_{s}≤2) pairs: *K*_{a} *r*=0.999972, *K*_{s} *r*=0.997461, ***K*_{a}/*K*_{s} *r*=0.998949** (ρ=0.998053, mean diff +0.0102). Spotlight `AT1G69810__AT5G15130` error cut 38×–53×."],
            ["**B3**", "10-WT `DESeq2` & Full-Universe GO", "Bioconductor `edgeR`, `limma-voom`, `fisher.test` + BH", "`GSE289280` 10-WT (14,818 expressed; 2,607 eligible GO, 615 FDR<0.05): vs `edgeR` *r*=0.999275 (96.97%), vs `limma-voom` *r*=0.992099 (96.69%), 7,118 (95.89%) 3-way DEGs; exact Fisher *p* max |Δlog_{10}*p*|=4.26×10^{-14}; full-universe BH max |Δlog_{10}*p*_{adj}|=5.68×10^{-14}."],
            ["**B4**", "Offline Motifs & 2000 bp Cis-Scanner", "`HMMER3` Pfam & BioPython `Bio.Seq`", "WRKY motifs 100.0% precision/recall (219/219, 72/72); NAC motifs 99.7% precision / 73.7% recall; Cis-scanner **3,720/3,720 (100.00%)** exact match + physical MeJA dedup (280 → 140)."],
        ],
        font_size=8.0,
    )

    _add_figure(
        sdoc,
        [(FIGS_DIR / "FigS1_External_GoldStandard_Validation.png", 6.4)],
        "**Supplementary Figure S1.** Independent third-party gold-standard accuracy validation of PhytoFlow v0.5.0 against (A) BioPython `ProtParam`, (B) `KaKs_Calculator 2.0 -m NG`, (C) 3-way Bioconductor DE + exact full-universe `stats::fisher.test`/BH GO audit on 10-WT `GSE289280`, and (D) `HMMER3` Pfam envelopes & BioPython promoter scanning.",
    )
    _add_figure(
        sdoc,
        [
            (FIGS_DIR / "FigS2A_Bnapus_WRKY_KaKs.png", 5.8),
            (FIGS_DIR / "FigS2B_Bnapus_WRKY_ChromMap.png", 6.0),
        ],
        "**Supplementary Figure S2.** Allotetraploid *Brassica napus* cv. Darmor-bzh v10 `BnaWRKY` selection pressure (median *K*_{a}/*K*_{s} = 0.2651 across 149 valid pairs) and chromosomal distribution across A (`A01`–`A10`, 141 members) and C (`C01`–`C09`, 144 members) subgenomes plus 5 anchored scaffolds.",
    )

    supp_docx = WORD_DIR / "PhytoFlow_Supplementary_Information.docx"
    sdoc.save(str(supp_docx))
    return main_docx, supp_docx


# =============================================================================
# 2. LaTeX (.tex + .bib + Overleaf ZIP) Builder (v0.5.0)
# =============================================================================


def build_latex_package(repo_url: str) -> Tuple[Path, Path, Path, Path]:
    LATEX_DIR.mkdir(parents=True, exist_ok=True)
    latex_figs = LATEX_DIR / "figures"
    if latex_figs.exists():
        shutil.rmtree(latex_figs)
    latex_figs.mkdir(parents=True, exist_ok=True)

    fig_names = [
        "Fig1_Bnapus_PRJNA682529_MultiOmics.png",
        "Fig2A_GSE289280_10WT_Volcano.png",
        "Fig2B_GSE289280_10WT_GO_Enrichment.png",
        "Fig3A_AtWRKY_4in1_Structure.png",
        "Fig3C_AtWRKY_KaKs.png",
        "Fig4B_AtNAC_Linked_Expression.png",
        "Fig4C_AtNAC_KaKs.png",
        "Fig_Benchmark_Summary.png",
        "FigS1_External_GoldStandard_Validation.png",
        "FigS2A_Bnapus_WRKY_KaKs.png",
        "FigS2B_Bnapus_WRKY_ChromMap.png",
    ]
    for fn in fig_names:
        src = FIGS_DIR / fn
        if not src.exists():
            raise FileNotFoundError(f"Expected figure missing for LaTeX bundle: {src}")
        shutil.copy2(src, latex_figs / fn)

    bib_content = r"""@article{chen2020tbtools,
  title={{TBtools}: an integrative toolkit developed for interactive analyses of big biological data},
  author={Chen, Chengjie and Chen, Hao and Zhang, Yi and Thomas, Hannah R and Frank, Margaret H and He, Yehua and Xia, Rui},
  journal={Molecular Plant},
  volume={13},
  number={8},
  pages={1194--1202},
  year={2020}
}

@article{chen2023tbtools2,
  title={{TBtools-II}: a ``one for all, all for one'' bioinformatics platform for biological big-data mining},
  author={Chen, Chengjie and Wu, Ya and Li, Jiawei and Wang, Xiao and Zeng, Zhaohui and Xu, Jiacheng and Liu, Yuanlong and Feng, Juntong and Chen, Hao and He, Yehua and Xia, Rui},
  journal={Molecular Plant},
  volume={16},
  number={11},
  pages={1733--1742},
  year={2023}
}

@article{chen2018fastp,
  title={fastp: an ultra-fast all-in-one {FASTQ} preprocessor},
  author={Chen, Shifu and Zhou, Yanqing and Chen, Yaru and Gu, Jia},
  journal={Bioinformatics},
  volume={34},
  number={17},
  pages={i884--i890},
  year={2018}
}

@article{cock2009biopython,
  title={{Biopython}: freely available {Python} tools for computational molecular biology and bioinformatics},
  author={Cock, Peter J A and Antao, Tiago and Chang, Jeffrey T and Chapman, Brad A and Cox, Cymon J and Dalke, Andrew and Friedberg, Iddo and Hamelryck, Thomas and Kauff, Frank and Wilczynski, Bartek and de Hoon, Michiel J L},
  journal={Bioinformatics},
  volume={25},
  number={11},
  pages={1422--1423},
  year={2009}
}

@article{eddy2011hmmer,
  title={Accelerated profile {HMM} searches},
  author={Eddy, Sean R},
  journal={PLoS Computational Biology},
  volume={7},
  number={10},
  pages={e1002195},
  year={2011}
}

@article{ewels2020nfcore,
  title={The {nf-core} framework for community-curated bioinformatics pipelines},
  author={Ewels, Philip A and Peltzer, Alexander and Fillinger, Sven and Patel, Harshil and Alneberg, Johannes and Wilm, Andreas and Garcia, Maxime Ulysse and Di Tommaso, Paolo and Nahnsen, Sven},
  journal={Nature Biotechnology},
  volume={38},
  number={3},
  pages={276--278},
  year={2020}
}

@article{galaxy2024,
  title={The {Galaxy} platform for accessible, reproducible, and collaborative data analyses: 2024 update},
  author={{Galaxy Community}},
  journal={Nucleic Acids Research},
  volume={52},
  number={W1},
  pages={W83--W94},
  year={2024}
}

@article{ge2018idep,
  title={{iDEP}: an integrated web application for differential expression and pathway analysis of {RNA-Seq} data},
  author={Ge, Steven Xijin and Son, Eun Wo and Yao, Runan},
  journal={BMC Bioinformatics},
  volume={19},
  pages={534},
  year={2018}
}

@article{katoh2013mafft,
  title={{MAFFT} multiple sequence alignment software version 7: improvements in performance and usability},
  author={Katoh, Kazutaka and Standley, Daron M},
  journal={Molecular Biology and Evolution},
  volume={30},
  number={4},
  pages={772--780},
  year={2013}
}

@article{kim2019hisat2,
  title={Graph-based genome alignment and genotyping with {HISAT2} and {HISAT-genotype}},
  author={Kim, Daehwan and Paggi, Joseph M and Park, Chanhee and Bennett, Christopher and Salzberg, Steven L},
  journal={Nature Biotechnology},
  volume={37},
  number={8},
  pages={907--915},
  year={2019}
}

@article{lescot2002plantcare,
  title={{PlantCARE}, a database of plant cis-acting regulatory elements and a portal to tools for in silico analysis of promoter sequences},
  author={Lescot, Magali and D{\'e}hais, Patrice and Thijs, Gert and Marchal, Kathleen and Moreau, Yves and Van de Peer, Yves and Rouz{\'e}, Pierre and Rombauts, St{\'e}phane},
  journal={Nucleic Acids Research},
  volume={30},
  number={1},
  pages={325--327},
  year={2002}
}

@article{liao2014featurecounts,
  title={{featureCounts}: an efficient general purpose program for assigning sequence reads to genomic features},
  author={Liao, Yang and Smyth, Gordon K and Shi, Wei},
  journal={Bioinformatics},
  volume={30},
  number={7},
  pages={923--930},
  year={2014}
}

@article{love2014deseq2,
  title={Moderated estimation of fold change and dispersion for {RNA-seq} data with {DESeq2}},
  author={Love, Michael I and Huber, Wolfgang and Anders, Simon},
  journal={Genome Biology},
  volume={15},
  number={12},
  pages={550},
  year={2014}
}

@article{molder2021snakemake,
  title={Sustainable data analysis with {Snakemake}},
  author={M{\"o}lder, Felix and Jablonski, Kim Philipp and Letcher, Brice and Hall, Michael B and Tomkins-Tinch, Christopher H and Sochat, Vanessa and Forster, Jan and Lee, Soohyun and Twardziok, Sven O and Kanitz, Alexander and Wilm, Andreas and Holtgrewe, Manuel and Rahmann, Sven and Nahnsen, Sven and K{\"o}ster, Johannes},
  journal={F1000Research},
  volume={10},
  pages={33},
  year={2021}
}

@article{nei1986kaks,
  title={Simple methods for estimating the numbers of synonymous and nonsynonymous nucleotide substitutions},
  author={Nei, Masatoshi and Gojobori, Takashi},
  journal={Molecular Biology and Evolution},
  volume={3},
  number={5},
  pages={418--426},
  year={1986}
}

@article{patro2017salmon,
  title={Salmon provides fast and bias-aware quantification of transcript expression},
  author={Patro, Rob and Duggal, Geet and Love, Michael I and Irizarry, Rafael A and Kingsford, Carl},
  journal={Nature Methods},
  volume={14},
  number={4},
  pages={417--419},
  year={2017}
}

@article{price2010fasttree,
  title={{FastTree 2} -- approximately maximum-likelihood trees for large alignments},
  author={Price, Morgan N and Dehal, Paramvir S and Arkin, Adam P},
  journal={PLoS ONE},
  volume={5},
  number={3},
  pages={e9490},
  year={2010}
}

@article{ritchie2015limma,
  title={{limma} powers differential expression analyses for {RNA}-sequencing and microarray studies},
  author={Ritchie, Matthew E and Phipson, Belinda and Wu, Di and Hu, Yifang and Law, Charity W and Shi, Wei and Smyth, Gordon K},
  journal={Nucleic Acids Research},
  volume={43},
  number={7},
  pages={e47},
  year={2015}
}

@article{robinson2010edger,
  title={{edgeR}: a {Bioconductor} package for differential expression analysis of digital gene expression data},
  author={Robinson, Mark D and McCarthy, Davis J and Smyth, Gordon K},
  journal={Bioinformatics},
  volume={26},
  number={1},
  pages={139--140},
  year={2010}
}

@article{wang2010kaks,
  title={{KaKs\_Calculator 2.0}: a toolkit incorporating gamma-series methods and sliding window strategies},
  author={Wang, Dapeng and Zhang, Yubin and Zhang, Zhang and Zhu, Jiang and Yu, Jun},
  journal={Genomics, Proteomics \& Bioinformatics},
  volume={8},
  number={1},
  pages={77--80},
  year={2010}
}
"""
    bib_path = LATEX_DIR / "references.bib"
    bib_path.write_text(bib_content, encoding="utf-8", newline="\n")

    tex_content = rf"""% PhytoFlow v0.5.0 Manuscript — Standard Journal LaTeX Template (Plant Methods / Bioinformatics)
\documentclass[11pt,a4paper]{{article}}

\usepackage[margin=2.2cm]{{geometry}}
\usepackage[T1]{{fontenc}}
\usepackage[utf8]{{inputenc}}
\usepackage{{mathptmx}}
\usepackage{{amsmath,amssymb}}
\usepackage{{graphicx}}
\usepackage{{booktabs}}
\usepackage{{tabularx}}
\usepackage{{array}}
\usepackage{{xcolor}}
\usepackage{{authblk}}
\usepackage{{lineno}}
\usepackage{{microtype}}
\usepackage[round,authoryear]{{natbib}}
\usepackage[colorlinks=true,linkcolor=teal,citecolor=teal,urlcolor=blue]{{hyperref}}

\definecolor{{accent}}{{HTML}}{{064E3B}}

\title{{\textbf{{\color{{accent}}PhytoFlow: A Cross-Platform Desktop Workbench Unifying One-Click Plant Transcriptomics, Gene Family Analysis, and Offline Publication Plotting}}}}

\author[1]{{Shuheng Yu}}
\author[1,*]{{Xiaoming Song}}
\affil[1]{{College of Life Sciences, North China University of Science and Technology, Tangshan 063210, Hebei, China}}
\affil[*]{{Corresponding author: Xiaoming Song (\texttt{{corresponding\_email@ncst.edu.cn}}); First author: Shuheng Yu (\texttt{{first\_author\_email@ncst.edu.cn}})}}
\date{{}}

\begin{{document}}
\maketitle

\begin{{abstract}}
\noindent\textbf{{Background:}} Wet-lab plant biologists routinely pair RNA-seq differential expression with transcription factor gene family characterization, yet existing tools force trade-offs between CLI container pipelines (\texttt{{nf-core/rnaseq}}, Snakemake) requiring root/Docker and modular desktop or web portals (TBtools-II, Galaxy, PlantCARE, OmicShare) requiring manual table handoffs or cloud uploads. Plant genomes also expose exon-less Gmove GFF3 files, unflagged 3$'$-UMI paired-end libraries, and gigabase-scale allopolyploid crop assemblies.

\medskip
\noindent\textbf{{Results:}} We present \textbf{{PhytoFlow (v0.5.0)}}, an MIT-licensed, cross-platform desktop workbench built around a zero-root, zero-Docker hybrid local--remote architecture. PhytoFlow integrates: (i) a Plant Pre-flight Validator featuring 3$'$-UMI PE protocol detection (\texttt{{PROTOCOL\_3PRIME\_MISMATCH}}), cross-portal ID normalization, and automatic Gmove \texttt{{CDS+UTR}} exon reconstruction; (ii) dual-engine Plant RNA-seq (\texttt{{Salmon}} and \texttt{{HISAT2+featureCounts}} $\rightarrow$ \texttt{{DESeq2}}/\texttt{{edgeR}} + full-universe BH non-model GO/KEGG, plus a remote Matrix route); (iii) a 7-stage Plant Gene Family module with stop-codon-corrected Nei--Gojobori Eq.~1 $K_a/K_s$, physical cis-element deduplication, and native RNA-seq linkage; and (iv) a 100\%-offline 24-tool \textbf{{BioChart Gallery}}. Across 19.39~GB allotetraploid \textit{{Brassica napus}} Darmor-bzh v10 (\texttt{{PRJNA682529}}, 108,190 reconstructed Gmove loci), \texttt{{Salmon}} vs.\ \texttt{{HISAT2+fC}} agreed at $r=0.9823$ ($\rho=0.9820$, 14,919 shared DEGs, 0 sign flips), \texttt{{DESeq2}} vs.\ \texttt{{edgeR}} reached $r=0.99996$ (99.56\% overlap, 0 flips), and linked \texttt{{BnaWRKY}} (291 members, 2.6~min) revealed 86 cold-responsive WRKYs (74 Up / 12 Down) with balanced A/C subgenome activation. On \textit{{A. thaliana}} \texttt{{PRJNA1222333 / GSE289280}}, the PE guard intercepted 3$'$-UMI reads in 10.0~s, and remote Matrix analysis across all 10 WT UMI matrices recovered 8/8 canonical markers (including \texttt{{WRKY53}} and \texttt{{WRKY6}}; \texttt{{DESeq2}} vs.\ \texttt{{edgeR}} $r=0.9898$, 0 flips; linked \texttt{{AtWRKY}} 37 Up / 1 Dn, \texttt{{AtNAC}} 44 Up / 9 Dn). Diploid \textit{{B. rapa}} (\texttt{{PRJDB14827}}, 1.05~GB PE) confirmed $r=0.9661$ / $0.9997$ (0 flips), and the full 7-stage production M2 worker passed 5/5 public portals in 75.0--135.3~s. Third-party benchmarks confirmed BioPython \texttt{{ProtParam}} ($r=1.0000$), \texttt{{KaKs\_Calculator 2.0 -m NG}} (127/127 exact \texttt{{Sd}}/\texttt{{Nd}}, $K_a/K_s$ $r=0.9989$), 3-way Bioconductor + exact full-universe \texttt{{fisher.test}}/BH GO ($\max|\Delta\log_{{10}}p|=4.26\times 10^{{-14}}$), and BioPython cis-scanning (3,720/3,720 = 100\%).

\medskip
\noindent\textbf{{Availability:}} MIT License at \url{{{repo_url}}} with 4-platform standalone CI builds (Windows x64, macOS arm64/x86\_64, Linux x64) and 69/69 \texttt{{pytest}} checks.
\end{{abstract}}

\section{{Introduction}}
Transcriptome profiling and genome-wide gene family characterization underpin contemporary plant functional genomics and crop improvement. Despite mature algorithms (\texttt{{fastp}}, \texttt{{Salmon}}, \texttt{{HISAT2}}, \texttt{{featureCounts}}, \texttt{{DESeq2}}, \texttt{{edgeR}}, \texttt{{HMMER3}}, \texttt{{MAFFT}}, \texttt{{FastTree}}), bridging raw crop sequencing archives to reproducible publication figures remains fragmented across CLI container engines (\texttt{{nf-core/rnaseq}} \citep{{ewels2020nfcore}}, Snakemake \citep{{molder2021snakemake}}), modular desktop toolkits (TBtools/TBtools-II \citep{{chen2020tbtools,chen2023tbtools2}}) relying on web portals such as PlantCARE \citep{{lescot2002plantcare}}, and cloud portals (Galaxy \citep{{galaxy2024}}, iDEP \citep{{ge2018idep}}) (Table~\ref{{tab:comparison}}). Real plant archives further expose exon-less Genoscope/Gmove GFF3 files (\textit{{B. napus}} Darmor-bzh v10), unflagged 3$'$-UMI paired-end libraries (\texttt{{PRJNA1222333}}, \texttt{{PRJNA1263448}}), and $\sim$1~Gb allopolyploid genomes. We developed \textbf{{PhytoFlow (v0.5.0)}} to unify double-click desktop ergonomics, offline publication plotting, and zero-root remote Linux automation.

\begin{{table*}}[t]
\centering
\caption{{Feature comparison of PhytoFlow (v0.5.0) against widely used bioinformatics platforms.}}
\label{{tab:comparison}}
\footnotesize
\setlength{{\tabcolsep}}{{4pt}}
\begin{{tabularx}}{{\textwidth}}{{X c c c c c c}}
\toprule
\textbf{{Capability}} & \textbf{{PhytoFlow}} & \textbf{{TBtools-II}} & \textbf{{nf-core}} & \textbf{{Galaxy}} & \textbf{{iDEP}} & \textbf{{CLI+R}} \\
\midrule
Double-click desktop GUI (Win/macOS/Linux) & \textbf{{Yes}} & Yes & No & No & No & No \\
One-click FASTQ / Matrix $\rightarrow$ Report + Figs & \textbf{{Yes}} & Modular & CLI & Manual & Matrix & Manual \\
Zero-root / Zero-Docker Linux SSH offload & \textbf{{Yes}} & No & Container & Admin & Cloud & Manual \\
3$'$-UMI PE guard \& Gmove exon merge & \textbf{{Yes}} & No & Manual & No & N/A & Custom \\
Dual RNA-seq engines (Salmon \& HISAT2+fC) & \textbf{{Yes}} & Limited & Yes & Separate & No & Manual \\
Full-universe BH non-model GO/KEGG & \textbf{{Yes}} & Yes & Downstream & Separate & Limited & Manual \\
Integrated 7-stage Gene Family pipeline & \textbf{{Yes}} & Modular & No & No & No & Manual \\
Offline 2000~bp cis-scanner + physical dedup & \textbf{{Yes}} & Web & No & No & No & Web \\
Native RNA-seq $\leftrightarrow$ Gene Family linkage & \textbf{{Yes}} & Manual & No & No & No & Custom \\
100\%-offline 24-tool BioChart Gallery + ZIP & \textbf{{Yes}} & Separate & No & Limited & Limited & Manual \\
Open-source license & \textbf{{MIT}} & Freeware & MIT & AFL-3.0 & GPL-3.0 & Custom \\
\bottomrule
\end{{tabularx}}
\end{{table*}}

\section{{Implementation and Architecture}}
PhytoFlow pairs a zero-bundler ES JavaScript frontend with a loopback-only FastAPI/Uvicorn service inside a native OS WebView (\texttt{{pywebview}}) and a declarative Plugin SDK. Security hardening verified across eight audit rounds (Supplementary Table~S5) includes retained \texttt{{127.0.0.1}} socket binding, \texttt{{TrustedHostMiddleware}}, separate master \texttt{{X-PhytoFlow-Token}} vs.\ scoped read-only HMAC \texttt{{file\_token}} links (rejecting master tokens in \texttt{{?token=}} with HTTP 401), \texttt{{Cache-Control: no-store}}, a global \texttt{{MPL\_RENDER\_LOCK}}, zero silent fallbacks, and detached rootless OpenSSH + Conda offload with CPU-load thread guardrails.

Prior to compute, \texttt{{preflight.py}} and remote workers enforce 3-way plant gene-ID parity (stripping RefSeq \texttt{{gene-}} and Ensembl \texttt{{gene:}}), multi-lane Illumina warnings, per-contig FASTA--GFF checks, a 3$'$-UMI PE protocol guard (\texttt{{PROTOCOL\_3PRIME\_MISMATCH}}), and automatic contiguous \texttt{{CDS+UTR}} exon merging for exon-less Gmove GFF3 files. The \texttt{{plant-rnaseq}} module executes \texttt{{fastp}} \citep{{chen2018fastp}} $\rightarrow$ \texttt{{Salmon}} \citep{{patro2017salmon}} or \texttt{{HISAT2}} \citep{{kim2019hisat2}} + \texttt{{featureCounts}} \citep{{liao2014featurecounts}} (or remote Matrix mode outputting honest \texttt{{cpm\_matrix.tsv}}) $\rightarrow$ \texttt{{DESeq2}} \citep{{love2014deseq2}} / \texttt{{edgeR}} GLM-QLF \citep{{robinson2010edger}} (preserving explicit \texttt{{de\_status}} diagnostics) and full-universe BH GO/KEGG enrichment. The \texttt{{plant-gene-family}} module runs \texttt{{hmmsearch}} \citep{{eddy2011hmmer}}, ExPASy ProtParam Table~1, \texttt{{MAFFT}} \citep{{katoh2013mafft}} + \texttt{{FastTree}} \citep{{price2010fasttree}} / \texttt{{IQ-TREE}}, offline PWM motifs, distance-based paralogs with stop-codon-corrected Nei--Gojobori Eq.~1 \citep{{nei1986kaks}} $K_a/K_s$, physical opposite-strand cis-element deduplication, and phylogeny-aligned linked RNA-seq heatmaps. An embedded 100\%-offline \textbf{{24-Tool BioChart Gallery}} exports Illustrator SVG, TrueType PDF, 300/600~DPI PNG, and reproducible Python script ZIP bundles.

\section{{Results}}
\subsection{{Flagship Allotetraploid \textit{{Brassica napus}} Validation (\texttt{{PRJNA682529}}, 19.39~GB)}}
We processed 6 distinct BioSamples (\texttt{{T24-1..3}} vs.\ \texttt{{T0-1..3}}; 140.72M PE pairs, 19.39~GB, 12/12 MD5-verified; Supplementary Table~S1A) against BnaOmics \textit{{B. napus}} cv.\ Darmor-bzh v10 (4n AACC, 923.8~Mb; Gmove GFF3 with 0 explicit \texttt{{exon}} rows) on \texttt{{gls}} (8 threads). Automatic \texttt{{CDS+UTR}} merging recovered all 108,190 coding loci. \texttt{{Salmon+DESeq2}} (25.6~min, 16,917 DEGs) and \texttt{{HISAT2+fC+DESeq2}} (92.3~min, 16,895 DEGs) agreed at $r=0.9823$ ($\rho=0.9820$, $n=45,016$ expressed genes; 14,919 genome-wide shared DEGs, Jaccard 0.7897, 0 sign flips; Fig.~\ref{{fig:bnapus}}A, Table~\ref{{tab:rnaseq}}). \texttt{{DESeq2}} vs.\ \texttt{{edgeR}} (48.2~min, 17,876 DEGs) reached $r=0.999959$ (16,842/16,917 = 99.56\% overlap, 0 flips; Fig.~\ref{{fig:bnapus}}B). Linked \texttt{{BnaWRKY}} (2.6~min, 291 members: 141 A / 144 C / 6 scaffold; median $K_a/K_s=0.2651$) identified 86 cold-responsive WRKYs (74 Up / 12 Down) with balanced subgenome activation (A: 36 Up / 5 Dn [29.1\%] vs.\ C: 38 Up / 7 Dn [31.3\%]; Fig.~\ref{{fig:bnapus}}C--D).

\begin{{figure*}}[t]
\centering
\includegraphics[width=0.96\textwidth]{{figures/Fig1_Bnapus_PRJNA682529_MultiOmics.png}}
\caption{{Flagship allotetraploid \textit{{Brassica napus}} Darmor-bzh v10 validation (\texttt{{PRJNA682529}}, 19.39~GB, 108,190 Gmove-reconstructed loci). (A) \texttt{{Salmon}} vs.\ \texttt{{HISAT2+fC}} ($r=0.9823$, 0 flips). (B) \texttt{{DESeq2}} vs.\ \texttt{{edgeR}} ($r=0.99996$, 0 flips). (C) Cold-stress volcano with 86 linked \texttt{{BnaWRKY}} DEGs. (D) Allotetraploid A vs.\ C subgenome symmetry.}}
\label{{fig:bnapus}}
\end{{figure*}}

\begin{{table*}}[t]
\centering
\caption{{End-to-end cross-engine RNA-seq validation across three real public Brassicaceae studies (8 threads on \texttt{{gls}}).}}
\label{{tab:rnaseq}}
\footnotesize
\setlength{{\tabcolsep}}{{3.5pt}}
\begin{{tabularx}}{{\textwidth}}{{l l l c c c c c}}
\toprule
\textbf{{Study \& Species}} & \textbf{{Input}} & \textbf{{Comparison}} & \textbf{{Runtime}} & \textbf{{Genes / DEGs}} & \textbf{{$\log_2$FC $r$ / $\rho$}} & \textbf{{Shared (Jacc.)}} & \textbf{{Flips}} \\
\midrule
\texttt{{PRJNA682529}} \textit{{B. napus}} & 19.39~GB PE (4n) & Salmon vs.\ HISAT2 & 25.6 / 92.3m & 108,190 / 16,917 vs.\ 16,895 & \textbf{{0.9823 / 0.9820}} & \textbf{{14,919}} (0.7897) & \textbf{{0}} \\
\texttt{{PRJNA682529}} \textit{{B. napus}} & 19.39~GB PE (4n) & DESeq2 vs.\ edgeR & 25.6 / 48.2m & 108,190 / 16,917 vs.\ 17,876 & \textbf{{0.99996 / 0.99999}} & \textbf{{16,842}} (0.9382) & \textbf{{0}} \\
\texttt{{PRJDB14827}} \textit{{B. rapa}} & 1.05~GB PE (2n) & Salmon vs.\ HISAT2 & 2.9 / 8.2m & 47,526 / 282 vs.\ 331 & \textbf{{0.9661 / 0.9581}} & \textbf{{229}} (0.5964) & \textbf{{0}} \\
\texttt{{PRJDB14827}} \textit{{B. rapa}} & 1.05~GB PE (2n) & DESeq2 vs.\ edgeR & 2.9 / 2.4m & 47,526 / 282 vs.\ 440 & \textbf{{0.9997 / 0.9998}} & \textbf{{281}} (0.6372) & \textbf{{0}} \\
\texttt{{GSE289280}} \textit{{A. thaliana}} & 10-WT UMI Matrix & DESeq2 vs.\ edgeR & 48.0 / 24.0s & 37,336 / 8,870 vs.\ 9,204 & \textbf{{0.9898 / 0.9902}} & \textbf{{8,815}} (0.9520) & \textbf{{0}} \\
\bottomrule
\end{{tabularx}}
\end{{table*}}

\subsection{{3$'$-UMI Protocol Guard, 10-WT \textit{{A. thaliana}} Matrix Route (\texttt{{GSE289280}}), and Linked \textit{{AtWRKY}}/\textit{{AtNAC}}}}
Raw \texttt{{PRJNA1222333}} PE FASTQs were intercepted in 10.0~s (\texttt{{R1 poly(T)10 = 95.7\%}} vs.\ \texttt{{R2 = 1.9\%}}). Routing all 10 SHA-256-verified author UMI WT matrices (\texttt{{GSM8788316}}--\texttt{{GSM8788325}}, 37,336 genes) through remote Matrix mode emitted honest \texttt{{cpm\_matrix.tsv}} and yielded 8,870 \texttt{{DESeq2}} DEGs (48.0~s; 615 GO terms at FDR $<0.05$ across 2,607 eligible terms) vs.\ 9,204 \texttt{{edgeR}} DEGs (24.0~s; $r=0.9898$, Jaccard 0.9520, 0 flips), recovering \textbf{{8/8 canonical markers}} including \texttt{{WRKY53}} ($+2.35$) and \texttt{{WRKY6}} ($+1.60$) (Fig.~\ref{{fig:ath}}, Supplementary Table~S2). Linked \textit{{AtWRKY}} (74.2~s, 72 members, median $K_a/K_s=0.3174$, cis 1,444 $\rightarrow$ 1,304) and \textit{{AtNAC}} (66.0~s, 114 members, median $K_a/K_s=0.3011$, cis 2,186 $\rightarrow$ 1,965) detected \textbf{{37 Up / 1 Down}} WRKY and \textbf{{44 Up / 9 Down}} NAC senescence DEGs (Figs.~\ref{{fig:wrky}}--\ref{{fig:nac}}).

\begin{{figure}}[t]
\centering
\includegraphics[width=0.86\textwidth]{{figures/Fig2A_GSE289280_10WT_Volcano.png}}\\[4pt]
\includegraphics[width=0.86\textwidth]{{figures/Fig2B_GSE289280_10WT_GO_Enrichment.png}}
\caption{{10-WT \textit{{A. thaliana}} Author-UMI Matrix Route (\texttt{{GSE289280}}, \texttt{{DESeq2}}): volcano plot recovering 8/8 markers (top) and full-universe BH GO bubble plot across 2,607 eligible terms (bottom).}}
\label{{fig:ath}}
\end{{figure}}

\begin{{figure}}[t]
\centering
\includegraphics[width=0.94\textwidth]{{figures/Fig3A_AtWRKY_4in1_Structure.png}}\\[4pt]
\includegraphics[width=0.86\textwidth]{{figures/Fig3C_AtWRKY_KaKs.png}}
\caption{{Hardened \textit{{AtWRKY}} (72 members) 4-in-1 structure (top) and descriptive fixed Nei--Gojobori $K_a/K_s$ distribution (bottom, median 0.3174, $n=25$).}}
\label{{fig:wrky}}
\end{{figure}}

\begin{{figure}}[t]
\centering
\includegraphics[width=0.68\textwidth]{{figures/Fig4B_AtNAC_Linked_Expression.png}}
\caption{{Hardened \textit{{AtNAC}} (114 members) phylogeny-aligned 10-WT senescence expression heatmap and $\log_2$FC DEG bars (44 Up / 9 Down).}}
\label{{fig:nac}}
\end{{figure}}

\subsection{{Diploid \textit{{B. rapa}} Cross-Validation, 5-Portal Production M2 Test, and Third-Party Benchmarks}}
On diploid \textit{{B. rapa}} \texttt{{PRJDB14827}} (10.56M PE pairs, 1.05~GB, Chiifu v4.1 BRAD), \texttt{{Salmon}} (2.9~min) vs.\ \texttt{{HISAT2+fC}} (8.2~min) agreed at $r=0.9661$ (0 flips), \texttt{{DESeq2}} vs.\ \texttt{{edgeR}} reached $r=0.9997$ (281/282 DEGs, 0 flips; Fig.~\ref{{fig:bench}}A), and linked \texttt{{BraWRKY}} (150 members) finished in 66.0~s. Running the complete 7-stage production M2 worker across five public portals passed \textbf{{5/5}} in 75.0--135.3~s with 0 residual \texttt{{gene:}} IDs (Table~\ref{{tab:stress}}, Fig.~\ref{{fig:bench}}B).

Third-party audits (Supplementary Fig.~S1, Table~S6) verified BioPython \texttt{{ProtParam}} \citep{{cock2009biopython}} (186 proteins: MW $r=1.000000$, GRAVY $r=0.999999$, pI $r=0.999796$), fixed NG86 Eq.~1 vs.\ \texttt{{KaKs\_Calculator 2.0 -m NG}} \citep{{wang2010kaks}} (127/127 exact \texttt{{Sd}}/\texttt{{Nd}}, $K_a$ $r=0.999972$, $K_a/K_s$ $r=0.998949$, $\rho=0.998053$), 10-WT 3-way Bioconductor concordance (\texttt{{edgeR}} $r=0.9993$, \texttt{{limma-voom}} \citep{{ritchie2015limma}} $r=0.9921$, 7,118 [95.89\%] 3-way DEGs; exact \texttt{{fisher.test}} $\max|\Delta\log_{{10}}p|=4.26\times10^{{-14}}$ and full-universe BH $\max|\Delta\log_{{10}}p_{{\text{{adj}}}}|=5.68\times10^{{-14}}$ across 615 GO terms), and offline motif/cis accuracy (99.7--100\% Pfam precision; 3,720/3,720 BioPython cis cells). All 69 automated \texttt{{pytest}} checks pass across 4-platform CI.

\begin{{table*}}[t]
\centering
\caption{{Five-portal real production M2 Gene Family worker stress test (complete 7 stages, 8 threads on \texttt{{gls}}).}}
\label{{tab:stress}}
\footnotesize
\begin{{tabular}}{{l l r r r c c r}}
\toprule
\textbf{{Portal}} & \textbf{{Species \& Assembly (Ploidy)}} & \textbf{{Size}} & \textbf{{WRKY}} & \textbf{{\texttt{{gene:}}}} & \textbf{{Valid/Undet. $K_a/K_s$ (Med.)}} & \textbf{{Cis Raw $\rightarrow$ Canon.}} & \textbf{{Time}} \\
\midrule
NCBI RefSeq & \textit{{A. thaliana}} TAIR10.1 (2n) & 119.7~Mb & \textbf{{72}} & 0 & 27 / 23 (0.3026) & 1,444 $\rightarrow$ 1,304 & 75.0~s \\
Ensembl Plants & \textit{{B. juncea}} ASM1870372v1 (4n AABB) & 933.5~Mb & \textbf{{175}} & 0 & 99 / 6 (0.2562) & 3,393 $\rightarrow$ 3,069 & 105.1~s \\
NGDC / GWH & \textit{{B. carinata}} 10167 (4n BBCC) & 1,067.9~Mb & \textbf{{288}} & 0 & 158 / 5 (0.2708) & 5,775 $\rightarrow$ 5,246 & 132.2~s \\
BRAD & \textit{{B. juncea}} Braju\_tum\_V2.0 (4n AABB) & 904.9~Mb & \textbf{{297}} & 0 & 161 / 2 (0.2753) & 5,831 $\rightarrow$ 5,287 & 120.1~s \\
BnaOmics & \textit{{B. napus}} Darmor-bzh v10 (4n AACC) & 923.8~Mb & \textbf{{291}} & 0 & 149 / 4 (0.2651) & 5,693 $\rightarrow$ 5,166 & 135.3~s \\
\bottomrule
\end{{tabular}}
\end{{table*}}

\begin{{figure*}}[t]
\centering
\includegraphics[width=0.96\textwidth]{{figures/Fig_Benchmark_Summary.png}}
\caption{{Multi-species validation and v0.5.0 runtime profile. (A) Diploid \textit{{B. rapa}} \texttt{{PRJDB14827}} cross-aligner concordance ($r=0.9661$, 0 flips). (B) Five-portal full 7-stage production M2 worker stress test. (C) Linked family DEG discovery across four plant systems. (D) Measured end-to-end wall-clock runtimes (log scale, 8 threads on \texttt{{gls}}).}}
\label{{fig:bench}}
\end{{figure*}}

\section{{Discussion}}
PhytoFlow unifies double-click desktop ergonomics and offline publication plotting with zero-root Linux server automation. Real-world crop validation directly hardened automated guardrails for exon-less Gmove GFF3 files and 3$'$-UMI paired-end libraries. Future Plugin SDK v1 extensions will add optional \texttt{{MCScanX}}/\texttt{{WGDI}} synteny confirmation, JASPAR Plantae PWM adapters, and signed institutional desktop installers.

\section*{{Data and Software Availability}}
Public cohorts: \texttt{{PRJNA682529}} (\textit{{B. napus}}), \texttt{{PRJDB14827}} (\textit{{B. rapa}}), and \texttt{{PRJNA1222333}} / \texttt{{GSE289280}} (\textit{{A. thaliana}}). PhytoFlow v0.5.0 is open source (MIT License) at \url{{{repo_url}}}.

\section*{{Author Contributions, Funding, and Competing Interests}}
\textbf{{Author Contributions:}} X.S.\ conceived and supervised the project and revised the manuscript. S.Y.\ designed and implemented PhytoFlow, executed all benchmarks, and drafted the manuscript. \textbf{{Funding:}} [Insert grant numbers]. \textbf{{Competing Interests:}} None declared.

\bibliographystyle{{plainnat}}
\bibliography{{references}}
\end{{document}}
"""
    main_tex = LATEX_DIR / "PhytoFlow_Manuscript.tex"
    main_tex.write_text(tex_content, encoding="utf-8", newline="\n")

    supp_tex_content = rf"""\documentclass[11pt,a4paper]{{article}}
\usepackage[margin=2.2cm]{{geometry}}
\usepackage[T1]{{fontenc}}
\usepackage[utf8]{{inputenc}}
\usepackage{{mathptmx}}
\usepackage{{amsmath,amssymb}}
\usepackage{{graphicx}}
\usepackage{{caption}}
\usepackage{{booktabs}}
\usepackage{{tabularx}}
\usepackage[colorlinks=true,urlcolor=blue]{{hyperref}}

\title{{\textbf{{Supplementary Information --- PhytoFlow (v0.5.0)}}}}
\author{{Shuheng Yu$^{{1}}$ and Xiaoming Song$^{{1,*}}$\\
\small $^{{1}}$College of Life Sciences, North China University of Science and Technology, Tangshan 063210, Hebei, China}}
\date{{}}

\begin{{document}}
\maketitle

\section*{{Supplementary Table S1. Verified Public Brassicaceae Cohorts}}
\begin{{table}}[h!]
\centering\footnotesize
\begin{{tabularx}}{{\textwidth}}{{l l l X}}
\toprule
\textbf{{BioProject / GEO}} & \textbf{{Species \& Reference}} & \textbf{{Samples}} & \textbf{{Accessions \& Verification}} \\
\midrule
\texttt{{PRJNA682529}} & \textit{{B. napus}} Darmor-bzh v10 (4n, Gmove) & 6 PE (19.39~GB) & \texttt{{SRR13197314/13/04}} (\texttt{{T\_0h}}) vs.\ \texttt{{SRR13197300/299/298}} (\texttt{{T\_24h}}); 12/12 MD5 verified \\
\texttt{{PRJDB14827}} & \textit{{B. rapa}} Chiifu v4.1 (2n, BRAD) & 6 PE (1.05~GB) & \texttt{{DRR420813--15}} (\texttt{{BL3F3\_CC}}) vs.\ \texttt{{DRR420816--18}} (\texttt{{BL3F3\_KK}}); 12/12 MD5 verified \\
\texttt{{GSE289280}} & \textit{{A. thaliana}} TAIR10.1 (2n, RefSeq) & 10 WT UMI matrices & \texttt{{GSM8788316--20}} (\texttt{{WT\_25d}}) vs.\ \texttt{{GSM8788321--25}} (\texttt{{WT\_45d}}); 10/10 SHA-256 verified \\
\bottomrule
\end{{tabularx}}
\end{{table}}

\section*{{Supplementary Table S6. Refreshed v0.5.0 Independent Third-Party Validation}}
\begin{{table}}[h!]
\centering\footnotesize
\begin{{tabularx}}{{\textwidth}}{{l l l X}}
\toprule
\textbf{{ID}} & \textbf{{Module}} & \textbf{{Reference}} & \textbf{{Real Plant Dataset \& Concordance}} \\
\midrule
B1 & ProtParam Table~1 & BioPython \texttt{{ProtParam}} & 186 \textit{{A. thaliana}} proteins: MW $r=1.000000$, GRAVY $r=0.999999$, pI $r=0.999796$. \\
B2 & Fixed NG86 Eq.~1 & \texttt{{KaKs\_Calculator 2.0 -m NG}} & 127 pairs: 127/127 exact \texttt{{Sd}}/\texttt{{Nd}}; 68 reliable ($K_s\le2$) pairs $K_a$ $r=0.999972$, $K_a/K_s$ $r=0.998949$ ($\rho=0.998053$, mean diff $+0.0102$). \\
B3 & 10-WT DE \& GO & \texttt{{edgeR}}, \texttt{{limma-voom}}, \texttt{{fisher.test}} & \texttt{{GSE289280}} (14,818 genes; 2,607 eligible GO, 615 FDR $<0.05$): vs.\ \texttt{{edgeR}} $r=0.9993$, \texttt{{limma}} $r=0.9921$, 7,118 (95.89\%) 3-way DEGs; exact Fisher $\max|\Delta\log_{{10}}p|=4.26\times10^{{-14}}$, full BH $5.68\times10^{{-14}}$. \\
B4 & Motifs \& Cis & \texttt{{HMMER3}} \& BioPython \texttt{{Bio.Seq}} & WRKY 100\% precision/recall; NAC 99.7\% precision / 73.7\% recall; Cis 3,720/3,720 (100\%) exact + MeJA physical dedup (280 $\rightarrow$ 140). \\
\bottomrule
\end{{tabularx}}
\end{{table}}

\begin{{figure}}[h!]
\centering
\includegraphics[width=0.96\textwidth]{{figures/FigS1_External_GoldStandard_Validation.png}}
\caption*{{\textbf{{Supplementary Figure S1.}} Independent third-party gold-standard validation of PhytoFlow v0.5.0.}}
\end{{figure}}

\begin{{figure}}[h!]
\centering
\includegraphics[width=0.88\textwidth]{{figures/FigS2A_Bnapus_WRKY_KaKs.png}}\\[4pt]
\includegraphics[width=0.88\textwidth]{{figures/FigS2B_Bnapus_WRKY_ChromMap.png}}
\caption*{{\textbf{{Supplementary Figure S2.}} Allotetraploid \textit{{B. napus}} Darmor-bzh v10 \texttt{{BnaWRKY}} $K_a/K_s$ (median 0.2651) and A/C subgenome chromosomal map (291 members).}}
\end{{figure}}

\section*{{Repository \& Reproduction}}
Complete Supplementary Tables S1--S6, unsigned OS launch notes, and all Sprint~B reproduction scripts are available at \url{{{repo_url}}}.
\end{{document}}
"""
    supp_tex = LATEX_DIR / "Supplementary_Information.tex"
    supp_tex.write_text(supp_tex_content, encoding="utf-8", newline="\n")

    overleaf_zip = LATEX_DIR / "PhytoFlow_Overleaf_Bundle.zip"
    with zipfile.ZipFile(overleaf_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for fname in ("PhytoFlow_Manuscript.tex", "Supplementary_Information.tex", "references.bib"):
            zf.write(LATEX_DIR / fname, arcname=fname)
        for p in sorted(latex_figs.glob("*.png")):
            zf.write(p, arcname=f"figures/{p.name}")

    return main_tex, supp_tex, bib_path, overleaf_zip


def main() -> None:
    parser = argparse.ArgumentParser(description="Export PhytoFlow v0.5.0 manuscript to Word (.docx) and LaTeX (.tex/.bib/ZIP).")
    parser.add_argument("--repo-url", default=DEFAULT_REPO_URL, help="GitHub repository URL to embed in outputs.")
    args = parser.parse_args()

    main_docx, supp_docx = build_word_manuscript(args.repo_url)
    main_tex, supp_tex, bib_path, overleaf_zip = build_latex_package(args.repo_url)

    print(f"[WORD]  {main_docx} ({main_docx.stat().st_size / 1024:.1f} KB)")
    print(f"[WORD]  {supp_docx} ({supp_docx.stat().st_size / 1024:.1f} KB)")
    print(f"[LATEX] {main_tex} ({main_tex.stat().st_size / 1024:.1f} KB)")
    print(f"[LATEX] {supp_tex} ({supp_tex.stat().st_size / 1024:.1f} KB)")
    print(f"[BIB]   {bib_path} ({bib_path.stat().st_size / 1024:.1f} KB)")
    print(f"[ZIP]   {overleaf_zip} ({overleaf_zip.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
