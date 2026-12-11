#!/usr/bin/env python3
"""One-click Academic Manuscript Exporter for PhytoFlow (Word .docx + LaTeX .tex/.bib + Overleaf ZIP).

Usage:
    python scripts/export_manuscript.py [--repo-url https://github.com/<user>/PhytoFlow]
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

DEFAULT_REPO_URL = "https://github.com/<GITHUB_USER>/PhytoFlow"

# =============================================================================
# Shared Styling Helpers for Publication-Grade Word (.docx)
# =============================================================================


def _set_cell_margins(cell, top=80, bottom=80, left=110, right=110) -> None:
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
    """Apply journal-standard three-line table borders (top thick, header rule, bottom thick)."""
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
    # Stronger bottom border under header row + repeat header row on page splits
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
    """Render **bold**, *italic*, `code`, _{sub}, ^{sup} cleanly into Word runs."""
    token_re = re.compile(
        r"(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`|\^\{[^}]+\}|_\{[^}]+\})"
    )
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
            r.font.size = Pt(max(8.5, base_size - 1.0))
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
        sec.top_margin = Inches(0.9)
        sec.bottom_margin = Inches(0.9)
        sec.left_margin = Inches(0.95)
        sec.right_margin = Inches(0.95)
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
    _add_rich_runs(p, f"**{title}**", base_size=11.2, base_color=RGBColor(0x0F, 0x17, 0x2A))


def _add_body(doc: Document, text: str, space_after: float = 5.0, justify: bool = True) -> None:
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY if justify else WD_ALIGN_PARAGRAPH.LEFT
    p.paragraph_format.space_after = Pt(space_after)
    _add_rich_runs(p, text, base_size=10.5)


def _add_bullet(doc: Document, text: str) -> None:
    p = doc.add_paragraph(style="List Bullet")
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.space_after = Pt(3)
    _add_rich_runs(p, text, base_size=10.2)


def _add_table(doc: Document, caption: str, headers: Sequence[str], rows: Sequence[Sequence[str]], font_size: float = 8.8) -> None:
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
        _set_cell_margins(cell, 70, 70, 80, 80)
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
            _set_cell_margins(cell, 55, 55, 80, 80)
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
            p = cell.paragraphs[0]
            p.paragraph_format.space_after = Pt(0)
            _add_rich_runs(p, val, base_size=font_size)

    sp = doc.add_paragraph()
    sp.paragraph_format.space_after = Pt(4)


def _add_figure(doc: Document, img_paths: List[Tuple[Path, float]], caption: str) -> None:
    for img_path, width_in in img_paths:
        if not img_path.exists():
            continue
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.space_before = Pt(8)
        p.paragraph_format.space_after = Pt(2)
        p.paragraph_format.keep_with_next = True
        p.add_run().add_picture(str(img_path), width=Inches(width_in))
    cap = doc.add_paragraph()
    cap.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    cap.paragraph_format.space_after = Pt(9)
    _add_rich_runs(cap, caption, base_size=9.2, base_color=RGBColor(0x33, 0x41, 0x55))


# =============================================================================
# 1. Word (.docx) Main Manuscript & Supplementary Information Builder
# =============================================================================


def build_word_manuscript(repo_url: str) -> Tuple[Path, Path]:
    WORD_DIR.mkdir(parents=True, exist_ok=True)
    doc = _init_academic_doc("PhytoFlow: One-Click Plant Multi-Omics Desktop Workbench")

    # Title block
    tp = doc.add_paragraph()
    tp.alignment = WD_ALIGN_PARAGRAPH.LEFT
    tp.paragraph_format.space_after = Pt(8)
    tr = tp.add_run(
        "PhytoFlow: A Cross-Platform Desktop Workbench Unifying One-Click Plant Transcriptomics and Gene Family Analysis"
    )
    tr.bold = True
    tr.font.name = "Times New Roman"
    tr.font.size = Pt(16.5)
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
        "**Keywords:** Plant transcriptomics; RNA-seq automation; Gene family analysis; Brassicaceae; Polyploid plant genomes; Desktop bioinformatics workbench; Reproducible workflows",
        base_size=9.5,
    )

    # Structured Abstract
    _add_h1(doc, "Abstract")
    _add_body(
        doc,
        "**Motivation:** Wet-lab plant biologists routinely perform paired RNA-seq differential expression and gene family analyses to identify candidate transcription factors and functional loci. Yet existing software forces a trade-off between command-line workflow engines (e.g., `nf-core/rnaseq`, Snakemake) that require Linux, Docker, or root administration, and modular graphical toolkits (e.g., TBtools-II, Galaxy, and external web portals such as MEME Suite and PlantCARE) that require users to manually chain disparate utilities, reformat intermediate tables, and rely on third-party web servers. Furthermore, plant genomics introduces distinct technical failure modes—heterogeneous GFF3/GTF dialects across public repositories, pervasive alternative splicing, and gigabase-scale polyploid crop genomes that exceed laptop memory while campus Linux servers disallow root or Docker containers.",
    )
    _add_body(
        doc,
        "**Results:** We present **PhytoFlow**, an open-source, cross-platform (Windows, macOS, Linux) double-click desktop workbench engineered around a hybrid local–remote architecture requiring neither root privileges nor Docker. PhytoFlow integrates: (i) a **Plant Pre-flight Validator & GFF3 Auto-Cleaner** that resolves chromosome drift, normalizes heterogeneous repository gene identifiers (`gene-`, `gene:`, `locus_tag`), flags multi-lane Illumina pseudoreplication, and extracts longest coding isoforms prior to compute; (ii) an integrated **Plant RNA-seq Pipeline** (`fastp` → `Salmon` or `HISAT2 + featureCounts` → `DESeq2/edgeR` → custom non-model plant GO/KEGG enrichment) paired with an interactive vector Plot Studio; and (iii) an integrated **Plant Gene Family Module** (`HMMER3/BLASTP`, ExPASy ProtParam physicochemical Table 1, `MAFFT` + `FastTree`/`IQ-TREE`, zero-dependency conserved motif discovery, distance-based duplication classification with saturation-aware Nei–Gojobori *K*_{a}/*K*_{s}, and a built-in offline 2000 bp plant cis-regulatory element scanner) with **native linkage to completed RNA-seq runs**. On a six-library public *Arabidopsis thaliana* leaf senescence contrast (`PRJNA1222333`, 23.05M read pairs), `Salmon` and `HISAT2+featureCounts` showed high cross-engine agreement across 38,295 shared genes (mean log_{2}(TPM+1) Pearson *r* = 0.9498, log_{2}FC *r* = 0.9263, 93.42% DEG overlap, and the same ten leading GO terms with ranks 6 and 7 exchanged) in 13.5–17.4 minutes on 4 threads. Native transcriptome linkage completed *AtWRKY* (72 members; 29 Up / 2 Down senescence DEGs, including `WRKY75` at +7.91 log_{2}FC) in 80.0 s and *AtNAC* (114 members; offline recovery of all five canonical NAC subdomains A–E; 37 Up / 5 Down DEGs, including `ORE1/ANAC092` at +5.68 and `NAP/ANAC029` at +2.91) in 55.1 s. Across five public plant genome databases spanning diploid *A. thaliana* and ~1 Gb allotetraploid *Brassica* crops (NCBI RefSeq, Ensembl Plants, NGDC/GWH, BRAD, BnaOmics), PhytoFlow achieved a 100% pass rate (5/5) in under 22 s per genome. Independent third-party gold-standard benchmarks confirmed numerical fidelity against BioPython ProtParam (186 proteins: MW *r* = 1.0000, GRAVY *r* = 1.0000, pI *r* = 0.9998), official `KaKs_Calculator 2.0` (`-m NG` *K*_{a}/*K*_{s} *r* = 0.9972; 54/54 saturated exclusions confirmed), independent Bioconductor `edgeR`/`limma-voom` (log_{2}FC *r* = 0.9984 / 0.9890; 97.2% three-way DEG consensus; exact `fisher.test` GO identity within 4.26×10^{-14} across 576 terms), and BioPython promoter scanning (3,720/3,720 cells = 100.0%).",
    )
    _add_body(
        doc,
        f"**Availability and Implementation:** PhytoFlow is implemented in Python (FastAPI, pywebview, NumPy/Pandas/SciPy/Matplotlib), vanilla ES JavaScript, and R (`DESeq2/edgeR`), and is released under the permissive **MIT License** with standalone desktop build specifications (`PyInstaller`) and automated CI workflows for Windows, macOS, and Linux. Every completed run emits a machine-readable `reproducibility_bundle.json` capturing exact tool versions, parameters, commands, and citations. Source code, tests, case-study scripts, and pre-built bundles are openly available at `{repo_url}`.",
    )

    # 1. Introduction
    _add_h1(doc, "1. Introduction")
    _add_body(
        doc,
        "Transcriptome profiling (RNA-seq) and genome-wide gene family characterization represent the two most widely adopted computational analyses in contemporary plant molecular biology, stress physiology, and crop improvement. A typical functional genomics study follows a tightly coupled trajectory: investigators first quantify genome-wide transcriptional responses to a developmental or stress cue (e.g., drought, salinity, pathogen challenge, or leaf senescence) and subsequently dissect candidate transcription factor (TF) families—such as WRKY, NAC, MYB, or bHLH—to integrate phylogeny, conserved domains and motifs, exon–intron architecture, chromosomal duplication history, promoter cis-regulatory elements, and expression dynamics into publication-ready figures.",
    )
    _add_body(
        doc,
        "Despite the maturity of underlying algorithms (`fastp`, `Salmon`, `HISAT2`, `featureCounts`, `DESeq2`, `HMMER3`, `MAFFT`, `FastTree`), bridging raw sequencing data and genome assemblies to integrated biological interpretation remains a persistent practical barrier for wet-lab plant researchers. Current tools fall into three fragmented paradigms (Table 1): (1) **Command-line workflow managers** (`nf-core/rnaseq` [Ewels et al., 2020], Snakemake [Mölder et al., 2021]) offer scalability but require Linux shell expertise and Docker/Singularity containers often disallowed on shared campus servers without root privileges, while providing no desktop GUI or downstream gene family integration; (2) **Modular desktop toolkits** (TBtools and TBtools-II [Chen et al., 2020, 2023]) lowered barriers for individual tasks via desktop GUIs, yet executing complete RNA-seq and gene family studies still requires chaining separate sub-tools sequentially, reformatting intermediate tables, and switching to external web portals (ExPASy ProtParam, MEME Suite, PlantCARE [Lescot et al., 2002]); and (3) **Web-based portals** (Galaxy [Galaxy Community, 2024], iDEP [Ge et al., 2018]) encounter multi-gigabyte FASTQ upload bottlenecks, storage quotas, and limited custom non-model genome support.",
    )
    _add_body(
        doc,
        "Moreover, plant genomes expose routine edge cases that break generic pipelines: incompatible GFF3/GTF dialects across NCBI RefSeq (`gene-` prefixes and `locus_tag`), Ensembl Plants (`gene:` prefixes), NGDC/GWH, BRAD, and BnaOmics; pervasive alternative splicing requiring longest-isoform deduplication and unified `tx2gene` mapping; and frequent whole-genome duplication (WGD) and allopolyploidy producing 0.9–1.1 Gb crop genomes (*Brassica napus*, *B. juncea*, *B. carinata*) that exceed laptop RAM while institutional Linux servers enforce non-root policies and multi-user CPU contention. To address these gaps, we developed **PhytoFlow**, a double-click cross-platform desktop workbench built specifically for plant biologists.",
    )

    _add_table(
        doc,
        "**Table 1.** Feature comparison of PhytoFlow against widely used transcriptomics and plant bioinformatics platforms.",
        ["Capability", "PhytoFlow (v0.4.0)", "TBtools-II", "nf-core/rnaseq", "Galaxy", "iDEP", "Manual CLI+R"],
        [
            ["Double-click desktop GUI (Win/macOS/Linux)", "**Yes (Native WebView)**", "Yes (Java Swing)", "No (CLI)", "No (Web)", "No (Web)", "No (CLI)"],
            ["One-click end-to-end FASTQ → Report + Figures", "**Yes (single launch)**", "Partial (modular)", "Yes (CLI config)", "Manual workflow", "Matrix only", "Manual scripts"],
            ["Zero-root / Zero-Docker remote Linux SSH offload", "**Yes (OpenSSH+Conda)**", "No (local only)", "Docker/Singularity", "Server admin", "Cloud only", "Manual SSH"],
            ["Shared-server CPU-load thread guardrail", "**Yes (automatic)**", "No", "Executor-dep.", "Queue-based", "N/A", "Manual"],
            ["Plant GFF3 auto-cleaner (RefSeq/Ensembl/4n)", "**Yes (built-in)**", "Separate tools", "Manual GTF prep", "Separate tools", "Model species", "Custom scripts"],
            ["Dual RNA-seq engines (Salmon & HISAT2+fC)", "**Yes (selectable)**", "Limited", "Yes", "Separate tools", "No", "Manual"],
            ["Non-model custom GO/KEGG background", "**Yes (TSV/GAF)**", "Yes", "Downstream", "Separate tools", "Limited", "Manual R"],
            ["Integrated 7-step Gene Family pipeline", "**Yes (single launch)**", "Modular sub-tools", "No", "No", "No", "CLI + web"],
            ["Offline 2000 bp plant cis-element scanner", "**Yes (20 motifs)**", "External PlantCARE", "No", "No", "No", "External web"],
            ["Native RNA-seq ↔ Gene Family linkage", "**Yes (dropdown link)**", "Manual join", "No", "No", "No", "Custom R"],
            ["Interactive post-run SVG/PNG Plot Studio", "**Yes (+24 BioCharts)**", "Separate plotters", "No", "Limited", "Yes", "Manual R"],
            ["Machine-readable reproducibility_bundle.json", "**Yes (auto)**", "No", "Nextflow trace", "History export", "Partial", "Manual"],
            ["Open-source license", "**MIT**", "Freeware", "MIT", "AFL-3.0", "GPL-3.0", "Custom"],
        ],
        font_size=8.0,
    )

    # 2. Implementation and Architecture
    _add_h1(doc, "2. Implementation and Architecture")
    _add_h2(doc, "2.1 Hybrid Local–Remote Desktop Architecture and Security Model")
    _add_body(
        doc,
        "PhytoFlow comprises three decoupled layers: (1) a zero-bundler ES JavaScript frontend (`frontend/`); (2) a loopback-only FastAPI/Uvicorn REST service (`phytoflow/api/app.py`) hosted inside a native operating-system WebView via `pywebview` (Microsoft EdgeWebView2 on Windows, WKWebView on macOS, WebKitGTK on Linux, with `--web` fallback); and (3) a declarative Plugin SDK (`plugins/*/plugin.manifest.json`) supporting Local Zero-Dep Mode and Remote SSH Mode.",
    )
    _add_body(
        doc,
        "Because a desktop workbench orchestrates local files and SSH sessions, PhytoFlow enforces defense-in-depth hardening verified across three independent code audits (Supplementary Table S5): (i) race-free loopback binding via a dedicated retained `127.0.0.1` socket passed directly to `uvicorn.Server.run(sockets=[sock])`; (ii) `TrustedHostMiddleware` (`127.0.0.1`/`localhost`) blocking DNS rebinding, combined with a per-launch 256-bit `X-PhytoFlow-Token` header and `SameSite=Strict; HttpOnly` cookie authentication on `/api/*`; (iii) canonical path resolution blocking symbolic-link escapes outside the job workspace (`_resolve_safe_job_file`); and (iv) rootless, container-free remote offload over OpenSSH using single-stream LF-normalized `tar -xzf -` staging (preventing `sshd MaxStartups` throttling), detached `setsid nohup` execution with automatic reattach, and an automatic CPU-load thread guardrail (throttling threads to ≤ 4 when remote 1-minute load exceeds 90% of cores).",
    )

    _add_h2(doc, "2.2 Plant Genomics Pre-Flight Validator and GFF3 Auto-Cleaner")
    _add_body(
        doc,
        "Before compute begins, `phytoflow/core/preflight.py` validates FASTQ integrity and pairing, strips single-lane Illumina `_S\\d+_L\\d{3}` suffixes cleanly, and warns explicitly when multiple technical lanes (`L001`, `L002`, ...) belong to the same biological sample to prevent pseudoreplication. Every annotated GFF3/GTF contig is reconciled against reference FASTA headers (emitting `CHROM_PARTIAL_MISMATCH` warnings or blocking errors when >50% of annotated contigs are missing). Gene identifiers are normalized across NCBI RefSeq (`gene-`, `locus_tag`) and Ensembl Plants (`gene:`), and strand- and phase-aware CDS/exon extraction outputs harmonized `cleaned.gff3`, `tx2gene.tsv`, `longest_isoforms.tsv`, and `transcripts.fa`.",
    )

    _add_h2(doc, "2.3 One-Click Plant RNA-seq Module (plant-rnaseq)")
    _add_body(
        doc,
        "In Remote SSH Mode, a stdlib-only orchestrator (`run_rnaseq_remote.py`) executes `fastp` [Chen et al., 2018] QC followed by user-selectable quantification over a strictly identical gene universe: the cleaner emits synchronized `tx2gene.tsv`, `transcripts.fa`, and a standardized `cleaned.gtf` in which every `exon` carries the identical normalized `gene_id` and `transcript_id`. Users choose either `Salmon` [Patro et al., 2017] (`--validateMappings --gcBias --seqBias` summarized via `tx2gene.tsv`) or `HISAT2` [Kim et al., 2019] → `samtools sort` → `featureCounts -a cleaned.gtf -t exon -g gene_id` [Liao et al., 2014] (adding `-p --countReadPairs` for paired-end reads). Downstream R (`run_deseq2_enrich.R`) executes `DESeq2` [Love et al., 2014] (with `edgeR` [Robinson et al., 2010] fallback) and vectorized hypergeometric GO/KEGG enrichment for custom non-model plant TSV/GAF/eggNOG tables (filtering root terms and restricting background size to 5 ≤ bg ≤ 1500, Benjamini–Hochberg FDR). Compact outputs return to the desktop for interactive SVG/PNG Plot Studio customization (`POST /api/jobs/{id}/replot`) and bilingual HTML reporting.",
    )

    _add_h2(doc, "2.4 One-Click Plant Gene Family Module (plant-gene-family) and Native RNA-seq Linkage")
    _add_body(
        doc,
        "Given genome FASTA, GFF3/GTF, and a Pfam `.hmm` profile (plus optional seed FASTA and a completed PhytoFlow RNA-seq job selected via dropdown), PhytoFlow executes seven integrated stages: (1) longest-isoform proteome, CDS, exon/CDS structure, and strand-aware 2000 bp promoter extraction; (2) `hmmsearch --domtblout` [Eddy, 2011] (+ optional `blastp` intersection) and chromosomal naming (`<Prefix>1..N`); (3) ExPASy ProtParam-compatible physicochemical Table 1 (length, MW, Bjellqvist pI, Kyte–Doolittle GRAVY, Ikai aliphatic index); (4) `MAFFT --auto` [Katoh and Standley, 2013] + `FastTree -lg -gamma` [Price et al., 2010] (or `IQ-TREE`) plus zero-dependency iterative log-odds PWM conserved motif discovery (8 motifs, width 12 aa); (5) nearest-neighbor paralog pairing (≥35% identity over ≥30 aa) classified conservatively by genomic distance (**Tandem** ≤200 kb, **Proximal** 200 kb–1 Mb, **Dispersed / WGD-candidate** synteny unverified) with exact codon-back-translated Nei–Gojobori (1986) *K*_{a}/*K*_{s} (recording `NaN`/`Undetermined` whenever *S* < 5, *N* < 10, Jukes–Cantor saturation *p* ≥ 0.74, or *K*_{s} ≤ 10^{-4}); (6) built-in offline both-strand scanning of 20 curated plant cis-regulatory motifs (Supplementary Table S3); and (7) rendering of five synchronized SVG+PNG figures including a phylogeny-aligned linked RNA-seq expression heatmap with side-by-side log_{2}FC bars and significance stars.",
    )

    # 3. Results
    _add_h1(doc, "3. Results")
    _add_h2(doc, "3.1 Public Plant RNA-seq Validation and Cross-Engine Concordance (PRJNA1222333)")
    _add_body(
        doc,
        "We assessed end-to-end cross-engine agreement in a six-library public *Arabidopsis thaliana* Col-0 leaf senescence contrast (`PRJNA1222333`: 3 senescing `WT_45d` vs. 3 mature `WT_25d` replicates; 23.05M paired-end read pairs, 2.22 GB compressed; Supplementary Table S1) against NCBI RefSeq TAIR10.1 (`GCF_000001735.4`) and official TAIR GO annotations (141,333 gene–GO pairs) on a shared 128-core Linux server (`gls`, capped at 4 threads). `HISAT2 + featureCounts + DESeq2` finished in **13.5 min (810.1 s)** and `Salmon + DESeq2` finished in **17.4 min (1,045.1 s)**, including de novo index construction.",
    )
    _add_body(
        doc,
        "Across all **38,295 shared normalized gene IDs**, per-sample log_{2}(TPM+1) Pearson correlation ranged from *r* = 0.9486 to 0.9511 (mean *r* = 0.9498; Spearman ρ = 0.9479), and genome-wide log_{2}FC correlated at *r* = 0.9263 (Fig. 4A; Supplementary Table S2). `Salmon + DESeq2` called 6,730 DEGs (3,043 Up / 3,687 Down; |log_{2}FC| ≥ 1, *p*_{adj} < 0.05) and `HISAT2 + featureCounts + DESeq2` called 6,661 DEGs (3,040 Up / 3,621 Down), sharing **6,223 DEGs** (**93.42%** overlap of the smaller set; Jaccard **0.8682**). Across combined DEGs (not direction-stratified), both engines recovered the exact same ten leading GO terms—with ranks 6 and 7 exchanged (`translation` vs. `thylakoid`)—centered on chloroplast/plastid and ribosomal components (*p*_{adj} < 10^{-79}, 576–577 total enriched terms; Fig. 1). Six of eight pre-selected literature markers met the DEG cutoff in the expected direction in both engines (Fig. 1, Fig. 4A): `SAG12` (`AT5G45890`, +14.41 log_{2}FC), `WRKY75` (`AT5G13080`, +7.91), `ORE1/ANAC092` (`AT5G39610`, +5.68), and `NAP/ANAC029` (`AT1G69490`, +2.91) upregulated, alongside `RBCS1A` (`AT1G67090`, -4.96) and `CAB1/LHCB1.3` (`AT1G29930`, -5.49) downregulated; early-senescence regulators `WRKY53` and `WRKY6` did not reach significance at this 45-day time point (Supplementary Table S2).",
    )

    _add_figure(
        doc,
        [
            (FIGS_DIR / "Fig2A_PRJNA1222333_Volcano.png", 5.8),
            (FIGS_DIR / "Fig2B_PRJNA1222333_GO_Enrichment.png", 5.8),
        ],
        "**Figure 1.** One-click PhytoFlow plant RNA-seq outputs on public *Arabidopsis thaliana* leaf senescence data (`PRJNA1222333`, `WT_45d` vs. `WT_25d`, `HISAT2 + featureCounts + DESeq2`). (Top) Interactive Volcano plot highlighting canonical senescence activators (`SAG12`, `WRKY75`, `ORE1`) and photosynthetic repressors (`RBCS1A`, `CAB1`). (Bottom) Custom background-aware Gene Ontology enrichment bubble plot using official TAIR GAF annotations.",
    )

    _add_h2(doc, "3.2 Native Transcriptomics–Gene Family Closed Loop on AtWRKY and AtNAC")
    _add_body(
        doc,
        "Linking `PF03106.23` (WRKY) and `PF02365` (NAM/NAC) directly to the completed `PRJNA1222333` RNA-seq job demonstrated rapid end-to-end multi-omics integration on 4 threads:",
    )
    _add_bullet(
        doc,
        "***Arabidopsis* WRKY Family (80.0 s; Job `pf_20261211_113550_ac675c`):** Identified **72 WRKY members** (`AtWRKY1`–`AtWRKY72`) across all 5 nuclear chromosomes (matching TAIR10 literature counts of 72–74). PhytoFlow's zero-dependency motif engine recovered the canonical `YRWRKYGQ` heptapeptide (Motif 1) and zinc-finger motifs (`CPARKHVE`, `SIVITTYE`, `PYPRSYYR`; Fig. 2, top). Distance-based pairing yielded 3 Tandem, 1 Proximal, and 46 Dispersed / WGD-candidate pairs; among 26 estimable pairs (24 marked `Undetermined` due to saturation/*K*_{s}=0), median *K*_{a}/*K*_{s} was **0.257** (all < 1.0; Fig. 2, bottom). Native RNA-seq linkage spotlighted **29 Upregulated and 2 Downregulated WRKY DEGs** (Fig. 4C), led by `WRKY75` (`AT5G13080`, +7.91 log_{2}FC, *p*_{adj} = 9.79 × 10^{-15}).",
    )
    _add_bullet(
        doc,
        "***Arabidopsis* NAC Family (55.1 s; Job `pf_20261211_113111_91806b`):** Identified **114 NAC members** (`AtNAC1`–`AtNAC114`) across all 5 chromosomes (literature range: 105–117). Without invoking MEME, the offline motif finder recovered **all five canonical N-terminal NAC subdomains (A–E)** in conserved N-to-C order: `M1: LPPGFRFH` (A), `M5: GEKEWYFF` (B), `M3: NWIMHEYR` (C), `M2: TGSGYWKA` (D), and `M4: GMKKTLVF` (E). Distance-based pairing yielded 13 Tandem, 3 Proximal, and 61 Dispersed / WGD-candidate pairs; among 47 estimable pairs (30 undetermined), median *K*_{a}/*K*_{s} was **0.260** (Fig. 3, bottom). Native `PRJNA1222333` linkage detected **37 Upregulated and 5 Downregulated NAC DEGs** (Fig. 3, top; Fig. 4C), highlighting master senescence regulators `ORE1/ANAC092` (+5.68), `ORS1/ANAC059`, `NAP/ANAC029` (+2.91), and `ANAC046`.",
    )

    _add_figure(
        doc,
        [
            (FIGS_DIR / "Fig3A_AtWRKY_4in1_Structure.png", 6.1),
            (FIGS_DIR / "Fig3C_AtWRKY_KaKs.png", 5.8),
        ],
        "**Figure 2.** One-click *Arabidopsis thaliana* WRKY (`PF03106.23`, 72 members) integrated gene family outputs linked to `PRJNA1222333`. (Top) 4-in-1 aligned phylogram, Pfam domains, offline-discovered conserved motifs (`M1: YRWRKYGQ`), and exon–intron gene structures. (Bottom) Saturation-filtered Nei–Gojobori *K*_{a} vs. *K*_{s} scatter and *K*_{a}/*K*_{s} distribution (median 0.257 across 26 estimable pairs; 24 saturated/*K*_{s}=0 pairs transparently excluded).",
    )

    _add_figure(
        doc,
        [
            (FIGS_DIR / "Fig4B_AtNAC_Linked_Expression.png", 4.6),
            (FIGS_DIR / "Fig4C_AtNAC_KaKs.png", 5.8),
        ],
        "**Figure 3.** Native transcriptome-linked *Arabidopsis thaliana* NAC (`PF02365`, 114 members) analysis (`55.1 s`). (Top) Phylogeny-ordered linked RNA-seq row Z-score heatmap and side-by-side log_{2}FC DEG bar plot (37 Up / 5 Down, spotlighting `ORE1/ANAC092`, `ORS1/ANAC059`, and `NAP/ANAC029`). (Bottom) Distance-classified paralog *K*_{a}/*K*_{s} distribution (median 0.260 across 47 estimable pairs; 30 undetermined).",
    )

    _add_h2(doc, "3.3 Five-Database Diploid-to-Allotetraploid Plant Genome Stress Test")
    _add_body(
        doc,
        "Across five heterogeneous public plant genome repositories spanning diploid *A. thaliana* (`2n`) and four ~0.9–1.1 Gb allotetraploid *Brassica* crop assemblies (`4n`, 237–1,544 contigs; Table 2, Fig. 4B), PhytoFlow achieved a **100% pass rate (5/5)** with zero manual GFF3 preprocessing. Compressed FASTA/GFF3 parsing, longest-isoform CDS translation, and `hmmsearch` (`PF03106.23`) completed in **17.1–21.7 s** per ~1 Gb *Brassica* genome (mean **19.7 s**). Raw WRKY screen counts ranged from **175 to 297** across the four *Brassica* assemblies versus **72** in *A. thaliana*. Comparing the two independent *B. juncea* releases yielded **2.33 WRKY hits per 1,000 extracted proteins** in Ensembl Plants ASM1870372v1 (175 / 75,016) versus **2.95 WRKY hits per 1,000 extracted proteins** in BRAD Braju_tum_V2.0 (297 / 100,829), illustrating sensitivity to upstream gene-model annotation differences.",
    )

    _add_table(
        doc,
        "**Table 2.** Five-database real plant genome stress test (longest-isoform proteome extraction + `PF03106` `hmmsearch`, 4 threads on `gls`).",
        ["#", "Repository", "Species & Assembly (Ploidy)", "Size (Mb)", "Contigs", "Proteins", "WRKY Hits", "WRKY / 1k", "Runtime", "Status"],
        [
            ["1", "NCBI RefSeq", "*A. thaliana* TAIR10.1 (2n)", "119.7", "7", "27,537", "**72**", "2.61", "**9.6 s**", "PASS"],
            ["2", "Ensembl Plants", "*B. juncea* ASM1870372v1 (4n, AABB)", "933.5", "1,544", "75,016", "**175**", "2.33", "**21.7 s**", "PASS"],
            ["3", "NGDC / GWH", "*B. carinata* 10167 (4n, BBCC)", "1,067.9", "262", "102,123", "**288**", "2.82", "**20.2 s**", "PASS"],
            ["4", "BRAD", "*B. juncea* Braju_tum_V2.0 (4n, AABB)", "904.9", "747", "100,829", "**297**", "2.95", "**17.1 s**", "PASS"],
            ["5", "BnaOmics", "*B. napus* Darmor-bzh v10 (4n, AACC)", "923.8", "237", "108,190", "**291**", "2.69", "**19.7 s**", "PASS"],
        ],
        font_size=8.3,
    )

    _add_h2(doc, "3.4 Independent Third-Party Gold-Standard Accuracy Validation")
    _add_body(
        doc,
        "To verify numerical fidelity beyond internal cross-engine consistency, we audited all four major computational modules directly against independent third-party gold-standard tools on the real *A. thaliana* `PRJNA1222333`, *AtWRKY*, and *AtNAC* outputs (Supplementary Fig. S1; Supplementary Table S6): (1) **Physicochemical properties vs. BioPython `ProtParam`** [Cock et al., 2009] across all 186 real proteins (72 WRKY + 114 NAC) achieved Pearson *r* = 1.000000 for MW (MAE 0.0026 kDa), *r* = 0.999999 for GRAVY (MAE 0.0003), and *r* = 0.999796 for pI (MAE 0.0184); (2) **Evolutionary *K*_{a}/*K*_{s} vs. official `KaKs_Calculator 2.0`** [Wang et al., 2010] across all 127 paralogous pairs confirmed **100.0% (54/54)** of PhytoFlow's saturated exclusions as `NA` (32) or *K*_{s} > 2.0 (22) under `-m NG`, achieved *K*_{a} *r* = 0.999996 (MAE 0.0035), *K*_{s} *r* = 0.99022, and *K*_{a}/*K*_{s} *r* = 0.99724 (ρ = 0.9909, MAE 0.0306; 73/73 purifying-selection agreement) across the 73 estimable pairs, and maintained strong cross-model agreement vs. Yang–Nielsen (`-m YN`, *n* = 72, *r* = 0.9145, 72/72 < 1); (3) **Three-way Bioconductor RNA-seq & exact `fisher.test` GO audit** across 14,578 expressed `PRJNA1222333` genes yielded log_{2}FC Pearson *r* = 0.9984 (ρ = 0.9998; 6,053/6,153 = 98.37% DEG overlap) against `edgeR` GLM-QLF, *r* = 0.9890 (ρ = 0.9958; 97.50% overlap) against `limma-voom` [Ritchie et al., 2015], **5,983 (97.24%) three-way consensus DEGs**, and machine-precision identity against exact one-sided `stats::fisher.test` across all 576 significant GO terms (max |Δlog_{10}*p*| = 4.26×10^{-14}); and (4) **Offline motif & promoter cis-scanner audits** achieved 100.0% Pfam envelope precision and 100.0% member recall (72/72) in *AtWRKY*, 99.7% precision and 73.7% recall (84/114) in *AtNAC* against independent `HMMER3` domain envelopes, plus **3,720/3,720 (100.00%) exact cell concordance** (3,630/3,630 hits) for the offline 2000 bp promoter scanner against BioPython `Bio.Seq.reverse_complement()`.",
    )

    _add_h2(doc, "3.5 Operational Usability, Offline BioChart Gallery, Packaging, and QA")
    _add_body(
        doc,
        "After initial input selection and configuration, users launch each complete multi-stage RNA-seq or linked gene family pipeline with a single action (measured end-to-end wall-clock runtimes summarized in Fig. 4D). In addition, `v0.4.0` embeds a 100%-offline **24-tool BioChart Gallery** (`phytoflow/charts/`) organized across Basic Plots (10), Advanced Statistical & Set Plots (7: PCA, PCoA, correlation and dual-dendrogram clustered heatmaps, Venn/petal, UpSet, Sankey), and Plant & Omics Specialty Plots (7: volcano, MA, GO/KEGG bubble/bar, chromosome map, exon–intron/motif track, GWAS Manhattan and Q–Q). Researchers can upload `.xlsx`/`.csv`/`.tsv`, paste directly from Excel, or import completed PhytoFlow job tables in one click to export Illustrator-editable SVG, TrueType PDF, 300/600 DPI PNG, and standalone reproducible script bundles without uploading unpublished data to external web portals. The packaged standalone bundles (Windows x64, macOS ARM64, macOS Intel x86_64, and Linux x64 via automated CI) require no Python, R, or Node installation, enforce per-launch session and read-only HMAC artifact-token authentication with CSP sandbox isolation, and pass **50/50 automated `pytest` tests**.",
    )

    _add_figure(
        doc,
        [(FIGS_DIR / "Fig_Benchmark_Summary.png", 6.4)],
        "**Figure 4.** Quantitative multi-omics validation and cross-database benchmark summary. **(A)** Cross-engine log_{2}FC concordance across 38,295 shared genes on `PRJNA1222333` (`Salmon` vs. `HISAT2+featureCounts`, *r* = 0.9263, 93.42% DEG overlap). **(B)** Five-database diploid-to-allotetraploid plant genome stress test (WRKY hits and end-to-end runtime on 4 threads). **(C)** Native transcriptome-linked senescence DEG discovery across *AtWRKY* and *AtNAC*. **(D)** Directly measured end-to-end wall-clock runtimes (log scale) across all verified public workflows.",
    )

    # 4. Discussion
    _add_h1(doc, "4. Discussion")
    _add_body(
        doc,
        "PhytoFlow bridges the gap between desktop accessibility and reproducible, server-backed plant multi-omics automation without requiring root or Docker administration. Three intentional design boundaries guide future Plugin SDK v1 extensions: (1) genomic-distance duplication classification does not replace collinear synteny verification, motivating a planned optional `MCScanX`/`WGDI` synteny plugin; (2) our embedded 20-motif offline cis-element scanner ensures fast, web-free reproducibility and can be expanded with JASPAR Plantae PWM sets; and (3) while GitHub Actions CI automates packaging across Windows, macOS, and Linux, physical-machine execution in this study was directly verified on Windows 10 and Linux (`gls`), with first-launch unsigned binary notes documented in Supplementary Information. Future community plugins (WGCNA, metabolome–transcriptome integration, BSA-seq, pan-genome PAV visualization) will inherit the same pre-flight validator, remote SSH engine, Plot Studio, and provenance architecture.",
    )

    # 5. Data & Software Availability + Contributions
    _add_h1(doc, "5. Data and Software Availability")
    _add_body(
        doc,
        f"Public *A. thaliana* senescence RNA-seq (`PRJNA1222333`; `SRR32309727`–`SRR32309732`), TAIR10.1 (`GCF_000001735.4`), TAIR GO GAF, Pfam profiles (`PF03106.23`, `PF02365`), and polyploid *Brassica* assemblies (Ensembl Plants, NGDC/GWH, BRAD, BnaOmics) are publicly accessible. PhytoFlow is distributed under the **MIT License** at `{repo_url}` together with all benchmark reproduction scripts and automated test suites.",
    )
    _add_body(
        doc,
        "**Author Contributions:** X.S. conceived and supervised the study, defined plant multi-omics requirements, and revised the manuscript. S.Y. designed and implemented PhytoFlow, executed multi-species benchmarks, and drafted the manuscript. Both authors approved the final manuscript. **Funding:** `[Insert grant numbers]`. **Competing Interests:** None declared.",
    )

    # 6. References
    _add_h1(doc, "6. References")
    refs = [
        "1. Chen C, Chen H, Zhang Y, et al. (2020) TBtools: an integrative toolkit developed for interactive analyses of big biological data. *Molecular Plant*, 13(8), 1194–1202.",
        "2. Chen C, Wu Y, Li J, et al. (2023) TBtools-II: a \"one for all, all for one\" bioinformatics platform for biological big-data mining. *Molecular Plant*, 16(11), 1733–1742.",
        "3. Chen S, Zhou Y, Chen Y, Gu J (2018) fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics*, 34(17), i884–i890.",
        "4. Eddy SR (2011) Accelerated Profile HMM Searches. *PLoS Computational Biology*, 7(10), e1002195.",
        "5. Ewels PA, Peltzer A, Fillinger S, et al. (2020) The nf-core framework for community-curated bioinformatics pipelines. *Nature Biotechnology*, 38(3), 276–278.",
        "6. Galaxy Community (2024) The Galaxy platform for accessible, reproducible, and collaborative data analyses: 2024 update. *Nucleic Acids Research*, 52(W1), W83–W94.",
        "7. Ge SX, Son EW, Yao R (2018) iDEP: an integrated web application for differential expression and pathway analysis of RNA-Seq data. *BMC Bioinformatics*, 19, 534.",
        "8. Katoh K, Standley DM (2013) MAFFT Multiple Sequence Alignment Software Version 7: improvements in performance and usability. *Molecular Biology and Evolution*, 30(4), 772–780.",
        "9. Kim D, Paggi JM, Park C, Bennett C, Salzberg SL (2019) Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. *Nature Biotechnology*, 37(8), 907–915.",
        "10. Lescot M, Déhais P, Thijs G, et al. (2002) PlantCARE, a database of plant cis-acting regulatory elements and a portal to tools for in silico analysis of promoter sequences. *Nucleic Acids Research*, 30(1), 325–327.",
        "11. Liao Y, Smyth GK, Shi W (2014) featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. *Bioinformatics*, 30(7), 923–930.",
        "12. Love MI, Huber W, Anders S (2014) Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15(12), 550.",
        "13. Mölder F, Jablonski KP, Letcher B, et al. (2021) Sustainable data analysis with Snakemake. *F1000Research*, 10, 33.",
        "14. Nei M, Gojobori T (1986) Simple methods for estimating the numbers of synonymous and nonsynonymous nucleotide substitutions. *Molecular Biology and Evolution*, 3(5), 418–426.",
        "15. Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C (2017) Salmon provides fast and bias-aware quantification of transcript expression. *Nature Methods*, 14(4), 417–419.",
        "16. Price MN, Dehal PS, Arkin AP (2010) FastTree 2 – approximately maximum-likelihood trees for large alignments. *PLoS ONE*, 5(3), e9490.",
        "17. Robinson MD, McCarthy DJ, Smyth GK (2010) edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics*, 26(1), 139–140.",
        "18. Cock PJA, Antao T, Chang JT, et al. (2009) Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*, 25(11), 1422–1423.",
        "19. Ritchie ME, Phipson B, Wu D, et al. (2015) limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research*, 43(7), e47.",
        "20. Wang D, Zhang Y, Zhang Z, Zhu J, Yu J (2010) KaKs_Calculator 2.0: a toolkit incorporating gamma-series methods and sliding window strategies. *Genomics, Proteomics & Bioinformatics*, 8(1), 77–80.",
    ]
    for r in refs:
        p = doc.add_paragraph()
        p.paragraph_format.left_indent = Inches(0.25)
        p.paragraph_format.first_line_indent = Inches(-0.25)
        p.paragraph_format.space_after = Pt(2.5)
        _add_rich_runs(p, r, base_size=9.2)

    main_docx = WORD_DIR / "PhytoFlow_Manuscript.docx"
    doc.save(str(main_docx))

    # Build Supplementary Information .docx
    sdoc = _init_academic_doc("Supplementary Information — PhytoFlow (Yu & Song)")
    st = sdoc.add_paragraph()
    sr = st.add_run("Supplementary Information — PhytoFlow")
    sr.bold = True
    sr.font.name = "Times New Roman"
    sr.font.size = Pt(15)
    sr.font.color.rgb = RGBColor(0x06, 0x4E, 0x3B)
    _add_body(
        sdoc,
        "**Manuscript:** *PhytoFlow: A Cross-Platform Desktop Workbench Unifying One-Click Plant Transcriptomics and Gene Family Analysis*",
        justify=False,
    )
    _add_body(
        sdoc,
        "**Authors:** Shuheng Yu^{1} and Xiaoming Song^{1,*} (^{1} College of Life Sciences, North China University of Science and Technology, Tangshan 063210, Hebei, China)",
        justify=False,
    )

    _add_table(
        sdoc,
        "**Supplementary Table S1.** Public *Arabidopsis thaliana* Col-0 leaf senescence RNA-seq dataset (`PRJNA1222333`, 23.05M PE read pairs, 2.22 GB).",
        ["Sample ID", "Group", "SRA Accession", "Layout", "Biological Context"],
        [
            ["WT_25d_1", "Control (WT_25d)", "SRR32309727", "PE", "Col-0 mature green leaves (25 d)"],
            ["WT_25d_2", "Control (WT_25d)", "SRR32309728", "PE", "Col-0 mature green leaves (25 d)"],
            ["WT_25d_3", "Control (WT_25d)", "SRR32309729", "PE", "Col-0 mature green leaves (25 d)"],
            ["WT_45d_1", "Treatment (WT_45d)", "SRR32309730", "PE", "Col-0 naturally senescing leaves (45 d)"],
            ["WT_45d_2", "Treatment (WT_45d)", "SRR32309731", "PE", "Col-0 naturally senescing leaves (45 d)"],
            ["WT_45d_3", "Treatment (WT_45d)", "SRR32309732", "PE", "Col-0 naturally senescing leaves (45 d)"],
        ],
    )

    _add_table(
        sdoc,
        "**Supplementary Table S2.** Cross-engine concordance (`Salmon + DESeq2` vs. `HISAT2 + featureCounts + DESeq2`) on `PRJNA1222333`.",
        ["Metric / Marker Gene", "Salmon + DESeq2", "HISAT2 + fC + DESeq2", "Notes"],
        [
            ["Wall-clock runtime (4 threads)", "1,045.1 s (17.4 min)", "810.1 s (13.5 min)", "Includes indexing + R + plots"],
            ["Quantified genes / DEGs", "38,295 / 6,730", "38,295 / 6,661", "6,223 shared (93.42%; Jaccard 0.8682)"],
            ["Enriched GO terms (FDR < 0.05)", "577", "576", "Same top 10 (ranks 6 & 7 swapped)"],
            ["Mean log_{2}(TPM+1) / log_{2}FC *r*", "—", "—", "*r* = 0.9498 (ρ = 0.9479) / *r* = 0.9263"],
            ["SAG12 (AT5G45890)", "+14.384 (4.31×10^{-28})", "+14.414 (1.71×10^{-22})", "Senescence marker (UP, pass)"],
            ["WRKY75 (AT5G13080)", "+7.867 (5.11×10^{-14})", "+7.907 (9.79×10^{-15})", "Senescence WRKY TF (UP, pass)"],
            ["ORE1 / ANAC092 (AT5G39610)", "+5.666 (7.35×10^{-23})", "+5.676 (6.96×10^{-24})", "Senescence NAC TF (UP, pass)"],
            ["NAP / ANAC029 (AT1G69490)", "+2.875 (1.15×10^{-11})", "+2.912 (2.96×10^{-13})", "Senescence NAC TF (UP, pass)"],
            ["RBCS1A (AT1G67090)", "-4.945 (5.56×10^{-24})", "-4.958 (9.82×10^{-27})", "Photosynthesis marker (DOWN, pass)"],
            ["CAB1 / LHCB1.3 (AT1G29930)", "-5.280 (3.25×10^{-7})", "-5.485 (6.73×10^{-8})", "Photosynthesis marker (DOWN, pass)"],
            ["WRKY53 (AT4G23810)", "+0.662 (0.407, NS)", "-0.205 (0.853, NS)", "Early-senescence TF (NS at 45 d)"],
            ["WRKY6 (AT1G62300)", "+1.139 (0.138, NS)", "+1.161 (0.110, NS)", "Early-senescence TF (NS at 45 d)"],
        ],
        font_size=8.2,
    )

    _add_table(
        sdoc,
        "**Supplementary Table S3.** Embedded offline 20-element plant cis-regulatory motif library (`PLANT_CIS_LIBRARY`).",
        ["Element", "Category", "Biological Role", "Consensus Regex (Both Strands)"],
        [
            ["ABRE", "Hormone", "Abscisic acid (ABA) responsiveness", "`ACGTG[GT]`"],
            ["CGTCA-motif", "Hormone", "MeJA responsiveness", "`CGTCA`"],
            ["TGACG-motif", "Hormone", "MeJA responsiveness", "`TGACG`"],
            ["TCA-element", "Hormone", "Salicylic acid responsiveness", "`CCATCTTTTT|TCAGAAGAGG`"],
            ["TGA-element", "Hormone", "Auxin responsiveness", "`AACGAC`"],
            ["AuxRR-core", "Hormone", "Auxin responsiveness", "`GGTCCAT`"],
            ["P-box", "Hormone", "Gibberellin responsiveness", "`CCTTTTG`"],
            ["GARE-motif", "Hormone", "Gibberellin responsiveness", "`TCTGTTG`"],
            ["ERE", "Hormone", "Ethylene responsiveness", "`ATTTTAAA`"],
            ["MBS", "Stress", "Drought inducibility (MYB binding)", "`CAACTG`"],
            ["DRE/CRT", "Stress", "Drought & cold responsiveness", "`[AG]CCGAC`"],
            ["LTR", "Stress", "Low-temperature responsiveness", "`CCGAAA`"],
            ["ARE", "Stress", "Anaerobic induction", "`AAACCA`"],
            ["W-box", "Defense", "WRKY binding / defense & senescence", "`TTGAC[CT]`"],
            ["TC-rich", "Defense", "Defense and stress responsiveness", "`ATTTTCTCCA|GTTTTCTTAC`"],
            ["WUN-motif", "Defense", "Wound responsiveness", "`AAATTTCCT`"],
            ["G-box", "Light", "Light & ABA responsiveness", "`CACGTG`"],
            ["Box-4", "Light", "Light responsiveness", "`ATTAAT`"],
            ["TCT-motif", "Light", "Light responsiveness", "`TCTTAC`"],
            ["CAT-box", "Development", "Meristem expression", "`GCCACT`"],
        ],
        font_size=8.2,
    )

    _add_table(
        sdoc,
        "**Supplementary Table S4.** Verified software environments and bioinformatics tool versions.",
        ["Runtime Layer", "Verified Tool Versions"],
        [
            ["Desktop Bundle (Windows 10)", "Python 3.13.3, FastAPI, Uvicorn, pywebview (EdgeWebView2), NumPy, Pandas, SciPy, Matplotlib, PyInstaller 6.22.3 (`PhytoFlow.exe` 180.8 MB)"],
            ["Remote RNA-seq Env (`phytoflow_rna`)", "`fastp 1.4.0`, `salmon 2.12.0`, `hisat2 2.2.3`, `samtools 1.25`, `featureCounts 2.1.1`, `seqkit 2.14.0`, Python 3.11.18"],
            ["Remote R Env (`phytoflow_r`)", "`R 4.5.3`, `DESeq2`, `edgeR`, `limma`, `ggplot2`, `pheatmap`"],
            ["Remote Gene Family Env (`glsbase`, RO)", "`HMMER3 (hmmsearch)`, `BLAST+ (makeblastdb/blastp)`, `MAFFT v7`, `FastTree 2`, `IQ-TREE 3`"],
        ],
        font_size=8.4,
    )

    _add_table(
        sdoc,
        "**Supplementary Table S5.** Multi-round independent code, security, and manuscript peer-review audit log (`Codex gpt-6.2-sol`).",
        ["Round", "Scope", "Key Audit Findings", "Resolution"],
        [
            ["Round 1", "`remote_ssh.py`", "Unchecked `rmtree` child, non-atomic upload delete, masked cancel exit", "Strict child check, atomic staging+`mv`, honest kill exit, SSH retry"],
            ["Round 2", "`preflight.py`, `gene_family.py`, remote GF", "Partial contig ignore, missing `gene:`, multi-lane splitting, JC clamping (`Ks=3.2381`), unverified WGD label", "`CHROM_PARTIAL_MISMATCH`, `gene:`, lane warning, `None`/`NaN` saturation guard, distance-based classes"],
            ["Round 3", "`api/app.py`, `main.py`", "Unauthenticated loopback API, symlink escape in `deg-preview`, port race", "`TrustedHostMiddleware`, 256-bit `X-PhytoFlow-Token`, `_resolve_safe_job_file`, bound `sockets=[sock]`"],
            ["Round 4", "Manuscript & Fig. 4D", "Verify `cleaned.gtf` gene-ID parity, avoid overstating point *K*_{a}/*K*_{s}/WGD/scaling, remove unmeasured step counts", "Documented `cleaned.gtf -g gene_id`, 6/8 markers, WRKY/1k density, measured runtime Fig. 4D"],
            ["Round 5", "`v0.3.0` UI & Security", "External-browser report 401 token mismatch, iframe CSP isolation, `NaN` JSON serialization, macOS x86_64 CI", "Read-only HMAC `file_token` + CSP `sandbox`, object null-guard, i18n/theme/table explorer, `macos-15-intel` CI (23/23 tests)"],
            ["Round 6", "`v0.4.0` 24-Tool BioChart Gallery", "Matplotlib concurrent render lock, XLSX zip-bomb guard, stale render/sheet leaks, TSV clipboard trim, i18n reset", "Thread-safe `_render_lock`, 60 MB XLSX cap, monotonic `renderSeq`, fresh-upload sheet reset, TSV delimiter preservation (50/50 tests)"],
        ],
        font_size=8.2,
    )

    _add_table(
        sdoc,
        "**Supplementary Table S6.** Independent third-party gold-standard accuracy validation across all four computational modules.",
        ["ID", "PhytoFlow Module", "Gold-Standard Reference", "Real Plant Test Set", "Quantitative Concordance"],
        [
            ["B1", "ExPASy ProtParam Table 1", "BioPython `ProtParam`", "186 real *A. thaliana* proteins (72 WRKY + 114 NAC)", "MW *r* = 1.000000 (MAE 0.0026 kDa); GRAVY *r* = 0.999999 (MAE 0.0003); pI *r* = 0.999796 (MAE 0.0184)"],
            ["B2", "Nei–Gojobori *K*_{a}/*K*_{s}", "Official `KaKs_Calculator 2.0` (`-m NG` & `-m YN`)", "127 paralogous pairs (73 estimable, 54 saturated)", "vs. NG: *K*_{a} *r* = 0.999996, *K*_{s} *r* = 0.99022, *K*_{a}/*K*_{s} *r* = 0.99724 (ρ = 0.9909, MAE 0.0306); **54/54 (100%)** saturated pairs confirmed NA/*K*_{s}>2; vs. YN (*n*=72): *r* = 0.9145 (100% <1)"],
            ["B3", "RNA-seq `DESeq2` & GO", "Bioconductor `edgeR` QLF, `limma-voom`, & exact `fisher.test`", "`PRJNA1222333` (14,578 expressed genes; 576 sig. GO terms)", "vs. edgeR log_{2}FC *r* = 0.9984 (98.37% DEG overlap); vs. limma *r* = 0.9890 (97.50%); **5,983 (97.24%)** 3-way DEGs; GO vs. `fisher.test` max |Δlog_{10}*p*| = 4.26×10^{-14}"],
            ["B4", "Offline Motifs & 2000 bp Cis", "`HMMER3` Pfam envelopes & BioPython `Bio.Seq`", "186 proteins & 3,720 promoter cis cells (3,630 hits)", "WRKY motifs: 100.0% precision / 100.0% recall; NAC motifs: 99.7% precision / 73.7% recall; Cis-scanner: **3,720/3,720 (100.00%)** exact match"],
        ],
        font_size=8.1,
    )

    _add_figure(
        sdoc,
        [(FIGS_DIR / "FigS1_External_GoldStandard_Validation.png", 6.4)],
        "**Supplementary Figure S1.** Independent third-party gold-standard accuracy validation across **(A)** BioPython `ProtParam` (186 real *Arabidopsis* proteins), **(B)** official `KaKs_Calculator 2.0` (`-m NG` and `-m YN`, 127 paralogous pairs), **(C)** three-way Bioconductor RNA-seq concordance (`DESeq2` vs. `edgeR` GLM-QLF & `limma-voom`) plus machine-precision `fisher.test` GO audit (576 terms), and **(D)** offline PWM motif Pfam precision/recall & 100.0% BioPython promoter cis-scanner concordance (3,720 cells).",
    )

    _add_h1(sdoc, "Supplementary Protocol: First-Launch Notes & Reproduction")
    _add_body(
        sdoc,
        "**Unsigned Binary Guidance:** Windows SmartScreen → *More info* → *Run anyway*; macOS Gatekeeper → Control-click `PhytoFlow.app` → *Open* (or `xattr -dr com.apple.quarantine PhytoFlow.app`); Linux → `chmod +x PhytoFlow` (or `./PhytoFlow --web`).",
    )
    _add_body(
        sdoc,
        f"**Repository & Reproduction:** Clone `{repo_url}` and run `pytest -v`, `python scripts/run_case_study_benchmark.py`, `python scripts/run_wrky_case_study.py`, `python scripts/run_m3_multispecies_stress.py`, `python scripts/run_external_accuracy_benchmarks.py`, and `python scripts/build_m4_benchmark_figure.py`.",
    )

    supp_docx = WORD_DIR / "PhytoFlow_Supplementary_Information.docx"
    sdoc.save(str(supp_docx))
    return main_docx, supp_docx


# =============================================================================
# 2. LaTeX (.tex + .bib + Overleaf-Ready ZIP) Exporter
# =============================================================================


def build_latex_package(repo_url: str) -> Tuple[Path, Path, Path, Path]:
    LATEX_DIR.mkdir(parents=True, exist_ok=True)
    latex_figs = LATEX_DIR / "figures"
    latex_figs.mkdir(parents=True, exist_ok=True)

    # Copy PNG figures into manuscript/latex/figures/ for 1-click Overleaf compilation
    needed_pngs = [
        "Fig2A_PRJNA1222333_Volcano.png",
        "Fig2B_PRJNA1222333_GO_Enrichment.png",
        "Fig3A_AtWRKY_4in1_Structure.png",
        "Fig3B_AtWRKY_Linked_Expression.png",
        "Fig3C_AtWRKY_KaKs.png",
        "Fig4A_AtNAC_4in1_Structure.png",
        "Fig4B_AtNAC_Linked_Expression.png",
        "Fig4C_AtNAC_KaKs.png",
        "Fig_Benchmark_Summary.png",
        "FigS1_External_GoldStandard_Validation.png",
    ]
    for name in needed_pngs:
        src = FIGS_DIR / name
        if src.exists():
            shutil.copy2(src, latex_figs / name)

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
  author={Chen, Chengjie and Wu, Ya and Li, Jiawei and Wang, Xiao and Zeng, Zhaohui and Xu, Jing and Liu, Yuanlong and Feng, Juntong and Chen, Hao and He, Yehua and Xia, Rui},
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
  title={The nf-core framework for community-curated bioinformatics pipelines},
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

@article{robinson2010edger,
  title={{edgeR}: a {Bioconductor} package for differential expression analysis of digital gene expression data},
  author={Robinson, Mark D and McCarthy, Davis J and Smyth, Gordon K},
  journal={Bioinformatics},
  volume={26},
  number={1},
  pages={139--140},
  year={2010}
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

@article{ritchie2015limma,
  title={{limma} powers differential expression analyses for {RNA}-sequencing and microarray studies},
  author={Ritchie, Matthew E and Phipson, Belinda and Wu, Di and Hu, Yifang and Law, Charity W and Shi, Wei and Smyth, Gordon K},
  journal={Nucleic Acids Research},
  volume={43},
  number={7},
  pages={e47},
  year={2015}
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

    repo_url_tex = repo_url.replace("_", r"\_")
    tex_content = rf"""% PhytoFlow Manuscript — Standard Journal LaTeX Template (Bioinformatics / Plant Methods / Plant Communications)
% Compile with: pdflatex PhytoFlow_Manuscript && bibtex PhytoFlow_Manuscript && pdflatex PhytoFlow_Manuscript && pdflatex PhytoFlow_Manuscript
% Tip: Add `twocolumn` option to \documentclass for compact Bioinformatics proof layout.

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

\title{{\textbf{{\color{{accent}}PhytoFlow: A Cross-Platform Desktop Workbench Unifying One-Click Plant Transcriptomics and Gene Family Analysis}}}}

\author[1]{{Shuheng Yu}}
\author[1,*]{{Xiaoming Song}}
\affil[1]{{College of Life Sciences, North China University of Science and Technology, Tangshan 063210, Hebei, China}}
\affil[*]{{Corresponding author: Xiaoming Song (\texttt{{corresponding\_email@ncst.edu.cn}}); First author: Shuheng Yu (\texttt{{first\_author\_email@ncst.edu.cn}})}}

\date{{}}

\begin{{document}}
\maketitle
%\linenumbers  % Uncomment for journal peer-review line numbering

\begin{{abstract}}
\noindent\textbf{{Motivation:}} Wet-lab plant biologists routinely perform paired RNA-seq differential expression and gene family analyses to identify candidate transcription factors and functional loci. Yet existing software forces a trade-off between command-line workflow engines (e.g., \texttt{{nf-core/rnaseq}}, Snakemake) that require Linux, Docker, or root administration, and modular graphical toolkits (e.g., TBtools-II, Galaxy, and external web portals such as MEME Suite and PlantCARE) that require users to manually chain disparate utilities, reformat intermediate tables, and rely on third-party web servers. Furthermore, plant genomics introduces distinct technical failure modes---heterogeneous GFF3/GTF dialects across public repositories, pervasive alternative splicing, and gigabase-scale polyploid crop genomes that exceed laptop memory while campus Linux servers disallow root or Docker containers.

\medskip
\noindent\textbf{{Results:}} We present \textbf{{PhytoFlow}}, an open-source, cross-platform (Windows, macOS, Linux) double-click desktop workbench engineered around a hybrid local--remote architecture requiring neither root privileges nor Docker. PhytoFlow integrates: (i) a \textbf{{Plant Pre-flight Validator \& GFF3 Auto-Cleaner}} that resolves chromosome drift, normalizes heterogeneous repository gene identifiers (\texttt{{gene-}}, \texttt{{gene:}}, \texttt{{locus\_tag}}), flags multi-lane Illumina pseudoreplication, and extracts longest coding isoforms prior to compute; (ii) an integrated \textbf{{Plant RNA-seq Pipeline}} (\texttt{{fastp}} $\rightarrow$ \texttt{{Salmon}} or \texttt{{HISAT2 + featureCounts}} $\rightarrow$ \texttt{{DESeq2/edgeR}} $\rightarrow$ custom non-model plant GO/KEGG enrichment) paired with an interactive vector Plot Studio; and (iii) an integrated \textbf{{Plant Gene Family Module}} (\texttt{{HMMER3/BLASTP}}, ExPASy ProtParam physicochemical Table~1, \texttt{{MAFFT}} + \texttt{{FastTree}}/\texttt{{IQ-TREE}}, zero-dependency conserved motif discovery, distance-based duplication classification with saturation-aware Nei--Gojobori $K_a/K_s$, and a built-in offline 2000~bp plant cis-regulatory element scanner) with \textbf{{native linkage to completed RNA-seq runs}}. On a six-library public \textit{{Arabidopsis thaliana}} leaf senescence contrast (\texttt{{PRJNA1222333}}, 23.05M read pairs), \texttt{{Salmon}} and \texttt{{HISAT2+featureCounts}} showed high cross-engine agreement across 38,295 shared genes (mean $\log_2(\text{{TPM}}+1)$ Pearson $r = 0.9498$, $\log_2\text{{FC}}$ $r = 0.9263$, 93.42\% DEG overlap, and the same ten leading GO terms with ranks 6 and 7 exchanged) in 13.5--17.4~min on 4 threads. Native transcriptome linkage completed \textit{{AtWRKY}} (72 members; 29 Up / 2 Down senescence DEGs, including \texttt{{WRKY75}} at $+7.91\;\log_2\text{{FC}}$) in 80.0~s and \textit{{AtNAC}} (114 members; offline recovery of all five canonical NAC subdomains A--E; 37 Up / 5 Down DEGs, including \texttt{{ORE1/ANAC092}} at $+5.68$ and \texttt{{NAP/ANAC029}} at $+2.91$) in 55.1~s. Across five public plant genome databases spanning diploid \textit{{A. thaliana}} and $\sim$1~Gb allotetraploid \textit{{Brassica}} crops (NCBI RefSeq, Ensembl Plants, NGDC/GWH, BRAD, BnaOmics), PhytoFlow achieved a 100\% pass rate (5/5) in under 22~s per genome. Independent third-party gold-standard benchmarks confirmed numerical fidelity against BioPython \texttt{{ProtParam}} (186 proteins: MW $r = 1.0000$, GRAVY $r = 1.0000$, pI $r = 0.9998$), official \texttt{{KaKs\_Calculator 2.0}} (\texttt{{-m NG}} $K_a/K_s$ $r = 0.9972$; 54/54 saturated exclusions confirmed), Bioconductor \texttt{{edgeR}}/\texttt{{limma-voom}} ($\log_2\text{{FC}}$ $r = 0.9984$/$0.9890$; 97.2\% three-way DEG consensus; exact \texttt{{fisher.test}} GO identity within $4.26\times10^{{-14}}$ across 576 terms), and BioPython promoter scanning (3,720/3,720 = 100.0\%).

\medskip
\noindent\textbf{{Availability and Implementation:}} PhytoFlow is implemented in Python, vanilla ES JavaScript, and R, and is openly distributed under the MIT License at \url{{{repo_url}}} with standalone desktop packaging (\texttt{{PyInstaller}}) and cross-platform CI workflows for Windows, macOS, and Linux.

\medskip
\noindent\textbf{{Keywords:}} Plant transcriptomics; RNA-seq automation; Gene family analysis; Brassicaceae; Polyploid plant genomes; Desktop bioinformatics workbench; Reproducible workflows
\end{{abstract}}

\section{{Introduction}}
Transcriptome profiling (RNA-seq) and genome-wide gene family characterization represent the two most widely adopted computational analyses in contemporary plant molecular biology, stress physiology, and crop improvement. A typical functional genomics study first quantifies genome-wide transcriptional responses to a developmental or stress cue and subsequently dissects candidate transcription factor (TF) families---such as WRKY, NAC, MYB, or bHLH---to integrate phylogeny, conserved domains and motifs, exon--intron architecture, chromosomal duplication history, promoter cis-regulatory elements, and expression dynamics into publication-ready figures.

Despite mature underlying algorithms (\texttt{{fastp}}, \texttt{{Salmon}}, \texttt{{HISAT2}}, \texttt{{featureCounts}}, \texttt{{DESeq2}}, \texttt{{HMMER3}}, \texttt{{MAFFT}}, \texttt{{FastTree}}), bridging raw sequencing reads and plant genome assemblies to integrated interpretation remains a persistent bottleneck for wet-lab biologists (Table~\ref{{tab:comparison}}). Command-line workflow managers such as \texttt{{nf-core/rnaseq}} \citep{{ewels2020nfcore}} and Snakemake \citep{{molder2021snakemake}} require Linux administration and Docker/Singularity containers frequently prohibited on shared university servers, and lack integrated desktop visualization or downstream gene family analysis. Modular desktop toolkits such as TBtools and TBtools-II \citep{{chen2020tbtools,chen2023tbtools2}} greatly lowered barriers for discrete tasks, yet completing an end-to-end RNA-seq and gene family study still entails chaining numerous separate modules, reformatting intermediate tables, and relying on external web servers such as PlantCARE \citep{{lescot2002plantcare}}. Web portals including Galaxy \citep{{galaxy2024}} and iDEP \citep{{ge2018idep}} face multi-gigabyte FASTQ upload limits and restricted custom non-model crop support.

Moreover, plant genomes introduce routine edge cases: incompatible GFF3/GTF conventions across NCBI RefSeq (\texttt{{gene-}}, \texttt{{locus\_tag}}), Ensembl Plants (\texttt{{gene:}}), NGDC/GWH, BRAD, and BnaOmics; pervasive alternative splicing; and gigabase-scale allopolyploid crop assemblies (\textit{{Brassica napus}}, \textit{{B. juncea}}, \textit{{B. carinata}}) exceeding laptop RAM while shared institutional Linux servers prohibit root privileges. To resolve these obstacles, we developed \textbf{{PhytoFlow}}, a double-click cross-platform desktop workbench tailored specifically for plant multi-omics.

\begin{{table*}}[t]
\centering
\caption{{Feature comparison of PhytoFlow against widely used transcriptomics and plant bioinformatics platforms.}}
\label{{tab:comparison}}
\footnotesize
\setlength{{\tabcolsep}}{{4pt}}
\begin{{tabularx}}{{\textwidth}}{{X c c c c c c}}
\toprule
\textbf{{Capability}} & \textbf{{PhytoFlow}} & \textbf{{TBtools-II}} & \textbf{{nf-core}} & \textbf{{Galaxy}} & \textbf{{iDEP}} & \textbf{{CLI+R}} \\
\midrule
Double-click desktop GUI (Win/macOS/Linux) & \textbf{{Yes}} & Yes & No & No & No & No \\
One-click FASTQ $\rightarrow$ Report + Figures & \textbf{{Yes}} & Modular & CLI & Manual & Matrix & Manual \\
Zero-root / Zero-Docker Linux SSH offload & \textbf{{Yes}} & No & Container & Admin & Cloud & Manual \\
Shared-server CPU-load thread guardrail & \textbf{{Yes}} & No & Executor & Queue & N/A & Manual \\
Plant GFF3 auto-cleaner (RefSeq/Ensembl/4n) & \textbf{{Yes}} & Separate & Manual & Separate & Model & Custom \\
Dual RNA-seq engines (Salmon \& HISAT2+fC) & \textbf{{Yes}} & Limited & Yes & Separate & No & Manual \\
Non-model custom GO/KEGG background & \textbf{{Yes}} & Yes & Downstream & Separate & Limited & Manual \\
Integrated 7-step Gene Family pipeline & \textbf{{Yes}} & Modular & No & No & No & Manual \\
Offline 2000~bp plant cis-element scanner & \textbf{{Yes}} & Web & No & No & No & Web \\
Native RNA-seq $\leftrightarrow$ Gene Family linkage & \textbf{{Yes}} & Manual & No & No & No & Custom \\
Interactive post-run SVG/PNG Plot Studio & \textbf{{Yes}} & Separate & No & Limited & Yes & Manual \\
Machine-readable \texttt{{reproducibility\_bundle.json}} & \textbf{{Yes}} & No & Trace & History & Partial & Manual \\
Open-source license & \textbf{{MIT}} & Freeware & MIT & AFL-3.0 & GPL-3.0 & Custom \\
\bottomrule
\end{{tabularx}}
\end{{table*}}

\section{{Implementation and Architecture}}
\subsection{{Hybrid Local--Remote Desktop Architecture and Security Model}}
PhytoFlow separates presentation, orchestration, and bioinformatics compute into three modular layers: a zero-bundler ES JavaScript workbench (\texttt{{frontend/}}), a loopback-only FastAPI/Uvicorn REST service (\texttt{{phytoflow/api/app.py}}) wrapped in a native OS WebView via \texttt{{pywebview}} (EdgeWebView2 on Windows, WKWebView on macOS, WebKitGTK on Linux, with \texttt{{--web}} browser fallback), and a declarative Plugin SDK (\texttt{{plugins/*/plugin.manifest.json}}).

Hardened across three independent code audits (Supplementary Table~S5), the launcher binds and retains a dedicated \texttt{{127.0.0.1}} socket passed directly to \texttt{{uvicorn.Server.run(sockets=[sock])}}, enforces \texttt{{TrustedHostMiddleware}} plus a per-launch 256-bit \texttt{{X-PhytoFlow-Token}} header (and \texttt{{SameSite=Strict; HttpOnly}} cookie for embedded plot assets), and blocks symbolic-link escapes outside the job workspace. In Remote SSH Mode, PhytoFlow uses standard OpenSSH and user-space Conda (zero root, zero Docker), stages LF-normalized scripts in a single \texttt{{tar -xzf -}} stream, executes detached via \texttt{{setsid nohup}}, and enforces an automatic shared-server CPU-load guardrail (throttling threads to $\le 4$ when 1-min load exceeds 90\% of cores).

\subsection{{Plant Pre-Flight Validator, RNA-seq Module, and Linked Gene Family Module}}
Prior to compute, \texttt{{phytoflow/core/preflight.py}} verifies FASTQ integrity, detects multi-lane Illumina files (\texttt{{\_S\textbackslash d+\_L\textbackslash d\{{3\}}}}) with explicit pseudoreplication warnings, audits every annotated GFF3 contig against FASTA headers (\texttt{{CHROM\_PARTIAL\_MISMATCH}}), normalizes RefSeq \texttt{{gene-}}, Ensembl \texttt{{gene:}}, and \texttt{{locus\_tag}} IDs, and outputs synchronized \texttt{{tx2gene.tsv}}, \texttt{{transcripts.fa}}, and a standardized \texttt{{cleaned.gtf}} carrying identical normalized \texttt{{gene\_id}} and \texttt{{transcript\_id}} exon attributes.

The \texttt{{plant-rnaseq}} plugin executes \texttt{{fastp}} \citep{{chen2018fastp}} followed by either \texttt{{Salmon}} \citep{{patro2017salmon}} (aggregated via \texttt{{tx2gene.tsv}}) or \texttt{{HISAT2}} \citep{{kim2019hisat2}} $\rightarrow$ \texttt{{samtools}} $\rightarrow$ \texttt{{featureCounts -a cleaned.gtf -t exon -g gene\_id}} \citep{{liao2014featurecounts}} (with \texttt{{-p --countReadPairs}} for PE), guaranteeing 1-to-1 gene-universe identity across both backends. R statistical scripts run \texttt{{DESeq2}} \citep{{love2014deseq2}} (with \texttt{{edgeR}} \citep{{robinson2010edger}} fallback) and custom non-model hypergeometric GO/KEGG enrichment ($5 \le \text{{bg}} \le 1500$, BH FDR), returning compact tables to the desktop Plot Studio and bilingual HTML report.

The \texttt{{plant-gene-family}} plugin automates seven steps: (1) strand- and phase-aware longest-isoform proteome, CDS, exon/CDS structure, and 2000~bp upstream promoter extraction; (2) \texttt{{hmmsearch --domtblout}} \citep{{eddy2011hmmer}} (+ optional \texttt{{blastp}} intersection); (3) ExPASy ProtParam physicochemical Table~1; (4) \texttt{{MAFFT --auto}} \citep{{katoh2013mafft}} + \texttt{{FastTree -lg -gamma}} \citep{{price2010fasttree}} (or \texttt{{IQ-TREE}}) with zero-dependency iterative PWM conserved motif discovery; (5) conservative distance-based paralog classification (\textbf{{Tandem}} $\le 200$~kb, \textbf{{Proximal}} 200~kb--1~Mb, \textbf{{Dispersed / WGD-candidate}} synteny unverified) and exact Nei--Gojobori \citep{{nei1986kaks}} $K_a/K_s$ reporting \texttt{{NaN}} (\texttt{{Undetermined}}) whenever $S<5$, $N<10$, Jukes--Cantor saturation $p \ge 0.74$, or $K_s \le 10^{{-4}}$; (6) offline both-strand scanning of 20 curated plant cis-elements (Supplementary Table~S3); and (7) five publication SVG/PNG figures including a phylogeny-aligned linked RNA-seq expression heatmap.

\section{{Results}}
\subsection{{Cross-Engine Concordance on Public Plant RNA-seq (\texttt{{PRJNA1222333}})}}
We evaluated cross-engine agreement in a six-library \textit{{A. thaliana}} Col-0 natural leaf senescence contrast (\texttt{{PRJNA1222333}}: \texttt{{WT\_45d}} vs.\ \texttt{{WT\_25d}}, 23.05M PE read pairs, 2.22~GB; Supplementary Table~S1) against TAIR10.1 (\texttt{{GCF\_000001735.4}}) and official TAIR GO annotations (141,333 pairs) on a shared 128-core Linux server (\texttt{{gls}}, 4 threads). \texttt{{HISAT2+featureCounts+DESeq2}} completed in \textbf{{13.5~min (810.1~s)}} and \texttt{{Salmon+DESeq2}} in \textbf{{17.4~min (1,045.1~s)}}. Across all 38,295 shared genes, per-sample $\log_2(\text{{TPM}}+1)$ Pearson $r$ averaged \textbf{{0.9498}} (Spearman $\rho = 0.9479$), $\log_2\text{{FC}}$ correlated at \textbf{{$r = 0.9263$}}, and 6,223 DEGs were shared between \texttt{{Salmon}} (6,730) and \texttt{{HISAT2+fC}} (6,661) (\textbf{{93.42\%}} overlap; Jaccard \textbf{{0.8682}}; Fig.~\ref{{fig:benchmark}}A, Supplementary Table~S2). Both engines recovered the same ten leading GO terms (ranks 6 and 7 exchanged; $p_{{\text{{adj}}}} < 10^{{-79}}$; Fig.~\ref{{fig:rnaseq}}). Six of eight pre-selected markers met the DEG cutoff in the expected direction in both engines (\texttt{{SAG12}} $+14.41$, \texttt{{WRKY75}} $+7.91$, \texttt{{ORE1/ANAC092}} $+5.68$, \texttt{{NAP/ANAC029}} $+2.91$, \texttt{{RBCS1A}} $-4.96$, \texttt{{CAB1}} $-5.49$), whereas early-senescence regulators \texttt{{WRKY53}} and \texttt{{WRKY6}} were non-significant at day 45.

\begin{{figure}}[t]
\centering
\includegraphics[width=0.88\textwidth]{{figures/Fig2A_PRJNA1222333_Volcano.png}}\\[4pt]
\includegraphics[width=0.88\textwidth]{{figures/Fig2B_PRJNA1222333_GO_Enrichment.png}}
\caption{{One-click PhytoFlow RNA-seq results on \textit{{A. thaliana}} senescence (\texttt{{PRJNA1222333}}, \texttt{{HISAT2+featureCounts+DESeq2}}): interactive Volcano plot (top) and custom TAIR GAF GO enrichment bubble plot (bottom).}}
\label{{fig:rnaseq}}
\end{{figure}}

\subsection{{Native Transcriptomics--Gene Family Linkage on \textit{{AtWRKY}} and \textit{{AtNAC}}}}
Linking Pfam profiles directly to the completed \texttt{{PRJNA1222333}} job completed \textit{{AtWRKY}} (\texttt{{PF03106.23}}) in \textbf{{80.0~s}} and \textit{{AtNAC}} (\texttt{{PF02365}}) in \textbf{{55.1~s}} on 4 threads:
\begin{{itemize}}
\item \textbf{{\textit{{AtWRKY}} (72 members, 5 chromosomes):}} Offline motif discovery recovered \texttt{{M1: YRWRKYGQ}} and zinc-finger blocks (Fig.~\ref{{fig:wrky}}). Distance classification identified 3 Tandem, 1 Proximal, and 46 Dispersed/WGD-candidate pairs; median $K_a/K_s$ was \textbf{{0.257}} among 26 estimable pairs (24 undetermined). Linked RNA-seq detected \textbf{{29 Up / 2 Down}} WRKY senescence DEGs, led by \texttt{{WRKY75}} ($+7.91\;\log_2\text{{FC}}$).
\item \textbf{{\textit{{AtNAC}} (114 members, 5 chromosomes):}} Offline motif discovery recovered all five canonical N-terminal NAC subdomains A--E (\texttt{{LPPGFRFH}}, \texttt{{GEKEWYFF}}, \texttt{{NWIMHEYR}}, \texttt{{TGSGYWKA}}, \texttt{{GMKKTLVF}}). Distance classification identified 13 Tandem, 3 Proximal, and 61 Dispersed/WGD-candidate pairs; median $K_a/K_s$ was \textbf{{0.260}} among 47 estimable pairs (30 undetermined). Linked RNA-seq detected \textbf{{37 Up / 5 Down}} NAC DEGs, highlighting \texttt{{ORE1/ANAC092}}, \texttt{{ORS1/ANAC059}}, and \texttt{{NAP/ANAC029}} (Fig.~\ref{{fig:nac}}).
\end{{itemize}}

\begin{{figure}}[t]
\centering
\includegraphics[width=0.95\textwidth]{{figures/Fig3A_AtWRKY_4in1_Structure.png}}\\[4pt]
\includegraphics[width=0.88\textwidth]{{figures/Fig3C_AtWRKY_KaKs.png}}
\caption{{Integrated \textit{{AtWRKY}} (72 members) 4-in-1 phylogram/domain/offline-motif/gene-structure plot (top) and saturation-filtered Nei--Gojobori $K_a/K_s$ plot (bottom; median 0.257, $n=26$ estimable pairs).}}
\label{{fig:wrky}}
\end{{figure}}

\begin{{figure}}[t]
\centering
\includegraphics[width=0.68\textwidth]{{figures/Fig4B_AtNAC_Linked_Expression.png}}
\caption{{Native \texttt{{PRJNA1222333}} senescence expression heatmap and $\log_2\text{{FC}}$ DEG panel aligned to the \textit{{AtNAC}} phylogeny (37 Up / 5 Down DEGs).}}
\label{{fig:nac}}
\end{{figure}}

\subsection{{Five-Database Plant Genome Stress Test, External Gold-Standard Validation, and Packaging}}
Across five heterogeneous public databases spanning diploid \textit{{A. thaliana}} and four $\sim$0.9--1.1~Gb allotetraploid \textit{{Brassica}} assemblies (Table~\ref{{tab:stress}}, Fig.~\ref{{fig:benchmark}}B), PhytoFlow achieved a 100\% pass rate (5/5) in 17.1--21.7~s per $\sim$1~Gb genome (mean 19.7~s). WRKY screen counts ranged from 175 to 297 across four \textit{{Brassica}} assemblies versus 72 in \textit{{A. thaliana}}, with the two \textit{{B. juncea}} releases yielding 2.33 (Ensembl Plants) and 2.95 (BRAD) WRKY hits per 1,000 extracted proteins.

Independent third-party gold-standard benchmarks across the real \textit{{A. thaliana}} outputs verified numerical fidelity across all four core computational engines (Supplementary Fig.~S1; Supplementary Table~S6): (i) physicochemical properties across 186 real proteins (72 WRKY + 114 NAC) matched BioPython \texttt{{ProtParam}} \citep{{cock2009biopython}} at $r = 1.000000$ for MW (MAE $0.0026$~kDa), $r = 0.999999$ for GRAVY (MAE $0.0003$), and $r = 0.999796$ for pI (MAE $0.0184$); (ii) across all 127 paralogous pairs, 54/54 (100.0\%) of PhytoFlow's saturated exclusions were independently confirmed as \texttt{{NA}} (32) or $K_s > 2.0$ (22) by official \texttt{{KaKs\_Calculator 2.0}} (\texttt{{-m NG}}) \citep{{wang2010kaks}}, while the 73 estimable pairs achieved $K_a$ $r = 0.999996$, $K_s$ $r = 0.99022$, and $K_a/K_s$ $r = 0.99724$ ($\rho = 0.9909$, MAE $0.0306$; 73/73 purifying-selection agreement; cross-model \texttt{{-m YN}} $n=72$, $r = 0.9145$, 72/72 $< 1$); (iii) three-way Bioconductor RNA-seq concordance across 14,578 expressed \texttt{{PRJNA1222333}} genes achieved $\log_2\text{{FC}}$ $r = 0.9984$ ($\rho = 0.9998$; 98.37\% DEG overlap) against \texttt{{edgeR}} GLM-QLF \citep{{robinson2010edger}}, $r = 0.9890$ ($\rho = 0.9958$; 97.50\% overlap) against \texttt{{limma-voom}} \citep{{ritchie2015limma}}, 5,983 (97.24\%) three-way consensus DEGs, and machine-precision identity against exact one-sided \texttt{{stats::fisher.test}} across all 576 significant GO terms ($\max|\Delta\log_{{10}} p| = 4.26\times10^{{-14}}$); and (iv) offline PWM motifs achieved 100.0\% Pfam envelope precision / 100.0\% member recall in \textit{{AtWRKY}} and 99.7\% precision / 73.7\% recall in \textit{{AtNAC}} vs.\ \texttt{{HMMER3}} domain envelopes, while the offline 2000~bp cis-scanner matched BioPython \texttt{{Bio.Seq}} on 3,720/3,720 cells (100.00\%; 3,630/3,630 hits).

After input configuration, each integrated workflow launches with a single action (Fig.~\ref{{fig:benchmark}}D). Furthermore, \texttt{{v0.4.0}} embeds a 100\%-offline 24-tool \textbf{{BioChart Gallery}} spanning Basic (10), Advanced Statistical \& Set (7: PCA, PCoA, correlation/clustered heatmaps, Venn/petal, UpSet, Sankey), and Plant \& Omics (7: volcano, MA, GO/KEGG bubble/bar, chromosome map, exon--intron/motif track, GWAS Manhattan/Q--Q) tools supporting local \texttt{{.xlsx}}/\texttt{{.csv}}/\texttt{{.tsv}} upload, Excel clipboard paste, and one-click job-artifact import to export Illustrator-editable SVG, PDF, 300/600~DPI PNG, and reproducible script bundles without uploading unpublished data to cloud portals. Automated CI builds standalone desktop releases for Windows~x64, macOS Apple Silicon, macOS Intel x86\_64, and Linux~x64, enforcing per-launch session/HMAC token authentication with CSP sandbox isolation and passing 50/50 automated \texttt{{pytest}} checks.

\begin{{table*}}[t]
\centering
\caption{{Five-database real plant genome stress test (longest-isoform extraction + \texttt{{PF03106}} \texttt{{hmmsearch}}, 4 threads on \texttt{{gls}}).}}
\label{{tab:stress}}
\footnotesize
\begin{{tabular}}{{l l r r r r r r c}}
\toprule
\textbf{{Repository}} & \textbf{{Species \& Assembly (Ploidy)}} & \textbf{{Size (Mb)}} & \textbf{{Contigs}} & \textbf{{Proteins}} & \textbf{{WRKY}} & \textbf{{/1k}} & \textbf{{Time}} & \textbf{{Status}} \\
\midrule
NCBI RefSeq & \textit{{A. thaliana}} TAIR10.1 (2n) & 119.7 & 7 & 27,537 & \textbf{{72}} & 2.61 & 9.6~s & PASS \\
Ensembl Plants & \textit{{B. juncea}} ASM1870372v1 (4n, AABB) & 933.5 & 1,544 & 75,016 & \textbf{{175}} & 2.33 & 21.7~s & PASS \\
NGDC / GWH & \textit{{B. carinata}} 10167 (4n, BBCC) & 1,067.9 & 262 & 102,123 & \textbf{{288}} & 2.82 & 20.2~s & PASS \\
BRAD & \textit{{B. juncea}} Braju\_tum\_V2.0 (4n, AABB) & 904.9 & 747 & 100,829 & \textbf{{297}} & 2.95 & 17.1~s & PASS \\
BnaOmics & \textit{{B. napus}} Darmor-bzh v10 (4n, AACC) & 923.8 & 237 & 108,190 & \textbf{{291}} & 2.69 & 19.7~s & PASS \\
\bottomrule
\end{{tabular}}
\end{{table*}}

\begin{{figure*}}[t]
\centering
\includegraphics[width=0.96\textwidth]{{figures/Fig_Benchmark_Summary.png}}
\caption{{Quantitative multi-omics validation and cross-database benchmark summary. (A) Cross-engine $\log_2\text{{FC}}$ concordance across 38,295 shared genes on \texttt{{PRJNA1222333}} ($r = 0.9263$, 93.42\% DEG overlap). (B) Five-database diploid-to-allotetraploid plant genome stress test. (C) Native transcriptome-linked senescence DEG discovery across \textit{{AtWRKY}} and \textit{{AtNAC}}. (D) Directly measured end-to-end wall-clock runtimes (log scale, 4 threads on \texttt{{gls}}) across all verified public workflows.}}
\label{{fig:benchmark}}
\end{{figure*}}

\section{{Discussion}}
PhytoFlow unifies double-click desktop ergonomics with rootless, container-free Linux server automation tailored to plant functional genomics. Three explicit boundaries guide future Plugin SDK v1 extensions: (i) genomic-distance duplication labels do not substitute for collinear synteny confirmation, which will be addressed by an optional \texttt{{MCScanX}}/\texttt{{WGDI}} plugin; (ii) the embedded 20-motif offline cis-element library prioritizes web-free reproducibility and can be extended with JASPAR Plantae PWM sets; and (iii) while GitHub Actions CI automates packaging across Windows, macOS, and Linux, physical-machine verification in this study covered Windows~10 and Linux (\texttt{{gls}}). Future plugins (WGCNA, metabolome--transcriptome integration, BSA-seq) will inherit the same pre-flight guardrails, remote SSH runner, Plot Studio, and \texttt{{reproducibility\_bundle.json}} tracking.

\section*{{Data and Software Availability}}
All benchmark datasets (\texttt{{PRJNA1222333}}, TAIR10.1, TAIR GO GAF, Pfam \texttt{{PF03106.23}}/\texttt{{PF02365}}, and the four \textit{{Brassica}} genome assemblies) are publicly available. PhytoFlow is distributed under the MIT License at \url{{{repo_url}}}.

\section*{{Author Contributions, Funding, and Competing Interests}}
\textbf{{Author Contributions:}} X.S.\ conceived and supervised the project, guided plant multi-omics biological requirements, and revised the manuscript. S.Y.\ designed and implemented PhytoFlow, executed multi-species benchmarks, and drafted the manuscript. Both authors read and approved the final manuscript. \textbf{{Funding:}} [Insert grant numbers]. \textbf{{Competing Interests:}} None declared.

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

\title{{\textbf{{Supplementary Information --- PhytoFlow}}}}
\author{{Shuheng Yu$^{{1}}$ and Xiaoming Song$^{{1,*}}$\\
\small $^{{1}}$College of Life Sciences, North China University of Science and Technology, Tangshan 063210, Hebei, China}}
\date{{}}

\begin{{document}}
\maketitle

\section*{{Supplementary Table S1. Public \textit{{A. thaliana}} RNA-seq Runs (\texttt{{PRJNA1222333}})}}
\begin{{table}}[h!]
\centering\footnotesize
\begin{{tabular}}{{llll}}
\toprule
\textbf{{Sample ID}} & \textbf{{Group}} & \textbf{{SRA Run}} & \textbf{{Biological Context}} \\
\midrule
\texttt{{WT\_25d\_1..3}} & Control (\texttt{{WT\_25d}}) & \texttt{{SRR32309727--SRR32309729}} & Col-0 mature green leaves (25 d, PE) \\
\texttt{{WT\_45d\_1..3}} & Treatment (\texttt{{WT\_45d}}) & \texttt{{SRR32309730--SRR32309732}} & Col-0 naturally senescing leaves (45 d, PE) \\
\bottomrule
\end{{tabular}}
\end{{table}}

\section*{{Supplementary Table S2. Cross-Engine Concordance on \texttt{{PRJNA1222333}}}}
\begin{{table}}[h!]
\centering\footnotesize
\begin{{tabularx}}{{\textwidth}}{{l c c X}}
\toprule
\textbf{{Metric / Marker}} & \textbf{{Salmon + DESeq2}} & \textbf{{HISAT2 + fC + DESeq2}} & \textbf{{Notes}} \\
\midrule
Runtime (4 threads) & 1,045.1~s (17.4~min) & 810.1~s (13.5~min) & Includes indexing + R + plots \\
Quantified / DEGs & 38,295 / 6,730 & 38,295 / 6,661 & 6,223 shared (93.42\%; Jaccard 0.8682) \\
GO Terms (FDR $< 0.05$) & 577 & 576 & Same top 10 (ranks 6 \& 7 swapped) \\
\texttt{{SAG12}} (\texttt{{AT5G45890}}) & $+14.384$ ($4.31\times10^{{-28}}$) & $+14.414$ ($1.71\times10^{{-22}}$) & Senescence activator (UP) \\
\texttt{{WRKY75}} (\texttt{{AT5G13080}}) & $+7.867$ ($5.11\times10^{{-14}}$) & $+7.907$ ($9.79\times10^{{-15}}$) & Senescence WRKY TF (UP) \\
\texttt{{ORE1}} (\texttt{{AT5G39610}}) & $+5.666$ ($7.35\times10^{{-23}}$) & $+5.676$ ($6.96\times10^{{-24}}$) & Master senescence NAC TF (UP) \\
\texttt{{NAP}} (\texttt{{AT1G69490}}) & $+2.875$ ($1.15\times10^{{-11}}$) & $+2.912$ ($2.96\times10^{{-13}}$) & Senescence NAC TF (UP) \\
\texttt{{RBCS1A}} (\texttt{{AT1G67090}}) & $-4.945$ ($5.56\times10^{{-24}}$) & $-4.958$ ($9.82\times10^{{-27}}$) & Rubisco marker (DOWN) \\
\texttt{{CAB1}} (\texttt{{AT1G29930}}) & $-5.280$ ($3.25\times10^{{-7}}$) & $-5.485$ ($6.73\times10^{{-8}}$) & Light-harvesting complex (DOWN) \\
\texttt{{WRKY53}} / \texttt{{WRKY6}} & NS ($p_{{\text{{adj}}}} > 0.13$) & NS ($p_{{\text{{adj}}}} > 0.10$) & Early-senescence TFs (NS at 45 d) \\
\bottomrule
\end{{tabularx}}
\end{{table}}

\section*{{Supplementary Table S6. Independent Third-Party Gold-Standard Accuracy Validation}}
\begin{{table}}[h!]
\centering\footnotesize
\begin{{tabularx}}{{\textwidth}}{{l l l X}}
\toprule
\textbf{{ID}} & \textbf{{Module}} & \textbf{{Gold-Standard Tool}} & \textbf{{Real Plant Dataset \& Quantitative Concordance}} \\
\midrule
B1 & ProtParam Table~1 & BioPython \texttt{{ProtParam}} & 186 real \textit{{A. thaliana}} proteins (72 WRKY + 114 NAC): MW $r=1.000000$ (MAE 0.0026~kDa), GRAVY $r=0.999999$ (MAE 0.0003), pI $r=0.999796$ (MAE 0.0184). \\
B2 & Nei--Gojobori $K_a/K_s$ & \texttt{{KaKs\_Calculator 2.0}} (\texttt{{-m NG}}, \texttt{{-m YN}}) & 127 paralogous pairs (73 estimable, 54 saturated): vs.\ NG $K_a$ $r=0.999996$, $K_s$ $r=0.99022$, $K_a/K_s$ $r=0.99724$ ($\rho=0.9909$, MAE 0.0306); 54/54 (100\%) saturated confirmed \texttt{{NA}}/$K_s>2$; vs.\ YN ($n=72$) $r=0.9145$ (100\% $<1$). \\
B3 & RNA-seq \texttt{{DESeq2}} \& GO & Bioconductor \texttt{{edgeR}} QLF, \texttt{{limma-voom}}, \texttt{{fisher.test}} & \texttt{{PRJNA1222333}} (14,578 expressed genes; 576 sig.\ GO terms): vs.\ \texttt{{edgeR}} $\log_2\text{{FC}}$ $r=0.9984$ (98.37\% overlap); vs.\ \texttt{{limma-voom}} $r=0.9890$ (97.50\%); 5,983 (97.24\%) 3-way DEGs; GO vs.\ \texttt{{fisher.test}} $\max|\Delta\log_{{10}}p|=4.26\times10^{{-14}}$. \\
B4 & Offline Motifs \& Cis & \texttt{{HMMER3}} Pfam \& BioPython \texttt{{Bio.Seq}} & 186 proteins \& 3,720 promoter cis cells: WRKY motifs 100.0\% precision / 100.0\% recall; NAC motifs 99.7\% precision / 73.7\% recall; Cis-scanner 3,720/3,720 (100.00\%) exact match (3,630 hits). \\
\bottomrule
\end{{tabularx}}
\end{{table}}

\begin{{figure}}[h!]
\centering
\includegraphics[width=0.98\textwidth]{{figures/FigS1_External_GoldStandard_Validation.png}}
\caption*{{\textbf{{Supplementary Figure S1.}} Independent third-party gold-standard accuracy validation of PhytoFlow against (A) BioPython \texttt{{ProtParam}}, (B) official \texttt{{KaKs\_Calculator 2.0}} (\texttt{{-m NG}} and \texttt{{-m YN}}), (C) independent Bioconductor \texttt{{edgeR}} GLM-QLF, \texttt{{limma-voom}}, and exact \texttt{{stats::fisher.test}} across 576 GO terms, and (D) independent \texttt{{HMMER3}} Pfam envelopes and BioPython \texttt{{Bio.Seq}} promoter scanning.}}
\end{{figure}}

\section*{{Supplementary Protocol \& Repository}}
Source code, complete Supplementary Tables S3--S6, unsigned OS launch guidance, and automated reproduction scripts (including \texttt{{scripts/run\_external\_accuracy\_benchmarks.py}}) are available at \url{{{repo_url}}}.
\end{{document}}
"""
    supp_tex = LATEX_DIR / "Supplementary_Information.tex"
    supp_tex.write_text(supp_tex_content, encoding="utf-8", newline="\n")

    # Package 1-click Overleaf ZIP bundle
    overleaf_zip = LATEX_DIR / "PhytoFlow_Overleaf_Bundle.zip"
    with zipfile.ZipFile(overleaf_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for fname in ("PhytoFlow_Manuscript.tex", "Supplementary_Information.tex", "references.bib"):
            zf.write(LATEX_DIR / fname, arcname=fname)
        for p in sorted(latex_figs.glob("*.png")):
            zf.write(p, arcname=f"figures/{p.name}")

    return main_tex, supp_tex, bib_path, overleaf_zip


def update_markdown_repo_url(repo_url: str) -> None:
    if repo_url == DEFAULT_REPO_URL:
        return
    targets = [
        MANUSCRIPT_DIR / "PhytoFlow_Manuscript_Draft.md",
        MANUSCRIPT_DIR / "Supplementary_Information.md",
        ROOT / "README.md",
    ]
    for path in targets:
        if not path.exists():
            continue
        txt = path.read_text(encoding="utf-8")
        new_txt = (
            txt.replace("[https://github.com/<org>/PhytoFlow]", repo_url)
            .replace("[https://github.com/<GITHUB_USER>/PhytoFlow]", repo_url)
            .replace("https://github.com/<GITHUB_USER>/PhytoFlow", repo_url)
        )
        if new_txt != txt:
            path.write_text(new_txt, encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Export PhytoFlow manuscript to Word (.docx) and LaTeX (.tex/.bib/ZIP).")
    parser.add_argument("--repo-url", default=DEFAULT_REPO_URL, help="GitHub repository URL to embed in outputs.")
    args = parser.parse_args()

    update_markdown_repo_url(args.repo_url)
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
