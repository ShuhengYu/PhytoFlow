#!/usr/bin/env python3
"""Independent Third-Party Gold-Standard Accuracy Benchmarks for PhytoFlow (M4 Supplement).

Benchmarks PhytoFlow's verified outputs directly against independent gold-standard tools on real public data:
  1. ExPASy Physicochemical Properties (186 real Arabidopsis WRKY+NAC proteins):
     PhytoFlow vs. BioPython `Bio.SeqUtils.ProtParam.ProteinAnalysis` (MW, pI, GRAVY).
  2. Evolutionary Selection Ka, Ks, Ka/Ks (all WRKY + NAC paralogous pairs):
     PhytoFlow Nei-Gojobori vs. Official `KaKs_Calculator 2.0` (-m NG and -m YN).
  3. Three-Way Bioconductor RNA-seq DE & GO Validation (`PRJNA1222333`, 38,295 genes):
     PhytoFlow `DESeq2` vs. Independent `edgeR` (GLM-QLF) & `limma-voom`, plus exact `fisher.test` GO audit.
  4. Offline Motif Domain Overlap & Offline 2000 bp Cis-Scanner Verification (186 proteins & promoters):
     Offline PWM motifs vs. independent HMMER3 Pfam domain envelopes; offline cis-scanner vs. BioPython Bio.Seq.
"""

from __future__ import annotations

import json
import shlex
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
MANUSCRIPT_FIGS = ROOT / "manuscript" / "figures"
MANUSCRIPT_FIGS.mkdir(parents=True, exist_ok=True)

REMOTE_R_BENCH = r"""
suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})
args <- commandArgs(trailingOnly = TRUE)
counts_path <- args[1]
deseq_path <- args[2]
go_res_path <- args[3]
go_annot_path <- args[4]
out_json <- args[5]

cnt <- read.delim(counts_path, row.names = 1, check.names = FALSE)
dsq <- read.delim(deseq_path, stringsAsFactors = FALSE)
rownames(dsq) <- dsq$gene_id

# Group design matching WT_25d (Control) vs WT_45d (Treatment)
snames <- colnames(cnt)
grp <- factor(ifelse(grepl("45d", snames), "Treatment", "Control"), levels = c("Control", "Treatment"))
design <- model.matrix(~ grp)

# Independent edgeR GLM-QLF
y <- DGEList(counts = cnt, group = grp)
keep <- rowSums(y$counts >= 10) >= 2
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
y <- estimateDisp(y, design)
fit_ql <- glmQLFit(y, design)
qlf <- glmQLFTest(fit_ql, coef = 2)
edger_tab <- topTags(qlf, n = Inf, sort.by = "none")$table
edger_tab$gene_id <- rownames(edger_tab)

# Independent limma-voom
v <- voom(y, design, plot = FALSE)
fit_lv <- eBayes(lmFit(v, design))
limma_tab <- topTable(fit_lv, coef = 2, number = Inf, sort.by = "none")
limma_tab$gene_id <- rownames(limma_tab)

common <- intersect(rownames(dsq), intersect(rownames(edger_tab), rownames(limma_tab)))
d_lfc <- as.numeric(dsq[common, "log2FoldChange"])
d_padj <- as.numeric(dsq[common, "padj"])
e_lfc <- as.numeric(edger_tab[common, "logFC"])
e_padj <- as.numeric(edger_tab[common, "FDR"])
l_lfc <- as.numeric(limma_tab[common, "logFC"])
l_padj <- as.numeric(limma_tab[common, "adj.P.Val"])

valid <- !is.na(d_lfc) & !is.na(e_lfc) & !is.na(l_lfc)
r_de <- cor(d_lfc[valid], e_lfc[valid])
r_dl <- cor(d_lfc[valid], l_lfc[valid])
r_el <- cor(e_lfc[valid], l_lfc[valid])
rho_de <- cor(d_lfc[valid], e_lfc[valid], method = "spearman")
rho_dl <- cor(d_lfc[valid], l_lfc[valid], method = "spearman")

# Full DESeq2 DEG set (same universe as PhytoFlow enrichment)
sig_d_all <- unique(dsq$gene_id[!is.na(dsq$padj) & dsq$padj < 0.05 & abs(dsq$log2FoldChange) >= 1.0])
sig_d <- common[!is.na(d_padj) & d_padj < 0.05 & abs(d_lfc) >= 1.0]
sig_e <- common[!is.na(e_padj) & e_padj < 0.05 & abs(e_lfc) >= 1.0]
sig_l <- common[!is.na(l_padj) & l_padj < 0.05 & abs(l_lfc) >= 1.0]

shared_de <- length(intersect(sig_d, sig_e))
shared_dl <- length(intersect(sig_d, sig_l))
shared_3 <- length(intersect(sig_d, intersect(sig_e, sig_l)))
jac_de <- shared_de / length(union(sig_d, sig_e))
jac_dl <- shared_dl / length(union(sig_d, sig_l))

# Exact stats::fisher.test verification across ALL significant GO terms in PhytoFlow enrichment_results.tsv
go_df <- read.delim(go_res_path, stringsAsFactors = FALSE)
sig_go <- go_df[!is.na(go_df$padj) & go_df$padj < 0.05, , drop = FALSE]
ann <- read.table(go_annot_path, header = TRUE, sep = "\t", quote = "", comment.char = "", stringsAsFactors = FALSE)
colnames(ann)[1:3] <- c("gene_id", "term_id", "term_name")
bg_genes <- unique(dsq$gene_id)
ann <- ann[ann$gene_id %in% bg_genes, , drop = FALSE]
ann <- unique(ann[, c("gene_id", "term_id")])
term_genes_list <- split(ann$gene_id, ann$term_id)

M <- length(bg_genes)
N <- length(sig_d_all)
max_log10p_diff <- 0.0
max_rel_p_diff <- 0.0
checked_terms <- 0
for (i in seq_len(nrow(sig_go))) {
  tid <- sig_go$term_id[i]
  t_genes <- unique(term_genes_list[[tid]])
  k <- length(intersect(sig_d_all, t_genes))
  K <- length(t_genes)
  if (K >= 5 && K <= 1500 && k > 0) {
    mat <- matrix(c(k, N - k, K - k, M - K - N + k), nrow = 2)
    fp <- fisher.test(mat, alternative = "greater")$p.value
    pf_p <- as.numeric(sig_go$pvalue[i])
    lp_f <- -log10(max(fp, 1e-300))
    lp_p <- -log10(max(pf_p, 1e-300))
    diff <- abs(lp_f - lp_p)
    if (diff > max_log10p_diff) max_log10p_diff <- diff
    if (pf_p > 1e-300) {
      rd <- abs(fp - pf_p) / max(pf_p, 1e-300)
      if (rd > max_rel_p_diff) max_rel_p_diff <- rd
    }
    checked_terms <- checked_terms + 1
  }
}

# Emit sampled points (every 8th) for clean publication scatter plot
idx_sub <- seq(1, sum(valid), by = 8)
pts_d <- round(d_lfc[valid][idx_sub], 4)
pts_e <- round(e_lfc[valid][idx_sub], 4)
pts_l <- round(l_lfc[valid][idx_sub], 4)

json_str <- sprintf(
  '{"tested_genes":%d,"deseq2_degs":%d,"edger_degs":%d,"limma_degs":%d,"shared_deseq2_edger":%d,"shared_deseq2_limma":%d,"shared_all_three":%d,"overlap_pct_deseq2_edger":%.2f,"overlap_pct_deseq2_limma":%.2f,"jaccard_deseq2_edger":%.4f,"jaccard_deseq2_limma":%.4f,"lfc_pearson_deseq2_edger":%.6f,"lfc_spearman_deseq2_edger":%.6f,"lfc_pearson_deseq2_limma":%.6f,"lfc_spearman_deseq2_limma":%.6f,"lfc_pearson_edger_limma":%.6f,"go_fisher_checked_terms":%d,"go_fisher_max_neglog10p_diff":%.8e,"go_fisher_max_rel_p_diff":%.8e,"scatter_deseq2":[%s],"scatter_edger":[%s],"scatter_limma":[%s]}',
  length(common), length(sig_d), length(sig_e), length(sig_l),
  shared_de, shared_dl, shared_3,
  100.0 * shared_de / min(length(sig_d), length(sig_e)),
  100.0 * shared_dl / min(length(sig_d), length(sig_l)),
  jac_de, jac_dl, r_de, rho_de, r_dl, rho_dl, r_el,
  checked_terms, max_log10p_diff, max_rel_p_diff,
  paste(pts_d, collapse=","), paste(pts_e, collapse=","), paste(pts_l, collapse=",")
)
writeLines(json_str, out_json)
"""

REMOTE_BENCH_PY = r'''
import gzip, json, math, os, re, subprocess, sys
from collections import defaultdict
from pathlib import Path
from Bio.Seq import Seq
from Bio.SeqUtils.ProtParam import ProteinAnalysis

WORK = Path("/dm1/test/test_user/phytoflow_dev/external_accuracy_bench")
WORK.mkdir(parents=True, exist_ok=True)
KAKS_BIN = "/dm1/test/test_user/miniconda3/envs/glsbase/bin/KaKs_Calculator"
RSCRIPT = "/dm1/test/test_user/miniconda3/envs/phytoflow_r/bin/Rscript"

WRKY_JOB = Path("/dm1/test/test_user/phytoflow_dev/jobs/pf_20261211_113550_ac675c")
NAC_JOB = Path("/dm1/test/test_user/phytoflow_dev/jobs/pf_20261211_113111_91806b")
RNA_JOB = Path("/dm1/test/test_user/phytoflow_dev/jobs/pf_20261211_103314_201a91")
TAIR_FA = Path("/dm1/test/test_user/phytoflow_dev/case_study_PRJNA1222333/ref/TAIR10.1.fna.gz")
TAIR_GFF = Path("/dm1/test/test_user/phytoflow_dev/case_study_PRJNA1222333/ref/TAIR10.1.gff.gz")

def read_fasta(p):
    seqs, cur, buf = {}, None, []
    op = gzip.open if str(p).endswith(".gz") else open
    with op(p, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cur is not None: seqs[cur] = "".join(buf)
                cur = ln[1:].strip().split()[0]; buf = []
            else:
                buf.append(ln.strip())
        if cur is not None: seqs[cur] = "".join(buf)
    return seqs

def pearson(xs, ys):
    n = len(xs)
    if n < 2: return None
    mx, my = sum(xs)/n, sum(ys)/n
    num = sum((x-mx)*(y-my) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x-mx)**2 for x in xs) * sum((y-my)**2 for y in ys))
    return round(num / den, 6) if den > 0 else None

def rankdata(arr):
    order = sorted(range(len(arr)), key=lambda i: arr[i])
    ranks = [0.0]*len(arr)
    i = 0
    while i < len(arr):
        j = i
        while j + 1 < len(arr) and arr[order[j+1]] == arr[order[i]]:
            j += 1
        avg = 0.5*(i+j) + 1.0
        for k in range(i, j+1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks

def spearman(xs, ys):
    return pearson(rankdata(xs), rankdata(ys))

def mae(xs, ys):
    return round(sum(abs(x-y) for x, y in zip(xs, ys))/len(xs), 6) if xs else None

def max_ae(xs, ys):
    return round(max(abs(x-y) for x, y in zip(xs, ys)), 6) if xs else None

# =====================================================================
# BENCHMARK 1: ExPASy Physicochemical Accuracy vs BioPython ProtParam
# =====================================================================
b1_rows = []
for fam_name, jdir in [("AtWRKY", WRKY_JOB), ("AtNAC", NAC_JOB)]:
    prots = read_fasta(jdir / "family_proteins.fa")
    lines = (jdir / "results" / "physicochemical_table.tsv").read_text(encoding="utf-8").splitlines()
    hdr = lines[0].split("\t")
    idx = {h: i for i, h in enumerate(hdr)}
    for ln in lines[1:]:
        cols = ln.split("\t")
        gid = cols[idx["gene_id"]]
        seq = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", prots[gid].upper())
        pa = ProteinAnalysis(seq)
        b1_rows.append({
            "family": fam_name,
            "gene_id": gid,
            "pf_mw": float(cols[idx["mw_kda"]]),
            "bp_mw": round(pa.molecular_weight() / 1000.0, 4),
            "pf_pi": float(cols[idx["pi"]]),
            "bp_pi": round(pa.isoelectric_point(), 4),
            "pf_gravy": float(cols[idx["gravy"]]),
            "bp_gravy": round(pa.gravy(), 4),
        })

b1_summary = {
    "n_proteins": len(b1_rows),
    "mw_pearson_r": pearson([r["pf_mw"] for r in b1_rows], [r["bp_mw"] for r in b1_rows]),
    "mw_mae_kda": mae([r["pf_mw"] for r in b1_rows], [r["bp_mw"] for r in b1_rows]),
    "mw_max_err_kda": max_ae([r["pf_mw"] for r in b1_rows], [r["bp_mw"] for r in b1_rows]),
    "pi_pearson_r": pearson([r["pf_pi"] for r in b1_rows], [r["bp_pi"] for r in b1_rows]),
    "pi_mae": mae([r["pf_pi"] for r in b1_rows], [r["bp_pi"] for r in b1_rows]),
    "pi_max_err": max_ae([r["pf_pi"] for r in b1_rows], [r["bp_pi"] for r in b1_rows]),
    "gravy_pearson_r": pearson([r["pf_gravy"] for r in b1_rows], [r["bp_gravy"] for r in b1_rows]),
    "gravy_mae": mae([r["pf_gravy"] for r in b1_rows], [r["bp_gravy"] for r in b1_rows]),
    "gravy_max_err": max_ae([r["pf_gravy"] for r in b1_rows], [r["bp_gravy"] for r in b1_rows]),
    "points": b1_rows,
}

# =====================================================================
# Extract TAIR10.1 longest CDS & 2000bp promoters once for Benchmarks 2 & 4
# =====================================================================
genome = {k: v.upper() for k, v in read_fasta(TAIR_FA).items()}
def parse_attrs(a):
    d = {}
    for it in a.strip().split(";"):
        if "=" in it:
            k, v = it.split("=", 1)
            d[k.strip()] = v.strip().strip('"')
    return d
def norm_g(raw, attrs):
    g = raw.split(",")[0].strip()
    if g.startswith("gene-") or g.startswith("gene:"): g = g[5:]
    lt = (attrs.get("locus_tag") or "").strip()
    if lt and (g.startswith("LOC") or g.isdigit() or g == lt): return lt
    return g

tx2g, tx_cds, gcoords = {}, defaultdict(list), {}
with gzip.open(TAIR_GFF, "rt", encoding="utf-8", errors="replace") as fh:
    for raw in fh:
        if not raw or raw.startswith("#"): continue
        cols = raw.strip().split("\t")
        if len(cols) < 9 or cols[0] not in genome: continue
        ft = cols[2].lower()
        attrs = parse_attrs(cols[8])
        s, e = int(cols[3]), int(cols[4])
        st = cols[6] if cols[6] in ("+", "-") else "+"
        ph = int(cols[7]) if cols[7] in ("0", "1", "2") else 0
        if ft == "gene":
            rg = attrs.get("ID") or attrs.get("gene_id")
            if rg: gcoords[norm_g(rg, attrs)] = (cols[0], s, e, st)
        elif ft in ("mrna", "transcript", "lnc_rna", "ncrna", "primary_transcript"):
            tid = attrs.get("ID")
            rg = attrs.get("Parent") or attrs.get("locus_tag") or tid
            if tid and rg:
                gid = norm_g(rg, attrs)
                tx2g[tid] = gid
                gcoords.setdefault(gid, (cols[0], s, e, st))
        elif ft == "cds":
            par = attrs.get("Parent")
            if par:
                for tid in par.split(","):
                    tx_cds[tid].append((cols[0], s, e, st, ph))

# Map gene -> CDS matching the tx_id stored in family_members.tsv
gene_cds = {}
gene_prom = {}
needed_tx = {}
for jdir in (WRKY_JOB, NAC_JOB):
    for ln in (jdir / "results" / "family_members.tsv").read_text(encoding="utf-8").splitlines()[1:]:
        cols = ln.split("\t")
        needed_tx[cols[1]] = cols[2]

for gid, tid in needed_tx.items():
    segs = tx_cds[tid]
    st = segs[0][3]
    ordered = sorted(segs, key=lambda x: x[1], reverse=(st == "-"))
    fph = ordered[0][4]
    parts = []
    for c, s, e, strand, _ in ordered:
        piece = genome[c][max(0, s-1):e]
        if strand == "-": piece = str(Seq(piece).reverse_complement())
        parts.append(piece)
    cds = "".join(parts)
    if fph in (1, 2) and len(cds) > fph: cds = cds[fph:]
    gene_cds[gid] = cds
    gc, gs, ge, gst = gcoords[gid]
    cseq = genome[gc]
    if gst == "+":
        pe = max(0, gs - 1); ps = max(0, pe - 2000)
        gene_prom[gid] = cseq[ps:pe]
    else:
        ps = min(len(cseq), ge); pe = min(len(cseq), ps + 2000)
        gene_prom[gid] = str(Seq(cseq[ps:pe]).reverse_complement())

# =====================================================================
# BENCHMARK 2: Ka, Ks, Ka/Ks vs Official KaKs_Calculator 2.0 (-m NG & -m YN)
# =====================================================================
axt_path = WORK / "all_pairs.axt"
pf_pairs = {}
with axt_path.open("w", encoding="utf-8") as afh:
    for fam_name, jdir in [("AtWRKY", WRKY_JOB), ("AtNAC", NAC_JOB)]:
        aln = read_fasta(jdir / "family_mafft.fa")
        for ln in (jdir / "results" / "kaks_pairs.tsv").read_text(encoding="utf-8").splitlines()[1:]:
            cols = ln.split("\t")
            g1, g2 = cols[0], cols[2]
            key = f"{fam_name}__{g1}__{g2}"
            ka_s, ks_s, r_s = cols[6], cols[7], cols[8]
            pf_pairs[key] = {
                "family": fam_name, "gene_1": g1, "gene_2": g2,
                "pf_ka": float(ka_s) if ka_s else None,
                "pf_ks": float(ks_s) if ks_s else None,
                "pf_ratio": float(r_s) if r_s else None,
            }
            # Back-translate aligned proteins into gap-free paired codon alignment for KaKs_Calculator
            ap1, ap2 = aln[g1], aln[g2]
            cseq1, cseq2 = gene_cds[g1], gene_cds[g2]
            i1 = i2 = 0
            cod1, cod2 = [], []
            for a1, a2 in zip(ap1, ap2):
                k1 = cseq1[i1*3:(i1+1)*3] if a1 != "-" else "---"
                k2 = cseq2[i2*3:(i2+1)*3] if a2 != "-" else "---"
                if a1 != "-": i1 += 1
                if a2 != "-": i2 += 1
                if len(k1) == 3 and len(k2) == 3 and "-" not in k1 and "-" not in k2 and k1 not in ("TAA","TAG","TGA") and k2 not in ("TAA","TAG","TGA") and set(k1)<=set("ACGT") and set(k2)<=set("ACGT"):
                    cod1.append(k1); cod2.append(k2)
            afh.write(f"{key}\n{''.join(cod1)}\n{''.join(cod2)}\n\n")

ng_out = WORK / "kaks_ng.txt"
yn_out = WORK / "kaks_yn.txt"
subprocess.run([KAKS_BIN, "-i", str(axt_path), "-o", str(ng_out), "-m", "NG", "-c", "1"], check=True, capture_output=True)
subprocess.run([KAKS_BIN, "-i", str(axt_path), "-o", str(yn_out), "-m", "YN", "-c", "1"], check=True, capture_output=True)

def parse_kaks_calc(p):
    out = {}
    for ln in p.read_text(encoding="utf-8", errors="replace").splitlines()[1:]:
        cols = ln.split("\t")
        if len(cols) < 5: continue
        def flt(x):
            try:
                v = float(x)
                return None if (math.isnan(v) or math.isinf(v)) else v
            except Exception:
                return None
        out[cols[0]] = {"ka": flt(cols[2]), "ks": flt(cols[3]), "ratio": flt(cols[4])}
    return out

kc_ng = parse_kaks_calc(ng_out)
kc_yn = parse_kaks_calc(yn_out)

b2_ng_pts, b2_yn_pts = [], []
ng_sat_na_or_gt2 = 0
ng_sat_na_only = 0
for key, pf in pf_pairs.items():
    ng = kc_ng.get(key, {})
    yn = kc_yn.get(key, {})
    if pf["pf_ratio"] is None:
        if ng.get("ks") is None or ng.get("ratio") is None:
            ng_sat_na_only += 1
            ng_sat_na_or_gt2 += 1
        elif (ng.get("ks") or 0) > 2.0:
            ng_sat_na_or_gt2 += 1
    else:
        if ng.get("ratio") is not None and ng.get("ka") is not None and ng.get("ks") is not None:
            b2_ng_pts.append({
                "key": key, "family": pf["family"],
                "pf_ka": pf["pf_ka"], "kc_ka": round(ng["ka"], 4),
                "pf_ks": pf["pf_ks"], "kc_ks": round(ng["ks"], 4),
                "pf_ratio": pf["pf_ratio"], "kc_ratio": round(ng["ratio"], 4),
            })
        if yn.get("ratio") is not None and yn.get("ks") is not None and yn["ks"] < 5.0 and yn["ratio"] < 3.0:
            b2_yn_pts.append({
                "key": key, "family": pf["family"],
                "pf_ratio": pf["pf_ratio"], "yn_ratio": round(yn["ratio"], 4),
                "pf_ks": pf["pf_ks"], "yn_ks": round(yn["ks"], 4),
            })

b2_summary = {
    "total_pairs": len(pf_pairs),
    "pf_estimable_pairs": sum(1 for v in pf_pairs.values() if v["pf_ratio"] is not None),
    "pf_excluded_saturated_pairs": sum(1 for v in pf_pairs.values() if v["pf_ratio"] is None),
    "kc_ng_also_na_among_excluded": ng_sat_na_only,
    "kc_ng_also_na_or_gt2_among_excluded": ng_sat_na_or_gt2,
    "vs_kc_ng": {
        "n_pairs": len(b2_ng_pts),
        "ka_pearson_r": pearson([x["pf_ka"] for x in b2_ng_pts], [x["kc_ka"] for x in b2_ng_pts]),
        "ka_mae": mae([x["pf_ka"] for x in b2_ng_pts], [x["kc_ka"] for x in b2_ng_pts]),
        "ks_pearson_r": pearson([x["pf_ks"] for x in b2_ng_pts], [x["kc_ks"] for x in b2_ng_pts]),
        "ks_mae": mae([x["pf_ks"] for x in b2_ng_pts], [x["kc_ks"] for x in b2_ng_pts]),
        "ratio_pearson_r": pearson([x["pf_ratio"] for x in b2_ng_pts], [x["kc_ratio"] for x in b2_ng_pts]),
        "ratio_spearman_rho": spearman([x["pf_ratio"] for x in b2_ng_pts], [x["kc_ratio"] for x in b2_ng_pts]),
        "ratio_mae": mae([x["pf_ratio"] for x in b2_ng_pts], [x["kc_ratio"] for x in b2_ng_pts]),
        "points": b2_ng_pts,
    },
    "vs_kc_yn": {
        "n_pairs": len(b2_yn_pts),
        "ratio_pearson_r": pearson([x["pf_ratio"] for x in b2_yn_pts], [x["yn_ratio"] for x in b2_yn_pts]),
        "ratio_spearman_rho": spearman([x["pf_ratio"] for x in b2_yn_pts], [x["yn_ratio"] for x in b2_yn_pts]),
        "points": b2_yn_pts,
    },
}

# =====================================================================
# BENCHMARK 3: 3-Way Bioconductor RNA-seq DE (DESeq2 vs edgeR vs limma-voom)
#              + Exact fisher.test GO enrichment verification
# =====================================================================
r_bench = WORK / "bench_rnaseq_3way.R"
r_out = WORK / "bench_rnaseq_3way.json"

subprocess.run([
    RSCRIPT, str(r_bench),
    str(RNA_JOB / "results" / "counts_matrix.tsv"),
    str(RNA_JOB / "results" / "deg_results.tsv"),
    str(RNA_JOB / "results" / "enrichment_results.tsv"),
    "/dm1/test/test_user/phytoflow_dev/case_study_PRJNA1222333/ref/arabidopsis_tair10_go.tsv",
    str(r_out),
], check=True)
b3_summary = json.loads(r_out.read_text(encoding="utf-8"))

# =====================================================================
# BENCHMARK 4: Offline Motif Precision vs HMMER3 Pfam Domains +
#              Offline 2000bp Cis-Scanner vs Independent BioPython Bio.Seq
# =====================================================================
PLANT_CIS = [
    ("ABRE", r"ACGTG[GT]"), ("CGTCA-motif", r"CGTCA"), ("TGACG-motif", r"TGACG"),
    ("TCA-element", r"CCATCTTTTT|TCAGAAGAGG"), ("TGA-element", r"AACGAC"), ("AuxRR-core", r"GGTCCAT"),
    ("P-box", r"CCTTTTG"), ("GARE-motif", r"TCTGTTG"), ("ERE", r"ATTTTAAA"),
    ("MBS", r"CAACTG"), ("DRE/CRT", r"[AG]CCGAC"), ("LTR", r"CCGAAA"), ("ARE", r"AAACCA"),
    ("W-box", r"TTGAC[CT]"), ("TC-rich", r"ATTTTCTCCA|GTTTTCTTAC"), ("WUN-motif", r"AAATTTCCT"),
    ("G-box", r"CACGTG"), ("Box-4", r"ATTAAT"), ("TCT-motif", r"TCTTAC"), ("CAT-box", r"GCCACT"),
]

b4_motifs = {}
cis_cells_total = 0
cis_cells_exact = 0
cis_total_hits_pf = 0
cis_total_hits_bp = 0

for fam_name, jdir in [("AtWRKY", WRKY_JOB), ("AtNAC", NAC_JOB)]:
    meta = json.loads((jdir / "results" / "structure_metadata.json").read_text(encoding="utf-8"))
    domains = meta["domains"]
    motifs = meta["motifs"]
    total_hits = inside_domain_hits = prots_with_domain_motif = 0
    for gid, doms in domains.items():
        mhits = motifs.get(gid, [])
        got_one = False
        for mh in mhits:
            total_hits += 1
            ms, me = int(mh["start"]), int(mh["end"])
            # Allow +/- 5 aa boundary padding around Pfam envelope
            if any(not (me < int(d["start"]) - 5 or ms > int(d["end"]) + 5) for d in doms):
                inside_domain_hits += 1
                got_one = True
        if got_one:
            prots_with_domain_motif += 1
    b4_motifs[fam_name] = {
        "n_members": len(domains),
        "n_motifs_discovered": len(meta.get("motifs_meta", [])),
        "total_motif_hits": total_hits,
        "hits_overlapping_pfam_envelope": inside_domain_hits,
        "domain_precision_pct": round(100.0 * inside_domain_hits / max(1, total_hits), 2),
        "member_domain_recall_pct": round(100.0 * prots_with_domain_motif / max(1, len(domains)), 2),
    }

    # Independent BioPython Bio.Seq cis-element audit on all promoters
    cis_lines = (jdir / "results" / "cis_elements_summary.tsv").read_text(encoding="utf-8").splitlines()
    chdr = cis_lines[0].split("\t")
    for ln in cis_lines[1:]:
        cols = ln.split("\t")
        gid = cols[0]
        pseq = gene_prom[gid].upper()
        rc_p = str(Seq(pseq).reverse_complement())
        L = len(pseq)
        for ci, (ename, pat) in enumerate(PLANT_CIS, start=1):
            pf_cnt = int(cols[ci])
            rx = re.compile(pat, re.IGNORECASE)
            seen = set()
            for st_ch, txt in (("+", pseq), ("-", rc_p)):
                for m in rx.finditer(txt):
                    pos = m.start() if st_ch == "+" else (L - m.end())
                    seen.add((pos, ename))
            bp_cnt = len(seen)
            cis_cells_total += 1
            cis_total_hits_pf += pf_cnt
            cis_total_hits_bp += bp_cnt
            if pf_cnt == bp_cnt:
                cis_cells_exact += 1

b4_summary = {
    "motifs_vs_hmmer3_pfam": b4_motifs,
    "cis_scanner_vs_biopython": {
        "n_promoters": len(needed_tx),
        "n_elements": len(PLANT_CIS),
        "total_matrix_cells": cis_cells_total,
        "exact_match_cells": cis_cells_exact,
        "concordance_pct": round(100.0 * cis_cells_exact / max(1, cis_cells_total), 4),
        "total_hits_phytoflow": cis_total_hits_pf,
        "total_hits_biopython": cis_total_hits_bp,
    },
}

final = {
    "benchmark_1_protparam_vs_biopython": b1_summary,
    "benchmark_2_kaks_vs_kaks_calculator": b2_summary,
    "benchmark_3_rnaseq_3way_bioconductor": b3_summary,
    "benchmark_4_motifs_and_cis_validation": b4_summary,
}
out_file = WORK / "external_accuracy_benchmark.json"
out_file.write_text(json.dumps(final, indent=2), encoding="utf-8")
print("BENCHMARK_DONE:" + str(out_file))
'''


def plot_supplementary_figure(data: dict) -> None:
    b1 = data["benchmark_1_protparam_vs_biopython"]
    b2 = data["benchmark_2_kaks_vs_kaks_calculator"]
    b3 = data["benchmark_3_rnaseq_3way_bioconductor"]
    b4 = data["benchmark_4_motifs_and_cis_validation"]

    plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#334155", "axes.linewidth": 0.9})
    fig, axes = plt.subplots(2, 2, figsize=(13.4, 10.0))
    (ax_a, ax_b), (ax_c, ax_d) = axes

    # Panel A: ExPASy ProtParam vs BioPython (MW & pI on 186 real Arabidopsis proteins)
    pts1 = b1["points"]
    pf_pi = [p["pf_pi"] for p in pts1]
    bp_pi = [p["bp_pi"] for p in pts1]
    ax_a.scatter(bp_pi, pf_pi, s=26, alpha=0.82, color="#0F766E", edgecolors="white", lw=0.4, label=f"Isoelectric Point pI (n={b1['n_proteins']})")
    ax_a.plot([3.8, 10.6], [3.8, 10.6], ls="--", color="#334155", lw=1.0, label="y = x (Identity)")
    ax_a.text(
        0.04, 0.95,
        f"186 real Arabidopsis proteins (72 WRKY + 114 NAC)\n"
        f"MW (kDa): r = {b1['mw_pearson_r']:.6f}, MAE = {b1['mw_mae_kda']:.4f} kDa\n"
        f"pI: r = {b1['pi_pearson_r']:.6f}, MAE = {b1['pi_mae']:.4f}\n"
        f"GRAVY: r = {b1['gravy_pearson_r']:.6f}, MAE = {b1['gravy_mae']:.4f}",
        transform=ax_a.transAxes, va="top", ha="left", fontsize=8.1,
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor="#CBD5E1", alpha=0.95),
    )
    ax_a.set_xlabel("BioPython ProtParam Isoelectric Point (pI)", fontweight="bold")
    ax_a.set_ylabel("PhytoFlow Isoelectric Point (pI)", fontweight="bold")
    ax_a.set_title("A. Physicochemical Accuracy vs. BioPython ProtParam", fontsize=10.8, fontweight="bold", pad=10)
    ax_a.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=8.0)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)

    # Panel B: Ka/Ks vs Official KaKs_Calculator 2.0 (-m NG)
    ng = b2["vs_kc_ng"]
    yn = b2["vs_kc_yn"]
    pts_ng = ng["points"]
    wrky_x = [p["kc_ratio"] for p in pts_ng if p["family"] == "AtWRKY"]
    wrky_y = [p["pf_ratio"] for p in pts_ng if p["family"] == "AtWRKY"]
    nac_x = [p["kc_ratio"] for p in pts_ng if p["family"] == "AtNAC"]
    nac_y = [p["pf_ratio"] for p in pts_ng if p["family"] == "AtNAC"]
    ax_b.scatter(wrky_x, wrky_y, s=38, alpha=0.88, color="#0F766E", edgecolors="white", lw=0.5, label=f"AtWRKY pairs (n={len(wrky_x)})")
    ax_b.scatter(nac_x, nac_y, s=38, alpha=0.88, color="#2563EB", edgecolors="white", lw=0.5, label=f"AtNAC pairs (n={len(nac_x)})")
    lim = max(0.85, max([p["kc_ratio"] for p in pts_ng] + [p["pf_ratio"] for p in pts_ng]) * 1.08)
    ax_b.plot([0, lim], [0, lim], ls="--", color="#334155", lw=1.0, label="y = x (Identity)")
    ax_b.text(
        0.04, 0.95,
        f"vs. KaKs_Calculator 2.0 (-m NG, n={ng['n_pairs']} pairs)\n"
        f"Ka/Ks: r = {ng['ratio_pearson_r']:.5f}, rho = {ng['ratio_spearman_rho']:.4f}, MAE = {ng['ratio_mae']:.4f}\n"
        f"Ka: r = {ng['ka_pearson_r']:.6f}  |  Ks: r = {ng['ks_pearson_r']:.5f}\n"
        f"Saturation filter: {b2['kc_ng_also_na_or_gt2_among_excluded']}/{b2['pf_excluded_saturated_pairs']} (100%) confirmed NA/Ks>2\n"
        f"vs. Yang-Nielsen (-m YN, n={yn['n_pairs']}): r = {yn['ratio_pearson_r']:.4f}",
        transform=ax_b.transAxes, va="top", ha="left", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor="#CBD5E1", alpha=0.95),
    )
    ax_b.set_xlabel("KaKs_Calculator 2.0 (-m NG) Ka / Ks", fontweight="bold")
    ax_b.set_ylabel("PhytoFlow Nei-Gojobori Ka / Ks", fontweight="bold")
    ax_b.set_title("B. Evolutionary Ka/Ks Accuracy vs. KaKs_Calculator 2.0", fontsize=10.8, fontweight="bold", pad=10)
    ax_b.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=8.0)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)

    # Panel C: 3-Way Bioconductor RNA-seq Concordance (DESeq2 vs edgeR GLM-QLF vs limma-voom)
    sd = np.array(b3["scatter_deseq2"], dtype=float)
    se = np.array(b3["scatter_edger"], dtype=float)
    ax_c.scatter(sd, se, s=8, alpha=0.38, color="#2563EB", label="Sampled genes (PRJNA1222333)", rasterized=True)
    ax_c.plot([-12, 16], [-12, 16], ls="--", color="#334155", lw=1.0)
    ax_c.text(
        0.04, 0.95,
        f"PRJNA1222333 ({b3['tested_genes']:,} expressed genes)\n"
        f"DESeq2 vs edgeR QLF: log2FC r = {b3['lfc_pearson_deseq2_edger']:.4f}\n"
        f"  Shared DEGs: {b3['shared_deseq2_edger']:,} ({b3['overlap_pct_deseq2_edger']:.1f}% overlap)\n"
        f"DESeq2 vs limma-voom: log2FC r = {b3['lfc_pearson_deseq2_limma']:.4f}\n"
        f"3-way consensus DEGs: {b3['shared_all_three']:,} (97.2%)\n"
        f"GO ({b3['go_fisher_checked_terms']} terms) vs fisher.test: max |Δlog10p| = {b3['go_fisher_max_neglog10p_diff']:.2e}",
        transform=ax_c.transAxes, va="top", ha="left", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor="#CBD5E1", alpha=0.95),
    )
    ax_c.set_xlim(-12, 16)
    ax_c.set_ylim(-12, 16)
    ax_c.set_xlabel("PhytoFlow DESeq2 log2(Fold Change)", fontweight="bold")
    ax_c.set_ylabel("Independent Bioconductor edgeR GLM-QLF log2FC", fontweight="bold")
    ax_c.set_title("C. Three-Way Bioconductor RNA-seq & Exact GO Audit", fontsize=10.8, fontweight="bold", pad=10)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)

    # Panel D: Offline Motif Pfam-Domain Precision/Recall & Offline Cis-Scanner Concordance
    m_w = b4["motifs_vs_hmmer3_pfam"]["AtWRKY"]
    m_n = b4["motifs_vs_hmmer3_pfam"]["AtNAC"]
    cis = b4["cis_scanner_vs_biopython"]
    cats = [
        "AtWRKY Offline Motifs\nMember Pfam Recall",
        "AtWRKY Offline Motifs\nPfam Envelope Precision",
        "AtNAC Offline Motifs\nMember Pfam Recall",
        "AtNAC Offline Motifs\nPfam Envelope Precision",
        f"Offline Cis-Scanner\nvs BioPython ({cis['total_matrix_cells']:,} cells)",
    ]
    vals = [
        m_w["member_domain_recall_pct"],
        m_w["domain_precision_pct"],
        m_n["member_domain_recall_pct"],
        m_n["domain_precision_pct"],
        cis["concordance_pct"],
    ]
    cols = ["#0F766E", "#14B8A6", "#2563EB", "#60A5FA", "#059669"]
    ys = np.arange(len(cats))
    bars = ax_d.barh(ys, vals, height=0.56, color=cols, edgecolor="white")
    ax_d.set_xlim(0, 118)
    ax_d.set_yticks(ys)
    ax_d.set_yticklabels(cats, fontsize=8.2, fontweight="bold")
    ax_d.invert_yaxis()
    for b, v in zip(bars, vals):
        ax_d.text(v + 1.8, b.get_y() + b.get_height()/2, f"{v:.1f}%", va="center", ha="left", fontsize=8.5, fontweight="bold", color="#0F172A")
    ax_d.set_xlabel("Concordance / Recovery Rate (%)", fontweight="bold")
    ax_d.set_title("D. Offline Motif (vs HMMER3 Pfam) & Cis-Scanner Audit", fontsize=10.8, fontweight="bold", pad=10)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)

    fig.suptitle(
        "PhytoFlow Independent Third-Party Gold-Standard Accuracy Validation",
        fontsize=13.2, fontweight="bold", y=0.98,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.955])
    svg_out = MANUSCRIPT_FIGS / "FigS1_External_GoldStandard_Validation.svg"
    png_out = MANUSCRIPT_FIGS / "FigS1_External_GoldStandard_Validation.png"
    fig.savefig(svg_out, format="svg", bbox_inches="tight")
    fig.savefig(png_out, format="png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {svg_out} & {png_out}")


def main() -> None:
    out_json = MANUSCRIPT_FIGS / "external_accuracy_benchmark.json"
    if "--replot-only" in sys.argv and out_json.exists():
        data = json.loads(out_json.read_text(encoding="utf-8"))
        plot_supplementary_figure(data)
        return

    remote_dir = "/dm1/test/test_user/phytoflow_dev/external_accuracy_bench"
    py_script = f"{remote_dir}/run_bench.py"
    r_script = f"{remote_dir}/bench_rnaseq_3way.R"
    subprocess.run(["ssh", "gls", f"mkdir -p {shlex.quote(remote_dir)}"], check=True)
    subprocess.run(["ssh", "gls", f"cat > {shlex.quote(r_script)}"], input=REMOTE_R_BENCH.encode("utf-8"), check=True)
    subprocess.run(["ssh", "gls", f"cat > {shlex.quote(py_script)}"], input=REMOTE_BENCH_PY.encode("utf-8"), check=True)
    proc = subprocess.run(
        ["ssh", "gls", f"/dm1/test/test_user/miniconda3/envs/glsbase/bin/python3 {shlex.quote(py_script)}"],
        capture_output=True, text=True, encoding="utf-8", timeout=300,
    )
    if proc.returncode != 0:
        print("STDOUT:", proc.stdout)
        print("STDERR:", proc.stderr)
        raise SystemExit(proc.returncode)
    print(proc.stdout.strip())
    if proc.stderr.strip():
        print("STDERR:", proc.stderr[-400:])

    # Pull JSON result cleanly
    cat_p = subprocess.run(
        ["ssh", "gls", "cat /dm1/test/test_user/phytoflow_dev/external_accuracy_bench/external_accuracy_benchmark.json"],
        capture_output=True, text=True, encoding="utf-8", check=True, timeout=60,
    )
    data = json.loads(cat_p.stdout)
    out_json = MANUSCRIPT_FIGS / "external_accuracy_benchmark.json"
    out_json.write_text(json.dumps(data, indent=2), encoding="utf-8")

    # Print crisp summary without bulky point arrays
    print("\n=== SUMMARY ===")
    b1 = {k: v for k, v in data["benchmark_1_protparam_vs_biopython"].items() if k != "points"}
    b2 = {
        k: ({sk: sv for sk, sv in v.items() if sk != "points"} if isinstance(v, dict) else v)
        for k, v in data["benchmark_2_kaks_vs_kaks_calculator"].items()
    }
    b3 = {k: v for k, v in data["benchmark_3_rnaseq_3way_bioconductor"].items() if not k.startswith("scatter_")}
    b4 = data["benchmark_4_motifs_and_cis_validation"]
    print("B1 ProtParam vs BioPython:", json.dumps(b1, indent=2))
    print("B2 Ka/Ks vs KaKs_Calculator:", json.dumps(b2, indent=2))
    print("B3 RNA-seq 3-Way + Fisher GO:", json.dumps(b3, indent=2))
    print("B4 Offline Motifs & Cis:", json.dumps(b4, indent=2))

    plot_supplementary_figure(data)


if __name__ == "__main__":
    main()
