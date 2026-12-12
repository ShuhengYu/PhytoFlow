# Read-only audit of the nine archived Sprint B count matrices.
# Run with Rscript --vanilla full_precision.R <jobs directory or sprint_b_revalidation root>
# This reproduces the original (mixed-unit) filters solely to isolate rounding.
suppressPackageStartupMessages({
  library(edgeR)
  library(DESeq2)
})
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[1] else "."
options(digits = 11)
db <- list()
for (j in c("7c7a66","c7b73b","ed41a2","e75a3e","3441a0","4299cd","0ab05e","4cf09a","4bd7d6")) {
  folder <- paste0("pf_20261212_*_", j)
  p <- Sys.glob(file.path(root, c("", "jobs_store*/jobs"), folder, "results"))
  if (length(p) != 1) stop("Expected one results directory for ", j)
  counts <- read.delim(file.path(p, "counts_matrix.tsv"), row.names = 1, check.names = FALSE)
  original <- read.delim(file.path(p, "deg_results.tsv"), row.names = 1, check.names = FALSE)
  if (j %in% c("7c7a66","c7b73b","ed41a2")) {
    groups <- c("BL3F3_KK", "BL3F3_CC")
    treatment <- grepl("^BL3F3_CC_", colnames(counts))
  } else if (j %in% c("e75a3e","3441a0","4299cd")) {
    groups <- c("WT_25d", "WT_45d")
    treatment <- grepl("^WT_45d_", colnames(counts))
  } else {
    groups <- c("T_0h", "T_24h")
    treatment <- grepl("^T24-", colnames(counts))
  }
  stopifnot(sum(treatment) == ncol(counts)/2, setequal(rownames(counts), rownames(original)))
  g <- factor(ifelse(treatment, groups[2], groups[1]), levels = groups)
  if (j %in% c("ed41a2","0ab05e","3441a0")) {
    design <- model.matrix(~g)
    y <- DGEList(counts = counts, group = g)
    y <- calcNormFactors(y)
    y <- estimateDisp(y, design)
    fit <- glmQLFTest(glmQLFit(y, design), coef = 2)
    e <- topTags(fit, n = Inf, sort.by = "none")$table
    lfc <- e$logFC
    q <- e$FDR
    bm <- rowMeans(cpm(y))
  } else {
    meta <- data.frame(condition = g, row.names = colnames(counts))
    dds <- DESeqDataSetFromMatrix(countData = as.matrix(counts), colData = meta, design = ~condition)
    dds <- DESeq(dds, quiet = TRUE)
    e <- results(dds, contrast = c("condition", rev(groups)), alpha = 0.05)
    lfc <- e$log2FoldChange
    q <- e$padj
    bm <- e$baseMean
  }
  d <- original[rownames(e), ]
  sig <- !is.na(q) & q < 0.05 & abs(lfc) >= 1
  reported <- !is.na(d$padj) & d$padj < 0.05 & abs(d$log2FoldChange) >= 1
  cat(j, "raw", sum(sig), "reported", sum(reported), "changed", sum(sig != reported),
      "maxLFCerr", max(abs(lfc - d$log2FoldChange), na.rm = TRUE),
      "maxQerr", max(abs(q - d$padj), na.rm = TRUE), "\n")
  db[[j]] <- data.frame(lfc = lfc, padj = q, bm = bm, sig = sig, row.names = rownames(e))
  if (any(sig != reported)) print(db[[j]][sig != reported, , drop = FALSE])
}
comparisons <- list(c("4cf09a","4bd7d6"), c("4cf09a","0ab05e"), c("7c7a66","c7b73b"),
                    c("7c7a66","ed41a2"), c("e75a3e","3441a0"), c("e75a3e","4299cd"))
cat("pair  n_corr  shared_global  Jaccard  r  rho  shared_in_corr  opposite_shared\n")
for (i in comparisons) {
  x <- db[[i[1]]]
  y <- db[[i[2]]][rownames(x), ]
  ok <- is.finite(x$lfc) & is.finite(y$lfc) & (i[1] == "e75a3e" | (x$bm >= 10 & y$bm >= 10))
  shared <- x$sig & y$sig
  cat(i, sum(ok), sum(shared), sum(shared)/sum(x$sig | y$sig), cor(x$lfc[ok], y$lfc[ok]),
      cor(x$lfc[ok], y$lfc[ok], method = "spearman"), sum(shared & ok),
      sum(shared & x$lfc * y$lfc < 0), "\n")
}
