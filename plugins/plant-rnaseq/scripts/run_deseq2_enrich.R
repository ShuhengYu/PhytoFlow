#!/usr/bin/env Rscript
# PhytoFlow Remote R Engine: DESeq2 / edgeR Differential Expression + Non-Model Plant GO/KEGG Enrichment
# Hardened statistical semantics:
# - Strict contrast & sample validation (never silently switches groups or drops missing samples)
# - Strict DE method dispatch (no silent edgeR -> DESeq2 fallback)
# - Preserves DESeq2 NA padj/pvalue/log2FC from independent filtering / Cook's outlier filtering
# - Full-universe BH FDR across ALL eligible GO/KEGG terms (including k == 0 terms with p = 1.0)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 10) {
  stop("Usage: run_deseq2_enrich.R counts.tsv sample_sheet.csv ctrl trt method lfc padj annot.tsv deg_out.tsv enrich_out.tsv")
}

counts_path <- args[1]
sample_sheet_path <- args[2]
ctrl_group <- args[3]
trt_group <- args[4]
de_method <- tolower(args[5])
lfc_cut <- as.numeric(args[6])
padj_cut <- as.numeric(args[7])
annot_path <- args[8]
deg_out <- args[9]
enrich_out <- args[10]

# Read counts matrix
counts_df <- read.delim(counts_path, check.names = FALSE, stringsAsFactors = FALSE)
gene_ids <- as.character(counts_df[[1]])
count_mat <- as.matrix(counts_df[, -1, drop = FALSE])
rownames(count_mat) <- gene_ids
storage.mode(count_mat) <- "numeric"
if (any(is.na(count_mat)) || any(count_mat < 0)) {
  stop("Count matrix contains NA or negative values.")
}
count_mat <- round(count_mat)

# Read sample sheet (auto-detect comma vs tab)
first_line <- readLines(sample_sheet_path, n = 1)
sep_char <- if (grepl("\t", first_line)) "\t" else ","
meta <- read.table(sample_sheet_path, header = TRUE, sep = sep_char, stringsAsFactors = FALSE, check.names = FALSE)
colnames(meta) <- tolower(trimws(colnames(meta)))
if (!all(c("sample", "condition") %in% colnames(meta))) {
  stop("Sample sheet must contain 'sample' and 'condition' columns.")
}
meta$sample <- trimws(as.character(meta$sample))
meta$condition <- trimws(as.character(meta$condition))
meta <- meta[nzchar(meta$sample), , drop = FALSE]

# Strict contrast check — NEVER silently switch misspelled group names
avail_groups <- unique(meta$condition)
if (!(ctrl_group %in% avail_groups && trt_group %in% avail_groups)) {
  stop(sprintf(
    "Requested contrast '%s' vs '%s' not found in sample sheet. Available groups: %s",
    trt_group, ctrl_group, paste(avail_groups, collapse = ", ")
  ))
}
keep_idx <- meta$condition %in% c(ctrl_group, trt_group)
meta <- meta[keep_idx, , drop = FALSE]

# Strict sample consistency check between sample sheet and count matrix
missing_in_counts <- setdiff(meta$sample, colnames(count_mat))
if (length(missing_in_counts) > 0) {
  stop(sprintf(
    "Sample sheet samples missing from count matrix: %s",
    paste(missing_in_counts, collapse = ", ")
  ))
}
count_mat <- count_mat[, meta$sample, drop = FALSE]
meta$condition <- factor(meta$condition, levels = c(ctrl_group, trt_group))

n_ctrl <- sum(meta$condition == ctrl_group)
n_trt <- sum(meta$condition == trt_group)

res_df <- NULL
if (n_ctrl < 2 || n_trt < 2) {
  # Unidentifiable within-group dispersion without biological replicates -> descriptive log2FC only, NA p/padj
  lib_sizes <- colSums(count_mat)
  cpm_mat <- sweep(count_mat, 2, pmax(lib_sizes, 1) / 1e6, FUN = "/")
  c_mean <- rowMeans(cpm_mat[, meta$condition == ctrl_group, drop = FALSE])
  t_mean <- rowMeans(cpm_mat[, meta$condition == trt_group, drop = FALSE])
  b_mean <- rowMeans(cpm_mat)
  lfc_desc <- log2((t_mean + 0.5) / (c_mean + 0.5))
  res_df <- data.frame(
    gene_id = rownames(count_mat),
    baseMean = round(b_mean, 3),
    control_mean = round(c_mean, 3),
    treatment_mean = round(t_mean, 3),
    log2FoldChange = round(lfc_desc, 4),
    stat = NA_real_,
    pvalue = NA_real_,
    padj = NA_real_,
    de_status = ifelse(rowSums(count_mat) == 0, "all_zero", "no_replicates"),
    stringsAsFactors = FALSE
  )
} else if (de_method == "edger") {
  if (!requireNamespace("edgeR", quietly = TRUE)) {
    stop("Requested de_method='edger', but Bioconductor package 'edgeR' is not installed. Refusing silent fallback to DESeq2.")
  }
  suppressPackageStartupMessages(library(edgeR))
  y <- DGEList(counts = count_mat, group = meta$condition)
  y <- calcNormFactors(y)
  design <- model.matrix(~ condition, data = meta)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  qlf <- glmQLFTest(fit, coef = 2)
  tab <- topTags(qlf, n = nrow(count_mat), sort.by = "none")$table
  norm_cpm <- cpm(y)
  all_zero <- rowSums(count_mat[rownames(tab), , drop = FALSE]) == 0
  res_df <- data.frame(
    gene_id = rownames(tab),
    baseMean = round(rowMeans(norm_cpm[rownames(tab), , drop = FALSE]), 3),
    control_mean = round(rowMeans(norm_cpm[rownames(tab), meta$condition == ctrl_group, drop = FALSE]), 3),
    treatment_mean = round(rowMeans(norm_cpm[rownames(tab), meta$condition == trt_group, drop = FALSE]), 3),
    log2FoldChange = ifelse(all_zero, NA_real_, round(tab$logFC, 4)),
    stat = ifelse(all_zero, NA_real_, round(tab$F, 4)),
    pvalue = ifelse(all_zero, NA_real_, tab$PValue),
    padj = ifelse(all_zero, NA_real_, tab$FDR),
    de_status = ifelse(all_zero, "all_zero", "ok"),
    stringsAsFactors = FALSE
  )
} else if (de_method == "deseq2") {
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop("Requested de_method='deseq2', but Bioconductor package 'DESeq2' is not installed.")
  }
  suppressPackageStartupMessages(library(DESeq2))
  dds <- DESeqDataSetFromMatrix(countData = count_mat, colData = meta, design = ~ condition)
  # Only allow gene-wise dispersion fallback on tiny synthetic demo genomes (< 200 genes)
  if (nrow(count_mat) < 200) {
    dds <- tryCatch(
      DESeq(dds, quiet = TRUE),
      error = function(e) {
        dds2 <- estimateSizeFactors(dds)
        dds2 <- estimateDispersionsGeneEst(dds2)
        dispersions(dds2) <- mcols(dds2)$dispGeneEst
        nbinomWaldTest(dds2)
      }
    )
  } else {
    dds <- DESeq(dds, quiet = TRUE)
  }
  res <- results(dds, contrast = c("condition", trt_group, ctrl_group), alpha = padj_cut)
  norm_cnt <- counts(dds, normalized = TRUE)
  all_zero <- rowSums(count_mat[rownames(res), , drop = FALSE]) == 0
  st_label <- ifelse(
    all_zero, "all_zero",
    ifelse(is.na(res$pvalue), "cooks_outlier_or_untested",
           ifelse(is.na(res$padj), "independent_filtered", "ok"))
  )
  # Strictly preserve NA values from DESeq2 (no synthetic p=1 or BH backfill!)
  res_df <- data.frame(
    gene_id = rownames(res),
    baseMean = round(res$baseMean, 3),
    control_mean = round(rowMeans(norm_cnt[rownames(res), meta$condition == ctrl_group, drop = FALSE]), 3),
    treatment_mean = round(rowMeans(norm_cnt[rownames(res), meta$condition == trt_group, drop = FALSE]), 3),
    log2FoldChange = ifelse(is.na(res$log2FoldChange), NA_real_, round(res$log2FoldChange, 4)),
    stat = ifelse(is.na(res$stat), NA_real_, round(res$stat, 4)),
    pvalue = res$pvalue,
    padj = res$padj,
    de_status = st_label,
    stringsAsFactors = FALSE
  )
} else {
  stop(sprintf("Unsupported de_method '%s'. Supported R methods: 'deseq2', 'edger'.", de_method))
}

res_df <- res_df[order(res_df$padj, res_df$pvalue, na.last = TRUE), , drop = FALSE]
write.table(res_df, file = deg_out, sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# Non-model plant GO/KEGG hypergeometric enrichment (exact phyper + FULL-UNIVERSE BH FDR)
enrich_cols <- c(
  "ontology", "term_id", "term_name", "count", "bg_count",
  "M", "N", "expected", "fold_enrichment", "rich_factor",
  "eligible_terms_tested", "pvalue", "padj", "genes"
)
enrich_df <- as.data.frame(matrix(ncol = length(enrich_cols), nrow = 0))
colnames(enrich_df) <- enrich_cols

valid_sig <- !is.na(res_df$padj) & !is.na(res_df$log2FoldChange) & (res_df$padj < padj_cut) & (abs(res_df$log2FoldChange) >= lfc_cut)
deg_genes <- res_df$gene_id[valid_sig]
bg_genes <- res_df$gene_id

if (annot_path != "NONE" && file.exists(annot_path) && length(deg_genes) > 0) {
  a_first <- readLines(annot_path, n = 1)
  a_sep <- if (grepl("\t", a_first)) "\t" else ","
  annot <- read.table(annot_path, header = TRUE, sep = a_sep, quote = "", comment.char = "", stringsAsFactors = FALSE)
  if (ncol(annot) >= 3) {
    colnames(annot)[1:3] <- c("gene_id", "term_id", "term_name")
    if (ncol(annot) >= 4) {
      colnames(annot)[4] <- "ontology"
    } else {
      annot$ontology <- ifelse(grepl("^(ko|map)", annot$term_id, ignore.case = TRUE), "KEGG", "GO")
    }
    annot <- annot[annot$gene_id %in% bg_genes, , drop = FALSE]
    annot <- unique(annot[, c("gene_id", "term_id", "term_name", "ontology")])
    root_terms <- c("GO:0008150", "GO:0003674", "GO:0005575")
    annot <- annot[!(annot$term_id %in% root_terms), , drop = FALSE]

    term_genes_list <- split(annot$gene_id, annot$term_id)
    term_meta <- annot[!duplicated(annot$term_id), c("term_id", "term_name", "ontology"), drop = FALSE]
    rownames(term_meta) <- term_meta$term_id

    M <- length(unique(bg_genes))
    N <- length(unique(deg_genes))
    deg_set <- unique(deg_genes)
    min_bg <- if (M >= 5000) 5 else 1
    max_bg <- if (M >= 5000) 1500 else M

    # Collect ALL eligible terms (including k == 0 with p = 1.0) so BH m equals the full eligible family!
    all_rows <- list()
    for (tid in names(term_genes_list)) {
      gset <- unique(term_genes_list[[tid]])
      K <- length(gset)
      if (K < min_bg || K > max_bg) next
      hits <- intersect(deg_set, gset)
      k <- length(hits)
      pv <- if (k > 0) phyper(k - 1, K, M - K, N, lower.tail = FALSE) else 1.0
      exp_n <- (N * K) / max(1, M)
      fe <- if (exp_n > 0) k / exp_n else 0.0
      all_rows[[length(all_rows) + 1]] <- data.frame(
        ontology = term_meta[tid, "ontology"],
        term_id = tid,
        term_name = term_meta[tid, "term_name"],
        count = k,
        bg_count = K,
        M = M,
        N = N,
        expected = round(exp_n, 4),
        fold_enrichment = round(fe, 4),
        rich_factor = round(k / max(1, K), 4),
        eligible_terms_tested = 0L,
        pvalue = pv,
        padj = 1.0,
        genes = paste(sort(hits), collapse = ";"),
        stringsAsFactors = FALSE
      )
    }
    if (length(all_rows) > 0) {
      all_df <- do.call(rbind, all_rows)
      all_df$eligible_terms_tested <- nrow(all_df)
      all_df$padj <- p.adjust(all_df$pvalue, method = "BH")
      hit_df <- all_df[all_df$count > 0, , drop = FALSE]
      if (nrow(hit_df) > 0) {
        enrich_df <- hit_df[order(hit_df$padj, hit_df$pvalue, -hit_df$count), , drop = FALSE]
      }
    }
  }
}

write.table(enrich_df, file = enrich_out, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cat(sprintf("PhytoFlow R completed: %d genes tested, %d DEGs, %d hit enriched terms.\n", nrow(res_df), length(deg_genes), nrow(enrich_df)))
