# PhytoFlow signed plant co-expression analysis. Run inside the extracted kit:
# Rscript --vanilla fit.R
options(stringsAsFactors = FALSE, digits = 16, warn = 1, scipen = 3)
# Optional private Linux library used when packages are locally staged for the desktop.
private <- path.expand("~/.local/share/phytoflow/wgcna-jammy/usr/lib/R/site-library")
if (.Platform$OS.type == "unix" && dir.exists(private)) .libPaths(c(private, .libPaths()))
suppressPackageStartupMessages(library(WGCNA))
disableWGCNAThreads()
set.seed(137)
out <- "fit"
dir.create(out, showWarnings = FALSE)
stage <- function(msg) {
  if (file.exists("cancel")) stop("Cancelled")
  writeLines(msg, "progress.txt")
}
saveTable <- function(x, name) {
  write.table(x, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE,
              col.names = TRUE, na = "NA", fileEncoding = "UTF-8")
}
readInput <- function(name, types = "character") {
  read.delim(name, sep = "\t", check.names = FALSE, comment.char = "", quote = "",
             colClasses = types, na.strings = NULL, fileEncoding = "UTF-8", fill = FALSE)
}
pngPlot <- function(name, draw, w = 1800, h = 960) {
  if (!capabilities("png")) return(invisible(FALSE))
  png(file.path(out, paste0(name, ".png")), width = w, height = h, res = 155)
  on.exit(dev.off())
  force(draw)
}
stage("read")
cfg <- readInput("settings.tsv")
args <- setNames(cfg$value, cfg$key)
num <- function(k) as.numeric(args[[k]])
design <- readInput("traits.tsv")
expr <- readInput("expression.tsv", c("character", rep("numeric", nrow(design))))
stopifnot(identical(names(expr)[-1], design[[1]]), !anyDuplicated(expr[[1]]),
          !anyDuplicated(design[[1]]), nrow(design) >= 15, ncol(design) >= 2)
sampleIDs <- design[[1]]
traits <- data.frame(lapply(design[-1], as.numeric), check.names = FALSE)
names(traits) <- names(design)[-1]
stopifnot(all(is.finite(as.matrix(traits))), all(vapply(traits, sd, numeric(1)) > 0))
geneIDs <- expr[[1]]
mat <- as.matrix(expr[-1])
rm(expr)
stopifnot(all(is.finite(mat)))
# No phenotype or DE ranking is used to select network features.
if (args[["scale"]] == "counts") {
  lib <- colSums(mat)
  stopifnot(all(lib > 0), all(mat >= 0), all(mat == floor(mat)))
  mat <- sweep(mat, 2, lib / 1e6, "/")
  detected <- rowSums(mat >= 1) >= ceiling(0.2 * ncol(mat))
  mat <- log2(mat + 1)
} else {
  lib <- rep(NA_real_, ncol(mat))
  detected <- rep(TRUE, nrow(mat))
}
variances <- matrixStats::rowVars(mat)
usable <- which(detected & is.finite(variances) & variances > 0)
if (length(usable) < max(50, num("min_size") * 2)) stop("Too few variable genes after filtering")
retained <- head(usable[order(-variances[usable], usable)], num("max_genes"))
x <- t(mat[retained,,drop = FALSE])
ids <- geneIDs[retained]
status <- ifelse(!detected, "low_expression", ifelse(variances <= 0, "constant", "below_variance_rank"))
status[retained] <- "retained"
saveTable(data.frame(gene_id = geneIDs, variance = variances, decision = status), "filter.tsv")
rm(mat, variances)
colnames(x) <- paste0("g", seq_len(ncol(x)))
rownames(x) <- paste0("s", seq_len(nrow(x)))
rownames(traits) <- rownames(x)
qc <- goodSamplesGenes(x, verbose = 0)
if (!qc$allOK) stop("Sample/gene QC failed. Inspect the input and rerun.")
sampleDist <- dist(x)
sampleTree <- hclust(sampleDist, method = "average")
meanDist <- rowMeans(as.matrix(sampleDist)) * nrow(x) / (nrow(x) - 1)
saveTable(data.frame(sample = sampleIDs, library_size = lib, mean_distance = meanDist,
                     order = match(seq_along(sampleIDs), sampleTree$order)), "samples.tsv")
pngPlot("sample_tree", {
  par(mar = c(10, 4, 3, 1))
  plot(sampleTree, labels = sampleIDs, hang = -1, cex = min(0.75, 32/nrow(x)),
       main = "Sample QC  /  Euclidean distance", xlab = "", sub = "")
})
stage("power")
candidates <- sort(unique(c(1:10, seq(12, 30, 2), if (num("power") > 0) num("power"))))
sft <- pickSoftThreshold(x, powerVector = candidates, RsquaredCut = num("fit_cut"),
                         networkType = "signed", corFnc = WGCNA::cor, verbose = 0,
                         blockSize = min(500, ncol(x)))
fit <- sft$fitIndices
curve <- data.frame(power = fit[,1], R2 = fit[,2], slope = fit[,3], mean_k = fit[,5])
eligible <- which(is.finite(curve$R2) & curve$R2 >= num("fit_cut") & curve$slope < 0 & curve$mean_k >= 1)
if (num("power") > 0) {
  power <- num("power")
  rule <- "manual"
} else if (length(eligible)) {
  power <- candidates[eligible[1]]
  rule <- "first_eligible"
} else {
  # Explicit, flagged fallback for inspection; never claim the fit met the cutoff.
  power <- if (nrow(x) < 20) 18 else if (nrow(x) < 30) 16 else if (nrow(x) < 40) 14 else 12
  rule <- "exploratory_fallback"
}
curve$selected <- as.integer(curve$power == power)
saveTable(curve, "power.tsv")
stage("tom")
tom <- TOMsimilarityFromExpr(x, power = power, networkType = "signed", TOMType = "signed",
                             corType = "pearson", nThreads = 1, verbose = 0)
stopifnot(all(is.finite(tom)))
stage("modules")
diss <- 1 - tom
tree <- hclust(as.dist(diss), method = "average")
labels <- dynamicTreeCut::cutreeDynamic(dendro = tree, distM = diss, deepSplit = 2,
                                        pamRespectsDendro = FALSE, minClusterSize = num("min_size"), verbose = 0)
pre <- labels2colors(labels)
colors <- pre
if (length(setdiff(unique(pre), "grey")) > 1) {
  merged <- mergeCloseModules(x, pre, cutHeight = num("merge"), verbose = 0, trapErrors = FALSE)
  colors <- merged$colors
}
colors <- as.character(colors)
modules <- setdiff(sort(unique(colors)), "grey")
if (!length(modules)) stop("No assigned modules. Inspect sample QC, minimum module size and soft power.")
saveTable(data.frame(gene_id = ids, order = match(seq_along(ids), tree$order), initial = pre,
                     module = colors), "membership.tsv")
# Preserve exact hclust geometry so the desktop can draw real vector trees.
# A negative index refers to a leaf in input order. Positive indices are
# earlier merges in the same tree. Neither the topology nor heights are refit.
mergeRows <- function(tree, name) {
  data.frame(tree = name, left = tree$merge[, 1], right = tree$merge[, 2],
             height = tree$height)
}
saveTable(rbind(mergeRows(sampleTree, "samples"), mergeRows(tree, "genes")), "trees.tsv")
pngPlot("modules", {
  plotDendroAndColors(tree, cbind(pre, colors), c("Initial", "Merged"), dendroLabels = FALSE,
                      hang = 0.03, addGuide = TRUE, guideHang = 0.05, main = "Signed TOM  /  average linkage")
})
rm(diss)
stage("traits")
me <- moduleEigengenes(x, colors = colors, excludeGrey = TRUE, align = "along average",
                       impute = FALSE, trapErrors = FALSE)$eigengenes
me <- me[,paste0("ME", modules),drop = FALSE]
stopifnot(all(is.finite(as.matrix(me))))
saveTable(data.frame(sample = sampleIDs, me, check.names = FALSE), "eigengenes.tsv")
r <- stats::cor(as.matrix(me), as.matrix(traits))
s <- expand.grid(module = modules, trait = colnames(traits), stringsAsFactors = FALSE)
s$r <- as.vector(r)
s$pvalue <- corPvalueStudent(pmin(1,pmax(-1,s$r)), nrow(x))
s$padj <- p.adjust(s$pvalue, method = "BH")
s$n <- nrow(x)
saveTable(s, "associations.tsv")
gs <- as.vector(stats::cor(x, traits[[args[["target"]]]]))
mm <- rep(NA_real_, ncol(x))
kin <- rep(NA_real_, ncol(x))
for (k in seq_along(modules)) {
  idx <- which(colors == modules[k])
  mm[idx] <- as.vector(stats::cor(x[,idx,drop = FALSE], me[[k]]))
  kin[idx] <- rowSums(tom[idx,idx,drop = FALSE]) - diag(tom)[idx]
}
clip <- function(v) pmin(1,pmax(-1,v))
nodes <- data.frame(gene_id = ids, module = colors, GS = clip(gs), MM = clip(mm), within_TOM = kin)
nodes$GS_pvalue <- corPvalueStudent(nodes$GS, nrow(x))
nodes$GS_padj <- p.adjust(nodes$GS_pvalue, method = "BH")
nodes$candidate <- as.integer(!is.na(mm) & abs(nodes$GS) > num("hub") & abs(nodes$MM) > num("hub"))
stage("edges")
# Extract the same TOM used for module detection. Bound exported edges, never the fit.
pair <- which(upper.tri(tom) & tom >= num("weight") & tom > 0, arr.ind = TRUE)
nodes$passing_degree <- tabulate(c(pair), nbins = length(ids))
if (nrow(pair) > 0) {
  w <- tom[pair]
  priority <- order(-w, pair[,1], pair[,2], method = "radix")
  if (args[["edge_policy"]] == "coverage" && nrow(pair) > num("edge_limit")) {
    # Reserve each gene's strongest eligible edge. Ties are resolved by gene rank.
    # If the cap is smaller than the union, strongest reserved pairs take precedence.
    diag(tom) <- -1
    partner <- max.col(tom, ties.method = "first")
    from <- which(nodes$passing_degree > 0)
    key <- pmin(from, partner[from]) + ncol(tom) * pmax(from, partner[from])
    chosen <- (pair[,1] + ncol(tom) * pair[,2]) %in% key
    priority <- c(priority[chosen[priority]], priority[!chosen[priority]])
  }
  keep <- head(priority, num("edge_limit"))
  keep <- keep[order(-w[keep], pair[keep,1], pair[keep,2])]
  edges <- data.frame(Source = ids[pair[keep,1]], Target = ids[pair[keep,2]], Weight = w[keep])
} else edges <- data.frame(Source = character(), Target = character(), Weight = numeric())
nodes$exported_degree <- tabulate(match(c(edges$Source, edges$Target), ids), nbins = length(ids))
stopifnot(all(nodes$exported_degree <= nodes$passing_degree),
          sum(nodes$passing_degree) == 2 * nrow(pair), sum(nodes$exported_degree) == 2 * nrow(edges))
saveTable(nodes, "nodes.tsv")
saveTable(edges, "edges.tsv")
summary <- data.frame(samples = nrow(x), genes = length(geneIDs), usable = length(usable),
                      retained = ncol(x), power = power, rule = rule, modules = length(modules),
                      grey = sum(colors == "grey"), candidates = sum(nodes$candidate),
                      passing_edges = nrow(pair), exported_edges = nrow(edges),
                      passing_isolates = sum(nodes$passing_degree == 0), exported_isolates = sum(nodes$exported_degree == 0),
                      engine = as.character(packageVersion("WGCNA")), R = as.character(getRversion()))
saveTable(summary,"summary.tsv")
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
stage("complete")
