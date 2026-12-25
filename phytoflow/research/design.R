# Fixed numeric interface. Run from the exported r/ folder with Rscript --vanilla design.R.
options(digits=17, warn=1, contrasts=c("contr.treatment","contr.poly"))
Sys.setenv(OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
method <- readLines("method.txt", warn=FALSE)
stopifnot(length(method)==1L, method %in% c("deseq2","limma_voom"))
packages <- if (method=="deseq2") "DESeq2" else c("limma","edgeR")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) {
    writeLines(missing, "missing.txt")
    quit(save="no", status=3)
}
read_matrix <- function(path) {
    as.matrix(read.table(path, sep="\t", header=FALSE, quote="", comment.char="",
                         colClasses="integer", check.names=FALSE))
}
write_tsv <- function(df, path) {
    write.table(df, path, quote=FALSE, row.names=FALSE, sep="\t", na="NA")
}
mat <- read_matrix("counts.tsv")
x <- read_matrix("design.tsv")
keep <- scan("retained.txt", what=integer(), quiet=TRUE)
stopifnot(ncol(mat)==nrow(x), ncol(x)>=3L, nrow(x)-ncol(x)>=2L,
          length(keep)>=2L, all(keep %in% seq_len(nrow(mat))), !anyDuplicated(keep),
          all(x %in% 0:1), all(x[,1]==1), all(mat>=0), all(colSums(mat)>0))
rownames(mat) <- sprintf("g%d",seq_len(nrow(mat)))
colnames(mat) <- sprintf("s%d",seq_len(ncol(mat)))
batch <- as.integer(1+x[,2:(ncol(x)-1),drop=FALSE] %*% seq_len(ncol(x)-2L))
samples <- data.frame(batch=factor(batch, levels=seq_len(ncol(x)-1)),
                      condition=factor(ifelse(x[,ncol(x)]==1,"T","C"),levels=c("C","T")),
                      row.names=colnames(mat))
model <- model.matrix(~ batch + condition, data=samples)
stopifnot(identical(dim(model),dim(x)), all(model==x), qr(model)$rank==ncol(x))
y <- mat[keep,,drop=FALSE]
j <- ncol(model)
warnings_seen <- character()
capture_notice <- function(w) {
    warnings_seen <<- c(warnings_seen, conditionMessage(w))
    invokeRestart("muffleWarning")
}
withCallingHandlers({
    if (method=="deseq2") {
        dds <- DESeq2::DESeqDataSetFromMatrix(y, samples, ~ batch + condition)
        dds <- DESeq2::DESeq(dds, test="Wald", sfType="ratio", fitType="parametric",
                             minReplicatesForReplace=Inf, parallel=FALSE, quiet=TRUE)
        stopifnot(tail(DESeq2::resultsNames(dds),1)=="condition_T_vs_C")
        res <- DESeq2::results(dds, name="condition_T_vs_C", independentFiltering=FALSE,
                               pAdjustMethod="BH", parallel=FALSE)
        stopifnot(identical(rownames(res),rownames(y)))
        effect <- res$log2FoldChange
        se <- res$lfcSE
        stat <- res$stat
        p <- res$pvalue
        df <- rep(NA_real_,length(p))
        factors <- DESeq2::sizeFactors(dds)
        fit_type <- attr(DESeq2::dispersionFunction(dds),"fitType")
        if (is.null(fit_type)) stop("missing dispersion fit")
    } else {
        dge <- edgeR::DGEList(counts=y, lib.size=colSums(mat))
        dge <- edgeR::calcNormFactors(dge, method="TMM")
        v <- limma::voom(dge, design=model, plot=FALSE)
        fit <- limma::eBayes(limma::lmFit(v,model))
        stopifnot(identical(rownames(fit$coefficients),rownames(y)))
        effect <- fit$coefficients[,j]
        se <- fit$stdev.unscaled[,j]*sqrt(fit$s2.post)
        stat <- fit$t[,j]
        p <- fit$p.value[,j]
        df <- fit$df.total
        factors <- dge$samples$norm.factors
        fit_type <- "voom"
    }
}, warning=capture_notice)
valid <- is.finite(effect) & is.finite(se) & se>0 & is.finite(stat) & is.finite(p)
if (method=="limma_voom") valid <- valid & is.finite(df) & df>0
adj <- rep(NA_real_,length(p))
adj[valid] <- p.adjust(p[valid],method="BH")
out <- data.frame(index=keep, tested=as.integer(valid), effect=effect, se=se,
                  stat=stat, p=p, padj=adj, df=df)
out[!valid,3:8] <- NA_real_
write_tsv(out,"fit.tsv")
write_tsv(data.frame(index=seq_along(factors),factor=as.numeric(factors)), "factors.tsv")
loaded <- sort(loadedNamespaces())
versions <- vapply(loaded, function(k) as.character(packageVersion(k)), character(1))
write_tsv(data.frame(package=c("R",loaded),version=c(as.character(getRversion()),versions)), "versions.tsv")
writeLines(c(method, fit_type, as.character(length(warnings_seen))),"finish.txt")
if (length(warnings_seen)) writeLines(unique(warnings_seen), "warnings.txt")
