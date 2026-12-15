#!/usr/bin/env Rscript
# Run from the project root. Reuse the exact samples, tximport offsets and
# retained gene set of the existing full model; refit both reduced designs.
suppressPackageStartupMessages(library(DESeq2))
source_dir <- "analysis/new_figure_feasibility/gse345645_deseq2"
out <- "analysis/major_revision"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
full <- readRDS(file.path(source_dir, "GSE345645_DESeqDataSet.rds"))
txi <- readRDS(file.path(source_dir, "GSE345645_tximport.rds"))
meta <- as.data.frame(colData(full))
stopifnot(identical(colnames(txi$counts), rownames(meta)), nrow(meta) == 142L,
          identical(as.integer(table(meta$category)), c(29L, 78L, 35L)))
designs <- list(SV0 = ~ category,
                SV10 = reformulate(c("category", paste0("SV", 1:10))),
                SV21 = design(full))
write_tsv <- function(x, name) {
  write.table(x, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE)
}
diag <- lapply(names(designs), function(name) {
  x <- model.matrix(designs[[name]], meta)
  stopifnot(qr(x)$rank == ncol(x))
  data.frame(model = name, n = nrow(x), rank = qr(x)$rank, columns = ncol(x),
             residual_df = nrow(x) - ncol(x),
             condition_number = kappa(cbind(1, scale(x[, -1])), exact = TRUE))
})
write_tsv(do.call(rbind, diag), "sv_design.tsv")
sv <- paste0("SV", 1:21)
write_tsv(data.frame(sv = sv, category_r2 = vapply(sv, function(v) {
  summary(lm(reformulate("category", v), data = meta))$r.squared
}, numeric(1))), "sv_category_association.tsv")
contrasts <- list(c("pRV", "NF"), c("RVF", "NF"), c("RVF", "pRV"))
fits <- lapply(names(designs), function(name) {
  dds <- full
  if (name != "SV21") {
    dds <- DESeqDataSetFromTximport(txi, colData = meta, design = designs[[name]])
    dds <- estimateSizeFactors(dds)[rownames(full), ]
    stopifnot(isTRUE(all.equal(normalizationFactors(dds), normalizationFactors(full))))
    dds <- DESeq(dds, quiet = TRUE)
    if (any(mcols(dds)$betaConv %in% FALSE)) {
      dds <- nbinomWaldTest(dds, maxit = 1000, quiet = TRUE)
    }
  }
  stopifnot(isTRUE(mcols(dds)["C1QTNF9", "betaConv"]))
  rows <- lapply(contrasts, function(pair) {
    res <- results(dds, contrast = c("category", pair), alpha = 0.05)
    z <- res["C1QTNF9", ]
    data.frame(model = name, contrast = paste(pair, collapse = " vs "),
      log2FC = z$log2FoldChange, lower = z$log2FoldChange - qnorm(.975) * z$lfcSE,
      upper = z$log2FoldChange + qnorm(.975) * z$lfcSE, p = z$pvalue, BH = z$padj,
      genes_retained = nrow(dds), genes_with_BH = sum(!is.na(res$padj)))
  })
  rows <- do.call(rbind, rows)
  rows$holm_within_model <- p.adjust(rows$p, "holm")
  rows
})
fits <- do.call(rbind, fits)
fits$holm_across_audit <- p.adjust(fits$p, "holm")
write_tsv(fits, "GSE345645_sv_sensitivity.tsv")
writeLines(capture.output(sessionInfo()), file.path(out, "R_sessionInfo.txt"))
