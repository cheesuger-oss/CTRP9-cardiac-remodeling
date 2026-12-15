#!/usr/bin/env Rscript

# Source-compatible reanalysis of GSE345645 adult human RV bulk RNA-seq.
#
# Inputs:
#   analysis/new_figure_feasibility/GSE345645_kallisto/*.h5
#   analysis/new_figure_feasibility/GSE345645_transcript_to_gene.csv.gz
#   analysis/new_figure_feasibility/GSE345645_surrogate_variables.csv.gz
#   analysis/new_figure_feasibility/GSE345645_series_matrix.txt.gz
#
# Model: tximport Kallisto gene-level estimates; DESeq2 design
# ~ category + SV1 + ... + SV21; source-study expression filter of normalized
# count >= 5 in at least 3 donors; ashr shrinkage for three prespecified
# contrasts. BH adjustment is transcriptome-wide within each contrast. Holm
# adjustment is additionally applied to the three focused C1QTNF9 tests.

suppressPackageStartupMessages({
  library(DESeq2)
  library(tximport)
  library(ashr)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1L) normalizePath(args[[1L]]) else normalizePath(".")
work <- file.path(root, "analysis", "new_figure_feasibility")
out <- file.path(work, "gse345645_deseq2")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

required <- c(
  file.path(work, "GSE345645_transcript_to_gene.csv.gz"),
  file.path(work, "GSE345645_surrogate_variables.csv.gz"),
  file.path(work, "GSE345645_series_matrix.txt.gz")
)
stopifnot(all(file.exists(required)))

files <- sort(list.files(
  file.path(work, "GSE345645_kallisto"),
  pattern = "_abundance[.]h5$", full.names = TRUE
))
if (length(files) != 142L) stop("Expected 142 Kallisto H5 files; found ", length(files))
sample_id <- sub(".*_(P[0-9]+)_abundance[.]h5$", "\\1", files)
if (anyDuplicated(sample_id) || any(sample_id == files)) stop("Could not uniquely parse sample IDs")
names(files) <- sample_id

txmap <- read.csv(required[[1L]], check.names = FALSE, stringsAsFactors = FALSE)
tx2gene <- unique(txmap[
  nzchar(txmap$ensembl_transcript_id_version) & nzchar(txmap$external_gene_name),
  c("ensembl_transcript_id_version", "external_gene_name")
])
colnames(tx2gene) <- c("TXNAME", "GENEID")

title_line <- grep("^!Sample_title", readLines(gzfile(required[[3L]])), value = TRUE)
if (length(title_line) != 1L) stop("Could not uniquely find !Sample_title")
titles <- strsplit(title_line, "\t", fixed = TRUE)[[1L]][-1L]
titles <- gsub('^"|"$', "", titles)
meta <- data.frame(
  title = titles,
  sample_name = sub("^RV_(P[0-9]+)_(NF|pRV|RVF)$", "\\1", titles),
  category = sub("^RV_(P[0-9]+)_(NF|pRV|RVF)$", "\\2", titles),
  stringsAsFactors = FALSE
)
if (any(!meta$category %in% c("NF", "pRV", "RVF"))) stop("Unparsed sample title")

sv <- read.csv(required[[2L]], check.names = FALSE, stringsAsFactors = FALSE)
meta <- merge(meta, sv, by = "sample_name", all = FALSE, sort = FALSE)
meta <- meta[match(sample_id, meta$sample_name), , drop = FALSE]
if (nrow(meta) != 142L || anyNA(meta$category)) stop("Metadata/H5 mismatch")
rownames(meta) <- meta$sample_name
meta$category <- factor(meta$category, levels = c("NF", "pRV", "RVF"))

txi_cache <- file.path(out, "GSE345645_tximport.rds")
if (file.exists(txi_cache)) {
  message("Loading cached tximport object")
  txi <- readRDS(txi_cache)
} else {
  # GEO prefixes each H5 with GSM/sample identifiers.  tximport's automatic
  # Kallisto H5 detector expects the literal basename `abundance.h5`, so supply
  # its own H5 reader explicitly rather than allowing a text-reader fallback.
  txi <- tximport(
    files, type = "kallisto", txOut = FALSE, tx2gene = tx2gene,
    importer = tximport:::read_kallisto_h5
  )
  saveRDS(txi, txi_cache, compress = "xz")
}
stopifnot(identical(colnames(txi$counts), rownames(meta)))

design_formula <- as.formula(paste("~ category +", paste0("SV", 1:21, collapse = " + ")))
fitted_cache <- file.path(out, "GSE345645_DESeqDataSet.rds")
if (file.exists(fitted_cache)) {
  message("Loading cached fitted DESeqDataSet")
  dds <- readRDS(fitted_cache)
} else {
  dds <- DESeqDataSetFromTximport(txi, colData = meta, design = design_formula)
  dds <- estimateSizeFactors(dds)
  keep <- rowSums(counts(dds, normalized = TRUE) >= 5) >= 3
  dds <- dds[keep, ]
  message("Retained ", sum(keep), " genes after source-study filter")
  if (!"C1QTNF9" %in% rownames(dds)) stop("C1QTNF9 was not retained")
  dds <- DESeq(dds, quiet = FALSE)
  saveRDS(dds, fitted_cache, compress = "xz")
}

failed <- which(!mcols(dds)$betaConv)
if (length(failed)) {
  message(length(failed), " genes failed default beta convergence; rerunning Wald fit with maxit=1000")
  dds <- nbinomWaldTest(dds, maxit = 1000, quiet = FALSE)
  failed_after <- sum(!mcols(dds)$betaConv)
  message(failed_after, " genes remain non-converged after maxit=1000")
  saveRDS(dds, fitted_cache, compress = "xz")
}

contrast_spec <- data.frame(
  contrast = c("pRV vs NF", "RVF vs NF", "RVF vs pRV"),
  numerator = c("pRV", "RVF", "RVF"),
  denominator = c("NF", "NF", "pRV"),
  stringsAsFactors = FALSE
)

focused <- vector("list", nrow(contrast_spec))
for (i in seq_len(nrow(contrast_spec))) {
  cs <- contrast_spec[i, ]
  ctr <- c("category", cs$numerator, cs$denominator)
  mle <- results(dds, contrast = ctr, alpha = 0.05)
  shr <- lfcShrink(dds, contrast = ctr, res = mle, type = "ashr")

  full <- data.frame(
    gene = rownames(mle),
    baseMean = mle$baseMean,
    log2FoldChange_mle = mle$log2FoldChange,
    lfcSE_mle = mle$lfcSE,
    stat = mle$stat,
    pvalue = mle$pvalue,
    padj_BH = mle$padj,
    log2FoldChange_ashr = shr$log2FoldChange,
    lfcSE_ashr = shr$lfcSE,
    contrast = cs$contrast,
    stringsAsFactors = FALSE
  )
  write.table(
    full, file.path(out, paste0("GSE345645_", gsub(" ", "_", cs$contrast), "_full.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  z <- full[full$gene == "C1QTNF9", , drop = FALSE]
  z$ci95_low_mle <- z$log2FoldChange_mle - qnorm(0.975) * z$lfcSE_mle
  z$ci95_high_mle <- z$log2FoldChange_mle + qnorm(0.975) * z$lfcSE_mle
  focused[[i]] <- z
}
focused <- do.call(rbind, focused)
focused$focused_holm_p <- p.adjust(focused$pvalue, method = "holm")
focused$focused_bh_p <- p.adjust(focused$pvalue, method = "BH")
focused <- focused[, c(
  "gene", "contrast", "baseMean", "log2FoldChange_ashr", "lfcSE_ashr",
  "log2FoldChange_mle", "lfcSE_mle", "ci95_low_mle", "ci95_high_mle",
  "stat", "pvalue", "padj_BH", "focused_holm_p", "focused_bh_p"
)]
write.table(focused, file.path(out, "GSE345645_C1QTNF9_contrasts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

norm <- counts(dds, normalized = TRUE)["C1QTNF9", ]
vsd <- vst(dds, blind = FALSE)
sample_out <- data.frame(
  sample_name = rownames(meta), category = meta$category,
  normalized_count = as.numeric(norm[rownames(meta)]),
  log2_normalized_count_plus_0.5 = log2(as.numeric(norm[rownames(meta)]) + 0.5),
  vst_expression = as.numeric(assay(vsd)["C1QTNF9", rownames(meta)]),
  stringsAsFactors = FALSE
)
write.table(sample_out, file.path(out, "GSE345645_C1QTNF9_donor_expression.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(as.data.frame(colData(dds)), file.path(out, "GSE345645_coldata.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)
saveRDS(dds, fitted_cache, compress = "xz")

writeLines(capture.output(sessionInfo()), file.path(out, "R_sessionInfo.txt"))
writeLines(c(
  paste("Kallisto H5 files:", file.path(work, "GSE345645_kallisto", "*_abundance.h5")),
  paste("tx2gene:", required[[1L]]),
  paste("surrogate variables:", required[[2L]]),
  paste("series matrix metadata:", required[[3L]]),
  paste("design:", deparse(design_formula)),
  "filter: normalized count >= 5 in at least 3 donors",
  paste("non-converged beta fits after maxit=1000:", sum(!mcols(dds)$betaConv)),
  "multiple testing: transcriptome-wide BH per contrast; focused Holm across 3 C1QTNF9 contrasts"
), file.path(out, "METHODS_AND_INPUTS.txt"))

print(focused)

