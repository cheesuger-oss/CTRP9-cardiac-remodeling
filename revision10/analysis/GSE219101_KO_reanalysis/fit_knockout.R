#!/usr/bin/env Rscript
# Run from the project root. Arguments are:
# counts <gene_counts.tsv[.gz]> <gene_mapping.tsv> <output_directory>, or
# kallisto <quant_paths.tsv> <tx2gene_symbols.tsv> <output_directory>.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4, args[1] %in% c("counts", "kallisto"))
out <- args[4]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
write_tsv <- function(x, file) {
    write.table(x, file.path(out, file), sep = "\t", row.names = FALSE, quote = FALSE)
}
read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)

series <- readLines(gzfile("data/raw/GSE219101_series_matrix.txt.gz"))
geo_values <- function(field, contains = NULL) {
    hits <- series[startsWith(series, paste0("!Sample_", field, "\t"))]
    if (!is.null(contains)) hits <- hits[grepl(contains, hits, fixed = TRUE)]
    stopifnot(length(hits) == 1)
    gsub('^"|"$', '', strsplit(hits, "\t", fixed = TRUE)[[1]][-1])
}
meta <- data.frame(gsm = geo_values("geo_accession"), title = geo_values("title"),
                   tissue = sub("^tissue: ", "", geo_values("characteristics_ch1", "tissue: ")),
                   genotype = sub("^genotype: ", "", geo_values("characteristics_ch1", "genotype: ")),
                   treatment = sub("^treatment: ", "", geo_values("characteristics_ch1", "treatment: ")),
                   experiment = sub(".*term=", "", geo_values("relation", "SRA: ")))
meta <- subset(meta, treatment == "high fat diet")
sids <- meta$gsm
stopifnot(identical(sids, paste0("GSM", 6771537:6771543)),
          identical(meta$genotype, rep(c("WT", "KO"), c(3,4))),
          all(meta$tissue == "Heart"), !anyDuplicated(meta$title))
runs <- read_tsv("analysis/GSE219101_KO_reanalysis/raw/runinfo_summary.tsv")
stopifnot(setequal(runs$LibraryName, sids), !anyDuplicated(runs$Run))
runs <- runs[match(sids, runs$LibraryName),]
stopifnot(identical(meta$experiment, runs$Experiment))
meta$run <- runs$Run
meta$reads <- runs$spots
meta$genotype <- factor(meta$genotype, levels = c("WT", "KO"))
rownames(meta) <- sids
ann <- read_tsv(args[3])
stopifnot(all(c("gene_id", "gene_symbol") %in% names(ann)))
targets <- c("C1qtnf9", "Col1a1", "Col1a2", "Col3a1")
if (args[1] == "counts") {
    tab <- read_tsv(args[2])
    stopifnot(names(tab)[1] == "gene_id", !anyDuplicated(tab$gene_id),
              setequal(names(tab)[-1], sids))
    mat <- as.matrix(tab[, sids])
    rownames(mat) <- tab$gene_id
    stopifnot(all(is.finite(mat)), all(mat >= 0), all(mat == round(mat)))
    dds <- DESeqDataSetFromMatrix(mat, meta, design = ~ genotype)
} else {
    library(tximport)
    paths <- read_tsv(args[2])
    stopifnot(setequal(sids, paths$gsm), !anyDuplicated(paths$gsm))
    files <- setNames(paths$path[match(sids, paths$gsm)], sids)
    txmap <- unique(ann[, c("transcript_id", "gene_id")])
    stopifnot(all(file.exists(files)), !anyDuplicated(txmap$transcript_id))
    txi <- tximport(files, type = "kallisto", tx2gene = txmap, countsFromAbundance = "no")
    dds <- DESeqDataSetFromTximport(txi, meta, design = ~ genotype)
}
gene_map <- unique(ann[, c("gene_id", "gene_symbol")])
gene_map <- gene_map[gene_map$gene_id %in% rownames(dds),]
focus <- gene_map[toupper(gene_map$gene_symbol) %in% toupper(targets),]
stopifnot(setequal(toupper(focus$gene_symbol), toupper(targets)), nrow(focus) == length(targets),
          !anyDuplicated(focus$gene_id))
ids <- setNames(focus$gene_id[match(toupper(targets), toupper(focus$gene_symbol))], targets)
meta$library_gene_counts <- colSums(counts(dds))
meta$genes_with_counts <- colSums(counts(dds) > 0)
ngenes <- nrow(dds)
dds <- dds[rowSums(counts(dds)) > 0,]
stopifnot(all(ids %in% rownames(dds)))
dds <- DESeq(dds, betaPrior = FALSE, minReplicatesForReplace = Inf)
res <- results(dds, contrast = c("genotype", "KO", "WT"), independentFiltering = FALSE,
               pAdjustMethod = "BH", alpha = 0.05)
full <- data.frame(gene_id = rownames(res), as.data.frame(res), check.names = FALSE)
full$gene_symbol <- gene_map$gene_symbol[match(full$gene_id, gene_map$gene_id)]
names(full)[names(full) == "padj"] <- "p_BH_genome"
ci_margin <- qnorm(0.975) * full$lfcSE
full$ci95_low <- full$log2FoldChange - ci_margin
full$ci95_high <- full$log2FoldChange + ci_margin
full$beta_converged <- mcols(dds)$betaConv
write_tsv(full, "genome_wide.tsv")
focal <- full[match(ids, full$gene_id),]
focal$gene_symbol <- targets
focal$p_Holm_collagens <- NA_real_
collagen <- focal$gene_symbol %in% targets[-1]
focal$p_Holm_collagens[collagen] <- p.adjust(focal$pvalue[collagen], method = "holm", n = 3)
focal$max_Cooks <- apply(assays(dds)[["cooks"]][ids, , drop = FALSE], 1, max)
focal$role <- c("manipulation check", rep("collagen outcome", 3))
write_tsv(focal, "four_genes.tsv")
norm <- counts(dds, normalized = TRUE)
samples <- do.call(rbind, lapply(targets, function(gene) {
    data.frame(gene_symbol = gene, gsm = sids, title = meta$title, genotype = meta$genotype,
               input_count = counts(dds)[ids[gene],sids], normalized_count = norm[ids[gene],sids])
}))
write_tsv(samples, "individual_mouse_expression.tsv")
if (!is.null(sizeFactors(dds))) meta$size_factor <- sizeFactors(dds)
write_tsv(meta, "sample_qc.tsv")
pca <- prcomp(t(log2(norm + 1)), center = TRUE, scale. = FALSE)
write_tsv(data.frame(gsm = sids, genotype = meta$genotype, pca$x[,1:2]), "sample_pca.tsv")
write_tsv(aggregate(normalized_count ~ gene_symbol + genotype, samples, mean), "group_means.tsv")
info <- c(paste("Input matrix/quantifications", normalizePath(args[2])), paste("Annotation", normalizePath(args[3])),
          paste("Input mode", args[1]), "Model ~ genotype. KO relative to WT. Each sample is one mouse.",
          "All seven libraries included. No count replacement. Default Cook's masking retained.",
          "Two-sided Wald P and unshrunk KO-minus-WT log2FC with nominal 95 percent Wald CI.",
          "Holm across the 3 collagen genes. BH across expressed genes; independent filtering off.",
          paste("Input genes:", ngenes, "nonzero:", nrow(dds), "finite P:", sum(is.finite(res$pvalue))),
          paste("Dispersion fit:", attr(dispersionFunction(dds), "fitType")),
          paste("Cook cutoff qf(.99,2,5):", qf(.99,2,5)),
          paste("PCA variance fractions:", paste(round((pca$sdev^2/sum(pca$sdev^2))[1:2],4),collapse=", ")),
          capture.output(sessionInfo()))
writeLines(info, file.path(out, "methods_session.txt"))
print(focal[,c("gene_symbol","log2FoldChange","ci95_low","ci95_high","pvalue","p_Holm_collagens","p_BH_genome")],row.names=FALSE)
