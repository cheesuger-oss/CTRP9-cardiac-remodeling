#!/usr/bin/env Rscript
# From the project root: Rscript --vanilla analysis/major_revision/tof09_sensitivity/verify.R
# In the standalone source attachment: Rscript --vanilla verify.R .
# The full-project check rebuilds the reference map directly from TargetScan 7.2.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Pass the project root or the extracted sensitivity folder.")
root <- normalizePath(if (length(args)) args[1L] else ".")
full_project <- file.exists(file.path(root, "analysis", "GSE36761_RV_only_limma.tsv"))
read_tsv <- function(file, ...) {
    read.delim(file, check.names = FALSE, stringsAsFactors = FALSE,
               quote = "", comment.char = "", na.strings = c("NA", ""), ...)
}
read_expression <- function(path) as.matrix(read_tsv(path, row.names = 1L))
if (full_project) {
    outputs <- file.path(root, "analysis", "major_revision", "tof09_sensitivity")
    inputs <- file.path(root, "data", "processed")
    mir <- read_expression(file.path(inputs, "GSE36759_mirna_log2_matrix.tsv"))
    mrna <- read_expression(file.path(inputs, "GSE36761_log2_matrix.tsv"))
    limma <- read_tsv(file.path(root, "analysis", "GSE36761_RV_only_limma.tsv"))
    targets <- limma[limma$adj.P.Val < 0.05, c("gene", "logFC")]
    stopifnot(nrow(targets) == 869L)
    archive <- file.path(root, "analysis", "TargetScanHuman_7.2_default_context_predictions.zip")
    member <- "Predicted_Targets_Context_Scores.default_predictions.txt"
    # Only the gene symbol and mature miRNA columns are needed to define distinct pairs.
    classes <- rep("NULL", 12L)
    classes[c(2L, 5L)] <- "character"
    sites <- read_tsv(unz(archive, member), colClasses = classes)
    stopifnot(identical(names(sites), c("Gene Symbol", "miRNA")))
    names(sites)[1L] <- "target"
    available <- sites$target %in% targets$gene & sites$miRNA %in% rownames(mir)
    candidates <- unique(sites[available, c("miRNA", "target")])
} else {
    outputs <- root
    inputs <- file.path(root, "extracts")
    mir <- read_expression(file.path(inputs, "GSE36759_mirna_log2_matrix.tsv"))
    mrna <- read_expression(file.path(inputs, "GSE36761_RV_target_expression.tsv"))
    targets <- read_tsv(file.path(inputs, "GSE36761_RV_target_logFC.tsv"))
    candidates <- read_tsv(file.path(inputs, "TargetScan_pairs.tsv"))[, c("miRNA", "target")]
}
saved_mir <- read_tsv(file.path(outputs, "mirna_comparison.tsv"))
saved_pairs <- read_tsv(file.path(outputs, "candidate_pair_comparison.tsv"))
stopifnot(nrow(mir) == 626L, !anyDuplicated(rownames(mir)), !anyDuplicated(rownames(mrna)),
          !anyDuplicated(targets$gene), !anyDuplicated(candidates), !anyDuplicated(saved_mir$miRNA),
          !anyDuplicated(saved_pairs[c("miRNA", "target")]),
          setequal(rownames(mir), saved_mir$miRNA),
          all(candidates$target %in% targets$gene), all(candidates$target %in% rownames(mrna)),
          all(candidates$miRNA %in% rownames(mir)))
gene_fc <- setNames(targets$logFC, targets$gene)
key <- function(tbl) paste(tbl$miRNA, tbl$target, sep = "::")
all_cases <- sprintf("TOF-%02d", seq_len(22L))
controls <- sprintf("NH-%02d", c(2L, 4L, 6L, 8L))
compare_numeric <- function(computed, table, branch) {
    expected <- as.matrix(table[, paste0(colnames(computed), "_", branch), drop = FALSE])
    error <- max(abs(computed - expected))
    if (!is.finite(error) || error >= 1e-9) stop("Numeric comparison failed for ", branch, ": ", error)
    error
}
run_branch <- function(branch, cases) {
    people <- c(cases, controls)
    stopifnot(all(people %in% colnames(mir)), all(people %in% colnames(mrna)))
    mir_stats <- t(vapply(saved_mir$miRNA, function(id) {
        fit <- t.test(mir[id, cases], mir[id, controls], var.equal = FALSE)
        c(log2FC = unname(fit$estimate[1L] - fit$estimate[2L]),
          CI_low = fit$conf.int[1L], CI_high = fit$conf.int[2L], PValue = fit$p.value)
    }, numeric(4L)))
    mir_stats <- cbind(mir_stats, BH_FDR = p.adjust(mir_stats[, "PValue"], method = "BH"))
    mir_error <- compare_numeric(mir_stats, saved_mir, branch)
    hits <- rownames(mir_stats)[mir_stats[, "BH_FDR"] < 0.05]
    pairs <- candidates[candidates$miRNA %in% hits, , drop = FALSE]
    stored <- saved_pairs[!is.na(saved_pairs[[paste0("pearson_r_", branch)]]), ]
    stopifnot(setequal(key(pairs), key(stored)))
    pairs <- pairs[match(key(stored), key(pairs)), , drop = FALSE]
    cor_stats <- t(vapply(seq_len(nrow(pairs)), function(i) {
        fit <- cor.test(mir[pairs$miRNA[i], people], mrna[pairs$target[i], people], method = "pearson")
        c(pearson_r = unname(fit$estimate), CI_low = fit$conf.int[1L],
          CI_high = fit$conf.int[2L], PValue = fit$p.value)
    }, numeric(4L)))
    cor_stats <- cbind(cor_stats, BH_FDR = p.adjust(cor_stats[, "PValue"], method = "BH"))
    cor_error <- compare_numeric(cor_stats, stored, branch)
    opposite <- mir_stats[pairs$miRNA, "log2FC"] * gene_fc[pairs$target] < 0
    passed <- opposite & cor_stats[, "pearson_r"] < 0 & cor_stats[, "BH_FDR"] < 0.05
    stopifnot(all(opposite == as.logical(stored[[paste0("opposite_group_direction_", branch)]])),
              all(passed == as.logical(stored[[paste0("passes_network_filter_", branch)]])),
              all(stored[[paste0("n_matched_samples_", branch)]] == length(people)))
    message(sprintf("%s: %d RV samples, %d/%d miRNAs, %d/%d pairs. Maximum deviations %.3g and %.3g.",
                    branch, length(people), length(hits), nrow(mir), sum(passed), nrow(pairs), mir_error, cor_error))
    list(hits = hits, edges = key(pairs)[passed], effects = mir_stats[, "log2FC"])
}
before <- run_branch("all", all_cases)
after <- run_branch("omit09", setdiff(all_cases, "TOF-09"))
classify <- function(keys, original, sensitivity) {
    ifelse(keys %in% original, ifelse(keys %in% sensitivity, "retained", "lost"),
           ifelse(keys %in% sensitivity, "gained", "neither"))
}
stopifnot(all(saved_mir$status == classify(saved_mir$miRNA, before$hits, after$hits)),
          all(saved_pairs$status == classify(key(saved_pairs), before$edges, after$edges)),
          all(as.logical(saved_mir$direction_changed) == (sign(before$effects) != sign(after$effects))))
message(sprintf("Retained in both analyses: %d miRNAs and %d predicted pairs. %s",
                length(intersect(before$hits, after$hits)), length(intersect(before$edges, after$edges)), R.version.string))
