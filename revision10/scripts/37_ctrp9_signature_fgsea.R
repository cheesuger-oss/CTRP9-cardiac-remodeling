#!/usr/bin/env Rscript

# Cross-context enrichment of the prespecified AAV-CTRP9-down signature.
# All disease contrasts are ranked in the disease-minus-reference direction.
# Positive NES therefore indicates that genes suppressed by CTRP9 gain are
# concentrated among disease-up genes (transcriptional reversal). Negative NES
# indicates concordance. One-to-one, high-confidence Ensembl release 116
# orthologues are used; BH correction is applied across all tested contexts.

suppressPackageStartupMessages({
  library(fgsea)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1L) normalizePath(args[[1L]]) else normalizePath(".")
work <- file.path(root, "analysis", "new_figure_feasibility")
out <- file.path(work, "signature_fgsea")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

read_one2one <- function(path) {
  x <- fread(path, sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE)
  x <- x[, 1:4]
  names(x) <- c("mouse", "other", "type", "confidence")
  x <- unique(x[nzchar(x$mouse) & nzchar(x$other) &
                  x$type == "ortholog_one2one" & x$confidence == 1, c("mouse", "other")])
  # Enforce a literal one-to-one symbol map after removing exact duplicate rows.
  x <- x[!duplicated(x$mouse) & !duplicated(x$mouse, fromLast = TRUE) &
           !duplicated(x$other) & !duplicated(x$other, fromLast = TRUE), ]
  x$mouse_key <- toupper(x$mouse)
  x$other_key <- toupper(x$other)
  x
}

map_rat <- read_one2one(file.path(work, "ensembl116_mouse_rat_orthologues.tsv"))
map_human <- read_one2one(file.path(work, "ensembl116_mouse_human_orthologues.tsv"))
write.table(map_rat, file.path(out, "ensembl116_mouse_rat_one2one.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(map_human, file.path(out, "ensembl116_mouse_human_one2one.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

aav <- fread(file.path(root, "data", "processed", "GSE219101_AAV_CTRP9.tsv"),
             sep = "\t", data.table = FALSE)
aav$mouse_key <- toupper(aav$mgi_symbol)
aav <- aav[order(aav$PValue), ]
aav <- aav[!duplicated(aav$mouse_key), ]
signature <- unique(aav$mouse_key[aav$FDR < 0.05 & aav$logFC < 0])
if (length(signature) != 67L) warning("Expected 67 AAV-down genes; found ", length(signature))

spec <- list(
  list(label = "MCT rat RV", species = "rat",
       path = file.path(root, "analysis", "2026-08-17_independent_reanalysis", "core", "GSE119754_limma_full.tsv"),
       gene = "gene", stat = "t", effect = "logFC"),
  list(label = "PAB rat RV", species = "rat",
       path = file.path(root, "analysis", "2026-08-17_independent_reanalysis", "core", "GSE210180_limma_full.tsv"),
       gene = "gene", stat = "t", effect = "logFC"),
  list(label = "TOF human RV", species = "human",
       path = file.path(root, "analysis", "GSE36761_RV_only_limma.tsv"),
       gene = "gene", stat = "t", effect = "logFC"),
  list(label = "pRV vs NF human RV", species = "human",
       path = file.path(work, "gse345645_deseq2", "GSE345645_pRV_vs_NF_full.tsv"),
       gene = "gene", stat = "stat", effect = "log2FoldChange_mle"),
  list(label = "RVF vs NF human RV", species = "human",
       path = file.path(work, "gse345645_deseq2", "GSE345645_RVF_vs_NF_full.tsv"),
       gene = "gene", stat = "stat", effect = "log2FoldChange_mle"),
  list(label = "RVF vs pRV human RV", species = "human",
       path = file.path(work, "gse345645_deseq2", "GSE345645_RVF_vs_pRV_full.tsv"),
       gene = "gene", stat = "stat", effect = "log2FoldChange_mle")
)

results_list <- list()
audit_list <- list()
sensitivity_list <- list()
for (i in seq_along(spec)) {
  s <- spec[[i]]
  d <- fread(s$path, sep = "\t", data.table = FALSE)
  d <- d[is.finite(d[[s$stat]]) & !is.na(d[[s$gene]]) & nzchar(d[[s$gene]]), ]
  d$other_key <- toupper(d[[s$gene]])
  mp <- if (s$species == "rat") map_rat else map_human
  m <- merge(d, mp[, c("mouse_key", "other_key")], by = "other_key", all = FALSE)
  m$rank_stat <- m[[s$stat]]
  m <- m[order(-abs(m$rank_stat)), ]
  m <- m[!duplicated(m$mouse_key), ]
  ranks <- m$rank_stat
  names(ranks) <- m$mouse_key
  ranks <- sort(ranks, decreasing = TRUE)
  present <- intersect(signature, names(ranks))
  if (length(present) < 10L) stop(s$label, " has fewer than 10 mapped signature genes")

  set.seed(20261117)
  fg <- fgseaMultilevel(
    pathways = list(AAV_CTRP9_down = signature), stats = ranks,
    minSize = 10, maxSize = 500, eps = 0, scoreType = "std"
  )
  fg <- as.data.frame(fg)
  fg$dataset <- s$label
  fg$species <- s$species
  fg$rank_direction <- "disease_minus_reference"
  fg$mapped_ranked_genes <- length(ranks)
  fg$signature_total <- length(signature)
  fg$signature_mapped <- length(present)
  fg$leadingEdge <- vapply(fg$leadingEdge, paste, collapse = ";", FUN.VALUE = character(1))
  results_list[[i]] <- fg

  # Prespecified robustness checks: effect-size ranking and a distribution-free
  # rank-sum comparison using the primary statistic. These are reported beside,
  # not substituted for, the Wald/moderated-t primary ranking.
  m$effect_stat <- m[[s$effect]]
  em <- m[is.finite(m$effect_stat), ]
  em <- em[order(-abs(em$effect_stat)), ]
  em <- em[!duplicated(em$mouse_key), ]
  effect_ranks <- em$effect_stat
  names(effect_ranks) <- em$mouse_key
  effect_ranks <- sort(effect_ranks, decreasing = TRUE)
  set.seed(20261117)
  fg_effect <- as.data.frame(fgseaMultilevel(
    pathways = list(AAV_CTRP9_down = signature), stats = effect_ranks,
    minSize = 10, maxSize = 500, eps = 0, scoreType = "std"
  ))
  in_set <- names(ranks) %in% signature
  wt <- wilcox.test(ranks[in_set], ranks[!in_set], alternative = "two.sided", exact = FALSE)
  sensitivity_list[[i]] <- data.frame(
    dataset = s$label,
    primary_NES = fg$NES,
    effect_rank_NES = fg_effect$NES,
    effect_rank_p = fg_effect$pval,
    sign_concordant = sign(fg$NES) == sign(fg_effect$NES),
    median_primary_stat_signature = median(ranks[in_set]),
    median_primary_stat_background = median(ranks[!in_set]),
    wilcoxon_p = wt$p.value,
    stringsAsFactors = FALSE
  )
  audit_list[[i]] <- data.frame(
    dataset = s$label, native_tested_genes = nrow(d), mapped_ranked_genes = length(ranks),
    signature_total = length(signature), signature_mapped = length(present),
    mapping_release = "Ensembl 116 (June 2026 archive)", stringsAsFactors = FALSE
  )
  write.table(m[, c("mouse_key", "other_key", "rank_stat")],
              file.path(out, paste0("ranked_", gsub("[^A-Za-z0-9]+", "_", s$label), ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

res <- do.call(rbind, results_list)
res$BH_FDR_across_contexts <- p.adjust(res$pval, method = "BH")
res$interpretation <- ifelse(res$NES > 0,
                             "reversal: AAV-down genes enriched toward disease-up",
                             "concordance: AAV-down genes enriched toward disease-down")
res <- res[, c("dataset", "species", "NES", "ES", "pval", "BH_FDR_across_contexts",
               "size", "signature_total", "signature_mapped", "mapped_ranked_genes",
               "rank_direction", "interpretation", "leadingEdge")]
write.table(res, file.path(out, "AAV_CTRP9_down_fgsea_all_contexts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, audit_list), file.path(out, "mapping_and_universe_audit.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
sens <- do.call(rbind, sensitivity_list)
sens$effect_rank_BH_FDR <- p.adjust(sens$effect_rank_p, method = "BH")
sens$wilcoxon_BH_FDR <- p.adjust(sens$wilcoxon_p, method = "BH")
write.table(sens, file.path(out, "AAV_CTRP9_down_sensitivity.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "R_sessionInfo.txt"))
writeLines(c(
  "Signature: GSE219101 AAV-CTRP9, FDR < 0.05 and log2FC < 0 (67 mouse genes)",
  "Orthologues: Ensembl release 116, ortholog_one2one, confidence 1, unique symbol pairs",
  "Ranking: moderated t for limma cohorts; DESeq2 Wald statistic for GSE345645",
  "Method: fgseaMultilevel, scoreType=std, minSize=10, maxSize=500, eps=0",
  "Multiplicity: BH across all six prespecified disease contexts",
  "Sensitivity: effect-size-ranked fgsea and two-sided Wilcoxon rank-sum; BH across contexts",
  "Direction: positive NES = AAV-down genes at disease-up end (reversal)",
  "AAV-up signature not tested: 7 genes, below prespecified minimum size 10"
), file.path(out, "METHODS_AND_INPUTS.txt"))

print(res)

