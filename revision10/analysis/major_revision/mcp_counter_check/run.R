#!/usr/bin/env Rscript
# Run from the project root. The pinned upstream code and marker table work offline.
out <- "analysis/major_revision/mcp_counter_check"
source_file <- file.path(out, "upstream", "MCPcounter.R")
inputs <- c(expression = "data/processed/GSE36761_log2_matrix.tsv",
            markers = "data/aux/MCPcounter_genes.txt",
            donors = "analysis/GSE36761_sample_provenance_corrected.tsv",
            original_scores = "analysis/GSE36761_RV_only_ssgsea.tsv",
            official_code = source_file)
hash <- vapply(inputs, function(p) {
    sub(" .*", "", system2("shasum", c("-a", "256", shQuote(p)), stdout=TRUE))
}, character(1))
stopifnot(hash["official_code"] == "f672830d5e98685a28a59c9c50aca724f05ecb675cea75cb3c7d0e20c1254260",
          hash["markers"] == "408f6c5d02c8f9bd2f1599c598367881853520934f8ce398a4886a8b296922bb")
read_tsv <- function(path, ...) read.delim(path, check.names=FALSE, stringsAsFactors=FALSE, ...)
write_tsv <- function(table, name) {
    write.table(table, file.path(out, name), sep="\t", quote=FALSE, row.names=FALSE)
}
expr <- as.matrix(read_tsv(inputs["expression"], row.names=1))
markers <- read_tsv(inputs["markers"], colClasses="character")
meta <- read_tsv(inputs["donors"])
meta <- meta[meta$chamber == "RV", ]
controls <- meta$sample[meta$group == "NH"]
cases <- meta$sample[meta$group == "TOF"]
stopifnot(!anyDuplicated(meta$donor_unit), !anyDuplicated(meta$sample),
          identical(sort(controls), c("NH-02","NH-04","NH-06","NH-08")),
          identical(sort(cases), sprintf("TOF-%02d", 1:22)),
          identical(dim(expr), c(19662L,30L)), all(meta$sample %in% colnames(expr)))
expr <- expr[, meta$sample]
stopifnot(all(is.finite(expr)))
source(source_file, local=TRUE)
scores <- MCPcounter.estimate(expression=expr, featuresType="HUGO_symbols", genes=markers)
stopifnot(all(is.finite(scores)), nrow(scores)==10, identical(colnames(scores), meta$sample))
coverage <- unique(data.frame(cell_type=markers[["Cell population"]],
                              gene=markers[["HUGO symbols"]]))
coverage$present <- coverage$gene %in% rownames(expr)
results <- do.call(rbind, lapply(rownames(scores), function(pop) {
    x <- scores[pop, cases]
    y <- scores[pop, controls]
    fit <- t.test(x, y, alternative="two.sided", conf.level=0.95, var.equal=FALSE)
    members <- coverage[coverage$cell_type==pop, ]
    data.frame(cell_type=pop, n_markers=nrow(members), n_mapped=sum(members$present),
               n_TOF=length(x), n_NH_RV=length(y), TOF_mean=mean(x), NH_RV_mean=mean(y),
               mean_diff=mean(x)-mean(y), ci_low=fit$conf.int[1], ci_high=fit$conf.int[2],
               welch_df=unname(fit$parameter), p_two_sided=fit$p.value)
}))
results$bh_10 <- p.adjust(results$p_two_sided, method="BH")
old <- read_tsv(inputs["original_scores"])
stopifnot(setequal(results$cell_type,old$cell_type))
old <- old[match(results$cell_type,old$cell_type),]
results$custom_direction <- sign(old$mean_diff)
results$custom_bh_10 <- old$BH_FDR
results$same_direction <- sign(results$mean_diff)==results$custom_direction
write_tsv(results, "welch_bh.tsv")
write_tsv(cbind(meta, as.data.frame(t(scores),check.names=FALSE)), "scores_by_donor.tsv")
write_tsv(coverage, "marker_coverage.tsv")
write_tsv(data.frame(file=unname(inputs), sha256=unname(hash)), "input_sha256.tsv")
writeLines(c(R.version.string, "MCPcounter 1.2.0 (upstream Source/R/MCPcounter.R)",
             "Commit b6eac73e91c246fcff0bb1a5c68a816cd588fc48",
             capture.output(sessionInfo())), file.path(out,"session.txt"))
print(results[c("cell_type","n_mapped","mean_diff","ci_low","ci_high","p_two_sided","bh_10")],
      row.names=FALSE, digits=5)
