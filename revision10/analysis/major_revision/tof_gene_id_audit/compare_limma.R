# Run at the project root after compare_focused.py.
suppressPackageStartupMessages(library(limma))
out <- "analysis/major_revision/tof_gene_id_audit"
matrix_all <- read.delim("data/processed/GSE36761_log2_matrix.tsv", row.names = 1, check.names = FALSE)
values <- read.delim(file.path(out, "source_values_by_sample.tsv"), row.names = 1, check.names = FALSE)
baseline <- read.delim("analysis/GSE36761_RV_only_limma.tsv", check.names = FALSE)
rv <- values[values$chamber == "RV", , drop = FALSE]
controls <- rownames(rv)[rv$group == "NH"]
cases <- rownames(rv)[rv$group == "TOF"]
samples <- c(controls, cases)
stopifnot(nrow(matrix_all) == 19662L, length(controls) == 4L, length(cases) == 22L,
          !anyDuplicated(samples), identical(sort(samples),sort(colnames(matrix_all)[colnames(matrix_all) %in% samples])))
matrix_rv <- as.matrix(matrix_all[, samples])
stopifnot(isTRUE(all.equal(unname(matrix_rv["C1QTNF9", ]), values[samples, "two_transcript_sum_log2"])))
group <- factor(rv[samples,"group"],levels=c("NH","TOF"))
design <- model.matrix(~group)
fit_target <- function(definition) {
    m <- matrix_rv
    m["C1QTNF9", ] <- values[samples, paste0(definition, "_log2")]
    tab <- topTable(eBayes(lmFit(m, design)), coef=2, number=Inf, sort.by="none", adjust.method="BH", confint=TRUE)
    if (definition == "two_transcript_sum") {
        stopifnot(identical(rownames(tab), baseline$gene))
        for (col in c("logFC", "P.Value", "adj.P.Val")) {
            stopifnot(max(abs(tab[[col]] - baseline[[col]])) < 1e-9)
        }
    }
    data.frame(definition=definition, n_NH_RV=length(controls), n_TOF_RV=length(cases),
               family_size=nrow(tab), tab["C1QTNF9", c("logFC","CI.L","CI.R","P.Value","adj.P.Val")], row.names=NULL)
}
res <- rbind(fit_target("two_transcript_sum"), fit_target("ENSG00000205850"))
write.table(res, file.path(out, "limma_contrasts.tsv"), sep="\t", row.names=FALSE, quote=FALSE)
print(res)
