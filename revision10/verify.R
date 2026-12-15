#!/usr/bin/env Rscript
# Run from the unzipped supplement with Rscript --vanilla verify.R (base R).
read_tsv <- function(path, ...) {
  read.delim(path, check.names=FALSE, stringsAsFactors=FALSE, ...)
}
same <- function(actual, expected) {
  stopifnot(length(actual) == length(expected), all(is.finite(actual)),
            all(is.finite(expected)), max(abs(actual - expected)) < 1e-10)
}
base_dir <- "analysis/major_revision"
mcp_dir <- file.path(base_dir, "mcp_counter_check")
rat_dir <- file.path(base_dir, "pab_exact_spearman")
source(file.path(mcp_dir, "upstream/MCPcounter.R"))
markers <- read_tsv("data/aux/MCPcounter_genes.txt", colClasses="character")
rv <- read_tsv("analysis/GSE36761_sample_provenance_corrected.tsv")
rv <- rv[rv$chamber == "RV", ]
expr <- as.matrix(read_tsv("extracts/GSE36761_RV_marker_expression.tsv", row.names=1))
cases <- rv$sample[rv$group == "TOF"]
controls <- rv$sample[rv$group == "NH"]
coverage <- read_tsv(file.path(mcp_dir, "marker_coverage.tsv"))
stopifnot(identical(colnames(expr), rv$sample), !anyDuplicated(rv$donor_unit),
          length(cases) == 22L, length(controls) == 4L,
          setequal(rownames(expr), coverage$gene[coverage$present]))
scores <- MCPcounter.estimate(expression=expr, featuresType="HUGO_symbols", genes=markers)
saved <- read_tsv(file.path(mcp_dir, "scores_by_donor.tsv"))
stopifnot(identical(colnames(scores), saved$sample), nrow(scores) == 10L)
same(as.numeric(t(scores)), as.numeric(as.matrix(saved[, rownames(scores), drop=FALSE])))

standard <- read_tsv(file.path(mcp_dir, "welch_bh.tsv"), row.names=1)
custom <- read_tsv("analysis/GSE36761_RV_only_ssgsea.tsv", row.names=1)
custom_scores <- as.matrix(read_tsv("extracts/GSE36761_RV_custom_scores.tsv", row.names=1))
stopifnot(setequal(rownames(scores), rownames(standard)),
          setequal(rownames(scores), rownames(custom)),
          setequal(rownames(scores), rownames(custom_scores)),
          identical(colnames(scores), colnames(custom_scores)))
standard_p <- custom_p <- numeric(nrow(standard))
for (i in seq_len(nrow(standard))) {
  cell <- rownames(standard)[i]
  x <- scores[cell, cases]
  y <- scores[cell, controls]
  fit <- t.test(x, y, var.equal=FALSE, alternative="two.sided", conf.level=0.95)
  row <- standard[i, ]
  members <- unique(markers[markers[["Cell population"]] == cell, "HUGO symbols"])
  same(c(length(members), sum(members %in% rownames(expr)), length(x), length(y),
         mean(x), mean(y), mean(x) - mean(y), fit$conf.int, fit$parameter, fit$p.value),
       unlist(row[c("n_markers", "n_mapped", "n_TOF", "n_NH_RV", "TOF_mean",
                    "NH_RV_mean", "mean_diff", "ci_low", "ci_high", "welch_df", "p_two_sided")]))
  standard_p[i] <- fit$p.value
  x_custom <- custom_scores[cell, cases]
  y_custom <- custom_scores[cell, controls]
  custom_p[i] <- t.test(x_custom, y_custom, var.equal=FALSE, alternative="two.sided")$p.value
  same(c(mean(x_custom), mean(y_custom), mean(x_custom) - mean(y_custom), custom_p[i]),
       unlist(custom[cell, c("TOF_RV_mean", "NH_RV_mean", "mean_diff", "PValue")]))
}
same(p.adjust(standard_p, method="BH"), standard$bh_10)
same(p.adjust(custom_p, method="BH"), custom[rownames(standard), "BH_FDR"])
same(p.adjust(custom_p, method="BH"), standard$custom_bh_10)
direction <- sign(custom[rownames(standard), "mean_diff"])
stopifnot(all(direction == standard$custom_direction),
          all((sign(standard$mean_diff) == direction) == standard$same_direction))
cat("PASS: all ten MCP-counter scores in all 26 donors, Welch tests and BH values.\n")
cat("PASS: all ten custom mean differences, Welch tests and BH values from archived donor scores.\n")

rat <- as.matrix(read_tsv("extracts/GSE210180_PAB_marker_expression.tsv", row.names=1))
meta <- read_tsv("data/processed/GSE210180_metadata.tsv")
expected <- read_tsv(file.path(rat_dir, "ten_marker_tests.tsv"))
stopifnot(nrow(expected) == 10L, identical(colnames(rat), meta$sample),
          identical(tolower(meta$group), rep(c("sham", "pab"), each=3)),
          setequal(rownames(rat), c("C1qtnf9",expected$marker)),
          !anyDuplicated(rat["C1qtnf9", ]), all(expected$n_animals == 6),
          all(expected$total_permutations == factorial(ncol(rat))))
exact <- asymptotic <- numeric(nrow(expected))
for (i in seq_len(nrow(expected))) {
  y <- rat[expected$marker[i], ]
  stopifnot(!anyDuplicated(y))
  test <- cor.test(rat["C1qtnf9", ], y, method="spearman", exact=TRUE, alternative="two.sided")
  same(unname(test$estimate), expected$rho[i])
  exact[i] <- test$p.value
  asymptotic[i] <- cor.test(rat["C1qtnf9", ], y, method="spearman", exact=FALSE)$p.value
}
same(exact, expected$p_exact)
same(p.adjust(exact, method="BH"), expected$bh_exact_10)
same(round(expected$total_permutations * exact), expected$observed_extreme_permutations)
same(asymptotic, expected$p_asymptotic_original)
same(p.adjust(asymptotic, method="BH"), expected$bh_asymptotic_original)
cat("PASS: all ten PAB correlations, exact and asymptotic P and BH values, and exact tail counts.\n")

tof_dir <- file.path(base_dir, "tof09_sensitivity")
status <- system2(file.path(R.home("bin"), "Rscript"),
                  c("--vanilla", shQuote(file.path(tof_dir, "verify.R")), shQuote(tof_dir)))
stopifnot(status == 0L)

id_dir <- file.path(base_dir, "tof_gene_id_audit")
samples <- read_tsv(file.path(id_dir, "source_values_by_sample.tsv"))
focused <- read_tsv(file.path(id_dir, "focused_contrasts.tsv"))
same(samples$two_transcript_sum, samples$ENST00000382071 + samples$ENST00000332018)
rv_id <- samples[samples$chamber == "RV", ]
stopifnot(nrow(samples) == 30L, nrow(rv_id) == 26L, !anyDuplicated(rv_id$donor_unit),
          sum(rv_id$group == "TOF") == 22L, sum(rv_id$group == "NH") == 4L,
          setequal(focused$definition, c("two_transcript_sum", "ENSG00000205850")))
for (measure in focused$definition) {
  values <- log2(rv_id[[measure]] + 1)
  same(values, rv_id[[paste0(measure, "_log2")]])
  x <- values[rv_id$group == "TOF"]
  y <- values[rv_id$group == "NH"]
  expected_row <- focused[focused$definition == measure, ]
  same(c(mean(x), mean(y), mean(x)-mean(y), t.test(x, y)$p.value),
       unlist(expected_row[c("mean_TOF_RV", "mean_NH_RV", "mean_difference", "welch_p")]))
}
cat("PASS: historical GSE36761 gene row and two-transcript sum in the same 26 RV specimens; group means, differences and Welch P values.\n")

source("verify_round3_sources.R")
