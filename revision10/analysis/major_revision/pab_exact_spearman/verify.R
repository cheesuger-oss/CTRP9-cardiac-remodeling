# From the project root. Independent check against the exact small-n distribution in base R.
m <- read.delim("data/processed/GSE210180_log2fpkm_matrix.tsv", row.names=1, check.names=FALSE)
out <- read.delim("analysis/major_revision/pab_exact_spearman/ten_marker_tests.tsv")
ref <- as.numeric(m["C1qtnf9", ])
stopifnot(length(ref)==6L, !anyDuplicated(ref), nrow(out)==10L, !anyDuplicated(out$marker))
p <- vapply(seq_len(nrow(out)), function(i) {
    y <- as.numeric(m[out$marker[i], ])
    stopifnot(!anyDuplicated(y))
    fit <- cor.test(ref, y, method="spearman", exact=TRUE, alternative="two.sided")
    stopifnot(abs(unname(fit$estimate)-out$rho[i]) < 1e-12)
    fit$p.value
}, numeric(1))
stopifnot(max(abs(p - out$p_exact)) < 1e-12,
          max(abs(p.adjust(p, method="BH") - out$bh_exact_10)) < 1e-12,
          all(round(720*p) == out$observed_extreme_permutations))
cat("PASS: base R reproduced all 10 exact two-sided Spearman P values, ranks and BH values.\n")
