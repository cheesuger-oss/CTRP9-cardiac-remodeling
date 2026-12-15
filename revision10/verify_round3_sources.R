# Independent checks from the extracted source data, using only base R.
# Called by verify.R after verification of Tables S6-S8 and transcript mapping.
local({
  tab <- function(file) read.delim(file, check.names=FALSE, stringsAsFactors=FALSE)
  eq <- function(x,y) {
    stopifnot(length(x)>0, length(x)==length(y), all(is.finite(x)), all(is.finite(y)),
              all(abs(x-y) < 1e-9 * abs(y) + 1e-12))
  }
  index <- tab("SOURCE_INDEX.tsv")
  stopifnot(nrow(index)==53, !anyDuplicated(index$path), all(file.exists(index$path)),
            all(file.size(index$path)==index$bytes))
  cat("PASS: all 53 files in the source index are present at the stated sizes.\n")

  # The two GSE34564x modalities overlap. Check public IDs and group labels.
  bulk <- tab("analysis/new_figure_feasibility/GSE345645_C1QTNF9_samples.tsv")
  nuclei <- unique(tab("analysis/external_validation/GSE345646/results/C1QTNF9_pseudobulk_by_donor_celltype.tsv")[,c("donor","group")])
  ids <- as.integer(sub("^P","",bulk$sample_name))
  selected <- match(nuclei$donor,ids)
  stopifnot(length(ids)==142, !anyNA(ids), !anyDuplicated(ids), nrow(nuclei)==11,
            !anyDuplicated(nuclei$donor), !anyNA(selected), all(nuclei$group==bulk$group[selected]))
  sv <- tab("analysis/major_revision/GSE345645_sv_sensitivity.tsv")
  stopifnot(nrow(sv)==9L, all(table(sv$model)==3L))
  eq(ave(sv$p,sv$model,FUN=function(p) p.adjust(p,"holm")),sv$holm_within_model)
  eq(p.adjust(sv$p,"holm"),sv$holm_across_audit)
  cat("PASS: 11 of 11 single-nucleus donors matched within 142 tissue samples and all nine Holm checks passed.\n")

  # Reconstruct HC3 estimates from the fixed score and the recorded ages.
  s <- tab("analysis/ecm_followup/2_samples.tsv")
  stopifnot(nrow(s)==313, !anyNA(s$age), !anyDuplicated(s$sample),
            identical(sort(as.integer(s$age[s$age<18])),c(0L,1L,8L,12L)))
  sub <- s[s$age>=18,]
  stopifnot(nrow(sub)==309, all(table(sub$group)[c("NF","ICM","DCM")]==c(133,95,81)))
  restricted <- tab("analysis/jmcc_round3_review/age_models.tsv")
  comparison <- tab("analysis/jmcc_round3_review/age_comparison.tsv")
  original <- tab("analysis/ecm_followup/2_models.tsv")
  stopifnot(nrow(restricted)==8L, identical(restricted$model,comparison$model),
            identical(original$model,comparison$model))
  eq(original$beta_or_F,comparison$beta_or_F_313)
  eq(original$BH,comparison$BH)
  eq(restricted$beta_or_F,comparison$beta_or_F_309)
  eq(restricted$q,comparison$q)
  eq(p.adjust(original$p,"BH"),original$BH)
  eq(p.adjust(restricted$p,"BH"),restricted$q)
  hc3 <- function(f) {
    X <- model.matrix(f)
    influence <- solve(crossprod(X),t(X))
    tcrossprod(sweep(influence,2,residuals(f)/(1-hatvalues(f)),"*"))
  }
  fits <- list(lm(target~score,sub), lm(target~score+age+sex,sub),
               lm(target~score+age+sex+group,sub), lm(target~score+age+sex+group+fib+endo,sub))
  for (g in c("DCM","ICM","NF")) fits[[g]] <- lm(target~score+age+sex,sub[sub$group==g,])
  for(i in seq_along(fits)){
    f <- fits[[i]]
    b <- unname(coef(f)["score"])
    se <- sqrt(hc3(f)["score","score"])
    df <- df.residual(f)
    row <- restricted[i,]
    eq(c(nobs(f),b, b + qt(c(.025,.975),df)*se, 2*pt(-abs(b/se),df)),
       c(row$n,row$beta_or_F,row$lower,row$upper,row$p))
  }
  int <- lm(target~score*group+age+sex,sub)
  j <- grep(":",names(coef(int)))
  stopifnot(length(j)==2L,df.residual(int)==301L)
  b <- coef(int)[j]
  Fstat <- as.numeric(crossprod(b,solve(hc3(int)[j,j],b)))/length(j)
  eq(c(Fstat,pf(Fstat,2,301,lower.tail=FALSE),1-deviance(int)/deviance(fits[[3]])),
     c(restricted$beta_or_F[8],restricted$p[8],restricted$effect_size[8]))
  cat("PASS: seven HC3 slopes, confidence intervals, omnibus F and BH families for the LV sensitivity analysis.\n")

  # Six animal-level pathways, seven independent mice.
  a <- tab("analysis/ecm_specificity/individual.tsv")
  results <- tab("analysis/ecm_specificity/animal.tsv")
  treated <- which(grepl("^CTRP9_",a$mouse))
  stopifnot(nrow(a)==7, !anyDuplicated(a$mouse), length(treated)==4L, nrow(results)==6)
  for(i in seq_len(nrow(results))){
    v <- a[[results$set[i]]]
    delta <- function(j) mean(v[j])-mean(v[-j])
    all_differences <- combn(7,4,FUN=delta)
    eq(c(delta(treated),mean(abs(all_differences)>=abs(delta(treated))-1e-12)),
       c(results$diff[i],results$exact[i]))
  }
  eq(p.adjust(results$exact,"BH"),results$exactBH)
  ko <- tab("analysis/GSE219101_KO_reanalysis/quantification_comparison.tsv")
  col <- match(c("Col1a1","Col1a2","Col3a1"),ko$gene_symbol)
  for (method in c("archs4","direct")) {
    eq(p.adjust(ko[[paste0(method,"_pvalue")]][col],"holm"),
       ko[[paste0(method,"_p_Holm_collagens")]][col])
  }
  cat("PASS: six mouse score differences and exact BH results, plus Holm corrections for each knockout quantification.\n")
})
