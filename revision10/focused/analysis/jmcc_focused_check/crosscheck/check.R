# Repository root: .toolchain/miniconda3/envs/r_deseq_fig/bin/Rscript analysis/jmcc_focused_check/crosscheck/check.R
# Independent reproduction of the three HC3 t tests in analysis/jmcc_literature_transfer/QA.md.
suppressPackageStartupMessages(library(DESeq2))
here <- "analysis/jmcc_focused_check/crosscheck"
prefix <- "analysis/new_figure_feasibility/gse345645_deseq2/GSE345645_"
dds <- readRDS(paste0(prefix,"DESeqDataSet.rds"))
ann <- read.delim(paste0(prefix,"coldata.tsv"),row.names=1)
genes <- read.delim("analysis/wgcna_ECM_module_overlap_shared_genes.tsv")$gene
lv <- read.delim("data/processed/GSE57338_titles.tsv")$sample
keep <- !ann$sample_name %in% sub("[[:space:]].*$","",lv)
stopifnot(length(genes)==11L,!anyDuplicated(genes),"GLYATL2" %in% genes,!"C1QTNF9" %in% genes,
          nrow(ann)==142L,sum(keep)==133L,identical(colnames(dds),rownames(ann)))
E <- t(log2(1+counts(dds,normalized=TRUE)[c(genes,"C1QTNF9"),keep]))
D <- ann[keep,c("category",paste0("SV",1:21))]
D$category <- factor(D$category,levels=c("NF","pRV","RVF"))
stopifnot(all(table(D$category)==c(28,73,32)),all(is.finite(E)))
D$score <- rowMeans(scale(E[,genes]))
D$target <- E[,"C1QTNF9"]
patients <- droplevels(D[D$category!="NF",])
cf <- reformulate(c("category",paste0("SV",1:21)),response="score")
r <- cor(residuals(lm(cf,patients)),residuals(lm(update(cf,target~.),patients)))
association <- lm(update(cf,target~. + score),patients)
groups <- lm(cf,D)
hc3 <- function(name,fit,weights,r=NA_real_){
    X <- model.matrix(fit)
    stopifnot(fit$rank==ncol(X), all(names(weights) %in% colnames(X)))
    cvec <- setNames(numeric(ncol(X)),colnames(X))
    cvec[names(weights)] <- weights
    b <- sum(cvec*coef(fit))
    # Variance of a contrast from squared leave-one-observation changes under OLS.
    se <- sqrt(sum((drop(X %*% solve(crossprod(X),cvec))*resid(fit)/(1-hatvalues(fit)))^2))
    df <- df.residual(fit)
    half <- qt(.975,df)*se
    data.frame(test=name,n=nobs(fit),df=df,partial_r=r,beta=b,se=se,lo=b-half,hi=b+half,p=2*pt(-abs(b/se),df))
}
tab <- rbind(hc3("C1QTNF9_on_score",association,c(score=1),r),
             hc3("RVF_minus_pRV",groups,c(categoryRVF=1,categorypRV=-1)),
             hc3("pRV_minus_NF",groups,c(categorypRV=1)))
tab$holm3 <- p.adjust(tab$p,method="holm")
options(digits=15,width=240)
print(tab,row.names=FALSE)
write.table(tab,file.path(here,"hc3.tsv"),row.names=FALSE,quote=FALSE,sep="\t")
