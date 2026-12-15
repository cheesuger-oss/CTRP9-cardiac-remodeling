# Read-only export into the analysis process. Do not recalculate DESeq2 coefficients.
suppressPackageStartupMessages(library(DESeq2))
a <- "analysis/new_figure_feasibility/gse345645_deseq2/GSE345645_"
x <- readRDS(paste0(a,"DESeqDataSet.rds"))
g <- read.delim("analysis/jmcc_literature_transfer/gene_check.tsv")$gene
stopifnot(length(g)==12, length(unique(g))==12, all(g %in% rownames(x)),
          all(mcols(x)$betaConv[match(g,rownames(x))]))
y <- counts(x, normalized=TRUE)[g,,drop=FALSE]
stopifnot(ncol(y)==142,all(is.finite(y)),all(y>=0),all(rowSums(y>=5)>=3))
options(digits=16)
write.table(data.frame(sample_name=colnames(y),t(y),check.names=FALSE),file="",row.names=FALSE,quote=FALSE,sep="\t")
