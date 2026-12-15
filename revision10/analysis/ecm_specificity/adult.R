suppressPackageStartupMessages(library(DESeq2))
D="analysis/ecm_specificity"
x=readRDS("analysis/new_figure_feasibility/gse345645_deseq2/GSE345645_DESeqDataSet.rds")
g=read.delim(file.path(D,"fixed.tsv"))[,1]
a=log2(1+counts(x,normalized=TRUE)[intersect(g,rownames(x)),,drop=FALSE])
print(dim(a));print(table(x$category));print(setdiff(g,rownames(a)))
stopifnot(nrow(a)>25)
write.table(t(a),file.path(D,"adult.tsv"),sep="\t",quote=FALSE,col.names=NA)
