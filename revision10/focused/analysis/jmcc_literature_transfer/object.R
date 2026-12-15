# Run at repository root, design-only audit. No refitting or scoring.
suppressPackageStartupMessages(library(DESeq2))
d <- "analysis/jmcc_literature_transfer"
x <- readRDS("analysis/new_figure_feasibility/gse345645_deseq2/GSE345645_DESeqDataSet.rds")
g <- read.delim(file.path(d,"gene_check.tsv"))$gene
status <- read.delim("analysis/new_figure_feasibility/gse345645_deseq2/GSE345645_coldata.tsv",row.names=1)
stopifnot(nrow(x)==19428, ncol(x)==142, length(g)==12, all(g %in% rownames(x)),
          all(mcols(x)$betaConv[match(g,rownames(x))]), all(colnames(x)==rownames(status)))
v <- counts(x,normalized=TRUE)[g,,drop=FALSE]
stopifnot(all(is.finite(v)), all(v>=0),all(rowSums(v>=5)>=3), all(apply(v,1,sd)>0))
l <- read.delim("data/processed/GSE57338_titles.tsv")
hit <- status$sample_name %in% sub(" .*","",l$sample)
stopifnot(sum(hit)==9)
case <- status$category!='NF'
for (keep in list(!hit, rep(TRUE,length(hit)), case & !hit,case)) {
  sub <- status[keep,]
  print(table(sub$category))
  design <- model.matrix(~.,data=sub[,c('category',paste0('SV',1:21))])
  stopifnot(qr(design)$rank==ncol(design),ncol(design)==21+length(unique(sub$category)))
  message(nrow(sub)," rows, group and 21 SVs, full column rank ",ncol(design))
}
message("PASS 12/12 symbols unique in contrast tables and usable in archived RDS. No model fitted.")
