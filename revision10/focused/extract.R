# Archive builder. This reads the existing public-data fit. No DESeq2 refitting.
suppressPackageStartupMessages(library(DESeq2))
prefix <- "analysis/new_figure_feasibility/gse345645_deseq2/GSE345645_"
out <- if (file.exists("extract.R")) "." else "analysis/jmcc_fig5_final/archive"
meta <- read.delim(paste0(prefix,"coldata.tsv"), row.names=1)
lv <- sub("[[:space:]].*$","",read.delim("data/processed/GSE57338_titles.tsv")$sample)
genes <- read.delim("analysis/jmcc_literature_transfer/gene_check.tsv")$gene
dds <- readRDS(paste0(prefix,"DESeqDataSet.rds"))
stopifnot(identical(meta$sample_name,colnames(dds)), identical(rownames(meta),meta$sample_name),
          length(genes)==12,all(mcols(dds)$betaConv[match(genes,rownames(dds))]))
text <- readLines(gzfile("analysis/new_figure_feasibility/GSE345645_series_matrix.txt.gz"))
parts <- function(line) gsub('"',"",strsplit(text[line],"\t",fixed=TRUE)[[1]][-1],fixed=TRUE)
matchcols <- match(meta$title,parts(grep("^!Sample_title",text)))
tech <- function(term) {
  j <- grep(term,text,fixed=TRUE)
  j <- j[grepl("^!Sample_characteristics_ch1",text[j])]
  stopifnot(length(j)==1)
  v <- parts(j)[matchcols]
  stopifnot(length(unique(v))==2,!anyNA(v))
  as.integer(v==sort(unique(v))[2])
}
v <- data.frame(group=meta$category,matched=as.integer(meta$sample_name%in%lv),
                pool=tech("library prep_pool:"),run=tech("sequencing run:"),
                meta[,paste0("SV",1:21)],t(counts(dds,normalized=TRUE)[genes,]))
stopifnot(nrow(v)==142,sum(v$matched)==9,all(is.finite(as.matrix(v[,-1]))))
options(digits=16)
write.table(v,file.path(out,"adult.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
print(table(v$group,v$matched))
