#!/usr/bin/env Rscript
# Run from the original project root to regenerate minimal plotting tables.
# Source numerical data remain untouched. No model is fitted here.
folder <- "analysis/jmcc_revision9/fig6"
out <- file.path(folder, "input")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
src <- c(oe="data/processed/GSE219101_AAV_CTRP9.tsv",
         ko_check="data/processed/GSE219101_WT_vs_KO.tsv",
         ko="analysis/GSE219101_KO_reanalysis/quantification_comparison.tsv",
         hearts="analysis/ecm_specificity/individual.tsv",
         tests="analysis/ecm_specificity/animal.tsv",
         pathways="analysis/ecm_followup/3_pathways.tsv")
load0 <- function(id) read.delim(src[id], check.names=FALSE, stringsAsFactors=FALSE)
markers <- c("C1qtnf9","Col1a1","Col1a2","Col3a1","Fn1","Postn","Tgfb1","Nppa","Acta1","Myh6")
orig <- load0("oe")
k <- load0("ko_check")
p <- load0("pathways")
parts <- list(oe=orig[match(markers,orig$mgi_symbol),c("mgi_symbol","logFC","FDR","n_transcripts")],
              ko_check=k[k$SYMBOL=="C1qtnf9",c("SYMBOL","log2FoldChange","pvalue","padj")],
              ko=load0("ko"),hearts=load0("hearts"),
              tests=load0("tests")[, c("set","n","diff","lo","hi","exactBH")],
              pathways=p[,c("pathway","arm","NES","BH18")])
stopifnot(identical(names(src),names(parts)),
          !anyDuplicated(orig$mgi_symbol),all(parts$oe$mgi_symbol==markers),
          nrow(parts$ko_check)==1L,all(parts$ko$gene_symbol==markers[1:4]))
save0 <- function(x,f)write.table(x,f,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
for(id in names(parts)) {
   path <- file.path(out,paste0(id,".tsv"))
   save0(parts[[id]],path)
   fresh <- read.delim(path,check.names=FALSE)
   if(id=="ko_check")fresh$padj <- as.numeric(fresh$padj)
   stopifnot(isTRUE(all.equal(fresh,parts[[id]],tolerance=1e-12,check.attributes=FALSE)))
}
tab <- data.frame(id=names(src),file=src,md5=unname(tools::md5sum(src)),rows=sapply(parts,nrow),
                  table_md5=unname(tools::md5sum(file.path(out,paste0(names(src),".tsv")))))
save0(tab,file.path(out,"sources.tsv"))
print(tab[,c("id","rows","table_md5")],row.names=FALSE)
