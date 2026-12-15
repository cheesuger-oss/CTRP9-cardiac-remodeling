D="analysis/jmcc_recheck"
W="analysis/new_figure_feasibility"
S=file.path(W,"signature_fgsea")
if(commandArgs(TRUE)[1]=="extract"){
 suppressPackageStartupMessages(library(DESeq2))
 x=readRDS(file.path(W,"gse345645_deseq2/GSE345645_DESeqDataSet.rds"))
 stopifnot(nrow(x)==19428,sum(!mcols(x)$betaConv)==694,length(mcols(x)$betaConv)==nrow(x))
 writeLines(rownames(x)[!mcols(x)$betaConv],file.path(D,"nonconverged.txt"))
} else {
 suppressPackageStartupMessages(library(fgsea))
 bad=toupper(readLines(file.path(D,"nonconverged.txt")))
 a=read.delim("data/processed/GSE219101_AAV_CTRP9.tsv")
 a=a[order(a$PValue),];a=a[!duplicated(toupper(a$mgi_symbol)),]
 sig=toupper(subset(a,FDR<.05&logFC<0)$mgi_symbol)
 stopifnot(length(sig)==67)
 r=read.delim(file.path(S,"AAV_CTRP9_down_fgsea_all_contexts.tsv"))
 o=data.frame(dataset=r$dataset,original=r$NES,before=r$mapped_ranked_genes,removed=0,hits_before=r$signature_mapped,hits_removed=0,NES=r$NES,p=r$pval)
 for(i in 4:6){
  m=read.delim(file.path(S,paste0("ranked_",gsub(" ","_",r$dataset[i]),".tsv")))
  omit=m$other_key%in%bad
  hit=m$mouse_key%in%sig
  stopifnot(nrow(m)==o$before[i],sum(hit)==o$hits_before[i])
  o$removed[i]=sum(omit);o$hits_removed[i]=sum(omit&hit)
  ranks=setNames(m$rank_stat,m$mouse_key)[!omit]
  set.seed(20261117)
  f=fgseaMultilevel(list(AAV_CTRP9_down=sig),ranks,minSize=10,maxSize=500,eps=0,scoreType="std",nproc=1)
  o$NES[i]=f$NES;o$p[i]=f$pval
  writeLines(m$other_key[omit&hit],file.path(D,paste0("removed",i,".txt")))
 }
 o$q=p.adjust(o$p,"BH")
 print(o);write.table(o,file.path(D,"convergence.tsv"),row.names=FALSE,quote=FALSE,sep="\t")
}
