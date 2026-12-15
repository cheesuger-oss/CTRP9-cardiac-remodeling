library(WGCNA)
set.seed(914)
out="analysis/ecm_followup"
people=subset(read.delim("analysis/GSE36761_sample_provenance_corrected.tsv"),chamber=="RV")
stopifnot(nrow(people)==26,!anyDuplicated(people$donor_unit))
mat=t(as.matrix(read.delim("data/processed/GSE36761_log2_matrix.tsv",row.names=1,check.names=FALSE)[,people$sample]))
orig=read.delim("results/wgcna_GSE36761_human_gene_modules.tsv")
ref=orig$gene[orig$module==4]
target="C1QTNF9"
top=head(names(sort(apply(mat,2,var),decreasing=TRUE)),8000)
match_module=function(labels){
 groups=split(names(labels)[labels!=0],labels[labels!=0])
 if(!length(groups)) return(character())
 scores=sapply(groups,function(g) length(intersect(ref,g))/length(union(ref,g)))
 groups[[which.max(scores)]]
}
summary_row=function(labels,run){
 best=match_module(labels)
 data.frame(run=run,size=length(best),overlap=length(intersect(best,ref)),Jaccard=length(intersect(ref,best))/length(union(best,ref)),targetLabel=unname(labels[target]),targetIn=if(target %in% names(labels)) target %in% best else NA)
}
print(c(length(intersect(ref,top)),match(target,top)))
for(setting in list(c(6,.25),c(5,.25),c(7,.25),c(6,.15))){
 id=paste(setting,collapse="_")
 fit=blockwiseModules(mat[,top],power=setting[1],TOMType="unsigned",minModuleSize=30,reassignThreshold=0,mergeCutHeight=setting[2],numericLabels=TRUE,pamRespectsDendro=FALSE,verbose=0,nThreads=3)
 labels=setNames(fit$colors,top)
 write.table(data.frame(gene=top,module=labels),file.path(out,paste0("5_modules_",id,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
 print(summary_row(labels,id))
}
# Restricted stability analysis conditional on all original members plus variance-ranked background.
panel=unique(c(ref,target,head(setdiff(top,c(ref,target)),420)))
set.seed(914)
runs=list()
members=list()
for(i in 1:100){
 idx=unlist(lapply(split(seq_len(26),people$group),function(g) sample(g,length(g),replace=TRUE)))
 submat=mat[idx,panel]
 rownames(submat)=NULL
 submat=submat[,apply(submat,2,sd)>0]
 tree=hclust(as.dist(1-TOMsimilarityFromExpr(submat,power=6,verbose=0)),method="average")
 # Reuse topological overlap for hybrid cutting
 distance=1-TOMsimilarityFromExpr(submat,power=6,verbose=0)
 labs=cutreeDynamic(tree,distM=distance,minClusterSize=30,deepSplit=2,pamRespectsDendro=FALSE,verbose=0)
 names(labs)=colnames(submat)
 if(length(unique(labs[labs!=0]))>1) labs=setNames(mergeCloseModules(submat,labs,cutHeight=.25,verbose=0)$colors,colnames(submat))
 best=match_module(labs)
 runs[[i]]=summary_row(labs,i)
 members[[i]]=c(ref,target)%in%best
}
tab=do.call(rbind,runs)
print(summary(tab))
write.table(tab,file.path(out,"5_boot.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(data.frame(gene=c(ref,target),frequency=rowMeans(do.call(cbind,members))),file.path(out,"5_frequency.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
