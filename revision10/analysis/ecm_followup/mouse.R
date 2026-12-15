library(fgsea)
set.seed(914)
out="analysis/ecm_followup"
read=function(path) read.delim(path,check.names=FALSE)
map=read("analysis/new_figure_feasibility/signature_fgsea/ensembl116_mouse_human_one2one.tsv")
map=subset(map,!duplicated(mouse_key)&!duplicated(mouse_key,fromLast=TRUE)&!duplicated(other_key)&!duplicated(other_key,fromLast=TRUE))
sets=c(gmtPathways(file.path(out,"c2.gmt")),gmtPathways(file.path(out,"naba.gmt")))
sets=sets[c("REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION","REACTOME_COLLAGEN_FORMATION","KEGG_ECM_RECEPTOR_INTERACTION","KEGG_FOCAL_ADHESION","KEGG_TGF_BETA_SIGNALING_PATHWAY","NABA_MATRISOME")]
stopifnot(all(lengths(sets)>10))
ko=function(folder){
 x=read(file.path("analysis/GSE219101_KO_reanalysis",folder,"genome_wide.tsv"))
 setNames(x$stat,toupper(x$gene_symbol))
}
a=read("data/processed/GSE219101_AAV_CTRP9.tsv")
ranks=list(gain=setNames(a$logFC,toupper(a$mgi_symbol)),KO=ko("primary_archs4"),KO_direct=ko("direct_fit"))
run=function(key,omit=FALSE){
 x=ranks[[key]]
 x=x[is.finite(x)&!duplicated(names(x))&!duplicated(names(x),fromLast=TRUE)]
 names(x)=map$other_key[match(names(x),map$mouse_key)]
 x=x[!is.na(names(x))&names(x)!="C1QTNF9"]
 if(omit) x=x[!names(x)%in%c("COL1A1","COL1A2","COL3A1")]
 y=fgseaMultilevel(sets,x,nproc=1,eps=0,minSize=10)
 y$leadingEdge=sapply(y$leadingEdge,paste,collapse=",")
 y$arm=key
 y$universe=length(x)
 as.data.frame(y)
}
res=do.call(rbind,lapply(names(ranks),run))
stopifnot(nrow(res)==18)
res$BH18=p.adjust(res$pval,"BH")
write.table(res,file.path(out,"3_pathways.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
print(res[,c("arm","pathway","NES","BH18")])

write.table(run("gain",TRUE),file.path(out,"3_omit.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
