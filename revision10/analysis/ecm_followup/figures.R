# Reuse the project's R figure palette, typography and vector/raster exporters.
source_lines=readLines("scripts/40_redesign_fig1_fig6.R")
eval(parse(text=source_lines[1:74]))
revision_fig1=TRUE
dest="analysis/major_revision"
load_table=function(name) read.delim(file.path("analysis/ecm_followup",paste0(name,".tsv")),check.names=FALSE)
forest=function(x,heading,axis){
 ggplot(x,aes(y=label,x=value))+
 geom_vline(xintercept=0,colour="#98A4AD",linetype=2)+
 geom_segment(aes(x=lower,xend=upper,yend=label),colour=pal["lv"],linewidth=.65)+
 geom_point(size=2,colour=pal["lv"])+theme_pub()+labs(title=heading,x=axis,y=NULL)
}
m=load_table("2_models")[1:7,]
m$value=m$beta_or_F
labs=c("Unadjusted","Age + sex","+ Diagnosis","+ Cell markers","DCM","ICM","Non-failing")
m$label=factor(labs,levels=rev(labs))
a=forest(m,"LV module association","Slope (95% CI)")+geom_hline(yintercept=3.5,colour="#D1D9DD")
d=load_table("1_compare")
d$value=d$delta
d$lower=d$lo
d$upper=d$hi
labs=c("11 genes, adjusted","11 genes, pooled","ECM, adjusted","ECM, pooled")
d$label=factor(labs,levels=rev(labs))
b=forest(d,"RV versus LV","Correlation difference (RV minus LV)")
p=load_table("3_pathways")
paths=c("ECM organization","Collagen formation","Matrisome","ECM receptors","Focal adhesion","TGF-beta signaling")
p$label=factor(paths[match(p$pathway,unique(p$pathway)[c(6,5,4,1,2,3)])],levels=rev(paths))
p$arm=factor(p$arm,levels=c("gain","KO","KO_direct"),labels=c("AAV-CTRP9","KO, ARCHS4","KO, kallisto"))
cplot=ggplot(p,aes(arm,label,fill=NES))+geom_tile(colour="white",linewidth=.8)+
 scale_fill_gradient2(low="#17658D",mid="#F3F5F6",high="#D78539",limits=c(-2.6,2.6))+
 geom_text(aes(label=sprintf("%.2f%s",NES,ifelse(BH18<.05," *","")),colour=NES< -1.45),size=3)+
 scale_colour_manual(values=c("FALSE"="#192E41","TRUE"="white"))+theme_pub()+
 theme(axis.line=element_blank(),axis.ticks=element_blank())+
 labs(title="Mouse whole heart   |   Normalized enrichment scores",x=NULL,y=NULL,caption="* BH-adjusted P < 0.05 across 18 tests")
main=((a|b)/cplot)+plot_layout(heights=c(1,1.05))+plot_annotation(tag_levels="a")
save_bundle(main,file.path(dest,"Fig5_ECM"),183,139)
s=load_table("shared_genes")
long=stack(s[c("TOF","ICM","DCM")])
long$gene=factor(rep(s$gene,3),levels=rev(s$gene))
h=ggplot(long,aes(ind, gene,fill=values))+geom_tile(colour="white")+
 scale_fill_gradient2(low="#17658D",mid="#F4F5F6",high="#E99B66",limits=c(-2.5,2.5))+
 geom_text(aes(label=sprintf("%.2f",values)),size=2.55)+theme_pub()+
 theme(axis.line=element_blank(),axis.ticks=element_blank())+
 labs(title="Shared genes",subtitle="Mean log2 expression difference",x=NULL,y=NULL)
f=load_table("4_samples")
f$x=f$target_endo-ave(f$target_endo,f$group)
f$y=f$ecm-ave(f$ecm,f$group)
j=ggplot(f,aes(x,y,shape=group,colour=group))+
 geom_hline(yintercept=0,colour="#D8DFE2")+geom_vline(xintercept=0,colour="#D8DFE2")+
 geom_point(size=2.5)+scale_colour_manual(values=c(NF="#69757C",pRV="#1677A8",RVF="#D55E00"))+
 theme_pub()+theme(legend.position="bottom",legend.title=element_blank())+
 labs(title="Adult RV donors",subtitle="Group-centered values, n = 11",x="Endothelial C1QTNF9",y="Fibroblast ECM score")
save_bundle((h|j)+plot_annotation(tag_levels="a"),file.path(dest,"FigS9_ECM"),183,92)
