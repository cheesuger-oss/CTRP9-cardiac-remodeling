source("analysis/jmcc_revision9/other/theme.R")
J="analysis/jmcc_recheck"
tag=theme(plot.tag=element_text(size=10,face="bold",family="Arial"))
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
a=forest(m,"LV slopes for the 788-gene score","Slope (95% CI)")+geom_hline(yintercept=3.5,colour="#D1D9DD")
d=load_table("1_compare")
d$value=d$delta
d$lower=d$lo
d$upper=d$hi
labs=c("11 genes, adjusted","11 genes, pooled","282 genes, adjusted","282 genes, pooled")
d$label=factor(labs,levels=rev(labs))
b=forest(d,"RV minus LV correlations","Correlation difference (RV minus LV)")
 loc=read.delim('analysis/external_validation/GSE345646/results/C1QTNF9_celltype_localization.tsv')
 loc$label=reorder(gsub('_',' ',loc$cell_type),loc$donors_nonzero)
 lc=ggplot(loc,aes(donors_nonzero,label))+geom_segment(aes(x=0,xend=donors_nonzero,yend=label),colour='#C5D8DC',linewidth=1)+geom_point(aes(colour=donors_nonzero==11),size=2)+scale_colour_manual(values=c('#557E8A','#007967'))+geom_text(aes(x=14,label=sprintf('%.2f',C1QTNF9_CPM)),size=2.45)+scale_y_discrete(expand=expansion(add=c(.65,1.4)))+annotate('text',x=14,y=10.87,label='CPM',size=2.45,fontface=2)+scale_x_continuous(breaks=c(0,3,6,9,11),limits=c(0,15))+theme_pub()+labs(title='Adult RV expression by cell type',x='Participants with detectable C1QTNF9 (of 11)',y=NULL)
 z=read.delim(file.path(J,'convergence.tsv'))[4:6,];z$y=3:1
 ld=ggplot(z)+geom_vline(xintercept=0,linetype=2,colour='#83949C')+
 geom_segment(aes(x=0,xend=NES,y=y,yend=y,colour=NES>0),linewidth=1.25)+
 geom_point(aes(x=NES,y=y,colour=NES>0),size=2)+scale_colour_manual(values=c('#1677A8','#BD550B'))+
 geom_text(aes(x=3.45,y=y,label=sprintf('%.3g',q)),size=2.6)+annotate('text',x=3.45,y=3.52,label='BH P',fontface=2,size=2.55)+
 scale_y_continuous(breaks=3:1,labels=c('pRV vs NF','RVF vs NF','RVF vs pRV'),limits=c(.42,3.85))+
 scale_x_continuous(breaks=-2:2,limits=c(-2.25,4.12))+theme_pub()+labs(title='Adult RV perturbation signature',subtitle='51 mapped genes, converged ranks',x='Normalized enrichment score',y=NULL)
 o=wrap_plots(a,b,lc,ld,ncol=2)+plot_annotation(tag_levels='a') & tag
stopifnot(nrow(m)==7,nrow(d)==4,nrow(loc)==10,nrow(z)==3)
render_plot(o,"S10",145)
 w=read.delim(file.path(J,'rv4_descriptive.tsv'))
 stopifnot(nrow(w)==5)
 wa=ggplot(w,aes(pearson_r_TOF,reorder(module,pearson_r_TOF)))+
 geom_vline(xintercept=0,col='grey65')+
 geom_segment(aes(x=0,xend=pearson_r_TOF,yend=reorder(module,pearson_r_TOF)),colour='#80969F',linewidth=1.3)+
 geom_text(aes(x=.85,label=sprintf('%+.3f',pearson_r_TOF)),colour='#273942',size=2.65)+
 scale_x_continuous(limits=c(-1,1.1),breaks=c(-1,-.5,0,.5,1))+
 labs(title="TOF network across ventricular samples",subtitle="30 specimens from 26 people (4 paired donors)",x="Descriptive Pearson r with TOF status",y=NULL)+theme_pub()
l=read.delim("analysis/ecm_followup/2_samples.tsv")
stopifnot(nrow(l)==313,abs(cor(l$target,l$score)-.374)<.0005)
l$group=factor(l$group,c("NF","ICM","DCM"))
wc=ggplot(l,aes(score,target))+geom_point(aes(colour=group,shape=group),size=1.4,alpha=.72,stroke=0)+
  geom_smooth(method='lm',formula=y~x,se=FALSE,colour='#223644',linewidth=.5)+
  scale_colour_manual(values=c(DCM='#1479A2',ICM='#C55313',NF='#687883'))+
  scale_shape_manual(values=c(DCM=16,ICM=17,NF=15))+theme_pub()+
  theme(legend.position="bottom",legend.title=element_blank(),legend.margin=margin(0,0,0,0))+
  labs(title="Left ventricular coexpression",subtitle="313 hearts, Pearson r = 0.374",x="788-gene module score",y=expression(italic(C1QTNF9)~"expression"))
render_plot((wa|wc)+plot_annotation(tag_levels="a") & tag,"S11",88)
print(sessionInfo())
