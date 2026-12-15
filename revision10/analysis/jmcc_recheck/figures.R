J='analysis/jmcc_recheck';dest='analysis/major_revision'
base=readLines('scripts/40_redesign_fig1_fig6.R')
base[16]="root=normalizePath('.')"
eval(parse(text=base[1:74]))
revision_fig1=TRUE
export=function(o,stem,ht){
 save_bundle(o,file.path(dest,stem),183,ht)
 ragg::agg_png(file.path(J,paste0(stem,'.png')),width=183,height=ht,units="mm",res=119)
 print(o);dev.off()
}
if(!length(args)||'1'%in%args){
 start=grep('^cards <- data.frame',base)
 end=grep('^fig1_stem <- ',base)-1L
 stopifnot(length(start)==1L,length(end)==1L,start<end)
 eval(parse(text=base[start:end]))
 export(p1,'Fig1_study_design',105)
}
tag=theme(plot.tag=element_text(size=9,face='bold',family='Arial'))
if(!length(args)||'3'%in%args){
 t=read.delim('analysis/rat_marker_sensitivity_summary.tsv')
 make=function(id,title){
  d=subset(t,dataset==id)
  d$y=rev(seq_len(nrow(d)))
  d$left=tanh(atanh(d$pearson_r_full)-qnorm(.975)/sqrt(d$n_full-3))
  d$right=tanh(atanh(d$pearson_r_full)+qnorm(.975)/sqrt(d$n_full-3))
  ggplot(d)+geom_hline(yintercept=d$y,colour='#EAEFF1')+geom_vline(xintercept=0,linetype=2,colour='#7D8C94')+
  geom_segment(aes(x=left,xend=right,y=y+.15,yend=y+.15),colour='#AF510C',linewidth=.48)+
  geom_point(aes(x=pearson_r_full,y=y+.15),colour='#AF510C',size=1.5)+
  geom_segment(aes(x=group_adjusted_partial_ci_low,xend=group_adjusted_partial_ci_high,y=y-.15,yend=y-.15),colour='#146A92',linewidth=.48)+
  geom_point(aes(x=group_adjusted_partial_r,y=y-.15),colour='#146A92',shape=15,size=1.6)+
  geom_text(aes(x=1.34,y=y+.15,label=sprintf("%.3f",pearson_fdr_bh)),size=2.43,colour='#984514')+
  geom_text(aes(x=1.34,y=y-.15,label=sprintf("%.3f",group_adjusted_partial_fdr_bh)),size=2.43,colour='#146A92')+
  annotate('text',x=1.34,y=nrow(d)+.66,label='BH P',size=2.6,fontface=2)+
  scale_y_continuous(breaks=d$y,labels=d$marker,limits=c(.46,nrow(d)+.9))+
  scale_x_continuous(breaks=seq(-1,1,.5),limits=c(-1.08,1.56))+
  theme_pub()+theme(axis.text.y=element_text(face='italic',size=8),plot.subtitle=element_text(size=7.2))+
  labs(title=title,subtitle='Circles: pooled     Squares: group-adjusted',x='Pearson r (95% CI)',y=NULL)
 }
 o=(make('GSE210180','Pulmonary artery banding   (n = 6)')|make('GSE119754','Monocrotaline   (n = 11)'))+plot_annotation(tag_levels='a') & tag
 export(o,'Fig3_adjusted_correlations',139)
}
if(!length(args)||'4'%in%args){

 w=read.delim(file.path(J,'rv4_descriptive.tsv'))
 stopifnot(nrow(w)==5)
 wa=ggplot(w,aes(pearson_r_TOF,reorder(module,pearson_r_TOF)))+
 geom_vline(xintercept=0,col='grey65')+
 geom_segment(aes(x=0,xend=pearson_r_TOF,yend=reorder(module,pearson_r_TOF)),colour='#80969F',linewidth=1.3)+
 geom_text(aes(x=.85,label=sprintf('%+.3f',pearson_r_TOF)),colour='#273942',size=2.65)+
 scale_x_continuous(limits=c(-1,1.1),breaks=c(-1,-.5,0,.5,1))+
 labs(title="TOF network across ventricular samples",subtitle="30 specimens from 26 people (4 paired donors)",x="Descriptive Pearson r with TOF status",y=NULL)+theme_pub()
 x=read.delim(file.path(J,'rv4_participants.tsv'))
 x$g=match(x$group,c('NH','TOF'))
 eff=read.delim(file.path(J,'rv4_summary.tsv'))
 stopifnot(nrow(x)==26, !anyDuplicated(x$sample), all(table(x$g)==c(4,22)))
 x$display_jitter=0
 for(group in 1:2){
  ix=which(x$g==group)
  ix=ix[order(x$score[ix])]
  x$display_jitter[ix]=rep(c(-.12,.03,.17,-.04,.10,-.19,.22),length.out=length(ix))-.07
 }
 mm=aggregate(score~g,x,mean)
 wb=ggplot(x,aes(g,score))+geom_point(aes(x=g+display_jitter,colour=factor(g)),size=1.7)+
 geom_segment(data=mm,aes(x=g+.20,xend=g+.39,yend=score),linewidth=.67,colour='#243B4B')+
 scale_colour_manual(values=c('#697E89','#147BA0'))+scale_x_continuous(breaks=1:2,labels=c('Donor RV (4)','TOF RV (22)'),limits=c(.55,2.45))+
 labs(title="Fixed 79-gene score in RV samples",subtitle=sprintf("Mean difference %.2f (95%% CI %.2f to %.2f)",eff$difference,eff$bootstrap_lo,eff$bootstrap_hi),y="ME4 score",x=NULL)+theme_pub()
 l=read.delim('analysis/ecm_followup/2_samples.tsv')
 wc=ggplot(l,aes(score,target))+geom_point(aes(colour=group,shape=group),alpha=.76,size=1.15)+geom_smooth(method='lm',formula=y~x,se=FALSE,colour='#303941',linewidth=.55)+
 scale_colour_manual(values=c(DCM='#9962A5',ICM='#D55E00',NF='#2088A0'))+theme_pub()+theme(legend.position='bottom',legend.title=element_blank(),legend.margin=margin(0,0,0,0))+
 labs(title='LV co-expression',subtitle='313 hearts, r = 0.374',x='Module 3 score excluding C1QTNF9',y='C1QTNF9 expression')
 s=read.delim(file.path(J,'membership.tsv'))
 h=stack(s[c('TOF','ICM','DCM')]);h$gene=factor(rep(ifelse(s$NABA==1,paste0(s$gene,' *'),s$gene),3),levels=rev(ifelse(s$NABA==1,paste0(s$gene,' *'),s$gene)))
 wd=ggplot(h,aes(ind,gene,fill=values))+geom_tile(colour='white')+geom_text(aes(label=sprintf('%.2f',values),colour=values>1.5),size=2.4)+scale_colour_manual(values=c('#223542','white'))+
 scale_fill_gradient(low='#F5F8F8',high='#146A69')+theme_pub()+theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text.y=element_text(face='italic'),plot.caption=element_text(size=7))+
 labs(title="11 shared genes",subtitle="Disease minus donor, log2 scale",caption="* NABA matrisome     Overlap P = 0.000539",x=NULL,y=NULL)
 o=wrap_plots(wa,wb,wc,wd,ncol=2,heights=c(.92,1.2))+plot_annotation(tag_levels='a') & tag
 export(o,'Fig4_WGCNA',160)
}
if(!length(args)||any(c('5','6')%in%args)){
 e=readLines('analysis/ecm_followup/figures.R')
 eval(parse(text=e[6:34]))
 if(!length(args)||'5'%in%args){
 loc=read.delim('analysis/external_validation/GSE345646/results/C1QTNF9_celltype_localization.tsv')
 loc$label=reorder(gsub('_',' ',loc$cell_type),loc$donors_nonzero)
 lc=ggplot(loc,aes(donors_nonzero,label))+geom_segment(aes(x=0,xend=donors_nonzero,yend=label),colour='#C5D8DC',linewidth=1)+geom_point(aes(colour=donors_nonzero==11),size=2)+scale_colour_manual(values=c('#557E8A','#007967'))+geom_text(aes(x=14,label=sprintf('%.2f',C1QTNF9_CPM)),size=2.45)+scale_y_discrete(expand=expansion(add=c(.65,1.4)))+annotate('text',x=14,y=10.87,label='CPM',size=2.45,fontface=2)+scale_x_continuous(breaks=c(0,3,6,9,11),limits=c(0,15))+theme_pub()+labs(title='Adult RV: C1QTNF9 detection',x='Donors with detectable C1QTNF9 (of 11)',y=NULL)
 z=read.delim(file.path(J,'convergence.tsv'))[4:6,];z$y=3:1
 ld=ggplot(z)+geom_vline(xintercept=0,linetype=2,colour='#83949C')+
 geom_segment(aes(x=0,xend=NES,y=y,yend=y,colour=NES>0),linewidth=1.25)+
 geom_point(aes(x=NES,y=y,colour=NES>0),size=2)+scale_colour_manual(values=c('#1677A8','#BD550B'))+
 geom_text(aes(x=3.45,y=y,label=sprintf('%.3g',q)),size=2.6)+annotate('text',x=3.45,y=3.52,label='BH P',fontface=2,size=2.55)+
 scale_y_continuous(breaks=3:1,labels=c('pRV vs NF','RVF vs NF','RVF vs pRV'),limits=c(.42,3.85))+
 scale_x_continuous(breaks=-2:2,limits=c(-2.25,4.12))+theme_pub()+labs(title='Adult RV: 67-gene signature',subtitle='51 mapped genes, converged ranks',x='Normalized enrichment score',y=NULL)
 o=wrap_plots(a,b,lc,ld,ncol=2)+plot_annotation(tag_levels='a') & tag
 export(o,'Fig5_ECM',145)
 }
 if(!length(args)||'6'%in%args){
 p$label=factor(as.character(p$label),levels=c("Matrisome","TGF-beta signaling","Focal adhesion","ECM receptors","Collagen formation","ECM organization"))
 cplot$data=p
 ee=readLines('analysis/ecm_specificity/fig6.R')
 ee=sub('y = 0.20','y = 0.17',ee,fixed=TRUE);ee=sub('ymin = 0.12','ymin = 0.065',ee,fixed=TRUE);ee=sub('yend = 0.47','yend = 0.51',ee,fixed=TRUE)
 eval(parse(text=ee[75:(grep('^p6=',ee)-1)]))
 o=wrap_plots(p_gain,p_loss,p3,p4,cplot,design="AB\nCD\nEE",widths=c(1.36,1),heights=c(1.03,1.18,.85))+plot_annotation(tag_levels='a') & tag
 export(o,'Fig6_ECM',201)
 }
}
if(!length(args)||'9'%in%args){
 e=readLines('analysis/ecm_followup/figures.R')
 eval(parse(text=e[c(6:34,45:52)]))
 a=merge(read.delim(file.path(J,'independent_PC.tsv')),read.delim('analysis/ecm_specificity/scores.tsv'))
 print(cor(a$score,a$all));stopifnot(nrow(a)==313,abs(cor(a$score,a$all)-.564)<.001)
 h=ggplot(a,aes(all,score))+geom_point(size=1.3,alpha=.55,colour='#17658D')+theme_pub()+labs(title='LV module orientation',subtitle='Pearson r = 0.564, n = 313',x='Mean standardized expression',y='Oriented PC1 (SD)')
 export(((h|j)+plot_annotation(tag_levels='a')) & tag,'FigS9_ECM',92)
}
