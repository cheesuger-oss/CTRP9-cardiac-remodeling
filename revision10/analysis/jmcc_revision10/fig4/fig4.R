#!/usr/bin/env Rscript
# From project root or extracted source bundle:
# Rscript analysis/jmcc_revision10/fig4/fig4.R [export]
# Uses deposited analytical results and the original cohort-wide standardization.
suppressPackageStartupMessages({
 library(ggplot2)
 library(grid)
 library(patchwork)
 library(svglite)
 library(ragg)
 library(png)
})
options(warn=2)
dest <- "analysis/jmcc_revision10/fig4"
get <- function(dir,file) read.delim(file.path("analysis",dir,paste0(file,".tsv")),stringsAsFactors=FALSE)
rv <- get('jmcc_recheck','rv4_participants')
rv_est <- get('jmcc_recheck','rv4_summary')
h <- get('jmcc_recheck','membership')
g <- subset(get('ecm_followup','1_gene'),kind=="gene")
l <- get('ecm_followup','1_LV')
r <- get('ecm_followup','1_RV')
est <- subset(get('ecm_followup','1_compare'),score=="shared")
patients <- get('jmcc_revision9/stats','correlations')
tests <- get('jmcc_revision9/stats','tests')
overlap <- read.delim('analysis/wgcna_ECM_module_overlap_summary.tsv')
stopifnot(nrow(overlap)==1,overlap$universe_intersection_n==3690,
          overlap$GSE36761_module4_total_n==79,overlap$GSE57338_module3_total_n==789,
          overlap$GSE36761_module4_in_universe_n==29,overlap$GSE57338_module3_in_universe_n==473,
          overlap$shared_n==nrow(h),all(h$NABA %in% 0:1),!anyDuplicated(h$gene))
stopifnot(nrow(h)==11, sum(h$NABA)==4, nrow(rv)==26L, !anyDuplicated(rv$sample),
 all(table(rv$group)==c(4,22)),setequal(rv$sample,r$sample),nrow(l)==313,
 identical(as.integer(table(l$group)), c(82L,95L,136L)), !anyDuplicated(l$sample),
 sum(r$group=="TOF")==22L,all(tests$Holm==1),nrow(est)==2,
 all(patients$n==c(177,22,136,95,82)),all(patients$valid==10000))
for (grp in c("TOF","ICM","DCM")){
  d <- subset(g,cohort==if(grp=="TOF") "RV" else "LV")
  d <- d[match(h$gene,d$gene),]
  stopifnot(identical(d$gene,h$gene),max(abs((d[[grp]]-d[[if(grp=="TOF")"NH" else "NF"]])-h[[grp]]))<1e-10)
}
stopifnot(sum(apply(h[c("TOF","ICM","DCM")]>0,1,all))==10)
neg <- function(x) gsub("-", "−", x, fixed=TRUE)
tick <- function(x) neg(as.character(x))
fmt <- function(x,k=3) neg(sprintf(paste0("%.",k,"f"),x))
ink <- "#202D39"
accent <- "#344E65"
gray <- "#72818D"
pal <- c(NF="#697B87",ICM="#CF5609",DCM="#0B73AA",TOF="#007D72")
symbols <- c(NF=15,ICM=17,DCM=16,TOF=18)
sizes <- c(NF=1.03,ICM=1.38,DCM=1.18,TOF=1.95)
base <- theme_classic(base_size=8.2,base_family="Arial")+
 theme(plot.margin=margin(5,8,4,7),axis.ticks.length=unit(1.0,"mm"),
       axis.line=element_line(linewidth=.31,colour=ink),axis.ticks=element_line(linewidth=.29,colour=ink),
       axis.title.x=element_text(size=7.7,colour=ink,margin=margin(t=2.5)),
       axis.title.y=element_text(size=7.7,colour=ink,margin=margin(r=2.5)),
       axis.text=element_text(size=7.2,colour=ink),plot.title.position="plot",
       plot.tag.position=c(.005,.998),plot.tag.location="plot",
       plot.tag=element_text(size=10.3,face="bold",colour=ink,hjust=0,vjust=1),
       plot.title=element_text(size=9,face="bold",colour=ink,margin=margin(b=3,l=15)),
       plot.subtitle=element_text(size=7.6,colour=accent,margin=margin(b=4,l=15)),
       legend.position="none",
       panel.grid.major.y=element_line(colour="#E5EAEE",linewidth=.26))
rv$xx <- ifelse(rv$group=="NH",1,2)
rv$offset <- ave(rv$score,rv$group,FUN=function(y){
  c(-.055,.05,-.16,.135,-.108,.004,.092,-.195,.195)[(rank(y,ties.method="first")-1)%%9+1]
})
rv$grp <- ifelse(rv$group=="NH","NF","TOF")
means <- aggregate(score~xx,data=rv,mean)
stopifnot(abs(diff(means$score)-rv_est$difference)<1e-9)
a <- ggplot(rv,aes(x=xx,y=score))+
  geom_point(aes(x=xx+offset-.065,colour=grp,shape=grp),size=1.9)+
  geom_segment(data=means,aes(x=xx+.16,xend=xx+.36,yend=score),colour=ink,linewidth=.72,lineend="round")+
  geom_text(data=means,aes(x=xx+.26,y=score+1.48,label=fmt(score,2)),family="Arial",size=2.54,fontface="bold",colour=ink)+
  scale_colour_manual(values=pal)+scale_shape_manual(values=symbols)+
  scale_y_continuous(breaks=seq(-10,15,5),limits=c(-10.55,15.45),expand=c(0,0),labels=tick)+
  scale_x_continuous(breaks=1:2,labels=c("Adult donor RV  (n = 4)","TOF RV  (n = 22)"),limits=c(.55,2.48),expand=c(0,0))+
  labs(tag="a",title="ME4 scores in right ventricles",
       subtitle=sprintf("The original network included RV and LV tissue\nMean difference %.2f  (95%% CI %.2f to %.2f)",rv_est$difference,rv_est$bootstrap_lo,rv_est$bootstrap_hi),
       y="79-gene ME4 score",x=NULL)+base+
  theme(axis.text.x=element_text(size=7.7,margin=margin(t=4)))
stopifnot(nrow(ggplot_build(a)$data[[1]])==26)
m <- stack(h[c("TOF","ICM","DCM")])
m$gene <- factor(rep(h$gene,3),levels=rev(h$gene))
stopifnot(all(is.finite(m$values)), max(abs(m$values))<=2.5)
members <- data.frame(gene=factor(h$gene,levels=rev(h$gene)),member=h$NABA==1)
module_line <- sprintf("TOF ME4 (%d genes) and LV module 3 (%d genes)",
                       overlap$GSE36761_module4_total_n,overlap$GSE57338_module3_total_n)
b <- ggplot(m,aes(as.numeric(ind),gene))+
  geom_tile(aes(fill=values),colour="white",linewidth=.22,width=1,height=1)+
  geom_text(aes(label=fmt(values,2),colour=values>=1.65),family="Arial",size=2.47)+
  geom_tile(data=members,aes(x=.03,y=gene),inherit.aes=FALSE,width=.80,height=1,
        fill="#F2F5F7",colour="white",linewidth=.22)+
  geom_text(data=members,aes(x=.03,y=gene,label=ifelse(member,"Yes","No"),
        fontface=ifelse(member,"bold","plain")),inherit.aes=FALSE,
        colour=accent,family="Arial",size=2.50)+
  scale_colour_manual(values=c("TRUE"="white","FALSE"="#090E13"))+
  scale_fill_gradient2(low="#D55E00",mid="#F8FAFB",high="#00444F",limits=c(-2.5,2.5),
     breaks=c(-2.5,0,2.5),labels=tick,name=NULL,guide=guide_colorbar(display="rectangles",nbin=100,barwidth=unit(2.15,"mm"),
      barheight=unit(23,"mm"),ticks=FALSE,direction="vertical",title.position="top"))+
  scale_y_discrete(expand=c(0,0))+
  scale_x_continuous(breaks=c(.03,1:3),labels=c("NABA","TOF","ICM","DCM"),limits=c(-.38,3.505),expand=c(0,0))+
  labs(tag="b",title="11 genes shared by the two modules",
       subtitle=paste(module_line,"Mean log2 expression difference from donors",sep="\n"),x=NULL,y=NULL)+base+
  guides(colour="none")+
  theme(axis.line=element_blank(),axis.ticks=element_blank(),panel.grid=element_blank(),
       axis.ticks.length=unit(0,"pt"),axis.text.y=element_text(face="italic",size=7.08),
       axis.text.x=element_text(size=7.5),legend.position="right",
       legend.box.spacing=unit(2.4,"mm"),legend.margin=margin(0,0,0,0),
       legend.text=element_text(size=7.0),legend.title=element_text(size=7.2))
rows <- ggplot_build(b)$data
stopifnot(nrow(rows[[1]])==33,nrow(rows[[4]])==11,
          identical(as.numeric(rows[[4]]$y),as.numeric(rows[[2]]$y[1:11])),
          identical(rows[[4]]$label,ifelse(h$NABA==1,"Yes","No")))
center <- function(d){
  d$target <- d$target-ave(d$target,d$group)
  d$shared <- d$shared-ave(d$shared,d$group)
  d
}
subtitle <- function(k) {
 q <- patients[patients$group==k,]
 stopifnot(nrow(q)==1)
 paste0("n = ",q$n,"    r = ",fmt(q$r),"  (95% CI ",fmt(q$lo)," to ",fmt(q$hi),")")
}
scatter <- function(d,tag,title,sub,r0,adj=FALSE,tof=FALSE){
  stopifnot(all(is.finite(d$shared)),all(is.finite(d$target)),abs(cor(d$shared,d$target)-r0)<1e-10)
  # Draw diagnoses in a deterministic interleaved order to avoid layering by diagnosis.
  d <- d[order((seq_len(nrow(d))*.61803398875)%%1),]
  xl <- if(tof)c(-1.34,1.76) else c(-1.49,3.08)
  yl <- if(adj)c(-2.16,2.10) else if(tof)c(2.85,6.9) else c(2.4,6.66)
  stopifnot(min(d$shared)>xl[1],max(d$shared)<xl[2],min(d$target)>yl[1], max(d$target)<yl[2])
  xlabs <- if(adj)"Centered 11-gene score" else "11-gene score"
  ylabs <- if(adj) expression("Centered"~italic("C1QTNF9")) else expression(italic("C1QTNF9")~"expression")
  p <- ggplot(d,aes(shared,target))+
    geom_point(aes(colour=group,size=group,shape=group),alpha=if(tof).85 else .71)+
    geom_smooth(method="lm",formula=y~x,se=FALSE,linewidth=.56,colour="#132D42",lineend="round")+
    scale_colour_manual(values=pal)+scale_shape_manual(values=symbols)+scale_size_manual(values=sizes)+
    scale_x_continuous(breaks=if(tof)seq(-1,1.5,.5) else -1:3,limits=xl,expand=c(0,0),labels=tick)+
    scale_y_continuous(breaks=if(adj)-2:2 else 3:7,limits=yl,expand=c(0,0),labels=tick)+
    labs(tag=tag,title=title,subtitle=sub,x=xlabs,y=ylabs)+base
  built <- ggplot_build(p)$data
  stopifnot(nrow(built[[1]])==nrow(d),all(is.finite(built[[1]]$x)),all(is.finite(built[[1]]$y)),
            all(built[[2]]$group==-1),all(is.finite(built[[2]]$y)))
  p
}
raw <- est$LV[!as.logical(est$adjusted)]
adj <- est$LV[as.logical(est$adjusted)]
cc <- scatter(l,"c","All left ventricles",paste0("n = 313    Pooled r = ",fmt(raw)),raw)
dd <- scatter(center(l),"d","Same hearts after diagnosis adjustment",paste0("n = 313    Partial r = ",fmt(adj)),adj,TRUE)
ee <- scatter(center(subset(l,group!="NF")),"e","Left ventricular failure, adjusted for etiology",subtitle("LV_patients"),patients$r[1],TRUE)
ff <- scatter(subset(r,group=="TOF"),"f","Right ventricles of children with TOF",subtitle("TOF"),patients$r[2],FALSE,TRUE)
key <- data.frame(code=names(pal),x=c(.095,.235,.51,.766),
                  label=c("Donors","Ischemic cardiomyopathy","Dilated cardiomyopathy","Tetralogy of Fallot"))
keyp <- ggplot(key,aes(x,.5))+
 geom_point(aes(shape=code,colour=code),size=2)+
 geom_text(aes(label=label),nudge_x=.013,hjust=0,size=2.67,colour=ink,family="Arial")+
 scale_shape_manual(values=symbols)+scale_colour_manual(values=pal)+
 scale_x_continuous(limits=c(0,1),expand=c(0,0))+scale_y_continuous(limits=c(0,1),expand=c(0,0))+
 theme_void()+theme(legend.position="none",plot.margin=margin(0,0,0,0))
fig <- wrap_plots(a,wrap_elements(full=b),keyp,cc,dd,ee,ff,design="AB\nCC\nDE\nFG",heights=c(47,7,36,34))
width_mm <- 180
height_mm <- 180
file <- function(ext,base="Figure_4") file.path(dest,paste0(base,".",ext))
save_png <- function(fn,dpi){
 ragg::agg_png(fn,width=width_mm,height=height_mm,units="mm",res=dpi,background="white")
 print(fig)
 invisible(dev.off())
}
save_png(file("png","preview"),175)
pix <- png::readPNG(file("png","preview"))
png::writePNG(.2126*pix[,,1]+.7152*pix[,,2]+.0722*pix[,,3],file("png","grey"))
if("export" %in% commandArgs(trailingOnly=TRUE)){
 svglite::svglite(file("svg"),width=width_mm/25.4,height=height_mm/25.4,system_fonts=list(sans="Arial"))
 print(fig);dev.off()
 # On macOS use Quartz so that word spaces are native TrueType text.
 # On systems without Quartz, use Cairo with an installed Arial family.
 if (isTRUE(capabilities("aqua"))) {
   grDevices::quartz(type="pdf",file=file("pdf"),width=width_mm/25.4,height=height_mm/25.4,
                     family="Arial",bg="white")
 } else {
   grDevices::cairo_pdf(file("pdf"),width=width_mm/25.4,height=height_mm/25.4,family="Arial")
 }
 print(fig);dev.off()
 ragg::agg_tiff(file("tiff"),width=width_mm,height=height_mm,units="mm",res=600,compression="lzw",background="white")
 print(fig);dev.off()
 save_png(file("png"),600)
}
print(sessionInfo())
