# From repository root with Rscript analysis/jmcc_fig5_final/fig5.R export
# SciPilot data profiles, design and statistical reasoning are in contract.md.
d <- "analysis/jmcc_fig5_final"
src <- readLines("scripts/40_redesign_fig1_fig6.R")
stopifnot(grepl("^pal <-",src[22]),grepl("^}",src[74]))
eval(parse(text=src[c(6:13,22:74)]))
revision_fig1 <- TRUE
x <- read.delim(file.path(d,"stats/plot.tsv"))
f <- read.delim(file.path(d,"forest/plot.tsv"))
g <- c("NF","pRV","RVF")
x$group <- factor(x$group,g)
x$id <- as.numeric(x$group)
z <- subset(x,group!="NF")
stopifnot(all(table(x$group)==c(28,73,32)),nrow(z)==105,all(complete.cases(z)),
          all(is.na(x$score_resid[x$id==1])),all(f$n==c(26,313,105)),
          abs(cor(z$score_resid,z$target_resid)-f$r[3])<1e-10)
cols <- c(NF="#65757E",pRV="#1076AA",RVF="#C3530A")
sh <- c(NF=15,pRV=16,RVF=17)
ink <- pal[["ink"]]
faint <- "#E3E9EC"
base <- theme_pub()+theme(
  panel.grid.major.y=element_line(linewidth=.23,colour=faint),
  axis.title=element_text(size=8.2),axis.text=element_text(size=7.6),
  plot.title=element_text(size=9,face="bold",margin=margin(b=3)),
  plot.subtitle=element_text(size=7.6,colour=pal[["conclusion"]],margin=margin(b=6)),
  plot.tag=element_text(size=10,face="bold"),plot.tag.position=c(.008,.995),
  plot.tag.location="plot",plot.title.position="plot",
  plot.margin=margin(6,7,5,8))
tagged <- function(p,t) p+labs(tag=t)+theme(plot.tag=element_text(hjust=0,vjust=1),
      plot.title=element_text(margin=margin(l=14,b=4)),plot.subtitle=element_text(margin=margin(l=14,b=6)))
set.seed(50417)
x$j <- x$id+runif(nrow(x),.087,.365)
rain <- function(v,title,subtitle,ylab,br,lim,tag){
  x$val <- x[[v]]
  bw <- bw.nrd0(x$val)
  segments <- split(x,x$id)
  den <- do.call(rbind,lapply(segments,function(q){
    i <- q$id[1]
    s <- density(q$val,bw=bw,from=min(q$val),to=max(q$val),n=240)
    data.frame(group=g[i],ax=c(i-.08,i-.08-.31*s$y/max(s$y),i-.08),
               ay=c(min(s$x),s$x,max(s$x)))
  }))
  boxes <- do.call(rbind,lapply(segments,function(q){
    qs <- unname(quantile(q$val,c(.25,.5,.75)))
    data.frame(id=q$id[1],lo=qs[1],med=qs[2],hi=qs[3])
  }))
  p <- ggplot()+
    geom_polygon(data=den,aes(ax,ay,group=group,fill=group,colour=group),alpha=.25,linewidth=.31)+
    geom_rect(data=boxes,aes(xmin=id-.043,xmax=id+.043,ymin=lo,ymax=hi),
              fill="white",colour=ink,linewidth=.36)+
    geom_segment(data=boxes,aes(x=id-.049,xend=id+.049,y=med,yend=med),linewidth=.65,colour=ink)+
    geom_point(data=x,aes(j,val,colour=group,shape=group),size=1.55,alpha=.76,stroke=0)+
    scale_shape_manual(values=sh)+scale_colour_manual(values=cols)+scale_fill_manual(values=cols)+
    scale_x_continuous(breaks=1:3,labels=c("Donors\nn = 28","Preserved RV\nn = 73","RV failure\nn = 32"),
                       limits=c(.52,3.48),expand=c(0,0))+
    scale_y_continuous(breaks=br,limits=lim,expand=c(0,0))+
    labs(title=title,subtitle=subtitle,x=NULL,y=ylab)+base
  stopifnot(nrow(ggplot_build(p)$data[[4]])==133)
  tagged(p,tag)
}
a <- rain("score","Expression of the 11 shared genes","Adult right ventricle, 133 participants",
          "11-gene score (mean z score)",seq(-2,1.5,.5),c(-2,1.68),"a")
b <- rain("target_log2",expression(bolditalic(C1QTNF9)~bold("expression")),
          "Adult right ventricle, 133 participants",expression(log[2]*"(normalized count + 1)"),
          seq(0,10,2),c(-.4,10),"b")
s <- coef(lm(target_resid~score_resid,z))
p <- ggplot(z,aes(score_resid,target_resid))+
  geom_hline(yintercept=0,colour="#A0ADB4",linewidth=.27)+
  geom_vline(xintercept=0,colour="#A0ADB4",linewidth=.27)+
  geom_point(aes(colour=group,shape=group),size=1.85,stroke=.1,alpha=.8)+
  geom_segment(data=data.frame(x1=min(z$score_resid),x2=max(z$score_resid)),
               aes(x=x1,xend=x2,y=s[1]+s[2]*x1,yend=s[1]+s[2]*x2),inherit.aes=FALSE,linewidth=.49,colour=ink)+
  scale_shape_manual(values=sh,breaks=g[-1],labels=c("Preserved RV","RV failure"),name=NULL)+
  scale_colour_manual(values=cols,breaks=g[-1],labels=c("Preserved RV","RV failure"),name=NULL)+
  scale_y_continuous(breaks=seq(-6,3,1.5),limits=c(-6.75,3.4),expand=c(0,0))+
  scale_x_continuous(breaks=seq(-2,1,.5),limits=c(-2.08,1.17),expand=c(0,0))+
  labs(title="Association in 105 patients",subtitle="Adjusted for RV status and 21 surrogate variables",
       x="11-gene score residual",y=expression(italic(C1QTNF9)~"expression residual"))+base+
  theme(legend.position="inside",legend.position.inside=c(.97,.055),legend.justification=c(1,0),
    legend.margin=margin(0,0,0,0),legend.key.size=unit(3.7,"mm"),legend.text=element_text(size=7.3))
stopifnot(nrow(ggplot_build(p)$data[[3]])==105,abs(s[2]-1.09580555)<1e-7)
cc <- tagged(p,"c")
f$y <- 3:1
f$row <- c("TOF RV","LV cohort","Adult RV")
f$lab <- sprintf("%.3f [%.3f, %.3f]",f$r,f$lo,f$hi)
f$lab <- gsub("-","−",f$lab,fixed=TRUE)
# Only the middle x-region is quantitative; text columns share exact row baselines.
p <- ggplot(f,aes(y=y))+
  geom_segment(aes(x=-.5,xend=.7,yend=y),linewidth=.27,colour=faint)+
  annotate("segment",x=0,xend=0,y=.45,yend=3.45,linewidth=.36,linetype="dashed",colour="#73828B")+
  geom_segment(aes(x=lo,xend=hi,yend=y),linewidth=.62,colour=pal[["conclusion"]])+
  geom_point(aes(x=r),shape=21,fill=pal[["conclusion"]],colour="white",size=2.75,stroke=.42)+
  geom_text(aes(x=-1.36,label=row),hjust=0,size=2.62,family="Arial",colour=ink)+
  geom_text(aes(x=-.62,label=n),hjust=1,size=2.62,family="Arial",colour=ink)+
  geom_text(aes(x=1.88,label=lab),hjust=1,size=2.47,family="Arial",colour=ink)+
  annotate("text",x=c(-1.36,-.62,1.88),y=3.75,hjust=c(0,1,1),label=c("Cohort","n","r  [95% CI]"),
           family="Arial",fontface="bold",size=2.68,colour=ink)+
  annotate("segment",x=-.5,xend=.7,y=.41,yend=.41,linewidth=.35,colour=ink)+
  annotate("segment",x=c(-.5,0,.5),xend=c(-.5,0,.5),y=.41,yend=.35,linewidth=.31,colour=ink)+
  annotate("text",x=c(-.5,0,.5),y=.19,label=c("−0.5","0","0.5"),
           family="Arial",size=2.46,colour=ink)+
  scale_x_continuous(limits=c(-1.39,1.9),expand=c(0,0))+scale_y_continuous(limits=c(.02,3.98),expand=c(0,0))+
  labs(title="Associations in human myocardium",subtitle="Cohort-specific adjustment and bootstrap intervals",
       x="Adjusted Pearson correlation",y=NULL)+base+
  theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text=element_blank(),panel.grid=element_blank())
dd <- tagged(p,"d")
fig <- wrap_plots(a,b,cc,dd,ncol=2,heights=c(1,1))
height <- 143
ragg::agg_png(file.path(d,"preview.png"),width=183,height=height,units="mm",res=165,background="white")
print(fig)
dev.off()
pix <- png::readPNG(file.path(d,"preview.png"))
png::writePNG(.2126*pix[,,1]+.7152*pix[,,2]+.0722*pix[,,3],file.path(d,"grey.png"))
if ("export" %in% commandArgs(TRUE)) save_bundle(fig,file.path(d,"Figure_5"),183,height,600)
print(sessionInfo())
