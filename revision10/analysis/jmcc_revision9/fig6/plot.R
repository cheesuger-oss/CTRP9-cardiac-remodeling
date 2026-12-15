#!/usr/bin/env Rscript
# From any directory use Rscript --vanilla PATH/plot.R [preview]
# The six tables next to the script are sufficient. Run extract.R only to
# rebuild those tables from the original analysis in the full project.
suppressPackageStartupMessages({library(grid);library(ragg);library(svglite)})
base <- dirname(normalizePath(sub("^--file=","",grep("^--file=", commandArgs(), value=TRUE)[1])))
get0 <- function(k) read.delim(file.path(base,"input",paste0(k,".tsv")),check.names=FALSE,stringsAsFactors=FALSE)
src <- get0("sources")
stopifnot(all(unname(tools::md5sum(file.path(base,"input",paste0(src$id,".tsv"))))==src$table_md5))
a <- get0("oe"); ko <- get0("ko"); kc <- get0("ko_check"); h <- get0("hearts")
d <- get0("tests"); e <- get0("pathways")
ids <- c("REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION","REACTOME_COLLAGEN_FORMATION",
         "KEGG_ECM_RECEPTOR_INTERACTION","KEGG_FOCAL_ADHESION",
         "KEGG_TGF_BETA_SIGNALING_PATHWAY","NABA_MATRISOME")
labs <- c("ECM organization","Collagen formation","ECM–receptor interaction",
          "Focal adhesion","TGF-β signaling","Matrisome")
arms <- c("gain","KO","KO_direct")
markers <- c("C1qtnf9","Col1a1","Col1a2","Col3a1","Fn1","Postn","Tgfb1","Nppa","Acta1","Myh6")
stopifnot(identical(a$mgi_symbol,markers), identical(ko$gene_symbol,markers[1:4]),
          all(a$n_transcripts[1:4]==1),all(a$FDR[1:4]<.05),all(a$FDR[-(1:4)]>.05),
          all(a$logFC[2:4]<0),round(kc$log2FoldChange,2)==-9.47,is.na(kc$padj),
          identical(d$set,ids),identical(names(h)[-1],ids),!anyDuplicated(h$mouse),nrow(h)==7,
          all(substr(h$mouse,1,3)==c(rep("CTR",4),rep("Luc",3))),
          nrow(e)==18,all(table(e$pathway,e$arm)==1L),setequal(ids,e$pathway),setequal(arms,e$arm),
          sum(e$BH18<.05)==5L, all(e$arm[e$BH18<.05]=="gain"),all(d$exactBH>.05),
          max(abs(colMeans(h[1:4,-1])-colMeans(h[5:7,-1])-d$diff))<1e-10)
# Physical dimensions in millimetres. All coordinates measured from upper left.
W <- 180; H <- 166
ink <- "#1E2F3D"; subcol <- "#435B6D"; grey <- "#657780"; cyan <- "#11749E"
orange <- "#BA500B"; teal <- "#126D5D"; navy <- "#354E75"; pale <- "#E5EBEE"
N <- function(x)unit(x,"mm")
Y <- function(y)unit(H-y,"mm")
num <- function(x,n=2) sub("-","−",formatC(x,format="f",digits=n),fixed=TRUE)
linear <- function(x,xmin,xmax,L,R) {
    stopifnot(all(is.finite(x)),all(x>=xmin-1e-9),all(x<=xmax+1e-9))
    L+(x-xmin)/(xmax-xmin)*(R-L)
}
textboxes <- list()
txt <- function(x,y,label,size=7.5,col=ink,just="centre",face="plain") {
    tg <- textGrob(label,x=N(x),y=Y(y),just=c(just,"centre"),gp=gpar(fontfamily="Arial",fontsize=size,fontface=face,col=col))
    w <- convertWidth(grobWidth(tg),"mm",valueOnly=TRUE)
    h <- convertHeight(grobHeight(tg),"mm",valueOnly=TRUE)
    l <- x - w*switch(just, left=0,centre=.5,right=1)
    stopifnot(l>=0,l+w<=W,y-h/2>0,y+h/2<H)
    textboxes[[length(textboxes)+1L]] <<- data.frame(label=label,left=l,right=l+w,top=y-h/2,bottom=y+h/2,pt=size)
    grid.draw(tg)
}
line <- function(x,y,x2,y2,col=pale,lw=.8,lt=1L)grid.segments(N(x),Y(y),N(x2),Y(y2),gp=gpar(col=col,lwd=lw,lty=lt,lineend="butt"))
mk <- function(x,y,col,shape=16,sz=2.2,fill=col)grid.points(N(x),Y(y),pch=shape,size=N(sz),gp=gpar(col=col,fill=fill,lwd=.75))
box <- function(x,y,w,h,fill)grid.rect(N(x),Y(y),width=N(w),height=N(h),gp=gpar(col=NA,fill=fill))
ttl <- function(x,y,tag,title) {
    txt(x,y,tag,10.2,ink,"left","bold");txt(x+5.6,y,title,9,ink,"left","bold")
}
axis <- function(xmap,lim,y,ticks,label){
    line(xmap(lim[1]),y,xmap(lim[2]),y,subcol,.86)
    for(t in ticks){
        line(xmap(t),y,xmap(t),y+.95,subcol,.78)
        txt(xmap(t),y+3.03,sub("-","−",as.character(t),fixed=TRUE),7.1,subcol)
    }
    txt(mean(xmap(lim)),y+7.47,label,7.6)
}
heading <- function(x,y,label)txt(x,y,label,7.25,subcol,"centre","bold")
draw <- function(){
  grid.newpage();textboxes <<- list()
  box(W/2,H/2,W,H,"white")
  # A: ten source estimates, without inventing missing standard errors.
  ttl(1.8,3.2,"a","Cardiac CTRP9 overexpression")
  txt(7.4,8.0,"AAV-CTRP9 (n = 4) vs luciferase (n = 3)",7.55,subcol,"left")
  heading(65.7,13.5,"log₂ FC"); heading(79.4,13.5,"Min FDR")
  xa <- function(z)linear(z,-1.1,2,17,58)
  ya <- seq(17.9,54.75,length.out=10)
  line(17,ya,58,ya,pale,.71)
  line(xa(0),15.45,xa(0),57.6,subcol,1)
  for(i in 1:10){
    tone <- if(i==1)cyan else if(i<=4)orange else grey
    yy <- ya[i];xx <- xa(a$logFC[i])
    txt(14.9,yy,a$mgi_symbol[i],7.7,ink,"right","italic")
    line(xa(0),yy,xx,yy,tone,if(i<=4)2.35 else 1.5)
    mk(xx,yy,tone,if(i==1)15 else if(i<=4)18 else 21,if(i<=4)2.55 else 1.95,
       fill=if(i<=4)tone else "white")
    txt(65.7,yy,num(a$logFC[i]),7.35,if(i<=4)tone else ink)
    txt(79.4,yy,num(a$FDR[i],4),7.35,if(i<=4)tone else ink)
  }
  axis(xa,c(-1.1,2),57.6,-1:2,"log₂ fold change")
  # B: two measurements of the same seven libraries, displayed on paired rows.
  ttl(89.5,3.2,"b","Collagen expression after knockout")
  txt(95.1,8.0,"Knockout (n = 4) vs wild type (n = 3)",7.55,subcol,"left")
  mk(96.0,13.5,teal,16,2.45);txt(98.4,13.5,"ARCHS4",7.3,ink,"left")
  mk(115.25,13.5,navy,15,2.25);txt(117.7,13.5,"kallisto",7.3,ink,"left")
  heading(158.9,13.5,"log₂ FC");heading(172.4,13.5,"Holm P")
  xb <- function(z)linear(z,-.8,1,105.5,151.5)
  line(xb(0),16.4,xb(0),57.6,"#607582",.92,2L)
  for(i in 1:3){
    yy <- 22.9+(i-1)*13.7
    txt(103.1,yy,ko$gene_symbol[i+1],7.8,ink,"right","italic")
    if(i<3)line(91.3,yy+6.85,178.7,yy+6.85,pale,.86)
    for(j in 1:2){
      z <- function(key) ko[[paste0(c("archs4_","direct_")[j],key)]][i+1]
      y <- yy+c(-2.75,2.75)[j]; m <- z("log2FoldChange")
      l <- z("ci95_low");u <- z("ci95_high");p <- z("p_Holm_collagens")
      stopifnot(l<m,u>m,!(p<.05 && m>0))
      tone <- c(teal,navy)[j]
      line(xb(l),y,xb(u),y,tone,1.35)
      line(xb(c(l,u)),y-.74,xb(c(l,u)),y+.74,tone,1.0)
      mk(xb(m),y,tone,c(16,15)[j],c(2.65,2.42)[j])
      txt(158.9,y,num(m),7.4,tone)
      txt(172.4,y,num(p,3),7.4,ink)
    }
  }
  axis(xb,c(-.8,1),57.6,c(-.5,0,.5,1),"log₂ fold change (95% CI)")
  # C and D: six aligned scores and contrasts. No x-jitter.
  ttl(1.8,72.3,"c","Gene set scores in individual hearts")
  mk(8.1,77.35,cyan,16,2.5);txt(10.5,77.35,"AAV-CTRP9 (n = 4)",7.4,subcol,"left")
  mk(39.1,77.35,orange,17,2.55);txt(41.5,77.35,"Luciferase (n = 3)",7.4,subcol,"left")
  ttl(100.8,72.3,"d","AAV-CTRP9 minus luciferase")
  txt(106.4,77.35,"Mean difference and 95% CI",7.5,subcol,"left")
  heading(172.4,77.35,"BH P")
  xc <- function(z)linear(z,-.52,.82,35.5,95.8)
  xd <- function(z)linear(z,-1.36,.32,105.5,164.5)
  ys <- seq(83,108,by=5)
  line(35.5,ys,95.8,ys,pale,.84)
  line(105.5,ys,164.5,ys,pale,.84)
  line(xc(0),80.45,xc(0),111,"#AFBDC4",.74,2L)
  line(xd(0),80.45,xd(0),111,subcol,.9,2L)
  for(i in 1:6){
    txt(33.3,ys[i],labs[i],7.25,ink,"right")
    xs <- xc(h[[i+1L]])
    # Alternate vertical offsets only where two nearby x positions collide.
    oo <- order(xs)
    ix <- split(oo,cumsum(c(TRUE,diff(xs[oo])>2.3)))
    dy <- numeric(7)
    for(cl in ix) if(length(cl)>1)dy[cl] <- rep(c(-1.21,1.21),length.out=length(cl))
    stopifnot(min(dist(cbind(xs,dy)))>2.24)
    for(j in 1:7)mk(xs[j],ys[i]+dy[j],if(j<=4)cyan else orange,if(j<=4)16 else 17,if(j<=4)2.0 else 2.1)
    line(xd(d$lo[i]),ys[i],xd(d$hi[i]),ys[i],teal,1.4)
    ends <- xd(c(d$lo[i],d$hi[i]))
    line(ends,ys[i]-.65,ends,ys[i]+.65,teal,.91)
    mk(xd(d$diff[i]),ys[i],teal,16,2.55)
    txt(172.4,ys[i],num(d$exactBH[i],3),7.4)
  }
  axis(xc,c(-.52,.82),111,c(-.4,-.2,0,.2,.4,.6,.8),"Mean gene z score")
  axis(xd,c(-1.36,.32),111,c(-1.2,-.8,-.4,0),"Difference in mean score")
  # E: signed enrichment scores. The same KO libraries occupy two columns.
  ttl(1.8,125.5,"e","Normalized enrichment scores")
  txt(178.3,125.5,"* BH-adjusted P < 0.05 across 18 tests",7.25,subcol,"right")
  width <- (178.6-35.5)/3
  for(j in 1:3){
    xx <- 35.5+width*(j-.5)
    heading(xx,130.7,c("AAV-CTRP9","Knockout, ARCHS4","Knockout, kallisto")[j])
    for(i in 1:6){
      yy <- 135.7+(i-1)*5.2
      if(j==1)txt(33.3,yy,labs[i],7.25,ink,"right")
      row <- subset(e,pathway==ids[i] & arm==arms[j])
      stopifnot(nrow(row)==1,abs(row$NES)<2.6)
      rgbv <- colorRamp(c("#00334F","#F6F8F9","#D37326"))((row$NES+2.6)/5.2)
      tone <- rgb(rgbv,maxColorValue=255)
      box(xx,yy,width-.42,4.92,tone)
      dark <- row$NES < -1.49
      txt(xx,yy,paste0(num(row$NES),if(row$BH18<.05)" *" else ""),
          7.55,if(dark)"white" else "#102335",face=if(row$BH18<.05)"bold" else "plain")
    }
  }
  audit <- do.call(rbind,textboxes)
  stopifnot(min(audit$pt)>=7)
  ix <- which(outer(audit$left,audit$right,"<") & outer(audit$right,audit$left,">") &
              outer(audit$top,audit$bottom,"<") & outer(audit$bottom,audit$top,">"),arr.ind=TRUE)
  ix <- ix[ix[,1]<ix[,2],,drop=FALSE]
  if(nrow(ix)) {print(cbind(audit$label[ix[,1]],audit$label[ix[,2]]));stop("Label overlap")}
  message(sprintf("Checked %d text boxes at %.2f to %.2f pt, no collision.",nrow(audit),min(audit$pt),max(audit$pt)))
}
output <- function(ext)file.path(base,paste0("Figure_6.",ext))
paint <- function() {on.exit(dev.off()); draw()}
agg_png(file.path(base,"preview.png"),width=W,height=H,units="mm",res=160,background="white");paint()
if (!("preview" %in% commandArgs(TRUE))){
  svglite(output("svg"),width=W/25.4,height=H/25.4,system_fonts=list(sans="Arial"),bg="white");paint()
  cairo_pdf(output("pdf"),width=W/25.4,height=H/25.4,family="Arial",bg="white");paint()
  agg_tiff(output("tiff"),width=W,height=H,units="mm",res=600,compression="lzw",background="white");paint()
  agg_png(output("png"),width=W,height=H,units="mm",res=600,background="white");paint()
  info <- capture.output(sessionInfo())
  writeLines(info[!grepl("BLAS|LAPACK",info)],file.path(base,"session.txt"))
}
