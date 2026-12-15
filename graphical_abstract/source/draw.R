#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(grid);library(svglite);library(ragg)})
options(warn=2)
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
dest <- dirname(here)
source(file.path(here,"heart.R"),encoding="UTF-8")
v <- read.delim(file.path(here,"summary.tsv"))
stopifnot(nrow(v)==1,v$all_n==v$donors+v$patients_n,v$ICM+v$DCM==v$patients_n,v$shared_n==11,
          v$ci_lo<v$r_patients,v$ci_hi>v$r_patients)
W <- 1200; H <- 480; mm <- 180; hh <- 72; pts <- mm*72/25.4/W
ink <- "#142F43"; muted <- "#3D586B"; teal <- "#006E66"; blue <- "#315F95"
fmt <- function(z,k=3) sub("-","−",sprintf(paste0("%.",k,"f"),z),fixed=TRUE)
tx <- function(x,y,s,f=23,col=ink,face=1,j=0){
 grid.text(s,x/W,1-y/H,just=c(j,.5),gp=gpar(col=col,fontsize=f*pts,fontfamily="Arial",fontface=face))
}
mid <- function(x,...)tx(x,...,j=.5)
shape <- function(x,y,s=1){
 # Render the original cutaway illustration in its own viewport.
 pushViewport(viewport(x=x/W,y=1-y/H,width=s,height=s))
 chamber_heart(W/2,H/2,"LV")
 popViewport()
}
draw <- function(){
 grid.newpage()
 box(0,0,340,H,"#EDF4F9")
 shape(160,131,1.95)
 seg(242,164,275,164,"#FFFFFF",5);seg(242,164,275,164,ink,2)
 el(242,164,4,4,ink,"#FFFFFF",1.5);tx(281,164,"LV",23,ink,2)
 mid(170,281,paste(v$shared_n,"shared genes"),33,blue,2)
 mid(170,326,"Overlap between two",24)
 mid(170,358,"matrix-enriched modules",24)
 mid(170,390,"in tetralogy of Fallot and",24)
 mid(170,422,"left ventricular failure",24)
 tx(374,39,"C1QTNF9",32,ink,4)
 tx(532,39,"expression and the",32,ink,2)
 tx(831,39,paste0(v$shared_n,"-gene score"),32,blue,2)
 tx(374,80,"were higher in failing than in donor left ventricles.",32,ink,2)
 seg(374,114,1166,114,"#AABFCB",1.5)
 tx(374,150,"Near-zero correlation after accounting for diagnosis",26,teal,2)
 fx <- function(r) 867+550*r
 xp <- c(-.2,0,.2)
 for(k in xp)seg(fx(k),213,fx(k),368,if(k==0)"#859DAA" else "#DBE4E8",if(k==0)2 else 1.3)
 mid(704,192,"r",24,muted,3)
 for(k in xp)mid(fx(k),192,if(k==0)"0" else fmt(k,1),21,muted)
 tx(374,235,sprintf("All %d hearts pooled",v$all_n),26,ink,2)
 tx(374,266,sprintf("%d patients, %d donors",v$patients_n,v$donors),23,muted)
 tx(374,314,sprintf("Same %d hearts",v$all_n),26,ink,2)
 tx(374,345,"Adjusted for diagnosis",23,muted)
 for(i in 1:2){
  y <- c(247,326)[i]; r <- c(v$r_all,v$r_centered)[i]
  seg(fx(-.3),y,fx(.3),y,"#CDDAE0",1.5)
  el(fx(r),y,10,10,blue,"#FFFFFF",1.5)
  tx(1165,y,paste("r =",fmt(r)),26,blue,2,1)
 }
 box(353,368,1185,467,"#E4F4F0")
 tx(374,399,sprintf("Patients only (n = %d)",v$patients_n),26,teal,2)
 tx(374,433,"Adjusted for etiology",23,ink)
 seg(fx(0),374,fx(0),417,"#8BADAB",2)
 seg(fx(v$ci_lo),395,fx(v$ci_hi),395,teal,4)
 for(k in c(v$ci_lo,v$ci_hi))seg(fx(k),387,fx(k),403,teal,2.5)
 el(fx(v$r_patients),395,11,11,teal,"#FFFFFF",1.8)
 tx(1165,395,paste("r =",fmt(v$r_patients)),29,teal,2,1)
 mid(922,438,paste("95% CI",fmt(v$ci_lo),"to",fmt(v$ci_hi)),23,ink)
}
path <- function(ext)file.path(dest,paste0("CTRP9_graphical_abstract.",ext))
agg_png(file.path(dest,"preview_500x200.png"),width=500,height=200,units="px",res=500*25.4/180,background="white",snap_rect=FALSE)
draw();invisible(dev.off())
agg_png(file.path(dest,"qa","review.png"),width=mm,height=hh,units="mm",res=195,background="white")
draw();invisible(dev.off())
if("export"%in%commandArgs(trailingOnly=TRUE)){
 svglite(path("svg"),width=mm/25.4,height=hh/25.4,system_fonts=list(sans="Arial"),bg="white")
 draw();invisible(dev.off())
 if(isTRUE(capabilities("aqua"))) quartz(type="pdf",file=path("pdf"),width=mm/25.4,height=hh/25.4,family="Arial",bg="white") else cairo_pdf(path("pdf"),width=mm/25.4,height=hh/25.4,family="Arial")
 draw();invisible(dev.off())
 agg_tiff(path("tiff"),width=mm,height=hh,units="mm",res=600,background="white",compression="lzw")
 draw();invisible(dev.off())
 agg_png(path("png"),width=mm,height=hh,units="mm",res=600,background="white")
 draw();invisible(dev.off())
 z <- png::readPNG(file.path(dest,"qa","review.png"))
 png::writePNG(.2126*z[,,1]+.7152*z[,,2]+.0722*z[,,3],file.path(dest,"qa","grayscale.png"))
 print(sessionInfo())
}
