#!/usr/bin/env Rscript
# Validation uses only saved data and vector outputs. No statistical tests are fit.
suppressPackageStartupMessages({library(xml2);library(png)})
base <- dirname(normalizePath(sub("^--file=","",grep("^--file=", commandArgs(), value=TRUE)[1])))
read0 <- function(k)read.delim(file.path(base,"input",paste0(k,".tsv")),check.names=FALSE)
src <- read0("sources")
if(all(file.exists(src$file))){
    observed <- unname(tools::md5sum(src$file))
    idx <- which(src$id == "ko_check")
    stopifnot(length(idx)==1L, all(observed[-idx] == src$md5[-idx]))
    if (observed[idx] == "a786c4845ecc68cf84956ff319b5a974") {
        k <- read.delim(src$file[idx], stringsAsFactors=FALSE)
        ref <- read0("ko_check")
        row <- k[k$SYMBOL=="C1qtnf9",names(ref)]
        stopifnot(nrow(row)==1L, is.na(row$padj), is.na(ref$padj),
                  identical(row$log2FoldChange,ref$log2FoldChange), identical(row$pvalue,ref$pvalue))
        message("Matched five full sources and the archived KO subset including C1qtnf9.")
    } else {
        stopifnot(observed[idx] == src$md5[idx])
        message("Matched six original source tables.")
    }
}
stopifnot(all(unname(tools::md5sum(file.path(base,"input",paste0(src$id,".tsv"))))==src$table_md5))
message("Matched six portable inputs.")
file0 <- function(ext)file.path(base,paste0("Figure_6.",ext))
svg <- xml_ns_strip(read_xml(file0("svg")))
nodes <- function(name)xml_find_all(svg,paste0("//",name))
attrn <- function(nodes,item)as.numeric(xml_attr(nodes,item))
pt <- 72/25.4
tn <- nodes("text")
lab <- xml_text(tn); xx <- attrn(tn,"x")/pt;yy <- attrn(tn,"y")/pt
numericLabel <- function(ix)as.numeric(gsub("−","-",lab[ix],fixed=TRUE))
sizes <- as.numeric(sub(".*?font-size: ([0-9.]+)px.*","\\1",xml_attr(tn,"style")))
stopifnot(length(tn)==130L, min(sizes)>=7,all(letters[1:5]%in%lab),length(nodes("image"))==0L,
          sum(grepl(" \\*$",lab))==5L,all(xx>0 & xx<180 & yy>0 & yy<166))
message("SVG contains ",length(lab)," editable labels, ",min(sizes)," to ",max(sizes)," pt.")
a <- read0("oe");b <- read0("ko"); d <- read0("tests"); e <- read0("pathways"); h <- read0("hearts")
check <- function(actual,expected,digits=8L){
   stopifnot(length(actual)==length(expected),all(is.finite(actual)),max(abs(actual-expected))<=.5*10^(-digits)+1e-9)
}
check(numericLabel(abs(xx-65.7)<.01 & yy>17 & yy<57),a$logFC,2)
check(numericLabel(abs(xx-79.4)<.01 & yy>17 & yy<57),a$FDR,4)
val <- function(s)as.vector(t(as.matrix(b[2:4,paste0(c("archs4_","direct_"),s)])))
check(numericLabel(abs(xx-158.9)<.01 & yy>17 & yy<57),val("log2FoldChange"),2)
check(numericLabel(abs(xx-172.4)<.01 & yy>17 & yy<57),val("p_Holm_collagens"),3)
check(numericLabel(abs(xx-172.4)<.01 & yy>81 & yy<110),d$exactBH,3)
ln <- nodes("line"); x1 <- attrn(ln,"x1")/pt; x2 <- attrn(ln,"x2")/pt; yl <- attrn(ln,"y1")/pt
ci <- grepl("^stroke-width: 1.01;",xml_attr(ln,"style")) & x2>x1 & yl>17 & yl<55
check((x1[ci]-105.5)*1.8/46-.8,val("ci95_low"),3)
check((x2[ci]-105.5)*1.8/46-.8,val("ci95_high"),3)
dci <- grepl("^stroke-width: 1.05;",xml_attr(ln,"style")) & x2>x1 & yl>=82 & yl<109
check((x1[dci]-105.5)*1.68/59-1.36,d$lo,3)
check((x2[dci]-105.5)*1.68/59-1.36,d$hi,3)
points <- xml_find_all(svg,"//circle | //polygon")
pointXY <- function(p) {
  if(xml_name(p)=="circle")return(c(attrn(p,"cx"),attrn(p,"cy"))/pt)
  xy <- matrix(as.numeric(strsplit(trimws(xml_attr(p,"points")),"[ ,]+")[[1]]),ncol=2,byrow=TRUE)
  colMeans(xy)/pt
}
pos <- t(vapply(points,pointXY,numeric(2)))
i <- pos[,2]>80 & pos[,2]<110 & pos[,1]<99
check((pos[i,1]-35.5)*1.34/60.3-.52,as.vector(as.matrix(h[,-1])),3)
i <- pos[,2]>80 & pos[,2]<110 & pos[,1]>99
check((pos[i,1]-105.5)*1.68/59-1.36,d$diff,3)
i <- pos[,2]>15 & pos[,2]<57 & pos[,1]>100
check((pos[i,1]-105.5)*1.8/46-.8,val("log2FoldChange"),3)
i <- pos[,2]>15 & pos[,2]<57 & pos[,1]<84
check((pos[i,1]-17)*3.1/41-1.1,a$logFC,3)
for(j in 1:3){
   z <- subset(e,arm==c("gain","KO","KO_direct")[j])
   z <- z[match(d$set,z$pathway),]
   plotted <- lab[yy>=134 & abs(xx-(35.5+143.1/3*(j-.5)))<.01]
   check(as.numeric(sub(" \\*$","",gsub("−","-",plotted,fixed=TRUE))),z$NES,2)
   stopifnot(all(grepl(" \\*$",plotted)==(z$BH18<.05)))
}
message("Verified all 10 gain effects, 6 KO effects and CIs, 42 score points, 6 group contrasts and CIs, all adjusted P columns, 18 NES values and five stars.")
run <- function(cmd,args)system2(cmd,args,stdout=TRUE)
ti <- run("tiffinfo",shQuote(file0("tiff")))
stopifnot(any(grepl("Image Width: 4251 Image Length: 3921",ti)),
          any(grepl("Resolution: 600, 600",ti)),any(grepl("Scheme: LZW",ti)))
pg <- run("pdfinfo",shQuote(file0("pdf")))
stopifnot(any(grepl("510 x 470 pts",pg)))
ff <- run("pdffonts",shQuote(file0("pdf")))[-(1:2)]
stopifnot(all(grepl("yes +(no|yes) +yes +[0-9]+ +0$",ff)))
s <- paste(run("pdftotext",c("-layout",shQuote(file0("pdf")),"-")),collapse=" ")
for(key in unique(lab))stopifnot(grepl(key,s,fixed=TRUE))
message("600 dpi TIFF 4251 x 3921. PDF 510 x 470 pt. All fonts embedded and all distinct SVG labels present in PDF text.")
x <- readPNG(file.path(base,"preview.png"))
gray <- .2126*x[,,1]+.7152*x[,,2]+.0722*x[,,3]
writePNG(gray,file.path(base,"gray.png"))
message("PASS Figure 6 readback.")
