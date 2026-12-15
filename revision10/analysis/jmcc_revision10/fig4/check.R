# Run in the project root or extracted source archive after fig4.R export.
suppressPackageStartupMessages(library(xml2))
options(warn=2)
d <- "analysis/jmcc_revision10/fig4"
path <- function(ext) file.path(d,paste0("Figure_4.",ext))
call <- function(exe,args) {
 x <- system2(exe,args,stdout=TRUE)
 stopifnot(is.null(attr(x,"status")))
 x
}
cat(call("shasum",c("-a","256","-c",file.path(d,"inputs.sha256"))),sep="\n")
s <- xml_ns_strip(read_xml(path("svg")))
st <- xml_find_all(s,"//text")
labels <- xml_text(st)
style <- xml_attr(st,"style")
sizes <- as.numeric(sub(".*font-size: ([0-9.]+)px.*","\\1",style))
stopifnot(all(is.finite(sizes)),min(sizes)>=6.8, length(st)>125,sum(labels=="C1QTNF9")==4,
          !any(grepl("□|�",labels)), length(xml_find_all(s,"//image"))==0)
tagidx <- match(letters[1:6],labels)
xt <- as.numeric(xml_attr(st[tagidx],"x"))
yt <- as.numeric(xml_attr(st[tagidx],"y"))
stopifnot(max(abs(diff(xt[c(1,3,5)])))<1, max(abs(diff(xt[c(2,4,6)])))<1,
          max(abs(yt[c(1,3,5)]-yt[c(2,4,6)]))<1,all(sizes[tagidx]>9))
counts <- sapply(c(NF="#697B87",ICM="#CF5609",DCM="#0B73AA",TOF="#007D72"),function(col){
 length(xml_find_all(s,sprintf("//*[contains(@style,'fill: %s;')]",col)))
})
# One key glyph per group. The same data are deliberately shown in the raw & centered panels.
stopifnot(all(counts-1==c(4+136*2,95*3,82*3,22*2)))
fmt <- function(x,k) gsub("-","−",sprintf(paste0("%.",k,"f"),x),fixed=TRUE)
m <- read.delim("analysis/jmcc_recheck/membership.tsv")
q <- read.delim("analysis/jmcc_revision9/stats/correlations.tsv")[1:2,]
heat <- labels[grepl("font-size: 7.03px",style)]
cat("Number and minimum size of SVG text elements",length(st),min(sizes),"\n")
cat("Group symbol counts excluding key",paste(names(counts),counts-1,collapse=", "),"\n")
stopifnot(identical(heat,fmt(as.numeric(as.matrix(m[c("TOF","ICM","DCM")])),2)),
          all(m$gene %in% labels),!any(grepl("*",labels,fixed=TRUE)))
ix <- which(labels %in% c("Yes","No"))
stopifnot(length(ix)==11,sum(labels=="NABA")==1,
          identical(labels[ix],ifelse(m$NABA==1,"Yes","No")),
          length(unique(xml_attr(st[ix],"x")))==1)
ys <- as.numeric(xml_attr(st,"y"))
stopifnot(max(abs(ys[ix]-ys[match(m$gene,labels)])) < 1.5)
cat("NABA annotation aligned for",length(ix),"genes. Matrisome members",paste(m$gene[labels[ix]=="Yes"],collapse=", "),"\n")
lo <- gsub(' +',' ',paste(labels,collapse=" "))
for(k in c("0.213","0.010",fmt(c(q$r,q$lo,q$hi),3),"n = 313","n = 177","n = 22","n = 4")) stopifnot(grepl(k,lo,fixed=TRUE))
for(k in c("TOF ME4 (79 genes) and LV module 3 (789 genes)","11 genes shared by the two modules",
           "The original network included RV and LV tissue","Adult donor RV","Mean log2 expression difference from donors"))
 stopifnot(grepl(k,lo,fixed=TRUE))
p <- xml_ns_strip(read_xml(paste(call("pdftotext",c("-bbox",path("pdf"),"-")),collapse="\n"),options="NONET"))
words <- xml_find_all(p,"//word")
bb <- sapply(c("xMin","yMin","xMax","yMax"),function(k)as.numeric(xml_attr(words,k)))
page <- xml_find_all(p,"//page")
page_size <- as.numeric(xml_attrs(page[[1]])[c("width","height")])
stopifnot(length(page)==1,all(abs(page_size*25.4/72-180)<.2),min(bb)>0,all(bb[,3]<page_size[1]),all(bb[,4]<page_size[2]))
ox <- outer(bb[,3],bb[,3],pmin)-outer(bb[,1],bb[,1],pmax)
oy <- outer(bb[,4],bb[,4],pmin)-outer(bb[,2],bb[,2],pmax)
mult <- which(upper.tri(ox)&ox>1&oy>1,arr.ind=TRUE)
if(nrow(mult)) print(cbind(xml_text(words)[mult[,1]],xml_text(words)[mult[,2]]))
fonts <- call("pdffonts",path("pdf"))[-(1:2)]
pdf_words <- xml_text(words)
stopifnot(nrow(mult)==0L, all(grepl("yes +(yes|no) +(yes|no)",fonts)),all(grepl("TrueType",fonts)),
          all(grepl(" +yes *[0-9]+ +[0-9]+$|MacRoman +yes +yes +no",fonts)),
          sum(pdf_words=="C1QTNF9")==4,all(m$gene %in% pdf_words),sum(pdf_words=="Yes")==4,
          sum(pdf_words=="No")==7,"log2" %in% pdf_words,all(unique(heat) %in% pdf_words),
          length(call("pdfimages",c("-list",path("pdf"))))==2L)
cat("PDF width and height mm",page_size*25.4/72,"words",nrow(bb),"embedded font records",length(fonts),"\n")
# TIFF IFD and PNG metadata are read directly, without graphics conversion.
blob <- function(ext) readBin(path(ext),what="raw",n=file.size(path(ext)))
z <- blob("tiff")
field <- function(k,n=4)sum(as.numeric(z[k+seq_len(n)])*256^(0:(n-1)))
stopifnot(identical(z[1:2],charToRaw("II")),field(2,2)==42)
ifd <- field(4)
slots <- ifd+2+12*seq.int(0,field(ifd,2)-1)
tag <- function(k){
 row <- slots[vapply(slots,function(v)field(v,2),numeric(1))==k]
 stopifnot(length(row)==1)
 x <- field(row+8,if(field(row+2,2)==3)2 else 4)
 if(field(row+2,2)==5)field(x)/field(x+4) else x
}
ts <- vapply(c(256,257,282,283,296),tag,numeric(1))
print(ts);stopifnot(all(abs(ts[1:2]-180*600/25.4)<1),all(ts[3:5]==c(600,600,2)))
z <- blob("png")
big <- function(k)sum(as.numeric(z[k+seq_len(4)])*256^(3:0))
it <- grepRaw("pHYs",z)[1]
ps <- c(big(16),big(20),big(it+3)*.0254,big(it+7)*.0254)
stopifnot(all(ps[1:2]==ts[1:2]),all(abs(ps[3:4]-600)<.1))
cat("TIFF pixels, dpi, resolution unit",ts,"\nPNG pixels and dpi",ps,"\n")
cat("PASS input hashes, point counts, heatmap, labels, positions, vector text, PDF bounds, exports\n")
