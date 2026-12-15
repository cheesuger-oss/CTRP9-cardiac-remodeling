# Rscript source/check.R. Requires Poppler CLI for independent text extraction.
suppressPackageStartupMessages(library(xml2))
options(warn=2)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE)[1])))
dest <- dirname(here)
call <- function(exe,args) {
 x <- system2(exe,args,stdout=TRUE)
 stopifnot(is.null(attr(x,"status")))
 x
}
fmt <- function(x,k=3) sub("-","\u2212",sprintf(paste0("%.",k,"f"),x),fixed=TRUE)
tbl <- function(k) read.delim(file.path(here,paste0(k,".tsv")),stringsAsFactors=FALSE)
v <- tbl("summary")
if(file.exists("revision10/analysis/ecm_followup/1_LV.tsv")){
 hashes <- read.table(file.path(here,"inputs.md5"),colClasses="character")
 stopifnot(all(tools::md5sum(hashes$V2)==hashes$V1))
 cat("Project inputs verified",nrow(hashes),"\n")
}
name <- "CTRP9_graphical_abstract"
 path <- function(ext)file.path(dest,paste0(name,".",ext))
 s <- xml_ns_strip(read_xml(path("svg")))
 st <- xml_find_all(s,"//text")
 style <- xml_attr(st,"style")
 size <- as.numeric(sub(".*font-size: ([0-9.]+)px.*","\\1",style))
 labels <- xml_text(st)
 stopifnot(!any(grepl("□|�",labels)),min(size)>=6.5,length(xml_find_all(s,"//image"))==0,
   length(xml_find_all(s,"//polygon"))==30,
   identical(c(v$donors,v$ICM,v$DCM),c(136L,95L,82L)),
   all(round(c(v$r_all,v$r_centered,v$r_patients,v$ci_lo,v$ci_hi),3)==c(.213,.010,-.023,-.167,.121)),
   v$patients_n==177, v$all_n==313, v$shared_n==11, v$holm==1, sum(labels=="C1QTNF9")==1,grepl("italic",style[labels=="C1QTNF9"]))
 sx <- as.numeric(xml_attr(st,"x"));sy <-as.numeric(xml_attr(st,"y"))
 w <- as.numeric(sub("px","",xml_attr(st,"textLength"),fixed=TRUE))
 sx <- sx-w*c(0,.5,1)[match(xml_attr(st,"text-anchor"),c(NA,"middle","end"))]
 stopifnot(min(sx)>0,max(sx+w)<510.24,min(sy-size)>0,max(sy)<204.10)
 ox <- outer(sx+w,sx+w,pmin)-outer(sx,sx,pmax)
 oy <- outer(sy,sy,pmin)-outer(sy-size,sy-size,pmax)
 ij <- which(upper.tri(ox)&ox>.5&oy>.5,arr.ind=TRUE)
 if(nrow(ij)>0)print(cbind(labels[ij[,1]],labels[ij[,2]]))
 stopifnot(nrow(ij)==0)
 cat(name,length(st),"live labels, minimum pt",min(size),"\n")
 expect <- c("C1QTNF9",as.character(v$shared_n),as.character(v$patients_n),as.character(v$all_n),
    fmt(c(v$r_all,v$r_centered,v$r_patients,v$ci_lo,v$ci_hi)),"diagnosis","etiology")
 # Stroke color is used only to locate SVG points for an independent coordinate check.
 dots <- xml_find_all(s,"//polygon")
 col <- xml_attr(dots,"style")
 dots <- dots[grepl("fill: #315F95|fill: #006E66",col)]
 stopifnot(length(dots)==3)
 get_xy <- function(g) {
   pairs <- strsplit(trimws(xml_attr(g,"points"))," +")[[1]]
   matrix(as.numeric(unlist(strsplit(pairs,",",fixed=TRUE))),ncol=2,byrow=TRUE)
 }
 xpos <- vapply(dots,function(g)mean(range(get_xy(g)[,1])),numeric(1))
 recovered <- (xpos*1200/510.23622-867)/550
 stopifnot(all(abs(recovered-c(v$r_all,v$r_centered,v$r_patients))<.0002))
 lines <- xml_find_all(s,"//polyline")
 bars <- lines[grepl("stroke: #006E66",xml_attr(lines,"style"))]
 ci <- get_xy(bars[[1]])[,1]
 stopifnot(length(bars)==3,all(abs((ci*1200/510.23622-867)/550-c(v$ci_lo,v$ci_hi))<.0002))
 cat("SVG point and CI endpoints match stored values. No overlapping SVG text.\n")
 text <- paste(labels,collapse=" ")
 for(k in expect)if(!grepl(k,text,fixed=TRUE))stop(paste(name,k,"missing SVG"))
 p <- xml_ns_strip(read_xml(paste(call("pdftotext",c("-bbox",shQuote(path("pdf")),"-")),collapse="\n"),options="NONET"))
 words <- xml_find_all(p,"//word")
 bb <- sapply(c("xMin","yMin","xMax","yMax"),function(k)as.numeric(xml_attr(words,k)))
 page <- xml_find_all(p,"//page")
 page_size <- as.numeric(xml_attrs(page[[1]])[c("width","height")])
 stopifnot(length(page)==1,all(abs(page_size*25.4/72-c(180,72))<.1),min(bb)>0,all(bb[,3]<page_size[1]),all(bb[,4]<page_size[2]))
 txt <- paste(xml_text(words),collapse="")
 for(k in expect)if(!grepl(k,txt,fixed=TRUE))stop(paste(name,k,"missing PDF"))
 fonts <- call("pdffonts",shQuote(path("pdf")))[-(1:2)]
 stopifnot(all(grepl("yes +(yes|no) +(yes|no)",fonts)),!any(grepl("Type 3",fonts)),length(call("pdfimages",c("-list",shQuote(path("pdf")))))==2L)
 cat(length(fonts),"embedded font records. No raster objects in PDF. All expected labels present\n")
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
print(ts);stopifnot(all(abs(ts[1:2]-c(180,72)*600/25.4)<1),all(ts[3:5]==c(600,600,2)))
z <- blob("png")
big <- function(k)sum(as.numeric(z[k+seq_len(4)])*256^(3:0))
it <- grepRaw("pHYs",z)[1]
ps <- c(big(16),big(20),big(it+3)*.0254,big(it+7)*.0254)
stopifnot(all(ps[1:2]==ts[1:2]),all(abs(ps[3:4]-600)<.1))
small <- png::readPNG(file.path(dest,"preview_500x200.png"))
stopifnot(identical(dim(small)[1:2],c(200L,500L)))
cat("TIFF pixels, dpi, resolution unit",ts,"\nPNG pixels and dpi",ps,"\n")
cat("PDF width and height in mm",page_size*25.4/72,"\n")
cat("PASS. Source values, geometry, PDF, SVG, TIFF, PNG and 500 by 200 preview.\n")
