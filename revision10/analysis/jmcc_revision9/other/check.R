d="analysis/jmcc_revision9/other"
for(k in c("Figure_1","Figure_5","S10","S11")){
 stem=file.path(d,k)
 svg=readLines(paste0(stem,".svg"))
 sz=as.numeric(sub(".*font-size: ([0-9.]+)px.*","\\1",grep("font-size: [0-9.]+px",svg,value=T)))
 stopifnot(length(sz)>10,min(sz)>=5)
 p=system2("pdftotext",c("-layout",paste0(stem,".pdf"),"-"),stdout=T)
 tx=gsub("[[:space:]]","",paste(p,collapse=""))
 req=switch(k,Figure_1=c("177","105","22","0.051","0.023","0.332","0.105","0.648","0.167","0.444","0.355","0.121","ICM","DCM"),
   Figure_5=c("0.158","0.441","0.332","0.010","0.066","133","105","21SVs"),S10=c("788-gene","282genes","Participants","0.000343"),S11=c("788-gene","0.374","30specimens"))
 for(w in req)if(!grepl(w,tx,fixed=T))stop(paste(k,w,"missing"))
 ff=system2("pdffonts",paste0(stem,".pdf"),stdout=T)
 stopifnot(all(grepl("yes",ff[-c(1,2)])))
 ss=system2("sips",c("-g","pixelWidth","-g","dpiWidth","-g","dpiHeight",paste0(stem,".tiff")),stdout=T)
 stopifnot(sum(grepl("600.000",ss,fixed=T))==2,any(grepl("4251|4322",ss)))
 cat(k,length(sz),"SVG runs, min",min(sz),"pt. Key PDF text, TIFF width and 600 dpi verified\n")
}
