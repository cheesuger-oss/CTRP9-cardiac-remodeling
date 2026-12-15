# Run from project root. Reads existing results only. No statistical test is repeated.
out <- "graphical_abstract/source"
sources <- c("analysis/ecm_followup/1_LV.tsv","analysis/ecm_followup/1_compare.tsv",
 "analysis/jmcc_revision9/stats/correlations.tsv","analysis/jmcc_revision9/stats/tests.tsv",
 "analysis/wgcna_ECM_module_overlap_summary.tsv","analysis/jmcc_recheck/membership.tsv")
sources <- file.path("revision10",sources)
rd <- function(i) read.delim(sources[i],stringsAsFactors=FALSE)
hearts <- rd(1)
data <- subset(rd(2),score=="shared")
est <- subset(rd(3),group=="LV_patients")
tests <- rd(4)
overlap <- rd(5)
genes <- rd(6)
stopifnot(nrow(hearts)==313, identical(as.integer(table(hearts$group)),c(82L,95L,136L)),!anyDuplicated(hearts$sample),
   nrow(data)==2,sum(data$adjusted=="True")==1,nrow(est)==1,est$n==sum(hearts$group!="NF"),est$valid==10000,
   all(tests$Holm==1), nrow(overlap)==1,nrow(genes)==overlap$shared_n,nrow(genes)==11,all(genes$DCM>0),
   all(genes$ICM>0),!"C1QTNF9"%in%genes$gene)
for(key in c("target","shared")){
 vals <- tapply(hearts[[key]],hearts$group,mean)
 stopifnot(all(vals[c("ICM","DCM")]>vals[["NF"]]))
}
numbers <- data.frame(donors=sum(hearts$group=="NF"),ICM=sum(hearts$group=="ICM"),DCM=sum(hearts$group=="DCM"),
  all_n=nrow(hearts),patients_n=est$n,shared_n=overlap$shared_n,r_all=data$LV[data$adjusted=="False"],
  r_centered=data$LV[data$adjusted=="True"],r_patients=est$r,ci_lo=est$lo,ci_hi=est$hi,
  holm=tests$Holm[tests$test=="LV_patients"],expected=overlap$expected_shared_n,overlap_P=overlap$fisher_greater_p)
write.table(numbers,file.path(out,"summary.tsv"),quote=FALSE,row.names=FALSE,sep="\t")
writeLines(paste(tools::md5sum(sources),sources,sep="  "),file.path(out,"inputs.md5"))
cat("PASS sample composition, six result sources, archived estimates, individual transcript means and score directions\n")
