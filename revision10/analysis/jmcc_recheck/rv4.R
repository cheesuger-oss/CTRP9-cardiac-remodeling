# Run from project root. See the archive README for interpretation.
out='analysis/jmcc_recheck'
gettab=function(x) read.delim(x,check.names=FALSE,stringsAsFactors=FALSE)
save4=function(x,k)write.table(x,file.path(out,paste0("rv4_",k,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
src=c("analysis/GSE36761_sample_provenance_corrected.tsv","analysis/GSE36761_RV_only_ME4_fixed_signature_scores.tsv","analysis/GSE36761_RV_only_ME4_fixed_signature.tsv","analysis/jmcc_recheck/rv4_descriptive.tsv")
meta=gettab(src[1])
scores=gettab(src[2])
ref=gettab(src[3])
links=gettab(src[4])
rv=subset(meta,chamber=="RV")
stopifnot(nrow(meta)==30, !anyDuplicated(meta$sample),length(unique(meta$donor_unit))==26,
          nrow(rv)==26,!anyDuplicated(rv$donor_unit), all(table(meta$donor_unit[meta$group=="NH"])==2),
          setequal(rv$sample[rv$group=="NH"],sprintf("NH-%02d",seq(2,8,2))),
          setequal(rv$sample[rv$group=="TOF"],sprintf("TOF-%02d",1:22)),
          nrow(scores)==26,setequal(scores$sample,rv$sample),nrow(links)==5)
s=scores$ME4_fixed_signature_PC1
id=scores$sample
group=rv$group[match(id,rv$sample)]
nh=which(group=="NH")
stopifnot(all(is.finite(s)),length(nh)==4)
# Rebuild the 26-sample PC only as an input check when original files are present.
# The complete score-level diagnostic can be run with the archived derived files.
if(!"--scores-only"%in%commandArgs(TRUE)){
 x=gettab("data/processed/GSE36761_log2_matrix.tsv")
 m=gettab("results/wgcna_GSE36761_human_gene_modules.tsv")
 genes=m$gene[m$module==4]
 stopifnot(length(genes)==79,!anyDuplicated(genes),all(genes%in%x$symbol),!"C1QTNF9"%in%genes,
           setequal(colnames(x)[-1],meta$sample))
 z=scale(t(as.matrix(x[match(genes,x$symbol),id])))
 v=svd(z)
 weights=v$v[,1]*sign(cor(v$u[,1],rowMeans(z)))
 fitted=drop(z%*%weights)
 stopifnot(max(abs(fitted-s))<1e-10, abs(v$d[1]^2/sum(v$d^2)-ref$variance_explained_PC1)<1e-12)
 save4(data.frame(gene=genes,loading=weights),"loadings")
 print(c(variance_PC1=v$d[1]^2/sum(v$d^2),score_max_diff=max(abs(fitted-s))))
}
# Same score contrast. Absolute mean difference and Welch t tail fractions are
# two exchangeability diagnostics, not independent hypothesis tests.
stat=function(i){
 b=s[i];a=s[-i]
 d=mean(a)-mean(b)
 c(d=d,t=d/sqrt(var(a)/length(a)+var(b)/length(b)))
}
obs=stat(nh)
perm=combn(seq_along(s),4,FUN=stat)
n=ncol(perm)
cnt=rowSums(abs(perm)>=abs(obs)-1e-12)
welch=t.test(s[-nh],s[nh])
stopifnot(n==14950,abs(obs[1]-ref$mean_diff)<1e-12,abs(welch$p.value-ref$welch_p)<1e-12,
          abs(obs[2]-unname(welch$statistic))<1e-12)
s4=data.frame(TOF_n=22,control_n=4,TOF_mean=mean(s[-nh]),control_mean=mean(s[nh]),TOF_sd=sd(s[-nh]),control_sd=sd(s[nh]),
              difference=obs[[1]],bootstrap_lo=ref$CI_low,bootstrap_hi=ref$CI_high,
              Welch_t=obs[[2]],Welch_P=welch$p.value,allocations=n,mean_extreme=cnt[[1]],
              mean_fraction=cnt[[1]]/n,t_extreme=cnt[[2]],t_fraction=cnt[[2]]/n)
print(s4)
save4(s4,"summary")
loo=data.frame(omitted=id[nh],n_TOF=22,n_controls=3,difference=sapply(nh,function(i)mean(s[-nh])-mean(s[setdiff(nh,i)])))
print(loo)
save4(loo,"leave_control_out")
stopifnot(identical(names(links),c('module','pearson_r_TOF')))
save4(data.frame(sample=id,group=group,score=s),"participants")
