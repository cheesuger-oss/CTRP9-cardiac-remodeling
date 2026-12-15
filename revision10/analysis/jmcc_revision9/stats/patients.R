# Run from the project root (or the unpacked supplemental source archive).
# R >= 4.1, sandwich. No edits to any input file.
options(digits=16)
out <- "analysis/jmcc_revision9/stats"
src <- "analysis/ecm_followup"
read_pairs <- function(side) {
  z <- read.delim(file.path(src,paste0("1_",side,".tsv")),stringsAsFactors=FALSE)
  stopifnot(!anyDuplicated(z$sample),!anyNA(z[,c("sample","group","shared","target")]),
            all(is.finite(z$shared)),all(is.finite(z$target)))
  z
}
L <- read_pairs("LV"); R <- read_pairs("RV")
stopifnot(nrow(L)==313L,nrow(R)==26L,!anyDuplicated(R$donor_unit),all(R$chamber=="RV"),
          sum(L$group=="ICM")==95,sum(L$group=="DCM")==82,sum(L$group=="NF")==136,
          sum(R$group=="NH")==4,sum(R$group=="TOF")==22)
L$group <- factor(L$group,levels=c("NF","ICM","DCM"))
write_tab <- function(df,name) write.table(df,file.path(out,name),sep="\t",quote=FALSE,row.names=FALSE)
# Exact planned groups, one pair per individual. Centering by etiology is done again inside each bootstrap draw.
pairs <- list(LV_patients=L[L$group!="NF",], TOF=R[R$group=="TOF",],
              NF=L[L$group=="NF",], ICM=L[L$group=="ICM",], DCM=L[L$group=="DCM",])
B <- 10000L
set.seed(20261215,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
run <- function(id){
  x <- pairs[[id]]
  blocks <- split(seq_len(nrow(x)),as.character(x$group))
  # Aggregate within-stratum cross-products for one sample or a matrix of resampled row indices.
  measure <- function(boot){
    xx <- yy <- xy <- 0
    for(idx in blocks){
      k <- length(idx)
      ind <- if(boot) idx[sample.int(k,B*k,replace=TRUE)] else idx
      dx <- matrix(x$shared[ind],ncol=k)
      dy <- matrix(x$target[ind],ncol=k)
      dx <- dx-rowMeans(dx); dy <- dy-rowMeans(dy)
      xx <- xx+rowSums(dx^2); yy <- yy+rowSums(dy^2); xy <- xy+rowSums(dx*dy)
    }
    xy/sqrt(xx*yy)
  }
  rho <- measure(FALSE)
  sims <- measure(TRUE)
  lim <- quantile(sims[is.finite(sims)],c(.025,.975),type=7,names=FALSE)
  data.frame(group=id,n=nrow(x),r=rho,lo=lim[1],hi=lim[2],valid=sum(is.finite(sims)),undefined=sum(!is.finite(sims)))
}
corr <- do.call(rbind,lapply(names(pairs),run))
fit <- lm(target ~ shared*group,data=L)
V <- sandwich::vcovHC(fit,type="HC3")
idx <- grep("^shared:group",names(coef(fit)))
stopifnot(length(idx)==2,fit$df.residual==307L)
b <- coef(fit)[idx]
F <- drop(crossprod(b,solve(V[idx,idx],b)))/2
df <- c(174L,20L)
r <- corr$r[1:2]
t <- r*sqrt(df/(1-r^2))
tests <- data.frame(test=c("LV_patients","TOF","LV_slope_interaction"),method=c("partial Pearson t","Pearson t","HC3 Wald F"),
                    statistic=c(t,F),df1=c(NA,NA,2L),df2=c(df,fit$df.residual),
                    P=c(2*pt(-abs(t),df),pf(F,2,fit$df.residual,lower.tail=FALSE)))
tests$Holm <- p.adjust(tests$P,"holm")
stopifnot(all(corr$valid==B),all(corr$n==c(177,22,136,95,82)),all(is.finite(tests$P)))
write_tab(corr,"correlations.tsv");write_tab(tests,"tests.tsv")
print(corr);print(tests);print(sessionInfo())
