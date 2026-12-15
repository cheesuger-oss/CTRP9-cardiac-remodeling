# Reconstruct values without fitting DESeq2 anew. Run from project root.
suppressPackageStartupMessages(library(DESeq2))
od <- "analysis/jmcc_fig5_final/stats"
b <- "analysis/new_figure_feasibility/gse345645_deseq2/GSE345645_"
x <- readRDS(paste0(b,"DESeqDataSet.rds"))
meta <- read.delim(paste0(b,"coldata.tsv"),row.names=1)
genes <- read.delim("analysis/wgcna_ECM_module_overlap_shared_genes.tsv")$gene
stopifnot(length(genes)==11,!anyDuplicated(genes), "GLYATL2"%in%genes,!"C1QTNF9"%in%genes)
g <- c(genes,"C1QTNF9")
stopifnot(identical(rownames(meta),meta$sample_name), identical(colnames(x),meta$sample_name),
          all(g %in% rownames(x)),all(mcols(x)$betaConv[match(g,rownames(x))]))
lv <- sub("[[:space:]].*$","",read.delim("data/processed/GSE57338_titles.tsv")$sample)
ok <- !meta$sample_name %in% lv
stopifnot(length(unique(lv))==313,length(ok)==142,sum(ok)==133)
data <- t(log2(1+counts(x,normalized=TRUE)[g,ok]))
stopifnot(all(is.finite(data)),all(data>=0))
z <- scale(data[,genes])
d <- data.frame(group=factor(meta$category[ok],levels=c("NF","pRV","RVF")),
                score=rowMeans(z),target_log2=data[,"C1QTNF9"],meta[ok,paste0("SV",1:21)])
stopifnot(all(table(d$group)==c(28,73,32)))
d <- d[order(d$group,d$score,d$target_log2),]
k <- d$group!="NF"
p <- droplevels(d[k,])
X <- model.matrix(~ group + .,p[,c("group",paste0("SV",1:21))])
stopifnot(qr(X)$rank==23L)
E <- qr.resid(qr(X),as.matrix(p[,c("score","target_log2")]))
d$score_resid <- d$target_resid <- NA_real_
d$score_resid[k] <- E[,1]
d$target_resid[k] <- E[,2]
q <- d[,c("group","score","target_log2","score_resid","target_resid")]
old <- read.delim("analysis/jmcc_focused_check/patient_scatter.tsv")
v <- old[order(factor(old$group,levels=c("pRV","RVF")),old$score),]
stopifnot(max(abs(v$score-p$score))<1e-10,max(abs(v$target_log2-p$target_log2))<1e-10,
          sum(p$target_log2==0)==3,abs(cor(E[,1],E[,2])-0.331680050548274)<1e-10)
options(digits=16)
save <- function(obj,f) write.table(obj,file.path(od,f),row.names=FALSE,sep="\t",quote=FALSE,na="NA")
save(q,"plot.tsv")
# No public sample codes are exported. The temporary matrix is deleted by run.sh.
save(p,".patients.tsv")
print(table(q$group));print(cor(E[,1],E[,2]))
xx <- cbind(X,p$score)
y <- p$target_log2
cs <- t(vapply(seq_along(y),function(j) {
  e <- qr.resid(qr(X[-j,,drop=FALSE]),cbind(p$score[-j],y[-j]))
  c(cor(e[,1],e[,2]),unname(lm.fit(xx[-j,,drop=FALSE],y[-j])$coefficients[ncol(xx)]))
},numeric(2)))
# Independent verification of statsmodels Huber-T with scale MAD around zero.
co <- lm.fit(xx,y)$coefficients
for(i in 1:1000){
  u <- y-drop(xx %*% co)
  scale0 <- median(abs(u))/qnorm(.75)
  w <- pmin(1,1.345*scale0/abs(u))
  nc <- lm.wfit(xx,y,w)$coefficients
  change <- max(abs(co-nc))
  co <- nc
  if(change<1e-10) break
}
stopifnot(i<1000)
u <- y-drop(xx%*%co)
sc <- median(abs(u))/qnorm(.75)
u <- u/sc
psi <- pmin(1.345,pmax(-1.345,u));pr <- as.numeric(abs(u)<=1.345)
n <- length(u);pdim <- ncol(xx)
kappa <- 1+(pdim/n)*mean((pr-mean(pr))^2)/mean(pr)^2
H1 <- (kappa^2)*(sum(psi^2)/(n-pdim))*sc^2/mean(pr)^2*solve(crossprod(xx))
se <- sqrt(H1[pdim,pdim])
save(data.frame(omitted=seq_len(n),partial_r=cs[,1],slope=cs[,2]),"qr_check.tsv")
save(data.frame(slope=co[pdim],H1_se=se,iterations=i,mad0=sc),"huber_check.tsv")
print(c(co[pdim],se,range(cs[,1])));print(sessionInfo())
