#!/usr/bin/env Rscript
suppressMessages({library(vegan); library(igraph); library(Hmisc)})
B <- "."
M <- file.path(B,"data"); OUT <- file.path(B,"results"); dir.create(OUT,showWarnings=FALSE,recursive=TRUE)
cnt <- read.delim(file.path(M,"species_counts.tsv"), row.names=1, check.names=FALSE)
meta <- read.delim(file.path(M,"metadata.tsv"), stringsAsFactors=FALSE)
meta <- meta[match(colnames(cnt), meta$sample),]
cat(sprintf("样本 %d, 物种 %d\n", ncol(cnt), nrow(cnt)))
rel <- sweep(cnt,2,colSums(cnt),"/"); rt <- t(rel)
alpha <- data.frame(sample=rownames(rt), host=meta$host, project=meta$project,
                    observed=specnumber(t(cnt)), shannon=vegan::diversity(rt,"shannon"),
                    chao1=estimateR(t(cnt))[1,])
write.table(alpha, file.path(OUT,"alpha_diversity.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("\n=== α多样性 ===\n")
for (h in c("pig","chicken","duck","dog","cat")) {
  s<-alpha[alpha$host==h,]; cat(sprintf("%-9s 物种 %3.0f  Shannon %.2f  Chao1 %3.0f\n", h, median(s$observed), median(s$shannon), median(s$chao1)))
}
bc <- vegdist(rt, method="bray"); pc <- cmdscale(bc,k=3,eig=TRUE)
write.table(data.frame(sample=rownames(rt),host=meta$host,project=meta$project,
  PC1=pc$points[,1],PC2=pc$points[,2],PC3=pc$points[,3]), file.path(OUT,"pcoa.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat(sprintf("\nPCoA: %.1f%% %.1f%% %.1f%%\n", 100*pc$eig[1]/sum(pc$eig),100*pc$eig[2]/sum(pc$eig),100*pc$eig[3]/sum(pc$eig)))

clr <- function(x){x<-x+1;l<-log(x);sweep(l,2,colMeans(l),"-")}
sh<-outer(meta$host,meta$host,"==");diag(sh)<-FALSE
sp<-outer(meta$project,meta$project,"==");diag(sp)<-FALSE
k<-rowSums(cnt>0)/ncol(cnt)>=0.05
d<-as.matrix(vegdist(t(clr(as.matrix(cnt))[k,]),method="euclidean"))
cat("\n=== 距离分解 ===\n")
for (nm in c("Aitchison","Jaccard","Sorensen")) {
  dm <- if(nm=="Aitchison") d else as.matrix(vegdist(t((cnt[k,]>0)*1), method=ifelse(nm=="Jaccard","jaccard","bray"), binary=TRUE))
  cat(sprintf("%-10s 同项目 %.3f | 跨项目同宿主 %.3f | 跨宿主 %.3f | 比值 %.2f\n",
      nm, mean(dm[sp]), mean(dm[!sp&sh]), mean(dm[!sh]), mean(dm[!sh])/mean(dm[!sp&sh])))
}
set.seed(42);a1<-adonis2(bc~host,data=meta,permutations=199)
set.seed(42);a2<-adonis2(bc~project,data=meta,permutations=199)
cat(sprintf("\nPERMANOVA: 宿主 R2=%.4f | 项目 R2=%.4f | 倍数 %.1f\n", a1$R2[1],a2$R2[1],a2$R2[1]/a1$R2[1]))
write.table(data.frame(term=c("Host","Study"),R2=c(a1$R2[1],a2$R2[1]),p=c(a1$`Pr(>F)`[1],a2$`Pr(>F)`[1])),
  file.path(OUT,"permanova.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
# 中心化
cl<-clr(as.matrix(cnt))[k,]; cld<-cl
for(s in unique(meta$project)){ii<-which(meta$project==s); if(length(ii)>1) cld[,ii]<-cld[,ii]-rowMeans(cld[,ii,drop=FALSE])}
set.seed(42);c0<-adonis2(vegdist(t(cl),method="euclidean")~host,data=meta,permutations=199)
set.seed(42);c1<-adonis2(vegdist(t(cld),method="euclidean")~host,data=meta,permutations=199)
cat(sprintf("中心化: 前 R2=%.4f → 后 R2=%.4f\n", c0$R2[1], c1$R2[1]))
