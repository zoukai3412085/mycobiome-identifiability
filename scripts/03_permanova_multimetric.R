suppressMessages(library(vegan))
B <- "."
M <- file.path(B, "data")
cnt <- as.matrix(read.delim(file.path(M,"species_counts.tsv"), row.names=1, check.names=FALSE))
md <- read.delim(file.path(M,"metadata.tsv"), stringsAsFactors=FALSE)
md <- md[match(colnames(cnt), md$sample),]
clr <- function(x){x<-x+1; l<-log(x); sweep(l,2,colMeans(l),"-")}
k <- rowSums(cnt>0)/ncol(cnt) >= 0.05
res <- data.frame()
one <- function(d, lab){
  set.seed(2026); a1 <- adonis2(d ~ factor(md$host), permutations=9999)
  set.seed(2026); a2 <- adonis2(d ~ factor(md$project), permutations=9999)
  res <<- rbind(res, data.frame(metric=lab, host_R2=round(100*a1$R2[1],1), host_P=a1$`Pr(>F)`[1],
                                study_R2=round(100*a2$R2[1],1), study_P=a2$`Pr(>F)`[1],
                                ratio=round(a2$R2[1]/a1$R2[1],1)))
  cat(sprintf("%-10s host %.1f%% (P=%.4f)  study %.1f%% (P=%.4f)  ratio %.1f\n",
      lab, 100*a1$R2[1], a1$`Pr(>F)`[1], 100*a2$R2[1], a2$`Pr(>F)`[1], a2$R2[1]/a1$R2[1]), "\n")
}
rel <- sweep(cnt,2,colSums(cnt),"/")
one(as.matrix(vegdist(t(rel), method="bray")), "Bray")
one(as.matrix(vegdist(t(clr(cnt)[k,]), method="euclidean")), "Aitchison")
one(as.matrix(vegdist(t((cnt[k,]>0)*1), method="jaccard", binary=TRUE)), "Jaccard")
one(as.matrix(vegdist(t((cnt[k,]>0)*1), method="bray", binary=TRUE)), "Sorensen")
write.table(res, file.path(B,"results","permanova_multimetric.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
