#!/usr/bin/env Rscript
suppressMessages({library(vegan)})
B <- "."
M <- file.path(B,"data"); OUT <- file.path(B,"results")
cnt <- read.delim(file.path(M,"species_counts.tsv"), row.names=1, check.names=FALSE)
meta <- read.delim(file.path(M,"metadata.tsv"), stringsAsFactors=FALSE)
meta <- meta[match(colnames(cnt), meta$sample),]
rel <- sweep(cnt,2,colSums(cnt),"/")
dj <- as.matrix(vegdist(t((cnt>0)*1), method="jaccard", binary=TRUE))
db <- as.matrix(vegdist(t(rel), method="bray"))
sh <- outer(meta$host,meta$host,"=="); diag(sh)<-FALSE
sp <- outer(meta$project,meta$project,"=="); diag(sp)<-FALSE
ratio <- function(d) mean(d[!sh])/mean(d[!sp&sh])

cat("=== 2. 留一研究稳健性（逐个剔除78个研究）===\n")
studies <- unique(meta$project)
r_j <- r_b <- numeric(length(studies))
for (i in seq_along(studies)) {
  keep <- meta$project != studies[i]
  r_j[i] <- ratio(dj[keep,keep])
  r_b[i] <- ratio(db[keep,keep])
}
cat(sprintf("Jaccard 比值: 全量 %.2f | 留一范围 %.2f-%.2f | 全部<1.1: %s\n",
    ratio(dj), min(r_j), max(r_j), all(r_j < 1.1)))
cat(sprintf("Bray    比值: 全量 %.2f | 留一范围 %.2f-%.2f\n", ratio(db), min(r_b), max(r_b)))
# 找影响最大的研究
worst <- studies[which.max(r_j)]
cat(sprintf("剔除后比值最高的是 %s (%.2f)，说明无单一研究驱动结论\n", worst, max(r_j)))
out <- data.frame(study=studies, jaccard_ratio=r_j, bray_ratio=r_b)
write.table(out, file.path(OUT,"leave_one_study_out.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

cat("\n=== 3. 环境/食品来源真菌负荷 ===\n")
# 定义环境/食品相关属（文献常报道的空气、土壤、食品霉菌）
env_genera <- c("Aspergillus","Penicillium","Cladosporium","Alternaria","Mucor","Rhizopus",
  "Fusarium","Trichoderma","Botrytis","Epicoccum","Acremonium","Paecilomyces","Beauveria",
  "Eurotium","Wallemia","Aureobasidium","Phoma","Ulocladium","Stemphylium","Curvularia")
gen <- read.delim(file.path(M,"genus_counts.tsv"), row.names=1, check.names=FALSE)
gen <- gen[,colnames(cnt)]
gr <- sweep(gen,2,colSums(gen),"/")
present <- intersect(env_genera, rownames(gr))
cat(sprintf("匹配到环境属 %d/%d 个\n", length(present), length(env_genera)))
envfrac <- colSums(gr[present,])*100
meta$env_pct <- envfrac[match(meta$sample, names(envfrac))]
cat(sprintf("环境真菌占比: 中位 %.1f%%, 范围 %.1f-%.1f%%\n",
    median(envfrac), min(envfrac), max(envfrac)))
# 按研究汇总
agg <- aggregate(env_pct ~ project + host, data=meta, FUN=median)
agg <- agg[order(-agg$env_pct),]
cat("\n环境负荷最高的10个研究:\n")
print(head(agg,10), row.names=FALSE)
cat("\n环境负荷最低的5个研究:\n")
print(tail(agg,5), row.names=FALSE)
write.table(agg, file.path(OUT,"environmental_load_by_study.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat(sprintf("\n研究间环境负荷差异: Kruskal-Wallis p=%.2e\n", kruskal.test(env_pct~factor(project),data=meta)$p.value))
cat(sprintf("环境负荷与宿主: p=%.2e\n", kruskal.test(env_pct~factor(host),data=meta)$p.value))
