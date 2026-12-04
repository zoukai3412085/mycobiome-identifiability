#!/usr/bin/env Rscript
suppressMessages({library(ANCOMBC)})
B <- "."
M <- file.path(B,"data"); OUT <- file.path(B,"results")
gen <- read.delim(file.path(M,"genus_counts.tsv"), row.names=1, check.names=FALSE)
meta <- read.delim(file.path(M,"metadata.tsv"), stringsAsFactors=FALSE)
meta <- meta[match(colnames(gen), meta$sample),]
rownames(meta) <- meta$sample
meta$host <- factor(meta$host, levels=c("pig","chicken","duck","dog","cat"))
gen <- as.matrix(gen)
cat(sprintf("样本 %d, 属 %d\n", ncol(gen), nrow(gen)))
set.seed(42)
res <- ancombc2(data = gen, meta_data = meta, fix_formula = "host",
                group = "host", p_adj_method = "BH", prv_cut = 0.2,
                lib_cut = 1000, struc_zero = TRUE, neg_lb = TRUE,
                global = TRUE, pairwise = TRUE, n_cl = 8, verbose = FALSE)
# 差异结果
df <- res$res
write.table(df, file.path(OUT,"ancombc2_res.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
# 全局检验
gt <- res$res_global
write.table(gt, file.path(OUT,"ancombc2_global.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("\n=== 全局差异属数（q<0.05）===\n")
cat(sprintf("总计: %d / %d\n", sum(gt$q_val < 0.05, na.rm=TRUE), nrow(gt)))
cat("\n=== 各宿主 vs 其余 的显著属 ===\n")
for (h in c("chicken","duck","dog","cat","pig")) {
  cq <- paste0("q_host", h); cl <- paste0("lfc_host", h)
  if (cq %in% names(df)) {
    s <- df[!is.na(df[[cq]]) & df[[cq]] < 0.05, ]
    cat(sprintf("%-8s %d 个显著\n", h, nrow(s)))
  }
}
# 各宿主 top
cat("\n=== 各宿主 Top5（按 q 值）===\n")
for (h in c("pig","chicken","duck","dog","cat")) {
  cq <- paste0("q_host", h); cl <- paste0("lfc_host", h)
  if (!cq %in% names(df)) next
  s <- df[!is.na(df[[cq]]) & df[[cq]] < 0.05, c("taxon", cl, cq)]
  s <- s[order(s[[cq]]),]
  cat(sprintf("\n-- %s (%d 个) --\n", h, nrow(s)))
  print(head(s,5), row.names=FALSE)
}
