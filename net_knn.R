#!/usr/bin/env Rscript
suppressMessages({library(igraph); library(Hmisc)})
B <- "."
OUT <- file.path(B,"results")
meta <- read.delim(file.path(B,"data","metadata.tsv"), stringsAsFactors=FALSE)
hosts <- c("pig","chicken","duck","dog","cat")
fg <- read.delim(file.path(B,"08_matrix_v2","genus_counts.tsv"), row.names=1, check.names=FALSE)
bg <- read.delim(file.path(B,"08_matrix_v2","bact_genus_counts.tsv"), row.names=1, check.names=FALSE)
meta <- meta[match(colnames(fg), meta$sample),]
fp <- rowSums(fg>0)/ncol(fg); bp <- rowSums(bg>0)/ncol(bg)
fg.f <- fg[fp>=0.20,]; bg.f <- bg[bp>=0.30,]
clr <- function(m){m<-m+1; l<-log(m); sweep(l,2,colMeans(l),"-")}
fc <- clr(as.matrix(fg.f)); bc <- clr(as.matrix(bg.f))

# 密度归一化：每个节点保留最强 k 条边
build_knn <- function(samples, tag, k=5) {
  F <- t(fc[,samples,drop=FALSE]); Bq <- t(bc[,samples,drop=FALSE])
  cm <- rcorr(cbind(F,Bq), type="spearman")
  r <- cm$r; p <- cm$P
  nf <- ncol(F); nb <- ncol(Bq)
  sr <- r[1:nf,(nf+1):(nf+nb),drop=FALSE]
  sp <- p[1:nf,(nf+1):(nf+nb),drop=FALSE]
  padj <- matrix(p.adjust(as.vector(sp),method="BH"), nrow=nf)
  # 每个真菌节点取 top-k 细菌
  keep <- matrix(FALSE, nrow=nf, ncol=nb)
  for (i in 1:nf) {
    v <- abs(sr[i,]); v[padj[i,]>=0.05 | is.na(v)] <- NA
    if (sum(!is.na(v))>0) {
      o <- order(-v, na.last=NA)[1:min(k,sum(!is.na(v)))]
      keep[i,o] <- TRUE
    }
  }
  # 每个细菌节点取 top-k 真菌
  for (j in 1:nb) {
    v <- abs(sr[,j]); v[padj[,j]>=0.05 | is.na(v)] <- NA
    if (sum(!is.na(v))>0) {
      o <- order(-v, na.last=NA)[1:min(k,sum(!is.na(v)))]
      keep[o,j] <- TRUE
    }
  }
  el <- which(keep, arr.ind=TRUE)
  cat(sprintf("\n=== %s (n=%d) 边=%d ===\n", tag, length(samples), nrow(el)))
  if (nrow(el)<10) return(NULL)
  ed <- data.frame(from=paste0("F:",rownames(sr)[el[,1]]), to=paste0("B:",colnames(sr)[el[,2]]),
                   weight=sr[el], stringsAsFactors=FALSE)
  ed <- ed[!duplicated(paste(pmin(ed$from,ed$to),pmax(ed$from,ed$to))),]
  g <- graph_from_data_frame(ed, directed=FALSE)
  V(g)$type <- ifelse(grepl("^F:",V(g)$name),"Fungi","Bacteria")
  E(g)$w <- abs(E(g)$weight)
  cat(sprintf("节点%d (真菌%d/细菌%d) 平均度%.1f 模块度%.3f\n",
      vcount(g), sum(V(g)$type=="Fungi"), sum(V(g)$type=="Bacteria"),
      mean(degree(g)), modularity(cluster_louvain(g, weights=E(g)$w))))
  # 跨类边比例
  el2 <- as_edgelist(g)
  cross <- mean(grepl("^F:",el2[,1]) != grepl("^F:",el2[,2]))
  cat(sprintf("跨界边比例 %.1f%%\n", cross*100))
  dg <- sort(degree(g), decreasing=TRUE)
  cat("枢纽Top5:", paste(head(names(dg),5),collapse=", "), "\n")
  write.csv(ed, file.path(OUT,paste0("net_knn_",tag,".csv")), row.names=FALSE)
  data.frame(host=tag, n=length(samples), nodes=vcount(g),
             fungi=sum(V(g)$type=="Fungi"), bacteria=sum(V(g)$type=="Bacteria"),
             edges=nrow(ed), mean_degree=round(mean(degree(g)),2),
             modularity=round(modularity(cluster_louvain(g,weights=E(g)$w)),3),
             cross_pct=round(cross*100,1),
             hub_fungi=paste(head(names(dg)[grepl("^F:",names(dg))],3),collapse=";"))
}
res <- list(build_knn(colnames(fg),"global"))
for (h in hosts) res[[h]] <- build_knn(meta$sample[meta$host==h], h)
tab <- do.call(rbind, res[!sapply(res,is.null)])
write.table(tab, file.path(OUT,"network_topology.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("\n=== 拓扑汇总 ===\n"); print(tab[,c("host","n","nodes","edges","mean_degree","modularity","cross_pct")], row.names=FALSE)
