#!/usr/bin/env Rscript
suppressMessages({library(randomForest)})
B <- "."; M <- file.path(B,"data")
A <- file.path(B,"results")
gen <- read.delim(file.path(M,"genus_counts.tsv"), row.names=1, check.names=FALSE)
meta <- read.delim(file.path(M,"metadata.tsv"), stringsAsFactors=FALSE)
meta <- meta[match(colnames(gen), meta$sample),]
hosts <- c("pig","chicken","duck","dog","cat")
keep <- rowSums(gen/rowSums(gen)>0.0001)/ncol(gen) >= 0.2
X <- log(t(sweep(gen[keep,],2,colSums(gen),"/"))+1e-4)
meta$host <- factor(meta$host, levels=hosts)

# === 随机 10 折 CV（固定种子）===
set.seed(42)
folds <- sample(rep(1:10, length.out=nrow(meta)))
correct <- 0
for (f in 1:10) {
  tr <- folds != f
  set.seed(42+f)
  rf <- randomForest(x=X[tr,], y=meta$host[tr], ntree=300)
  correct <- correct + sum(predict(rf, X[!tr,]) == meta$host[!tr])
}
acc_random <- 100*correct/nrow(meta)

# === 留一研究（固定种子）===
studies <- unique(meta$project)
allpred <- data.frame(true=meta$host, pred=meta$host, stringsAsFactors=FALSE)
for (s in studies) {
  tr <- meta$project != s
  set.seed(42 + which(studies==s))
  rf <- randomForest(x=X[tr,], y=meta$host[tr], ntree=300)
  allpred$pred[!tr] <- as.character(predict(rf, X[!tr,]))
}
allpred$true <- factor(allpred$true, levels=hosts)
allpred$pred <- factor(allpred$pred, levels=hosts)
tab <- table(true=allpred$true, pred=allpred$pred)
acc_loso <- 100*sum(diag(tab))/sum(tab)
ba <- 100*mean(sapply(hosts, function(h) tab[h,h]/sum(tab[h,])))

cat(sprintf("随机CV: %.1f%%\n", acc_random))
cat(sprintf("留一研究: %.1f%%\n", acc_loso))
cat(sprintf("平衡准确率: %.1f%%\n", ba))
cat(sprintf("差值: %.1f 百分点\n", acc_random - acc_loso))
cat("\n各宿主 recall:\n")
for (h in hosts) cat(sprintf("  %-9s %d%% (%d/%d)\n", h, round(100*tab[h,h]/sum(tab[h,])), tab[h,h], sum(tab[h,])))
cat(sprintf("鸡→猪: %d/%d\n", tab["chicken","pig"], sum(tab["chicken",])))
# CI
ci <- binom.test(round(acc_loso*nrow(meta)/100), nrow(meta))$conf.int
cat(sprintf("留一研究 95%%CI: %.1f-%.1f\n", 100*ci[1], 100*ci[2]))
# 保存
cm <- as.data.frame.matrix(tab); cm <- cbind(true=rownames(cm), cm)
write.table(cm, file.path(A,"tables","TableS10_confusion.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
res <- data.frame(scheme=c("random_CV","leave_one_study_out"),
                  accuracy=c(acc_random, acc_loso), balanced_accuracy=c(NA, ba))
write.table(res, file.path(A,"host_prediction.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("已保存\n")
