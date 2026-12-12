#!/usr/bin/env Rscript
# 基于方差分量的解析功效分析（PERMANOVA 近似）
# 观测: 研究方差 51.5%, 残差 48.5% (宿主嵌套在研究内，无法单独估计)

power_permanova <- function(n_host=5, k_study, n_cell, var_host, var_study=0.515, var_resid=0.485) {
  N <- n_host * k_study * n_cell
  df1 <- n_host - 1
  df2 <- N - n_host - (k_study - 1) - 1
  if (df2 < 1) return(NA)
  f2 <- var_host / (var_study + var_resid)
  lambda <- N * f2
  fcrit <- qf(0.95, df1, df2)
  pf(fcrit, df1, df2, ncp=lambda, lower.tail=FALSE)
}

cat("=== 场景A：交叉设计（每研究含全部5宿主）===\n")
cat(sprintf("%-12s", "宿主方差"))
for (k in c(1,3,5,10)) cat(sprintf("%-14s", paste0(k,"个研究")))
cat("\n")
need_tab <- data.frame()
for (vh in c(0.05,0.10,0.15,0.20,0.124)) {
  cat(sprintf("%-12s", sprintf("%.1f%%", vh*100)))
  for (k in c(1,3,5,10)) {
    ns <- 3:100
    pw <- sapply(ns, function(n) power_permanova(k_study=k, n_cell=n, var_host=vh))
    need <- if(any(pw>=0.8, na.rm=TRUE)) min(ns[which(pw>=0.8)]) else NA
    cat(sprintf("%-14s", ifelse(is.na(need)," >100", paste0(need,"/宿主"))))
    need_tab <- rbind(need_tab, data.frame(var_host=vh, n_study=k, n_per_cell=need,
      total=ifelse(is.na(need), NA, 5*k*need)))
  }
  cat("\n")
}

cat("\n=== 场景B：当前设计（每研究仅1宿主）===\n")
cat("宿主与研完全共线 → 控制研究后宿主自由度=0\n")
cat("→ 无论多少样本，宿主效应在统计上不可估计（功效无定义，非有限值）\n")

cat("\n=== 场景C：每研究含部分宿主（如每研究2个宿主）===\n")
for (nh in c(2,3)) {
  cat(sprintf("\n每研究 %d 个宿主:\n", nh))
  for (vh in c(0.10, 0.15, 0.20)) {
    ns <- 3:100
    pw <- sapply(ns, function(n) power_permanova(n_host=nh, k_study=8, n_cell=n, var_host=vh))
    need <- if(any(pw>=0.8, na.rm=TRUE)) min(ns[which(pw>=0.8)]) else NA
    cat(sprintf("  宿主方差%.0f%%: %s 样本/宿主/研究 (总 %s)\n", vh*100,
        ifelse(is.na(need)," >100", need), ifelse(is.na(need),"-", nh*8*need)))
  }
}

write.table(need_tab, "results/power_analysis.tsv",
            sep="\t", quote=FALSE, row.names=FALSE)
