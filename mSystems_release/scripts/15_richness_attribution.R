#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 15_richness_attribution.R
#
# Species richness in the archive is unstable across studies. This script
# quantifies how unstable, tests whether sequencing depth explains it, and
# reports the credible richness left after minimum-abundance filters.
#
# Outputs (to results/):
#   richness_by_sample.tsv      per-sample richness, depth, assignment rate
#   richness_summary.txt        ranges, variance explained by study, correlations
#
# Run from the repository root:
#   Rscript scripts/15_richness_attribution.R
# ---------------------------------------------------------------------------

suppressMessages(library(vegan))

B <- "."
M <- file.path(B, "data")
O <- file.path(B, "results")
dir.create(O, showWarnings = FALSE)

cnt <- as.matrix(read.delim(file.path(M, "species_counts.tsv"),
                            row.names = 1, check.names = FALSE))
md  <- read.delim(file.path(M, "metadata.tsv"), stringsAsFactors = FALSE)
md  <- md[match(colnames(cnt), md$sample), ]

rich <- colSums(cnt > 0)
dep  <- colSums(cnt)
assigned <- dep / md$fungal_reads

# ---------------------------------------------------------------- per sample
write.table(data.frame(sample = colnames(cnt), host = md$host, study = md$project,
                       species_detected = rich, species_level_reads = dep,
                       fungal_reads = md$fungal_reads, assignment_rate = round(assigned, 4)),
            file.path(O, "richness_by_sample.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sink(file.path(O, "richness_summary.txt"))

cat("=== Species detected per sample ===\n")
cat(sprintf("range %d - %d, median %d\n", min(rich), max(rich), median(rich)))

med_study <- tapply(rich, md$project, median)
cat(sprintf("median per study: %d - %d (%.1f-fold)\n",
            round(min(med_study)), round(max(med_study)),
            max(med_study) / min(med_study)))

cat("\n=== Variance in richness explained by study and host ===\n")
cat(sprintf("study R2 = %.1f%%\n",
            100 * adonis2(dist(rich) ~ factor(md$project), permutations = 999)$R2[1]))
cat(sprintf("host  R2 = %.1f%%\n",
            100 * adonis2(dist(rich) ~ factor(md$host), permutations = 999)$R2[1]))

# ------------------------------------------------------------------ rarefaction
set.seed(1)
target <- quantile(dep, 0.25)
rare <- matrix(0L, nrow(cnt), ncol(cnt))
for (j in seq_len(ncol(cnt))) {
  p <- cnt[, j] / sum(cnt[, j])
  idx <- sample.int(nrow(cnt), target, replace = TRUE, prob = p)
  rare[, j] <- tabulate(idx, nbins = nrow(cnt))
}
rich_rare <- colSums(rare > 0)
cat("\n=== After rarefaction ===\n")
cat(sprintf("depth %s reads; richness %d - %d\n",
            format(round(target), big.mark = ","), min(rich_rare), max(rich_rare)))
cat(sprintf("study R2 = %.1f%%\n",
            100 * adonis2(dist(rich_rare) ~ factor(md$project), permutations = 999)$R2[1]))

# --------------------------------------------------------- credible richness
cat("\n=== Credible richness after minimum-abundance filters ===\n")
for (T in c(5, 10, 20, 50)) {
  k <- colSums(cnt >= T)
  cat(sprintf("  >=%2d reads: median %3d, range %d-%d, study R2 %.1f%%\n",
              T, median(k), min(k), max(k),
              100 * adonis2(dist(k) ~ factor(md$project), permutations = 999)$R2[1]))
}

# ------------------------------------------------------------- attribution
cat("\n=== What predicts richness? (Spearman) ===\n")
cat(sprintf("  fungal reads        %6.3f\n", cor(rich, md$fungal_reads, method = "spearman")))
cat(sprintf("  total reads         %6.3f\n", cor(rich, md$total_reads,  method = "spearman")))
cat(sprintf("  fungal fraction     %6.3f\n", cor(rich, md$fungal_reads / md$total_reads, method = "spearman")))
cat(sprintf("  assignment rate     %6.3f\n", cor(rich, assigned, method = "spearman")))

within <- sapply(split(seq_along(rich), md$project), function(i)
  if (length(i) >= 10) cor(rich[i], md$fungal_reads[i], method = "spearman") else NA)
cat(sprintf("  fungal reads, within study (median): %6.3f\n", median(within, na.rm = TRUE)))

sink()
cat("Done. See results/richness_summary.txt\n")
