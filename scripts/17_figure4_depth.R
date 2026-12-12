#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 17_figure4_depth.R
#
# Figure 4. Detection depth varies 25-fold across studies and is not a
# sampling artefact.
#
#   a  species detected per sample for each of the 78 studies, ordered by median
#   b  species detected against fungal reads per sample
#   c  species detected before and after rarefaction, with study R2 above each box
#
# Output: results/Figure4.png
# ---------------------------------------------------------------------------

suppressMessages({library(ggplot2); library(patchwork); library(vegan)})

B <- "."
M <- file.path(B, "data")
O <- file.path(B, "results")

th <- theme_bw(base_size = 8) + theme(
  panel.grid.minor = element_blank(),
  panel.grid.major = element_line(linewidth = 0.25, colour = "grey90"),
  axis.text = element_text(colour = "grey20", size = 7),
  axis.title = element_text(size = 8),
  plot.tag = element_text(size = 10, face = "bold"),
  legend.key.size = unit(0.35, "cm"),
  legend.text = element_text(size = 6.5), legend.title = element_text(size = 7))

m  <- as.matrix(read.delim(file.path(M, "species_counts.tsv"), row.names = 1, check.names = FALSE))
md <- read.delim(file.path(M, "metadata.tsv"), stringsAsFactors = FALSE)
md <- md[match(colnames(m), md$sample), ]

rich <- colSums(m > 0)
dep  <- colSums(m)
d <- data.frame(rich = rich, dep = dep, study = md$project, host = md$host)

# ---- panel a
med <- tapply(d$rich, d$study, median)
d$study <- factor(d$study, levels = names(sort(med)))

pa <- ggplot(d, aes(study, rich, fill = host)) +
  geom_boxplot(outlier.size = 0.25, linewidth = 0.2) +
  scale_fill_manual(values = c(pig = "#B5533C", chicken = "#D98F4E", duck = "#5C8A9E",
                               dog = "#7FA65A", cat = "#8E7CC3"), name = NULL) + th +
  scale_y_log10() +
  labs(x = "Study (ordered by median)", y = "Species detected per sample", tag = "a") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.position = c(.12, .82), legend.direction = "horizontal",
        legend.text = element_text(size = 6))

# ---- panel b
pb <- ggplot(d, aes(dep, rich)) +
  geom_point(size = 0.8, alpha = .45, colour = "#5C8A9E") +
  scale_x_log10() + scale_y_log10() + th +
  annotate("text", x = min(d$dep) * 1.3, y = max(d$rich) * 0.92,
           label = sprintf("Spearman r = %.2f", cor(d$rich, d$dep, method = "spearman")),
           size = 2.5, hjust = 0) +
  labs(x = "Fungal reads per sample", y = "Species detected", tag = "b")

# ---- panel c
set.seed(1)
target <- quantile(dep, .25)
rare <- matrix(0L, nrow(m), ncol(m))
for (j in seq_len(ncol(m))) {
  p <- m[, j] / sum(m[, j])
  idx <- sample.int(nrow(m), target, replace = TRUE, prob = p)
  rare[, j] <- tabulate(idx, nbins = nrow(m))
}
r1 <- colSums(rare > 0)
r2 <- 100 * adonis2(dist(rich) ~ factor(d$study), permutations = 999)$R2[1]
r3 <- 100 * adonis2(dist(r1)   ~ factor(d$study), permutations = 999)$R2[1]

lab2 <- sprintf("Rarefied to %s reads", format(target, big.mark = ","))
dd <- data.frame(stage = factor(c(rep("Observed", ncol(m)), rep(lab2, ncol(m))),
                                levels = c("Observed", lab2)),
                 value = c(rich, r1))

pc <- ggplot(dd, aes(stage, value, fill = stage)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.25, width = .55) +
  scale_fill_manual(values = c("#5C8A9E", "#9DB4C0"), guide = "none") + th +
  scale_y_log10() +
  annotate("text", x = 1, y = max(rich) * 0.95, label = sprintf("study R2 = %.1f%%", r2), size = 2.4) +
  annotate("text", x = 2, y = max(rich) * 0.95, label = sprintf("study R2 = %.1f%%", r3), size = 2.4) +
  labs(x = NULL, y = "Species detected", tag = "c")

ggsave(file.path(O, "Figure4.png"), pa / (pb | pc), width = 7.2, height = 5.0, dpi = 600)
cat(sprintf("Wrote results/Figure4.png (study R2 %.1f%% -> %.1f%%)\n", r2, r3))
