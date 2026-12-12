#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 18_figure6_correction.R
#
# Figure 6. Batch correction cannot substitute for a crossed design.
#
# Host R2 before and after correction, in the nested archive (left) and in a
# synthetic crossed design built from the same samples (right). Within-study
# centering and limma::removeBatchEffect abolish the signal in the archive
# (7.30% to 0.03% and 0.00%) but preserve it in the crossed design
# (6.87% to 7.32%).
#
# Requires: results/batch_method_comparison_species.tsv
# Output:   results/Figure6.png
# ---------------------------------------------------------------------------

suppressMessages({library(ggplot2)})

B <- "."
O <- file.path(B, "results")

cmp <- read.delim(file.path(O, "batch_method_comparison_species.tsv"),
                  stringsAsFactors = FALSE)
# columns: design, baseline_R2, baseline_p, centering_R2, limma_R2, limma_p
# rows:    nested (real archive), crossed (synthetic)

d <- rbind(
  data.frame(design = "Nested design (real archive)", method = "No correction", R2 = cmp$baseline_R2[1]),
  data.frame(design = "Nested design (real archive)", method = "Centering",     R2 = cmp$centering_R2[1]),
  data.frame(design = "Nested design (real archive)", method = "limma",         R2 = cmp$limma_R2[1]),
  data.frame(design = "Crossed design (synthetic)",   method = "No correction", R2 = cmp$baseline_R2[2]),
  data.frame(design = "Crossed design (synthetic)",   method = "Centering",     R2 = cmp$centering_R2[2]),
  data.frame(design = "Crossed design (synthetic)",   method = "limma",         R2 = cmp$limma_R2[2])
)
d$method <- factor(d$method, levels = c("No correction", "Centering", "limma"))
d$design <- factor(d$design, levels = c("Nested design (real archive)", "Crossed design (synthetic)"))

th <- theme_bw(base_size = 8) + theme(
  panel.grid.minor = element_blank(),
  panel.grid.major.x = element_blank(),
  axis.text = element_text(colour = "grey20", size = 7),
  axis.title = element_text(size = 8),
  strip.background = element_blank(),
  legend.position = "none")

p <- ggplot(d, aes(method, R2, fill = method)) +
  geom_col(width = .65) +
  geom_text(aes(label = sprintf("%.2f", R2)), vjust = -0.4, size = 2.6) +
  facet_wrap(~design, nrow = 1) +
  scale_fill_manual(values = c("No correction" = "#5C8A9E",
                               "Centering"     = "#B5533C",
                               "limma"         = "#D98F4E")) +
  scale_y_continuous(limits = c(0, 9), expand = c(0, 0)) +
  labs(y = expression("Host " * R^2 * " (%)"), x = NULL) +
  th

ggsave(file.path(O, "Figure6.png"), p, width = 7.2, height = 2.8, dpi = 600)
cat("Wrote results/Figure6.png\n")
