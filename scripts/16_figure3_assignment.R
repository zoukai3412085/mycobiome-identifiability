#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 16_figure3_assignment.R
#
# Figure 3. Species-level assignment is precise when the species is in the
# database and disperses when it is not.
#
#   a  database species receiving reads, for 5 in-database and 5 absent species
#   b  reads assigned against the number of species receiving reads
#   c  distribution of reads per positive sample across the detected species
#
# Requires: results/controls_summary.tsv (from 14_summarise_controls.py)
# Output:   results/Figure3.png
# ---------------------------------------------------------------------------

suppressMessages({library(ggplot2); library(patchwork)})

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

ct <- read.delim(file.path(O, "controls_summary.tsv"), stringsAsFactors = FALSE)
ct$group <- factor(ifelse(ct$group == "in", "In database", "Absent from database"),
                   levels = c("In database", "Absent from database"))
ct$species <- factor(ct$species, levels = ct$species[order(ct$group, ct$n_species_hit)])
COL <- c("In database" = "#5C8A9E", "Absent from database" = "#B5533C")

pa <- ggplot(ct, aes(species, n_species_hit, fill = group)) +
  geom_col(width = .7) +
  geom_text(aes(label = n_species_hit), hjust = -.25, size = 2.5) +
  coord_flip() + scale_fill_manual(values = COL, name = NULL) + th +
  scale_y_continuous(limits = c(0, 62), expand = c(0, 0)) +
  labs(x = NULL, y = "Database species receiving reads", tag = "a") +
  theme(legend.position = c(.72, .22))

pb <- ggplot(ct, aes(n_species_hit, n_assigned, colour = group)) +
  geom_point(size = 2.2) + scale_y_log10() +
  scale_colour_manual(values = COL, name = NULL) + th +
  labs(x = "Database species receiving reads",
       y = "Reads assigned to species\n(per 40,000 input reads)", tag = "b") +
  theme(legend.position = c(.72, .85))

m <- as.matrix(read.delim(file.path(M, "species_counts.tsv"), row.names = 1, check.names = FALSE))
pp <- data.frame(per_sample = rowSums(m) / pmax(rowSums(m > 0), 1))
pp <- pp[is.finite(pp$per_sample) & pp$per_sample > 0, , drop = FALSE]

pc <- ggplot(pp, aes(per_sample)) +
  geom_histogram(bins = 70, fill = "grey55", colour = NA) +
  geom_vline(xintercept = 40, linetype = "dashed", linewidth = .4, colour = "#B5533C") +
  annotate("rect", xmin = -Inf, xmax = 40, ymin = 0, ymax = Inf,
           fill = "#B5533C", alpha = .10) +
  scale_x_log10(limits = c(.5, 1e4)) + th +
  annotate("text", x = 6, y = 120,
           label = sprintf("%.1f%% of species\n<=40 reads", 100 * mean(pp$per_sample <= 40)),
           size = 2.4, colour = "#B5533C", hjust = .5) +
  labs(x = "Reads per positive sample (log scale)", y = "Species", tag = "c")

ggsave(file.path(O, "Figure3.png"), pa / (pb | pc), width = 7.2, height = 5.0, dpi = 600)
cat("Wrote results/Figure3.png\n")
