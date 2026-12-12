# Changelog

## v3.0.0 — December 2026

Release accompanying the manuscript *Two independent barriers to inferring host
effects from public gut mycobiome metagenomes: assignment noise and study
confounding*.

**Added**

- `13_simulate_reads.py`, `14_summarise_controls.py`: simulated-read controls
  that measure what the classifier does when a species is present in, or absent
  from, the reference database. This is the evidence behind the first barrier and
  was not part of earlier releases.
- `15_richness_attribution.R`: richness instability across studies, rarefaction,
  credible richness after minimum-abundance filters, and the correlations
  between richness and sequencing depth, fungal fraction and assignment rate.
- `16_figure3_assignment.R`, `17_figure4_depth.R`: Figures 3 and 4.
- `18_figure6_correction.R`: Figure 6, previously generated ad hoc.
- `results/`: the key result tables (PERMANOVA, controls, crossed-design
  simulation, host prediction, kingdom comparison) as plain TSV.

**Changed**

- `03_permanova_multimetric.R` now fixes the random seed and uses 9,999
  permutations for both terms, so the reported P values are reproducible. The
  variance components are unaffected.
- Script filenames are numbered in run order.

**Fixed**

- The fungal reference database table now records genome size and GC content
  recomputed from the assemblies themselves; 39 assemblies present in the
  database were missing from the previous table, and two fields were misaligned
  for part of the rows.

## v2.0.0 — November 2026

Added the identifiability diagnostics, the batch-correction comparison, the
crossed-design simulation and the power analysis.

## v1.0.0 — September 2026

Initial release: abundance matrices, sample metadata and the composition and
diversity scripts.
