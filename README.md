# identifiability of host effects in pooled public metagenomes

Code accompanying:

> **Estimating host effects from public metagenomes requires crossed sampling, not batch correction**

Submitted to *Molecular Ecology Resources*.

## What this repository contains

`identifiability.R` — an R implementation of the identifiability criterion described
in the paper. It applies to any multi-study dataset that carries host and batch
labels, not only to the metagenome archive analysed there.

| Function | Purpose |
|---|---|
| `identifiability(data, host, study)` | Is the host effect estimable? Reports crossed batches, design-matrix rank and deficiency, connected components of the host graph, and per-contrast estimability. |
| `required_crossed(var_host, var_study, var_resid, k_study)` | Samples per host needed for a target power in a fully crossed design. |
| `estimate_components(dist, host, study)` | Variance partition (study, host given study, residual) from a distance matrix. |
| `archive_report(...)` | One call returning a tidy summary table. |

Base R only. No dependencies.

## Quick start

```r
source("identifiability.R")

## three hosts, each sampled by its own study
m <- data.frame(
  sample = paste0("s", 1:9),
  host   = rep(c("pig", "chicken", "duck"), each = 3),
  study  = rep(c("A", "B", "C"), each = 3)
)
identifiability(m, host = "host", study = "study", verbose = FALSE)
# 3 components, deficiency 2, 0 of 3 contrasts estimable -> not identifiable

## move the chickens into study A
m2 <- m; m2$study[4:6] <- "A"
identifiability(m2, "host", "study", verbose = FALSE)
# 2 components, deficiency 1, 1 of 3 contrasts estimable -> partial

## one study containing all three hosts
m3 <- m; m3$study <- "A"
identifiability(m3, "host", "study", verbose = FALSE)
# 1 component, deficiency 0, 3 of 3 contrasts estimable -> identifiable
```

## Criterion

Two hosts are comparable only if some study contains both. Connect hosts that
co-occur in a study; the host effect is identifiable exactly when that graph is
connected. The rank deficiency of the design matrix equals the number of
connected components minus one.

## Data

The abundance matrices, sample metadata and the full analysis pipeline are
archived at Zenodo: <https://doi.org/10.5281/zenodo.24597443>

## Other scripts

`core902.R`, `robust.R`, `ancombc2.R`, `net_knn.R`, `rf_final.R`, `power2.R`,
`pos_fig.R`, `figfinal.R`, `figrest.R` reproduce the analyses and figures in the
paper; `agg3.py` aggregates Kraken2 reports into count matrices.

## License

MIT. See `LICENSE`.
