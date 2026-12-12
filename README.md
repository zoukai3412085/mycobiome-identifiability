# Two barriers to host-effect inference in public gut mycobiome metagenomes

Analysis code and data for the manuscript:

> **Two independent barriers to inferring host effects from public gut mycobiome
> metagenomes: assignment noise and study confounding**

The repository accompanies a reanalysis of 902 gut metagenomes from 78 studies
across five host species (pig, chicken, duck, dog, cat). It documents two
independent reasons why host effects cannot be estimated from such compilations,
and what would be required to estimate them.

---

## What the analysis shows

| Barrier | Evidence | Where |
|---|---|---|
| **Species-level assignment** | Reads from five species absent from the reference database scatter across 12–55 database species at 1–40 reads each, while 56–99% remain unclassified. 95% of the 1,939 detected species sit in that same low-abundance band, and 10 of the 43 core species are ecologically impossible in a mammalian gut. | `13`–`16`, Figures 3–4 |
| **Study confounding** | Every study sampled a single host, so the design matrix is rank deficient by four degrees of freedom (82 columns, rank 78). Study identity explains 38–52% of community variation against 3.7–12.4% for host. Centering and limma remove the host term entirely (7.30% to 0.03% and 0.00%); the same procedures preserve it in a crossed design (6.87% to 7.32%). | `03`–`05`, Figures 5–7 |

The two barriers are independent: restricting the analysis to 43 core species
leaves the study-to-host ratio at 4.4, against 4.2 for the full 1,939-species
table and 4.1 at genus rank.

---

## Repository layout

```
.
├── data/          abundance matrices and sample metadata
├── scripts/       analysis code, numbered in run order
├── results/       key result tables and the two figures generated here
├── README.md
├── CHANGELOG.md
└── LICENSE
```

### Data

| File | Rows × columns | Content |
|---|---|---|
| `metadata.tsv` | 902 × 5 | sample, host, study, total reads, fungal reads |
| `species_counts.tsv` | 1,939 × 902 | Kraken2 species-level counts |
| `genus_counts.tsv` | 475 × 902 | genus-level counts |
| `phylum_counts.tsv` | 10 × 902 | phylum-level counts |
| `bacteria_genus_counts.tsv` | 496 × 902 | bacterial genus counts, same samples |

Sample identifiers correspond to ENA/SRA accessions listed in Table S1 of the
manuscript.

---

## Scripts

Run from the repository root. Scripts expect `data/` alongside them and write to
`results/`.

| Script | Purpose | Output |
|---|---|---|
| `01_aggregate_taxa.py` | Aggregate Kraken2 reports to species, genus, phylum matrices | the `data/*_counts.tsv` files |
| `02_core_analysis.R` | Composition, diversity, core mycobiome, PERMANOVA | Tables S5–S7, Figure 2 |
| `03_permanova_multimetric.R` | Variance partitioning with four distance metrics, 9,999 permutations, fixed seed | `permanova_multimetric.tsv`, Table 1 |
| `04_robustness.R` | Ratio stability under filtering and rarefication | Table S9 |
| `05_identifiability.R` | Rank-deficiency and graph diagnostics; `identifiability()` and `required_crossed()` | Figure 4 of the manuscript, text statistics |
| `06_power_analysis.R` | Power to detect a host effect in crossed designs | Figure S5 |
| `07_host_prediction.R` | Random forest host classification, random CV versus leave-one-study-out | Table S4, Figure 5c |
| `08_ancombc2.R` | Differential abundance, global and pairwise | Table S10 |
| `09_network.R` | Cross-kingdom co-occurrence network | Table S11, Figure S6 |
| `10_figures_1_2_5.R` | Figures 1, 2 and 5 | — |
| `11_figures_7_S1_S3.R` | Figures 7, S1, S2 and S3 | — |
| `12_power_figure.R` | Assembles the power figure | Figure S5 |
| `13_simulate_reads.py` | Simulate 150-bp reads from a genome, with or without substitution errors | control FASTA |
| `14_summarise_controls.py` | Summarise Kraken2 reports from the simulated controls | `controls_summary.tsv` |
| `15_richness_attribution.R` | Richness instability, rarefaction, credible richness, attribution | `richness_by_sample.tsv` |
| `16_figure3_assignment.R` | Figure 3 | `Figure3.png` |
| `17_figure4_depth.R` | Figure 4 | `Figure4.png` |
| `18_figure6_correction.R` | Figure 6 | `Figure6.png` |

---

## Reproducing the controls

The controls require a Kraken2 database built from the 1,943 fungal genomes
listed in Table S3, and the ten test genomes described in the manuscript
(accessions in the Methods). In outline:

```bash
# 1. simulate 40,000 reads from each test genome
python3 scripts/13_simulate_reads.py genome.fna.gz out.fa 40000 0

# 2. classify against the fungal database
kraken2 --db fungi_k2 --confidence 0.1 --report out.report \
        --use-names --output /dev/null out.fa

# 3. summarise all reports
python3 scripts/14_summarise_controls.py reports/ results/controls_summary.tsv

# 4. figure
Rscript scripts/16_figure3_assignment.R
```

To reproduce the error-robustness check, re-run step 1 with an error rate of
`0.005`.

---

## Requirements

- R ≥ 4.3, with `vegan`, `ggplot2`, `patchwork`, `igraph`, `randomForest`,
  `Hmisc`, `ANCOMBC`, `reshape2`
- Python ≥ 3.9 (standard library only)
- Kraken2 ≥ 2.1 for the classification step

---

## Citation

If you use this code or data, please cite the manuscript above. The archived
release is available at Zenodo (DOI in the manuscript's Data Availability
statement).

## License

MIT. See `LICENSE`.
