# Structured ATE with Treatment-Specific Non-Gaussian Error Distributions

This repository contains the R code, public benchmark data, and cached numerical outputs for the manuscript:

**Structured Semiparametric Estimation of Average Treatment Effects with Treatment-Specific Non-Gaussian Error Distributions**

The code reproduces the simulation tables and empirical analyses for ACTG175 and the National Supported Work (NSW) example. The release intentionally excludes older development files and unrelated empirical examples.

## Repository layout

- `code/`: R scripts and helper functions.
- `data/`: public benchmark data used in the empirical illustrations.
- `sim/`: cached Monte Carlo outputs and LaTeX simulation tables.
- `results/`: cached empirical results, LaTeX tables, and figures.
- `tables/`: duplicate convenience copy of the final LaTeX tables.
- `manuscript/`: manuscript and supplementary PDFs corresponding to this code release.

## R dependencies

The structured estimators use base R and `MASS`. Comparator methods use optional packages including `WeightIt`, `DoubleML`, `mlr3`, `mlr3learners`, `hal9001`, `madr`, `mgcv`, `nnet`, `bartCause`, and `grf`.

To install the main dependencies:

```r
install.packages(c(
  "MASS", "WeightIt", "DoubleML", "mlr3", "mlr3learners",
  "hal9001", "mgcv", "nnet", "bartCause", "grf"
), repos = "https://cloud.r-project.org")

install.packages(
  "madr",
  repos = c("https://cran.r-universe.dev", "https://cloud.r-project.org")
)
```

## Reproducing the main analyses

Run commands from the repository root.

### Simulation tables

The full Monte Carlo runs use 1000 replications and can take substantial time because they include several adaptive comparator estimators.

```sh
Rscript code/run_treatment_specific_overlap_simulation.R which=common reps=1000 mc_cores=8
Rscript code/run_treatment_specific_overlap_simulation.R which=treatment reps=1000 mc_cores=8
Rscript code/run_treatment_specific_overlap_simulation.R which=boundary reps=1000 mc_cores=8
```

The manuscript-ready paired tables can be regenerated from the cached summary files:

```sh
Rscript code/write_arm_error_tables.R sim/treatment_overlap_n500_mc1000_summary.csv sim/treatment_specific_shape_overlap_table.tex shape_strong shape_weak tab:treatment_specific_shape
Rscript code/write_arm_error_tables.R sim/treatment_overlap_n500_mc1000_summary.csv sim/treatment_specific_scale_overlap_table.tex scale_strong scale_weak tab:treatment_specific_scale
```

The within-arm shape-violation sensitivity table is included as `sim/within_arm_shape_violation_table.tex`.

### Empirical tables

```sh
Rscript code/run_actg175_analysis.R
Rscript code/run_nsw_analysis.R outcome_scale=raw
```

### Figures and residual diagnostics

```sh
Rscript code/make_empirical_outcome_distribution_figure.R
Rscript code/make_simulation_summary_figure.R
Rscript code/generate_empirical_residual_diagnostics.R
Rscript code/make_nsw_supplementary_figures.R data/nsw_mixtape.csv results/nsw_main_results.csv results raw
```

## Notes

- ACTG175 is analyzed as a randomized HIV trial benchmark with week-20 CD4 count as the continuous outcome.
- NSW is analyzed on the original 1978-earnings dollar scale and is intentionally difficult because earnings are right-skewed with substantial mass at zero.
- Cached outputs are included so that manuscript tables can be inspected without rerunning the full 1000-replication simulation study.
