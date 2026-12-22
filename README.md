# Structured Semiparametric Estimation of Average Treatment Effects with Treatment-Specific Non-Gaussian Error Distributions

Replication materials for the Statistical Papers revision. The current files are listed in [FILES.sha256](./FILES.sha256). Older manuscript PDFs and NSW outputs are not part of this revision.

## Table 4: nonlinear conditional means

[Download the standalone Table 4 archive](./Table_4_reproduction.zip). It contains all scripts, synthetic results, convergence diagnostics and an internal README for Sections 5.1 and 5.5 and Supplementary Section 6.1. The analysis compares full and reduced mean models on the same 1,000 simulated datasets of size 500. The two added terms are `0.5*(W1^2 - 1)` and `0.5*A*W1*W2`. The true ATE is 0.75.

Extract this ZIP in a **separate, empty directory**. Do not merge its `code/` folder with the repository. To inspect the published numbers without refitting, open `reference/summary.csv` and `reference/paired.csv`. To refit, follow the enclosed README and run these commands from the extracted directory:

```sh
Rscript code/run_reviewer2_mean.R 4 1000
Rscript code/collect_reviewer2_mean.R
```

The collector writes new files under `results/reviewer2_mean/`. Table 4 is independent of the scripts below. The ACTG175 and birthweight analyses are now Tables 5 and 6, respectively.

## Choose a check

| Task | Command | Input |
| --- | --- | --- |
| Compare Tables 2–3, 5–6, S1 and S2 with the supplied summaries | `Rscript verify_results.R` | GitHub folder, base R, offline |
| Recompute the main, grid and four-level sensitivity summaries from replications | `Rscript verify_results.R --full` | Full ZIP, base R, offline |
| Rebuild the 17 numerical tables other than Table 4 (Tables 2–3, 5–6 and S1–S13) and compare their TeX lines | `Rscript rebuild_tables.R` | Full ZIP, R with data.table, Python 3.9+ |
| Refit all five structured estimators for a historical or expanded dataset | `Rscript replay_simulation.R historical 2803` or `Rscript replay_simulation.R expanded 166` | Full ZIP, R packages and a C++ toolchain |

The offline summary check uses the files in this repository. The tasks marked **Full ZIP** require the separate legacy archive `structured-ate-sp-revision-2.zip` with replication records; it is not the GitHub source download or the Table 4 ZIP. The table numbers inside that archive predate the insertion of Table 4. To verify the current repository files on macOS, run `shasum -a 256 -c FILES.sha256` at the repository root.

The table rebuild writes to a new `rebuilt-*` directory. It regenerates the simulation summaries and plots using archived synthetic estimates, solver diagnostics and the S2 summary. It reconstructs the application tables and interval plots from aggregate results; it does not refit the empirical models. Use `verify_results.R --full` to check the S2 summary against its raw records. Table 1 is a conceptual comparison, not a numerical result. TeX files are fragments for the paper, not standalone documents. Minor numeric or rendering differences can be environment-dependent.

## Methods and numerical settings

The primary estimator is the arm-specific efficient-score plug-in. The targeted-score estimator (TSE) and the one-step estimator are auxiliary comparisons. The CSV label `targeted-score` corresponds to `TSE` in the tables. Forest-based TMLE is a separate comparator. The randomized shift comparator uses the authors' [parTreat](https://github.com/michaelpollmann/parTreat) implementation, not the proposed estimator.

- The plug-in solves the full regression score equation. The TSE starts separately at OLS and solves a scalar equation in the ATE direction. See Sections 4.3–4.4.
- `code/revision_final_solver.R` is the final simulation entry point. It calls `revision_stabilized_solver.R` and, only for unresolved arm-specific plug-in fits, `arm_root_restart.R`. The restart changes the starting point, not the score equation, convergence tolerance or estimator. There is no substitution of TSE for an unresolved plug-in.
- `code/revision_estimators.R` and `code/revision_kde.cpp` implement the Gaussian kernel score. With training group size n and residual SD s (after the variance floor), the bandwidth is `max(1.06 * s * n^(-1/5), 0.15 * s, 1e-4)`. The floor stabilizes finite-sample calculations. The asymptotic analysis requires a vanishing bandwidth chosen so that the density and derivative estimators attain the rates in (C3). Numerical convergence does not establish these rates.
- The simulation tolerance is `1e-6`, with five repetitions of five-fold cross-fitting. The empirical analyses retain the reported application implementation, with tolerance `1e-10` and ten repetitions of five-fold cross-fitting. See Supplementary Section 2. The one-step and external benchmarks do not use the iterative score criterion. Finite outputs are retained; convergence and conditional summaries are separate.

## Results map

| Manuscript | Released files |
| --- | --- |
| Tables 2–3 and S1 | `sim/*_table.tex`; `results/revision_report/main_summary.csv` |
| S2: four levels of within-arm shape variation | `sim/within_arm_shape_violation_table.tex`; `results/s2_gradient/summary.csv`; in full ZIP, `raw.csv`, hashes and convergence checks in that directory |
| S6–S9: size, allocation, randomization, convergence | `results/revision_report/grid_summary.csv`, `grid_solver_summary.csv` and corresponding TeX fragments |
| S10–S13: targeting, conditional summaries and small-arm results | `results/revision_report/`; S13 uses the same final grid cell as S7, not the independent numerical check |
| Final starts and independent numerical check | `results/final_arm/checked_cells.csv`; full ZIP also includes study and validation estimates and training-fit audits |
| Table 4: nonlinear conditional means | [Standalone ZIP](./Table_4_reproduction.zip), including `reference/summary.csv`, `reference/paired.csv` and `reference/nonlinear_mean.tex` |
| Tables 5–6, S3–S5 | `results/*_table.tex`; `results/revision_applications_final/` and `results/revision_birthweight_20261121/` |
| Figures 1–2, S1–S5 | PDF and PNG assets directly under `results/`; the raw/log CD4 histogram is supplied as an archived image |
| Exploratory screening | `results/example_screen_20261121/` contains the screening plan, clarifications and summaries for all three candidates |

### Counting replications

The two final CSVs in `results/replications/` cover seven historical scenarios and 21 expanded scenarios, each with 1,000 datasets. The latter include 18 combinations of sample size (250, 500, 1,000), population treatment share (0.20, 0.40, 0.75) and error design, plus three randomized-shift cells. The CSVs already include the final refits of 40 affected datasets (65 training fits required new starts). Do not apply the refits twice. The `*_folds.rds` files retain the columns required to regenerate the diagnostic summaries. `integrity.csv` maps family and source index to the simulated data hashes and original cache provenance. The replay examples above include restarted fits.

S2 uses 1,000 datasets at each severity (0, 1/3, 2/3, 1). The endpoints reuse the verified historical `common_heavy_weak` and `within_shape_weak` cells. Only the two intermediate levels are additional. The independent 500-dataset solver check is not part of either Monte Carlo grid. Historical `sim/*_raw.csv` files in the ZIP are **inputs** used to reconstruct legacy comparator estimates, not revised results.

## Refitting

The analysis used R 4.6.1. See `environment/package_versions.csv` for package versions. For a single replay, install Rcpp, rootSolve, numDeriv, digest and MASS, and configure an R C++ compiler. For a full refit also install the listed comparator packages (including [madr](https://cran.r-universe.dev/madr) and [parTreat](https://github.com/michaelpollmann/parTreat)), haven and Python 3.9+ for table formatting. The full drivers use Unix shell commands and forked R workers. Use a fresh copy and the recorded software versions. The production checks deliberately stop if frozen solver counts, hashes or reconstructed fits disagree.

- **Applications:** `sh run_applications.sh` creates a separate `refit-applications.*` workspace. It downloads [ACTG175](https://github.com/mijeong-kim/structured-ate-unknown-errors/blob/main/data/ACTG175.txt) and the [Stata Press cattaneo2 extract](https://www.stata-press.com/data/r13/cattaneo2.dta), checks source hashes, and runs the trial, log-CD4 and observational birthweight analyses. The repeated ACTG175 export after benchmark refinement is intentional. For offline input put the matching files under `data/ACTG175.txt` and `data/example_screen_20261121/cattaneo2.dta`. `Rscript prepare_data.R both` can be run separately to check the inputs. Do not share the resulting data, fitted objects or individual predictions.
- **Optional exploratory screen:** in a separate copy run `Rscript prepare_data.R both`, then `Rscript code/acquire_example_candidates.R` and `Rscript code/screen_causal_examples.R Cattaneo 10` (also NHEFS and Lindner). See `environment/source_manifest.csv` for the original public sources. These are exploratory checks, not additional main applications.
- **Long simulation run:** from the full ZIP, `CORES=4 sh run_all_simulations.sh` creates a separate `refit-simulations.*` workspace. It reconstructs the historical comparators using the supplied inputs, recomputes the enlarged-budget benchmarks, runs the expanded grid, applies continuation and verified restarts, and runs the two additional S2 levels. It needs substantial disk space and computation. The defaults preserve replication indices, seeds and scoring tolerances. The shorter archive checks above do not require a production rerun.

The current replication files listed in `FILES.sha256` exclude participant-level empirical records, review correspondence and manuscript sources. Keep generated working directories outside any public upload.
