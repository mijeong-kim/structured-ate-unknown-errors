# Structured semiparametric estimation of average treatment effects

Reproducibility files for the Statistical Papers revision of **Structured Semiparametric Estimation of Average Treatment Effects with Treatment-Specific Non-Gaussian Error Distributions**.

The primary estimator is the arm-specific efficient-score plug-in. The scalar targeted-score estimator and the one-step update are comparisons, not the primary method. The two empirical applications are the randomized ACTG175 trial (week-20 CD4) and the observational Cattaneo birthweight study (maternal smoking, birthweight in grams). This revision does not use NSW.

## Quick verification

Unzip the release asset, change into the directory containing this README, and run:

```sh
Rscript verify_results.R
Rscript code/make_simulation_summary_figure.R
```

The first command needs only base R and no network. It recomputes all summary columns, including bias, RMSE, interval coverage, width and convergence, from the final replication-level records. It checks 7 original scenarios and 21 expanded cells (1,000 attempted datasets per cell). Nonconverged but finite results are not silently dropped. The second command redraws Figure 1 from the archived summary.

To regenerate a single synthetic dataset and refit the five structured methods on the original folds:

```sh
Rscript replay_simulation.R expanded 1
Rscript replay_simulation.R historical 1
```

The second argument is the production `source_index` for that family in `results/stabilized_all_20261123/integrity.csv`. The replay checks the dataset hash and compares estimates, standard errors, interval endpoints, split variability and convergence to the archive. Use the analysis software versions for close numerical agreement.

## Where to find the published numbers

| Item | Files |
| --- | --- |
| Main simulation Tables 2 and 3; Supplementary S1 and S2 | Final table fragments in `sim/*_table.tex`; numeric results in `results/revision_report/main_summary.csv` |
| Size/share grid, randomized shift and convergence | `results/revision_report/`, including Tables S6-S12, complete-case and failure-aware summaries |
| Small-arm solver check (S13) | `results/stabilized_validation_20261123/` |
| All final simulation estimates, including unsuccessful fits | The two `raw_checked.csv` files under `results/stabilized_all_20261123/`; `integrity.csv` identifies datasets and cache reuse |
| ACTG175 (Table 4 and log-CD4 sensitivity) | `results/revision_applications_final/ACTG175*_estimates.csv` |
| Birthweight (Table 5) | `results/revision_birthweight_20261121/estimates.csv` |
| Application tables, diagnostics and figures | `results/*.tex`, `results/*.pdf` and the CD4 histogram PNG |

The three historical simulation CSVs in `sim/` are **inputs** for reconstructing legacy comparators. They are not the final structured estimates. Figure/table files are supplied for inspection without running long jobs. The package contains no participant-level empirical records, fitted patient-level objects, peer-review correspondence or manuscript drafts.

## Software and data

See `environment/package_versions.csv` for versions recorded in the analysis. The quick verification does not need these packages. Refitting requires R with a working C++ toolchain, Rcpp, rootSolve, digest and method-specific packages. For the empirical examples also install haven and the comparator dependencies. The Athey et al. randomized-shift comparator uses the researchers' [parTreat](https://github.com/michaelpollmann/parTreat) package; it is not the implementation of the proposed estimator. The model-averaged DR comparator uses [madr](https://cran.r-universe.dev/madr).

Run `Rscript prepare_data.R both` to obtain the two public inputs and check their file hashes. ACTG175 uses the [analysis-format input from the original repository](https://github.com/mijeong-kim/structured-ate-unknown-errors/blob/main/data/ACTG175.txt). The birthweight data are [Stata Press cattaneo2](https://www.stata-press.com/data/r13/cattaneo2.dta). For offline use, place the byte-identical inputs at `data/ACTG175.txt` and `data/example_screen_20261121/cattaneo2.dta` and run the same command. The prepared RDS contains only the birthweight candidate used here. Keep downloaded data, generated participant-level files and caches local.

## Refit the applications

Run these from a fresh unpacked copy if you want to preserve the archived results. The calls include the enlarged budgets for the ACTG175 external benchmarks. The first and third ACTG175 calls are both intentional: the first creates the fits, and the third exports the refined caches.

```sh
Rscript prepare_data.R both
Rscript code/run_revision_applications_final.R 10
Rscript code/refine_revision_application_benchmarks.R
Rscript code/run_revision_applications_final.R 10
Rscript code/report_revision_applications.R
Rscript code/report_revision_residuals.R
Rscript code/screen_causal_examples.R Cattaneo 10
Rscript code/check_cattaneo_candidate.R
Rscript code/run_revision_birthweight.R
Rscript code/report_revision_birthweight.R
```

The last report combines both applications for the joint figures and audit table. The supplement's CD4 raw/log histogram is also supplied as an archived image. Local refitting can create individual predictions or residuals: do not upload the resulting working directory as a new release.

## Refit the simulations (optional, computationally intensive)

Run `sh run_all_simulations.sh` on Unix/macOS **only in a disposable working copy**. Unlike the quick check and single-case replay, this rebuilds intermediate fits and per-fold diagnostics, writes large checkpoints and replaces derived result files. The 7 original design cells reuse the supplied historical comparator inputs; MA-DR, BART and forest benchmarks are recomputed with enlarged budgets. The 21 expanded cells include 18 size/share/error combinations and three randomized-shift cells. The five structured estimators are evaluated with the final solver. The full run is not required to verify the archived numerical summaries. The main code is in `code/revision_estimators.R`, `code/revision_stabilized_solver.R`, `code/stabilized_pair_engine.R` and `code/revision_kde.cpp`.
