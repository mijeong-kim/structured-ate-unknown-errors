#!/bin/sh
set -eu
cores=${CORES:-4}
mkdir -p lib tmp/rcpp review/numerical_20261120 review/stabilized_all_20261123
Rscript code/run_revision_refresh.R "$cores"
Rscript code/refine_revision_benchmarks.R 1000 "$cores"
Rscript code/correct_revision_ols.R refresh
Rscript code/finalize_revision_records.R
Rscript code/run_revision_study.R mode=production reps=1000 repeats=5 cores="$cores" maxit=12
Rscript code/correct_revision_ols.R production
Rscript code/run_stabilized_validation.R cores="$cores" limit=1000
Rscript code/report_stabilized_validation.R
Rscript code/run_stabilized_all.R cores="$cores" limit=28000
Rscript code/collect_stabilized_all.R
Rscript code/summarize_stabilized_all.R
REVISION_INPUT_ROOT=results/stabilized_all_20261123 \
REVISION_AUDIT_FILE=review/stabilized_all_20261123/monte_carlo_audit.txt \
Rscript code/report_revision_simulations.R
Rscript verify_results.R
