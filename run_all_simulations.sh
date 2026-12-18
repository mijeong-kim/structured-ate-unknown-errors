#!/bin/sh
# Reconstruct production results in a new directory, preserving the supplied archive.
set -eu
cores=${CORES:-4}
export AUDIT_CORES="$cores"
test -f sim/within_arm_shape_violation_n500_mc1000_raw.csv || {
  echo "Run in the extracted release, not the summary-only tree." >&2; exit 1;
}
Rscript -e '.libPaths(c("lib",.libPaths())); p <- read.csv("environment/package_versions.csv")$package; m <- p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)]; if(length(m)) stop("Missing packages: ",paste(m,collapse=", "))'
dest=$(mktemp -d "$PWD/refit-simulations.XXXXXX")
echo "New simulation workspace: $dest"
cp -R code "$dest/"
cp supplement_tables.txt "$dest/"
mkdir "$dest/sim"
cp sim/*_raw.csv "$dest/sim/"
export R_LIBS="$PWD/lib${R_LIBS:+:$R_LIBS}"
cd "$dest"
mkdir -p lib tmp/rcpp review/numerical_20261120 review/stabilized_all_20261123
Rscript code/run_revision_refresh.R "$cores"
Rscript code/refine_revision_benchmarks.R 1000 "$cores"
Rscript code/correct_revision_ols.R refresh
Rscript code/finalize_revision_records.R
Rscript code/run_revision_study.R mode=production reps=1000 repeats=5 cores="$cores" maxit=12
Rscript code/correct_revision_ols.R production
Rscript code/run_stabilized_validation.R cores="$cores" limit=1000
Rscript code/run_stabilized_all.R cores="$cores" limit=28000
Rscript code/collect_stabilized_all.R
Rscript code/refit_final_arm.R
Rscript code/report_revision_simulations.R
Rscript code/check_final_arm.R
Rscript code/check_s2_endpoints.R
Rscript code/run_s2_gradient.R "$cores" 1000
Rscript code/collect_s2_gradient.R
Rscript -e 'source("code/render_s2_gradient.R"); render_s2()'
Rscript code/export_archive.R
python3 code/format_supplement_tables.py
echo "Completed in $dest"
