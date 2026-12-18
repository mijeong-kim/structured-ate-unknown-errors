#!/bin/sh
# Run in a new workspace so no local empirical records or caches enter the release.
set -eu
dest=$(mktemp -d "$PWD/refit-applications.XXXXXX")
echo "New application workspace: $dest"
cp -R code "$dest/"
cp prepare_data.R supplement_tables.txt "$dest/"
export R_LIBS="$PWD/lib${R_LIBS:+:$R_LIBS}"
if test -d data; then cp -R data "$dest/"; fi
cd "$dest"
mkdir -p review/numerical_20261120 results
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
python3 code/format_supplement_tables.py
echo "Completed in $dest. Do not publish this directory."
