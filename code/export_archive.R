# Run from the project root. Export only synthetic replications and fit-level diagnostics.
library(data.table)
setDTthreads(3L)
source("code/final_arm_results.R")
root <- "results/stabilized_all_20261123"
args <- commandArgs(TRUE)
out <- if (length(args)) args[[1]] else "results/replications"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
stopifnot(file.copy(file.path(root,"integrity.csv"),out,overwrite=TRUE))
for (family in c("historical","expanded")) {
  folder <- if (family=="historical") "revision_refresh" else "revision_production"
  read_data <- function(f) as.data.frame(fread(file.path(root, folder, f)))
  z <- final_arm_results(read_data("raw_checked.csv"),read_data("solver_diagnostics.csv"),family)
  d <- z$diagnostics
  stopifnot(nrow(d) == if (family=="historical") 875000 else 2625000,
            all(table(d$source_index)==125), all(z$raw$converged[z$raw$estimator=="Arm plug-in"]))
  fwrite(z$raw, file.path(out,paste0(family,".csv")))
  # Keep the columns used to check solver summaries, not redundant internal state.
  cols <- c("source_index","scenario","n","share","design","replication","estimator",
            "split","fold","method","iterations","fallback","fallback_iterations",
            "stabilized_attempted","stabilized_iterations","restart_iterations",
            "clipped_steps","converged","information_condition","score_residual",
            "epsilon","training_target_firststep_gap")
  saveRDS(d[cols],file.path(out,paste0(family,"_folds.rds")),compress="gzip")
  rm(d,z)
  gc()
}
