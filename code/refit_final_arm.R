# Recompute every partition of every affected dataset from the frozen seeds.
# Never overwrite continuation checkpoints or mix the 500 validation runs into the study.
source("code/check_arm_restart_fresh.R")
dest <- "results/final_arm"
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
stopifnot(length(jobs) == 40L)
cols <- c("estimate", "se", "ci_lower", "ci_upper", "split_sd")
paired_run <- function(ids, fn, prefix) {
  ans <- run_checked(ids, fn)
  f <- do.call(rbind, lapply(ans, "[[", "fits"))
  r <- do.call(rbind, lapply(ans, "[[", "raw"))
  before <- subset(r, version == "frozen")
  after <- subset(r, version == "retry")
  stopifnot(all(before$job == ids), all(after$job == ids), all(after$converged),
            nrow(f) == 25L*length(ids), !anyDuplicated(f[c("job","split","fold")]),
            all(is.finite(f$new)), all(f$new <= config$controls$tol),
            all(f$old[f$method == "unchanged"] == f$new[f$method == "unchanged"]))
  if (prefix == "study") {
    stopifnot(max(abs(pl[ids, cols] - before[cols])) < 1e-8,
              sum(f$method != "unchanged") == 65L)
    tag <- function(d) cbind(d, config$grid[d$job, ])
  } else {
    tag <- function(d) cbind(d, design = designs[d$job])
  }
  print(table(f$method))
  print(table(r$version, r$converged))
  data.table::fwrite(tag(f), file.path(dest,paste0(prefix,"_folds.csv")))
  data.table::fwrite(tag(r), file.path(dest,paste0(prefix,"_estimates.csv")))
}
paired_run(jobs, function(i) evaluate_case(recover(i)), "study")
paired_run(1:500, fresh, "validation")
signatures <- tools::md5sum(c(names(config$signature), "code/arm_root_restart.R",
  "code/revision_final_solver.R", "code/validate_arm_restart.R", "code/refit_final_arm.R",
  "code/check_arm_restart_fresh.R", "code/audit_arm_roots.R",
  file.path(dest,c("study_folds.csv","study_estimates.csv","validation_folds.csv","validation_estimates.csv"))))
saveRDS(signatures,file.path(dest,"signature.rds"))
