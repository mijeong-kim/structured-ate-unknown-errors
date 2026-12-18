# Apply verified final-stage results to the frozen continuation data in memory.
# A missing or duplicated dataset/fold, or a different baseline, must stop reporting.
final_arm_results <- function(raw, diagnostics, family, root = "results/final_arm") {
  signatures <- readRDS(file.path(root,"signature.rds"))
  stopifnot(identical(signatures, tools::md5sum(names(signatures))))
  read_study <- function(name) {
    x <- as.data.frame(data.table::fread(file.path(root, paste0("study_",name,".csv"))))
    x[x$family == family, ]
  }
  est <- read_study("estimates")
  folds <- read_study("folds")
  keys <- c(if (family == "expanded") c("n","share","design") else "scenario","replication")
  align <- function(target, source, by) {
    k <- function(d) do.call(paste, d[by])
    i <- match(k(target),k(source))
    stopifnot(nrow(target) == nrow(source), !anyNA(i), !anyDuplicated(i))
    source[i, ,drop=FALSE]
  }
  ix <- which(raw$estimator == "Arm plug-in" & !raw$converged)
  old <- align(raw[ix,], subset(est, version == "frozen"), keys)
  new <- align(raw[ix,], subset(est, version == "retry"), keys)
  cols <- c("estimate","se","ci_lower","ci_upper","split_sd")
  stopifnot(all(!old$converged), all(new$converged), all(old$job == new$job),
            max(abs(raw[ix,cols] - old[cols])) < 1e-8,
            all(is.finite(as.matrix(new[cols]))), all(new$se > 0))
  raw[ix,c(cols,"converged")] <- new[c(cols,"converged")]
  j <- which(diagnostics$estimator == "Arm plug-in" & !diagnostics$converged)
  d <- align(diagnostics[j,], subset(folds,method != "unchanged"),
             c(keys,"source_index","split","fold"))
  stopifnot(setequal(d$job,new$job), all(d$old > 1e-6), all(d$new <= 1e-6),
            all(d$distance <= 2), all(diagnostics$stabilized_attempted[j]),
            max(abs(diagnostics$score_residual[j] - d$old)) < 1e-8)
  diagnostics$restart_iterations <- 0L
  dc <- c("information_condition","bandwidth_control","bandwidth_treated","restart_iterations")
  diagnostics[j,dc] <- d[dc]
  diagnostics$score_residual[j] <- d$new
  diagnostics$converged[j] <- TRUE
  diagnostics$status[j] <- "score_tolerance"
  stopifnot(all(diagnostics$converged[diagnostics$estimator == "Arm plug-in"]),
            all(raw$converged[raw$estimator == "Arm plug-in"]))
  message(family, ": ",length(j)," restarted folds, ",length(ix)," recomputed datasets.")
  list(raw=raw, diagnostics=diagnostics)
}
