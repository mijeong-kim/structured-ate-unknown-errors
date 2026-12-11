# Exact shortcut only when the new plug-in rescue is provably a no-op.
verified_complete_job <- function(index) {
  z <- grid[index, ]
  rownames(z) <- NULL
  base <- if (z$family == "historical") baseline_h else baseline_g
  expected <- if (z$family == "historical") {
    subset(base, scenario == z$scenario & replication == z$replication)
  } else {
    subset(base, n == z$n & share == z$share & design == z$design &
             replication == z$replication)
  }
  full <- subset(expected, estimator %in% c("Arm plug-in", "Pooled plug-in"))
  if (nrow(full) != 2L || !all(full$converged)) return(NULL)
  started <- proc.time()[[3]]
  folder <- if (z$family == "historical") "revision_refresh" else "revision_production"
  chunk <- (z$source_index - 1L) %/% 40L + 1L
  within <- (z$source_index - 1L) %% 40L + 1L
  checkpoint <- readRDS(file.path("results", folder, "checkpoints",
                                 sprintf("chunk_%04d.rds", chunk)))[[within]]
  d <- checkpoint$diagnostics
  metadata <- c("family", "source_index", "scenario", "n", "share", "design", "replication")
  d <- d[setdiff(names(d), metadata)]
  stopifnot(nrow(d) == 125L, all(d$converged[d$method == "plugin"]),
            all(d$score_residual[d$method == "plugin"] <= configuration$controls$tol))
  d$stabilized_attempted <- d$stabilized_accepted <- d$stabilized_retry <- FALSE
  d$stabilized_evaluations <- d$stabilized_iterations <- 0L
  d$original_score_residual <- d$score_residual
  d$original_converged <- d$converged
  original_raw <- if (z$family == "historical") checkpoint$raw else checkpoint$estimates
  selected <- original_raw[original_raw$estimator %in% c("Arm plug-in", "Arm targeted-score",
    "Arm one-step", "Pooled plug-in", "Pooled targeted-score"), ]
  keep <- c("estimator", "estimate", "se", "ci_lower", "ci_upper", "split_sd", "converged")
  selected <- selected[keep]
  rownames(selected) <- NULL
  raw <- rbind(cbind(solver = "Original", selected), cbind(solver = "Stabilized", selected))
  if (z$family == "historical") {
    dat <- historical_data(z$replication, z$scenario)
  } else {
    set.seed(frozen$config$seed + z$source_index * 101L)
    dat <- generate(z$n, z$share, z$design,
                     frozen$intercepts[match(z$share, frozen$config$share)])
  }
  raw$n_control <- sum(dat$A == 0)
  raw$n_treated <- sum(dat$A == 1)
  list(raw = cbind(z, raw), diagnostics = cbind(z, d), splits = NULL,
       data_hash = digest::digest(dat, algo = "sha256"), baseline_discrepancy = 0,
       elapsed = proc.time()[[3]] - started, reused_completed_cell = FALSE,
       reused_verified_complete = TRUE)
}
