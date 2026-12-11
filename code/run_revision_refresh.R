args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args)) as.integer(args[1]) else 4L
source("code/revision_estimators.R")
source("code/revision_historical_design.R")
output <- "results/revision_refresh"
dir.create(file.path(output, "checkpoints"), recursive = TRUE, showWarnings = FALSE)
cache <- historical_cache()
verification <- verify_historical_cache(cache)
write.csv(verification, file.path(output, "historical_OLS_verification.csv"), row.names = FALSE)
cat("Verified all", verification$rows_checked, "historical datasets; maximum OLS difference",
    verification$maximum_OLS_estimate_SE_difference, "\n")
grid <- expand.grid(scenario = historical_scenarios, replication = seq_len(1000),
                    stringsAsFactors = FALSE)
controls <- revision_controls()
sources <- c("code/revision_estimators.R", "code/revision_kde.cpp",
             "code/revision_historical_design.R", "code/run_revision_refresh.R")
configuration <- list(controls = controls, repeats = 5L, folds = 5L,
                      signature = tools::md5sum(sources), session = sessionInfo())
config_path <- file.path(output, "configuration.rds")
if (file.exists(config_path)) {
  previous <- readRDS(config_path)
  stopifnot(identical(previous$signature, configuration$signature))
} else saveRDS(configuration, config_path)
evaluate <- function(i) {
  z <- grid[i, ]
  dat <- historical_data(z$replication, z$scenario)
  value <- tryCatch({
    paired <- revision_paired(dat, Y ~ A + W1 + W2 + W3 + W4 + A:W1 + A:W3,
                              repeats = 5L, seed = 20261120L + i, controls = controls)
    reused <- subset(cache, scenario == z$scenario & rep == z$replication &
                       !grepl("Arm-specific|Pooled", estimator))
    reused <- reused[c("estimator", "estimate", "se", "ci_lower", "ci_upper", "split_sd")]
    result <- rbind(paired$results, reused)
    valid <- vapply(result$estimator, function(estimator) {
      dd <- paired$diagnostics[paired$diagnostics$estimator == estimator, ]
      !nrow(dd) || all(dd$method == "one_step") || all(dd$converged)
    }, logical(1))
    list(raw = cbind(z, true_ate = 0.75, converged = valid, result),
         diagnostics = cbind(z, paired$diagnostics), error = NULL)
  }, error = function(e) list(raw = NULL, diagnostics = NULL,
                             error = cbind(z, message = conditionMessage(e))))
  value
}
chunks <- split(seq_len(nrow(grid)), ceiling(seq_len(nrow(grid))/40))
for (j in seq_along(chunks)) {
  path <- file.path(output, "checkpoints", sprintf("chunk_%04d.rds", j))
  if (file.exists(path)) next
  value <- parallel::mclapply(chunks[[j]], evaluate, mc.cores = cores, mc.set.seed = FALSE)
  saveRDS(value, path)
  cat(format(Sys.time()), "refreshed", max(chunks[[j]]), "of", nrow(grid), "datasets\n")
  flush.console()
}
values <- unlist(lapply(seq_along(chunks), function(j) {
  readRDS(file.path(output, "checkpoints", sprintf("chunk_%04d.rds", j)))
}), recursive = FALSE)
raw <- do.call(rbind, lapply(values, `[[`, "raw"))
diagnostics <- do.call(rbind, lapply(values, `[[`, "diagnostics"))
errors <- do.call(rbind, lapply(values, `[[`, "error"))
write.csv(raw, file.path(output, "raw.csv"), row.names = FALSE)
write.csv(diagnostics, file.path(output, "solver_diagnostics.csv"), row.names = FALSE)
if (!is.null(errors)) write.csv(errors, file.path(output, "errors.csv"), row.names = FALSE)
cat("Refresh complete:", nrow(raw), "estimates.\n")
