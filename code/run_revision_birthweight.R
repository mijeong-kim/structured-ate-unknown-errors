# Extend the frozen exploratory cohort to the complete manuscript comparator set.
.libPaths(c(normalizePath("lib"), .libPaths()))
source("code/revision_estimators.R")
screen <- readRDS("results/example_screen_20261121/Cattaneo_r10/analysis.rds")
extra <- read.csv("results/example_screen_20261121/Cattaneo_diagnostics/additional_estimates.csv")
dat <- screen$data
formula <- screen$configuration$formula
controls <- screen$configuration$controls
output <- "results/revision_birthweight_20261121"
dir.create(output, recursive = TRUE, showWarnings = FALSE)
covariates <- c("z_mage", "z_medu", "z_fage", "z_fedu", "mrace", "mmarried",
                "fbaby", "father_unknown")
configuration <- list(source = screen$configuration, rows = nrow(dat),
  covariates = covariates, seed = 20261121L, repeats = 10L,
  MA_M = 200L, MA_bootstraps = 200L, NN_runs = 5L, NN_size = 4L, NN_maxit = 400L,
  HAL_knots = 10L, DML_repeats = 10L, BART_runs = 5L, BART_draws = 1000L,
  BART_burn = 500L, forest_runs = 5L, forest_trees = 2000L,
  source_hashes = tools::md5sum(c("code/run_revision_birthweight.R",
    "code/revision_estimators.R", "code/revision_kde.cpp",
    "results/example_screen_20261121/Cattaneo_r10/analysis.rds")))
saveRDS(configuration, file.path(output, "configuration.rds"))
capture.output(str(configuration), file = file.path(output, "configuration.txt"))
checkpoint <- file.path(output, "pooled.rds")
if (file.exists(checkpoint)) {
  pooled <- readRDS(checkpoint)
} else {
  diagnostics <- splits <- list()
  for (b in 1:10) for (method in c("plugin", "targeted")) {
    delta <- contribution <- numeric(nrow(dat))
    for (k in 1:5) {
      ix <- which(screen$partitions[[b]] == k)
      fit <- revision_fit(dat[-ix, ], formula, method, TRUE, controls)
      value <- revision_evaluate(fit, dat[ix, ], formula, TRUE, controls)
      delta[ix] <- value$delta
      contribution[ix] <- value$regression_if
      diagnostics[[length(diagnostics) + 1L]] <- cbind(
        estimator = if (method == "plugin") "Pooled plug-in" else "Pooled targeted-score",
        split = b, fold = k, fit$diagnostics)
      cat("Birthweight", b, k, method, fit$diagnostics$converged,
          fit$diagnostics$score_residual, "\n"); flush.console()
    }
    estimate <- mean(delta)
    influence <- delta - estimate + contribution
    splits[[length(splits) + 1L]] <- data.frame(
      estimator = if (method == "plugin") "Pooled plug-in" else "Pooled targeted-score",
      split = b, estimate = estimate,
      variance = mean((influence - mean(influence))^2) / nrow(dat))
  }
  splits <- do.call(rbind, splits)
  results <- do.call(rbind, lapply(split(splits, splits$estimator), function(s) {
    estimate <- mean(s$estimate)
    between <- var(s$estimate)
    se <- sqrt(mean(s$variance) + between)
    data.frame(estimator = s$estimator[1], estimate = estimate, se = se,
      ci_lower = estimate - 1.96 * se, ci_upper = estimate + 1.96 * se,
      split_sd = sqrt(between))
  }))
  pooled <- list(results = results, splits = splits,
                 diagnostics = do.call(rbind, diagnostics))
  saveRDS(pooled, checkpoint)
}
fields <- c("estimator", "estimate", "se", "ci_lower", "ci_upper", "split_sd")
results <- screen$results[, fields]
results$estimator[results$estimator == "Separate-arm AIPW"] <- "AIPW"
results <- rbind(results, pooled$results, extra[, fields])
errors <- warnings <- list()
run_external <- function(name, code) {
  cache <- file.path(output, paste0(gsub("[^A-Za-z0-9]", "_", name), ".rds"))
  if (file.exists(cache)) return(readRDS(cache))
  cat("START", name, "\n"); flush.console()
  set.seed(configuration$seed)
  warn <- character()
  value <- tryCatch(withCallingHandlers(code(), warning = function(w) {
    warn <<- c(warn, conditionMessage(w))
  }), error = identity)
  if (inherits(value, "error")) {
    errors[[name]] <<- conditionMessage(value)
    writeLines(conditionMessage(value), paste0(cache, "_error.txt"))
    stop(name, ": ", conditionMessage(value))
  }
  warnings[[name]] <<- warn
  stopifnot(all(is.finite(value)))
  row <- data.frame(estimator = name, t(value), row.names = NULL)
  saveRDS(row, cache)
  writeLines(warn, paste0(cache, "_warnings.txt"))
  print(row); flush.console()
  row
}
results <- rbind(results, run_external("Entropy balancing", function()
  fit_entropy_balance_fullsample(dat, screen$configuration$propensity_formula)))
results <- rbind(results, run_external("HAL-DR", function()
  fit_hal_dr_fullsample(dat, covariates, num_knots = 10L)))
U <- cbind(as.matrix(dat[c("z_mage", "z_medu", "z_fage", "z_fedu")]),
           maternal_age_squared = dat$z_mage^2)
W <- model.matrix(~ mrace + mmarried + fbaby + father_unknown - 1, dat)
results <- rbind(results, run_external("MA-DR", function()
  fit_madr_bootstrap(dat$Y, dat$A, U, W, M = 200L, B = 200L, seed = 20261121L)))
results <- rbind(results, run_external("NN-AIPW", function()
  fit_nnet_aipw_repeated(dat, covariates, runs = 5L, seed = 20261121L,
                        size = 4L, maxit = 400L)))
diagnostics <- rbind(screen$diagnostics[, setdiff(names(screen$diagnostics), "elapsed")],
                     pooled$diagnostics)
full_path <- file.path(output, "fullsample.rds")
if (file.exists(full_path)) {
  full <- readRDS(full_path)
} else {
  full <- do.call(rbind, lapply(c(FALSE, TRUE), function(pooled) {
    do.call(rbind, lapply(c("plugin", "targeted"), function(method) {
      fit <- revision_fit(dat, formula, method, pooled, controls)
      value <- revision_evaluate(fit, dat, formula, pooled, controls)
      estimate <- mean(value$delta)
      influence <- value$delta - estimate + value$regression_if
      data.frame(pooled = pooled, method = method, estimate = estimate,
        se = sqrt(mean((influence - mean(influence))^2) / nrow(dat)),
        converged = fit$diagnostics$converged,
        score_residual = fit$diagnostics$score_residual)
    }))
  }))
  saveRDS(full, full_path)
}
stopifnot(nrow(results) == 16L, !anyDuplicated(results$estimator))
result <- list(estimates = results, diagnostics = diagnostics, fullsample = full,
  splits = rbind(screen$splits[screen$splits$estimator %in%
    c("Arm plug-in", "Arm targeted-score", "Arm one-step"), ], pooled$splits),
  configuration = configuration, data = dat, predictions = screen$predictions,
  coefficients = screen$coefficients, partitions = screen$partitions,
  errors = errors, warnings = warnings)
saveRDS(result, file.path(output, "birthweight_analysis.rds"))
write.csv(results, file.path(output, "estimates.csv"), row.names = FALSE)
write.csv(diagnostics, file.path(output, "diagnostics.csv"), row.names = FALSE)
write.csv(full, file.path(output, "fullsample.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(output, "session_info.txt"))
cat("COMPLETED birthweight application\n"); print(results)
