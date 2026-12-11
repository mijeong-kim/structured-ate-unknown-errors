.libPaths(c(normalizePath("lib"), .libPaths()))
source("code/revision_estimators.R")
root <- "results/example_screen_20261121"
z <- readRDS(file.path(root, "Cattaneo_r10/analysis.rds"))
d <- z$data
out <- file.path(root, "Cattaneo_diagnostics")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
base_vars <- c("z_mage", "z_medu", "z_fage", "z_fedu", "mrace",
               "mmarried", "fbaby", "father_unknown")
residual <- d$Y - rowMeans(z$predictions[["Arm plug-in"]])
rows <- list()
for (a in 0:1) for (v in base_vars) {
  ix <- which(d$A == a)
  x <- d[[v]][ix]
  if (is.factor(x)) {
    group <- as.character(x)
  } else {
    # Keep identical covariate values in the same descriptive stratum.
    breaks <- unique(quantile(x, seq(0, 1, .2), names = FALSE))
    group <- as.character(cut(x, breaks, include.lowest = TRUE))
  }
  for (g in unique(group)) {
    selected <- ix[group == g]
    r <- residual[selected]
    rows[[length(rows) + 1L]] <- data.frame(A = a, covariate = v,
      stratum = g, n = length(selected), residual_mean = mean(r),
      residual_sd = sd(r), residual_mad = mad(r), residual_iqr = IQR(r))
  }
}
strata <- do.call(rbind, rows)
write.csv(strata, file.path(out, "all_covariate_strata.csv"), row.names = FALSE)
scale_ranges <- do.call(rbind, lapply(split(strata, interaction(strata$A,
  strata$covariate)), function(g) {
    eligible <- g[g$n >= 50L, ]
    data.frame(A = g$A[1], covariate = g$covariate[1],
      min_n = min(g$n), eligible_strata = nrow(eligible),
      max_sd_over_min = if (nrow(eligible) > 1L)
        max(eligible$residual_sd) / min(eligible$residual_sd) else NA_real_,
      max_mad_over_min = if (nrow(eligible) > 1L)
        max(eligible$residual_mad) / min(eligible$residual_mad) else NA_real_,
      max_abs_mean_over_arm_sd = max(abs(g$residual_mean)) / sd(residual[d$A == g$A[1]]))
  }))
write.csv(scale_ranges, file.path(out, "scale_ranges.csv"), row.names = FALSE)

# Each scale predictor uses only the outer training fold, including its beta.
# This is predictive screening, not a calibrated independence test.
scale_formula <- reformulate(c("s(z_mage,bs='cr',k=4)",
  "s(z_medu,bs='cr',k=4)", "s(z_fage,bs='cr',k=4)",
  "s(z_fedu,bs='cr',k=4)", "mrace", "mmarried", "fbaby", "father_unknown"),
  response = "abs_residual")
diagnostic_predictions <- list()
for (b in seq_along(z$partitions)) for (k in 1:5) {
  test <- which(z$partitions[[b]] == k)
  train <- d[-test, ]; holdout <- d[test, ]
  fit <- z$coefficients[["Arm plug-in"]][[(b - 1L) * 5L + k]]
  predicted <- function(x) as.numeric(model.matrix(fit$rhs, x)[,
    fit$columns, drop = FALSE] %*% fit$beta)
  train$abs_residual <- abs(train$Y - predicted(train))
  holdout$abs_residual <- abs(holdout$Y - predicted(holdout))
  for (a in 0:1) {
    it <- which(holdout$A == a)
    s <- train[train$A == a, ]
    model <- mgcv::gam(scale_formula, data = s, method = "REML")
    diagnostic_predictions[[length(diagnostic_predictions) + 1L]] <- data.frame(
      row = test[it], split = b, fold = k, A = a,
      observed = holdout$abs_residual[it],
      predicted = pmax(as.numeric(predict(model, holdout[it, ])), 0),
      constant = mean(s$abs_residual))
  }
}
dp <- do.call(rbind, diagnostic_predictions)
write.csv(dp, file.path(out, "outer_fold_scale_predictions.csv"), row.names = FALSE)
predictive <- do.call(rbind, lapply(split(dp, dp$A), function(g) {
  mse0 <- mean((g$observed - g$constant)^2)
  mse1 <- mean((g$observed - g$predicted)^2)
  data.frame(A = g$A[1], n = length(unique(g$row)), partitions = length(unique(g$split)),
    constant_mse = mse0, covariate_mse = mse1,
    relative_mse_gain = 1 - mse1 / mse0)
}))
write.csv(predictive, file.path(out, "scale_prediction_summary.csv"), row.names = FALSE)
print(predictive); print(scale_ranges)

# Secondary estimators are run once per declared budget, without width-based tuning.
extra_configuration <- list(seed = 20261121L, confounders = base_vars,
  dml_runs = 10L, dml_folds = 5L, forest_runs = 5L, forest_trees = 2000L,
  bart_runs = 5L, bart_samples = 1000L, bart_burn = 500L,
  analysis_hash = tools::md5sum(file.path(root, "Cattaneo_r10/analysis.rds")),
  note = "Supplemental observational comparisons, not independent validation. BART intervals are posterior summaries; forest algorithm repetitions are not outer cross-fitting.")
saveRDS(extra_configuration, file.path(out, "extra_configuration.rds"))
extras <- list()
run_extra <- function(name, code) {
  cat("START", name, "\n"); flush.console()
  started <- proc.time()[3]
  set.seed(extra_configuration$seed)
  warning_text <- character()
  result <- tryCatch(withCallingHandlers(code(), warning = function(w) {
    warning_text <<- c(warning_text, conditionMessage(w))
  }), error = identity)
  writeLines(warning_text, file.path(out,
    paste0(gsub("[^a-zA-Z0-9]", "_", name), "_warnings.txt")))
  if (inherits(result, "error")) {
    writeLines(conditionMessage(result), file.path(out, paste0(gsub("[^a-zA-Z0-9]", "_", name), "_failure.txt")))
    return(NULL)
  }
  stopifnot(all(is.finite(result[c("estimate", "se", "ci_lower", "ci_upper")])) )
  value <- data.frame(estimator = name, estimate = unname(result["estimate"]),
    se = unname(result["se"]), ci_lower = unname(result["ci_lower"]),
    ci_upper = unname(result["ci_upper"]), split_sd = unname(result["split_sd"]),
    elapsed = unname(proc.time()[3] - started))
  value$width <- value$ci_upper - value$ci_lower
  print(value); flush.console()
  value
}
extras[[1]] <- run_extra("DoubleML-IRM", function()
  fit_dml_irm_repeated(d, base_vars, runs = 10L, n_folds = 5L))
write.csv(do.call(rbind, extras), file.path(out, "additional_estimates.csv"), row.names = FALSE)
extras[[2]] <- run_extra("Forest-based TMLE", function()
  fit_grf_repeated(d, base_vars, runs = 5L, seed = 20261121L, num.trees = 2000L))
write.csv(do.call(rbind, extras), file.path(out, "additional_estimates.csv"), row.names = FALSE)
extras[[3]] <- run_extra("BART", function()
  fit_bart_repeated(d, base_vars, runs = 5L, seed = 20261121L,
    n.samples = 1000L, n.burn = 500L))
write.csv(do.call(rbind, extras), file.path(out, "additional_estimates.csv"), row.names = FALSE)
cat("COMPLETED Cattaneo diagnostic and additional benchmark checks\n")
