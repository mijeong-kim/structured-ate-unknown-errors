args <- commandArgs(trailingOnly = TRUE)
label <- if (length(args)) args[1] else "NHEFS"
repeats <- if (length(args) > 1L) as.integer(args[2]) else 1L
stopifnot(label %in% c("NHEFS", "Cattaneo", "Lindner"), repeats >= 1L)
.libPaths(c(normalizePath("lib"), .libPaths()))
source("code/revision_estimators.R")
output <- file.path("results/example_screen_20261121",
                    paste0(label, "_r", repeats))
dir.create(output, recursive = TRUE, showWarnings = FALSE)
raw <- readRDS("data/example_screen_20261121/candidates.rds")[[label]]
units <- switch(label, NHEFS = "kg weight change", Cattaneo = "grams birth weight",
                Lindner = "1998 dollars cardiac costs")
if (label == "NHEFS") {
  raw$A <- raw$qsmk; raw$Y <- raw$wt82_71
  continuous <- c("age", "wt71", "smokeintensity", "smokeyrs")
  categorical <- c("sex", "race", "education", "exercise", "active")
  interaction <- "z_smokeintensity"
} else if (label == "Cattaneo") {
  raw$A <- as.numeric(raw$mbsmoke); raw$Y <- as.numeric(raw$bweight)
  unknown <- as.numeric(raw$fage) <= 0 | is.na(raw$fage)
  raw$father_unknown <- as.integer(unknown)
  raw$fage <- as.numeric(raw$fage); raw$fedu <- as.numeric(raw$fedu)
  raw$fage[unknown] <- median(raw$fage[!unknown], na.rm = TRUE)
  raw$fedu[unknown] <- median(raw$fedu[!unknown], na.rm = TRUE)
  continuous <- c("mage", "medu", "fage", "fedu")
  categorical <- c("mrace", "mmarried", "fbaby", "father_unknown")
  interaction <- "z_mage"
} else {
  raw$A <- raw$abcix; raw$Y <- raw$cardbill
  continuous <- c("height", "ejecfrac", "ves1proc")
  categorical <- c("female", "diabetic", "acutemi")
  interaction <- "z_ejecfrac"
}
used <- c("A", "Y", continuous, categorical)
dat <- raw[complete.cases(raw[, used]), used]
stopifnot(all(dat$A %in% 0:1), all(is.finite(dat$Y)),
          min(table(dat$A)) >= 200L)
for (v in continuous) {
  dat[[v]] <- as.numeric(dat[[v]])
  dat[[paste0("z_", v)]] <- as.numeric(scale(dat[[v]]))
}
for (v in categorical) dat[[v]] <- factor(as.numeric(dat[[v]]))
linear <- paste0("z_", continuous)
quadratic <- if (label == "NHEFS") paste0("I(", linear, "^2)") else if (
  label == "Cattaneo") "I(z_mage^2)" else character()
basis <- c(linear, quadratic, categorical)
formula <- reformulate(c("A", basis, paste0("A:", interaction)), response = "Y")
baseline <- reformulate(basis, response = "Y")
propensity_formula <- reformulate(basis, response = "A")
gam_terms <- c(paste0("s(", linear, ",bs='cr',k=4)"), categorical)
gam_outcome <- reformulate(gam_terms, response = "Y")
gam_propensity <- reformulate(gam_terms, response = "A")
configuration <- list(candidate = label, units = units, source_rows = nrow(raw),
  analysis_rows = nrow(dat), exclusions_missing = nrow(raw) - nrow(dat),
  arm_counts = table(dat$A), formula = formula, baseline = baseline,
  propensity_formula = propensity_formula, gam_outcome = gam_outcome,
  gam_propensity = gam_propensity, controls = revision_controls(), repeats = repeats,
  seed = 20261121L, data_hash = tools::md5sum(
    "data/example_screen_20261121/candidates.rds"),
  estimator_hash = tools::md5sum(c("code/revision_estimators.R", "code/revision_kde.cpp")),
  script_hash = tools::md5sum("code/screen_causal_examples.R"))
configuration$controls$tol <- 1e-10
saveRDS(configuration, file.path(output, "configuration.rds"))
capture.output(str(configuration), file = file.path(output, "configuration.txt"))
cat(label, "n", nrow(dat), "arms", table(dat$A), "repeats", repeats, "\n")
flush.console()

fit_linear <- function(formula, train) {
  rhs <- delete.response(terms(formula))
  x <- model.matrix(rhs, train)
  decomposition <- qr(x)
  columns <- colnames(x)[decomposition$pivot[seq_len(decomposition$rank)]]
  beta <- as.numeric(lm.fit(x[, columns, drop = FALSE], train$Y)$coefficients)
  list(rhs = rhs, columns = columns, beta = beta)
}
predict_linear <- function(fit, dat) as.numeric(
  model.matrix(fit$rhs, dat)[, fit$columns, drop = FALSE] %*% fit$beta)
to_arm <- function(dat, arm) { dat$A <- arm; dat }
summarize_if <- function(name, delta, contribution, split) {
  estimate <- mean(delta)
  influence <- delta - estimate + contribution
  data.frame(estimator = name, split = split, estimate = estimate,
             variance = mean((influence - mean(influence))^2) / nrow(dat))
}
ols_objects <- make_contrast_objects(formula, dat)
ols_fit <- fit_linear(formula, dat)
x <- model.matrix(ols_fit$rhs, dat)[, ols_fit$columns, drop = FALSE]
contrast <- (ols_objects$x1 - ols_objects$x0)[, ols_fit$columns, drop = FALSE]
delta <- as.numeric(contrast %*% ols_fit$beta)
inverse_gram <- solve(crossprod(x) / nrow(x))
leverage <- rowSums((x %*% solve(crossprod(x))) * x)
ols_influence <- delta - mean(delta) + as.numeric(x %*% inverse_gram %*% colMeans(contrast)) *
  (dat$Y - as.numeric(x %*% ols_fit$beta)) / (1 - leverage)
ols_se <- sqrt(mean((ols_influence - mean(ols_influence))^2) / nrow(dat))
ols_result <- data.frame(estimator = "OLS-HC3", estimate = mean(delta), se = ols_se,
  ci_lower = mean(delta) - 1.96 * ols_se, ci_upper = mean(delta) + 1.96 * ols_se,
  split_sd = NA_real_)
write.csv(ols_result, file.path(output, "ols.csv"), row.names = FALSE)

methods <- c("Arm plug-in", "Arm targeted-score", "Arm one-step",
             "Matched-basis AIPW", "Separate-arm AIPW", "GAM-AIPW")
predictions <- setNames(lapply(methods, function(x) matrix(NA_real_, nrow(dat), repeats)), methods)
diagnostics <- list(); ps_records <- list(); estimates <- list(); failures <- list()
coefficients <- setNames(lapply(methods[1:3], function(x) vector("list", repeats * 5L)),
                         methods[1:3])
set.seed(configuration$seed)
partitions <- vector("list", repeats)
for (b in seq_len(repeats)) {
  id <- integer(nrow(dat))
  for (a in 0:1) {
    ix <- which(dat$A == a)
    id[ix] <- sample(rep(1:5, length.out = length(ix)))
  }
  partitions[[b]] <- id
}
for (b in seq_len(repeats)) {
  id <- partitions[[b]]
  deltas <- contributions <- setNames(lapply(methods, function(x)
    rep(NA_real_, nrow(dat))), methods)
  for (k in 1:5) {
    test <- which(id == k); train <- dat[-test, ]; holdout <- dat[test, ]
    for (j in 1:3) {
      method <- c("plugin", "targeted", "one_step")[j]
      started <- proc.time()[3]
      fit <- tryCatch(revision_fit(train, formula, method, FALSE,
                                   configuration$controls), error = identity)
      if (inherits(fit, "error")) {
        failures[[length(failures) + 1L]] <- data.frame(split = b, fold = k,
          estimator = methods[j], message = conditionMessage(fit))
        next
      }
      value <- revision_evaluate(fit, holdout, formula, FALSE, configuration$controls)
      coefficients[[j]][[(b - 1L) * 5L + k]] <- list(beta = fit$beta,
        columns = fit$columns, rhs = fit$rhs)
      deltas[[j]][test] <- value$delta
      contributions[[j]][test] <- value$regression_if
      design <- model.matrix(fit$rhs, holdout)[, fit$columns, drop = FALSE]
      predictions[[j]][test, b] <- as.numeric(design %*% fit$beta)
      diagnostics[[length(diagnostics) + 1L]] <- cbind(split = b, fold = k,
        estimator = methods[j], elapsed = proc.time()[3] - started, fit$diagnostics)
      cat(label, "split", b, "fold", k, methods[j],
          "conv", fit$diagnostics$converged, "residual",
          format(fit$diagnostics$score_residual, digits = 3), "\n")
      flush.console()
    }
    propensity <- glm(propensity_formula, train, family = binomial())
    raw_p <- as.numeric(predict(propensity, holdout, type = "response"))
    probability <- pmin(pmax(raw_p, .02), .98)
    ps_records[[length(ps_records) + 1L]] <- data.frame(
      row = test, split = b, fold = k, A = holdout$A, raw_p = raw_p,
      p = probability, glm_converged = propensity$converged)
    shared <- fit_linear(formula, train)
    separate0 <- fit_linear(baseline, train[train$A == 0, ])
    separate1 <- fit_linear(baseline, train[train$A == 1, ])
    for (j in 4:5) {
      mu0 <- if (j == 4) predict_linear(shared, to_arm(holdout, 0)) else
        predict_linear(separate0, holdout)
      mu1 <- if (j == 4) predict_linear(shared, to_arm(holdout, 1)) else
        predict_linear(separate1, holdout)
      deltas[[j]][test] <- mu1 - mu0
      contributions[[j]][test] <- holdout$A * (holdout$Y - mu1) / probability -
        (1 - holdout$A) * (holdout$Y - mu0) / (1 - probability)
      predictions[[j]][test, b] <- ifelse(holdout$A == 1, mu1, mu0)
    }
    gam_result <- tryCatch({
      g <- mgcv::gam(gam_propensity, data = train, family = binomial(), method = "REML")
      q0 <- mgcv::gam(gam_outcome, data = train[train$A == 0, ], method = "REML")
      q1 <- mgcv::gam(gam_outcome, data = train[train$A == 1, ], method = "REML")
      p <- pmin(pmax(predict(g, holdout, type = "response"), .02), .98)
      mu0 <- as.numeric(predict(q0, holdout))
      mu1 <- as.numeric(predict(q1, holdout))
      list(delta = mu1 - mu0, contribution =
        holdout$A * (holdout$Y - mu1) / p - (1 - holdout$A) * (holdout$Y - mu0) / (1 - p),
        fitted = ifelse(holdout$A == 1, mu1, mu0))
    }, error = identity)
    if (inherits(gam_result, "error")) {
      failures[[length(failures) + 1L]] <- data.frame(split = b, fold = k,
        estimator = "GAM-AIPW", message = conditionMessage(gam_result))
    } else {
      deltas[[6]][test] <- gam_result$delta
      contributions[[6]][test] <- gam_result$contribution
      predictions[[6]][test, b] <- gam_result$fitted
    }
  }
  for (j in seq_along(methods)) {
    estimates[[length(estimates) + 1L]] <- summarize_if(methods[j], deltas[[j]],
                                                       contributions[[j]], b)
  }
  saveRDS(list(estimates = estimates, predictions = predictions,
               diagnostics = diagnostics, ps_records = ps_records,
               failures = failures, partitions = partitions, data = dat,
               coefficients = coefficients,
               configuration = configuration), file.path(output, "checkpoint.rds"))
}
splits <- do.call(rbind, estimates)
result <- do.call(rbind, lapply(split(splits, splits$estimator), function(z) {
  estimate <- mean(z$estimate)
  between <- if (nrow(z) > 1L) var(z$estimate) else 0
  se <- sqrt(mean(z$variance) + between)
  data.frame(estimator = z$estimator[1], estimate = estimate, se = se,
    ci_lower = estimate - 1.96 * se, ci_upper = estimate + 1.96 * se, split_sd = sqrt(between))
}))
result <- rbind(result, ols_result)
result$width <- result$ci_upper - result$ci_lower
result$width_ratio_to_ols <- result$width / result$width[result$estimator == "OLS-HC3"]
result$width_ratio_to_matched_aipw <- result$width /
  result$width[result$estimator == "Matched-basis AIPW"]
write.csv(result, file.path(output, "estimates.csv"), row.names = FALSE)
write.csv(splits, file.path(output, "split_estimates.csv"), row.names = FALSE)
diagnostics <- do.call(rbind, diagnostics)
ps_records <- do.call(rbind, ps_records)
write.csv(diagnostics, file.path(output, "solver_diagnostics.csv"), row.names = FALSE)
write.csv(ps_records, file.path(output, "propensity_predictions.csv"), row.names = FALSE)
if (length(failures)) write.csv(do.call(rbind, failures), file.path(output, "failures.csv"),
                               row.names = FALSE)
mean_predictions <- lapply(predictions, rowMeans)
screening <- list(); bins <- list()
for (method in c("Arm plug-in", "Matched-basis AIPW")) {
  fitted <- mean_predictions[[method]]
  residual <- dat$Y - fitted
  for (a in 0:1) {
    ix <- which(dat$A == a)
    ordering <- order(fitted[ix], seq_along(ix))
    bin <- integer(length(ix)); bin[ordering] <- ceiling(seq_along(ix) * 5 / length(ix))
    z <- do.call(rbind, lapply(1:5, function(b) {
      selected <- ix[bin == b]
      data.frame(estimator = method, A = a, quintile = b, n = length(selected),
        fitted_mean = mean(fitted[selected]), residual_mean = mean(residual[selected]),
        residual_sd = sd(residual[selected]), residual_mad = mad(residual[selected]),
        residual_iqr = IQR(residual[selected]))
    }))
    bins[[length(bins) + 1L]] <- z
    centered <- residual[ix] - mean(residual[ix])
    screening[[length(screening) + 1L]] <- data.frame(estimator = method, A = a,
      n = length(ix), residual_mean = mean(residual[ix]),
      residual_sd = sd(residual[ix]),
      residual_skewness = mean(centered^3) / mean(centered^2)^1.5,
      rho_abs_resid_fitted = cor(abs(residual[ix]), fitted[ix], method = "spearman"),
      high_low_sd = z$residual_sd[5] / z$residual_sd[1],
      high_low_mad = z$residual_mad[5] / z$residual_mad[1],
      high_low_iqr = z$residual_iqr[5] / z$residual_iqr[1],
      min_bin_mean_over_sd = min(z$residual_mean) / sd(residual[ix]),
      max_bin_mean_over_sd = max(z$residual_mean) / sd(residual[ix]))
  }
}
screening <- do.call(rbind, screening)
bins <- do.call(rbind, bins)
write.csv(screening, file.path(output, "residual_screening.csv"), row.names = FALSE)
write.csv(bins, file.path(output, "residual_bins.csv"), row.names = FALSE)
centered <- dat$Y - mean(dat$Y)
descriptive <- data.frame(candidate = label, source_n = nrow(raw), n = nrow(dat),
  control = sum(dat$A == 0), treated = sum(dat$A == 1), units = units,
  zeros = sum(dat$Y == 0), zero_fraction = mean(dat$Y == 0),
  largest_atom_fraction = max(table(dat$Y)) / nrow(dat),
  skewness = mean(centered^3) / mean(centered^2)^1.5,
  excess_kurtosis = mean(centered^4) / mean(centered^2)^2 - 3,
  ps_q01 = unname(quantile(ps_records$raw_p, .01)),
  ps_q99 = unname(quantile(ps_records$raw_p, .99)),
  ps_clipped_fraction = mean(ps_records$raw_p < .02 | ps_records$raw_p > .98))
write.csv(descriptive, file.path(output, "descriptive.csv"), row.names = FALSE)
saveRDS(list(results = result, splits = splits, predictions = predictions,
             diagnostics = diagnostics, propensity = ps_records, screening = screening,
             bins = bins, data = dat, configuration = configuration, failures = failures,
             coefficients = coefficients, partitions = partitions),
        file.path(output, "analysis.rds"))
cat("\nCOMPLETED", label, "with", repeats, "five-fold partition(s)\n")
print(result, row.names = FALSE); print(descriptive, row.names = FALSE)
print(screening, row.names = FALSE)

