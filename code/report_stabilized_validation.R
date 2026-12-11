out <- "results/stabilized_validation_20261123"
raw <- read.csv(file.path(out, "raw.csv"))
diagnostics <- read.csv(file.path(out, "diagnostics.csv"))
integrity <- read.csv(file.path(out, "integrity.csv"))
stopifnot(nrow(raw) == 10000L, nrow(diagnostics) == 125000L,
          nrow(integrity) == 1000L, max(integrity$baseline_discrepancy) < 1e-9,
          all(diagnostics$score_residual <= diagnostics$original_score_residual + 1e-12))
summary <- do.call(rbind, lapply(split(raw, interaction(raw$estimator, raw$solver)), function(z) {
  stopifnot(nrow(z) == 1000L)
  d <- diagnostics[diagnostics$estimator == z$estimator[1], ]
  iterative <- !all(d$method == "one_step")
  fold <- if (iterative) {
    if (z$solver[1] == "Original") d$original_converged else d$converged
  } else rep(NA, nrow(d))
  finite <- is.finite(z$estimate) & is.finite(z$se) & z$se > 0
  cover <- finite & z$ci_lower <= .75 & z$ci_upper >= .75
  good <- finite & z$converged
  error <- z$estimate - .75
  data.frame(estimator = z$estimator[1], solver = z$solver[1], attempted = 1000L,
    finite = sum(finite), bias = mean(error), esd = sd(z$estimate),
    rmse = sqrt(mean(error^2)), mean_se = mean(z$se), coverage = mean(cover),
    width = mean(z$ci_upper - z$ci_lower), split_sd = mean(z$split_sd),
    fold_convergence = if (iterative) mean(fold) else NA_real_,
    dataset_convergence = if (iterative) mean(z$converged) else NA_real_,
    dataset_converged_count = if (iterative) sum(z$converged) else NA_integer_,
    joint_coverage_convergence = if (iterative) mean(good & cover) else NA_real_,
    conditional_rmse = if (any(good)) sqrt(mean(error[good]^2)) else NA_real_,
    conditional_coverage = if (any(good)) mean(cover[good]) else NA_real_,
    coverage_mcse = sqrt(mean(cover) * (1 - mean(cover)) / 1000),
    mean_se_esd = mean(z$se) / sd(z$estimate))
}))
write.csv(summary, file.path(out, "summary.csv"), row.names = FALSE)
stopifnot(all(diagnostics$converged[diagnostics$method == "plugin"] ==
                (diagnostics$score_residual[diagnostics$method == "plugin"] <= 1e-6)))
for (method in c("Arm targeted-score", "Pooled targeted-score", "Arm one-step")) {
  old <- subset(raw, estimator == method & solver == "Original")
  new <- subset(raw, estimator == method & solver == "Stabilized")
  stopifnot(identical(old$estimate, new$estimate), identical(old$se, new$se))
}
extra <- subset(diagnostics, stabilized_attempted)
audit <- do.call(rbind, lapply(split(extra, extra$estimator), function(d) {
  data.frame(estimator = d$estimator[1], attempted_rescues = nrow(d),
    accepted = sum(d$stabilized_accepted), rescued_to_tolerance = sum(d$converged),
    median_evaluations = median(d$stabilized_evaluations),
    p95_evaluations = unname(quantile(d$stabilized_evaluations, .95)),
    retry_count = sum(d$stabilized_retry), maximum_residual = max(d$score_residual))
}))
write.csv(audit, file.path(out, "rescue_audit.csv"), row.names = FALSE)
order <- c("Arm plug-in", "Pooled plug-in", "Arm targeted-score",
           "Pooled targeted-score", "Arm one-step")
rows <- do.call(rbind, lapply(order, function(method) {
  subset(summary, estimator == method & solver == "Stabilized")
}))
reference <- read.csv("results/revision_production/raw_checked.csv")
reference <- subset(reference, n == 250 & share == .2 & design == "Arm shape" &
                      estimator %in% c("OLS-HC3", "AIPW"))
for (method in c("OLS-HC3", "AIPW")) {
  z <- subset(reference, estimator == method)
  template <- rows[1, ]
  template$estimator <- method
  template$solver <- "Unchanged"
  template$bias <- mean(z$estimate - .75)
  template$esd <- sd(z$estimate)
  template$rmse <- sqrt(mean((z$estimate - .75)^2))
  template$coverage <- mean(z$ci_lower <= .75 & z$ci_upper >= .75)
  template$width <- mean(z$ci_upper - z$ci_lower)
  template$fold_convergence <- template$dataset_convergence <- NA_real_
  rows <- rbind(rows, template)
}
lines <- c("\\begin{table}[!htbp]", "\\centering\\small",
  "\\caption{Final-implementation performance and numerical validation on 1000 arm-shape datasets at $n=250$, $p=0.20$.}",
  "\\label{tab:stabilized_validation}", "\\resizebox{\\textwidth}{!}{%",
  "\\begin{tabular}{lrrrrrrr}", "\\toprule",
  "Estimator & Bias & ESD & RMSE & Cover. & Width & Fold conv. (\\%) & Data conv. (\\%) \\\\", "\\midrule")
for (i in seq_len(nrow(rows))) {
  z <- rows[i, ]
  percentages <- vapply(c("fold_convergence", "dataset_convergence"), function(key) {
    if (is.finite(z[[key]])) sprintf("%.2f", 100 * z[[key]]) else "--"
  }, "")
  lines <- c(lines, paste0(paste(c(z$estimator,
    sprintf("%.3f", as.numeric(z[c("bias", "esd", "rmse", "coverage", "width")])),
    percentages), collapse = " & "), " \\\\"))
}
lines <- c(lines, "\\bottomrule\\end{tabular}}", "\\par\\medskip\\footnotesize",
  "Only the final implementation is reported. All 1000 attempted datasets and five repeated five-fold partitions are retained, including finite outputs that do not meet the convergence criterion. Data convergence requires all 25 training fits to satisfy the $10^{-6}$ score criterion. Full-score plug-ins use centered continuation when needed; targeted-score, one-step, OLS-HC3 and AIPW use their documented procedures on the same datasets. Tables S6--S12 use the same final implementation. A dash denotes no iterative score-root requirement.",
  "\\end{table}")
writeLines(lines, file.path(out, "comparison_table.tex"))
print(summary, row.names = FALSE)
print(audit, row.names = FALSE)
cat("All 1000 original datasets/folds reproduced; maximum baseline discrepancy:",
    max(integrity$baseline_discrepancy), "\n")
