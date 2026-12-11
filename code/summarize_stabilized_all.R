library(data.table)
root <- "results/stabilized_all_20261123"
paired <- fread(file.path(root, "paired.csv"))
stopifnot(nrow(paired) == 280000L,
          all(is.finite(paired$estimate)), all(is.finite(paired$se)))
summary <- paired[, {
  error <- estimate - .75
  covered <- ci_lower <= .75 & ci_upper >= .75
  iterative <- !all(estimator == "Arm one-step")
  list(attempted = .N, bias = mean(error), esd = sd(estimate),
       rmse = sqrt(mean(error^2)), coverage = mean(covered),
       width = mean(ci_upper - ci_lower), mean_se = mean(se),
       mean_se_esd = mean(se) / sd(estimate), split_sd = mean(split_sd),
       convergence = if (iterative) mean(converged) else NA_real_,
       converged_count = if (iterative) sum(converged) else NA_integer_,
       joint_coverage_convergence = if (iterative) mean(converged & covered) else NA_real_,
       conditional_rmse = if (any(converged)) sqrt(mean(error[converged]^2)) else NA_real_)
}, by = .(family, scenario, n, share, design, estimator, solver)]
stopifnot(all(summary$attempted == 1000L), nrow(summary) == 280L)
fwrite(summary, file.path(root, "paired_summary.csv"))
key <- c("family", "scenario", "n", "share", "design", "estimator")
before <- summary[solver == "Original"]
after <- summary[solver == "Stabilized"]
comparison <- merge(before, after, by = key, suffixes = c("_before", "_after"))
comparison[, rmse_reduction_percent := 100 * (rmse_before - rmse_after) / rmse_before]
comparison[, convergence_gain := convergence_after - convergence_before]
fwrite(comparison, file.path(root, "algorithm_changes.csv"))
iterative <- comparison[estimator != "Arm one-step"]
ranges <- iterative[, .(
  cells = .N, min_before = min(convergence_before),
  min_after = min(convergence_after), max_after = max(convergence_after),
  failed_datasets_before = sum(1000 - converged_count_before),
  failed_datasets_after = sum(1000 - converged_count_after),
  min_rmse_reduction = min(rmse_reduction_percent),
  max_rmse_reduction = max(rmse_reduction_percent)
), by = estimator]
fwrite(ranges, file.path(root, "convergence_ranges.csv"))
capture.output({
  cat("PAIRED STABILIZED-SOLVER VALIDATION: ALL 28 CELLS\n")
  print(ranges)
  cat("\nMAIN SCENARIOS\n")
  print(comparison[family == "historical",
    c("scenario", "estimator", "bias_before", "bias_after", "rmse_before", "rmse_after",
      "coverage_before", "coverage_after", "width_before", "width_after",
      "convergence_before", "convergence_after"), with = FALSE])
  cat("\nEXPANDED ARM PLUG-IN\n")
  print(comparison[family == "expanded" & estimator == "Arm plug-in",
    c("n", "share", "design", "rmse_before", "rmse_after", "coverage_after",
      "convergence_before", "convergence_after"), with = FALSE])
}, file = file.path(root, "all_cell_report.txt"))
cat("All 28 cells summarized without filtering unsuccessful fits.\n")
