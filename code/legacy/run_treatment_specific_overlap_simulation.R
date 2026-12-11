# Main simulations: common-error efficiency and treatment-specific error contrasts.
args <- commandArgs(trailingOnly = TRUE)

parse_args <- function(x) {
  out <- list(
    n = 500L,
    reps = 1000L,
    split_reps = 5L,
    folds = 5L,
    seed = 20260518L,
    mc_cores = 8L,
    dml_reps = 1L,
    dml_folds = 5L,
    hal_knots = 8L,
    madr_M = 100L,
    madr_B = 10L,
    nnet_runs = 1L,
    nnet_size = 4L,
    nnet_maxit = 300L,
    bart_runs = 1L,
    bart_samples = 40L,
    bart_burn = 15L,
    grf_trees = 300L,
    which = "treatment",
    out_prefix = "sim/treatment_overlap_n500_mc1000",
    out_table = "sim/treatment_overlap_n500_mc1000_long_table.tex"
  )
  if (length(x) == 0L) {
    return(out)
  }
  for (arg in x) {
    parts <- strsplit(arg, "=", fixed = TRUE)[[1L]]
    if (length(parts) != 2L) {
      next
    }
    key <- parts[1L]
    val <- parts[2L]
    if (key %in% c(
      "n", "reps", "split_reps", "folds", "seed", "mc_cores",
      "dml_reps", "dml_folds", "hal_knots", "madr_M", "madr_B",
      "nnet_runs", "nnet_size", "nnet_maxit",
      "bart_runs", "bart_samples", "bart_burn", "grf_trees"
    )) {
      out[[key]] <- as.integer(val)
    } else if (key %in% c("out_prefix", "out_table", "which")) {
      out[[key]] <- val
    }
  }
  out
}

cfg <- parse_args(args)

if (cfg$which == "common" && cfg$out_prefix == "sim/treatment_overlap_n500_mc1000") {
  cfg$out_prefix <- "sim/common_error_efficiency_n500_mc1000"
}
if (cfg$which == "common" && cfg$out_table == "sim/treatment_overlap_n500_mc1000_long_table.tex") {
  cfg$out_table <- "sim/common_error_efficiency_n500_mc1000_long_table.tex"
}
if (cfg$which == "boundary" && cfg$out_prefix == "sim/treatment_overlap_n500_mc1000") {
  cfg$out_prefix <- "sim/within_arm_shape_violation_n500_mc1000"
}
if (cfg$which == "boundary" && cfg$out_table == "sim/treatment_overlap_n500_mc1000_long_table.tex") {
  cfg$out_table <- "sim/within_arm_shape_violation_n500_mc1000_long_table.tex"
}

suppressPackageStartupMessages({
  library(parallel)
})

source("code/legacy/structured_tmle_helpers.R")

all_scenario_levels <- c(
  "common_heavy_weak", "common_skew_weak",
  "scale_strong", "scale_weak", "shape_strong", "shape_weak",
  "within_shape_weak"
)
scenario_levels <- switch(
  cfg$which,
  common = c("common_heavy_weak", "common_skew_weak"),
  treatment = c("scale_strong", "scale_weak", "shape_strong", "shape_weak"),
  boundary = "within_shape_weak",
  all = all_scenario_levels,
  stop("which must be one of common, treatment, boundary, or all")
)
scenario_labels <- c(
  common_heavy_weak = "Common heavy tail / weak positivity",
  common_skew_weak = "Common skewed mixture / weak positivity",
  scale_strong = "Scale / strong overlap",
  scale_weak = "Scale / weak positivity",
  shape_strong = "Shape / strong overlap",
  shape_weak = "Shape / weak positivity",
  within_shape_weak = "Within-arm shape violation / weak positivity"
)
estimator_levels <- c("Targeted TMLE", "Kim plug-in", "Gaussian OLS", "AIPW", "BART")
estimator_levels <- c(
  "Arm-specific-error TMLE",
  "Arm-specific-error plug-in",
  "Pooled common-error TMLE",
  "Pooled common-error plug-in (Kim)",
  "Gaussian OLS",
  "AIPW",
  "Entropy balancing",
  "DoubleML-IRM",
  "HAL-DR",
  "MA-DR",
  "BART",
  "Forest-based TMLE"
)

format_num <- function(x, digits = 3) {
  ifelse(is.finite(x), formatC(x, format = "f", digits = digits), "NA")
}

bold_cell <- function(x, flag, digits = 3) {
  txt <- format_num(x, digits = digits)
  ifelse(flag, paste0("\\textbf{", txt, "}"), txt)
}

best_mask <- function(x, score = identity) {
  s <- score(x)
  ok <- is.finite(s)
  out <- rep(FALSE, length(x))
  if (any(ok)) {
    out[ok] <- s[ok] == min(s[ok], na.rm = TRUE)
  }
  out
}

standardized_t3 <- function(n) {
  rt(n, df = 3) / sqrt(3)
}

standardized_skewed_mixture <- function(n) {
  mix <- rbinom(n, 1L, 0.2)
  err <- rnorm(n, mean = ifelse(mix == 1L, 2, -0.5), sd = ifelse(mix == 1L, 1, 0.5))
  err / sqrt(1.4)
}

generate_error <- function(n, a, w1, w3, scenario) {
  if (scenario == "common_heavy_weak") {
    standardized_t3(n)
  } else if (scenario == "common_skew_weak") {
    standardized_skewed_mixture(n)
  } else if (grepl("^scale_", scenario)) {
    u <- standardized_t3(n)
    sigma <- 0.8 + 1.0 * a
    sigma * u
  } else if (grepl("^shape_", scenario)) {
    err <- numeric(n)
    idx1 <- which(a == 1L)
    idx0 <- which(a == 0L)
    if (length(idx0) > 0L) {
      err[idx0] <- standardized_t3(length(idx0))
    }
    if (length(idx1) > 0L) {
      err[idx1] <- standardized_skewed_mixture(length(idx1))
    }
    err
  } else if (scenario == "within_shape_weak") {
    err <- numeric(n)
    use_skew <- w1 > 0
    err[!use_skew] <- standardized_t3(sum(!use_skew))
    err[use_skew] <- standardized_skewed_mixture(sum(use_skew))
    err
  } else {
    stop("Unknown scenario.")
  }
}

generate_data <- function(n, scenario) {
  w1 <- rnorm(n)
  w2 <- rnorm(n)
  w3 <- rbinom(n, 1L, 0.5)
  w4 <- runif(n, -1, 1)
  if (grepl("_strong$", scenario)) {
    p_raw <- plogis(-0.62 + 0.35 * w1 - 0.30 * w2 + 0.30 * w3 - 0.20 * w4)
    p <- pmin(pmax(p_raw, 0.20), 0.80)
  } else {
    p_raw <- plogis(-1.0 + 0.9 * w1 - 0.8 * w2 + 0.8 * w3 - 0.6 * w4)
    p <- pmin(pmax(p_raw, 0.08), 0.92)
  }
  a <- rbinom(n, 1L, p)

  mu <- 0 + 1 * a + 0.8 * w1 - 0.6 * w2 + 0.5 * w3 +
    0.4 * w4 + 0.7 * a * w1 - 0.5 * a * w3
  eps <- generate_error(n, a = a, w1 = w1, w3 = w3, scenario = scenario)
  y <- mu + eps

  dat <- data.frame(
    Y = y,
    A = a,
    W1 = w1,
    W2 = w2,
    W3 = w3,
    W4 = w4
  )
  attr(dat, "true_ate") <- 0.75
  dat
}

fit_formula <- Y ~ A + W1 + W2 + W3 + W4 + A:W1 + A:W3
wm_formula <- Y ~ W1 + W2 + W3 + W4
ps_formula <- A ~ W1 + W2 + W3 + W4
ps_gam_formula <- A ~ s(W1, bs = "cr", k = 5) + W2 + W3 + W4
wm_gam_formula <- Y ~ s(W1, bs = "cr", k = 5) + W2 + W3 + W4
confounders <- c("W1", "W2", "W3", "W4")

prepare_parametric_data <- function(dat) {
  standardize_numeric_columns(
    dat,
    variables = c("W1", "W2", "W4")
  )
}

quiet_eval <- function(expr) {
  out <- NULL
  invisible(capture.output(out <- force(expr)))
  out
}

evaluate_one <- function(rep_id, scenario) {
  set.seed(cfg$seed + 1000L * match(scenario, all_scenario_levels) + rep_id)
  dat_raw <- generate_data(cfg$n, scenario)
  dat_param <- prepare_parametric_data(dat_raw)
  true_ate <- attr(dat_raw, "true_ate")
  U_madr <- as.matrix(dat_param[, confounders, drop = FALSE])

  arm_tmle <- quiet_eval(fit_arm_error_tmle_rcf(
    dat = dat_param,
    fit_formula = fit_formula,
    treatment_var = "A",
    split_reps = cfg$split_reps,
    folds = cfg$folds,
    seed = cfg$seed + 50000L + rep_id
  ))
  arm_plugin <- quiet_eval(fit_arm_error_plugin_rcf(
    dat = dat_param,
    fit_formula = fit_formula,
    treatment_var = "A",
    split_reps = cfg$split_reps,
    folds = cfg$folds,
    seed = cfg$seed + 75000L + rep_id
  ))

  tmle <- quiet_eval(fit_tmle_rcf(
    dat = dat_param,
    fit_formula = fit_formula,
    treatment_var = "A",
    split_reps = cfg$split_reps,
    folds = cfg$folds,
    seed = cfg$seed + 100000L + rep_id
  ))
  kim <- quiet_eval(fit_kim_plugin_rcf(
    dat = dat_param,
    fit_formula = fit_formula,
    treatment_var = "A",
    split_reps = cfg$split_reps,
    folds = cfg$folds,
    seed = cfg$seed + 200000L + rep_id
  ))

  gaussian_fit <- lm(fit_formula, data = dat_param)
  contrast_obj <- make_contrast_objects(fit_formula, dat_param, treatment_var = "A")
  gaussian_est <- mean(delta_from_beta(coef(gaussian_fit), contrast_obj$rhs_formula, dat_param, treatment_var = "A"))
  gaussian_vc <- vcov(gaussian_fit)
  gaussian_g <- contrast_obj$g
  gaussian_se <- sqrt(drop(t(gaussian_g) %*% gaussian_vc %*% gaussian_g))
  gaussian <- c(
    estimate = gaussian_est,
    se = gaussian_se,
    ci_lower = gaussian_est - 1.96 * gaussian_se,
    ci_upper = gaussian_est + 1.96 * gaussian_se,
    split_sd = 0
  )

  aipw <- quiet_eval(fit_aipw_rcf(
    dat = dat_param,
    ps_formula = ps_formula,
    wm_formula = wm_formula,
    treatment_var = "A",
    outcome_var = "Y",
    split_reps = cfg$split_reps,
    folds = cfg$folds,
    seed = cfg$seed + 300000L + rep_id
  ))

  entropy_bal <- quiet_eval(fit_entropy_balance_fullsample(
    dat = dat_param,
    ps_formula = ps_formula,
    treatment_var = "A",
    outcome_var = "Y"
  ))

  dml <- quiet_eval(fit_dml_irm_repeated(
    dat = dat_param,
    confounders = confounders,
    treatment_var = "A",
    outcome_var = "Y",
    runs = cfg$dml_reps,
    n_folds = cfg$dml_folds
  ))

  hal_dr <- quiet_eval(fit_hal_dr_fullsample(
    dat = dat_param,
    confounders = confounders,
    treatment_var = "A",
    outcome_var = "Y",
    num_knots = cfg$hal_knots
  ))

  madr_dr <- quiet_eval(fit_madr_bootstrap(
    y = dat_param$Y,
    a = dat_param$A,
    U = U_madr,
    W = NULL,
    M = cfg$madr_M,
    B = cfg$madr_B,
    seed = cfg$seed + 350000L + rep_id
  ))

  bart <- quiet_eval(fit_bart_repeated(
    dat = dat_raw,
    confounders = confounders,
    treatment_var = "A",
    outcome_var = "Y",
    runs = cfg$bart_runs,
    seed = cfg$seed + 400000L + rep_id,
    n.samples = cfg$bart_samples,
    n.burn = cfg$bart_burn
  ))

  grf <- quiet_eval(fit_grf_repeated(
    dat = dat_raw,
    confounders = confounders,
    treatment_var = "A",
    outcome_var = "Y",
    runs = 1L,
    seed = cfg$seed + 450000L + rep_id,
    num.trees = cfg$grf_trees
  ))

  res <- rbind(
    "Arm-specific-error TMLE" = arm_tmle,
    "Arm-specific-error plug-in" = arm_plugin,
    "Pooled common-error TMLE" = tmle,
    "Pooled common-error plug-in (Kim)" = kim,
    "Gaussian OLS" = gaussian,
    "AIPW" = aipw,
    "Entropy balancing" = entropy_bal,
    "DoubleML-IRM" = dml,
    "HAL-DR" = hal_dr,
    "MA-DR" = madr_dr,
    "BART" = bart,
    "Forest-based TMLE" = grf
  )

  data.frame(
    scenario = scenario,
    rep = rep_id,
    estimator = rownames(res),
    estimate = res[, "estimate"],
    se = res[, "se"],
    ci_lower = res[, "ci_lower"],
    ci_upper = res[, "ci_upper"],
    split_sd = res[, "split_sd"],
    true_ate = true_ate,
    stringsAsFactors = FALSE
  )
}

summarize_results <- function(raw) {
  raw$width <- raw$ci_upper - raw$ci_lower
  raw$bias_component <- raw$estimate - raw$true_ate
  raw$covered <- raw$ci_lower <= raw$true_ate & raw$ci_upper >= raw$true_ate

  split_key <- interaction(raw$scenario, raw$estimator, drop = TRUE)
  pieces <- split(raw, split_key)
  out <- lapply(pieces, function(df) {
    data.frame(
      scenario = df$scenario[1L],
      estimator = df$estimator[1L],
      bias = mean(df$bias_component, na.rm = TRUE),
      esd = stats::sd(df$estimate, na.rm = TRUE),
      rmse = sqrt(mean(df$bias_component^2, na.rm = TRUE)),
      cover = mean(df$covered, na.rm = TRUE),
      width = mean(df$width, na.rm = TRUE),
      split_sd = mean(df$split_sd, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}

write_table <- function(summary_df, path, n, reps) {
  summary_df$scenario <- factor(summary_df$scenario, levels = scenario_levels)
  summary_df$estimator <- factor(summary_df$estimator, levels = estimator_levels)
  summary_df <- summary_df[order(summary_df$scenario, summary_df$estimator), ]

  table_caption <- if (all(grepl("^common_", scenario_levels))) {
    sprintf("Common-error efficiency simulation at $n=%d$ over %d Monte Carlo replications.", n, reps)
  } else if (identical(scenario_levels, "within_shape_weak")) {
    sprintf("Within-arm error-shape violation at $n=%d$ over %d Monte Carlo replications.", n, reps)
  } else {
    sprintf("Treatment-specific error and overlap simulation at $n=%d$ over %d Monte Carlo replications.", n, reps)
  }
  lines <- c(
    sprintf("%% Generated on %s", Sys.time()),
    "\\begin{table}[t]",
    "\\centering",
    sprintf("\\caption{%s}", table_caption),
    "\\label{tab:treatment_specific_error}",
    "\\small",
    "\\begin{tabular}{llcccccc}",
    "\\toprule",
    "Scenario & Estimator & Bias & ESD & RMSE & Cover. & Width & Split s.d. \\\\",
    "\\midrule"
  )

  for (sc in scenario_levels) {
    block <- summary_df[summary_df$scenario == sc, , drop = FALSE]
    best_bias <- best_mask(block$bias, score = abs)
    best_esd <- best_mask(block$esd)
    best_rmse <- best_mask(block$rmse)
    best_cover <- best_mask(block$cover, score = function(x) abs(x - 0.95))
    best_width <- best_mask(block$width)
    for (i in seq_len(nrow(block))) {
      row <- block[i, ]
      lines <- c(
        lines,
        sprintf(
          "%s & %s & %s & %s & %s & %s & %s & %s \\\\",
          scenario_labels[[as.character(row$scenario)]],
          as.character(row$estimator),
          bold_cell(row$bias, best_bias[i]),
          bold_cell(row$esd, best_esd[i]),
          bold_cell(row$rmse, best_rmse[i]),
          bold_cell(row$cover, best_cover[i]),
          bold_cell(row$width, best_width[i]),
          format_num(row$split_sd)
        )
      )
    }
    if (sc != tail(scenario_levels, 1L)) {
      lines <- c(lines, "\\addlinespace")
    }
  }

  lines <- c(
    lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\par\\medskip",
    "\\footnotesize ESD, empirical standard deviation; Cover., empirical coverage of the nominal $95\\%$ confidence interval; Width, average confidence interval width. The arm-specific structured estimators allow $f_0\\neq f_1$; the pooled targeted TMLE and Kim plug-in impose a common error law. AIPW and the structured estimators use repeated cross-fitting; the remaining methods use the implementations described in the main text.",
    "\\end{table}"
  )
  writeLines(lines, con = path)
}

dir.create(dirname(cfg$out_prefix), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(cfg$out_table), recursive = TRUE, showWarnings = FALSE)

jobs <- expand.grid(
  scenario = scenario_levels,
  rep = seq_len(cfg$reps),
  stringsAsFactors = FALSE
)

raw_list <- mclapply(
  seq_len(nrow(jobs)),
  function(i) {
    evaluate_one(rep_id = jobs$rep[i], scenario = jobs$scenario[i])
  },
  mc.cores = cfg$mc_cores
)

raw <- do.call(rbind, raw_list)
summary_df <- summarize_results(raw)

write.csv(raw, paste0(cfg$out_prefix, "_raw.csv"), row.names = FALSE)
write.csv(summary_df, paste0(cfg$out_prefix, "_summary.csv"), row.names = FALSE)
write_table(summary_df, cfg$out_table, n = cfg$n, reps = cfg$reps)

print(summary_df)
