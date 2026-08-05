args <- commandArgs(trailingOnly = TRUE)

parse_args <- function(x) {
  out <- list(
    data_path = "data/ACTG175.txt",
    bart_runs = 5L,
    grf_runs = 5L,
    nnet_runs = 5L,
    dml_reps = 3L,
    madr_M = 200L,
    madr_B = 30L,
    seed = 20260522L,
    bart_samples = 200L,
    bart_burn = 100L,
    grf_trees = 800L,
    nnet_size = 4L,
    nnet_maxit = 400L,
    out_csv = "results/actg175_main_results.csv",
    out_tex = "results/actg175_main_table.tex",
    out_log_csv = "results/actg175_log_results.csv",
    out_log_tex = "results/actg175_log_sensitivity_table.tex"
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
    if (key %in% c("bart_runs", "grf_runs", "nnet_runs", "dml_reps", "madr_M", "madr_B", "seed", "bart_samples", "bart_burn", "grf_trees", "nnet_size", "nnet_maxit")) {
      out[[key]] <- as.integer(val)
    } else if (key %in% c("data_path", "out_csv", "out_tex", "out_log_csv", "out_log_tex")) {
      out[[key]] <- val
    }
  }
  out
}

cfg <- parse_args(args)

source("code/structured_tmle_helpers.R")

prepare_actg175 <- function(path, outcome = c("raw_cd420", "log_cd420")) {
  outcome <- match.arg(outcome)
  dat <- read.table(path, header = TRUE, stringsAsFactors = FALSE)
  dat$A <- dat$treat
  dat$Y <- if (outcome == "raw_cd420") dat$cd420 else log(dat$cd420)
  dat <- subset(
    dat,
    is.finite(Y) & !is.na(Y),
    select = c(
      A, Y, age, wtkg, hemo, homo, drugs, karnof, oprior, z30,
      preanti, race, gender, str2, strat, symptom, cd40, cd80
    )
  )
  factor_vars <- c("hemo", "homo", "drugs", "oprior", "z30", "race", "gender", "str2", "strat", "symptom")
  dat[factor_vars] <- lapply(dat[factor_vars], factor)
  numeric_vars <- c("age", "wtkg", "karnof", "preanti", "cd40", "cd80")
  for (v in numeric_vars) {
    dat[[paste0("z_", v)]] <- as.numeric(scale(dat[[v]], center = TRUE, scale = TRUE))
  }
  dat
}

run_structured_comparison <- function(dat, cfg, ridge = 1e-4) {
  fit_formula <- Y ~ A + z_age + z_wtkg + z_karnof + z_preanti + z_cd40 + z_cd80 +
    hemo + homo + drugs + oprior + z30 + race + gender + str2 + strat + symptom +
    A:z_cd40

  wm_formula <- Y ~ z_age + z_wtkg + z_karnof + z_preanti + z_cd40 + z_cd80 +
    hemo + homo + drugs + oprior + z30 + race + gender + str2 + strat + symptom

  ps_formula <- A ~ z_age + z_wtkg + z_karnof + z_preanti + z_cd40 + z_cd80 +
    hemo + homo + drugs + oprior + z30 + race + gender + str2 + strat + symptom

  wm_gam_formula <- Y ~ s(z_age, bs = "cr", k = 4) + s(z_wtkg, bs = "cr", k = 4) + s(z_karnof, bs = "cr", k = 4) +
    s(z_preanti, bs = "cr", k = 4) + s(z_cd40, bs = "cr", k = 4) + s(z_cd80, bs = "cr", k = 4) +
    hemo + homo + drugs + oprior + z30 + race + gender + str2 + strat + symptom

  ps_gam_formula <- A ~ s(z_age, bs = "cr", k = 4) + s(z_wtkg, bs = "cr", k = 4) + s(z_karnof, bs = "cr", k = 4) +
    s(z_preanti, bs = "cr", k = 4) + s(z_cd40, bs = "cr", k = 4) + s(z_cd80, bs = "cr", k = 4) +
    hemo + homo + drugs + oprior + z30 + race + gender + str2 + strat + symptom

  confounders <- c(
    "z_age", "z_wtkg", "z_karnof", "z_preanti", "z_cd40", "z_cd80",
    "hemo", "homo", "drugs", "oprior", "z30", "race", "gender",
    "str2", "strat", "symptom"
  )
  U_madr <- as.matrix(dat[, c("z_age", "z_wtkg", "z_karnof", "z_preanti", "z_cd40", "z_cd80")])
  W_madr <- model.matrix(~ hemo + homo + drugs + oprior + z30 + race + gender + str2 + strat + symptom - 1, data = dat)

  tmle <- fit_tmle_fullsample(
    dat = dat,
    fit_formula = fit_formula,
    treatment_var = "A",
    info_ridge = ridge
  )

  arm_tmle <- fit_arm_error_tmle_rcf(
    dat = dat,
    fit_formula = fit_formula,
    treatment_var = "A",
    split_reps = 10L,
    folds = 5L,
    seed = 20260805L,
    info_ridge = ridge
  )

  arm_plugin <- fit_arm_error_plugin_rcf(
    dat = dat,
    fit_formula = fit_formula,
    treatment_var = "A",
    split_reps = 10L,
    folds = 5L,
    seed = 20260806L,
    info_ridge = ridge
  )

  arm_tmle_stabilized <- fit_arm_error_tmle_fullsample(
    dat = dat,
    fit_formula = fit_formula,
    treatment_var = "A",
    info_ridge = ridge
  )

  arm_plugin_stabilized <- fit_arm_error_plugin_fullsample(
    dat = dat,
    fit_formula = fit_formula,
    treatment_var = "A",
    info_ridge = ridge
  )

  kim <- fit_kim_plugin_fullsample(
    dat = dat,
    fit_formula = fit_formula,
    treatment_var = "A"
  )

  aipw <- fit_aipw_fullsample(
    dat = dat,
    ps_formula = ps_formula,
    wm_formula = wm_formula,
    treatment_var = "A",
    outcome_var = "Y"
  )

  entropy_bal <- fit_entropy_balance_fullsample(
    dat = dat,
    ps_formula = ps_formula,
    treatment_var = "A",
    outcome_var = "Y"
  )

  dml <- fit_dml_irm_repeated(
    dat = dat,
    confounders = confounders,
    treatment_var = "A",
    outcome_var = "Y",
    runs = cfg$dml_reps
  )

  hal_dr <- fit_hal_dr_fullsample(
    dat = dat,
    confounders = confounders,
    treatment_var = "A",
    outcome_var = "Y",
    max_degree = 1L,
    num_knots = 10L
  )

  madr_dr <- fit_madr_bootstrap(
    y = dat$Y,
    a = dat$A,
    U = U_madr,
    W = W_madr,
    M = cfg$madr_M,
    B = cfg$madr_B,
    seed = cfg$seed + 400L
  )

  gam_aipw <- fit_gam_aipw_fullsample(
    dat = dat,
    ps_formula = ps_gam_formula,
    wm_formula = wm_gam_formula,
    treatment_var = "A",
    outcome_var = "Y"
  )

  nn_aipw <- fit_nnet_aipw_repeated(
    dat = dat,
    confounders = confounders,
    treatment_var = "A",
    outcome_var = "Y",
    runs = cfg$nnet_runs,
    seed = cfg$seed + 150L,
    size = cfg$nnet_size,
    maxit = cfg$nnet_maxit
  )

  bart <- fit_bart_repeated(
    dat = dat,
    confounders = confounders,
    treatment_var = "A",
    outcome_var = "Y",
    runs = cfg$bart_runs,
    seed = cfg$seed + 200L,
    n.samples = cfg$bart_samples,
    n.burn = cfg$bart_burn
  )

  grf <- fit_grf_repeated(
    dat = dat,
    confounders = confounders,
    treatment_var = "A",
    outcome_var = "Y",
    runs = cfg$grf_runs,
    seed = cfg$seed + 300L,
    num.trees = cfg$grf_trees
  )

  rbind(
    "Arm-specific-error TMLE" = arm_tmle,
    "Arm-specific-error plug-in" = arm_plugin,
    "Arm-specific-error TMLE (stabilized full-sample)" = arm_tmle_stabilized,
    "Arm-specific-error plug-in (stabilized full-sample)" = arm_plugin_stabilized,
    "Pooled common-error TMLE" = tmle,
    "Pooled common-error plug-in (Kim)" = kim,
    "AIPW" = aipw,
    "Entropy balancing" = entropy_bal,
    "DoubleML-IRM" = dml,
    "HAL-DR" = hal_dr,
    "MA-DR" = madr_dr,
    "GAM-AIPW" = gam_aipw,
    "NN-AIPW" = nn_aipw,
    "BART plug-in" = bart,
    "Forest-based TMLE" = grf
  )
}

raw_dat <- prepare_actg175(cfg$data_path, "raw_cd420")
raw_results <- run_structured_comparison(raw_dat, cfg)

dir.create(dirname(cfg$out_csv), showWarnings = FALSE, recursive = TRUE)
write.csv(
  data.frame(estimator = rownames(raw_results), raw_results, row.names = NULL),
  file = cfg$out_csv,
  row.names = FALSE
)

write_result_table(
  path = cfg$out_tex,
  caption = paste(
    "Randomized ACTG175 benchmark using week-20 CD4 count as the continuous outcome,",
    "comparing zidovudine monotherapy with the pooled alternative-therapy arms."
  ),
  label = "tab:actg175_main",
  results = raw_results[c(
    "Arm-specific-error TMLE",
    "Arm-specific-error plug-in",
    "Pooled common-error plug-in (Kim)",
    "AIPW",
    "Entropy balancing",
    "DoubleML-IRM",
    "HAL-DR",
    "MA-DR",
    "GAM-AIPW",
    "NN-AIPW",
    "BART plug-in",
    "Forest-based TMLE"
  ), , drop = FALSE],
  note = paste(
    "The trial-benchmark treatment indicator compares zidovudine monotherapy (25\\% of the sample) with the pooled alternative-therapy arms (75\\%).",
    "The arm-specific structured estimators use 10 repeated five-fold partitions; the common-error plug-in, AIPW, entropy balancing, HAL-DR, MA-DR, and GAM-AIPW use full-sample fits.",
    "Split s.d. tracks repeated-partition or repeated-run variability."
  )
)

log_dat <- prepare_actg175(cfg$data_path, "log_cd420")
log_results <- run_structured_comparison(log_dat, cfg)

write.csv(
  data.frame(estimator = rownames(log_results), log_results, row.names = NULL),
  file = cfg$out_log_csv,
  row.names = FALSE
)

write_result_table(
  path = cfg$out_log_tex,
  caption = paste(
    "Sensitivity analysis for the ACTG175 benchmark using log-transformed week-20 CD4 count as the outcome."
  ),
  label = "tab:actg175_log_sensitivity",
  results = log_results[setdiff(
    rownames(log_results),
    c(
      "Pooled common-error TMLE",
      "Arm-specific-error TMLE (stabilized full-sample)",
      "Arm-specific-error plug-in (stabilized full-sample)"
    )
  ), , drop = FALSE],
  note = paste(
    "This supplementary table reports the same estimator set as Table~\\ref{tab:actg175_main}, but on the log-CD4 scale.",
    "Its purpose is to show that the qualitative treatment signal and the close agreement between the targeted and untargeted structured estimators persist on a more nearly symmetric outcome scale."
  )
)

print(round(raw_results, 4))
print(round(log_results, 4))
