args <- commandArgs(trailingOnly = TRUE)

parse_args <- function(x) {
  out <- list(
    data_path = "data/nsw_mixtape.csv",
    bart_runs = 5L,
    grf_runs = 5L,
    nnet_runs = 5L,
    dml_reps = 3L,
    madr_M = 200L,
    madr_B = 30L,
    seed = 20260730L,
    bart_samples = 200L,
    bart_burn = 100L,
    grf_trees = 800L,
    nnet_size = 4L,
    nnet_maxit = 400L,
    outcome_scale = "asinh",
    out_csv = "results/nsw_main_results.csv",
    out_tex = "results/nsw_main_table.tex"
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
    } else if (key %in% c("data_path", "outcome_scale", "out_csv", "out_tex")) {
      out[[key]] <- val
    }
  }
  out
}

cfg <- parse_args(args)

source("code/structured_tmle_helpers.R")

prepare_nsw <- function(path, outcome_scale) {
  dat <- read.csv(path, stringsAsFactors = FALSE)
  if (!outcome_scale %in% c("asinh", "raw")) {
    stop("outcome_scale must be either 'asinh' or 'raw'.")
  }
  dat$Y <- if (outcome_scale == "raw") dat$re78 else asinh(dat$re78)
  dat$A <- dat$treat
  dat$re74_t <- asinh(dat$re74)
  dat$re75_t <- asinh(dat$re75)
  dat$black <- factor(dat$black)
  dat$hisp <- factor(dat$hisp)
  dat$marr <- factor(dat$marr)
  dat$nodegree <- factor(dat$nodegree)
  dat
}

dat <- prepare_nsw(cfg$data_path, cfg$outcome_scale)
outcome_label <- if (cfg$outcome_scale == "raw") {
  "earnings in 1978 on the original dollar scale"
} else {
  "inverse-hyperbolic-sine-transformed earnings in 1978"
}

fit_formula <- Y ~ A + age + educ + black + hisp + marr + nodegree + re74_t + re75_t + A:re74_t + A:re75_t
wm_formula <- Y ~ age + educ + black + hisp + marr + nodegree + re74_t + re75_t
ps_formula <- A ~ age + educ + black + hisp + marr + nodegree + re74_t + re75_t

wm_gam_formula <- Y ~ s(age, bs = "cr", k = 4) + s(educ, bs = "cr", k = 4) +
  black + hisp + marr + nodegree + s(re74_t, bs = "cr", k = 4) + s(re75_t, bs = "cr", k = 4)

ps_gam_formula <- A ~ s(age, bs = "cr", k = 4) + s(educ, bs = "cr", k = 4) +
  black + hisp + marr + nodegree + s(re74_t, bs = "cr", k = 4) + s(re75_t, bs = "cr", k = 4)

confounders <- c("age", "educ", "black", "hisp", "marr", "nodegree", "re74_t", "re75_t")
U_madr <- as.matrix(dat[, c("age", "educ", "re74_t", "re75_t")])
W_madr <- model.matrix(~ black + hisp + marr + nodegree - 1, data = dat)

tmle <- fit_tmle_rcf(
  dat = dat,
  fit_formula = fit_formula,
  treatment_var = "A",
  folds = 5L,
  split_reps = 10L,
  seed = 20260324L,
  step_clip = 0.1,
  maxit = 8L,
  score_clip = 0.5
)

kim_plugin <- fit_kim_plugin_rcf(
  dat = dat,
  fit_formula = fit_formula,
  treatment_var = "A",
  folds = 5L,
  split_reps = 10L,
  seed = 20260329L,
  step_clip = 0.5,
  maxit = 6L,
  score_clip = 0.5
)

arm_tmle <- fit_arm_error_tmle_rcf(
  dat = dat,
  fit_formula = fit_formula,
  treatment_var = "A",
  folds = 5L,
  split_reps = 10L,
  seed = 20260803L,
  step_clip = 0.5,
  maxit = 10L,
  score_clip = 8
)

arm_plugin <- fit_arm_error_plugin_rcf(
  dat = dat,
  fit_formula = fit_formula,
  treatment_var = "A",
  folds = 5L,
  split_reps = 10L,
  seed = 20260804L,
  step_clip = 0.5,
  maxit = 8L,
  score_clip = 8
)

aipw <- fit_aipw_rcf(
  dat = dat,
  ps_formula = ps_formula,
  wm_formula = wm_formula,
  treatment_var = "A",
  outcome_var = "Y",
  folds = 5L,
  split_reps = 10L,
  seed = 20260327L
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

results <- rbind(
  "Arm-specific-error TMLE" = arm_tmle,
  "Arm-specific-error plug-in" = arm_plugin,
  "Common-error plug-in (Kim)" = kim_plugin,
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

dir.create(dirname(cfg$out_csv), showWarnings = FALSE, recursive = TRUE)
write.csv(
  data.frame(estimator = rownames(results), results, row.names = NULL),
  file = cfg$out_csv,
  row.names = FALSE
)

write_result_table(
  path = cfg$out_tex,
  caption = paste(
    "NSW empirical comparison using", outcome_label, "as the outcome."
  ),
  label = "tab:nsw_main",
  results = results,
  note = paste(
    "The NSW illustration uses program participation as the treatment and", outcome_label, "as the outcome.",
    "The arm-specific- and common-error structured estimators and AIPW are reported as averages over 10 repeated cross-fitting partitions,",
    "whereas entropy balancing, HAL-DR, MA-DR, and GAM-AIPW use full-sample nuisance fits.",
    "Split s.d. tracks repeated-splitting or repeated-run variability for the cross-fitted estimators, DoubleML-IRM, NN-AIPW, BART, and the forest-based TMLE benchmark."
  )
)

print(round(results, 4))
