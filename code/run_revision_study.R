args <- commandArgs(trailingOnly = TRUE)
cfg <- list(mode = "smoke", reps = 5L, repeats = 1L, cores = 2L, chunk = 40L,
            n = c(250L, 500L, 1000L), share = c(0.2, 0.4, 0.75),
            seed = 20261028L, maxit = 12L)
for (arg in args) {
  part <- strsplit(arg, "=", fixed = TRUE)[[1]]
  if (length(part) != 2L) stop("Arguments must have key=value form.")
  if (!part[1] %in% names(cfg)) stop("Unknown argument: ", part[1])
  cfg[[part[1]]] <- if (part[1] == "mode") part[2] else {
    as.numeric(strsplit(part[2], ",", fixed = TRUE)[[1]])
  }
}
if (!cfg$mode %in% c("smoke", "production")) stop("Invalid mode.")
if (cfg$mode == "production" && cfg$reps < 1000) stop("Production requires >=1000 replications.")
.libPaths(c(normalizePath("lib", mustWork = FALSE), .libPaths()))
source("code/revision_estimators.R")
if (!requireNamespace("parTreat", quietly = TRUE)) stop("Install parTreat into SP_rev/lib.")
controls <- revision_controls()
controls$maxit <- as.integer(cfg$maxit)

# Fixed independent calibration draw targets treatment share in the population.
set.seed(cfg$seed + 100L)
calibration <- 0.9 * rnorm(200000) - 0.8 * rnorm(200000) +
  0.8 * rbinom(200000, 1, 0.5) - 0.6 * runif(200000, -1, 1)
intercepts <- vapply(cfg$share, function(p) {
  uniroot(function(b) mean(pmin(pmax(plogis(b + calibration), 0.08), 0.92)) - p,
          c(-12, 12))$root
}, numeric(1))

generate <- function(n, share, design, intercept) {
  w1 <- rnorm(n); w2 <- rnorm(n); w3 <- rbinom(n, 1, 0.5); w4 <- runif(n, -1, 1)
  p <- if (design == "RCT shift") rep(share, n) else {
    pmin(pmax(plogis(intercept + 0.9*w1 - 0.8*w2 + 0.8*w3 - 0.6*w4), 0.08), 0.92)
  }
  a <- rbinom(n, 1, p)
  error <- rt(n, 3) / sqrt(3)
  if (design == "Arm shape") {
    idx <- which(a == 1)
    mixture <- rbinom(length(idx), 1, 0.2)
    error[idx] <- rnorm(length(idx), ifelse(mixture == 1, 2, -0.5),
                       ifelse(mixture == 1, 1, 0.5)) / sqrt(1.4)
  }
  mu <- 0.8*w1 - 0.6*w2 + 0.5*w3 + 0.4*w4
  effect <- if (design == "RCT shift") rep(0.75, n) else 1 + 0.7*w1 - 0.5*w3
  data.frame(Y = mu + a*effect + error, A = a, W1 = w1, W2 = w2, W3 = w3, W4 = w4)
}

athey_fit <- function(dat) {
  # Official package recommends estimating the score from the larger arm.
  reverse <- sum(dat$A == 1) > sum(dat$A == 0)
  x <- dat$Y[dat$A == as.integer(reverse)]
  y <- dat$Y[dat$A == as.integer(!reverse)]
  fit <- parTreat::eif_additive(X = x, Y = y)
  estimate <- if (reverse) -fit$tau else fit$tau
  data.frame(estimator = "Athey EIF", estimate = estimate, se = fit$se,
             ci_lower = estimate - 1.96*fit$se, ci_upper = estimate + 1.96*fit$se,
             split_sd = 0)
}

grid <- expand.grid(n = cfg$n, share = cfg$share,
                    design = c("Common heavy tail", "Arm shape"),
                    replication = seq_len(cfg$reps), stringsAsFactors = FALSE)
rct <- expand.grid(n = 500L, share = cfg$share, design = "RCT shift",
                   replication = seq_len(cfg$reps), stringsAsFactors = FALSE)
grid <- rbind(grid, rct)
out_dir <- file.path("results", paste0("revision_", cfg$mode))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
config_path <- file.path(out_dir, "run_config.rds")
signature <- tools::md5sum(c("code/revision_estimators.R", "code/revision_kde.cpp",
                              "code/run_revision_study.R"))
if (file.exists(config_path) && cfg$mode == "production") {
  previous <- readRDS(config_path)
  stopifnot(identical(previous$config, cfg), identical(previous$signature, signature))
} else {
  saveRDS(list(config = cfg, controls = controls, grid = grid, signature = signature,
               intercepts = intercepts, session = sessionInfo()), config_path)
}
checkpoint <- file.path(out_dir, "checkpoints")
dir.create(checkpoint, showWarnings = FALSE)
evaluate <- function(i) {
  z <- grid[i, ]
  set.seed(cfg$seed + i * 101L)
  dat <- generate(z$n, z$share, z$design, intercepts[match(z$share, cfg$share)])
  formula <- if (z$design == "RCT shift") Y ~ A + W1 + W2 + W3 + W4 else {
    Y ~ A + W1 + W2 + W3 + W4 + A:W1 + A:W3
  }
  tryCatch({
    fits <- revision_paired(dat, formula, repeats = cfg$repeats,
                            seed = cfg$seed + i, controls = controls)
    ols <- lm(formula, dat)
    cc <- make_contrast_objects(formula, dat)
    estimate <- mean(delta_from_beta(coef(ols), cc$rhs_formula, dat))
    se <- sqrt(drop(crossprod(cc$g, vcov(ols) %*% cc$g)))
    reference <- data.frame(estimator = "OLS", estimate = estimate, se = se,
                            ci_lower = estimate - 1.96*se,
                            ci_upper = estimate + 1.96*se, split_sd = 0)
    reference <- rbind(reference, revision_aipw(
      dat, folds = 5L, repeats = cfg$repeats, seed = cfg$seed + i))
    if (z$design == "RCT shift") reference <- rbind(reference, athey_fit(dat))
    estimates <- rbind(fits$results, reference)
    valid <- vapply(estimates$estimator, function(estimator) {
      dd <- fits$diagnostics[fits$diagnostics$estimator == estimator, ]
      !nrow(dd) || all(dd$method == "one_step") || all(dd$converged)
    }, logical(1))
    estimates <- cbind(z, n_control = sum(dat$A == 0), n_treated = sum(dat$A == 1),
                       true_ate = 0.75, converged = valid, estimates)
    list(estimates = estimates, diagnostics = cbind(z, fits$diagnostics), error = NULL)
  }, error = function(e) list(estimates = NULL, diagnostics = NULL,
                             error = cbind(z, error = conditionMessage(e))))
}
chunks <- split(seq_len(nrow(grid)), ceiling(seq_len(nrow(grid))/cfg$chunk))
for (j in seq_along(chunks)) {
  path <- file.path(checkpoint, sprintf("chunk_%04d.rds", j))
  if (file.exists(path) && cfg$mode == "production") next
  values <- parallel::mclapply(chunks[[j]], evaluate,
                               mc.cores = as.integer(cfg$cores), mc.set.seed = FALSE)
  saveRDS(values, path)
  cat(format(Sys.time()), "completed", max(chunks[[j]]), "of", nrow(grid), "datasets\n")
  flush.console()
}
jobs <- unlist(lapply(seq_along(chunks), function(j) {
  readRDS(file.path(checkpoint, sprintf("chunk_%04d.rds", j)))
}), recursive = FALSE)
raw <- do.call(rbind, lapply(jobs, "[[", "estimates"))
diagnostics <- do.call(rbind, lapply(jobs, "[[", "diagnostics"))
errors <- do.call(rbind, lapply(jobs, "[[", "error"))
if (is.null(raw)) stop("Every simulation job failed.")
write.csv(raw, file.path(out_dir, "raw.csv"), row.names = FALSE)
write.csv(diagnostics, file.path(out_dir, "solver_diagnostics.csv"), row.names = FALSE)
if (!is.null(errors)) write.csv(errors, file.path(out_dir, "errors.csv"), row.names = FALSE)
summary <- do.call(rbind, lapply(split(raw, list(raw$n, raw$share, raw$design, raw$estimator),
                                      drop = TRUE), function(z) {
  data.frame(n = z$n[1], share = z$share[1], design = z$design[1],
             estimator = z$estimator[1], replications = nrow(z),
             bias = mean(z$estimate - z$true_ate),
             esd = sd(z$estimate), rmse = sqrt(mean((z$estimate - z$true_ate)^2)),
             coverage = mean(z$ci_lower <= z$true_ate & z$true_ate <= z$ci_upper),
             width = mean(z$ci_upper - z$ci_lower),
             mean_control_n = mean(z$n_control), mean_treated_n = mean(z$n_treated),
             coverage_mcse = sqrt(mean(z$ci_lower <= z$true_ate & z$true_ate <= z$ci_upper) *
               (1 - mean(z$ci_lower <= z$true_ate & z$true_ate <= z$ci_upper)) / nrow(z)),
             convergence_rate = mean(z$converged),
             coverage_with_convergence = mean(z$converged & z$ci_lower <= z$true_ate &
                                               z$true_ate <= z$ci_upper))
}))
write.csv(summary, file.path(out_dir, "summary.csv"), row.names = FALSE)
cat("Mode:", cfg$mode, "; completed jobs:", sum(vapply(jobs, function(z) is.null(z$error), logical(1))),
    "of", nrow(grid), "\n")
cat("Results:", out_dir, "\n")
