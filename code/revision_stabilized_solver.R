# Versioned extension: the original solver, equation and frozen results stay intact.
source("code/revision_estimators.R")
revision_fit_original <- revision_fit

stabilized_solver_options <- function() {
  list(stages = c(.25, .5, .75, 1), maxit = 80L, polish_maxit = 120L,
       tolerance = 1e-9, initial_damping = 1e-3, maximum_step = .5,
       svd_tolerance = 1e-9, retry_stages = seq(.125, 1, by = .125))
}

stabilized_lm_root <- function(fn, initial, admissible, options, maxit = options$maxit) {
  value <- initial
  f <- fn(value)
  damping <- options$initial_damping
  evaluations <- 1L
  iterations <- 0L
  for (it in seq_len(maxit)) {
    if (!all(is.finite(f)) || sqrt(sum(f^2)) <= options$tolerance) break
    jac <- numDeriv::jacobian(fn, value, method = "simple")
    evaluations <- evaluations + length(value) + 1L
    if (!all(is.finite(jac))) break
    accepted <- FALSE
    for (trial in seq_len(16L)) {
      step <- tryCatch(solve(crossprod(jac) + diag(damping, length(value)),
                            -crossprod(jac, f)), error = function(e) NULL)
      if (is.null(step) || any(!is.finite(step))) {
        damping <- damping * 10
        next
      }
      step <- as.numeric(step)
      norm <- sqrt(sum(step^2))
      if (norm > options$maximum_step) step <- step * options$maximum_step / norm
      candidate <- value + step
      if (!admissible(candidate)) {
        damping <- damping * 10
        next
      }
      proposed <- fn(candidate)
      evaluations <- evaluations + 1L
      if (all(is.finite(proposed)) && sum(proposed^2) < sum(f^2)) {
        value <- candidate
        f <- proposed
        damping <- max(damping / 3, 1e-12)
        accepted <- TRUE
        break
      }
      damping <- damping * 10
    }
    iterations <- it
    if (!accepted) break
  }
  list(root = value, residual = sqrt(sum(f^2)), evaluations = evaluations,
       iterations = iterations)
}

stabilize_revision_fit <- function(legacy, train, formula, pooled, controls,
                                   options = stabilized_solver_options()) {
  legacy$diagnostics$stabilized_attempted <- FALSE
  legacy$diagnostics$stabilized_accepted <- FALSE
  legacy$diagnostics$stabilized_evaluations <- 0L
  legacy$diagnostics$stabilized_iterations <- 0L
  legacy$diagnostics$stabilized_retry <- FALSE
  legacy$diagnostics$original_score_residual <- legacy$diagnostics$score_residual
  if (legacy$diagnostics$method != "plugin" ||
      isTRUE(legacy$diagnostics$converged)) return(legacy)
  legacy$diagnostics$stabilized_attempted <- TRUE
  x <- model.matrix(legacy$rhs, train)[, legacy$columns, drop = FALSE]
  y <- train[[all.vars(formula)[1]]]
  a <- as.integer(train$A)
  group <- if (pooled) rep(0L, nrow(train)) else a
  center <- function(v) v - ave(v, group)
  xc <- apply(x, 2L, center)
  yc <- center(y)
  decomp <- svd(xc)
  keep <- decomp$d > max(decomp$d) * options$svd_tolerance
  if (!any(keep)) return(legacy)
  z <- decomp$u[, keep, drop = FALSE] * sqrt(nrow(train))
  sigma <- max(sd(y), 1e-8)
  initial <- as.numeric(crossprod(z, yc)) / nrow(train) / sigma
  ols_fitted <- y - yc + as.numeric(z %*% (initial * sigma))
  # The transformation is admissible only if it preserves the original mean span.
  original_ols <- as.numeric(x %*% lm.fit(x, y)$coefficients)
  if (max(abs(original_ols - ols_fitted)) > 1e-8 * sigma) return(legacy)
  radius <- controls$root_radius * max(sd(y - ols_fitted), 1e-8)
  admissible <- function(theta) sigma * sqrt(sum((theta - initial)^2)) <= radius
  raw_score <- function(theta, lambda = 1) {
    adapted <- revision_score(z, yc, a, theta * sigma, pooled, controls)
    variance <- vapply(adapted$reference, function(ref) ref$variance, numeric(1))
    variance <- if (pooled) rep(variance, length(a)) else variance[a + 1L]
    gaussian <- z * as.numeric(adapted$residual / variance)
    sigma * colMeans(lambda * adapted$score + (1 - lambda) * gaussian)
  }
  best <- legacy
  evaluations <- iterations <- 0L
  check <- function(theta) {
    fitted <- y - yc + as.numeric(z %*% (theta * sigma))
    beta <- as.numeric(qr.solve(x, fitted))
    # Only the original, untransformed equation determines success.
    checked <- revision_score(x, y, a, beta, pooled, controls)
    residual <- sqrt(sum(colMeans(checked$score)^2))
    local_change <- sqrt(mean((fitted - ols_fitted)^2))
    if (is.finite(residual) && local_change <= radius &&
        residual < best$diagnostics$score_residual) {
      best$beta <<- beta
      best$reference <<- checked$reference
      best$inv <<- checked$inv
      best$diagnostics$score_residual <<- residual
      best$diagnostics$converged <<- residual <= controls$tol
      best$diagnostics$status <<- if (residual <= controls$tol) {
        "score_tolerance"
      } else "stabilized_residual_remaining"
      best$diagnostics$information_condition <<- kappa(checked$info)
      best$diagnostics$stabilized_accepted <<- TRUE
    }
    isTRUE(best$diagnostics$converged)
  }
  continuation <- function(stages) {
    theta <- initial
    for (lambda in stages) {
      solved <- stabilized_lm_root(function(b) raw_score(b, lambda), theta,
                                    admissible, options)
      theta <- solved$root
      evaluations <<- evaluations + solved$evaluations
      iterations <<- iterations + solved$iterations
    }
    check(theta)
  }
  success <- continuation(options$stages)
  if (!success) {
    legacy_theta <- as.numeric(crossprod(z, as.numeric(x %*% legacy$beta) - (y - yc))) /
      nrow(train) / sigma
    if (admissible(legacy_theta)) {
      solved <- stabilized_lm_root(raw_score, legacy_theta, admissible, options,
                                    maxit = options$polish_maxit)
      evaluations <- evaluations + solved$evaluations
      iterations <- iterations + solved$iterations
      success <- check(solved$root)
    }
  }
  if (!success) {
    best$diagnostics$stabilized_retry <- TRUE
    continuation(options$retry_stages)
  }
  best$diagnostics$stabilized_evaluations <- evaluations
  best$diagnostics$stabilized_iterations <- iterations
  best
}

revision_fit <- function(train, formula, method, pooled = FALSE,
                         controls = revision_controls(), start = "ols") {
  legacy <- revision_fit_original(train, formula, method, pooled, controls, start)
  stabilize_revision_fit(legacy, train, formula, pooled, controls)
}
