# Final stage for unresolved arm-specific plug-ins with group intercepts.
# Source revision_stabilized_solver.R first. No held-out data or ATE enters the search.
norm2 <- function(x) sqrt(sum(x^2))
arm_restart_problem <- function(train, fit, controls, formula) {
  x <- model.matrix(fit$rhs, train)[, fit$columns, drop = FALSE]
  y <- train[[all.vars(formula)[1]]]
  a <- as.integer(train$A)
  group <- split(seq_along(a), a)
  n <- length(y)
  center <- function(x) x - ave(x, a)
  s <- svd(apply(x, 2, center))
  z <- s$u[, s$d > max(s$d) * 1e-9, drop = FALSE] * sqrt(n)
  ols <- lm.fit(x, y)
  r0 <- ols$residuals
  scale <- sd(r0)
  stopifnot(ncol(z) == ncol(x) - 2L, scale > 0)
  start <- drop(crossprod(z, x %*% (fit$beta - ols$coefficients))) / (n * scale)
  admissible <- function(t) norm2(t) <= controls$root_radius
  # Intercepts eliminate the within-arm mean residuals. Work only on slopes.
  score <- function(t) {
    r <- r0 - drop(z %*% t) * scale
    loc <- numeric(n)
    for (i in group) {
      e <- r[i]
      sd_e <- sqrt(max(sum((e - mean(e))^2) / (length(i)-1), controls$variance_floor))
      h <- max(1.06 * sd_e * length(i)^(-1/5), controls$bandwidth_floor * sd_e,
               sqrt(controls$variance_floor))
      den <- revision_gaussian_kde(e, e, h, TRUE)
      cap <- controls$score_clip / sd_e
      loc[i] <- pmax(-cap, pmin(cap, -den[, 2] / pmax(den[, 1], controls$density_floor)))
    }
    drop(crossprod(z, loc)) * scale / n
  }
  # Recompute the complete untransformed score, including both intercepts.
  verify <- function(t) {
    b <- ols$coefficients + drop(qr.solve(x, z %*% t)) * scale
    u <- revision_score(x, y, a, b, FALSE, controls)
    res <- norm2(colMeans(u$score))
    shift <- sqrt(mean((x %*% (b - ols$coefficients))^2)) / scale
    list(beta = b, score = u, residual = res, distance = shift,
         ok = is.finite(res) && res <= controls$tol && shift <= controls$root_radius)
  }
  huber <- function() {
    robust <- MASS::rlm(x, y, maxit = 100L)
    if (!isTRUE(robust$converged)) return(NULL)
    drop(crossprod(z, x %*% (coef(robust) - ols$coefficients))) / (n * scale)
  }
  list(start = start, score = score, verify = verify, admissible = admissible,
       huber = huber)
}

flat_direction <- function(fn, t) {
  steps <- diag(1e-6, length(t))
  jac <- apply(steps, 2L, function(h) (fn(t+h) - fn(t-h)) / 2e-6)
  svd(jac, nu = 0L)$v[, length(t)]
}

retry_arm_plugin <- function(fit, train, formula, controls = revision_controls()) {
  if (fit$diagnostics$method != "plugin" || fit$diagnostics$pooled ||
      isTRUE(fit$diagnostics$converged)) return(fit)
  p <- arm_restart_problem(train, fit, controls, formula)
  initial <- p$verify(p$start)
  stopifnot(abs(initial$residual - fit$diagnostics$score_residual) < 1e-8)
  attempts <- iterations <- evaluations <- 0L
  attempt <- function(q) {
    if (is.null(q) || !all(is.finite(q)) || !p$admissible(q)) return(NULL)
    attempts <<- attempts + 1L
    sol <- stabilized_lm_root(p$score, q, p$admissible,
                              stabilized_solver_options(), maxit = 160L)
    iterations <<- iterations + sol$iterations
    evaluations <<- evaluations + sol$evaluations
    check <- p$verify(sol$root)
    if (check$ok) check else NULL
  }
  result <- attempt(tryCatch(p$huber(), error = function(e) NULL))
  method <- "Huber"
  zero <- numeric(length(p$start))
  if (is.null(result)) {
    method <- "OLS"
    result <- attempt(zero)
  }
  if (is.null(result)) {
    origins <- list(zero, p$start)
    axes <- lapply(origins, function(t) flat_direction(p$score, t))
    for (radius in c(.05, .10, .20, .40)) {
      candidates <- list()
      for (j in seq_along(origins)) for (side in c(-1, 1)) {
        point <- origins[[j]] + side * radius * axes[[j]]
        test <- attempt(point)
        if (!is.null(test)) candidates[[length(candidates) + 1L]] <- test
      }
      if (length(candidates)) {
        # Among roots in the first successful batch, prefer the closest to OLS.
        result <- candidates[[which.min(vapply(candidates, "[[", 0, "distance"))]]
        method <- paste0("weak_direction_", radius)
        break
      }
    }
  }
  fit$retry <- list(attempts = attempts, method = "unresolved", distance = NA_real_,
                    iterations = iterations, evaluations = evaluations)
  if (is.null(result)) return(fit)
  fit$retry$method <- method
  fit$retry$distance <- result$distance
  fit$beta <- as.numeric(result$beta)
  fit$reference <- result$score$reference
  fit$inv <- result$score$inv
  fit$diagnostics$score_residual <- result$residual
  fit$diagnostics$information_condition <- kappa(result$score$info)
  fit$diagnostics$bandwidth_control <- fit$reference[[1]]$h
  fit$diagnostics$bandwidth_treated <- fit$reference[[2]]$h
  fit$diagnostics$converged <- TRUE
  fit$diagnostics$status <- "score_tolerance"
  fit
}
