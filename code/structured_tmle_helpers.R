suppressPackageStartupMessages({
  library(MASS)
})

kernel_scores <- function(e, r, h, score_clip = 8) {
  u <- outer(as.numeric(e), as.numeric(r), "-") / h
  k <- dnorm(u)
  f <- pmax(rowMeans(k) / h, 1e-8)
  fp <- -rowMeans(u * k) / (h^2)
  fpp <- rowMeans((u^2 - 1) * k) / (h^3)
  l1 <- fp / f
  l1 <- pmax(pmin(l1, score_clip), -score_clip)
  l2 <- fpp / f - l1^2
  list(l1 = l1, l2 = l2)
}

score_l1_new <- function(e_new, ref_resid, h, score_clip = 8) {
  score_l1l2_new(e_new, ref_resid, h, score_clip = score_clip)$l1
}

score_l1l2_new <- function(e_new, ref_resid, h, score_clip = 8) {
  u <- outer(as.numeric(e_new), as.numeric(ref_resid), "-") / h
  k <- dnorm(u)
  f <- pmax(rowMeans(k) / h, 1e-8)
  fp <- -rowMeans(u * k) / (h^2)
  fpp <- rowMeans((u^2 - 1) * k) / (h^3)
  l1 <- fp / f
  l1 <- pmax(pmin(l1, score_clip), -score_clip)
  l2 <- fpp / f - l1^2
  list(l1 = l1, l2 = l2)
}

make_contrast_objects <- function(fit_formula, dat, treatment_var = "A") {
  rhs_formula <- stats::delete.response(stats::terms(fit_formula))
  dat1 <- dat
  dat0 <- dat
  dat1[[treatment_var]] <- 1
  dat0[[treatment_var]] <- 0
  x1 <- model.matrix(rhs_formula, data = dat1)
  x0 <- model.matrix(rhs_formula, data = dat0)
  list(
    rhs_formula = rhs_formula,
    x1 = x1,
    x0 = x0,
    g = colMeans(x1 - x0)
  )
}

delta_from_beta <- function(beta, rhs_formula, dat, treatment_var = "A") {
  dat1 <- dat
  dat0 <- dat
  dat1[[treatment_var]] <- 1
  dat0[[treatment_var]] <- 0
  x1 <- model.matrix(rhs_formula, data = dat1)
  x0 <- model.matrix(rhs_formula, data = dat0)
  as.numeric((x1 - x0) %*% beta)
}

standardize_numeric_columns <- function(dat,
                                        variables = NULL,
                                        exclude = c("Y", "A"),
                                        min_unique = 3L) {
  out <- dat
  vars <- if (is.null(variables)) names(out) else intersect(variables, names(out))
  vars <- setdiff(vars, exclude)
  for (v in vars) {
    x <- out[[v]]
    if (!is.numeric(x)) {
      next
    }
    x_ok <- x[is.finite(x)]
    if (length(unique(x_ok)) < min_unique) {
      next
    }
    s <- stats::sd(x_ok)
    if (!is.finite(s) || s <= 0) {
      next
    }
    out[[v]] <- (x - mean(x_ok)) / s
  }
  out
}

structured_result_from_fit <- function(dat,
                                       fit_formula,
                                       beta,
                                       a_inv,
                                       train_resid,
                                       h,
                                       treatment_var = "A",
                                       info_ridge = 1e-6,
                                       score_clip = 8) {
  contrast_obj <- make_contrast_objects(fit_formula, dat, treatment_var = treatment_var)
  rhs_formula <- contrast_obj$rhs_formula
  outcome_var <- all.vars(fit_formula)[1L]
  x <- model.matrix(rhs_formula, data = dat)
  y <- dat[[outcome_var]]
  delta_i <- delta_from_beta(beta, rhs_formula, dat, treatment_var = treatment_var)
  ks <- score_l1l2_new(
    e_new = as.numeric(y - x %*% beta),
    ref_resid = train_resid,
    h = h,
    score_clip = score_clip
  )
  infl <- (x * as.numeric(ks$l1)) %*% t(a_inv)
  estimate <- mean(delta_i)
  eif <- delta_i - estimate + as.numeric(infl %*% contrast_obj$g)
  se <- stats::sd(eif) / sqrt(nrow(dat))
  c(
    estimate = estimate,
    se = se,
    ci_lower = estimate - 1.96 * se,
    ci_upper = estimate + 1.96 * se,
    split_sd = 0
  )
}

fit_kim_plugin_core <- function(dat,
                                fit_formula,
                                maxit = 6L,
                                info_ridge = 1e-6,
                                step_clip = 0.5,
                                min_bandwidth = 0.15,
                                score_clip = 8) {
  fit0 <- lm(fit_formula, data = dat)
  x <- model.matrix(fit0)
  y <- model.response(model.frame(fit0))
  beta <- coef(fit0)
  beta[!is.finite(beta)] <- 0
  beta_init <- beta
  p <- ncol(x)

  for (it in seq_len(maxit)) {
    r <- as.numeric(y - x %*% beta)
    h <- max(1.06 * stats::sd(r) * length(r)^(-1 / 5), min_bandwidth)
    ks <- kernel_scores(r, r, h, score_clip = score_clip)
    u <- crossprod(x, ks$l1)
    j <- -crossprod(x * as.numeric(ks$l2), x) + diag(info_ridge, p)
    step <- tryCatch(solve(j, u), error = function(e) MASS::ginv(j) %*% u)
    step <- pmax(pmin(as.numeric(step), step_clip), -step_clip)
    beta_new <- as.numeric(beta - step)
    names(beta_new) <- colnames(x)
    if (!all(is.finite(beta_new)) || max(abs(beta_new)) > 50) {
      beta <- beta_init
      break
    }
    if (max(abs(beta_new - beta)) < 1e-6) {
      beta <- beta_new
      break
    }
    beta <- beta_new
  }

  r <- as.numeric(y - x %*% beta)
  h <- max(1.06 * stats::sd(r) * length(r)^(-1 / 5), min_bandwidth)
  ks <- kernel_scores(r, r, h, score_clip = score_clip)
  ahat <- crossprod(x * as.numeric(ks$l2), x) / nrow(x) + diag(info_ridge, ncol(x))
  a_inv <- tryCatch(solve(ahat), error = function(e) MASS::ginv(ahat))

  list(
    beta = beta,
    a_inv = a_inv,
    train_resid = r,
    h = h
  )
}

fit_tmle_core <- function(dat,
                          fit_formula,
                          treatment_var = "A",
                          maxit = 10L,
                          info_ridge = 1e-6,
                          step_clip = 1,
                          min_bandwidth = 0.15,
                          score_clip = 8,
                          tol = 1e-6) {
  fit0 <- lm(fit_formula, data = dat)
  x <- model.matrix(fit0)
  y <- model.response(model.frame(fit0))
  beta_init <- coef(fit0)
  beta_init[!is.finite(beta_init)] <- 0
  p <- ncol(x)

  r0 <- as.numeric(y - x %*% beta_init)
  h0 <- max(1.06 * stats::sd(r0) * length(r0)^(-1 / 5), min_bandwidth)
  ks0 <- kernel_scores(r0, r0, h0, score_clip = score_clip)
  ahat0 <- crossprod(x * as.numeric(ks0$l2), x) / nrow(x) + diag(info_ridge, p)
  a_inv0 <- tryCatch(solve(ahat0), error = function(e) MASS::ginv(ahat0))

  contrast_obj <- make_contrast_objects(fit_formula, dat, treatment_var = treatment_var)
  direction <- as.numeric(a_inv0 %*% contrast_obj$g)
  z <- as.numeric(x %*% direction)

  epsilon <- 0
  for (it in seq_len(maxit)) {
    beta_curr <- as.numeric(beta_init + epsilon * direction)
    r <- as.numeric(y - x %*% beta_curr)
    h <- max(1.06 * stats::sd(r) * length(r)^(-1 / 5), min_bandwidth)
    ks <- kernel_scores(r, r, h, score_clip = score_clip)
    phi <- mean(z * as.numeric(ks$l1))
    if (!is.finite(phi) || abs(phi) < tol) {
      break
    }
    phi_prime <- -mean((z^2) * as.numeric(ks$l2))
    if (!is.finite(phi_prime) || abs(phi_prime) < 1e-8) {
      break
    }
    step <- phi / phi_prime
    step <- pmax(pmin(step, step_clip), -step_clip)
    epsilon_new <- epsilon - step
    if (!is.finite(epsilon_new)) {
      break
    }
    if (abs(epsilon_new - epsilon) < tol) {
      epsilon <- epsilon_new
      break
    }
    epsilon <- epsilon_new
  }

  beta <- as.numeric(beta_init + epsilon * direction)
  names(beta) <- colnames(x)
  r <- as.numeric(y - x %*% beta)
  h <- max(1.06 * stats::sd(r) * length(r)^(-1 / 5), min_bandwidth)
  ks <- kernel_scores(r, r, h, score_clip = score_clip)
  ahat <- crossprod(x * as.numeric(ks$l2), x) / nrow(x) + diag(info_ridge, p)
  a_inv <- tryCatch(solve(ahat), error = function(e) MASS::ginv(ahat))

  list(
    beta = beta,
    a_inv = a_inv,
    train_resid = r,
    h = h,
    epsilon = epsilon,
    direction = direction
  )
}

fit_kim_plugin_rcf <- function(dat,
                               fit_formula,
                               treatment_var = "A",
                               split_reps = 20L,
                               folds = 5L,
                               maxit = 6L,
                               info_ridge = 1e-6,
                               step_clip = 0.5,
                               min_bandwidth = 0.15,
                               score_clip = 8,
                               seed = 1L) {
  set.seed(seed)
  n <- nrow(dat)
  contrast_obj <- make_contrast_objects(fit_formula, dat, treatment_var = treatment_var)
  g_full <- contrast_obj$g
  split_est <- numeric(split_reps)
  split_var <- numeric(split_reps)

  for (b in seq_len(split_reps)) {
    fold_id <- sample(rep(seq_len(folds), length.out = n))
    delta_all <- numeric(n)
    infl_all <- matrix(NA_real_, nrow = n, ncol = length(g_full))
    colnames(infl_all) <- names(g_full)

    for (k in seq_len(folds)) {
      test_idx <- which(fold_id == k)
      train_idx <- which(fold_id != k)
      train <- dat[train_idx, , drop = FALSE]
      test <- dat[test_idx, , drop = FALSE]
      fit <- fit_kim_plugin_core(
        dat = train,
        fit_formula = fit_formula,
        maxit = maxit,
        info_ridge = info_ridge,
        step_clip = step_clip,
        min_bandwidth = min_bandwidth,
        score_clip = score_clip
      )

      delta_all[test_idx] <- delta_from_beta(
        beta = fit$beta,
        rhs_formula = contrast_obj$rhs_formula,
        dat = test,
        treatment_var = treatment_var
      )

      x_test <- model.matrix(contrast_obj$rhs_formula, data = test)
      y_test <- test[[all.vars(fit_formula)[1L]]]
      e_test <- as.numeric(y_test - x_test %*% fit$beta)
      l1_test <- score_l1_new(e_test, fit$train_resid, fit$h, score_clip = score_clip)
      infl_all[test_idx, ] <- (x_test * as.numeric(l1_test)) %*% t(fit$a_inv)
    }

    split_est[b] <- mean(delta_all)
    eif <- delta_all - split_est[b] + as.numeric(infl_all %*% g_full)
    split_var[b] <- mean(eif^2) / n
  }

  estimate <- mean(split_est)
  se <- sqrt(mean(split_var) + stats::var(split_est))
  c(
    estimate = estimate,
    se = se,
    ci_lower = estimate - 1.96 * se,
    ci_upper = estimate + 1.96 * se,
    split_sd = stats::sd(split_est)
  )
}

fit_tmle_rcf <- function(dat,
                         fit_formula,
                         treatment_var = "A",
                         split_reps = 20L,
                         folds = 5L,
                         maxit = 10L,
                         info_ridge = 1e-6,
                         step_clip = 1,
                         min_bandwidth = 0.15,
                         score_clip = 8,
                         seed = 1L) {
  set.seed(seed)
  n <- nrow(dat)
  contrast_obj <- make_contrast_objects(fit_formula, dat, treatment_var = treatment_var)
  g_full <- contrast_obj$g
  split_est <- numeric(split_reps)
  split_var <- numeric(split_reps)

  for (b in seq_len(split_reps)) {
    fold_id <- sample(rep(seq_len(folds), length.out = n))
    delta_all <- numeric(n)
    infl_all <- matrix(NA_real_, nrow = n, ncol = length(g_full))
    colnames(infl_all) <- names(g_full)

    for (k in seq_len(folds)) {
      test_idx <- which(fold_id == k)
      train_idx <- which(fold_id != k)
      train <- dat[train_idx, , drop = FALSE]
      test <- dat[test_idx, , drop = FALSE]
      fit <- fit_tmle_core(
        dat = train,
        fit_formula = fit_formula,
        treatment_var = treatment_var,
        maxit = maxit,
        info_ridge = info_ridge,
        step_clip = step_clip,
        min_bandwidth = min_bandwidth,
        score_clip = score_clip
      )

      delta_all[test_idx] <- delta_from_beta(
        beta = fit$beta,
        rhs_formula = contrast_obj$rhs_formula,
        dat = test,
        treatment_var = treatment_var
      )

      x_test <- model.matrix(contrast_obj$rhs_formula, data = test)
      y_test <- test[[all.vars(fit_formula)[1L]]]
      e_test <- as.numeric(y_test - x_test %*% fit$beta)
      l1_test <- score_l1_new(e_test, fit$train_resid, fit$h, score_clip = score_clip)
      infl_all[test_idx, ] <- (x_test * as.numeric(l1_test)) %*% t(fit$a_inv)
    }

    split_est[b] <- mean(delta_all)
    eif <- delta_all - split_est[b] + as.numeric(infl_all %*% g_full)
    split_var[b] <- mean(eif^2) / n
  }

  estimate <- mean(split_est)
  se <- sqrt(mean(split_var) + stats::var(split_est))
  c(
    estimate = estimate,
    se = se,
    ci_lower = estimate - 1.96 * se,
    ci_upper = estimate + 1.96 * se,
    split_sd = stats::sd(split_est)
  )
}

fit_kim_plugin_fullsample <- function(dat,
                                      fit_formula,
                                      treatment_var = "A",
                                      maxit = 6L,
                                      info_ridge = 1e-6,
                                      step_clip = 0.5,
                                      min_bandwidth = 0.15,
                                      score_clip = 8) {
  fit <- fit_kim_plugin_core(
    dat = dat,
    fit_formula = fit_formula,
    maxit = maxit,
    info_ridge = info_ridge,
    step_clip = step_clip,
    min_bandwidth = min_bandwidth,
    score_clip = score_clip
  )
  structured_result_from_fit(
    dat = dat,
    fit_formula = fit_formula,
    beta = fit$beta,
    a_inv = fit$a_inv,
    train_resid = fit$train_resid,
    h = fit$h,
    treatment_var = treatment_var,
    info_ridge = info_ridge,
    score_clip = score_clip
  )
}

fit_tmle_fullsample <- function(dat,
                                fit_formula,
                                treatment_var = "A",
                                maxit = 10L,
                                info_ridge = 1e-6,
                                step_clip = 1,
                                min_bandwidth = 0.15,
                                score_clip = 8) {
  fit <- fit_tmle_core(
    dat = dat,
    fit_formula = fit_formula,
    treatment_var = treatment_var,
    maxit = maxit,
    info_ridge = info_ridge,
    step_clip = step_clip,
    min_bandwidth = min_bandwidth,
    score_clip = score_clip
  )
  structured_result_from_fit(
    dat = dat,
    fit_formula = fit_formula,
    beta = fit$beta,
    a_inv = fit$a_inv,
    train_resid = fit$train_resid,
    h = fit$h,
    treatment_var = treatment_var,
    info_ridge = info_ridge,
    score_clip = score_clip
  )
}

arm_error_score_components <- function(x,
                                       y,
                                       a,
                                       beta,
                                       reference = NULL,
                                       bandwidth_floor = 0.15,
                                       score_clip = 8,
                                       variance_floor = 1e-8) {
  a <- as.integer(as.character(a))
  if (!all(a %in% c(0L, 1L))) {
    stop("The treatment variable must be coded 0/1.")
  }
  resid <- as.numeric(y - x %*% beta)
  score <- matrix(0, nrow = nrow(x), ncol = ncol(x))
  colnames(score) <- colnames(x)
  arm <- vector("list", 2L)

  for (aval in 0:1) {
    idx <- which(a == aval)
    if (length(idx) < 5L) {
      stop("Each treatment arm must contain at least five observations.")
    }

    if (is.null(reference)) {
      ref_resid <- resid[idx]
      qbar <- colMeans(x[idx, , drop = FALSE])
      variance <- max(stats::var(ref_resid), variance_floor)
      resid_sd <- sqrt(variance)
      h <- max(
        1.06 * resid_sd * length(ref_resid)^(-1 / 5),
        bandwidth_floor * resid_sd,
        sqrt(variance_floor)
      )
    } else {
      ref_arm <- reference[[aval + 1L]]
      ref_resid <- ref_arm$resid
      qbar <- ref_arm$qbar
      variance <- ref_arm$variance
      resid_sd <- sqrt(variance)
      h <- ref_arm$h
    }

    clip_abs <- score_clip / max(resid_sd, sqrt(variance_floor))
    l1 <- score_l1_new(
      e_new = resid[idx],
      ref_resid = ref_resid,
      h = h,
      score_clip = clip_abs
    )
    centered_q <- sweep(x[idx, , drop = FALSE], 2L, qbar, "-")
    score[idx, ] <- -centered_q * as.numeric(l1) +
      outer(resid[idx] / variance, qbar)

    arm[[aval + 1L]] <- list(
      resid = ref_resid,
      qbar = qbar,
      variance = variance,
      h = h
    )
  }

  list(score = score, resid = resid, arm = arm)
}

regularized_information <- function(score, info_ridge = 1e-6) {
  info <- crossprod(score) / nrow(score)
  ridge_scale <- mean(diag(info))
  if (!is.finite(ridge_scale) || ridge_scale <= 0) {
    ridge_scale <- 1
  }
  info <- info + diag(info_ridge * ridge_scale, ncol(info))
  info_inv <- tryCatch(solve(info), error = function(e) MASS::ginv(info))
  list(info = info, info_inv = info_inv)
}

limit_structured_step <- function(step, x, resid, step_clip = 0.5) {
  fitted_step <- as.numeric(x %*% step)
  step_rms <- sqrt(mean(fitted_step^2))
  limit <- step_clip * max(stats::sd(resid), 1e-8)
  if (is.finite(step_rms) && step_rms > limit) {
    step <- step * limit / step_rms
  }
  as.numeric(step)
}

fit_arm_error_plugin_core <- function(dat,
                                      fit_formula,
                                      treatment_var = "A",
                                      maxit = 8L,
                                      info_ridge = 1e-6,
                                      step_clip = 0.5,
                                      bandwidth_floor = 0.15,
                                      score_clip = 8,
                                      tol = 1e-6) {
  fit0 <- lm(fit_formula, data = dat)
  x <- model.matrix(fit0)
  y <- model.response(model.frame(fit0))
  a <- dat[[treatment_var]]
  beta <- coef(fit0)
  beta[!is.finite(beta)] <- 0

  for (it in seq_len(maxit)) {
    comp <- arm_error_score_components(
      x = x, y = y, a = a, beta = beta,
      bandwidth_floor = bandwidth_floor,
      score_clip = score_clip
    )
    info_obj <- regularized_information(comp$score, info_ridge = info_ridge)
    step <- as.numeric(info_obj$info_inv %*% colMeans(comp$score))
    step <- limit_structured_step(step, x, comp$resid, step_clip = step_clip)
    beta_new <- as.numeric(beta + step)
    names(beta_new) <- colnames(x)
    if (!all(is.finite(beta_new))) {
      break
    }
    beta <- beta_new
    if (sqrt(mean(as.numeric(x %*% step)^2)) < tol * max(stats::sd(comp$resid), 1)) {
      break
    }
  }

  comp <- arm_error_score_components(
    x = x, y = y, a = a, beta = beta,
    bandwidth_floor = bandwidth_floor,
    score_clip = score_clip
  )
  info_obj <- regularized_information(comp$score, info_ridge = info_ridge)
  list(
    beta = beta,
    info_inv = info_obj$info_inv,
    arm = comp$arm,
    score_mean = colMeans(comp$score)
  )
}

fit_arm_error_tmle_core <- function(dat,
                                    fit_formula,
                                    treatment_var = "A",
                                    maxit = 10L,
                                    info_ridge = 1e-6,
                                    step_clip = 0.5,
                                    bandwidth_floor = 0.15,
                                    score_clip = 8,
                                    tol = 1e-6) {
  fit0 <- lm(fit_formula, data = dat)
  x <- model.matrix(fit0)
  y <- model.response(model.frame(fit0))
  a <- dat[[treatment_var]]
  beta_init <- coef(fit0)
  beta_init[!is.finite(beta_init)] <- 0
  contrast_obj <- make_contrast_objects(fit_formula, dat, treatment_var = treatment_var)

  comp0 <- arm_error_score_components(
    x = x, y = y, a = a, beta = beta_init,
    bandwidth_floor = bandwidth_floor,
    score_clip = score_clip
  )
  info0 <- regularized_information(comp0$score, info_ridge = info_ridge)
  direction <- as.numeric(info0$info_inv %*% contrast_obj$g)
  direction_rms <- sqrt(mean(as.numeric(x %*% direction)^2))
  if (!is.finite(direction_rms) || direction_rms < 1e-10) {
    direction_rms <- 1
  }
  direction <- direction / direction_rms

  epsilon <- 0
  beta <- beta_init
  for (it in seq_len(maxit)) {
    comp <- arm_error_score_components(
      x = x, y = y, a = a, beta = beta,
      bandwidth_floor = bandwidth_floor,
      score_clip = score_clip
    )
    info_obj <- regularized_information(comp$score, info_ridge = info_ridge)
    phi <- mean(as.numeric(comp$score %*% direction))
    curvature <- drop(t(direction) %*% info_obj$info %*% direction)
    if (!is.finite(phi) || !is.finite(curvature) || curvature < 1e-10 ||
        abs(phi) < tol) {
      break
    }
    epsilon_step <- phi / curvature
    epsilon_limit <- step_clip * max(stats::sd(comp$resid), 1e-8)
    epsilon_step <- pmax(pmin(epsilon_step, epsilon_limit), -epsilon_limit)
    epsilon <- epsilon + epsilon_step
    beta <- as.numeric(beta_init + epsilon * direction)
    names(beta) <- colnames(x)
    if (abs(epsilon_step) < tol * max(stats::sd(comp$resid), 1)) {
      break
    }
  }

  comp <- arm_error_score_components(
    x = x, y = y, a = a, beta = beta,
    bandwidth_floor = bandwidth_floor,
    score_clip = score_clip
  )
  info_obj <- regularized_information(comp$score, info_ridge = info_ridge)
  list(
    beta = beta,
    info_inv = info_obj$info_inv,
    arm = comp$arm,
    epsilon = epsilon,
    direction = direction,
    targeted_score_mean = mean(as.numeric(comp$score %*% direction))
  )
}

fit_arm_error_rcf <- function(dat,
                              fit_formula,
                              treatment_var = "A",
                              estimator = c("tmle", "plugin"),
                              split_reps = 20L,
                              folds = 5L,
                              maxit = 10L,
                              info_ridge = 1e-6,
                              step_clip = 0.5,
                              bandwidth_floor = 0.15,
                              score_clip = 8,
                              seed = 1L) {
  estimator <- match.arg(estimator)
  set.seed(seed)
  n <- nrow(dat)
  contrast_obj <- make_contrast_objects(fit_formula, dat, treatment_var = treatment_var)
  g_full <- contrast_obj$g
  split_est <- numeric(split_reps)
  split_var <- numeric(split_reps)

  for (b in seq_len(split_reps)) {
    fold_id <- sample(rep(seq_len(folds), length.out = n))
    delta_all <- numeric(n)
    infl_all <- matrix(NA_real_, nrow = n, ncol = length(g_full))

    for (k in seq_len(folds)) {
      test_idx <- which(fold_id == k)
      train_idx <- which(fold_id != k)
      train <- dat[train_idx, , drop = FALSE]
      test <- dat[test_idx, , drop = FALSE]
      fit_fun <- if (estimator == "tmle") fit_arm_error_tmle_core else fit_arm_error_plugin_core
      fit <- fit_fun(
        dat = train,
        fit_formula = fit_formula,
        treatment_var = treatment_var,
        maxit = maxit,
        info_ridge = info_ridge,
        step_clip = step_clip,
        bandwidth_floor = bandwidth_floor,
        score_clip = score_clip
      )

      delta_all[test_idx] <- delta_from_beta(
        beta = fit$beta,
        rhs_formula = contrast_obj$rhs_formula,
        dat = test,
        treatment_var = treatment_var
      )
      x_test <- model.matrix(contrast_obj$rhs_formula, data = test)
      y_test <- test[[all.vars(fit_formula)[1L]]]
      score_test <- arm_error_score_components(
        x = x_test,
        y = y_test,
        a = test[[treatment_var]],
        beta = fit$beta,
        reference = fit$arm,
        bandwidth_floor = bandwidth_floor,
        score_clip = score_clip
      )$score
      infl_all[test_idx, ] <- score_test %*% t(fit$info_inv)
    }

    split_est[b] <- mean(delta_all)
    eif <- delta_all - split_est[b] + as.numeric(infl_all %*% g_full)
    split_var[b] <- mean(eif^2) / n
  }

  estimate <- mean(split_est)
  se <- sqrt(mean(split_var) + stats::var(split_est))
  c(
    estimate = estimate,
    se = se,
    ci_lower = estimate - 1.96 * se,
    ci_upper = estimate + 1.96 * se,
    split_sd = stats::sd(split_est)
  )
}

fit_arm_error_tmle_rcf <- function(...) {
  fit_arm_error_rcf(..., estimator = "tmle")
}

fit_arm_error_plugin_rcf <- function(...) {
  fit_arm_error_rcf(..., estimator = "plugin")
}

arm_error_result_from_fit <- function(dat,
                                      fit_formula,
                                      fit,
                                      treatment_var = "A",
                                      bandwidth_floor = 0.15,
                                      score_clip = 8) {
  contrast_obj <- make_contrast_objects(fit_formula, dat, treatment_var = treatment_var)
  x <- model.matrix(contrast_obj$rhs_formula, data = dat)
  y <- dat[[all.vars(fit_formula)[1L]]]
  score <- arm_error_score_components(
    x = x,
    y = y,
    a = dat[[treatment_var]],
    beta = fit$beta,
    reference = fit$arm,
    bandwidth_floor = bandwidth_floor,
    score_clip = score_clip
  )$score
  delta_i <- delta_from_beta(
    fit$beta, contrast_obj$rhs_formula, dat,
    treatment_var = treatment_var
  )
  estimate <- mean(delta_i)
  beta_if <- score %*% t(fit$info_inv)
  eif <- delta_i - estimate + as.numeric(beta_if %*% contrast_obj$g)
  se <- stats::sd(eif) / sqrt(nrow(dat))
  c(
    estimate = estimate,
    se = se,
    ci_lower = estimate - 1.96 * se,
    ci_upper = estimate + 1.96 * se,
    split_sd = 0
  )
}

fit_arm_error_tmle_fullsample <- function(dat,
                                          fit_formula,
                                          treatment_var = "A",
                                          ...) {
  fit <- fit_arm_error_tmle_core(
    dat = dat,
    fit_formula = fit_formula,
    treatment_var = treatment_var,
    ...
  )
  arm_error_result_from_fit(
    dat = dat,
    fit_formula = fit_formula,
    fit = fit,
    treatment_var = treatment_var
  )
}

fit_arm_error_plugin_fullsample <- function(dat,
                                            fit_formula,
                                            treatment_var = "A",
                                            ...) {
  fit <- fit_arm_error_plugin_core(
    dat = dat,
    fit_formula = fit_formula,
    treatment_var = treatment_var,
    ...
  )
  arm_error_result_from_fit(
    dat = dat,
    fit_formula = fit_formula,
    fit = fit,
    treatment_var = treatment_var
  )
}

fit_proposed_core <- fit_arm_error_tmle_core
fit_proposed_rcf <- fit_arm_error_tmle_rcf
fit_proposed_fullsample <- fit_arm_error_tmle_fullsample

fit_aipw_rcf <- function(dat,
                         ps_formula,
                         wm_formula,
                         treatment_var = "A",
                         outcome_var = "Y",
                         split_reps = 20L,
                         folds = 5L,
                         truncation = c(0.02, 0.98),
                         seed = 1L) {
  set.seed(seed)
  n <- nrow(dat)
  split_est <- numeric(split_reps)
  split_var <- numeric(split_reps)

  for (b in seq_len(split_reps)) {
    fold_id <- sample(rep(seq_len(folds), length.out = n))
    pseudo <- numeric(n)

    for (k in seq_len(folds)) {
      test_idx <- which(fold_id == k)
      train_idx <- which(fold_id != k)
      train <- dat[train_idx, , drop = FALSE]
      test <- dat[test_idx, , drop = FALSE]

      if (sum(train[[treatment_var]] == 1) < 10L || sum(train[[treatment_var]] == 0) < 10L) {
        return(c(estimate = NA_real_, se = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, split_sd = NA_real_))
      }

      ps_fit <- glm(ps_formula, data = train, family = binomial())
      e_hat <- predict(ps_fit, newdata = test, type = "response")
      e_hat <- pmin(pmax(e_hat, truncation[1L]), truncation[2L])

      mu1_fit <- lm(wm_formula, data = train[train[[treatment_var]] == 1, , drop = FALSE])
      mu0_fit <- lm(wm_formula, data = train[train[[treatment_var]] == 0, , drop = FALSE])
      mu1_hat <- predict(mu1_fit, newdata = test)
      mu0_hat <- predict(mu0_fit, newdata = test)

      a_test <- test[[treatment_var]]
      y_test <- test[[outcome_var]]
      pseudo[test_idx] <- mu1_hat - mu0_hat +
        a_test * (y_test - mu1_hat) / e_hat -
        (1 - a_test) * (y_test - mu0_hat) / (1 - e_hat)
    }

    split_est[b] <- mean(pseudo)
    split_var[b] <- stats::var(pseudo) / n
  }

  estimate <- mean(split_est)
  se <- sqrt(mean(split_var) + stats::var(split_est))
  c(
    estimate = estimate,
    se = se,
    ci_lower = estimate - 1.96 * se,
    ci_upper = estimate + 1.96 * se,
    split_sd = stats::sd(split_est)
  )
}

fit_aipw_fullsample <- function(dat,
                                ps_formula,
                                wm_formula,
                                treatment_var = "A",
                                outcome_var = "Y",
                                truncation = c(0.02, 0.98)) {
  ps_fit <- glm(ps_formula, data = dat, family = binomial())
  e_hat <- predict(ps_fit, type = "response")
  e_hat <- pmin(pmax(e_hat, truncation[1L]), truncation[2L])

  mu1_fit <- lm(wm_formula, data = dat[dat[[treatment_var]] == 1, , drop = FALSE])
  mu0_fit <- lm(wm_formula, data = dat[dat[[treatment_var]] == 0, , drop = FALSE])
  mu1_hat <- predict(mu1_fit, newdata = dat)
  mu0_hat <- predict(mu0_fit, newdata = dat)

  a <- dat[[treatment_var]]
  y <- dat[[outcome_var]]
  pseudo <- mu1_hat - mu0_hat +
    a * (y - mu1_hat) / e_hat -
    (1 - a) * (y - mu0_hat) / (1 - e_hat)

  estimate <- mean(pseudo)
  se <- stats::sd(pseudo) / sqrt(nrow(dat))
  c(
    estimate = estimate,
    se = se,
    ci_lower = estimate - 1.96 * se,
    ci_upper = estimate + 1.96 * se,
    split_sd = 0
  )
}

fit_entropy_balance_fullsample <- function(dat,
                                           ps_formula,
                                           treatment_var = "A",
                                           outcome_var = "Y") {
  if (!requireNamespace("WeightIt", quietly = TRUE)) {
    return(c(estimate = NA_real_, se = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, split_sd = NA_real_))
  }

  w_out <- WeightIt::weightit(
    formula = ps_formula,
    data = dat,
    method = "ebal",
    estimand = "ATE"
  )

  fit <- WeightIt::lm_weightit(
    formula = stats::as.formula(sprintf("%s ~ %s", outcome_var, treatment_var)),
    data = dat,
    weightit = w_out
  )

  coef_tab <- summary(fit)$coefficients
  est <- as.numeric(coef_tab[treatment_var, "Estimate"])
  se <- as.numeric(coef_tab[treatment_var, "Std. Error"])
  c(
    estimate = est,
    se = se,
    ci_lower = est - 1.96 * se,
    ci_upper = est + 1.96 * se,
    split_sd = 0
  )
}

fit_dml_irm_repeated <- function(dat,
                                 confounders,
                                 treatment_var = "A",
                                 outcome_var = "Y",
                                 runs = 3L,
                                 n_folds = 5L) {
  if (runs < 1L ||
      !requireNamespace("DoubleML", quietly = TRUE) ||
      !requireNamespace("mlr3", quietly = TRUE) ||
      !requireNamespace("mlr3learners", quietly = TRUE)) {
    return(c(estimate = NA_real_, se = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, split_sd = NA_real_))
  }

  if (requireNamespace("lgr", quietly = TRUE)) {
    lgr::get_logger("mlr3")$set_threshold("warn")
  }

  x <- stats::model.matrix(~ . - 1, data = dat[confounders])
  dml_dat <- data.frame(
    Y = as.numeric(dat[[outcome_var]]),
    A = as.numeric(dat[[treatment_var]]),
    x,
    check.names = FALSE
  )

  dml_data <- DoubleML::DoubleMLData$new(
    data = dml_dat,
    y_col = "Y",
    d_cols = "A",
    x_cols = setdiff(colnames(dml_dat), c("Y", "A"))
  )

  ml_g <- mlr3::lrn("regr.cv_glmnet", s = "lambda.min")
  ml_m <- mlr3::lrn("classif.cv_glmnet", s = "lambda.min", predict_type = "prob")

  fit <- DoubleML::DoubleMLIRM$new(
    data = dml_data,
    ml_g = ml_g,
    ml_m = ml_m,
    n_folds = n_folds,
    n_rep = runs,
    score = "ATE"
  )
  fit$fit()

  rep_coefs <- as.numeric(fit$all_coef)
  est <- as.numeric(fit$coef)
  se <- as.numeric(fit$se)
  c(
    estimate = est,
    se = se,
    ci_lower = est - 1.96 * se,
    ci_upper = est + 1.96 * se,
    split_sd = if (length(rep_coefs) > 1L) stats::sd(rep_coefs) else 0
  )
}

fit_hal_dr_fullsample <- function(dat,
                                  confounders,
                                  treatment_var = "A",
                                  outcome_var = "Y",
                                  truncation = c(0.02, 0.98),
                                  max_degree = 1L,
                                  num_knots = 10L,
                                  smoothness_orders = 1L) {
  if (!requireNamespace("hal9001", quietly = TRUE)) {
    return(c(estimate = NA_real_, se = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, split_sd = NA_real_))
  }

  x <- stats::model.matrix(~ . - 1, data = dat[confounders])
  a <- as.numeric(dat[[treatment_var]])
  y <- as.numeric(dat[[outcome_var]])
  fit_control <- list(cv_select = TRUE, use_min = TRUE)

  ps_fit <- hal9001::fit_hal(
    X = x,
    Y = a,
    family = "binomial",
    max_degree = max_degree,
    num_knots = num_knots,
    smoothness_orders = smoothness_orders,
    fit_control = fit_control
  )
  e_hat <- stats::predict(ps_fit, new_data = x, type = "response")
  e_hat <- pmin(pmax(e_hat, truncation[1L]), truncation[2L])

  mu1_fit <- hal9001::fit_hal(
    X = x[a == 1, , drop = FALSE],
    Y = y[a == 1],
    family = "gaussian",
    max_degree = max_degree,
    num_knots = num_knots,
    smoothness_orders = smoothness_orders,
    fit_control = fit_control
  )
  mu0_fit <- hal9001::fit_hal(
    X = x[a == 0, , drop = FALSE],
    Y = y[a == 0],
    family = "gaussian",
    max_degree = max_degree,
    num_knots = num_knots,
    smoothness_orders = smoothness_orders,
    fit_control = fit_control
  )
  mu1_hat <- stats::predict(mu1_fit, new_data = x, type = "response")
  mu0_hat <- stats::predict(mu0_fit, new_data = x, type = "response")

  pseudo <- mu1_hat - mu0_hat +
    a * (y - mu1_hat) / e_hat -
    (1 - a) * (y - mu0_hat) / (1 - e_hat)

  est <- mean(pseudo)
  se <- stats::sd(pseudo) / sqrt(nrow(dat))
  c(
    estimate = est,
    se = se,
    ci_lower = est - 1.96 * se,
    ci_upper = est + 1.96 * se,
    split_sd = 0
  )
}

fit_madr_bootstrap <- function(y,
                               a,
                               U,
                               W = NULL,
                               M = 200L,
                               B = 30L,
                               seed = 1L,
                               cut = 0.95) {
  if (!requireNamespace("madr", quietly = TRUE)) {
    return(c(estimate = NA_real_, se = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, split_sd = NA_real_))
  }

  y <- as.numeric(y)
  a <- as.numeric(a)
  U <- as.matrix(U)
  W_mat <- if (is.null(W)) NULL else as.matrix(W)

  fit_once <- function(idx = NULL) {
    if (is.null(idx)) {
      y_i <- y
      a_i <- a
      U_i <- U
      W_i <- W_mat
    } else {
      y_i <- y[idx]
      a_i <- a[idx]
      U_i <- U[idx, , drop = FALSE]
      W_i <- if (is.null(W_mat)) NULL else W_mat[idx, , drop = FALSE]
    }
    out <- suppressWarnings(
      madr::madr(
        Y = y_i,
        X = a_i,
        U = U_i,
        W = W_i,
        M = M,
        cut = cut
      )
    )
    as.numeric(out$madr)
  }

  set.seed(seed)
  est <- fit_once()
  boot_est <- numeric(B)
  n <- length(y)
  for (b in seq_len(B)) {
    idx <- sample.int(n, size = n, replace = TRUE)
    boot_est[b] <- fit_once(idx)
  }
  se <- if (B > 1L) stats::sd(boot_est) else abs(boot_est[1L] - est)
  c(
    estimate = est,
    se = se,
    ci_lower = est - 1.96 * se,
    ci_upper = est + 1.96 * se,
    split_sd = 0
  )
}

fit_gam_aipw_fullsample <- function(dat,
                                    ps_formula,
                                    wm_formula,
                                    treatment_var = "A",
                                    outcome_var = "Y",
                                    truncation = c(0.02, 0.98)) {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    return(c(estimate = NA_real_, se = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, split_sd = NA_real_))
  }

  ps_fit <- mgcv::gam(ps_formula, data = dat, family = binomial())
  e_hat <- predict(ps_fit, type = "response")
  e_hat <- pmin(pmax(e_hat, truncation[1L]), truncation[2L])

  mu1_fit <- mgcv::gam(wm_formula, data = dat[dat[[treatment_var]] == 1, , drop = FALSE], method = "REML")
  mu0_fit <- mgcv::gam(wm_formula, data = dat[dat[[treatment_var]] == 0, , drop = FALSE], method = "REML")
  mu1_hat <- predict(mu1_fit, newdata = dat, type = "response")
  mu0_hat <- predict(mu0_fit, newdata = dat, type = "response")

  a <- dat[[treatment_var]]
  y <- dat[[outcome_var]]
  pseudo <- mu1_hat - mu0_hat +
    a * (y - mu1_hat) / e_hat -
    (1 - a) * (y - mu0_hat) / (1 - e_hat)

  estimate <- mean(pseudo)
  se <- stats::sd(pseudo) / sqrt(nrow(dat))
  c(
    estimate = estimate,
    se = se,
    ci_lower = estimate - 1.96 * se,
    ci_upper = estimate + 1.96 * se,
    split_sd = 0
  )
}

fit_nnet_aipw_repeated <- function(dat,
                                   confounders,
                                   treatment_var = "A",
                                   outcome_var = "Y",
                                   runs = 5L,
                                   seed = 1L,
                                   size = 4L,
                                   decay = 1e-3,
                                   maxit = 300L,
                                   truncation = c(0.02, 0.98)) {
  if (runs < 1L || !requireNamespace("nnet", quietly = TRUE)) {
    return(c(estimate = NA_real_, se = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, split_sd = NA_real_))
  }

  x <- as.data.frame(dat[confounders], stringsAsFactors = TRUE)
  x_mm <- stats::model.matrix(~ . - 1, data = x)
  y <- as.numeric(dat[[outcome_var]])
  a <- as.numeric(dat[[treatment_var]])
  est <- matrix(NA_real_, nrow = runs, ncol = 4L)
  colnames(est) <- c("estimate", "se", "ci_lower", "ci_upper")

  safe_predict <- function(fit, newx) {
    pred <- as.numeric(stats::predict(fit, newdata = newx, type = "raw"))
    pred
  }

  for (b in seq_len(runs)) {
    set.seed(seed + b)
    ps_fit <- nnet::nnet(
      x = x_mm,
      y = a,
      size = size,
      decay = decay,
      maxit = maxit,
      linout = FALSE,
      entropy = TRUE,
      trace = FALSE
    )
    e_hat <- safe_predict(ps_fit, x_mm)
    e_hat <- pmin(pmax(e_hat, truncation[1L]), truncation[2L])

    x1 <- x_mm[a == 1, , drop = FALSE]
    y1 <- y[a == 1]
    x0 <- x_mm[a == 0, , drop = FALSE]
    y0 <- y[a == 0]

    set.seed(seed + 100L + b)
    mu1_fit <- nnet::nnet(
      x = x1,
      y = y1,
      size = size,
      decay = decay,
      maxit = maxit,
      linout = TRUE,
      trace = FALSE
    )
    set.seed(seed + 200L + b)
    mu0_fit <- nnet::nnet(
      x = x0,
      y = y0,
      size = size,
      decay = decay,
      maxit = maxit,
      linout = TRUE,
      trace = FALSE
    )

    mu1_hat <- safe_predict(mu1_fit, x_mm)
    mu0_hat <- safe_predict(mu0_fit, x_mm)

    pseudo <- mu1_hat - mu0_hat +
      a * (y - mu1_hat) / e_hat -
      (1 - a) * (y - mu0_hat) / (1 - e_hat)

    estimate <- mean(pseudo)
    se <- stats::sd(pseudo) / sqrt(nrow(dat))
    est[b, ] <- c(
      estimate = estimate,
      se = se,
      ci_lower = estimate - 1.96 * se,
      ci_upper = estimate + 1.96 * se
    )
  }

  c(
    estimate = mean(est[, "estimate"], na.rm = TRUE),
    se = mean(est[, "se"], na.rm = TRUE),
    ci_lower = mean(est[, "estimate"], na.rm = TRUE) - 1.96 * mean(est[, "se"], na.rm = TRUE),
    ci_upper = mean(est[, "estimate"], na.rm = TRUE) + 1.96 * mean(est[, "se"], na.rm = TRUE),
    split_sd = if (runs > 1L) stats::sd(est[, "estimate"], na.rm = TRUE) else 0
  )
}

fit_bart_repeated <- function(dat,
                              confounders,
                              treatment_var = "A",
                              outcome_var = "Y",
                              runs = 10L,
                              seed = 1L,
                              n.samples = 200L,
                              n.burn = 50L) {
  if (runs < 1L || !requireNamespace("bartCause", quietly = TRUE)) {
    return(c(estimate = NA_real_, se = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, split_sd = NA_real_))
  }
  est <- matrix(NA_real_, nrow = runs, ncol = 4L)
  colnames(est) <- c("estimate", "se", "ci_lower", "ci_upper")
  x <- as.data.frame(dat[confounders], stringsAsFactors = TRUE)
  y <- as.numeric(dat[[outcome_var]])
  a <- as.numeric(dat[[treatment_var]])

  for (b in seq_len(runs)) {
      fit <- bartCause::bartc(
      response = y,
      treatment = a,
      confounders = x,
      method.rsp = "bart",
      method.trt = "glm",
      p.scoreAsCovariate = TRUE,
      estimand = "ate",
      verbose = FALSE,
      n.samples = n.samples,
      n.burn = n.burn,
      n.chains = 1L,
      n.threads = 1L,
      seed = seed + b
    )
    s <- summary(fit)$estimates[1L, ]
    est[b, ] <- c(
      estimate = as.numeric(s[["estimate"]]),
      se = as.numeric(s[["sd"]]),
      ci_lower = as.numeric(s[["ci.lower"]]),
      ci_upper = as.numeric(s[["ci.upper"]])
    )
  }

  c(
    estimate = mean(est[, "estimate"], na.rm = TRUE),
    se = mean(est[, "se"], na.rm = TRUE),
    ci_lower = mean(est[, "estimate"], na.rm = TRUE) - 1.96 * mean(est[, "se"], na.rm = TRUE),
    ci_upper = mean(est[, "estimate"], na.rm = TRUE) + 1.96 * mean(est[, "se"], na.rm = TRUE),
    split_sd = if (runs > 1L) stats::sd(est[, "estimate"], na.rm = TRUE) else 0
  )
}

fit_grf_repeated <- function(dat,
                             confounders,
                             treatment_var = "A",
                             outcome_var = "Y",
                             runs = 10L,
                             seed = 1L,
                             num.trees = 800L) {
  if (runs < 1L || !requireNamespace("grf", quietly = TRUE)) {
    return(c(estimate = NA_real_, se = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, split_sd = NA_real_))
  }
  x <- as.matrix(model.matrix(~ . - 1, data = dat[confounders]))
  y <- as.numeric(dat[[outcome_var]])
  a <- as.numeric(dat[[treatment_var]])
  est <- matrix(NA_real_, nrow = runs, ncol = 4L)
  colnames(est) <- c("estimate", "se", "ci_lower", "ci_upper")

  for (b in seq_len(runs)) {
    fit <- grf::causal_forest(
      X = x,
      Y = y,
      W = a,
      num.trees = num.trees,
      num.threads = 1L,
      seed = seed + b
    )
    ate <- grf::average_treatment_effect(fit, target.sample = "all", method = "TMLE")
    est[b, ] <- c(
      estimate = as.numeric(ate[["estimate"]]),
      se = as.numeric(ate[["std.err"]]),
      ci_lower = as.numeric(ate[["estimate"]]) - 1.96 * as.numeric(ate[["std.err"]]),
      ci_upper = as.numeric(ate[["estimate"]]) + 1.96 * as.numeric(ate[["std.err"]])
    )
  }

  c(
    estimate = mean(est[, "estimate"], na.rm = TRUE),
    se = mean(est[, "se"], na.rm = TRUE),
    ci_lower = mean(est[, "estimate"], na.rm = TRUE) - 1.96 * mean(est[, "se"], na.rm = TRUE),
    ci_upper = mean(est[, "estimate"], na.rm = TRUE) + 1.96 * mean(est[, "se"], na.rm = TRUE),
    split_sd = if (runs > 1L) stats::sd(est[, "estimate"], na.rm = TRUE) else 0
  )
}

format_ci <- function(lower, upper, digits = 3) {
  sprintf("$(%.*f,%.*f)$", digits, lower, digits, upper)
}

write_result_table <- function(path, caption, label, results, note) {
  methods <- rownames(results)
  lines <- c(
    "\\begin{table}[t]",
    "\\centering",
    sprintf("\\caption{%s}", caption),
    sprintf("\\label{%s}", label),
    "\\small",
    "\\begin{tabular}{lccccc}",
    "\\toprule",
    "Estimator & ATE & S.E. & 95\\% CI & Width & Split s.d. \\\\",
    "\\midrule"
  )

  for (m in methods) {
    row <- results[m, ]
    width <- row[["ci_upper"]] - row[["ci_lower"]]
    lines <- c(
      lines,
      sprintf(
        "%s & %.3f & %.3f & %s & %.3f & %.3f \\\\",
        m,
        row[["estimate"]],
        row[["se"]],
        format_ci(row[["ci_lower"]], row[["ci_upper"]]),
        width,
        row[["split_sd"]]
      )
    )
  }

  lines <- c(
    lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\par\\medskip",
    sprintf("\\footnotesize %s", note),
    "\\end{table}"
  )
  writeLines(lines, con = path)
}
