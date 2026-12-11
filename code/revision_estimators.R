# Run scripts from SP_rev. Original implementations are preserved in code/legacy.
source("code/legacy/structured_tmle_helpers.R")
if (Sys.getenv("REVISION_KDE_R") != "1" &&
    !exists("revision_gaussian_kde", mode = "function")) {
  Rcpp::sourceCpp("code/revision_kde.cpp", cacheDir = "tmp/rcpp", showOutput = FALSE)
}

revision_controls <- function() {
  list(maxit = 12L, tol = 1e-6, info_ridge = 1e-6,
       bandwidth_floor = 0.15, score_clip = 8, step_clip = 0.5,
       density_floor = 1e-8, variance_floor = 1e-8,
       root_fallback = TRUE, root_maxit = 100L, root_radius = 2)
}

revision_score <- function(x, y, a, beta, pooled, controls, reference = NULL) {
  residual <- as.numeric(y - x %*% beta)
  group <- if (pooled) rep(0L, length(a)) else a
  groups <- if (pooled) 0L else 0:1
  score <- matrix(0, nrow(x), ncol(x))
  refs <- vector("list", length(groups))
  for (j in seq_along(groups)) {
    ix <- which(group == groups[j])
    if (length(ix) < 5L) stop("Fewer than five observations in an arm.")
    if (is.null(reference)) {
      r <- residual[ix]
      variance <- max(var(r), controls$variance_floor)
      h <- max(1.06 * sqrt(variance) * length(ix)^(-1/5),
               controls$bandwidth_floor * sqrt(variance),
               sqrt(controls$variance_floor))
      ref <- list(resid = r, variance = variance, h = h,
                  qbar = colMeans(x[ix, , drop = FALSE]))
    } else {
      ref <- reference[[j]]
    }
    if (exists("revision_gaussian_kde", mode = "function") &&
        Sys.getenv("REVISION_KDE_R") != "1") {
      density <- revision_gaussian_kde(residual[ix], ref$resid, ref$h,
                                       symmetric = is.null(reference))
      f <- pmax(density[, 1], controls$density_floor)
      fp <- density[, 2]
    } else {
      u <- outer(residual[ix], ref$resid, "-") / ref$h
      kernel <- dnorm(u)
      f <- pmax(rowMeans(kernel) / ref$h, controls$density_floor)
      fp <- -rowMeans(u * kernel) / ref$h^2
    }
    clip <- controls$score_clip / sqrt(ref$variance)
    l1 <- pmin(pmax(fp / f, -clip), clip)
    score[ix, ] <- -sweep(x[ix, , drop = FALSE], 2, ref$qbar) * l1 +
      outer(residual[ix] / ref$variance, ref$qbar)
    refs[[j]] <- ref
  }
  info <- regularized_information(score, controls$info_ridge)
  list(score = score, residual = residual, reference = refs,
       info = info$info, inv = info$info_inv)
}

revision_fit <- function(train, formula, method, pooled = FALSE,
                         controls = revision_controls(), start = "ols") {
  contrast <- make_contrast_objects(formula, train)
  x_all <- model.matrix(contrast$rhs_formula, train)
  # Exact aliases are removed identically from scores and treatment contrasts.
  qr_x <- qr(x_all)
  columns <- colnames(x_all)[qr_x$pivot[seq_len(qr_x$rank)]]
  x <- x_all[, columns, drop = FALSE]
  y <- train[[all.vars(formula)[1]]]
  a <- as.integer(train$A)
  beta <- as.numeric(lm.fit(x, y)$coefficients)
  cvec <- contrast$g[match(columns, colnames(x_all))]
  if (start == "plugin") {
    beta <- revision_fit(train, formula, "plugin", pooled, controls)$beta
  }
  beta_start <- beta
  comp0 <- revision_score(x, y, a, beta, pooled, controls)
  direction <- as.numeric(comp0$inv %*% cvec)
  rms <- sqrt(mean(as.numeric(x %*% direction)^2))
  if (!is.finite(rms) || rms <= 1e-12) stop("Degenerate ATE direction.")
  direction <- direction / rms
  training_contrast <- function(b) sum(cvec * b)
  beta_os <- beta_start + as.numeric(comp0$inv %*% colMeans(comp0$score))
  first_epsilon <- sum(direction * colMeans(comp0$score)) /
    drop(crossprod(direction, comp0$info %*% direction))
  first_gap <- training_contrast(beta_start + first_epsilon * direction) -
    training_contrast(beta_os)
  epsilon <- 0
  iterations <- 0L
  clipped_steps <- 0L
  fallback <- FALSE
  fallback_iterations <- 0L
  root_evaluations <- 0L
  status <- "iteration_limit"
  if (method == "one_step") {
    beta <- beta_os
    iterations <- 1L
    status <- "one_step"
  } else {
    for (it in seq_len(controls$maxit)) {
      comp <- revision_score(x, y, a, beta, pooled, controls)
      phi <- sum(direction * colMeans(comp$score))
      residual_norm <- if (method == "plugin") {
        sqrt(sum(colMeans(comp$score)^2))
      } else abs(phi)
      if (residual_norm <= controls$tol) {
        status <- "score_tolerance"
        break
      }
      if (method == "plugin") {
        step <- as.numeric(comp$inv %*% colMeans(comp$score))
        limited <- limit_structured_step(step, x, comp$residual, controls$step_clip)
        clipped_steps <- clipped_steps + as.integer(max(abs(limited - step)) > 1e-12)
        beta <- beta + limited
      } else {
        curvature <- drop(crossprod(direction, comp$info %*% direction))
        if (!is.finite(curvature) || curvature <= 1e-12) {
          status <- "invalid_curvature"
          break
        }
        increment <- phi / curvature
        limit <- controls$step_clip * max(sd(comp$residual), 1e-8)
        limited <- min(max(increment, -limit), limit)
        clipped_steps <- clipped_steps + as.integer(abs(increment - limited) > 1e-12)
        epsilon <- epsilon + limited
        beta <- beta_start + epsilon * direction
      }
      iterations <- it
      if (any(!is.finite(beta))) stop("Nonfinite coefficient update.")
    }
  }
  final <- revision_score(x, y, a, beta, pooled, controls)
  residual_size <- function(comp) {
    if (method == "plugin") sqrt(sum(colMeans(comp$score)^2)) else {
      abs(sum(direction * colMeans(comp$score)))
    }
  }
  if (method != "one_step" && isTRUE(controls$root_fallback) &&
      residual_size(final) > controls$tol) {
    fallback <- TRUE
    # Change only the root solver, not the estimating equation or start basin.
    scale_beta <- max(sd(y), 1e-8) / sqrt(colMeans(x^2))
    fn <- function(value) {
      root_evaluations <<- root_evaluations + 1L
      candidate <- if (method == "plugin") value * scale_beta else {
        beta_start + value * direction
      }
      comp <- revision_score(x, y, a, candidate, pooled, controls)
      if (method == "plugin") colMeans(comp$score) * scale_beta else {
        sum(direction * colMeans(comp$score)) * max(sd(y), 1e-8)
      }
    }
    initial <- if (method == "plugin") beta / scale_beta else epsilon
    solved <- tryCatch(suppressWarnings(rootSolve::multiroot(
      f = fn, start = initial, maxiter = controls$root_maxit,
      rtol = 1e-10, atol = 1e-10, ctol = 1e-10)), error = function(e) NULL)
    if (!is.null(solved) && all(is.finite(solved$root))) {
      candidate <- if (method == "plugin") solved$root * scale_beta else {
        beta_start + solved$root * direction
      }
      checked <- revision_score(x, y, a, candidate, pooled, controls)
      local_change <- sqrt(mean(as.numeric(x %*% (candidate - beta_start))^2))
      radius <- controls$root_radius * max(sd(y - x %*% beta_start), 1e-8)
      if (local_change <= radius && residual_size(checked) < residual_size(final)) {
        beta <- candidate
        final <- checked
        if (method != "plugin") epsilon <- as.numeric(solved$root)
      }
      fallback_iterations <- solved$iter
    }
  }
  score_residual <- if (method == "plugin") sqrt(sum(colMeans(final$score)^2)) else {
    abs(sum(direction * colMeans(final$score)))
  }
  if (method != "one_step" && score_residual <= controls$tol) status <- "score_tolerance"
  list(beta = beta, columns = columns, rhs = contrast$rhs_formula,
       reference = final$reference, inv = final$inv,
       diagnostics = data.frame(
         method = method, pooled = pooled, start = start,
         n_train = nrow(train), n_control = sum(a == 0), n_treated = sum(a == 1),
         rank = length(columns), design_columns = ncol(x_all),
         epsilon = if (method == "targeted") epsilon else NA_real_,
         iterations = iterations,
         converged = if (method == "one_step") NA else status == "score_tolerance",
         status = status, clipped_steps = clipped_steps,
         fallback = fallback, fallback_iterations = fallback_iterations,
         root_evaluations = root_evaluations,
         score_residual = score_residual, information_condition = kappa(final$info),
         training_target_firststep_gap = first_gap,
         bandwidth_control = final$reference[[1]]$h,
         bandwidth_treated = if (pooled) NA_real_ else final$reference[[2]]$h))
}

revision_evaluate <- function(fit, test, formula, pooled, controls) {
  cc <- make_contrast_objects(formula, test)
  x_all <- model.matrix(cc$rhs_formula, test)
  ix <- match(fit$columns, colnames(x_all))
  x <- x_all[, ix, drop = FALSE]
  contrast <- (cc$x1 - cc$x0)[, ix, drop = FALSE]
  score <- revision_score(x, test[[all.vars(formula)[1]]], as.integer(test$A),
                          fit$beta, pooled, controls, fit$reference)$score
  cvec <- colMeans(contrast)
  list(delta = as.numeric(contrast %*% fit$beta),
       regression_if = as.numeric(score %*% fit$inv %*% cvec))
}

revision_paired <- function(dat, formula, folds = 5L, repeats = 1L,
                            seed = 20261028L, controls = revision_controls()) {
  set.seed(seed)
  specifications <- data.frame(
    estimator = c("Arm plug-in", "Arm targeted-score", "Arm one-step",
                  "Pooled plug-in", "Pooled targeted-score"),
    method = c("plugin", "targeted", "one_step", "plugin", "targeted"),
    pooled = c(FALSE, FALSE, FALSE, TRUE, TRUE))
  n <- nrow(dat)
  summaries <- list()
  details <- list()
  for (b in seq_len(repeats)) {
    fold_id <- integer(n)
    for (a in 0:1) {
      idx <- which(dat$A == a)
      fold_id[idx] <- sample(rep(seq_len(folds), length.out = length(idx)))
    }
    for (s in seq_len(nrow(specifications))) {
      delta <- regression_if <- numeric(n)
      for (k in seq_len(folds)) {
        test <- which(fold_id == k)
        fit <- revision_fit(dat[-test, , drop = FALSE], formula,
                            specifications$method[s], specifications$pooled[s],
                            controls)
        value <- revision_evaluate(fit, dat[test, , drop = FALSE], formula,
                                   specifications$pooled[s], controls)
        delta[test] <- value$delta
        regression_if[test] <- value$regression_if
        details[[length(details) + 1L]] <- cbind(
          estimator = specifications$estimator[s], split = b, fold = k,
          fit$diagnostics)
      }
      estimate <- mean(delta)
      eif <- delta - estimate + regression_if
      summaries[[length(summaries) + 1L]] <- data.frame(
        estimator = specifications$estimator[s], split = b, estimate = estimate,
        variance = mean((eif - mean(eif))^2) / n)
    }
  }
  split <- do.call(rbind, summaries)
  results <- do.call(rbind, lapply(split(split, split$estimator), function(z) {
    estimate <- mean(z$estimate)
    between <- if (nrow(z) > 1) var(z$estimate) else 0
    se <- sqrt(mean(z$variance) + between)
    data.frame(estimator = z$estimator[1], estimate = estimate, se = se,
               ci_lower = estimate - 1.96 * se, ci_upper = estimate + 1.96 * se,
               split_sd = sqrt(between))
  }))
  list(results = results, diagnostics = do.call(rbind, details), splits = split)
}

revision_aipw <- function(dat, repeats = 1L, folds = 5L, seed = 20261028L) {
  set.seed(seed)
  estimates <- variances <- numeric(repeats)
  for (b in seq_len(repeats)) {
    fold_id <- integer(nrow(dat))
    for (a in 0:1) {
      idx <- which(dat$A == a)
      fold_id[idx] <- sample(rep(seq_len(folds), length.out = length(idx)))
    }
    pseudo <- numeric(nrow(dat))
    for (k in seq_len(folds)) {
      test <- which(fold_id == k)
      train <- dat[-test, , drop = FALSE]
      holdout <- dat[test, , drop = FALSE]
      propensity <- glm(A ~ W1 + W2 + W3 + W4, train, family = binomial())
      p <- pmin(pmax(predict(propensity, holdout, type = "response"), 0.02), 0.98)
      fit0 <- lm(Y ~ W1 + W2 + W3 + W4, subset(train, A == 0))
      fit1 <- lm(Y ~ W1 + W2 + W3 + W4, subset(train, A == 1))
      mu0 <- predict(fit0, holdout)
      mu1 <- predict(fit1, holdout)
      pseudo[test] <- mu1 - mu0 + holdout$A*(holdout$Y - mu1)/p -
        (1 - holdout$A)*(holdout$Y - mu0)/(1 - p)
    }
    estimates[b] <- mean(pseudo)
    variances[b] <- mean((pseudo - mean(pseudo))^2) / nrow(dat)
  }
  between <- if (repeats > 1L) var(estimates) else 0
  se <- sqrt(mean(variances) + between)
  estimate <- mean(estimates)
  data.frame(estimator = "AIPW", estimate = estimate, se = se,
             ci_lower = estimate - 1.96*se, ci_upper = estimate + 1.96*se,
             split_sd = sqrt(between))
}
