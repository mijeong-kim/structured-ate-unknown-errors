# From SP_rev: paired diagnostic of the continuation and final algorithms.
source("code/audit_arm_roots.R")
source("code/arm_root_restart.R")

evaluate_case <- function(case) {
  dat <- case$data
  splits <- case$splits
  details <- list()
  points <- variances <- matrix(0, ncol(splits), 2)
  for (b in seq_len(ncol(splits))) {
    contrasts <- regressions <- matrix(0, nrow(dat), 2)
    for (k in 1:5) {
      test <- splits[, b] == k
      train <- dat[!test, ]
      old <- revision_fit(train, form, "plugin")
      new <- retry_arm_plugin(old, train, form)
      before <- revision_evaluate(old, dat[test, ], form, FALSE, config$controls)
      if (old$diagnostics$converged) {
        stopifnot(identical(old, new))
        after <- before
      } else {
        after <- revision_evaluate(new, dat[test, ], form, FALSE, config$controls)
      }
      contrasts[test, ] <- cbind(before$delta, after$delta)
      regressions[test, ] <- cbind(before$regression_if, after$regression_if)
      # Validate the actual full score again without the accelerated KDE.
      if (!old$diagnostics$converged) {
        x <- model.matrix(new$rhs, train)[, new$columns, drop = FALSE]
        ref_score <- revision_score
        environment(ref_score) <- new.env(parent = environment(revision_score))
        environment(ref_score)$Sys.getenv <- function(x) "1"
        u <- ref_score(x, train$Y, train$A, new$beta, FALSE, config$controls)
        residual <- norm2(colMeans(u$score))
        old_ols <- lm.fit(x, train$Y)
        distance <- sqrt(mean((x %*% new$beta - old_ols$fitted.values)^2)) /
                    sd(old_ols$residuals)
        stopifnot(abs(residual - new$diagnostics$score_residual) < 1e-9,
                  !new$diagnostics$converged ||
                    (residual <= config$controls$tol && distance <= config$controls$root_radius))
      } else {
        residual <- old$diagnostics$score_residual
        distance <- NA_real_
      }
      details[[length(details)+1L]] <- data.frame(job = case$job, split = b, fold = k,
        old = old$diagnostics$score_residual, new = residual, distance = distance,
        method = if (is.null(new$retry)) "unchanged" else new$retry$method,
        restart_iterations = if (is.null(new$retry)) 0L else new$retry$iterations,
        restart_attempts = if (is.null(new$retry)) 0L else new$retry$attempts,
        information_condition = new$diagnostics$information_condition,
        bandwidth_control = new$diagnostics$bandwidth_control,
        bandwidth_treated = new$diagnostics$bandwidth_treated)
    }
    points[b, ] <- colMeans(contrasts)
    variances[b, ] <- apply(contrasts + regressions, 2, function(y) mean((y - mean(y))^2) / length(y))
  }
  d <- do.call(rbind, details)
  summarize <- function(j) {
    est <- mean(points[, j])
    split_sd <- sd(points[, j])
    se <- sqrt(mean(variances[, j]) + split_sd^2)
    data.frame(job = case$job, version = c("frozen", "retry")[j],
      converged = all(d[[c("old","new")[j]]] <= config$controls$tol),
      estimate = est, se = se, ci_lower = est - 1.96 * se, ci_upper = est + 1.96 * se,
      split_sd = split_sd)
  }
  list(fits = d, raw = rbind(summarize(1), summarize(2)))
}

if (sys.nframe() == 0L) {
  cases <- readRDS(file.path(out,"cases.rds"))
  stopifnot(identical(vapply(cases, "[[", 0L, "job"), jobs))
  results <- run_checked(cases, evaluate_case)
  fits <- do.call(rbind, lapply(results, "[[", "fits"))
  estimates <- do.call(rbind, lapply(results, "[[", "raw"))
  vars <- c("estimate", "se", "ci_lower", "ci_upper", "split_sd")
  delta <- max(abs(pl[jobs,vars] - estimates[estimates$version == "frozen",vars]))
  stopifnot(is.finite(delta), delta < 1e-8, nrow(fits) == 1000L,
            sum(fits$old > config$controls$tol) == 65L, all(is.finite(fits$new)))
  cat("Maximum absolute discrepancy from frozen estimates and interval statistics:",delta,"\n")
  print(table(fits$method))
  print(summary(subset(fits,method != "unchanged")[c("old","new","distance")]))
  write.csv(fits, file.path(out,"validation_folds.csv"),row.names=FALSE)
  write.csv(estimates, file.path(out,"validation_estimates.csv"),row.names=FALSE)
  updated <- pl
  updated[jobs, c("converged",vars)] <- estimates[estimates$version == "retry",c("converged",vars)]
  cell <- function(x) paste(x$scenario,x$n,x$share,x$design)
  effects <- do.call(rbind, lapply(split(seq_len(nrow(pl)), cell(pl)), function(ix) {
    do.call(rbind, lapply(list(frozen = pl, retry = updated),function(x) {
      g <- x[ix, ]
      stopifnot(nrow(g) == 1000L)
      data.frame(cell = cell(g)[1], converged = sum(g$converged),
        bias = mean(g$estimate - .75), rmse = sqrt(mean((g$estimate - .75)^2)),
        coverage = mean(g$ci_lower <= .75 & .75 <= g$ci_upper),
        width = mean(g$ci_upper - g$ci_lower))
    }))
  }))
  effects$version <- rep(c("frozen", "retry"), nrow(effects)/2)
  write.csv(effects, file.path(out, "cell_comparison.csv"), row.names = FALSE)
  print(effects[effects$cell %in% cell(pl[jobs,]), ],digits=4)
  print(table(updated$converged))
}
