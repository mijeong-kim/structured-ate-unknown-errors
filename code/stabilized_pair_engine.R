# Common paired engine for both the historical and expanded simulation families.
paired_stabilized_data <- function(dat, formula, fold_seed, repeats = 5L,
                                   controls = revision_controls()) {
  set.seed(fold_seed)
  specifications <- data.frame(
    estimator = c("Arm plug-in", "Arm targeted-score", "Arm one-step",
                  "Pooled plug-in", "Pooled targeted-score"),
    method = c("plugin", "targeted", "one_step", "plugin", "targeted"),
    pooled = c(FALSE, FALSE, FALSE, TRUE, TRUE))
  rows <- details <- list()
  for (b in seq_len(repeats)) {
    fold_id <- integer(nrow(dat))
    for (a in 0:1) {
      ix <- which(dat$A == a)
      fold_id[ix] <- sample(rep(seq_len(5L), length.out = length(ix)))
    }
    for (s in seq_len(nrow(specifications))) {
      delta <- contribution <- matrix(0, nrow(dat), 2L)
      for (k in seq_len(5L)) {
        test <- which(fold_id == k)
        train <- dat[-test, , drop = FALSE]
        legacy <- revision_fit_original(train, formula, specifications$method[s],
                                          specifications$pooled[s], controls)
        improved <- stabilize_revision_fit(legacy, train, formula,
                                            specifications$pooled[s], controls)
        old_value <- revision_evaluate(legacy, dat[test, , drop = FALSE], formula,
                                         specifications$pooled[s], controls)
        # Unchanged fits have identical predictions and EIFs; avoid duplicate KDEs.
        new_value <- if (improved$diagnostics$stabilized_accepted) {
          revision_evaluate(improved, dat[test, , drop = FALSE], formula,
                              specifications$pooled[s], controls)
        } else old_value
        delta[test, ] <- cbind(old_value$delta, new_value$delta)
        contribution[test, ] <- cbind(old_value$regression_if, new_value$regression_if)
        details[[length(details) + 1L]] <- cbind(estimator = specifications$estimator[s],
          split = b, fold = k, original_converged = legacy$diagnostics$converged,
          improved$diagnostics)
      }
      for (v in 1:2) {
        estimate <- mean(delta[, v])
        eif <- delta[, v] - estimate + contribution[, v]
        rows[[length(rows) + 1L]] <- data.frame(
          estimator = specifications$estimator[s], split = b,
          solver = c("Original", "Stabilized")[v], estimate = estimate,
          variance = mean((eif - mean(eif))^2) / nrow(dat))
      }
    }
  }
  splits <- do.call(rbind, rows)
  diagnostics <- do.call(rbind, details)
  raw <- do.call(rbind, lapply(split(splits, interaction(splits$estimator, splits$solver)), function(g) {
    point <- mean(g$estimate)
    between <- var(g$estimate)
    se <- sqrt(mean(g$variance) + between)
    dd <- diagnostics[diagnostics$estimator == g$estimator[1], ]
    converged <- if (all(dd$method == "one_step")) TRUE else {
      all(if (g$solver[1] == "Original") dd$original_converged else dd$converged)
    }
    data.frame(estimator = g$estimator[1], solver = g$solver[1],
      estimate = point, se = se, ci_lower = point - 1.96 * se, ci_upper = point + 1.96 * se,
      split_sd = sqrt(between), converged = converged,
      n_control = sum(dat$A == 0), n_treated = sum(dat$A == 1))
  }))
  list(raw = raw, diagnostics = diagnostics, splits = splits)
}
