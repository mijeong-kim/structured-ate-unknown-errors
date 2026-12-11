historical_scenarios <- c("common_heavy_weak", "common_skew_weak", "scale_strong",
                          "scale_weak", "shape_strong", "shape_weak", "within_shape_weak")
historical_data <- function(replication, scenario) {
  # The treatment run predates addition of the two common-error scenarios.
  seed_index <- c(common_heavy_weak = 1L, common_skew_weak = 2L,
                  scale_strong = 1L, scale_weak = 2L, shape_strong = 3L,
                  shape_weak = 4L, within_shape_weak = 7L)
  set.seed(20260518L + 1000L*seed_index[[scenario]] + replication)
  n <- 500L
  w1 <- rnorm(n); w2 <- rnorm(n); w3 <- rbinom(n, 1, 0.5); w4 <- runif(n, -1, 1)
  p <- if (grepl("_strong$", scenario)) {
    pmin(pmax(plogis(-0.62 + 0.35*w1 - 0.30*w2 + 0.30*w3 - 0.20*w4), 0.20), 0.80)
  } else pmin(pmax(plogis(-1 + 0.9*w1 - 0.8*w2 + 0.8*w3 - 0.6*w4), 0.08), 0.92)
  a <- rbinom(n, 1, p)
  student <- function(n) rt(n, 3)/sqrt(3)
  skew <- function(n) {
    indicator <- rbinom(n, 1L, 0.2)
    rnorm(n, ifelse(indicator == 1L, 2, -0.5),
          ifelse(indicator == 1L, 1, 0.5))/sqrt(1.4)
  }
  if (scenario == "common_heavy_weak") error <- student(n) else {
    if (scenario == "common_skew_weak") error <- skew(n) else {
      if (grepl("^scale_", scenario)) error <- (0.8 + a)*student(n) else {
        if (grepl("^shape_", scenario)) {
          error <- numeric(n)
          error[a == 0] <- student(sum(a == 0))
          error[a == 1] <- skew(sum(a == 1))
        } else {
          error <- numeric(n)
          error[w1 <= 0] <- student(sum(w1 <= 0))
          error[w1 > 0] <- skew(sum(w1 > 0))
        }
      }
    }
  }
  data.frame(Y = a + 0.8*w1 - 0.6*w2 + 0.5*w3 + 0.4*w4 +
               0.7*a*w1 - 0.5*a*w3 + error,
             A = a, W1 = w1, W2 = w2, W3 = w3, W4 = w4)
}

historical_cache <- function() {
  files <- c("sim/common_error_efficiency_n500_mc1000_raw.csv",
             "sim/treatment_overlap_n500_mc1000_raw.csv",
             "sim/within_arm_shape_violation_n500_mc1000_raw.csv")
  result <- do.call(rbind, lapply(files, read.csv))
  stopifnot(!anyDuplicated(result[c("scenario", "rep", "estimator")]))
  result
}

verify_historical_cache <- function(cache, replications = seq_len(1000)) {
  reference <- subset(cache, estimator == "Gaussian OLS" & rep %in% replications)
  errors <- vapply(seq_len(nrow(reference)), function(i) {
    z <- reference[i, ]
    dat <- historical_data(z$rep, z$scenario)
    fit <- lm(Y ~ A + W1 + W2 + W3 + W4 + A:W1 + A:W3, dat)
    contrast <- make_contrast_objects(formula(fit), dat)
    value <- sum(contrast$g * coef(fit))
    se <- sqrt(drop(crossprod(contrast$g, vcov(fit) %*% contrast$g)))
    max(abs(c(value - z$estimate, se - z$se)))
  }, numeric(1))
  stopifnot(length(errors) == 7L*length(replications), max(errors) < 1e-9)
  data.frame(rows_checked = length(errors), maximum_OLS_estimate_SE_difference = max(errors))
}
