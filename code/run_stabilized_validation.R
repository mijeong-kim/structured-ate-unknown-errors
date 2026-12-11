# Paired rerun of the frozen n=250, p=.20 arm-shape cell; no failed fits removed.
args <- commandArgs(trailingOnly = TRUE)
settings <- list(cores = 4L, limit = 1000L)
for (arg in args) {
  part <- strsplit(arg, "=", fixed = TRUE)[[1]]
  stopifnot(length(part) == 2L, part[1] %in% names(settings))
  settings[[part[1]]] <- as.integer(part[2])
}
.libPaths(c(normalizePath("lib"), .libPaths()))
source("code/revision_stabilized_solver.R")
frozen <- readRDS("results/revision_production/run_config.rds")
stopifnot(identical(frozen$signature, tools::md5sum(names(frozen$signature))))
for (expression in parse("code/run_revision_study.R")) {
  if (is.call(expression) && identical(expression[[1]], as.name("<-")) &&
      identical(expression[[2]], as.name("generate"))) eval(expression)
}
indices <- which(with(frozen$grid, n == 250 & share == .2 & design == "Arm shape"))
stopifnot(length(indices) == 1000L, settings$limit <= 1000L, settings$limit > 0L)
out <- "results/stabilized_validation_20261123"
dir.create(file.path(out, "checkpoints"), recursive = TRUE, showWarnings = FALSE)
signature <- tools::md5sum(c("code/revision_stabilized_solver.R",
                            "code/run_stabilized_validation.R"))
configuration <- list(indices = indices, config = frozen$config,
                      controls = revision_controls(), options = stabilized_solver_options(),
                      signature = signature, frozen_signature = frozen$signature,
                      session = sessionInfo())
config_path <- file.path(out, "configuration.rds")
if (file.exists(config_path)) {
  previous <- readRDS(config_path)
  stopifnot(identical(previous$signature, signature))
} else saveRDS(configuration, config_path)
baseline <- read.csv("results/revision_production/raw_checked.csv")
baseline <- subset(baseline, n == 250 & share == .2 & design == "Arm shape")
formula <- Y ~ A + W1 + W2 + W3 + W4 + A:W1 + A:W3
specifications <- data.frame(
  estimator = c("Arm plug-in", "Arm targeted-score", "Arm one-step", "Pooled plug-in",
                "Pooled targeted-score"),
  method = c("plugin", "targeted", "one_step", "plugin", "targeted"),
  pooled = c(FALSE, FALSE, FALSE, TRUE, TRUE))
evaluate <- function(replication) {
  i <- indices[replication]
  set.seed(frozen$config$seed + i * 101L)
  dat <- generate(250, .2, "Arm shape", frozen$intercepts[match(.2, frozen$config$share)])
  data_hash <- digest::digest(dat, algo = "sha256")
  set.seed(frozen$config$seed + i)
  rows <- details <- list()
  started <- proc.time()[[3]]
  for (b in seq_len(frozen$config$repeats)) {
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
                                          specifications$pooled[s], configuration$controls)
        improved <- stabilize_revision_fit(legacy, train, formula,
                                            specifications$pooled[s], configuration$controls)
        for (v in 1:2) {
          fit <- if (v == 1L) legacy else improved
          value <- revision_evaluate(fit, dat[test, , drop = FALSE], formula,
                                       specifications$pooled[s], configuration$controls)
          delta[test, v] <- value$delta
          contribution[test, v] <- value$regression_if
        }
        details[[length(details) + 1L]] <- cbind(replication = replication,
          estimator = specifications$estimator[s], split = b, fold = k,
          original_converged = legacy$diagnostics$converged,
          improved$diagnostics)
      }
      for (v in 1:2) {
        estimate <- mean(delta[, v])
        eif <- delta[, v] - estimate + contribution[, v]
        rows[[length(rows) + 1L]] <- data.frame(replication = replication,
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
    data.frame(replication = replication, estimator = g$estimator[1], solver = g$solver[1],
      estimate = point, se = se, ci_lower = point - 1.96 * se, ci_upper = point + 1.96 * se,
      split_sd = sqrt(between), converged = converged,
      n_control = sum(dat$A == 0), n_treated = sum(dat$A == 1))
  }))
  old <- subset(raw, solver == "Original")
  expected <- baseline[baseline$replication == replication, ]
  expected <- expected[match(old$estimator, expected$estimator), ]
  discrepancy <- max(abs(as.matrix(old[c("estimate", "se", "ci_lower", "ci_upper")]) -
                           as.matrix(expected[c("estimate", "se", "ci_lower", "ci_upper")])))
  stopifnot(is.finite(discrepancy), discrepancy < 1e-9,
            identical(old$converged, expected$converged))
  list(raw = raw, diagnostics = diagnostics, splits = splits, data_hash = data_hash,
       baseline_discrepancy = discrepancy, elapsed = proc.time()[[3]] - started)
}
for (batch in split(seq_len(settings$limit), ceiling(seq_len(settings$limit) / 20L))) {
  todo <- batch[!file.exists(file.path(out, "checkpoints", sprintf("rep_%04d.rds", batch)))]
  if (length(todo)) {
    jobs <- parallel::mclapply(todo, function(i) tryCatch(evaluate(i), error = function(e) {
      list(error = conditionMessage(e), replication = i)
    }), mc.cores = settings$cores, mc.set.seed = FALSE)
    for (j in seq_along(todo)) {
      path <- file.path(out, "checkpoints", sprintf("rep_%04d.rds", todo[j]))
      if (!is.null(jobs[[j]]$error)) {
        saveRDS(jobs[[j]], paste0(path, ".error"))
      } else saveRDS(jobs[[j]], path)
    }
    failures <- Filter(function(x) !is.null(x$error), jobs)
    if (length(failures)) stop(paste(vapply(failures, `[[`, "", "error"), collapse = "; "))
  }
  cat(format(Sys.time()), "completed", max(batch), "/ 1000 paired datasets\n")
  flush.console()
}
paths <- file.path(out, "checkpoints", sprintf("rep_%04d.rds", seq_len(1000L)))
if (all(file.exists(paths))) {
  jobs <- lapply(paths, readRDS)
  raw <- do.call(rbind, lapply(jobs, `[[`, "raw"))
  diagnostics <- do.call(rbind, lapply(jobs, `[[`, "diagnostics"))
  write.csv(raw, file.path(out, "raw.csv"), row.names = FALSE)
  write.csv(diagnostics, file.path(out, "diagnostics.csv"), row.names = FALSE)
  write.csv(do.call(rbind, lapply(seq_along(jobs), function(i) data.frame(
    replication = i, data_hash = jobs[[i]]$data_hash,
    baseline_discrepancy = jobs[[i]]$baseline_discrepancy,
    elapsed = jobs[[i]]$elapsed))), file.path(out, "integrity.csv"), row.names = FALSE)
  cat("COMPLETED all 1000 paired datasets; all failed fits retained.\n")
} else cat("PARTIAL execution; not used for manuscript claims.\n")
