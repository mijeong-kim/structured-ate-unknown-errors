args <- commandArgs(trailingOnly = TRUE)
settings <- list(cores = 8L, limit = 28000L)
for (arg in args) {
  part <- strsplit(arg, "=", fixed = TRUE)[[1]]
  stopifnot(length(part) == 2L, part[1] %in% names(settings))
  settings[[part[1]]] <- as.integer(part[2])
}
.libPaths(c(normalizePath("lib"), .libPaths()))
source("code/revision_stabilized_solver.R")
source("code/stabilized_pair_engine.R")
source("code/revision_historical_design.R")
frozen <- readRDS("results/revision_production/run_config.rds")
historical <- readRDS("results/revision_refresh/configuration.rds")
small <- readRDS("results/stabilized_validation_20261123/configuration.rds")
stopifnot(identical(frozen$signature, tools::md5sum(names(frozen$signature))),
          identical(historical$signature, tools::md5sum(names(historical$signature))),
          identical(small$signature, tools::md5sum(names(small$signature))))
for (expression in parse("code/run_revision_study.R")) {
  if (is.call(expression) && identical(expression[[1]], as.name("<-")) &&
      identical(expression[[2]], as.name("generate"))) eval(expression)
}
expanded <- cbind(family = "expanded", source_index = seq_len(nrow(frozen$grid)),
                  scenario = "expanded", frozen$grid)
h <- expand.grid(scenario = historical_scenarios, replication = seq_len(1000L),
                 stringsAsFactors = FALSE)
h <- cbind(family = "historical", source_index = seq_len(nrow(h)),
           n = 500L, share = NA_real_, design = "historical", h)
grid <- rbind(expanded, h[names(expanded)])
grid <- grid[order(grid$replication, grid$family, grid$source_index), ]
rownames(grid) <- NULL
stopifnot(nrow(grid) == 28000L, settings$limit <= 28000L, settings$limit > 0L)
out <- "results/stabilized_all_20261123"
dir.create(file.path(out, "checkpoints"), recursive = TRUE, showWarnings = FALSE)
sources <- c("code/revision_stabilized_solver.R", "code/stabilized_pair_engine.R",
             "code/run_stabilized_all.R", names(frozen$signature),
             "code/revision_historical_design.R")
signature <- tools::md5sum(unique(sources))
configuration <- list(grid = grid, controls = revision_controls(),
  options = stabilized_solver_options(), signature = signature, session = sessionInfo(),
  earlier_validation_signature = small$signature, repeats = 5L, folds = 5L)
path <- file.path(out, "configuration.rds")
if (file.exists(path)) {
  stopifnot(identical(readRDS(path)$signature, signature))
} else saveRDS(configuration, path)
baseline_h <- read.csv("results/revision_refresh/raw_checked.csv")
baseline_g <- read.csv("results/revision_production/raw_checked.csv")
evaluate <- function(index) {
  z <- grid[index, ]
  started <- proc.time()[[3]]
  reused <- z$family == "expanded" && z$design == "Arm shape" &&
    z$n == 250 && z$share == .2
  if (reused) {
    value <- readRDS(file.path("results/stabilized_validation_20261123/checkpoints",
                              sprintf("rep_%04d.rds", z$replication)))
    value$raw$replication <- value$diagnostics$replication <- value$splits$replication <- NULL
    expected <- subset(baseline_g, n == z$n & share == z$share &
                         design == z$design & replication == z$replication)
  } else {
    if (z$family == "historical") {
      dat <- historical_data(z$replication, z$scenario)
      fold_seed <- 20261120L + z$source_index
      expected <- subset(baseline_h, scenario == z$scenario & replication == z$replication)
    } else {
      set.seed(frozen$config$seed + z$source_index * 101L)
      dat <- generate(z$n, z$share, z$design,
                       frozen$intercepts[match(z$share, frozen$config$share)])
      fold_seed <- frozen$config$seed + z$source_index
      expected <- subset(baseline_g, n == z$n & share == z$share &
                           design == z$design & replication == z$replication)
    }
    formula <- if (z$design == "RCT shift") Y ~ A + W1 + W2 + W3 + W4 else {
      Y ~ A + W1 + W2 + W3 + W4 + A:W1 + A:W3
    }
    value <- paired_stabilized_data(dat, formula, fold_seed, repeats = 5L,
                                     controls = configuration$controls)
    value$data_hash <- digest::digest(dat, algo = "sha256")
  }
  old <- subset(value$raw, solver == "Original")
  expected <- expected[match(old$estimator, expected$estimator), ]
  fields <- c("estimate", "se", "ci_lower", "ci_upper")
  discrepancy <- max(abs(as.matrix(old[fields]) - as.matrix(expected[fields])))
  stopifnot(is.finite(discrepancy), discrepancy < 1e-9,
            identical(old$converged, expected$converged))
  value$raw <- cbind(z, value$raw)
  value$diagnostics <- cbind(z, value$diagnostics)
  value$splits <- cbind(z, value$splits)
  value$baseline_discrepancy <- discrepancy
  value$elapsed <- proc.time()[[3]] - started
  value$reused_completed_cell <- reused
  value
}
for (batch in split(seq_len(settings$limit), ceiling(seq_len(settings$limit) / 28L))) {
  paths <- file.path(out, "checkpoints", sprintf("job_%05d.rds", batch))
  todo <- batch[!file.exists(paths)]
  if (length(todo)) {
    jobs <- parallel::mclapply(todo, function(i) tryCatch(evaluate(i), error = function(e) {
      list(error = conditionMessage(e), index = i)
    }), mc.cores = settings$cores, mc.set.seed = FALSE)
    for (j in seq_along(todo)) {
      target <- file.path(out, "checkpoints", sprintf("job_%05d.rds", todo[j]))
      if (is.null(jobs[[j]]$error)) saveRDS(jobs[[j]], target) else {
        saveRDS(jobs[[j]], paste0(target, ".error"))
      }
    }
    errors <- Filter(function(x) !is.null(x$error), jobs)
    if (length(errors)) stop(paste(vapply(errors, function(x) x$error, ""), collapse = "; "))
  }
  cat(format(Sys.time()), "completed", max(batch), "/ 28000 datasets\n")
  flush.console()
}
cat(if (settings$limit == 28000L) "All 28 cells complete.\n" else
      "Partial run; no partial results are used for manuscript claims.\n")
