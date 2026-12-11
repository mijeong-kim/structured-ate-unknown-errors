library(data.table)
root <- "results/stabilized_all_20261123"
configuration <- readRDS(file.path(root, "configuration.rds"))
stopifnot(identical(configuration$signature,
                    tools::md5sum(names(configuration$signature))))
cache_configuration <- file.path(root, "verified_cache_runtime.rds")
if (file.exists(cache_configuration)) {
  cached <- readRDS(cache_configuration)
  stopifnot(identical(cached$signature, tools::md5sum(names(cached$signature))))
}
grid <- configuration$grid
paths <- file.path(root, "checkpoints", sprintf("job_%05d.rds", seq_len(nrow(grid))))
if (!all(file.exists(paths))) stop(sum(file.exists(paths)), "/28000 jobs ready; no partial publication.")
estimators <- c("Arm plug-in", "Arm targeted-score", "Arm one-step",
                "Pooled plug-in", "Pooled targeted-score")
original <- list(
  historical = as.data.frame(fread("results/revision_refresh/raw_checked.csv")),
  expanded = as.data.frame(fread("results/revision_production/raw_checked.csv")))
destination <- c(historical = "revision_refresh", expanded = "revision_production")
raw_paths <- diag_paths <- setNames(character(2), names(destination))
for (family in names(destination)) {
  folder <- file.path(root, destination[[family]])
  dir.create(folder, showWarnings = FALSE)
  raw_paths[family] <- file.path(folder, "raw_checked.csv")
  diag_paths[family] <- file.path(folder, "solver_diagnostics.csv")
  ref <- original[[family]]
  ref <- ref[!ref$estimator %in% estimators, ]
  fwrite(ref, raw_paths[family])
}
audit <- list()
diag_written <- setNames(rep(FALSE, 2), names(destination))
diag_columns <- setNames(vector("list", 2), names(destination))
paired_written <- FALSE
paired_columns <- NULL
for (indices in split(seq_along(paths), ceiling(seq_along(paths) / 280L))) {
  jobs <- lapply(paths[indices], readRDS)
  for (j in seq_along(jobs)) {
    value <- jobs[[j]]
    stopifnot(is.null(value$error), is.finite(value$baseline_discrepancy),
              value$baseline_discrepancy < 1e-9,
              nrow(value$diagnostics) == 125L)
    before <- subset(value$raw, solver == "Original")
    after <- subset(value$raw, solver == "Stabilized")
    after <- after[match(before$estimator, after$estimator), ]
    unaffected <- before$converged | !before$estimator %in% c("Arm plug-in", "Pooled plug-in")
    stopifnot(identical(before$estimate[unaffected], after$estimate[unaffected]),
              identical(before$se[unaffected], after$se[unaffected]),
              all(after$converged[before$converged]),
              all(value$diagnostics$score_residual <=
                    value$diagnostics$original_score_residual + 1e-12))
    audit[[length(audit) + 1L]] <- cbind(grid[indices[j], ],
      data.frame(data_hash = value$data_hash, discrepancy = value$baseline_discrepancy,
        elapsed = value$elapsed, reused_completed_cell = value$reused_completed_cell,
        reused_verified_complete = isTRUE(value$reused_verified_complete)))
  }
  paired <- rbindlist(lapply(jobs, function(x) x$raw), use.names = TRUE)
  if (is.null(paired_columns)) paired_columns <- names(paired)
  setcolorder(paired, paired_columns)
  fwrite(paired, file.path(root, "paired.csv"), append = paired_written)
  paired_written <- TRUE
  for (family in names(destination)) {
    selected <- Filter(function(x) x$raw$family[1] == family, jobs)
    if (!length(selected)) next
    raw <- as.data.frame(rbindlist(lapply(selected, function(x) {
      subset(x$raw, solver == "Stabilized")
    }), use.names = TRUE))
    raw$true_ate <- .75
    raw <- raw[names(original[[family]])]
    fwrite(raw, raw_paths[family], append = TRUE)
    diag <- rbindlist(lapply(selected, function(x) x$diagnostics), use.names = TRUE)
    if (is.null(diag_columns[[family]])) diag_columns[[family]] <- names(diag)
    setcolorder(diag, diag_columns[[family]])
    fwrite(diag, diag_paths[family], append = diag_written[family])
    diag_written[family] <- TRUE
  }
  cat("Collected", max(indices), "/28000 datasets\n")
  flush.console()
}
integrity <- do.call(rbind, audit)
paired <- fread(file.path(root, "paired.csv"))
old <- paired[solver == "Original"]
references <- lapply(names(original), function(family) {
  value <- as.data.table(original[[family]])
  value <- value[estimator %in% estimators]
  value[, family := family]
  if (family == "historical") value[, c("n", "share", "design") := list(500L, NA_real_, "historical")]
  if (family == "expanded") value[, scenario := "expanded"]
  value
})
reference <- rbindlist(references, use.names = TRUE, fill = TRUE)
keys <- c("family", "scenario", "n", "share", "design", "replication", "estimator")
matched <- merge(old, reference, by = keys, suffixes = c("_paired", "_frozen"))
stopifnot(nrow(matched) == 140000L)
matched[, reproduced_discrepancy := pmax(
  abs(estimate_paired - estimate_frozen), abs(se_paired - se_frozen),
  abs(ci_lower_paired - ci_lower_frozen), abs(ci_upper_paired - ci_upper_frozen))]
stopifnot(max(matched$reproduced_discrepancy) < 1e-9,
          identical(matched$converged_paired, matched$converged_frozen))
case_keys <- setdiff(keys, "estimator")
checked <- matched[, .(reproduced_discrepancy = max(reproduced_discrepancy)), by = case_keys]
integrity <- merge(integrity, as.data.frame(checked), by = case_keys, sort = FALSE)
stopifnot(nrow(integrity) == 28000L)
write.csv(integrity, file.path(root, "integrity.csv"), row.names = FALSE)
for (family in names(destination)) {
  raw <- as.data.frame(fread(raw_paths[family]))
  groups <- if (family == "historical") c("scenario", "estimator") else {
    c("n", "share", "design", "estimator")
  }
  counts <- aggregate(raw$replication, raw[groups], length)
  stopifnot(all(counts$x == 1000L))
  write.csv(counts, file.path(root, destination[[family]], "replication_counts.csv"),
            row.names = FALSE)
}
cat("All 28 cells contain 1000 replications. Maximum reproduced-baseline discrepancy:",
    max(integrity$reproduced_discrepancy), "\n")
