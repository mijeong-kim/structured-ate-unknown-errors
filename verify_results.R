# Base R: recalculate the complete simulation summaries from the released records.
get_definition <- function(path, name) {
  code <- Filter(function(x) is.call(x) && identical(x[[1]], as.name("<-")) &&
                  identical(x[[2]], as.name(name)), as.list(parse(path)))
  stopifnot(length(code) == 1L)
  eval(code[[1]][[3]], parent.frame())
}
summarize <- get_definition("code/report_revision_simulations.R", "summarize")
base <- "results/stabilized_all_20261123"
for (historical in c(TRUE, FALSE)) {
  family <- if (historical) "revision_refresh" else "revision_production"
  file <- if (historical) "main_summary.csv" else "grid_summary.csv"
  groups <- c(if (historical) "scenario" else c("n","share","design"), "estimator")
  raw <- read.csv(file.path(base, family, "raw_checked.csv"))
  key <- c(groups, "replication")
  stopifnot(!anyDuplicated(raw[key]), all(raw$replication %in% 1:1000))
  published <- read.csv(file.path("results/revision_report", file))
  computed <- summarize(raw, groups)
  sorted <- function(x) {
    x <- x[do.call(order, x[groups]), names(published)]
    rownames(x) <- NULL
    x
  }
  stopifnot(isTRUE(all.equal(sorted(computed), sorted(published), tolerance=1e-10)),
            all(computed$returned == 1000L))
  cells <- unique(computed[setdiff(groups,"estimator")])
  stopifnot(nrow(cells) == if (historical) 7L else 21L)
  cat(sprintf("%s: %d cells, %d estimator summaries matched.\n",
              file, nrow(cells), nrow(published)))
}
cat("All 28,000 attempted datasets accounted for.\n")

tables <- c(actg175_main = "revision_applications_final/ACTG175_estimates.csv",
            actg175_log_sensitivity = "revision_applications_final/ACTG175_log_estimates.csv",
            birthweight_main = "revision_birthweight_20261121/estimates.csv")
for (table in names(tables)) {
  result <- read.csv(file.path("results", tables[[table]]))
  lines <- readLines(file.path("results", paste0(table, "_table.tex")))
  rows <- strsplit(grep(" & -?[0-9]+[.][0-9]+ & ", lines, value=TRUE), " & ", fixed=TRUE)
  used <- vapply(rows, function(row) {
    name <- sub(" (shift)", "", row[1], fixed=TRUE)
    name <- sub("$^{*}$", "", name, fixed=TRUE)
    z <- result[result$estimator == name, ]
    stopifnot(nrow(z) == 1L, row[2] == sprintf("%.3f",z$estimate),
              row[3] == sprintf("%.3f",z$se),
              row[4] == sprintf("$(%.3f,%.3f)$",z$ci_lower,z$ci_upper))
    name
  }, character(1))
  stopifnot(!anyDuplicated(used), setequal(used, result$estimator))
  cat(sprintf("%s: %d displayed estimates, SEs and intervals matched.\n", table,length(used)))
}
