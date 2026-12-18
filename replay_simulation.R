# Refit the five structured estimators for one released dataset.
args <- commandArgs(TRUE)
family <- if (length(args)) match.arg(args[1], c("expanded", "historical")) else "expanded"
index <- if (length(args) > 1L) as.integer(args[2]) else 1L
root <- "results/replications"
if (!dir.exists(root)) stop("Extract the full release ZIP before replaying an individual dataset.")
records <- read.csv(file.path(root, "integrity.csv"))
z <- records[records$family == family & records$source_index == index, ]
stopifnot(nrow(z) == 1L)
dir.create("tmp/rcpp", recursive=TRUE, showWarnings=FALSE)
dir.create("lib", showWarnings=FALSE)
source("code/revision_final_solver.R")
source("code/revision_historical_design.R")
if (family == "historical") {
  dat <- historical_data(z$replication, z$scenario)
  seed <- 20261120L + index
  archived <- read.csv(file.path(root, "historical.csv"))
  archived <- subset(archived, scenario == z$scenario & replication == z$replication)
} else {
  # Use the production generator without starting its Monte Carlo loop.
  defs <- Filter(function(x) is.call(x) && identical(x[[1]], as.name("<-")) &&
                   identical(x[[2]], as.name("generate")), as.list(parse("code/run_revision_study.R")))
  stopifnot(length(defs) == 1L)
  generate <- eval(defs[[1]][[3]])
  intercepts <- c(-2.32425529702579, -0.957252393246648, 1.09725267819888)
  set.seed(20261028L + index * 101L)
  dat <- generate(z$n, z$share, z$design, intercepts[match(z$share, c(.2,.4,.75))])
  seed <- 20261028L + index
  archived <- read.csv(file.path(root, "expanded.csv"))
  archived <- subset(archived, n == z$n & share == z$share & design == z$design &
                       replication == z$replication)
}
stopifnot(identical(digest::digest(dat, algo="sha256"), z$data_hash))
f <- if (z$design == "RCT shift") Y ~ A + W1 + W2 + W3 + W4 else
       Y ~ A + W1 + W2 + W3 + W4 + A:W1 + A:W3
fit <- revision_paired(dat, f, folds=5L, repeats=5L, seed=seed)
new <- fit$results
new$converged <- vapply(new$estimator, function(m) {
  d <- subset(fit$diagnostics, estimator == m)
  stopifnot(nrow(d) == 25L)
  all(d$method == "one_step") || all(d$converged)
}, logical(1))
reference <- archived[match(new$estimator, archived$estimator), ]
cols <- c("estimate", "se", "ci_lower", "ci_upper", "split_sd")
stopifnot(nrow(new) == 5L, !anyNA(reference$estimator),
          identical(new$converged, reference$converged),
          max(abs(as.matrix(new[cols]) - as.matrix(reference[cols]))) < 1e-7)
print(new[c("estimator", "estimate", "se", "converged")], row.names=FALSE)
cat("Dataset hash, five method estimates, intervals and convergence flags matched.\n")
