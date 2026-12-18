# From SP_rev: Rscript code/audit_arm_roots.R
# Reconstruct the final frozen fits without changing any production checkpoint.
.libPaths(c(normalizePath("lib"), .libPaths()))
source("code/revision_stabilized_solver.R")
source("code/revision_historical_design.R")
for (expr in parse("code/run_revision_study.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      identical(expr[[2]], as.name("generate"))) eval(expr)
}
base <- "results/stabilized_all_20261123"
out <- "review/arm_root_audit"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
config <- readRDS(file.path(base, "configuration.rds"))
gen <- readRDS("results/revision_production/run_config.rds")
stopifnot(identical(config$signature, tools::md5sum(names(config$signature))),
          identical(config$controls, revision_controls()),
          identical(config$options, stabilized_solver_options()))
rows <- as.data.frame(data.table::fread(file.path(base,"paired.csv")))
pl <- subset(rows, solver == "Stabilized" & estimator == "Arm plug-in")
ts <- subset(rows, solver == "Stabilized" & estimator == "Arm targeted-score")
key <- function(x) paste(x$family, x$source_index)
pl <- pl[match(key(config$grid), key(pl)), ]
ts <- ts[match(key(config$grid), key(ts)), ]
stopifnot(!anyDuplicated(key(pl)), nrow(pl) == 28000L, all(key(pl) == key(ts)),
          all(key(pl) == key(config$grid)), !anyNA(pl$converged), !anyNA(ts$converged))
paired <- table(plug_in = pl$converged, TSE = ts$converged)
print(paired)
write.csv(as.data.frame(paired), file.path(out,"paired_status.csv"), row.names = FALSE)
jobs <- which(!pl$converged)
form <- Y ~ A + W1 + W2 + W3 + W4 + A:W1 + A:W3

recover <- function(id) {
  s <- config$grid[id, ]
  chk <- readRDS(file.path(base, "checkpoints", sprintf("job_%05d.rds", id)))
  if (s$family == "historical") {
    dat <- historical_data(s$replication, s$scenario)
    seed <- 20261120L + s$source_index
  } else {
    set.seed(gen$config$seed + s$source_index * 101L)
    dat <- generate(s$n, s$share, s$design,
                    gen$intercepts[match(s$share, gen$config$share)])
    seed <- gen$config$seed + s$source_index
  }
  stopifnot(identical(digest::digest(dat, algo = "sha256"), chk$data_hash))
  d <- subset(chk$diagnostics, estimator == "Arm plug-in")
  stopifnot(nrow(d) == 25, any(!d$converged), d$source_index == s$source_index)
  set.seed(seed)
  splits <- replicate(5L, {
    f <- integer(nrow(dat))
    for (a in 0:1) {
      ix <- which(dat$A == a)
      f[ix] <- sample(rep(seq_len(5L), length.out = length(ix)))
    }
    f
  })
  list(job = id, data = dat, diagnostics = d, splits = splits)
}
refit <- function(job) {
  d <- job$diagnostics
  failures <- which(!d$converged)
  # Include a converged fold from the same dataset as a diagnostic reference.
  selected <- c(failures, which(d$converged)[1])
  lapply(selected, function(j) {
    test <- job$splits[, d$split[j]] == d$fold[j]
    train <- job$data[!test, ]
    fit <- revision_fit(train, form, "plugin")
    stopifnot(fit$diagnostics$converged == d$converged[j],
              abs(fit$diagnostics$score_residual - d$score_residual[j]) < 1e-8)
    list(job = job$job, train = train, split = d$split[j], fold = d$fold[j], fit = fit)
  })
}
cores <- as.integer(Sys.getenv("AUDIT_CORES", "4"))
run_checked <- function(input, fn) {
  ans <- parallel::mclapply(input, fn, mc.cores = cores, mc.set.seed = FALSE,
                            mc.preschedule = FALSE)
  failed <- vapply(ans, function(x) is.null(x) || inherits(x, "try-error"), logical(1))
  if (any(failed)) stop(ans[[which(failed)[1]]])
  ans
}
if (sys.nframe() == 0L) {
  cases <- lapply(jobs, recover)
  saveRDS(cases, file.path(out, "cases.rds"))
  fits <- unlist(run_checked(cases, refit), recursive = FALSE)
  stopifnot(length(cases) == 40L, length(fits) == 105L)
  saveRDS(fits, file.path(out, "fits.rds"))
  message("Verified all 65 unresolved and 40 comparison training fits.")
}
