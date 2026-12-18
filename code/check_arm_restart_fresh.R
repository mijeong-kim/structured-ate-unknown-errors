# Fixed, independent numerical check. Not used to select new settings or estimates.
source("code/validate_arm_restart.R")
designs <- rep(c("Common heavy tail", "Arm shape"), each = 50L, times = 5L)
fresh <- function(i) {
  set.seed(31415926L + 2L * i)
  dat <- generate(250L, .2, designs[i], gen$intercepts[match(.2, gen$config$share)])
  set.seed(31415927L + 2L * i)
  splits <- replicate(5L, {
    f <- integer(nrow(dat))
    for (a in 0:1) {
      ix <- which(dat$A == a)
      f[ix] <- sample(rep(seq_len(5L), length.out = length(ix)))
    }
    f
  })
  evaluate_case(list(data = dat, job = i, splits = splits))
}
if (sys.nframe() == 0L) {
  # Keep the first 100 and the 400 additional datasets in the same audit.
  checks <- unlist(lapply(1:5, function(b) {
    ans <- run_checked(seq_len(100L) + (b-1L)*100L, fresh)
    message("Fresh datasets completed: ", b*100L)
    ans
  }), recursive = FALSE)
  d <- do.call(rbind, lapply(checks, "[[", "fits"))
  r <- do.call(rbind, lapply(checks, "[[", "raw"))
  d$design <- designs[d$job]
  r$design <- designs[r$job]
  stopifnot(nrow(d) == 12500L, nrow(r) == 1000L,
            all(d$new[d$old <= config$controls$tol] == d$old[d$old <= config$controls$tol]))
  write.csv(d, file.path(out, "fresh_folds.csv"), row.names = FALSE)
  write.csv(r, file.path(out, "fresh_estimates.csv"), row.names = FALSE)
  print(with(d, table(old <= config$controls$tol, new <= config$controls$tol)))
  print(with(r, table(version, design, converged)))
}
