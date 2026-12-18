# Base R only. The public tree supports table checks, the ZIP also supports a
# numerical audit of all replications. Use --full to require the archive.
options(stringsAsFactors=FALSE)
base <- "results/replications"
full <- dir.exists(base)
if ("--full" %in% commandArgs(TRUE) && !full) stop("Download and extract the full release asset first.")
main <- read.csv("results/revision_report/main_summary.csv")
grid <- read.csv("results/revision_report/grid_summary.csv")
s2 <- read.csv("results/s2_gradient/summary.csv")
stopifnot(nrow(main)==91, nrow(grid)==150, nrow(s2)==52,
          all(c(main$returned,grid$returned,s2$replications)==1000),
          all(main$convergence[main$estimator=="Arm plug-in"]==1),
          all(grid$convergence[grid$estimator=="Arm plug-in"]==1),
          all(table(s2$level,s2$estimator)==1))
display <- function(x) sub(" targeted-score$", " TSE",x)
rows_in <- function(file,methods) {
  lines <- gsub("\\\\textbf\\{([^}]*)\\}", "\\1",readLines(file))
  rows <- strsplit(sub(" \\\\\\\\$","",lines)," & ",fixed=TRUE)
  Filter(function(x) length(x)>1 && x[1] %in% display(methods), rows)
}
fmt <- function(x) sprintf("%.3f",as.numeric(x))
conv <- function(x) ifelse(is.na(x),"--",sprintf("%.1f",100*x))
designs <- list(common_error_efficiency=c("common_heavy_weak","common_skew_weak"),
                treatment_specific_shape_overlap=c("shape_strong","shape_weak"),
                treatment_specific_scale_overlap=c("scale_strong","scale_weak"))
for (stem in names(designs)) {
  rows <- rows_in(paste0("sim/",stem,"_table.tex"),main$estimator)
  stopifnot(length(rows)==26)
  for (panel in 1:2) {
    z <- main[main$scenario==designs[[stem]][panel],]
    block <- rows[seq_len(13)+(panel-1)*13]
    stopifnot(setequal(vapply(block, "[", "", 1),display(z$estimator)))
    for (row in block) {
      v <- z[display(z$estimator)==row[1],]
      p <- if (v$estimator %in% c("Arm plug-in","Pooled plug-in","Arm targeted-score",
                                  "Pooled targeted-score")) v$convergence else NA_real_
      stopifnot(identical(row[-1],c(fmt(unlist(v[c("bias","esd","rmse","coverage","width")])),conv(p))))
    }
  }
}
s2rows <- rows_in("sim/within_arm_shape_violation_table.tex",s2$estimator)
stopifnot(length(s2rows)==26)
for (method in unique(s2$estimator)) {
  z <- s2[s2$estimator==method,]
  z <- z[order(z$lambda),]
  stopifnot(identical(z$level,c("none","mild","moderate","severe")),
            max(abs(z$lambda - (0:3)/3)) < 1e-10)
  rows <- Filter(function(r) r[1]==display(method),s2rows)
  stopifnot(length(rows)==2L,identical(rows[[1]][-1],fmt(t(z[c("bias","esd","rmse")]))),
            identical(rows[[2]][-1],as.vector(rbind(fmt(z$coverage),fmt(z$width),conv(z$convergence)))))
}
cat("Tables 2, 3, S1 and S2 agree with the released summaries.\n")
tables <- c(actg175_main = "revision_applications_final/ACTG175_estimates.csv",
            actg175_log_sensitivity = "revision_applications_final/ACTG175_log_estimates.csv",
            birthweight_main = "revision_birthweight_20261121/estimates.csv")
for (table in names(tables)) {
  result <- read.csv(file.path("results", tables[[table]]))
  lines <- readLines(file.path("results", paste0(table, "_table.tex")))
  rows <- strsplit(grep(" & -?[0-9]+[.][0-9]+ & ", lines, value=TRUE), " & ", fixed=TRUE)
  used <- vapply(rows, function(row) {
    name <- sub(" (shift)", "", row[1], fixed=TRUE)
    name <- sub(" TSE$", " targeted-score", sub("$^{*}$", "", name, fixed=TRUE))
    z <- result[result$estimator == name, ]
    stopifnot(nrow(z) == 1L, row[2] == sprintf("%.3f",z$estimate),
              row[3] == sprintf("%.3f",z$se), row[5] == sprintf("%.3f",z$ci_upper-z$ci_lower),
              row[4] == sprintf("$(%.3f,%.3f)$",z$ci_lower,z$ci_upper))
    name
  }, character(1))
  stopifnot(!anyDuplicated(used), setequal(used, result$estimator))
  cat(sprintf("%s: %d displayed estimates, SEs and intervals matched.\n", table,length(used)))
}

if (!full) {
  cat("Summary-only checks passed. The full release ZIP adds the replication audit.\n")
  quit(status=0)
}
get_definition <- function(path, name) {
  code <- Filter(function(x) is.call(x) && identical(x[[1]], as.name("<-")) &&
                  identical(x[[2]], as.name(name)), as.list(parse(path)))
  stopifnot(length(code) == 1L)
  eval(code[[1]][[3]], parent.frame())
}
summarize <- get_definition("code/report_revision_simulations.R", "summarize")

for (historical in c(TRUE, FALSE)) {
  family <- if (historical) "historical.csv" else "expanded.csv"
  file <- if (historical) "main_summary.csv" else "grid_summary.csv"
  groups <- c(if (historical) "scenario" else c("n","share","design"), "estimator")
  raw <- read.csv(file.path(base, family))
  if(historical) historical_raw <- raw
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


raw <- read.csv("results/s2_gradient/raw.csv")
stopifnot(nrow(raw)==52000,!anyDuplicated(raw[c("level","replication","estimator")]),
          all(raw$replication %in% 1:1000),all(raw$true_ate==.75))
for (i in seq_len(nrow(s2))) {
  z <- raw[raw$level==s2$level[i] & raw$estimator==s2$estimator[i],]
  error <- z$estimate-z$true_ate
  cov <- mean(z$ci_lower<=z$true_ate & z$ci_upper>=z$true_ate)
  calculated <- c(bias=mean(error),esd=sd(error),rmse=sqrt(mean(error^2)),
                  coverage=cov,width=mean(z$ci_upper-z$ci_lower),
                  convergence=mean(z$converged),bias_mcse=sd(error)/sqrt(nrow(z)),
                  coverage_mcse=sqrt(cov*(1-cov)/nrow(z)))
  stopifnot(nrow(z)==1000,all(abs(z$lambda-s2$lambda[i])<1e-10),
            isTRUE(all.equal(calculated,unlist(s2[i,names(calculated)]),tolerance=1e-10)))
  if (z$level[1] %in% c("none","severe")) {
    scenario <- if (z$level[1]=="none") "common_heavy_weak" else "within_shape_weak"
    old <- historical_raw[historical_raw$scenario==scenario & historical_raw$estimator==z$estimator[1],]
    cols <- c("estimate","se","ci_lower","ci_upper")
    stopifnot(max(abs(z[cols]-old[match(z$replication,old$replication),cols]))<1e-9)
  }
}
cat("S2: all 52 method-by-level summaries matched; both shared endpoints verified.\n")
