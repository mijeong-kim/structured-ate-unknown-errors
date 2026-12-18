# Shared inputs for the four-level sensitivity analysis. Run from SP_rev.
source("code/revision_final_solver.R")
source("code/revision_historical_design.R")
s2_dir <- "results/s2_gradient"
s2_levels <- c("none","mild","moderate","severe")
s2_formula <- Y ~ A + W1 + W2 + W3 + W4 + A:W1 + A:W3
s2_x <- paste0("W",1:4)
s2_methods <- c("Arm plug-in","Arm targeted-score","Arm one-step","Pooled plug-in",
  "Pooled targeted-score","OLS-HC3","AIPW","Entropy balancing","DoubleML-IRM",
  "HAL-DR","MA-DR","BART","Forest-based TMLE")
s2_iterative <- s2_methods[c(1,2,4,5)]

s2_data <- function(i, level) {
  stopifnot(i %in% 1:1000,level %in% s2_levels)
  if (level=="none") return(historical_data(i,"common_heavy_weak"))
  d <- historical_data(i,"within_shape_weak")
  if (level=="severe") return(d)
  # Use the same covariates, assignment and candidate errors at both intermediate
  # levels. Select a component per subject, not a weighted sum of two errors.
  set.seed(73100000L+i)
  u <- runif(nrow(d))
  t3 <- rt(nrow(d),3)/sqrt(3)
  replace <- d$W1>0 & u >= (match(level,s2_levels)-1)/3
  m <- with(d,A + .8*W1 - .6*W2 + .5*W3 + .4*W4 + .7*A*W1 - .5*A*W3)
  d$Y[replace] <- (m+t3)[replace]
  d
}

# Use the population-ATE HC3 routine without executing its batch driver.
s2_ols <- local({
  exprs <- parse("code/correct_revision_ols.R")
  hit <- vapply(exprs,function(e) is.call(e) && identical(e[[1]],as.name("<-")) &&
                identical(e[[2]],as.name("population_ols")),logical(1))
  stopifnot(sum(hit)==1L)
  eval(exprs[[which(hit)]])
  population_ols
})

s2_fit <- function(i,level) {
  d <- s2_data(i,level)
  param <- standardize_numeric_columns(d,c("W1","W2","W4"))
  seed <- 20260518L+i
  paired <- revision_paired(d,s2_formula,folds=5L,repeats=5L,seed=20261120L+7L*i)
  diag <- paired$diagnostics
  structured <- paired$results
  stopifnot(nrow(diag)==125L,all(table(diag$estimator)==25L))
  structured$converged <- vapply(structured$estimator,function(method)
    !method %in% s2_iterative || all(diag$converged[diag$estimator==method]),logical(1))
  ols <- s2_ols(d,s2_formula)
  extra <- rbind(
    "OLS-HC3"=c(ols,ci_lower=unname(ols[1]-1.96*ols[2]),
                ci_upper=unname(ols[1]+1.96*ols[2]),split_sd=0),
    "AIPW"=fit_aipw_rcf(param,ps_formula=A~W1+W2+W3+W4,wm_formula=Y~W1+W2+W3+W4,
                        split_reps=5L,folds=5L,seed=seed+300000L),
    "Entropy balancing"=fit_entropy_balance_fullsample(param,ps_formula=A~W1+W2+W3+W4),
    "DoubleML-IRM"=fit_dml_irm_repeated(param,s2_x,runs=1L,n_folds=5L),
    "HAL-DR"=fit_hal_dr_fullsample(param,s2_x,num_knots=8L),
    "MA-DR"=fit_madr_bootstrap(param$Y,param$A,as.matrix(param[s2_x]),
                               M=200L,B=200L,seed=seed+350000L),
    "BART"=fit_bart_repeated(d,s2_x,runs=1L,seed=seed+400000L,n.samples=1000L,n.burn=500L),
    "Forest-based TMLE"=fit_grf_repeated(d,s2_x,runs=1L,seed=seed+450000L,num.trees=2000L))
  stopifnot(identical(colnames(extra),c("estimate","se","ci_lower","ci_upper","split_sd")))
  raw <- rbind(structured,data.frame(estimator=rownames(extra),extra,converged=TRUE))
  stopifnot(nrow(raw)==13L,setequal(raw$estimator,s2_methods))
  list(raw=data.frame(level=level,replication=i,true_ate=.75,raw,row.names=NULL),
       diagnostics=diag,hash=digest::digest(d,algo="sha256"))
}

s2_checkpoint <- function(i,level) {
  file.path(s2_dir,"checkpoints",sprintf("%s_%04d.rds",level,i))
}
s2_signature <- function() {
  files <- file.path("code",c("s2_gradient.R","run_s2_gradient.R","correct_revision_ols.R",
    "revision_historical_design.R","revision_final_solver.R","arm_root_restart.R",
    "revision_stabilized_solver.R","revision_estimators.R","revision_kde.cpp",
    "legacy/structured_tmle_helpers.R"))
  packages <- c("rootSolve","numDeriv","madr","bartCause","grf","DoubleML","mlr3learners",
                "hal9001","WeightIt","glmnet","Rcpp","digest")
  list(sources=tools::md5sum(files),R=R.version.string,
       packages=sapply(packages,function(p) as.character(packageVersion(p))),
       controls=revision_controls(),levels=s2_levels,seed=73100000L)
}
