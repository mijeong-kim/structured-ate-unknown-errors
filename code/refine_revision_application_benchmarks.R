# Evaluate only the audited application's preparation statements, not its fitting loop.
environment<-new.env(parent=globalenv())
environment$commandArgs<-function(...)character()
for(expression in parse("code/run_revision_applications_final.R")) {
  if(is.call(expression)&&identical(expression[[1]],as.name("for"))&&
     identical(expression[[2]],as.name("label")))break
  eval(expression,environment)
}
audit<-list()
for(label in c("ACTG175","ACTG175_log")) {
  path<-file.path("results/revision_applications_final",paste0(label,"_analysis.rds"))
  result<-readRDS(path)
  if(!is.null(result$external_budget_refinement))next
  saveRDS(result,sub("_analysis.rds","_initial_external_budgets.rds",path,fixed=TRUE))
  dat<-environment$actg
  if(label=="ACTG175_log")dat$Y<-log(dat$Y)
  covariates<-environment$actg_covariates
    U<-as.matrix(dat[c("z_age","z_wtkg","z_karnof","z_preanti","z_cd40","z_cd80")])
    W<-model.matrix(~hemo+homo+drugs+oprior+z30+race+gender+str2+strat+symptom-1,dat)
  for(method in c("MA-DR","BART","Forest-based TMLE")) {
    value<-NULL
    invisible(capture.output(value<-switch(method,
      "MA-DR"=fit_madr_bootstrap(dat$Y,dat$A,U,W,M=200L,B=200L,seed=20261120L),
      "BART"=fit_bart_repeated(dat,covariates,runs=5L,seed=20261120L,n.samples=1000L,n.burn=500L),
      "Forest-based TMLE"=fit_grf_repeated(dat,covariates,runs=5L,seed=20261120L,num.trees=2000L))))
    stopifnot(all(is.finite(value)))
    i<-which(result$estimates$estimator==method)
    audit[[length(audit)+1L]]<-data.frame(application=label,estimator=method,
      previous_estimate=result$estimates$estimate[i],previous_se=result$estimates$se[i],
      updated_estimate=unname(value["estimate"]),updated_se=unname(value["se"]))
    result$estimates[i,names(value)]<-as.list(value)
    cat(format(Sys.time()),label,method,"high-budget fit complete\n");flush.console()
  }
  result$external_budget_refinement<-list(MA_M=200L,MA_B=200L,BART_draws=1000L,
    BART_burn=500L,forest_trees=2000L,source=tools::md5sum("code/refine_revision_application_benchmarks.R"))
  saveRDS(result,path)
}
if(length(audit)) {
  write.csv(do.call(rbind,audit),
    "results/revision_applications_final/external_budget_sensitivity.csv",row.names=FALSE)
} else {
  cat("All application caches already use the enlarged budgets; existing audit preserved.\n")
}
