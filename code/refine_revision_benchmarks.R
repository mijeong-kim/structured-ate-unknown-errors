args<-commandArgs(trailingOnly=TRUE)
replications<-if(length(args))as.integer(args[1])else 100L
cores<-if(length(args)>1)as.integer(args[2])else 4L
stopifnot(replications%in%c(100L,1000L))
source("code/legacy/structured_tmle_helpers.R")
source("code/revision_historical_design.R")
output<-"results/revision_high_budget"
dir.create(file.path(output,"checkpoints"),recursive=TRUE,showWarnings=FALSE)
config<-list(MA_M=200L,MA_B=200L,BART_draws=1000L,BART_burn=500L,forest_trees=2000L,
  signature=tools::md5sum(c("code/refine_revision_benchmarks.R",
    "code/revision_historical_design.R","code/legacy/structured_tmle_helpers.R")))
config_path<-file.path(output,"configuration.rds")
if(file.exists(config_path))stopifnot(identical(readRDS(config_path),config))else saveRDS(config,config_path)
evaluate<-function(replication) {
  path<-file.path(output,"checkpoints",sprintf("rep_%04d.rds",replication))
  if(file.exists(path))return(invisible(NULL))
  rows<-list()
  for(scenario in historical_scenarios) {
    dat<-historical_data(replication,scenario)
    param<-standardize_numeric_columns(dat,c("W1","W2","W4"))
    for(method in c("MA-DR","BART","Forest-based TMLE")) {
      error<-""
      value<-tryCatch(suppressWarnings({
        value<-NULL
        invisible(capture.output(value<-switch(method,
          "MA-DR"=fit_madr_bootstrap(param$Y,param$A,
            as.matrix(param[c("W1","W2","W3","W4")]),M=config$MA_M,B=config$MA_B,
            seed=20260518L+350000L+replication),
          "BART"=fit_bart_repeated(dat,c("W1","W2","W3","W4"),runs=1L,
            seed=20260518L+400000L+replication,n.samples=config$BART_draws,n.burn=config$BART_burn),
          "Forest-based TMLE"=fit_grf_repeated(dat,c("W1","W2","W3","W4"),runs=1L,
            seed=20260518L+450000L+replication,num.trees=config$forest_trees))))
        value
      }),error=function(e) {
        error<<-conditionMessage(e)
        setNames(rep(NA_real_,5),c("estimate","se","ci_lower","ci_upper","split_sd"))
      })
      rows[[length(rows)+1L]]<-data.frame(scenario=scenario,replication=replication,
        estimator=method,t(value),error=error,row.names=NULL)
    }
  }
  saveRDS(do.call(rbind,rows),path)
  cat(format(Sys.time()),"high-budget replication",replication,"complete\n");flush.console()
  invisible(NULL)
}
invisible(parallel::mclapply(seq_len(replications),evaluate,mc.cores=cores,mc.set.seed=FALSE))
raw<-do.call(rbind,lapply(seq_len(replications),function(i)readRDS(
  file.path(output,"checkpoints",sprintf("rep_%04d.rds",i)))))
write.csv(raw,file.path(output,paste0("raw_mc",replications,".csv")),row.names=FALSE)
cat("High-budget comparisons completed with",replications,"replications per scenario.\n")
