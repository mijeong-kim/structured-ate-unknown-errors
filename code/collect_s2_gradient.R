source("code/s2_gradient.R")
library(data.table)
setDTthreads(2L)
endpoints <- readRDS(file.path(s2_dir,"endpoints.rds"))
stopifnot(identical(endpoints$signature,s2_signature()),
          identical(readRDS(file.path(s2_dir,"signature.rds")),s2_signature()))
plan <- expand.grid(level=s2_levels[2:3],replication=1:1000,stringsAsFactors=FALSE)
paths <- s2_checkpoint(plan$replication,plan$level)
stopifnot(length(paths)==2000L,!anyDuplicated(paths),all(file.exists(paths)))
records <- lapply(paths,readRDS)
hashes <- vapply(records,"[[",character(1),"hash")
regenerated <- vapply(seq_along(records),function(k)
  digest::digest(s2_data(plan$replication[k],plan$level[k]),algo="sha256"),character(1))
stopifnot(identical(hashes,regenerated),
          !anyDuplicated(c(hashes,fread(file.path(s2_dir,"endpoint_checks.csv"))$data_sha256)))
new <- rbindlist(lapply(records,"[[","raw"))
stopifnot(identical(new$level,rep(plan$level,each=13L)),
          all(new$replication==rep(plan$replication,each=13L)))
folds <- rbindlist(lapply(records,"[[","diagnostics"),idcol="job",fill=TRUE)
stopifnot(nrow(folds)==250000L,all(folds$split %in% 1:5),all(folds$fold %in% 1:5),
          !anyDuplicated(folds,by=c("job","estimator","split","fold")))
folds[, ':='(level=plan$level[job],replication=plan$replication[job])]
fold_check <- folds[estimator %in% s2_iterative,
  .(count=.N,passed=all(converged),max_score=max(score_residual)),
  by=.(level,replication,estimator)]
checks <- merge(fold_check,new,by=c("level","replication","estimator"))
stopifnot(nrow(checks)==8000L,all(checks$count==25L),all(checks$passed==checks$converged),
          all(checks$passed==(checks$max_score<=revision_controls()$tol)))
raw <- rbind(new,as.data.table(endpoints$raw)[,names(new),with=FALSE],use.names=TRUE)
stopifnot(nrow(raw)==52000L,all(raw$true_ate==.75),all(raw$replication %in% 1:1000),
          !anyDuplicated(raw,by=c("level","replication","estimator")),
          all(table(raw$level,raw$estimator)==1000L),
          setequal(raw$estimator,s2_methods),setequal(raw$level,s2_levels),
          all(is.finite(raw$estimate)),all(is.finite(raw$se)),all(raw$se>0),
          all(is.finite(raw$ci_lower)),all(is.finite(raw$ci_upper)),
          all(raw$ci_lower<raw$ci_upper))
raw[, ':='(lambda=(match(level,s2_levels)-1)/3,
           source=ifelse(level %in% c("none","severe"),"verified endpoint","new simulation"))]
raw[!estimator %in% s2_iterative,converged:=NA]
summary_table <- raw[,{
  error <- estimate-true_ate
  hit <- ci_lower<=true_ate & true_ate<=ci_upper
  coverage <- mean(hit)
  .(replications=.N,bias=mean(error),esd=sd(estimate),rmse=sqrt(mean(error^2)),
    coverage=coverage,width=mean(ci_upper-ci_lower),convergence=mean(converged),
    bias_mcse=sd(error)/sqrt(.N),coverage_mcse=sqrt(coverage*(1-coverage)/.N))
},by=.(level,lambda,estimator)]
summary_table <- summary_table[order(lambda,match(estimator,s2_methods))]
previous <- fread("results/revision_report/main_summary.csv")[
  scenario %in% c("common_heavy_weak","within_shape_weak")]
previous[,level:=ifelse(scenario=="common_heavy_weak","none","severe")]
same <- merge(previous,summary_table,by=c("level","estimator"),suffixes=c("_prev","_now"))
stopifnot(nrow(same)==26L)
for(col in c("bias","esd","rmse","coverage","width","convergence")) {
  ix <- if(col=="convergence") same$estimator %in% s2_iterative else rep(TRUE,nrow(same))
  stopifnot(max(abs(same[[paste0(col,"_prev")]][ix]-same[[paste0(col,"_now")]][ix]))<1e-10)
}
warning_text <- vapply(records,function(z) paste(z$warnings,collapse=" | "),character(1))
fwrite(data.frame(plan,hash=hashes,warnings=warning_text),file.path(s2_dir,"audit.csv"))
fwrite(fold_check,file.path(s2_dir,"convergence.csv"))
fwrite(raw[order(lambda,replication,estimator)],file.path(s2_dir,"raw.csv"))
fwrite(summary_table,file.path(s2_dir,"summary.csv"))
print(summary_table[estimator %in% c("Arm plug-in","Arm targeted-score","OLS-HC3","AIPW"),
                    .(level,estimator,bias,esd,rmse,coverage,width,convergence)])
cat(nrow(raw),"estimates verified;",sum(nzchar(warning_text)),"datasets with warning messages.\n")
