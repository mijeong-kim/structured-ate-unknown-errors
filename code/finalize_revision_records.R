raw<-read.csv("results/revision_refresh/raw_checked.csv")
original<-read.csv("results/revision_refresh/raw.csv")
external<-read.csv("results/revision_high_budget/raw_mc1000.csv")
stopifnot(nrow(external)==21000L,!anyDuplicated(external[c("scenario","replication","estimator")]),
          all(table(external$scenario,external$estimator)==1000L))
key<-function(z)with(z,paste(scenario,replication,estimator,sep="|"))
index<-match(key(external),key(raw));previous<-match(key(external),key(original))
stopifnot(!anyNA(index),!anyNA(previous))
for(name in c("estimate","se","ci_lower","ci_upper","split_sd"))raw[[name]][index]<-external[[name]]
finite<-is.finite(external$estimate)&is.finite(external$se)&external$se>0
raw$converged[index]<-finite
audit<-data.frame(external[c("scenario","replication","estimator")],
  previous_estimate=original$estimate[previous],previous_se=original$se[previous],
  updated_estimate=external$estimate,updated_se=external$se,
  finite=finite,error=external$error)
write.csv(audit,"review/numerical_20261120/external_budget_audit.csv",row.names=FALSE)
write.csv(raw,"results/revision_refresh/raw_checked.csv",row.names=FALSE)
cat("Merged 21,000 high-budget external estimates into the audited 7,000-dataset comparison.\n")
cat("Finite high-budget estimates:",sum(finite),"of",length(finite),"\n")
