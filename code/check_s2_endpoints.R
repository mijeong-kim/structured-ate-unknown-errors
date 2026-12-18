# Reconstruct both historical endpoints and verify their final simulation records.
source("code/s2_gradient.R")
source("code/final_arm_results.R")
library(data.table)
setDTthreads(2L)
dir.create(s2_dir,recursive=TRUE,showWarnings=FALSE)
root <- "results/stabilized_all_20261123/revision_refresh"
records <- final_arm_results(
  as.data.frame(fread(file.path(root,"raw_checked.csv"))),
  as.data.frame(fread(file.path(root,"solver_diagnostics.csv"))),"historical")
map <- c(common_heavy_weak="none",within_shape_weak="severe")
raw <- subset(records$raw,scenario %in% names(map))
raw$level <- unname(map[raw$scenario])
stopifnot(nrow(raw)==26000L,all(raw$true_ate==.75),all(raw$replication %in% 1:1000),
          setequal(raw$estimator,s2_methods),all(table(raw$level,raw$estimator)==1000),
          !anyDuplicated(raw[c("level","replication","estimator")]))
diag <- as.data.table(subset(records$diagnostics,scenario %in% names(map) &
                               estimator %in% s2_iterative))
stopifnot(!anyDuplicated(diag,by=c("scenario","replication","estimator","split","fold")),
          nrow(diag)==200000L,all(diag$split %in% 1:5),all(diag$fold %in% 1:5))
flags <- diag[,.(fits=.N,ok=all(converged)),by=.(scenario,replication,estimator)]
check <- merge(subset(raw,estimator %in% s2_iterative),flags,
               by=c("scenario","replication","estimator"))
stopifnot(nrow(check)==8000L,all(check$fits==25L),all(check$converged==check$ok))
rm(records,diag)

reference <- raw[raw$estimator=="OLS-HC3",]
hash <- character(nrow(reference))
diff <- numeric(nrow(reference))
for (k in seq_len(nrow(reference))) {
  z <- reference[k,]
  dat <- s2_data(z$replication,z$level)
  hash[k] <- digest::digest(dat,algo="sha256")
  ols <- s2_ols(dat,s2_formula)
  diff[k] <- max(abs(ols-c(z$estimate,z$se)))
}
stopifnot(!anyDuplicated(hash),max(diff)<1e-9)
audit <- data.frame(reference[c("level","replication")],data_sha256=hash,ols_diff=diff)
write.csv(audit,file.path(s2_dir,"endpoint_checks.csv"),row.names=FALSE)
saveRDS(list(raw=raw,signature=s2_signature()),file.path(s2_dir,"endpoints.rds"))
cat("Verified",length(hash),"datasets,",nrow(raw),"estimates and 200000 iterative fits.",
    "Maximum OLS/HC3 discrepancy:",max(diff),"\n")
