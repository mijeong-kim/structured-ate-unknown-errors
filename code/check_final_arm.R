# Verify the final reports independently of the table formatter.
library(data.table)
source("code/audit_arm_roots.R")
path <- "results/final_arm"
sig <- readRDS(file.path(path,"signature.rds"))
stopifnot(identical(sig,tools::md5sum(names(sig))))
f <- fread(file.path(path,"study_folds.csv"))
e <- fread(file.path(path,"study_estimates.csv"))[version == "retry"]
vf <- fread(file.path(path,"validation_folds.csv"))
ve <- fread(file.path(path,"validation_estimates.csv"))[version == "retry"]
stopifnot(setequal(jobs,e$job), nrow(e)==40L, all(e$converged),
          nrow(f)==1000L, sum(f$old>1e-6)==65L, all(f$new<=1e-6),
          all(f[method!="unchanged",distance] <= config$controls$root_radius),
          nrow(vf)==12500L, sum(vf$old>1e-6)==12L, all(vf$new<=1e-6),
          nrow(ve)==500L, all(ve$converged), all(table(ve$design)==250L))

# Test the public fitting entry point on every type of accepted starting point.
source("code/revision_final_solver.R")
for (i in which(!duplicated(f$method))) {
  d <- f[i]
  test <- recover(d$job)
  fit <- revision_fit(test$data[test$splits[,d$split]!=d$fold,],form,"plugin")
  stopifnot(fit$diagnostics$converged,abs(fit$diagnostics$score_residual-d$new)<1e-9,
            identical(if(is.null(fit$retry)) "unchanged" else fit$retry$method, d$method))
}
cols <- c("estimate","se","ci_lower","ci_upper","split_sd","converged")
final <- pl
final[e$job,cols] <- as.data.frame(e[,..cols])
key_cell <- function(z) paste(z$scenario,z$n,z$share,z$design)
report <- function(name) {
  tbl <- fread(file.path("results/revision_report",paste0(name,"_summary.csv")))
  stopifnot(all(tbl$attempted==1000L),all(tbl$returned==1000L))
  tbl[estimator=="Arm plug-in"]
}
main <- report("main")[,':='(n=500L,share=NA_real_,design="historical")]
grid <- report("grid")[,scenario:="expanded"]
reports <- rbindlist(list(main,grid),use.names=TRUE)
stopifnot(nrow(reports)==28L,all(reports$convergence==1),all(reports$finite==1000L))
check <- rbindlist(lapply(split(seq_len(nrow(pl)),key_cell(pl)),function(ix) {
  actual <- final[ix,]
  tab <- reports[key_cell(actual)[1]==key_cell(reports)]
  metrics <- function(d) c(bias=mean(d$estimate-.75),esd=sd(d$estimate),
    rmse=sqrt(mean((d$estimate-.75)^2)), coverage=mean(d$ci_lower<=.75 & d$ci_upper>=.75),
    width=mean(d$ci_upper-d$ci_lower),convergence=mean(d$converged))
  before <- metrics(pl[ix,])
  after <- metrics(actual)
  stopifnot(nrow(actual)==1000L, nrow(tab)==1L,
            max(abs(after-unlist(tab[,names(after),with=FALSE]))) < 1e-10,
            after["coverage"]==before["coverage"])
  data.table(cell=key_cell(actual)[1],restarted=sum(!pl$converged[ix]),
             rmse_before=before["rmse"],rmse_final=after["rmse"],
             coverage=after["coverage"],complete=sum(actual$converged))
}))
stopifnot(sum(check$complete)==28000L,sum(check$restarted)==40L,
          all(check[grepl("^(common_|shape_)",cell),restarted]==0))
fwrite(check,file.path(path,"checked_cells.csv"))
cat("Verified 28 cells; 28,000 complete arm plug-in estimates. Maximum RMSE change:",
    max(abs(check$rmse_final-check$rmse_before)),"\n")
