# Rscript code/run_s2_gradient.R [workers] [replications per intermediate level]
args <- commandArgs(TRUE)
workers <- if(length(args)) as.integer(args[1]) else 8L
nrep <- if(length(args)>1L) as.integer(args[2]) else 1000L
stopifnot(workers>0L,workers<=24L,nrep %in% 1:1000)
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,VECLIB_MAXIMUM_THREADS=1,
           MKL_NUM_THREADS=1,RCPP_PARALLEL_NUM_THREADS=1)
source("code/s2_gradient.R")
dir.create(file.path(s2_dir,"checkpoints"),recursive=TRUE,showWarnings=FALSE)
signature <- s2_signature()
path <- file.path(s2_dir,"signature.rds")
if(file.exists(path)) stopifnot(identical(readRDS(path),signature)) else saveRDS(signature,path)
jobs <- expand.grid(level=s2_levels[2:3],i=seq_len(nrep),stringsAsFactors=FALSE)
files <- s2_checkpoint(jobs$i,jobs$level)
todo <- which(!file.exists(files))
run_job <- function(j) {
  warnings <- character()
  invisible(capture.output(ans <- withCallingHandlers(
    s2_fit(jobs$i[j],jobs$level[j]),warning=function(w) {
      warnings <<- unique(c(warnings,conditionMessage(w)))
      invokeRestart("muffleWarning")
    })))
  ans$warnings <- warnings
  tmp <- paste0(files[j],".",Sys.getpid(),".tmp")
  saveRDS(ans,tmp)
  stopifnot(file.rename(tmp,files[j]))
  TRUE
}
cat("S2:",length(todo),"new fits on",workers,"workers\n")
flush.console()
if(length(todo)) {
  # Keep packages loaded across replications. All random streams are set in s2_fit.
  result <- parallel::mclapply(todo,function(j) {
    tryCatch({
      run_job(j)
      if (j %% 50L == 0L || j==1L) {
        cat(format(Sys.time()),sum(file.exists(files)),"of",length(files),"saved\n")
        flush.console()
      }
      TRUE
    }, error=function(e) {
      message("S2 task ",j,": ",conditionMessage(e))
      FALSE
    })
  },mc.cores=workers,mc.set.seed=FALSE)
  stopifnot(all(vapply(result,isTRUE,logical(1))))
}
stopifnot(all(file.exists(files)))
cat("Complete:",length(files),"intermediate records\n")
