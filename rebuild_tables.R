# Regenerate the 17 TeX fragments in an isolated directory; never replace the archive.
root <- getwd()
stopifnot(file.exists("results/replications/expanded_folds.rds"))
dest <- tempfile("rebuilt-",tmpdir=root)
dir.create(dest)
message("Writing checks to ",dest)
copy <- function(paths) for (p in paths) {
  to <- file.path(dest,p)
  dir.create(dirname(to),recursive=TRUE,showWarnings=FALSE)
  stopifnot(file.copy(p,to))
}
copy(c("supplement_tables.txt",list.files("code",pattern="[.](R|py)$",full.names=TRUE),
       list.files("results/replications",full.names=TRUE),"results/s2_gradient/summary.csv",
       "results/revision_birthweight_20261121/estimates.csv"))
trial <- "results/revision_applications_final"
birth <- "results/revision_birthweight_20261121"
d <- read.csv(file.path(birth,"active_application_diagnostics.csv"))
stopifnot(nrow(d)==750L, all(table(d$application,d$estimator)==50L))
dir.create(file.path(dest,trial),recursive=TRUE)
est <- do.call(rbind,lapply(c("ACTG175","ACTG175_log"),function(label)
  read.csv(file.path(trial,paste0(label,"_estimates.csv")))))
write.csv(est,file.path(dest,trial,"estimates.csv"),row.names=FALSE)
write.csv(subset(d,application!="Birthweight"),file.path(dest,trial,"diagnostics.csv"),row.names=FALSE)
copy(file.path(trial,"fullsample.csv"))
for (label in unique(d$application)) {
  z <- list(diagnostics=subset(d,application==label,select=-application))
  if(label=="Birthweight") {
    z$estimates <- read.csv(file.path(birth,"estimates.csv"))
    path <- file.path(birth,"birthweight_analysis.rds")
  } else path <- file.path(trial,paste0(label,"_analysis.rds"))
  saveRDS(z,file.path(dest,path))
}
setwd(dest)
dir.create("sim")
dir.create("results/final_arm")
for (script in c("simulations","applications","birthweight")) {
  file <- paste0("code/report_revision_",script,".R")
  stopifnot(system2(file.path(R.home("bin"),"Rscript"),c(file,"--archive"))==0)
}
stopifnot(system2("python3","code/format_supplement_tables.py")==0)
tables <- c(readLines("supplement_tables.txt"),"sim/common_error_efficiency_table.tex",
            "sim/treatment_specific_shape_overlap_table.tex","results/actg175_main_table.tex",
            "results/birthweight_main_table.tex")
# Compare lines to ignore platform line endings, including the final newline.
matches <- vapply(tables,function(p) identical(readLines(p),readLines(file.path(root,p))),logical(1))
if (!all(matches)) stop("Different table(s): ",paste(tables[!matches],collapse=", "))
cat("Matched all",length(tables),"simulation and application table fragments.\n")
