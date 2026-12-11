args <- commandArgs(TRUE)
which_data <- match.arg(if (length(args)) args[1] else "both", c("both","actg","birthweight"))
dir.create("lib", showWarnings=FALSE)
dir.create("tmp/rcpp", recursive=TRUE, showWarnings=FALSE)
fetch_checked <- function(url, dest, checksum) {
  dir.create(dirname(dest), recursive=TRUE, showWarnings=FALSE)
  if (!file.exists(dest)) {
    temp <- tempfile(tmpdir=dirname(dest))
    on.exit(unlink(temp))
    download.file(url, temp, mode="wb")
    if (unname(tools::md5sum(temp)) != checksum) stop("Unexpected source bytes: ", url)
    stopifnot(file.rename(temp, dest))
  }
  stopifnot(unname(tools::md5sum(dest)) == checksum)
  message("Verified: ", dest)
}
if (which_data %in% c("both","actg")) {
  fetch_checked("https://raw.githubusercontent.com/mijeong-kim/structured-ate-unknown-errors/main/data/ACTG175.txt",
                "data/ACTG175.txt", "38d443f539f20e2badf99192f5855f69")
}
if (which_data %in% c("both","birthweight")) {
  dest <- "data/example_screen_20261121/cattaneo2.dta"
  fetch_checked("https://www.stata-press.com/data/r13/cattaneo2.dta", dest,
                "cbb6a9b95a9c7d5eb34af2243235ebee")
  saveRDS(list(Cattaneo=as.data.frame(haven::read_dta(dest))),
          file.path(dirname(dest),"candidates.rds"))
}
