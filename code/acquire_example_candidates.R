output <- "data/example_screen_20261121"
dir.create(output, recursive = TRUE, showWarnings = FALSE)
urls <- c(
  nhefs = "https://miguelhernan.org/s/nhefs.csv",
  cattaneo = "https://www.stata-press.com/data/r13/cattaneo2.dta",
  twang = "https://cran.r-project.org/src/contrib/Archive/twang/twang_2.6.1.tar.gz")
files <- c(nhefs = "nhefs.csv", cattaneo = "cattaneo2.dta", twang = "twang_2.6.1.tar.gz")
for (label in names(urls)) {
  path <- file.path(output, files[[label]])
  if (!file.exists(path) || file.info(path)$size < 1000) {
    temporary <- paste0(path, ".partial")
    download.file(urls[[label]], temporary, mode = "wb", quiet = FALSE)
    stopifnot(file.rename(temporary, path))
  }
}
manifest <- read.csv("environment/source_manifest.csv")
stopifnot(identical(unname(files),manifest$file),
          identical(unname(tools::md5sum(file.path(output,files))),manifest$md5))
nhefs <- read.csv(file.path(output, "nhefs.csv"))
cattaneo <- as.data.frame(haven::read_dta(file.path(output, "cattaneo2.dta")))
archive <- file.path(output, "twang_2.6.1.tar.gz")
entries <- untar(archive, list = TRUE)
entry <- grep("^twang/data/lindner\\.(rda|RData)$", entries, value = TRUE)
stopifnot(length(entry) == 1L)
untar(archive, files = entry, exdir = output)
data_environment <- new.env()
load(file.path(output, entry), envir = data_environment)
lindner <- data_environment$lindner
stopifnot(is.data.frame(nhefs), is.data.frame(cattaneo), is.data.frame(lindner))
saveRDS(list(NHEFS = nhefs, Cattaneo = cattaneo, Lindner = lindner),
        file.path(output, "candidates.rds"))
write.csv(data.frame(candidate = names(urls), url = unname(urls),
                     file = unname(files),
                     md5 = unname(tools::md5sum(file.path(output, files)))),
          file.path(output, "source_manifest.csv"), row.names = FALSE)
for (label in c("NHEFS", "Cattaneo", "Lindner")) {
  dat <- switch(label, NHEFS = nhefs, Cattaneo = cattaneo, Lindner = lindner)
  cat("\n", label, "rows", nrow(dat), "\n")
  print(names(dat))
  if (label == "Cattaneo") {
    for (name in names(dat)) cat(name, ":", attr(dat[[name]], "label"), "\n")
    print(summary(dat))
  }
}
