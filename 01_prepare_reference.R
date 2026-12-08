#!/usr/bin/env Rscript
# Check that the LM22 reference matches the one we used for xCell2.
# If the file is missing from reference/, download it and check its MD5.

arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (!length(arg)) stop("Run this file with Rscript.")
script_file <- sub("^--file=", "", arg[1])
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
ROOT <- dirname(normalizePath(script_file, mustWork = TRUE))
setwd(ROOT)
source("00_config.R")

main <- function() {
  if (file.exists(REFERENCE_RDS)) {
    if (unname(tools::md5sum(REFERENCE_RDS)) != REFERENCE_MD5)
      stop("Reference file has a different checksum than specified in 00_config.R: ", REFERENCE_RDS)
    message("Reference ready: ", REFERENCE_RDS)
    return(invisible(NULL))
  }
  dir.create(dirname(REFERENCE_RDS), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile("LM22_download_", tmpdir = dirname(REFERENCE_RDS))
  on.exit(unlink(temporary), add = TRUE)
  options(timeout = max(600, getOption("timeout")))
  utils::download.file(REFERENCE_URL, temporary, mode = "wb")
  if (unname(tools::md5sum(temporary)) != REFERENCE_MD5)
    stop("Downloaded reference checksum differs from 00_config.R. The reference was not installed.")
  if (!file.rename(temporary, REFERENCE_RDS)) stop("Could not save reference: ", REFERENCE_RDS)
  message("Reference ready: ", REFERENCE_RDS)
}
main()
