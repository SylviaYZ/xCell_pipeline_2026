#!/usr/bin/env Rscript
# Run the manuscript analysis from the expression matrices through the figures.
# Use the figures stage to redraw the plots from the saved estimates.

arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (!length(arg)) stop("Run this file with Rscript.")
script_file <- sub("^--file=", "", arg[1])
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
ROOT <- dirname(normalizePath(script_file, mustWork = TRUE))
setwd(ROOT)
source("00_config.R")
source("R/01_scoring.R")
source("R/02_analysis.R")
source("R/03_figures.R")

args <- commandArgs(TRUE)
stage <- if (length(args)) args[1] else "all"
if (!stage %in% c("all", "scores", "analysis", "figures"))
  stop("Usage: Rscript 02_run_pipeline.R all|scores|analysis|figures")
dir.create(file.path(OUT_DIR, "audit"), recursive = TRUE, showWarnings = FALSE)
if (!nzchar(Sys.getenv("XDG_CACHE_HOME"))) {
  cache_dir <- file.path(OUT_DIR, ".cache")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  Sys.setenv(XDG_CACHE_HOME = normalizePath(cache_dir, mustWork = TRUE))
}
capture.output(sessionInfo(), file = file.path(OUT_DIR, "audit", "session_info_start.txt"))
writeLines(c(paste("stage:", stage), paste("output:", OUT_DIR),
  paste("expression:", EXPR_DIR), paste("metadata:", META_DIR),
  paste("reference:", REFERENCE_RDS)), file.path(OUT_DIR, "audit", "run_settings.txt"))
source_files <- c("00_config.R", "01_prepare_reference.R", "02_run_pipeline.R", "02_run_pipeline.sh",
  list.files("R", pattern = "\\.R$", full.names = TRUE))
write_csv(data.frame(file = source_files, md5 = unname(tools::md5sum(source_files))),
  file.path(OUT_DIR, "audit", paste0("code_checksums_", stage, ".csv")))

if (stage != "scores") check_figure_environment()
if (stage %in% c("all", "analysis")) metadata <- prepare_metadata(read_metadata())
if (stage %in% c("all", "scores")) {
  expected <- file.path(EXPR_DIR, paste0(DATASETS, "_clean.csv"))
  if (any(!file.exists(expected))) stop("Missing expression inputs: ",
    paste(expected[!file.exists(expected)], collapse = ", "))
  generate_scores()
}

if (stage %in% c("all", "analysis")) {
  write_csv(metadata, file.path(OUT_DIR, "audit", "sample_metadata_and_eligibility.csv"))
  coverage <- as.data.frame(table(metadata$dataset, metadata$eligibility), responseName = "n_samples")
  names(coverage)[1:2] <- c("dataset", "eligibility")
  write_csv(coverage, file.path(OUT_DIR, "audit", "sample_coverage.csv"))
  scores <- read_analysis_scores(SCORE_DIR)
  analysis <- join_analysis(scores, metadata)
  observed <- unique(analysis[c("dataset", "sample", "indicator", "time_label", "time_order")])
  counts <- bind_rows_base(lapply(split_rows(observed, c("dataset", "time_label", "time_order")),
    function(g) data.frame(dataset = g$dataset[1], time_label = g$time_label[1],
      time_order = g$time_order[1], n_case_samples = sum(g$indicator == 1),
      n_control_samples = sum(g$indicator == 0))))
  write_csv(counts, file.path(OUT_DIR, "audit", "analysis_sample_counts_by_bin.csv"))
  write_csv(analysis, file.path(OUT_DIR, "primary", "analysis_input_scores.csv"))
  primary <- analyze(analysis, file.path(OUT_DIR, "primary"))
  pooled <- primary$meta
  write_csv(primary$study[primary$study$repeated_subject_in_bin, ],
    file.path(OUT_DIR, "audit", "repeated_participant_strata.csv"))
}
if (stage == "figures") {
  meta_path <- file.path(OUT_DIR, "primary", "meta_fixed_by_virus_halfday_celltype.csv")
  if (!file.exists(meta_path)) stop("Run all or analysis mode first.")
  pooled <- read.csv(meta_path, stringsAsFactors = FALSE)
}
if (stage != "scores") save_figures(pooled, file.path(OUT_DIR, "figures"))

selected <- rbind(data.frame(method = "xCell_v1", cell_type = XCELL1_CELLS),
  data.frame(method = "xCell2_LM22", cell_type = XCELL2_CELLS))
write_csv(selected, file.path(OUT_DIR, "selected_signatures.csv"))
capture.output(sessionInfo(), file = file.path(OUT_DIR, "audit", "session_info_complete.txt"))
descriptions <- lapply(loadedNamespaces(), function(pkg) {
  z <- utils::packageDescription(pkg)
  field <- function(name) if (is.null(z[[name]])) "" else z[[name]]
  data.frame(package = pkg, version = field("Version"),
    RemoteRepo = field("RemoteRepo"), RemoteSha = field("RemoteSha"))
})
write_csv(bind_rows_base(descriptions), file.path(OUT_DIR, "audit", "package_versions_and_commits.csv"))
say("Complete: %s", OUT_DIR)
