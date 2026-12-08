# Score each cohort's whole-blood expression matrix with xCell v1 and xCell2 LM22.
# Each file in output/scores/ contains one method's scores for one cohort.

read_expression_v1 <- function(path) {
  df <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (ncol(df) < 2L) stop("Invalid clean expression file: ", path)
  genes <- as.character(df[[1]])
  x <- as.matrix(data.frame(lapply(df[-1], function(v) suppressWarnings(as.numeric(v))),
    check.names = FALSE))
  rownames(x) <- genes
  x[!is.finite(x)] <- 0
  x[x < 0] <- 0
  x
}
read_expression_v2 <- function(path) {
  df <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (ncol(df) < 2L) stop("Invalid clean expression file: ", path)
  genes <- trimws(as.character(df[[1]]))
  x <- as.matrix(data.frame(lapply(df[-1], function(v) suppressWarnings(as.numeric(v))),
    check.names = FALSE))
  dimnames(x) <- list(genes, names(df)[-1])
  x <- x[!is.na(genes) & nzchar(genes), , drop = FALSE]
  duplicates <- sum(duplicated(rownames(x)))
  if (duplicates) {
    counts <- rowsum(matrix(as.numeric(is.finite(x)), nrow(x), dimnames = dimnames(x)),
      group = rownames(x), reorder = FALSE, na.rm = TRUE)
    sums <- rowsum(x, group = rownames(x), reorder = FALSE, na.rm = TRUE)
    counts[counts == 0] <- NA_real_; x <- sums / counts
  }
  drop <- rowSums(!is.finite(x)) > 0
  dropped <- sum(drop); x <- x[!drop, , drop = FALSE]
  x <- x[, colSums(is.finite(x)) > 0, drop = FALSE]
  if (!nrow(x) || !ncol(x)) stop("No usable expression data: ", path)
  colnames(x) <- normalize_id(colnames(x))
  assert_unique(colnames(x), path)
  list(matrix = x, duplicates = duplicates, nonfinite_rows_removed = dropped)
}
check_scoring_environment <- function() {
  for (pkg in c("xCell", "xCell2", "BiocParallel")) {
    if (!requireNamespace(pkg, quietly = TRUE))
      stop("Missing R package: ", pkg, ". See README.md for dependencies.")
  }
  if (!file.exists(REFERENCE_RDS))
    stop("LM22 reference not found. Run Rscript 01_prepare_reference.R first, or set XCELL_V3_REFERENCE_RDS.")
  if (unname(tools::md5sum(REFERENCE_RDS)) != REFERENCE_MD5)
    stop("LM22 reference checksum does not match the reference specified in 00_config.R.")
}
generate_scores <- function() {
  check_scoring_environment()
  # Load the package data explicitly for a namespace-qualified xCellAnalysis call.
  xcell_data_env <- new.env(parent = emptyenv())
  utils::data("xCell.data", package = "xCell", envir = xcell_data_env)
  xcell_v1_reference <- xcell_data_env$xCell.data
  if (!all(c("signatures", "genes", "spill.array") %in% names(xcell_v1_reference)))
    stop("The installed xCell package is missing its microarray reference data.")
  reference <- readRDS(REFERENCE_RDS)
  directory <- SCORE_DIR
  warning_rows <- list(); audit <- list(); idx <- 0L
  # xCell2 uses serial execution; xCell v1 uses the allocated CPU count.
  bp <- BiocParallel::SerialParam()
  for (ds in DATASETS) {
    path <- file.path(EXPR_DIR, paste0(ds, "_clean.csv"))
    if (!file.exists(path)) stop("Missing expression matrix: ", path)
    for (method in METHODS) {
      destination <- score_path(directory, method, ds)
      if (file.exists(destination)) stop("Score output already exists: ", destination,
        ". Use analysis mode to analyze these scores, or choose a new XCELL_V3_OUT_DIR to calculate scores again.")
      say("Scoring %s: %s", method, ds)
      set.seed(SEED)
      warnings <- character()
      if (method == "xCell_v1") {
        mat <- read_expression_v1(path)
        duplicate_count <- sum(duplicated(rownames(mat)))
        removed <- 0L
      } else {
        parsed <- read_expression_v2(path); mat <- parsed$matrix
        duplicate_count <- parsed$duplicates; removed <- parsed$nonfinite_rows_removed
      }
      result <- withCallingHandlers({
        if (method == "xCell_v1") {
          xCell::xCellAnalysis(expr = mat, signatures = xcell_v1_reference$signatures,
            genes = xcell_v1_reference$genes, spill = xcell_v1_reference$spill.array,
            rnaseq = FALSE, scale = TRUE, alpha = 0.5,
            save.raw = FALSE, parallel.sz = WORKERS)
        } else {
          xCell2::xCell2Analysis(mix = mat, xcell2object = reference,
            minSharedGenes = 0, rawScores = FALSE, spillover = TRUE,
            spilloverAlpha = 0.5, BPPARAM = bp)
        }
      }, warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
      })
      write_csv(data.frame(CellType = rownames(result), result, check.names = FALSE), destination)
      idx <- idx + 1L
      audit[[idx]] <- data.frame(dataset = ds, method = method, expression_file = path,
        expression_md5 = unname(tools::md5sum(path)), genes = nrow(mat), samples = ncol(mat),
        duplicated_gene_rows = duplicate_count, nonfinite_rows_removed = removed,
        negative_values_after_preprocessing = sum(mat < 0),
        score_file = destination, score_md5 = unname(tools::md5sum(destination)))
      if (length(warnings)) warning_rows[[length(warning_rows) + 1L]] <- data.frame(
        dataset = ds, method = method, warning = unique(warnings))
      write_csv(bind_rows_base(audit), file.path(OUT_DIR, "audit", "scoring_inputs_and_outputs.csv"))
      if (length(warning_rows)) write_csv(bind_rows_base(warning_rows), file.path(OUT_DIR, "audit", "scoring_warnings.csv"))
    }
  }
  directory
}
