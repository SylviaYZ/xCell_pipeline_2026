# Compare symptomatic infected and asymptomatic uninfected participants within
# each cohort and half-day interval. Pool the estimates by virus and cell type.

say <- function(...) message(sprintf(...))
write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(x, path, row.names = FALSE, na = "")
}
bind_rows_base <- function(x) {
  if (!length(x)) return(data.frame())
  y <- do.call(rbind, x); rownames(y) <- NULL; y
}
assert_unique <- function(x, context) {
  if (anyNA(x) || any(!nzchar(x)) || anyDuplicated(x))
    stop("Missing or duplicate identifiers: ", context)
}
normalize_id <- function(x) {
  x <- toupper(trimws(as.character(x)))
  # Restrict normalization to recognizable accession wrappers; preserve other IDs.
  sub("^X+(GSM[0-9]+|SRR[0-9]+|SAMN[0-9]+)(\\.[0-9]+)?$", "\\1", x)
}
parse_days <- function(x) {
  z <- tolower(trimws(as.character(x)))
  m <- regexpr("[-+]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:e[-+]?[0-9]+)?", z, perl = TRUE)
  ans <- rep(NA_real_, length(z)); ok <- !is.na(z) & m > 0
  ans[ok] <- as.numeric(regmatches(z, m))
  h <- !is.na(z) & grepl("(^|[^a-z])(h|hr|hrs|hour|hours)([^a-z]|$)", z, perl = TRUE)
  ans[h] <- ans[h] / 24
  ans
}
time_fields <- function(days) {
  baseline <- is.finite(days) & days == 0
  post <- is.finite(days) & days > 0
  endpoint <- rep(NA_real_, length(days))
  endpoint[baseline] <- 0
  endpoint[post] <- ceiling(days[post] * 2) / 2
  lower <- endpoint
  lower[post] <- endpoint[post] - 0.5
  fmt <- function(x) sub("\\.0$", "", sprintf("%.1f", x))
  label <- rep(NA_character_, length(days))
  label[baseline] <- "day 0"
  label[post] <- paste0("(", fmt(lower[post]), ", ", fmt(endpoint[post]), "]")
  data.frame(half_day = lower, time_label = label, time_order = endpoint)
}
flag <- function(x, yes, no) {
  z <- tolower(trimws(as.character(x))); y <- rep(NA_integer_, length(z))
  y[z %in% yes] <- 1L; y[z %in% no] <- 0L; y
}
read_metadata <- function() {
  bind_rows_base(lapply(DATASETS, function(ds) {
    path <- file.path(META_DIR, paste0(sub("_gene_expr$", "_meta", ds), ".csv"))
    if (!file.exists(path)) stop("Missing metadata: ", path)
    x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
    required <- c("geo_accession", "timepoint", "infection_group", "symptom_group", "pathogen")
    if (!all(required %in% names(x))) stop("Missing metadata columns: ", path)
    inf <- flag(x$infection_group,
      c("infected", "pos", "positive", "case", "virus", "challenge", "ill"),
      c("uninfected", "neg", "negative", "control", "mock", "healthy", "placebo", "baseline"))
    sym <- flag(x$symptom_group,
      c("symptomatic", "symptom", "symp", "yes", "y", "sick", "ill"),
      c("asymptomatic", "asymp", "no", "n", "healthy", "well"))
    indicator <- rep(NA_real_, nrow(x))
    indicator[!is.na(inf) & !is.na(sym) & inf == 1 & sym == 1] <- 1
    indicator[!is.na(inf) & !is.na(sym) & inf == 0 & sym == 0] <- 0
    candidates <- c("id", "subject_id", "participant_id", "participant id", "subject id",
      "participant", "subject", "individual_id", "patient_id", "donor_id")
    j <- match(candidates, tolower(names(x))); j <- j[!is.na(j)]
    data.frame(dataset = ds, sample = normalize_id(x$geo_accession),
      raw_time = as.character(x$timepoint), time_days = parse_days(x$timepoint),
      pathogen = toupper(trimws(x$pathogen)), indicator = indicator,
      subject = if (length(j)) trimws(as.character(x[[j[1]]])) else NA_character_,
      stringsAsFactors = FALSE)
  }))
}
prepare_metadata <- function(x) {
  required <- c("dataset", "sample", "raw_time", "pathogen", "indicator", "subject")
  if (!all(required %in% names(x))) stop("Missing required metadata fields.")
  x <- x[x$dataset %in% DATASETS, required]
  x$sample <- normalize_id(x$sample); x$pathogen <- toupper(trimws(x$pathogen))
  if (anyNA(x$sample) || any(!nzchar(x$sample))) stop("Missing metadata sample accession.")
  x$time_days <- parse_days(x$raw_time)
  x$subject <- as.character(x$subject); x$subject[x$subject == ""] <- NA_character_
  assert_unique(paste(x$dataset, x$sample), "metadata dataset/sample")
  if (any(!is.na(x$indicator) & !x$indicator %in% c(0, 1))) stop("Invalid clinical indicator.")
  x$eligibility <- "included"
  x$eligibility[!is.finite(x$indicator)] <- "other_or_unknown_clinical_group"
  x$eligibility[!x$pathogen %in% VIRUSES] <- "unknown_pathogen"
  x$eligibility[!is.finite(x$time_days)] <- "unparsed_time"
  early <- is.finite(x$time_days) & x$time_days < 0
  x$eligibility[early] <- "before_inoculation"
  late <- is.finite(x$time_days) & (x$time_days > MAX_DAY |
    (x$dataset %in% SPECIAL & x$time_days > SPECIAL_MAX_DAY))
  x$eligibility[late] <- "outside_manuscript_time_window"
  # A subject cannot change clinical outcome within a challenge cohort.
  known <- x[!is.na(x$subject) & is.finite(x$indicator), ]
  if (nrow(known)) {
    clinical <- split(known$indicator, paste(known$dataset, known$subject))
    if (any(vapply(clinical, function(v) length(unique(v)) > 1L, logical(1))))
      stop("A participant has conflicting clinical groups in metadata.")
  }
  x
}
read_score_matrix <- function(path) {
  x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (nrow(x) < 1L || ncol(x) < 2L) stop("Empty score matrix: ", path)
  cells <- trimws(as.character(x[[1]])); ids <- normalize_id(names(x)[-1])
  assert_unique(cells, path); assert_unique(ids, path)
  y <- as.matrix(data.frame(lapply(x[-1], function(v) {
    n <- suppressWarnings(as.numeric(v))
    if (any(is.na(n) & !is.na(v) & nzchar(trimws(as.character(v)))) )
      stop("Non-numeric score in ", path)
    n
  }), check.names = FALSE))
  dimnames(y) <- list(cells, ids); y
}
score_path <- function(directory, method, dataset) {
  file.path(directory, method, paste0(dataset,
    if (method == "xCell_v1") "_xcell_scores.csv" else "__LM22__spillover__xcell2_scores.csv"))
}
read_analysis_scores <- function(directory) {
  ans <- list(); n <- 0L
  for (method in METHODS) for (ds in DATASETS) {
    path <- score_path(directory, method, ds)
    if (!file.exists(path)) stop("Missing score file: ", path)
    y <- read_score_matrix(path)
    cells <- if (method == "xCell_v1") XCELL1_CELLS else XCELL2_CELLS
    if (!all(cells %in% rownames(y))) stop("Missing selected cells in ", path)
    y <- y[cells, , drop = FALSE]; n <- n + 1L
    ans[[n]] <- data.frame(dataset = ds, method = method,
      cell_type = rep(rownames(y), ncol(y)),
      sample = rep(colnames(y), each = nrow(y)), score = as.vector(y))
  }
  bind_rows_base(ans)
}
join_analysis <- function(scores, metadata) {
  keys <- c("dataset", "sample")
  if (anyNA(match(paste(scores$dataset, scores$sample), paste(metadata$dataset, metadata$sample))))
    stop("Some score samples have no metadata.")
  x <- merge(scores, metadata, by = keys, sort = FALSE)
  x <- x[x$eligibility == "included", ]
  if (!nrow(x)) stop("No eligible samples.")
  cbind(x, time_fields(x$time_days))
}

# Algebraically identical to lm(score ~ indicator) for a binary indicator.
fit_contrast <- function(g) {
  method <- g$method[1]
  g <- g[is.finite(g$score), ]
  a <- g$score[g$indicator == 1]; b <- g$score[g$indicator == 0]
  known <- !is.na(g$subject) & nzchar(g$subject)
  out <- data.frame(n_case = length(a), n_control = length(b), n_total = nrow(g),
    n_subject_missing = sum(!known), n_subject_known = length(unique(g$subject[known])),
    repeated_subject_in_bin = anyDuplicated(g$subject[known]) > 0,
    estimate = NA_real_, std_error = NA_real_, df = NA_real_, p_value = NA_real_, status = "ok")
  floor_score <- if (method == "xCell2_LM22") NUMERICAL_FLOOR_XCELL2 else 0
  if (!length(a) || !length(b)) out$status <- "missing_group"
  else if (nrow(g) <= 2) out$status <- "no_residual_degrees_of_freedom"
  else if (max(abs(g$score)) <= floor_score) out$status <- "all_at_or_below_numerical_floor"
  else if (sd(g$score) == 0) out$status <- "constant_scores"
  if (out$status != "ok") return(out)
  out$estimate <- mean(a) - mean(b); out$df <- length(a) + length(b) - 2
  rv <- (sum((a - mean(a))^2) + sum((b - mean(b))^2)) / out$df
  if (!is.finite(rv) || rv <= .Machine$double.eps * var(g$score)) {
    out$status <- "zero_or_numerically_degenerate_residual_variance"; return(out)
  }
  out$std_error <- sqrt(rv * (1 / length(a) + 1 / length(b)))
  out$p_value <- 2 * pt(-abs(out$estimate / out$std_error), df = out$df)
  out
}
pool_effects <- function(g) {
  h <- g[g$status == "ok" & is.finite(g$estimate) & is.finite(g$std_error) & g$std_error > 0, ]
  out <- data.frame(k_studies = nrow(h), studies = paste(h$dataset, collapse = ";"),
    n_case = sum(h$n_case), n_control = sum(h$n_control),
    estimate = NA_real_, se = NA_real_, z = NA_real_, p = NA_real_,
    ci_lo = NA_real_, ci_hi = NA_real_, Q = NA_real_, I2 = NA_real_,
    status = "no_estimable_study")
  if (nrow(h)) {
    s <- min(h$std_error); w <- (s / h$std_error)^2
    out$estimate <- sum(w * h$estimate) / sum(w); out$se <- s / sqrt(sum(w))
    out$z <- out$estimate / out$se; out$p <- 2 * pnorm(-abs(out$z))
    # Normal 95% confidence interval, including single-study strata.
    out$ci_lo <- out$estimate - 1.96 * out$se; out$ci_hi <- out$estimate + 1.96 * out$se
    out$status <- if (nrow(h) == 1) "single_study" else "fixed_effect_meta_analysis"
    if (nrow(h) > 1) {
      out$Q <- sum(((h$estimate - out$estimate) / h$std_error)^2)
      out$I2 <- if (out$Q > 0) max(0, (out$Q - nrow(h) + 1) / out$Q) * 100 else 0
    }
  }
  out
}
split_rows <- function(x, keys) split(x, interaction(x[keys], drop = TRUE, lex.order = TRUE))
analyze <- function(d, directory) {
  keys <- c("dataset", "method", "pathogen", "cell_type", "half_day", "time_label", "time_order")
  study <- bind_rows_base(lapply(split_rows(d, keys), function(g) cbind(g[1, keys], fit_contrast(g))))
  mk <- setdiff(keys, "dataset")
  pooled <- bind_rows_base(lapply(split_rows(study, mk), function(g) cbind(g[1, mk], pool_effects(g))))
  pooled$q_BH_within_method <- NA_real_
  for (method in METHODS) {
    j <- pooled$method == method & is.finite(pooled$p)
    pooled$q_BH_within_method[j] <- p.adjust(pooled$p[j], "BH")
  }
  # For k=1, provide exact study-level t inference as an explicitly separate column.
  pooled$single_study_p_t <- pooled$single_study_ci_lo_t <- pooled$single_study_ci_hi_t <- NA_real_
  for (i in which(pooled$k_studies == 1)) {
    j <- study$method == pooled$method[i] & study$pathogen == pooled$pathogen[i] &
      study$cell_type == pooled$cell_type[i] & study$time_label == pooled$time_label[i] & study$status == "ok"
    h <- study[j, ]
    pooled$single_study_p_t[i] <- h$p_value
    delta <- qt(.975, h$df) * h$std_error
    pooled$single_study_ci_lo_t[i] <- h$estimate - delta
    pooled$single_study_ci_hi_t[i] <- h$estimate + delta
  }
  pooled <- pooled[order(match(pooled$method, METHODS), pooled$cell_type,
    match(pooled$pathogen, VIRUSES), pooled$time_order), ]
  write_csv(study, file.path(directory, "per_study_estimates.csv"))
  write_csv(study[study$status != "ok", ], file.path(directory, "non_estimable_strata.csv"))
  write_csv(pooled, file.path(directory, "meta_fixed_by_virus_halfday_celltype.csv"))
  list(study = study, meta = pooled)
}
