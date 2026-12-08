#!/usr/bin/env Rscript
#SBATCH --job-name=supp_fig_1
#SBATCH --output=supp_fig_1.%j.out
#SBATCH --error=supp_fig_1.%j.err
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G

# Supplementary Figure 1. Run PCA separately for H1N1 DEE3 and H3N2 DEE2.
# Plot the same samples twice, colored by clinical group and by collection time.
# From the folder containing data/, run Rscript 03_supp_figure_1.R or, with R
# loaded on the cluster, sbatch 03_supp_figure_1.R. Figures go in output/figures/.

library(ggplot2)
library(cowplot)

expr_dir <- Sys.getenv("XCELL_V3_EXPR_DIR", "data/expression")
meta_dir <- Sys.getenv("XCELL_V3_META_DIR", "data/metadata")
fig_dir <- file.path(Sys.getenv("XCELL_V3_OUT_DIR", "output"), "figures")

cohort_pca <- function(cohort) {
  stem <- paste0("GSE73072_", cohort)
  expr_file <- file.path(expr_dir, paste0(stem, "_gene_expr_clean.csv"))
  meta_file <- file.path(meta_dir, paste0(stem, "_meta.csv"))
  meta <- read.csv(meta_file, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("geo_accession", "infection_group", "symptom_group", "timepoint")
  if (!all(required %in% names(meta))) stop("Missing metadata fields in ", meta_file)

  ids <- names(read.csv(expr_file, nrows = 0, check.names = FALSE))[-1]
  expr <- read.csv(expr_file, check.names = FALSE,
                   colClasses = c("character", rep("numeric", length(ids))))
  ids <- trimws(ids)
  meta$geo_accession <- trimws(meta$geo_accession)
  if (anyDuplicated(ids) || anyDuplicated(meta$geo_accession))
    stop("Duplicate sample accessions in ", cohort)
  idx <- match(ids, meta$geo_accession)
  if (anyNA(idx)) stop("Expression samples lack metadata in ", cohort)
  meta <- meta[idx, , drop = FALSE]

  infected <- tolower(trimws(meta$infection_group))
  symptoms <- tolower(trimws(meta$symptom_group))
  cases <- infected %in% "infected" & symptoms %in% "symptomatic"
  controls <- infected %in% "uninfected" & symptoms %in% "asymptomatic"
  if (!any(cases) || !any(controls)) stop("Missing clinical group in ", cohort)
  keep <- cases | controls
  day <- suppressWarnings(as.numeric(as.character(meta$timepoint[keep])))
  if (any(!is.finite(day))) stop("Expected collection time in days in ", meta_file)

  # Keep prechallenge and late samples. The 4.5-day cutoff is a color label here.
  x <- as.matrix(expr[-1L][, keep, drop = FALSE])
  genes <- !is.na(expr[[1L]]) & nzchar(trimws(expr[[1L]])) & rowSums(!is.finite(x)) == 0L
  if (sum(genes) < 2L || sum(keep) < 3L) stop("Too few genes or samples in ", cohort)
  fit <- prcomp(t(x[genes, , drop = FALSE]), center = TRUE, scale. = FALSE, rank. = 2L)
  pc <- fit$x
  late <- day > 4.5
  if (!any(late) || all(late)) stop("Expected samples on both sides of day 4.5 in ", cohort)

  # PCA signs are arbitrary. Orient the axes as in the manuscript figure.
  if (mean(pc[late, 1]) < mean(pc[!late, 1])) pc[, 1] <- -pc[, 1]
  if (mean(pc[cases[keep], 2]) < mean(pc[controls[keep], 2])) pc[, 2] <- -pc[, 2]

  message(sprintf("%s: %d samples (%d cases, %d controls), %d genes; %d after day 4.5",
                  cohort, sum(keep), sum(cases), sum(controls), sum(genes), sum(late)))
  data.frame(sample = ids[keep], PC1 = pc[, 1], PC2 = pc[, 2],
             status = ifelse(cases[keep], "Infected & Symptomatic", "Uninfected & Asymptomatic"),
             time = ifelse(late, "> 4.5 days", "<= 4.5 days"), row.names = NULL)
}

panel <- function(scores, title, field, colors, legend_title) {
  h1 <- title == "H1N1 DEE3"
  ggplot(scores, aes(PC1, PC2, colour = .data[[field]])) +
    geom_point(size = 1.35) +
    scale_colour_manual(values = colors, breaks = names(colors), name = legend_title) +
    scale_x_continuous(breaks = if (h1) c(-50, 0, 50) else c(-40, 0, 40, 80, 120)) +
    scale_y_continuous(breaks = if (h1) c(-25, 0, 25, 50) else c(-30, 0, 30, 60)) +
    expand_limits(y = if (h1) -25 else -45) +
    labs(title = title) +
    guides(colour = guide_legend(ncol = 1, title.position = "left")) +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(face = "bold"), axis.title = element_text(face = "bold"),
          axis.text = element_text(colour = "black", face = "bold"), axis.text.x = element_text(angle = 30, hjust = 1),
          legend.position = "bottom", legend.title = element_text(face = "bold"))
}

status_colors <- c("Infected & Symptomatic" = "red", "Uninfected & Asymptomatic" = "blue")
time_colors <- c("<= 4.5 days" = "orange", "> 4.5 days" = "#6A0DAD")
h1 <- cohort_pca("H1N1_DEE3")
h3 <- cohort_pca("H3N2_DEE2")
plots <- list(panel(h1, "H1N1 DEE3", "status", status_colors, "Status"),
              panel(h1, "H1N1 DEE3", "time", time_colors, "Time"),
              panel(h3, "H3N2 DEE2", "status", status_colors, "Status"),
              panel(h3, "H3N2 DEE2", "time", time_colors, "Time"))

set_null_device("agg")
top <- plot_grid(plots[[1]] + theme(legend.position = "none"),
                 plots[[2]] + theme(legend.position = "none"), ncol = 2, align = "h")
bottom <- plot_grid(plots[[3]], plots[[4]], ncol = 2, align = "h")
figure <- plot_grid(top, bottom, ncol = 1, rel_heights = c(1, 1.2))
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(fig_dir, "S1_Fig.tif"), figure, device = ragg::agg_tiff, compression = "lzw",
       width = 8.4, height = 7, units = "in", dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "S1_Fig.png"), figure, device = ragg::agg_png,
       width = 8.4, height = 7, units = "in", dpi = 170, bg = "white")
