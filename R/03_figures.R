# Draw manuscript Figures 1–7 and Supplementary Figures S3–S5 from the pooled estimates.
# Day 0 is shown separately. Later points mark the right end of each half-day interval.

cell_spec <- function(method, native, display) data.frame(method = method, cell_type = native,
  display = display, stringsAsFactors = FALSE)
v1 <- function(native, display = native) cell_spec("xCell_v1", native, display)
v2 <- function(native, display) cell_spec("xCell2_LM22", native, display)
figure_plan <- function() {
  main <- list(
    Fig1 = rbind(v1(c("DC", "pDC", "aDC")),
      v2("Dendritic cells resting", "Resting DC")),
    Fig2 = v1(c("Monocytes", "Neutrophils")),
    Fig3 = rbind(v1("NK cells"), v2(c("NK cells resting", "NK cells activated"),
      c("Resting NK cells", "Activated NK cells"))),
    Fig4 = v1(c("CD8+ T-cells", "CD8+ naive T-cells", "CD8+ Tcm", "CD8+ Tem"),
      c("CD8 T cells", "Naive CD8 T cells", "CD8 Tcm", "CD8 Tem")),
    Fig5 = v1(c("CD4+ T-cells", "Th1 cells", "Th2 cells"), c("CD4 T cells", "Th1 cells", "Th2 cells")),
    Fig6 = rbind(v1("CD4+ naive T-cells", "Naive CD4 T cells"),
      v2(c("T cells CD4 memory resting", "T cells CD4 memory activated"),
        c("Resting CD4 memory", "Activated CD4 memory")),
      v1(c("CD4+ Tcm", "CD4+ Tem"), c("CD4 Tcm", "CD4 Tem"))),
    Fig7 = v1(c("B-cells", "naive B-cells", "Memory B-cells", "Plasma cells"),
      c("B cells", "Naive B cells", "Memory B cells", "Plasma cells")))
  supplementary <- list(
    dendritic = v1(c("cDC", "iDC")),
    T_NKT = v1(c("CD4+ memory T-cells", "Tregs", "NKT", "Tgd cells"),
      c("CD4 memory T cells", "Regulatory T cells", "NKT cells", "Gamma-delta T cells")),
    B = v1("Class-switched memory B-cells", "Class-switched memory B"))
  identity <- function(x) paste(x$method, x$cell_type)
  used <- unlist(lapply(main, identity), use.names = FALSE)
  # Automatic subtraction protects against duplicated main/supplement panels
  # if the main plan is changed later.
  supplementary <- lapply(supplementary, function(x) x[!identity(x) %in% used, , drop = FALSE])
  supplementary <- supplementary[vapply(supplementary, nrow, integer(1)) > 0]
  names(supplementary) <- paste0("S", seq_along(supplementary) + SUPPLEMENT_START - 1L, "_Fig")
  plans <- c(main, supplementary)
  shown <- unlist(lapply(plans, identity), use.names = FALSE)
  plotted_v1 <- setdiff(XCELL1_CELLS, "pro B-cells")
  plotted_lm22 <- setdiff(XCELL2_CELLS, "Dendritic cells activated")
  expected <- c(paste("xCell_v1", plotted_v1), paste("xCell2_LM22", plotted_lm22))
  if (anyDuplicated(shown) || !setequal(shown, expected)) stop("Figure plan duplicates or omits a selected signature.")
  plans
}
format_y <- function(x) {
  largest <- max(abs(x), na.rm = TRUE)
  if (!is.finite(largest)) return(as.character(x))
  if (largest != 0 && (largest < .001 || largest >= 1000))
    format(x, digits = 2, scientific = TRUE, trim = TRUE)
  else format(x, digits = 2, scientific = FALSE, trim = TRUE)
}
plot_cell <- function(meta, spec, panel_letter, limits, breaks) {
  d <- meta[meta$method == spec$method & meta$cell_type == spec$cell_type, ]
  if (!nrow(d)) stop("Missing selected signature: ", spec$cell_type)
  d$pathogen <- factor(d$pathogen, levels = VIRUSES)
  d <- d[order(d$pathogen, d$time_order), ]
  good <- d[is.finite(d$estimate) & is.finite(d$ci_lo) & is.finite(d$ci_hi), ]
  segments <- lapply(split(good, good$pathogen, drop = TRUE), function(g) {
    if (nrow(g) < 2L) return(NULL)
    h <- g[-nrow(g), ]; h$xend <- g$time_order[-1]; h$yend <- g$estimate[-1]
    h
  })
  segments <- bind_rows_base(segments[!vapply(segments, is.null, logical(1))])
  title <- paste0(panel_letter, "  ", spec$display)
  p <- ggplot2::ggplot(d, ggplot2::aes(time_order, estimate)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", linewidth = .25, color = "grey55") +
    ggplot2::geom_errorbar(data = good, ggplot2::aes(ymin = ci_lo, ymax = ci_hi),
      width = .05, linewidth = .25) +
    ggplot2::geom_point(data = good, size = .9, shape = 16) +
    ggplot2::facet_wrap(~pathogen, ncol = 1, scales = "fixed", strip.position = "right", drop = FALSE) +
    ggplot2::scale_x_continuous(limits = limits, breaks = breaks, expand = ggplot2::expansion(mult = .02)) +
    ggplot2::scale_y_continuous(breaks = function(limits) pretty(limits, n = 4), labels = format_y,
      expand = ggplot2::expansion(mult = .12)) +
    ggplot2::labs(title = title, x = NULL, y = NULL) +
    ggplot2::theme_classic(base_size = 8, base_family = FIGURE_FONT) +
    ggplot2::theme(axis.text = ggplot2::element_text(size = 8, color = "black"),
      plot.title = ggplot2::element_text(size = 8, face = "bold", hjust = 0),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 8, face = "bold", color = "black"),
      panel.spacing.y = grid::unit(.8, "lines"),
      axis.line = ggplot2::element_line(linewidth = .25),
      axis.ticks = ggplot2::element_line(linewidth = .25),
      axis.ticks.length = grid::unit(1, "mm"),
      plot.margin = ggplot2::margin(2, 3, 2, 2))
  if (nrow(segments)) p <- p + ggplot2::geom_segment(data = segments,
    ggplot2::aes(xend = xend, yend = yend), linewidth = .25)
  p
}
draw_figure <- function(meta, spec) {
  limits <- range(c(0, meta$time_order[is.finite(meta$time_order)]))
  breaks <- seq.int(ceiling(limits[1]), floor(limits[2]))
  n <- nrow(spec); columns <- if (n %in% c(2, 4)) 2L else min(n, 3L)
  rows <- ceiling(n / columns)
  # US Letter with 1-inch margins provides a 6.5-by-9-inch figure area.
  width <- if (n == 1L) 4.5 else 6.5
  # Keep the left margin and y-axis label position fixed in inches.
  left <- .3375 / width
  panels <- lapply(seq_len(n), function(i) plot_cell(meta, spec[i, ], LETTERS[i], limits, breaks))
  # Five signatures occupy a 3+2 arrangement; four occupy 2+2.
  # Keep text at 8 points when rendering at the final figure size.
  core <- cowplot::plot_grid(plotlist = panels, ncol = columns, align = "hv", axis = "tblr")
  canvas <- cowplot::ggdraw() +
    cowplot::draw_plot(core, x = left, y = .045, width = 1 - left, height = .955) +
    cowplot::draw_label("Time after inoculation (days, interval endpoint)", x = (1 + left) / 2, y = .012,
      size = 8, fontfamily = FIGURE_FONT) +
    cowplot::draw_label("Estimated enrichment-score group coefficient (\u03b2)",
      x = .09 / width, y = .52, angle = 90, size = 8, fontfamily = FIGURE_FONT)
  list(plot = canvas, width = width, height = if (rows == 1) 6.2 else 8.5)
}
check_figure_environment <- function() {
  needed <- c("ggplot2", "cowplot", "ragg")
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing figure packages: ", paste(missing, collapse = ", "))
  if (!capabilities("cairo")) stop("This R build needs Cairo PDF support for vector export.")
  invisible(TRUE)
}
save_figures <- function(meta, directory) {
  bins <- time_fields(meta$time_order)
  if (!isTRUE(all(meta$time_order == bins$time_order & meta$time_label == bins$time_label)))
    stop("Figures require day 0 and right-closed half-day intervals. Run analysis mode to refit the estimates.")
  check_figure_environment()
  old_device <- cowplot::set_null_device("agg")
  on.exit(cowplot::set_null_device(old_device), add = TRUE)
  plans <- figure_plan(); manifest <- list(); maps <- list(); legends <- character()
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  for (name in names(plans)) {
    spec <- plans[[name]]; maps[[name]] <- data.frame(figure = name, panel = LETTERS[seq_len(nrow(spec))], spec)
    f <- draw_figure(meta, spec)
    target <- file.path(directory, paste0(name, ".tif"))
    ggplot2::ggsave(target, f$plot, device = ragg::agg_tiff, compression = "lzw",
      width = f$width, height = f$height, units = "in", dpi = FIGURE_DPI, bg = "white")
    ggplot2::ggsave(file.path(directory, paste0(name, ".png")), f$plot,
      device = ragg::agg_png, width = f$width, height = f$height, units = "in", dpi = 150, bg = "white")
    ggplot2::ggsave(file.path(directory, paste0(name, ".pdf")), f$plot,
      device = grDevices::cairo_pdf, family = FIGURE_FONT,
      width = f$width, height = f$height, units = "in", bg = "white")
    mb <- file.info(target)$size / 1e6
    manifest[[name]] <- data.frame(figure = name, filename = basename(target),
      width_in = f$width, height_in = f$height, dpi = FIGURE_DPI,
      font = FIGURE_FONT, minimum_font_pt = 8, tiff_MB = mb, under_10_MB = mb < 10)
    id <- if (startsWith(name, "S")) paste0(sub("_Fig$", "", name), " Fig.") else paste0("Fig ", sub("Fig", "", name), ".")
    panels <- paste0(LETTERS[seq_len(nrow(spec))], ", ", spec$display, " (",
      ifelse(spec$method == "xCell_v1", "xCell v1.1", "xCell2 LM22"), ")", collapse = "; ")
    legends <- c(legends, paste(id, panels),
      "Points show estimated enrichment-score group coefficients (\u03b2) for symptomatic infected (Sx/Inf) participants, with asymptomatic uninfected (Asx/Uninf) participants as the reference group. When multiple cohorts contribute, points show \u03b2 estimates pooled by inverse-variance fixed-effect meta-analysis. When one cohort contributes, as for RSV, points show that cohort's \u03b2 estimate. Error bars indicate nominal 95% confidence intervals. For each cell signature, the H1N1, H3N2, HRV, and RSV rows share a y-axis scale. Day 0 is shown separately. Subsequent estimates are plotted at the right endpoints of half-day intervals (0, 0.5], (0.5, 1], and so on. Horizontal dashed lines mark zero difference. Lines connect successive available estimates from day 0 onward. Bins without a point lack an estimable contrast. Data underlying each panel are provided in the source-data CSV files.", "")
    source <- merge(meta, spec[c("method", "cell_type")], by = c("method", "cell_type"))
    write_csv(source, file.path(directory, "source_data", paste0(name, ".csv")))
    say("Saved %s (%d signatures).", name, nrow(spec))
  }
  write_csv(bind_rows_base(maps), file.path(directory, "figure_panel_map.csv"))
  write_csv(bind_rows_base(manifest), file.path(directory, "figure_file_checks.csv"))
  writeLines(legends, file.path(directory, "figure_legends.txt"))
  if (any(!bind_rows_base(manifest)$under_10_MB)) stop("A TIFF exceeds the PLOS file-size limit; inspect figure_file_checks.csv.")
}
