# Plot rendering: overlay odds plot and barplot

METHOD_COLORS <- c(
  "KDE-LLR"               = "black",
  "Pejaver (k-NN)"        = "#7570B3",
  "Brnich (OddsPath)"     = "#D95F02",
  "Zeiberg (skew-normal)" = "#1B9E77"
)

# ---- Overlay odds plot -------------------------------------------------------

#' @param curves_list  Named list of data frames with columns (score, log10lr, method).
#'                     KDE and Pejaver use geom_line; Brnich uses step_xy.
#' @param brnich_step  Data frame from build_brnich()$step_xy (NULL if not selected)
#' @param brnich_vlines Named vector c(ind_left, ind_right) for dashed vlines
#' @param df_ref       Reference data frame for density strip
#' @param score_col    Name of score column
#' @param x_range      c(min, max)
#' @param high_is_pathogenic Logical
make_overlay_plot <- function(curves_list, brnich_step = NULL, brnich_vlines = NULL,
                               df_ref, score_col,
                               x_range, high_is_pathogenic) {
  # Combine continuous curves
  continuous_df <- dplyr::bind_rows(curves_list)

  # y limits from all curves + brnich
  all_y <- continuous_df$log10lr
  if (!is.null(brnich_step)) all_y <- c(all_y, brnich_step$y)
  all_y <- all_y[is.finite(all_y)]
  y_lim <- if (length(all_y) > 0)
    range(all_y) + c(-0.3, 0.3)
  else c(-3, 3)

  ref_df <- data.frame(
    yintercept = LLR_THRESHOLDS,
    label = c("BS (strong)", "BS (support)", "PS (support)", "PS (moderate)", "PS (strong)", "PVS")
  )

  p <- ggplot2::ggplot() +
    # Background bands
    ggplot2::geom_rect(
      data = BAND_DF,
      ggplot2::aes(ymin = ymin, ymax = ymax, xmin = -Inf, xmax = Inf, fill = fill),
      alpha = 0.45, inherit.aes = FALSE
    ) +
    ggplot2::scale_fill_identity() +
    # Reference threshold lines
    ggplot2::geom_hline(
      data = ref_df,
      ggplot2::aes(yintercept = yintercept),
      linetype = "dotted", color = "grey50", linewidth = 0.4
    ) +
    ggplot2::geom_hline(yintercept = 0, color = "grey60", linewidth = 0.4)

  # Continuous method curves (KDE, Pejaver)
  if (nrow(continuous_df) > 0L) {
    p <- p + ggplot2::geom_line(
      data = continuous_df,
      ggplot2::aes(x = score, y = log10lr, color = method),
      linewidth = 0.9, na.rm = TRUE
    )
  }

  # Brnich step function
  if (!is.null(brnich_step)) {
    p <- p + ggplot2::geom_line(
      data = brnich_step,
      ggplot2::aes(x = x, y = y, color = method),
      linewidth = 0.9
    )
  }

  # Brnich indeterminate boundary vlines
  if (!is.null(brnich_vlines) && any(is.finite(brnich_vlines))) {
    p <- p + ggplot2::geom_vline(
      xintercept = brnich_vlines[is.finite(brnich_vlines)],
      linetype = "dashed", color = "grey40", linewidth = 0.5
    )
  }

  p <- p +
    ggplot2::scale_color_manual(name = "Method", values = METHOD_COLORS) +
    ggplot2::scale_y_continuous(
      name   = "Likelihood ratio (odds of pathogenicity)",
      breaks = LR_AXIS_BREAKS,
      labels = LR_AXIS_LABELS
    ) +
    ggplot2::coord_cartesian(ylim = y_lim) +
    ggplot2::labs(
      x        = score_col,
      subtitle = paste0(
        "Direction: ",
        if (high_is_pathogenic) "higher score → more pathogenic"
        else "lower score → more pathogenic"
      )
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      legend.position = "top",
      axis.title.x    = ggplot2::element_blank(),
      axis.text.x     = ggplot2::element_blank(),
      axis.ticks.x    = ggplot2::element_blank()
    )

  # Density strip
  pos_label <- "P/LP"
  neg_label <- "B/LB"
  strip_colors <- c("P/LP" = "#FF6666", "B/LB" = "dodgerblue")

  p_strip <- ggplot2::ggplot(
    df_ref[!is.na(df_ref[[score_col]]), ],
    ggplot2::aes(x = .data[[score_col]], color = .data[[".label"]])
  ) +
    ggplot2::geom_segment(
      ggplot2::aes(xend = .data[[score_col]], y = 0, yend = 1),
      alpha = 0.3, linewidth = 0.4
    ) +
    ggplot2::scale_color_manual(values = strip_colors, guide = "none") +
    ggplot2::scale_x_continuous(name = score_col) +
    ggplot2::coord_cartesian(xlim = x_range) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      axis.title.y = ggplot2::element_blank(),
      axis.text.y  = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      panel.grid   = ggplot2::element_blank()
    )

  patchwork::wrap_plots(p, p_strip, ncol = 1, heights = c(5, 1))
}


# ---- Barplot (stacked strips) ------------------------------------------------

#' @param strips_list  Named list, each element is a data frame (xmin, xmax, category).
#'                     Names are used as strip labels (bottom-to-top order).
#' @param kde_curve_df Data frame (score, log10lr) for curve overlay on KDE strip (or NULL)
#' @param x_range      c(min, max)
#' @param score_col    For x-axis label
#' @param high_is_pathogenic Logical
make_barplot <- function(strips_list, kde_curve_df = NULL,
                          x_range, score_col, high_is_pathogenic,
                          llr_breaks = LLR_THRESHOLDS) {
  strip_height <- 1
  n_strips     <- length(strips_list)
  method_names <- names(strips_list)

  # Stack strips: bottom strip = index 1
  intervals_all <- dplyr::bind_rows(lapply(seq_along(strips_list), function(i) {
    df <- strips_list[[i]]
    df$fill_key <- factor(df$category, levels = UNIFIED_LEVELS)
    df$ymin     <- (i - 1) * strip_height
    df$ymax     <- i * strip_height
    df$method   <- method_names[i]
    df
  }))

  # LLR curve scaled into bottom strip (strip 1)
  if (!is.null(kde_curve_df) && nrow(kde_curve_df) > 0L) {
    llr_min <- min(c(-3, llr_breaks), na.rm = TRUE)
    llr_max <- max(c( 3, llr_breaks), na.rm = TRUE)
    clamp01  <- function(z) pmin(1, pmax(0, (z - llr_min) / (llr_max - llr_min)))
    kde_curve_df$y_plot <- clamp01(kde_curve_df$log10lr) * strip_height
    # threshold lines within bottom strip
    thr_df <- data.frame(
      y_plot = clamp01(llr_breaks) * strip_height,
      llr    = llr_breaks
    )
  } else {
    kde_curve_df <- NULL
    thr_df       <- NULL
  }

  # Strip labels on left
  label_df <- data.frame(
    label = method_names,
    x     = x_range[1] - 0.11 * diff(x_range),
    y     = seq_len(n_strips) - 0.5,
    stringsAsFactors = FALSE
  )

  sep_df <- data.frame(y = seq_len(n_strips - 1L))

  p <- ggplot2::ggplot() +
    ggplot2::geom_rect(
      data = intervals_all,
      ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill_key),
      color = NA, alpha = 0.9
    ) +
    ggplot2::scale_fill_manual(
      values = UNIFIED_COLORS,
      breaks = UNIFIED_LEVELS,
      labels = UNIFIED_LEVELS,
      drop   = FALSE,
      name   = "Evidence category"
    )

  if (!is.null(kde_curve_df)) {
    p <- p +
      ggplot2::geom_segment(
        data = thr_df,
        ggplot2::aes(x = x_range[1], xend = x_range[2], y = y_plot, yend = y_plot),
        linetype = "dotted", color = "grey40", linewidth = 0.4
      ) +
      ggplot2::geom_line(
        data = kde_curve_df,
        ggplot2::aes(x = score, y = y_plot),
        color = "black", linewidth = 0.7, na.rm = TRUE
      )
  }

  p <- p +
    ggplot2::geom_hline(
      data = sep_df,
      ggplot2::aes(yintercept = y),
      color = "black", linewidth = 0.6
    ) +
    ggplot2::geom_text(
      data = label_df,
      ggplot2::aes(x = x, y = y, label = label),
      hjust = 1, vjust = 0.5, fontface = "bold", size = 4,
      inherit.aes = FALSE
    ) +
    ggplot2::coord_cartesian(
      xlim   = c(x_range[1] - 0.13 * diff(x_range), x_range[2]),
      ylim   = c(0, n_strips * strip_height),
      expand = FALSE,
      clip   = "off"
    ) +
    ggplot2::labs(
      x        = score_col,
      y        = NULL,
      subtitle = paste0(
        "Direction: ",
        if (high_is_pathogenic) "higher score → more pathogenic"
        else "lower score → more pathogenic"
      )
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      axis.text.y        = ggplot2::element_blank(),
      axis.ticks.y       = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor.y = ggplot2::element_blank(),
      plot.margin        = ggplot2::margin(5.5, 5.5, 5.5, 110)
    )

  p
}
