# Zeiberg skew-normal LR+ — R port using the sn package
#
# Model: 2-component shared skew-normal mixture with per-class weight vectors,
# matching the Python mave_calibration structure.
#   f_P(x) = w_P[1]*dsn(x; p1) + w_P[2]*dsn(x; p2)
#   f_B(x) = w_B[1]*dsn(x; p1) + w_B[2]*dsn(x; p2)
# Components p1, p2 are shared; class-specific weights W[class, component].
#
# Monotonicity constraint on log(f_P/f_B) applied post-hoc via
# pool-adjacent-violators (isoreg), approximating the Python binary-search
# constrained EM.

build_zeiberg <- function(pos_scores, neg_scores, n_grid = 500L,
                           K = 2L, max_iter = 100L, tol = 1e-5) {
  if (length(pos_scores) < 5L || length(neg_scores) < 5L)
    stop("Zeiberg: need at least 5 P/LP and 5 B/LB variants.")

  all_scores <- c(pos_scores, neg_scores)
  n_P  <- length(pos_scores)
  n_B  <- length(neg_scores)
  n    <- n_P + n_B
  is_P <- c(rep(TRUE, n_P), rep(FALSE, n_B))

  # ── Initialise K=2 components via k-means ──────────────────────────────────
  set.seed(42L)
  km  <- suppressWarnings(kmeans(all_scores, centers = K, nstart = 10L))
  ord <- order(km$centers)  # sort components by ascending center

  params <- vector("list", K)  # each: named vec c(xi=, omega=, alpha=)
  for (k in seq_len(K)) {
    cl_scores <- all_scores[km$cluster == ord[k]]
    if (length(cl_scores) < 5L)
      cl_scores <- rnorm(20L, km$centers[ord[k]], sd(all_scores) / (K + 1L))
    fit_k <- tryCatch(
      sn::selm(cl_scores ~ 1, family = "SN"),
      error = function(e) NULL
    )
    if (is.null(fit_k)) {
      params[[k]] <- c(xi    = unname(km$centers[ord[k]]),
                       omega = max(sd(all_scores) / K, 1e-4),
                       alpha = 0)
    } else {
      params[[k]] <- coef(fit_k, "DP")
    }
  }

  # Initial weights: equal within each class (2 rows = P/LP and B/LB)
  W <- matrix(1 / K, nrow = 2L, ncol = K)

  log_lik_prev <- -Inf

  # ── EM iterations ──────────────────────────────────────────────────────────
  for (iter in seq_len(max_iter)) {

    # E-step: R[i, k] = unnormalised responsibility of component k for obs i
    R <- matrix(0, nrow = n, ncol = K)
    for (k in seq_len(K)) {
      dp <- params[[k]]
      d  <- sn::dsn(all_scores,
                    xi    = unname(dp[1L]),
                    omega = unname(dp["omega"]),
                    alpha = unname(dp["alpha"]))
      w_ik   <- ifelse(is_P, W[1L, k], W[2L, k])
      R[, k] <- w_ik * pmax(d, 0)
    }
    R_sum <- rowSums(R)
    R_sum[R_sum < 1e-300] <- 1e-300
    R <- R / R_sum  # normalise to posterior probabilities

    log_lik <- sum(log(R_sum))

    # M-step: update class weights
    W[1L, ] <- colMeans(R[ is_P, , drop = FALSE])
    W[2L, ] <- colMeans(R[!is_P, , drop = FALSE])
    W[1L, ] <- W[1L, ] / sum(W[1L, ])
    W[2L, ] <- W[2L, ] / sum(W[2L, ])

    # M-step: update component params via weighted skew-normal MLE
    for (k in seq_len(K)) {
      wts <- R[, k]
      if (sum(wts > 1e-8) < 5L) next
      fit_k <- tryCatch(
        sn::selm(all_scores ~ 1, family = "SN", weights = wts),
        error = function(e) NULL
      )
      if (!is.null(fit_k)) {
        dp_new <- coef(fit_k, "DP")
        if (all(is.finite(dp_new)) && dp_new["omega"] > 1e-8)
          params[[k]] <- dp_new
      }
    }

    if (is.finite(log_lik) && abs(log_lik - log_lik_prev) < tol) break
    log_lik_prev <- log_lik
  }

  # ── Grid and mixture densities ─────────────────────────────────────────────
  x_range <- range(all_scores, na.rm = TRUE)
  pad     <- 0.15 * diff(x_range)
  xs      <- seq(x_range[1] - pad, x_range[2] + pad, length.out = n_grid)

  f_P <- numeric(n_grid)
  f_B <- numeric(n_grid)
  for (k in seq_len(K)) {
    dp <- params[[k]]
    dk <- sn::dsn(xs,
                  xi    = unname(dp[1L]),
                  omega = unname(dp["omega"]),
                  alpha = unname(dp["alpha"]))
    f_P <- f_P + W[1L, k] * dk
    f_B <- f_B + W[2L, k] * dk
  }

  eps         <- 1e-10
  log10lr_raw <- log10((f_P + eps) / (f_B + eps))

  # ── Monotonicity constraint (pool-adjacent-violators) ─────────────────────
  # Approximates the Python binary-search constrained EM guarantee.
  log10lr     <- log10lr_raw
  finite_mask <- is.finite(log10lr_raw)
  if (sum(finite_mask) > 1L) {
    xs_fin  <- xs[finite_mask]
    lr_fin  <- log10lr_raw[finite_mask]
    dir_cor <- suppressWarnings(cor(xs_fin, lr_fin, use = "complete.obs"))
    if (is.finite(dir_cor) && dir_cor >= 0) {
      log10lr[finite_mask] <- isoreg(xs_fin, lr_fin)$yf
    } else {
      log10lr[finite_mask] <- -isoreg(xs_fin, -lr_fin)$yf
    }
  }

  list(
    curve_df = data.frame(
      score   = xs,
      log10lr = log10lr,
      f_P     = f_P,
      f_B     = f_B,
      method  = "Zeiberg (skew-normal)",
      stringsAsFactors = FALSE
    ),
    x_range = x_range
  )
}

# Threshold crossings table for the Zeiberg curve
zeiberg_crossings_table <- function(zei_result) {
  df <- zei_result$curve_df[is.finite(zei_result$curve_df$log10lr), ]
  if (nrow(df) < 2L) return(NULL)
  llr_fun   <- approxfun(df$score, df$log10lr, rule = 2L)
  x_range   <- range(df$score)
  crossings <- find_llr_crossings(llr_fun, LLR_THRESHOLDS, x_range)
  label_map <- c(
    "-1.27" = "BS (strong)",
    "-0.32" = "BS (supporting)",
     "0.32" = "PS (supporting)",
     "0.64" = "PS (moderate)",
     "1.27" = "PS (strong)",
     "2.54" = "PVS"
  )
  out <- crossings[!is.na(crossings$crossing_score), ]
  if (nrow(out) == 0L) return(data.frame(evidence = character(), llr_threshold = numeric(), score_threshold = numeric()))
  out$evidence        <- label_map[as.character(out$llr_threshold)]
  out$score_threshold <- round(out$crossing_score, 4L)
  out[, c("evidence", "llr_threshold", "score_threshold")]
}

# Three-panel plot: LR curve (top) / fitted mixture densities (middle) / density strip (bottom)
make_zeiberg_triplot <- function(zei_result, df_ref, score_col,
                                  pos_label = "P/LP", neg_label = "B/LB") {
  curve_df   <- zei_result$curve_df
  lr_df      <- curve_df[is.finite(curve_df$log10lr), ]
  x_range    <- range(lr_df$score)

  density_df <- dplyr::bind_rows(
    data.frame(score = curve_df$score, density = curve_df$f_P,
               group = pos_label, stringsAsFactors = FALSE),
    data.frame(score = curve_df$score, density = curve_df$f_B,
               group = neg_label, stringsAsFactors = FALSE)
  )
  density_df <- density_df[is.finite(density_df$density), ]

  group_cols <- c("#FF6666", "dodgerblue")
  names(group_cols) <- c(pos_label, neg_label)

  y_lim  <- range(lr_df$log10lr) + c(-0.2, 0.2)
  ref_df <- data.frame(yintercept = LLR_THRESHOLDS)

  # ── Panel 1: LR curve ──────────────────────────────────────────────────────
  p_lr <- ggplot2::ggplot() +
    ggplot2::geom_rect(
      data = BAND_DF,
      ggplot2::aes(ymin = ymin, ymax = ymax, xmin = -Inf, xmax = Inf, fill = fill),
      alpha = 0.18, inherit.aes = FALSE
    ) +
    ggplot2::scale_fill_identity() +
    ggplot2::geom_hline(
      data = ref_df,
      ggplot2::aes(yintercept = yintercept),
      linetype = "dotted", color = "grey50", linewidth = 0.35
    ) +
    ggplot2::geom_hline(yintercept = 0, color = "grey60", linewidth = 0.35) +
    ggplot2::geom_line(
      data = lr_df,
      ggplot2::aes(x = score, y = log10lr),
      color = "black", linewidth = 0.9
    ) +
    ggplot2::scale_x_continuous(limits = x_range, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(
      name   = "LR (odds of pathogenicity)",
      breaks = LR_AXIS_BREAKS,
      labels = LR_AXIS_LABELS
    ) +
    ggplot2::coord_cartesian(xlim = x_range, ylim = y_lim) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      axis.title.x = ggplot2::element_blank(),
      axis.text.x  = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      plot.margin  = ggplot2::margin(4, 4, 0, 4)
    )

  # ── Panel 2: Fitted mixture densities ─────────────────────────────────────
  p_dens <- ggplot2::ggplot(
    density_df,
    ggplot2::aes(x = score, y = density, fill = group, color = group)
  ) +
    ggplot2::geom_area(alpha = 0.25, position = "identity") +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::scale_fill_manual(name = NULL, values = group_cols) +
    ggplot2::scale_color_manual(name = NULL, values = group_cols) +
    ggplot2::scale_x_continuous(limits = x_range, expand = c(0, 0)) +
    ggplot2::labs(y = "Density") +
    ggplot2::coord_cartesian(xlim = x_range) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      legend.position = "top",
      axis.title.x    = ggplot2::element_blank(),
      axis.text.x     = ggplot2::element_blank(),
      axis.ticks.x    = ggplot2::element_blank(),
      plot.margin     = ggplot2::margin(0, 4, 0, 4)
    )

  # ── Panel 3: Density strip ─────────────────────────────────────────────────
  strip_ref <- df_ref[!is.na(df_ref[[score_col]]), ]
  p_strip <- ggplot2::ggplot(
    strip_ref,
    ggplot2::aes(x = .data[[score_col]], color = .data[[".label"]])
  ) +
    ggplot2::geom_segment(
      ggplot2::aes(xend = .data[[score_col]], y = 0, yend = 1),
      alpha = 0.30, linewidth = 0.4
    ) +
    ggplot2::scale_color_manual(values = group_cols, guide = "none") +
    ggplot2::scale_x_continuous(name = score_col, limits = x_range, expand = c(0, 0)) +
    ggplot2::coord_cartesian(xlim = x_range) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      axis.title.y = ggplot2::element_blank(),
      axis.text.y  = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      panel.grid   = ggplot2::element_blank(),
      plot.margin  = ggplot2::margin(0, 4, 4, 4)
    )

  patchwork::wrap_plots(p_lr, p_dens, p_strip, ncol = 1L, heights = c(2, 3, 1))
}
