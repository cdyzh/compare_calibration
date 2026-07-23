# Shared constants and utility functions used across all calibration methods

LLR_THRESHOLDS <- c(-1.27, -0.32, 0.32, 0.64, 1.27, 2.54)
#LLR_THRESHOLDS <- llrThresholds(optiLLR(0.1))

UNIFIED_LEVELS <- c(
  "benign_vstrong", "benign_strong", "benign_moderate", "benign_support",
  "none",
  "patho_support", "patho_moderate", "patho_strong", "patho_vstrong"
)

UNIFIED_COLORS <- c(
  "benign_vstrong"  = "#064bad",
  "benign_strong"   = "dodgerblue",
  "benign_moderate" = "#6BAED6",
  "benign_support"  = "lightblue",
  "none"            = "grey90",
  "patho_support"   = "#FFC0CB",
  "patho_moderate"  = "#FF9999",
  "patho_strong"    = "#FF6666",
  "patho_vstrong"   = "red"
)

# Background bands for overlay odds plot
BAND_DF <- data.frame(
  ymin = c(-Inf,  -1.27, -0.32, 0.32, 0.64, 1.27, 2.54),
  ymax = c(-1.27, -0.32,  0.32, 0.64, 1.27, 2.54,  Inf),
  fill = c("dodgerblue", "lightblue", "grey90", "#FFC0CB", "#FF9999", "#FF6666", "red"),
  stringsAsFactors = FALSE
)

LR_AXIS_BREAKS <- c(-2.54, -1.27, -0.64, -0.32, 0, 0.32, 0.64, 1.27, 2.54)
LR_AXIS_LABELS <- c("1/350", "1/18.7", "1/4.3", "1/2.1", "1", "2.1", "4.3", "18.7", "350")

# ---- Utilities ---------------------------------------------------------------

monotonise_llr <- function(df) {
  df <- df[order(df$score), ]
  valid <- is.finite(df$log10lr)
  if (sum(valid) < 2L) return(df)
  cc <- suppressWarnings(cor(df$score[valid], df$log10lr[valid], method = "spearman"))
  is_inv <- is.finite(cc) && cc < 0
  vals <- df$log10lr[valid]
  df$log10lr[valid] <- if (is_inv) rev(isoreg(rev(vals))$yf) else isoreg(vals)$yf
  df
}

infer_direction <- function(llr_fun, x_range) {
  xs <- seq(x_range[1], x_range[2], length.out = 300)
  cc <- suppressWarnings(cor(xs, llr_fun(xs), use = "complete.obs"))
  is.finite(cc) && cc > 0
}

find_llr_crossings <- function(llr_fun, thresholds, x_range, grid_n = 8000) {
  xs  <- seq(x_range[1], x_range[2], length.out = grid_n)
  ys  <- llr_fun(xs)
  out <- list()
  for (T in thresholds) {
    fvals <- ys - T
    sgn   <- sign(fvals)
    idx   <- which(sgn[-length(sgn)] * sgn[-1] < 0)
    if (length(idx) == 0) {
      out[[length(out) + 1]] <- data.frame(llr_threshold = T, crossing_score = NA_real_)
      next
    }
    for (i in idx) {
      root <- tryCatch(
        uniroot(function(x) llr_fun(x) - T, lower = xs[i], upper = xs[i + 1])$root,
        error = function(e) NA_real_
      )
      out[[length(out) + 1]] <- data.frame(llr_threshold = T, crossing_score = root)
    }
  }
  dplyr::bind_rows(out) %>% dplyr::arrange(llr_threshold, crossing_score)
}

llr_to_category <- function(v) {
  dplyr::case_when(
    !is.finite(v) ~ "none",
    v >= 2.54     ~ "patho_vstrong",
    v >= 1.27     ~ "patho_strong",
    v >= 0.64     ~ "patho_moderate",
    v >= 0.32     ~ "patho_support",
    v > -0.32     ~ "none",
    v > -1.27     ~ "benign_support",
    TRUE          ~ "benign_strong"
  )
}

# Build (xmin, xmax, category) intervals from a log10(LR) function
llr_intervals_from_fun <- function(llr_fun, crossings_df, x_range) {
  all_cuts <- crossings_df %>%
    dplyr::filter(llr_threshold %in% LLR_THRESHOLDS, !is.na(crossing_score)) %>%
    dplyr::pull(crossing_score) %>% unique() %>% sort()
  all_cuts <- all_cuts[all_cuts > x_range[1] & all_cuts < x_range[2]]
  edges    <- c(x_range[1], all_cuts, x_range[2])
  n        <- length(edges) - 1L
  data.frame(
    xmin     = edges[seq_len(n)],
    xmax     = edges[seq_len(n) + 1L],
    category = vapply(seq_len(n), function(i) {
      llr_to_category(llr_fun((edges[i] + edges[i + 1L]) / 2))
    }, character(1L)),
    stringsAsFactors = FALSE
  )
}

# Convert a (score, log10lr) data frame curve to categorical intervals
curve_to_intervals <- function(curve_df) {
  df <- curve_df[order(curve_df$score), ]
  df <- df[is.finite(df$log10lr), ]
  if (nrow(df) < 2L) return(NULL)
  x_range <- c(df$score[1L], df$score[nrow(df)])
  llr_fun  <- approxfun(df$score, df$log10lr, rule = 2L)
  crossings <- find_llr_crossings(llr_fun, LLR_THRESHOLDS, x_range, grid_n = 4000L)
  llr_intervals_from_fun(llr_fun, crossings, x_range)
}

# Parse uploaded CSV into pos/neg score vectors and a reference data frame
parse_input <- function(df, score_col, label_col, pos_label = "P/LP", neg_label = "B/LB") {
  df$.label <- dplyr::case_when(
    grepl(pos_label, df[[label_col]], fixed = TRUE) ~ pos_label,
    grepl(neg_label, df[[label_col]], fixed = TRUE) ~ neg_label,
    TRUE ~ NA_character_
  )
  df_ref <- df[!is.na(df$.label) & !is.na(df[[score_col]]), ]
  list(
    df_ref    = df_ref,
    pos       = df_ref[[score_col]][df_ref$.label == pos_label],
    neg       = df_ref[[score_col]][df_ref$.label == neg_label],
    x_range   = range(df_ref[[score_col]], na.rm = TRUE)
  )
}
