# Brnich OddsPath — 3-region step function
# Reference: Brnich et al. 2020, Table 3 thresholds

brnich_label <- function(op) {
  dplyr::case_when(
    is.na(op)  ~ NA_character_,
    op < 0.053 ~ "BS3",
    op < 0.23  ~ "BS3_moderate",
    op < 0.48  ~ "BS3_supporting",
    op <= 2.1  ~ "Indeterminate",
    op <= 4.3  ~ "PS3_supporting",
    op <= 18.7 ~ "PS3_moderate",
    op <= 350  ~ "PS3",
    TRUE       ~ "PS3_very_strong"
  )
}

compute_oddspath <- function(nP, nB, P1, side = c("P", "B")) {
  side <- match.arg(side)
  P2 <- if (side == "P") {
    (nP + nB) / (nP + nB + 1)        # real discordant nB now included in denominator
  } else {
    1 / (nP + nB + 1)  # unchanged
  }
  (P2 * (1 - P1)) / ((1 - P2) * P1)
}

# Map Brnich label strings to unified category vocabulary
BRNICH_REMAP <- c(
  "BS3"             = "benign_strong",
  "BS3_moderate"    = "benign_moderate",
  "BS3_supporting"  = "benign_support",
  "Indeterminate"   = "none",
  "PS3_supporting"  = "patho_support",
  "PS3_moderate"    = "patho_moderate",
  "PS3"             = "patho_strong",
  "PS3_very_strong" = "patho_vstrong"
)

#' Build Brnich result
#'
#' @param df_ref        Data frame with score and label columns
#' @param score_col     Name of the score column
#' @param label_col     Name of the derived label column (".label")
#' @param x_range       c(min_score, max_score)
#' @param high_is_pathogenic Logical
#' @param ind_left      Lower score boundary of the indeterminate region
#' @param ind_right     Upper score boundary of the indeterminate region
#' @param pos_label     String for pathogenic label
#' @param neg_label     String for benign label
#'
#' Returns a list with:
#'   $segments  — data frame for overlay odds plot (xmin, xmax, log10lr, label)
#'   $step_xy   — data frame of (x, y) for drawing the step function as a line
#'   $intervals — data frame (xmin, xmax, category) for barplot strip
#'   $diag      — diagnostic list
build_brnich <- function(df_ref, score_col, label_col = ".label",
                          x_range, high_is_pathogenic,
                          ind_left, ind_right,
                          pos_label = "P/LP", neg_label = "B/LB") {
  s <- df_ref[[score_col]]
  y <- df_ref[[label_col]]

  nP_total <- sum(y == pos_label, na.rm = TRUE)
  nB_total <- sum(y == neg_label, na.rm = TRUE)
  if (nP_total + nB_total == 0L) stop("Brnich: no P/LP or B/LB variants found.")
  P1 <- nP_total / (nP_total + nB_total)

  left_mask  <- s < ind_left
  right_mask <- s > ind_right

  nP_left  <- sum(y[left_mask]  == pos_label, na.rm = TRUE)
  nB_left  <- sum(y[left_mask]  == neg_label, na.rm = TRUE)
  nP_right <- sum(y[right_mask] == pos_label, na.rm = TRUE)
  nB_right <- sum(y[right_mask] == neg_label, na.rm = TRUE)

  if (high_is_pathogenic) {
    patho_op  <- compute_oddspath(nP_right, nB_right, P1, "P")
    benign_op <- compute_oddspath(nP_left,  nB_left,  P1, "B")
    left_log10lr  <- log10(benign_op)
    right_log10lr <- log10(patho_op)
    left_label    <- brnich_label(benign_op)
    right_label   <- brnich_label(patho_op)
  } else {
    patho_op  <- compute_oddspath(nP_left,  nB_left,  P1, "P")
    benign_op <- compute_oddspath(nP_right, nB_right, P1, "B")
    left_log10lr  <- log10(patho_op)
    right_log10lr <- log10(benign_op)
    left_label    <- brnich_label(patho_op)
    right_label   <- brnich_label(benign_op)
  }

  # Step-function line for overlay plot: connect through LR=1 (log10lr=0)
  step_xy <- data.frame(
    x = c(x_range[1], ind_left,  ind_left,  ind_right, ind_right, x_range[2]),
    y = c(left_log10lr, left_log10lr, 0, 0, right_log10lr, right_log10lr),
    method = "Brnich (OddsPath)"
  )

  # Segment table (used for overlay point labels)
  segments <- data.frame(
    xmin    = c(x_range[1], ind_left,  ind_right),
    xmax    = c(ind_left,   ind_right, x_range[2]),
    log10lr = c(left_log10lr, 0, right_log10lr),
    label   = c(left_label,   "Indeterminate", right_label),
    method  = "Brnich (OddsPath)",
    stringsAsFactors = FALSE
  )

  # Intervals remapped to unified vocabulary for barplot
  intervals <- data.frame(
    xmin     = segments$xmin,
    xmax     = segments$xmax,
    category = BRNICH_REMAP[segments$label],
    stringsAsFactors = FALSE
  )

  list(
    segments  = segments,
    step_xy   = step_xy,
    intervals = intervals,
    diag      = list(
      P1        = P1,
      ind_left  = ind_left,
      ind_right = ind_right,
      patho_op  = patho_op,
      benign_op = benign_op,
      patho_label  = brnich_label(patho_op),
      benign_label = brnich_label(benign_op)
    )
  )
}

# Determine indeterminate zone boundaries from KDE intervals
brnich_bounds_from_kde <- function(kde_intervals, x_range) {
  none_rows <- kde_intervals[kde_intervals$category == "none", ]
  if (nrow(none_rows) == 0L) {
    return(list(ind_left = x_range[1], ind_right = x_range[2]))
  }
  list(
    ind_left  = min(none_rows$xmin),
    ind_right = max(none_rows$xmax)
  )
}
