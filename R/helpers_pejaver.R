# Pejaver sliding-window LLR — ported from Python get_local_llr.py
# Uses k-nearest-neighbor window: for each score threshold, the half-window
# expands to include at least k variants, matching the original minpoints logic.

pejaver_knn_llr <- function(pos_scores, neg_scores,
                             k          = 100L,
                             n_grid     = 300L,
                             smooth_win = 11L,
                             smooth_ord = 3L,
                             pseudocount = 0.5) {
  x     <- c(pos_scores, neg_scores)
  y     <- c(rep(1L, length(pos_scores)), rep(0L, length(neg_scores)))
  N_pos <- length(pos_scores)
  N_neg <- length(neg_scores)
  k_eff <- min(as.integer(k), length(x))

  # Evaluate from high to low (matches Python convention), then sort ascending
  thrs <- seq(max(x, na.rm = TRUE), min(x, na.rm = TRUE), length.out = n_grid)

  log10lr <- vapply(thrs, function(thr) {
    # Half-window = distance to k-th nearest neighbor
    hw   <- sort(abs(x - thr))[k_eff]
    mask <- abs(x - thr) <= hw
    pos  <- sum(mask & y == 1L)
    neg  <- sum(mask & y == 0L)
    pc   <- if (pos == 0L || neg == 0L) pseudocount else 0.0
    pos_c <- pos + pc
    neg_c <- neg + pc
    if (pos_c > 0 && neg_c > 0)
      log10(pos_c) + log10(N_neg) - log10(neg_c) - log10(N_pos)
    else
      NA_real_
  }, numeric(1L))

  # Savitzky-Golay smoothing (signal::sgolayfilt requires odd window > poly order)
  if (smooth_win > 0L && smooth_ord > 0L) {
    valid <- !is.na(log10lr)
    sw    <- as.integer(smooth_win) + (1L - as.integer(smooth_win) %% 2L)  # force odd
    sw    <- max(sw, as.integer(smooth_ord) + 1L)
    if (sum(valid) > sw)
      log10lr[valid] <- signal::sgolayfilt(log10lr[valid], p = smooth_ord, n = sw)
  }

  data.frame(score = thrs, log10lr = log10lr, method = "Pejaver (k-NN)") %>%
    dplyr::arrange(score)
}
