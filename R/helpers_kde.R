# KDE-LLR via maveLLR::buildLLR.kernel (shared bw) or density() (per-class bw)

build_kde <- function(pos_scores, neg_scores,
                      bw                  = 0.1,
                      bw_pos              = NULL,
                      bw_neg              = NULL,
                      kernel              = "gaussian",
                      outlier_suppression = 0.001) {
  if (!is.null(bw_pos) || !is.null(bw_neg)) {
    .build_kde_sep(pos_scores, neg_scores,
                   bw_pos = bw_pos %||% bw,
                   bw_neg = bw_neg %||% bw,
                   kernel              = kernel,
                   outlier_suppression = outlier_suppression)
  } else {
    names(pos_scores) <- paste0("pos_", seq_along(pos_scores))
    names(neg_scores) <- paste0("neg_", seq_along(neg_scores))
    maveLLR::buildLLR.kernel(
      pos_scores, neg_scores,
      bw                 = bw,
      kernel             = kernel,
      outlierSuppression = outlier_suppression
    )
  }
}

# Per-class bandwidth path — uses base density() + approxfun,
# returns the same $llr / $posDens / $negDens interface as maveLLR.
.build_kde_sep <- function(pos_scores, neg_scores,
                            bw_pos, bw_neg, kernel, outlier_suppression) {
  dens_P <- density(pos_scores, bw = bw_pos, kernel = kernel, n = 2048L)
  dens_B <- density(neg_scores, bw = bw_neg, kernel = kernel, n = 2048L)

  pos_fn <- approxfun(dens_P$x, dens_P$y, yleft = 0, yright = 0)
  neg_fn <- approxfun(dens_B$x, dens_B$y, yleft = 0, yright = 0)

  eps    <- max(outlier_suppression, 1e-10)
  llr_fn <- function(x) {
    log10(pmax(pos_fn(x), eps) / pmax(neg_fn(x), eps))
  }

  list(llr = llr_fn, posDens = pos_fn, negDens = neg_fn)
}

# Null-coalescing helper (base R doesn't have %||%)
`%||%` <- function(a, b) if (!is.null(a)) a else b

kde_curve_df <- function(llr_obj, x_range, n = 800L) {
  xs <- seq(x_range[1], x_range[2], length.out = n)
  data.frame(score = xs, log10lr = llr_obj$llr(xs), method = "KDE-LLR")
}
