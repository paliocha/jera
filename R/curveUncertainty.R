#' Uncertainty of the curve summaries
#'
#' Propagates the estimation uncertainty of each feature's fitted curves,
#' which comes from the variation between biological replicates through
#' the negative binomial fit, to the curve summaries of [compareCurves()].
#' Coefficients are drawn from their approximate sampling distribution
#' \eqn{N(\hat\beta, \hat V)} and the summaries recomputed for each draw.
#' This handles summaries that are not smooth in the coefficients
#' (amplitude and peak time are a max/argmax) where the delta method
#' would not. Peak times and shifts of periodic bases are treated as
#' circular: their deviations from the estimate are wrapped to half a
#' period before taking standard deviations and quantiles.
#'
#' @param res Output of [compareCurves()].
#' @param features Logical or integer index of rows of `res`; defaults to
#'     DiffR features.
#' @param nsim Number of Monte Carlo draws per feature.
#' @param level Coverage of the percentile intervals.
#' @param ngrid Number of grid points for the summaries.
#'
#' @return A `DataFrame` with one row per selected feature and, for each
#'     summary `x` (`ampA`, `ampB`, `peakA`, `peakB`, `l2`, and for
#'     periodic bases `shift`, `l2Registered`), columns `x` (the
#'     estimate), `xSE`, `xLower` and `xUpper`. Intervals for `l2` and
#'     `l2Registered` are bounded below by 0 and are not centred on the
#'     estimate.
#'
#' @examples
#' set.seed(1)
#' res <- compareCurves(simulateCurves(200))
#' u <- curveUncertainty(res, nsim = 100)
#' head(u[, c("shift", "shiftSE", "shiftLower", "shiftUpper")])
#'
#' @export
curveUncertainty <- function(
  res, features = res$category %in% c("change", "gain", "loss"),
  nsim = 500L, level = 0.95, ngrid = 96L
) {
  md <- S4Vectors::metadata(res)
  b <- md$basis
  if (is.logical(features)) features <- which(features %in% TRUE)
  K <- ncol(.evalBasis(b, .grid(b, 2L)))
  j <- 2 + seq_len(2 * K)
  P <- b$period
  circ <- if (b$type == "bspline") {
    character(0)
  } else {
    c("peakA", "peakB", "shift")
  }
  a <- (1 - level) / 2
  rows <- lapply(features, function(i) {
    est <- .curveEffects(
      b, md$coef[i, j[seq_len(K)], drop = FALSE],
      md$coef[i, j[K + seq_len(K)], drop = FALSE], ngrid
    )
    Z <- matrix(stats::rnorm(nsim * 2 * K), nsim)
    D <- sweep(Z %*% chol(md$vcov[i, j, j]), 2, md$coef[i, j], "+")
    sim <- .curveEffects(
      b, D[, seq_len(K), drop = FALSE],
      D[, K + seq_len(K), drop = FALSE], ngrid
    )
    out <- lapply(names(est), function(v) {
      d <- sim[[v]] - est[[v]]
      if (v %in% circ) d <- (d + P / 2) %% P - P / 2
      q <- est[[v]] + stats::quantile(d, c(a, 1 - a), names = FALSE)
      stats::setNames(
        c(est[[v]], stats::sd(d), q),
        paste0(v, c("", "SE", "Lower", "Upper"))
      )
    })
    unlist(out)
  })
  S4Vectors::DataFrame(do.call(rbind, rows),
    row.names = rownames(res)[features], check.names = FALSE
  )
}
